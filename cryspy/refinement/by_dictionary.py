import logging
import re
import warnings
from collections.abc import Callable

import numpy
import scipy
import scipy.optimize

from cryspy.exceptions import RefinementError
from cryspy.numerics.crystallography.structure_geometry import (
    calc_restraint_difference,
    calc_restraint_value,
)
from cryspy.numerics.linear_constraints import (
    calc_dependent_parameters,
    calc_formula_value,
    calc_soft_constraint_chi_sq,
    form_linear_system,
    parse_formula,
)
from cryspy.numerics.matrix_operations import calc_m_v
from cryspy.refinement.experiments.diffrn import calc_chi_sq_for_diffrn_by_dictionary
from cryspy.refinement.experiments.magnetization import calc_chi_sq_for_magnetization_by_dictionary
from cryspy.refinement.experiments.pd import calc_chi_sq_for_pd_by_dictionary
from cryspy.refinement.experiments.pd2d import calc_chi_sq_for_pd2d_by_dictionary
from cryspy.refinement.experiments.tof import calc_chi_sq_for_tof_by_dictionary
from cryspy.refinement.results import ChiSqResult, RefinementResult
from cryspy.refinement.stages.phase import (
    check_phases_of_experiments,
    take_crystal_of_phase,
    take_unit_cell_of_phase,
)

logger = logging.getLogger(__name__)

na = numpy.newaxis


def calc_punishment_function(dict_obj):
    chi_sq_punishment = 0.
    if "punishment_function" in dict_obj.keys():
        # values of the object: value_dict = slope*value + offset
        expression, d_marked = dict_obj["punishment_function"]
        d_value = {mark: (dict_obj[way[0]][way[1]][way[2]] - offset) / slope
                   for mark, (way, slope, offset) in d_marked.items()}
        chi_sq_punishment += calc_formula_value(parse_formula(expression)[0], d_value)
    # soft constraints of the constraint loop: ((lhs - rhs)/sigma)**2
    for expression, sigma, d_mark_way in dict_obj.get("soft_constraints", []):
        # values of the object: the dictionary may keep them in other
        # units (b_iso = 8 pi^2 u_iso), value_dict = slope*value + offset
        d_value = {mark: sign * (dict_obj[way[0]][way[1]][way[2]] - offset) / slope
                   for mark, (sign, way, slope, offset) in d_mark_way.items()}
        chi_sq_punishment += calc_soft_constraint_chi_sq(expression, sigma, d_value)
    chi_sq_punishment += calc_restraints_chi_sq(dict_obj)
    return chi_sq_punishment


def calc_restraints_chi_sq(dict_obj) -> float:
    """Sum of ((value - target) / sigma)^2 of the restraints of distances
    and angles (restr_distance, restr_angle, restr_torsion) with the
    coordinates and the cell of the dictionary (symmetry constraints of
    special positions and of the cell applied as in the structure factor)."""
    chi_sq = 0.
    chi_sq_per_n = dict_obj.get("restraints_chi_sq_per_n", 1.)
    for (block_name, l_atom, l_rotation, l_offset, target, sigma, factor,
         flag_scale) in dict_obj.get("restraints", []):
        dict_crystal = dict_obj[block_name]
        unit_cell_parameters = take_unit_cell_of_phase(dict_crystal)[0]
        atom_fract_xyz = calc_m_v(
            dict_crystal["atom_site_sc_fract"], numpy.mod(dict_crystal["atom_fract_xyz"], 1),
            flag_m=False, flag_v=False)[0] + dict_crystal["atom_site_sc_b"]
        value = calc_restraint_value(unit_cell_parameters, atom_fract_xyz,
                                     l_atom, l_rotation, l_offset)
        weight = factor * (chi_sq_per_n if flag_scale else 1.)
        chi_sq += weight * (calc_restraint_difference(value, target, len(l_atom)) / sigma) ** 2
    return chi_sq


def set_restraints_scale(global_dict: dict, chi_sq: float, n_point: int) -> None:
    """chi_sq/n of the data for the restraints weighted with scale
    'chi_sq_per_n' (restr_weight), fixed during one minimization."""
    if "restraints" in global_dict and n_point > 0:
        global_dict["restraints_chi_sq_per_n"] = float(chi_sq) / float(n_point)


def take_linear_equations(global_dict: dict, parameter_names: list) -> list:
    """Equations ``([(coeff, way), ...], const)`` between the refined
    parameters: equal marks (``a``, ``a-``) and the constraint loop
    (``x+y=1``)."""
    l_equation = []
    for (coeff_1, name_1), (coeff_2, name_2) in global_dict.get("linear_constraints", []):
        l_equation.append(([(coeff_1, name_1), (coeff_2, name_2)], 0.))
    l_equation.extend(global_dict.get("linear_equations", []))
    for l_term, _const in l_equation:
        for _coeff, name in l_term:
            if name not in parameter_names:
                raise RefinementError(
                    f"The constrained parameter {name:} is not refined.")
    return l_equation


def split_parameters_by_constraints(global_dict: dict, parameter_names: list):
    """Free and dependent refined parameters.

    Returns
    -------
    names_free, names_dep : list
        Ways of the free and of the dependent parameters.
    matrix_m : numpy.ndarray
        Shape (n_dep, n_free): ``p_dep = vector_c + matrix_m p_free``.
    vector_c : numpy.ndarray
        Shape (n_dep,).
    """
    l_equation = take_linear_equations(global_dict, parameter_names)
    if len(l_equation) == 0:
        return (list(parameter_names), [],
                numpy.zeros((0, len(parameter_names)), dtype=float),
                numpy.zeros((0,), dtype=float))
    matrix_a, vector_b = form_linear_system(l_equation, list(parameter_names))
    try:
        index_free, index_dep, matrix_m, vector_c = calc_dependent_parameters(matrix_a, vector_b)
    except ValueError as error:
        raise RefinementError(f"Constraints cannot be applied: {error:}.") from None
    names_free = [parameter_names[ind] for ind in index_free]
    names_dep = [parameter_names[ind] for ind in index_dep]
    return names_free, names_dep, matrix_m, vector_c


def set_dependent_parameters(global_dict: dict, names_dep: list, matrix_m, vector_c, param_free):
    """Write the dependent parameters calculated from the free ones."""
    if len(names_dep) == 0:
        return
    param_dep = vector_c + matrix_m.dot(numpy.asarray(param_free, dtype=float))
    for way, param in zip(names_dep, param_dep):
        global_dict[way[0]][way[1]][way[2]] = param


def calc_shift_p_by_constraints_hamilton(delta_p, dder_chi_sq, matrix_q):
    """Linear type Hamilton constraints.
    """
    q_t = matrix_q.transpose()
    q_dder_chi_sq = matrix_q.dot(dder_chi_sq)
    q_dder_chi_sq_qt = q_dder_chi_sq.dot(q_t)
    inv_q_dder_qt = numpy.linalg.inv(q_dder_chi_sq_qt)
    shift_delta_p = -delta_p.dot(q_t.dot(inv_q_dder_qt.dot(q_dder_chi_sq)))
    return shift_delta_p


def form_matrix_q(linear_constraints, parameter_name):
    matrix_q = numpy.zeros((len(linear_constraints), len(parameter_name)), dtype=float)
    for i_constraint, value_constraint in enumerate(linear_constraints):
        for coeff, p_name in value_constraint:
            ind_p_name = parameter_name.index(p_name)
            matrix_q[i_constraint, ind_p_name] = coeff
    return matrix_q


def rhochi_one_iteration_by_dictionary(
        global_dict, dict_in_out: dict = None, flag_use_precalculated_data: bool = False):
    chi_sq_sum, n_point_sum, der_chi_sq_sum, dder_chi_sq_sum, parameter_name_sum = \
        rhochi_calc_chi_sq_by_dictionary(
            global_dict, dict_in_out=dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=True)

    delta_p = -1.* numpy.linalg.inv(dder_chi_sq_sum).dot(der_chi_sq_sum)
    if "linear_constraints" in global_dict.keys():
        linear_constraints = global_dict["linear_constraints"]
        matrix_q = form_matrix_q(linear_constraints, parameter_name_sum)
        shift_p = calc_shift_p_by_constraints_hamilton(delta_p, dder_chi_sq_sum, matrix_q)
        delta_p += shift_p
    for way, d_p in zip(parameter_name_sum, delta_p):
        global_dict[way[0]][way[1]][way[2]] += d_p
    return chi_sq_sum, n_point_sum, delta_p, parameter_name_sum, der_chi_sq_sum, dder_chi_sq_sum


# methods of scipy.optimize.minimize that use the gradient (jac)
GRADIENT_METHODS = ("bfgs", "cg", "l-bfgs-b", "tnc", "slsqp", "newton-cg", "trust-constr")
# the default method: the least squares of the residuals (Levenberg-Marquardt type, trust region)
LEAST_SQUARES = "least_squares"
# the least squares stop when chi_sq and the parameters (in their scale) change by less than this share
LEAST_SQUARES_TOLERANCE = 1e-6
# residual of a calculation that failed (non-finite or of another length): chi_sq of 1e30 at most
FAILED_RESIDUAL = 1e15


def form_residual_vector(global_dict: dict, dict_in_out: dict) -> numpy.ndarray:
    """The vector of the least squares at the last calculation
    (rhochi_calc_chi_sq_by_dictionary with dict_in_out): the residuals
    (exp - model)/sigma of every experiment (its "residual"), then the
    square root of the punishment function (restraints, soft
    constraints). An experiment without residuals, or whose sum of
    squares is not its chi_sq (1e30 for a NaN), gives the square root of
    its chi_sq alone. The sum of squares of the vector is the function
    minimized, chi_sq + punishment (a negative punishment counts as 0).

    Parameters
    ----------
    global_dict : dict
        Dictionary of the global object at the calculated parameters.
    dict_in_out : dict
        Output of the calculation: {name of an experiment: {"chi_sq", "residual", ...}}.

    Returns
    -------
    numpy.ndarray
        Residuals, shape (n_residual,).
    """
    l_part = []
    for dict_exp in dict_in_out.values():
        if not isinstance(dict_exp, dict) or "chi_sq" not in dict_exp:
            continue
        chi_sq, residual = float(dict_exp["chi_sq"]), dict_exp.get("residual")
        if residual is not None and numpy.all(numpy.isfinite(residual)) and \
                abs(float(residual @ residual) - chi_sq) <= 1e-9 * max(chi_sq, 1.):
            l_part.append(numpy.asarray(residual, dtype=float))
        else:
            l_part.append(numpy.array([numpy.sqrt(max(chi_sq, 0.))]))
    punishment = calc_punishment_function(global_dict)
    if has_punishment(global_dict):
        l_part.append(numpy.array([numpy.sqrt(max(float(punishment), 0.))]))
    if len(l_part) == 0:
        return numpy.zeros((0,), dtype=float)
    return numpy.concatenate(l_part)


def take_free_derivatives(der_chi_sq, parameter_names: list, names_free: list, names_dep: list, matrix_m):
    """Derivatives of chi_sq over the free parameters from those over all
    the refined ones: d/dp_free = der_free + M^T der_dep, as p_dep = c + M
    p_free (split_parameters_by_constraints). NaN, unknown, where a term
    is unknown (a dependent parameter only where it depends on it)."""
    d_der = dict(zip(parameter_names, numpy.asarray(der_chi_sq, dtype=float)))
    der_free = numpy.array([d_der.get(way, numpy.nan) for way in names_free], dtype=float)
    if len(names_dep) > 0:
        der_dep = numpy.array([d_der.get(way, numpy.nan) for way in names_dep], dtype=float)
        der_free = der_free + numpy.where(matrix_m != 0., matrix_m * der_dep[:, na], 0.).sum(axis=0)
    return der_free


def calc_finite_difference_step(param) -> numpy.ndarray:
    """Forward step of the finite differences, sqrt(eps) max(1, |p|) as
    in scipy.optimize: the truncation and the rounding errors of a
    forward difference are then alike."""
    param = numpy.asarray(param, dtype=float)
    return numpy.sqrt(numpy.finfo(float).eps) * numpy.maximum(1., numpy.abs(param))


def has_punishment(global_dict: dict) -> bool:
    """True when chi_sq gets the punishment function, soft constraints or
    restraints (calc_punishment_function)."""
    return any(key in global_dict for key in ("punishment_function", "soft_constraints", "restraints"))


class _RefinementStopped(Exception):
    """Raised inside the minimizer when the progress callback asks to stop."""


def form_parameter_name(way: tuple, parameter_paths: dict = None) -> str:
    """Path of the parameter for the log, or its way
    ('crystal_fe, atom_occupancy, (0,)') when the path is unknown."""
    way_sh = (way[0], way[1], tuple(int(hh) for hh in way[2]))
    if parameter_paths is not None and way_sh in parameter_paths:
        return parameter_paths[way_sh]
    return f"{way_sh[0]:}, {way_sh[1]:}, {way_sh[2]:}"


def rhochi_rietveld_refinement_by_dictionary(  # noqa: C901, PLR0912, PLR0915
        global_dict: dict, method: str = LEAST_SQUARES, callback: Callable = None,
        *, progress_callback: Callable = None, parameter_paths: dict = None, parameter_bounds: dict = None):
    """Refine the parameters of global_dict by minimization of chi_sq.

    Parameters
    ----------
    global_dict : dict
        Dictionary of the global object (``GlobalN.get_dictionary()``),
        refined in place.
    method : str
        ``"least_squares"`` (the default): the least squares of the
        residuals of all experiments (form_residual_vector) by
        ``scipy.optimize.least_squares``, a trust region of the
        Levenberg-Marquardt type with the Gauss-Newton Hessian J^T J and
        the parameters scaled by the columns of the Jacobian (forward
        differences), as FullProf, GSAS and Jana refine; it does not
        depend on the scale of chi_sq (sigmas of 0.1 under counts of 100)
        nor on the units of the parameters. Or a minimization method of
        ``scipy.optimize.minimize`` (BFGS, ...) or
        ``"basinhopping [T=..., niter=...]"``. The gradient methods
        (GRADIENT_METHODS: BFGS, L-BFGS-B, ...) get the analytical
        derivatives of chi_sq where the experiments give them (single
        crystals, magnetization) and forward differences for the other
        parameters and the punishment function; the other methods and
        the refinements without any analytical derivative take the
        finite differences of scipy.
    callback : callable, optional
        Passed to ``scipy.optimize.minimize`` unchanged, called as
        ``callback(xk)``; the least squares call it at every iteration.
    progress_callback : callable, optional
        Called after every iteration of the minimizer as
        ``progress_callback(info)``. ``info`` is a dict with keys
        ``"iteration"`` (int, from 1), ``"chi_sq"`` (chi_sq of the current
        parameters, punishment function included), ``"n_point"``,
        ``"chi_sq_per_n"``, ``"parameter_names"`` (dictionary ways of the
        free parameters) and ``"parameter_values"`` (numpy array).
        Returning ``False`` stops the refinement; the parameters of the
        last completed iteration are kept and ``res["stopped"]`` is True.
        Any other return value (``None`` too) continues the refinement.
    parameter_paths : dict, optional
        Readable names of the parameters in the log: way -> path
        (``cryspy.cif.base.parameter_paths.take_dict_paths``).
    parameter_bounds : dict, optional
        Way -> (lower, upper) of the parameters with limits, in the units of
        the dictionary (``cryspy.cif.base.parameter_paths.take_dict_paths_and_bounds``):
        the least squares keep the free parameters within them.

    Returns
    -------
    RefinementResult
        chi_sq, parameter_names, dict_in_out and optimize_result, the result
        of the minimizer (``scipy.optimize.OptimizeResult``) or an empty
        dict when nothing is refined; a named tuple, unpacked as before.
        The least squares give "hess_inv", the inverse of the Gauss-Newton
        Hessian 2 J^T J of chi_sq (the quantity BFGS approximates), of the
        free parameters "parameter_names_free" (those that the constraints
        do not set).
    """
    logger.info("*********************************************")
    logger.info("Rietveld refinement by CrysPy (module RhoChi)")
    logger.info("*********************************************\n")
    dict_in_out = {}
    flag_use_precalculated_data = False
    flag_calc_analytical_derivatives = False
    # the gradient methods get the analytical derivatives where they are
    # known (experiments, parameters), finite differences elsewhere
    flag_gradient = method.lower() in GRADIENT_METHODS
    logger.info("Preliminary calculations...")
    chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter_names = rhochi_calc_chi_sq_by_dictionary(
        global_dict,
        dict_in_out=dict_in_out,
        flag_use_precalculated_data=flag_use_precalculated_data,
        flag_calc_analytical_derivatives=flag_gradient,
    )

    # equal marks and the constraint loop: the dependent parameters are
    # calculated from the free ones
    parameter_names_free, parameter_names_fixed, matrix_m, vector_c = \
        split_parameters_by_constraints(global_dict, parameter_names)
    param_0 = [global_dict[way[0]][way[1]][way[2]] for way  in parameter_names_free]
    logger.info(f"Started chi_sq per number of points is {chi_sq/n_point:.2f}.")
    set_restraints_scale(global_dict, chi_sq, n_point)
    if len(param_0) == 0:
        res = {}
        warnings.warn(
            "Nothing is refined: mark the parameters to refine with parentheses "
            "after the value, for example 1.23()", stacklevel=2)
        return RefinementResult(chi_sq, parameter_names, dict_in_out, res)
    der_free = take_free_derivatives(
        der_chi_sq, parameter_names, parameter_names_free, parameter_names_fixed, matrix_m)
    flags_known = numpy.isfinite(der_free) if flag_gradient else numpy.zeros(len(param_0), dtype=bool)
    if numpy.all(flags_known):
        logger.info("Derivatives are calculated analytically.")
    elif numpy.any(flags_known):
        logger.info(f"Derivatives are calculated analytically for {int(flags_known.sum()):} of "
                    f"{flags_known.size:} parameters, numerically for the others.")
    else:
        logger.info("Derivatives are calculated numerically.")
    logger.info(f"Number of fitting parameters {len(param_0):}")
    for name, val in zip(parameter_names_free, param_0):
        logger.info(f" - {form_parameter_name(name, parameter_paths):} {val:.5f}")

    if len(parameter_names_fixed) >0:
        logger.info("Number of constrained parameters:")
    for name in parameter_names_fixed:
        logger.info(f" - {form_parameter_name(name, parameter_paths):}")


    flag_use_precalculated_data = True
    # chi_sq of the recent evaluations, to report the accepted point to
    # progress_callback without recalculating it
    d_recent_chi_sq = {}
    def set_free_parameters(l_param):
        for way, param in zip(parameter_names_free, l_param):
            global_dict[way[0]][way[1]][way[2]] = param
        set_dependent_parameters(global_dict, parameter_names_fixed, matrix_m, vector_c, l_param)

    def tempfunc(l_param):
        set_free_parameters(l_param)
        chi_sq = rhochi_calc_chi_sq_by_dictionary(
            global_dict,
            dict_in_out=dict_in_out,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)[0]

        chi_sq_punishment = calc_punishment_function(global_dict)
        if progress_callback is not None:
            d_recent_chi_sq[tuple(numpy.asarray(l_param, dtype=float))] = chi_sq + chi_sq_punishment
        return chi_sq + chi_sq_punishment

    flag_punishment = has_punishment(global_dict)

    def calc_gradient(l_param):
        """Gradient of tempfunc: the analytical derivatives of chi_sq by a
        fresh calculation (the derivatives do not use the data kept for
        the minimizer), forward differences of tempfunc for the unknown
        ones and of the punishment function for the known ones."""
        l_param = numpy.asarray(l_param, dtype=float)
        set_free_parameters(l_param)
        result = rhochi_calc_chi_sq_by_dictionary(
            global_dict, dict_in_out={}, flag_use_precalculated_data=False,
            flag_calc_analytical_derivatives=True)
        gradient = take_free_derivatives(
            result.der_chi_sq, result.parameter_names, parameter_names_free, parameter_names_fixed, matrix_m)
        flags_unknown = numpy.isnan(gradient)
        step = calc_finite_difference_step(l_param)
        if numpy.any(flags_unknown):
            chi_sq_0 = tempfunc(l_param)
            for index in numpy.flatnonzero(flags_unknown):
                l_param_step = l_param.copy()
                l_param_step[index] += step[index]
                gradient[index] = (tempfunc(l_param_step) - chi_sq_0) / step[index]
        if flag_punishment:
            set_free_parameters(l_param)
            punishment_0 = calc_punishment_function(global_dict)
            for index in numpy.flatnonzero(numpy.logical_not(flags_unknown)):
                l_param_step = l_param.copy()
                l_param_step[index] += step[index]
                set_free_parameters(l_param_step)
                gradient[index] += (calc_punishment_function(global_dict) - punishment_0) / step[index]
        set_free_parameters(l_param)
        return gradient

    d_progress = {"iteration": 0, "x": numpy.array(param_0, dtype=float), "chi_sq": chi_sq}
    def callback_minimizer(xk, *arg):
        if callback is not None:
            callback(xk, *arg)
        if progress_callback is None:
            return
        x = numpy.array(xk, dtype=float)
        d_progress["iteration"] += 1
        d_progress["x"] = x
        d_progress["chi_sq"] = d_recent_chi_sq.get(tuple(x), d_progress["chi_sq"])
        d_recent_chi_sq.clear()
        info = {
            "iteration": d_progress["iteration"],
            "chi_sq": float(d_progress["chi_sq"]),
            "n_point": int(n_point),
            "chi_sq_per_n": float(d_progress["chi_sq"] / n_point),
            "parameter_names": parameter_names_free,
            "parameter_values": x.copy()}
        if progress_callback(info) is False:
            raise _RefinementStopped()


    logger.info("\nMinimization procedure of chi_sq is running... ")
    if method.lower() == LEAST_SQUARES:
        logger.info("Least squares (trust region, Levenberg-Marquardt type) are used for minimization.")
        try:
            res = minimize_least_squares(
                lambda l_param: calc_residual_vector_of(l_param, set_free_parameters, global_dict, dict_in_out,
                                                        d_recent_chi_sq),
                numpy.array(param_0, dtype=float), callback_minimizer,
                bounds=take_free_bounds(parameter_names_free, parameter_bounds))
            res["stopped"] = False
        except _RefinementStopped:
            res = _result_of_stopped_refinement(d_progress)
        set_free_parameters(res.x)
    elif method.lower().startswith("basinhopping"):
        logger.info("Basinhopping method is used for minimization.")
        niter=10
        T = 10.
        if len(method)>len('basinhopping '):
            for hh in re.split(r"[ ,)]", method[len('basinhopping '):]):
                if hh.lower().startswith("t="):
                    T = float(hh[len('t='):])
                elif hh.lower().startswith("niter="):
                    niter = int(hh[len('niter='):])
        try:
            res = scipy.optimize.basinhopping(
                tempfunc, param_0, niter=niter, T=T, stepsize=0.1, interval=20, disp=True,
                minimizer_kwargs={"callback": callback_minimizer})
            res["stopped"] = False
        except _RefinementStopped:
            res = _result_of_stopped_refinement(d_progress)
        tempfunc(res.x)
    else:
        logger.info(f"{method:} method is used for minimization.")
        try:
            res = scipy.optimize.minimize(
                tempfunc, param_0, method=method, callback=callback_minimizer,
                jac=calc_gradient if numpy.any(flags_known) else None)
            res["stopped"] = False
        except _RefinementStopped:
            res = _result_of_stopped_refinement(d_progress)
            # the last evaluation may be a finite-difference step
            tempfunc(res.x)
    res["parameter_names_free"] = parameter_names_free  # the order of x and hess_inv
    if res["stopped"]:
        logger.info(f"Refinement is stopped by the callback after {d_progress['iteration']:} iterations.")
    else:
        logger.info("Optimization is done.")

    logger.info("Calculations for optimal parameters... ")
    dict_in_out = {}
    flag_use_precalculated_data = False
    chi_sq, n_point = rhochi_calc_chi_sq_by_dictionary(
        global_dict,
        dict_in_out=dict_in_out,
        flag_use_precalculated_data=flag_use_precalculated_data,
        flag_calc_analytical_derivatives=flag_calc_analytical_derivatives,
    )[:2]
    logger.info(f"Optimal chi_sq per n is {chi_sq/n_point:.2f}")

    return RefinementResult(chi_sq, parameter_names, dict_in_out, res)

def calc_residual_vector_of(l_param, set_free_parameters: Callable, global_dict: dict, dict_in_out: dict,
                            d_recent_chi_sq: dict) -> numpy.ndarray:
    """The vector of the least squares (form_residual_vector) at the free
    parameters l_param; its sum of squares is kept in d_recent_chi_sq for
    the progress of the refinement."""
    set_free_parameters(l_param)
    rhochi_calc_chi_sq_by_dictionary(global_dict, dict_in_out=dict_in_out, flag_use_precalculated_data=True)
    vector = form_residual_vector(global_dict, dict_in_out)
    d_recent_chi_sq[tuple(numpy.asarray(l_param, dtype=float))] = float(vector @ vector)
    return vector


def take_free_bounds(parameter_names_free: list, parameter_bounds: dict = None) -> tuple:
    """(lower, upper) arrays of the free parameters, -inf and inf for those
    without limits in parameter_bounds (way -> (lower, upper))."""
    lower = numpy.full(len(parameter_names_free), -numpy.inf)
    upper = numpy.full(len(parameter_names_free), numpy.inf)
    for index, way in enumerate(parameter_names_free):
        way_sh = (way[0], way[1], tuple(int(hh) for hh in numpy.atleast_1d(way[2])))
        if parameter_bounds is not None and way_sh in parameter_bounds:
            lower[index], upper[index] = parameter_bounds[way_sh]
    return lower, upper


def minimize_least_squares(calc_residual_vector: Callable, param_0: numpy.ndarray,
                           callback_iteration: Callable, bounds: tuple = None) -> scipy.optimize.OptimizeResult:
    """Least squares of the residual vector by scipy.optimize.least_squares
    (trust region reflective, the parameters scaled by the columns of the
    Jacobian), the Jacobian by forward differences
    (calc_finite_difference_step).

    Parameters
    ----------
    calc_residual_vector : callable
        Residuals (n_residual,) at the parameters (n_param,).
    param_0 : numpy.ndarray
        Start parameters (n_param,).
    callback_iteration : callable
        Called with the parameters at the start of every iteration but the
        first (at an accepted point); it may raise to stop.
    bounds : tuple of numpy.ndarray, optional
        (lower, upper) of the parameters (-inf, inf without a limit): a
        step beyond a limit would land where the model is not defined or
        does not change (no extinction for a negative radius) and stay
        there. The start is clipped to them, and the forward difference
        becomes a backward one at an upper limit. A parameter that starts
        at a limit first gets the Gauss-Newton step of its own
        (take_start_off_bounds): the first trust region of
        scipy.optimize.least_squares is proportional to the start values
        and stays tiny for a mosaicity refined from 0 alone.

    A parameter the residuals do not depend on at the start (a column of
    zeros of the Jacobian: the scale of a phase in a profile matching, a
    background point beyond the measured range) is kept at its value: the
    singular value of its column is a rounding error (1e-19) instead of
    zero, and scipy.optimize.least_squares gave it steps of hundreds. When
    it matters at the end, the minimization goes on with it.

    Returns
    -------
    scipy.optimize.OptimizeResult
        x, fun (chi_sq: the sum of squares), nfev (calculations), nit
        (Jacobians), message, success and hess_inv (pseudo-inverse of
        2 J^T J at x; zero in the rows and columns of the parameters kept).
    """
    if bounds is None:
        bounds = (numpy.full(len(param_0), -numpy.inf), numpy.full(len(param_0), numpy.inf))
    lower, upper = (numpy.asarray(bound, dtype=float) for bound in bounds)
    param_0 = numpy.clip(numpy.asarray(param_0, dtype=float), lower, upper)
    vector_0 = calc_residual_vector(param_0)
    n_residual = vector_0.size
    d_last = {"x": numpy.array(param_0, dtype=float), "f": vector_0, "n_jac": 0, "nfev": 1}

    def calc_vector(l_param):
        l_param = numpy.asarray(l_param, dtype=float)
        if numpy.array_equal(l_param, d_last["x"]):
            return d_last["f"]
        vector = calc_residual_vector(l_param)
        d_last["nfev"] += 1
        if vector.size != n_residual or not numpy.all(numpy.isfinite(vector)):
            vector = numpy.full(n_residual, FAILED_RESIDUAL)
        d_last["x"], d_last["f"] = l_param.copy(), vector
        return vector

    def calc_columns(l_param, flag_column):
        """Columns flag_column of the Jacobian by forward differences, zero in the others."""
        vector = calc_vector(l_param)
        step = calc_finite_difference_step(l_param)
        step = numpy.where(l_param + step > upper, -step, step)
        jacobian = numpy.zeros((n_residual, l_param.size), dtype=float)
        for index in numpy.flatnonzero(flag_column):
            l_param_step = l_param.copy()
            l_param_step[index] += step[index]
            jacobian[:, index] = (calc_vector(l_param_step) - vector) / step[index]
        calc_vector(l_param)  # the dictionary keeps the values of l_param
        return jacobian

    def calc_jacobian(l_param, flag_column):
        l_param = numpy.asarray(l_param, dtype=float)
        if d_last["n_jac"] > 0:
            callback_iteration(l_param)
        d_last["n_jac"] += 1
        return calc_columns(l_param, flag_column)

    param = take_start_off_bounds(calc_vector, param_0, lower, upper)
    jacobian = calc_jacobian(param, numpy.ones(param.size, dtype=bool))
    flag_used = numpy.any(jacobian != 0., axis=0)
    result = None
    while numpy.any(flag_used):
        param, result = minimize_least_squares_of(calc_vector, calc_jacobian, param, jacobian, flag_used,
                                                  (lower, upper))
        flag_kept = numpy.logical_not(flag_used)
        if not numpy.any(flag_kept):
            break
        jacobian_kept = calc_columns(param, flag_kept)
        flag_now = numpy.any(jacobian_kept != 0., axis=0)
        if not numpy.any(flag_now):
            break
        # a parameter kept so far matters at the new point: the columns of the two sets are apart
        jacobian = calc_jacobian(param, flag_used) + jacobian_kept
        flag_used = numpy.logical_or(flag_used, flag_now)
    vector = calc_vector(param)
    jacobian = numpy.zeros((n_residual, param.size), dtype=float)
    if result is not None:
        jacobian[:, flag_used] = result.jac
    return scipy.optimize.OptimizeResult(
        x=param, fun=float(vector @ vector), nfev=d_last["nfev"], nit=d_last["n_jac"],
        message=result.message if result is not None else "The residuals do not depend on the parameters.",
        success=result.success if result is not None else True, status=result.status if result is not None else 0,
        hess_inv=numpy.linalg.pinv(2. * jacobian.T @ jacobian))


def minimize_least_squares_of(calc_vector: Callable, calc_jacobian: Callable, param_start: numpy.ndarray,
                              jacobian_start: numpy.ndarray, flag_used: numpy.ndarray, bounds: tuple) -> tuple:
    """Least squares of the parameters flag_used, the others kept at
    param_start; returns the parameters and the result of
    scipy.optimize.least_squares. jacobian_start, the Jacobian at
    param_start, is not calculated again at the start
    (scipy.optimize.least_squares moves a start at a limit inside by 1e-10
    of it)."""
    lower, upper = bounds
    tolerance = 1e-9 * numpy.maximum(numpy.abs(param_start), 1.)

    def expand(l_used):
        l_param = param_start.copy()
        l_param[flag_used] = l_used
        return l_param

    def calc_used_jacobian(l_used):
        l_param = expand(numpy.asarray(l_used, dtype=float))
        if numpy.all(numpy.abs(l_param - param_start) <= tolerance):
            return jacobian_start[:, flag_used]
        return calc_jacobian(l_param, flag_used)[:, flag_used]

    result = scipy.optimize.least_squares(
        lambda l_used: calc_vector(expand(l_used)), param_start[flag_used], jac=calc_used_jacobian,
        bounds=(lower[flag_used], upper[flag_used]), method="trf", x_scale="jac",
        ftol=LEAST_SQUARES_TOLERANCE, xtol=LEAST_SQUARES_TOLERANCE)
    return expand(result.x), result


def take_start_off_bounds(calc_vector: Callable, param_0: numpy.ndarray, lower: numpy.ndarray,
                          upper: numpy.ndarray) -> numpy.ndarray:
    """Start of the least squares with the parameters at their limits moved
    inside by the Gauss-Newton step of each one alone, -(J_i . r) / (J_i . J_i)
    (J_i by a difference towards the inside), clipped to the limits; the
    parameters whose gradient points outside stay. The new start is kept
    when its sum of squares is lower."""
    vector_0 = calc_vector(param_0)
    step = calc_finite_difference_step(param_0)
    param_new = param_0.copy()
    for index in numpy.flatnonzero((param_0 <= lower) | (param_0 >= upper)):
        direction = 1. if param_0[index] <= lower[index] else -1.
        param_step = param_0.copy()
        param_step[index] += direction * step[index]
        column = (calc_vector(param_step) - vector_0) / (direction * step[index])
        norm_sq = float(column @ column)
        if norm_sq > 0.:
            shift = -float(column @ vector_0) / norm_sq
            if shift * direction > 0.:
                param_new[index] = numpy.clip(param_0[index] + shift, lower[index], upper[index])
    if numpy.array_equal(param_new, param_0):
        return param_0
    vector_new = calc_vector(param_new)
    return param_new if float(vector_new @ vector_new) < float(vector_0 @ vector_0) else param_0


def _result_of_stopped_refinement(d_progress: dict):
    return scipy.optimize.OptimizeResult(
        x=d_progress["x"], fun=d_progress["chi_sq"], nit=d_progress["iteration"],
        success=False, stopped=True, message="Refinement is stopped by the callback.")


def rhochi_lsq_by_dictionary(global_dict):
    logger.info("*********************************************")
    logger.info("Rietveld refinement by CrysPy (module RhoChi)")
    logger.info("*********************************************\n")
    logger.info("Derivatives are calculated analytically.")
    logger.info("User constraints are working.")

    dict_in_out = {}
    dict_in_out_2 = {}
    flag_use_precalculated_data = False
    chi_sq_sum, n_point, delta_p, parameter_name_sum, der_chi_sq_sum, dder_chi_sq_sum = (
        rhochi_one_iteration_by_dictionary(
            global_dict, dict_in_out=dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data
        )
    )
    flag = True
    flag_use_precalculated_data = True
    while flag:
        chi_sq_sum_2, n_point, delta_p_2, parameter_name_sum_2, der_chi_sq_sum_2, dder_chi_sq_sum_2 = (
            rhochi_one_iteration_by_dictionary(
                global_dict, dict_in_out=dict_in_out_2, flag_use_precalculated_data=flag_use_precalculated_data
            )
        )
        if chi_sq_sum_2 < chi_sq_sum:
            chi_sq_sum = chi_sq_sum_2
            delta_p = delta_p_2
            der_chi_sq_sum = der_chi_sq_sum_2
            dder_chi_sq_sum = dder_chi_sq_sum_2
            parameter_name_sum = parameter_name_sum_2
            dict_in_out = dict_in_out_2
        else:
            for way, d_p in zip(parameter_name_sum_2, delta_p_2):
                global_dict[way[0]][way[1]][way[2]] -= d_p
            for way, d_p in zip(parameter_name_sum, delta_p):
                global_dict[way[0]][way[1]][way[2]] -= d_p
            flag = False
    return chi_sq_sum, n_point, delta_p, parameter_name_sum, der_chi_sq_sum, dder_chi_sq_sum, dict_in_out


def calc_chi_sq_for_diffrn_by_crystals(
        dict_diffrn, dict_crystals, dict_in_out: dict = None, flag_use_precalculated_data: bool = False,
        flag_calc_analytical_derivatives: bool = False):
    """chi_sq of a single-crystal experiment (diffrn) with the crystal of its
    phase among dict_crystals (the first crystal for a phase without a
    name), with the arguments and returns of the other experiments."""
    return calc_chi_sq_for_diffrn_by_dictionary(
        dict_diffrn, take_crystal_of_phase(dict_crystals, dict_diffrn["phase_name"][0]),
        dict_in_out=dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data,
        flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)


# registry of the kinds of experiments: prefix of the data block in the
# global dictionary and its chi_sq, all with the same arguments (the
# dictionary of the experiment, the dictionaries of the crystals, ...) and
# returns; a new kind is one entry here
EXPERIMENTS = (
    ("diffrn_", calc_chi_sq_for_diffrn_by_crystals),
    ("pd_", calc_chi_sq_for_pd_by_dictionary),
    ("pd2d_", calc_chi_sq_for_pd2d_by_dictionary),
    ("tof_", calc_chi_sq_for_tof_by_dictionary),
    ("magnetization_", calc_chi_sq_for_magnetization_by_dictionary),
)


def rhochi_calc_chi_sq_by_dictionary(  # noqa: C901, PLR0912, PLR0915
        global_dict, dict_in_out:dict=None, flag_use_precalculated_data: bool=False,
        flag_calc_analytical_derivatives: bool = False) -> ChiSqResult:
    """Calculate chi_sq of all the experiments of global_dict.

    Returns
    -------
    ChiSqResult
        chi_sq, n_point, der_chi_sq, dder_chi_sq and parameter_names, summed
        over the experiments; a named tuple, unpacked as before.
    """
    check_phases_of_experiments(global_dict)
    dict_crystals = [value for name_key, value in global_dict.items() if name_key.startswith("crystal_")]
    l_chi_sq, l_der_chi_sq, l_dder_chi_sq = [], [], []
    l_n_point = []
    l_parameter_name, parameter_name_full = [], []
    l_experiments = []
    # kind by kind in the order of the registry (the order of the refined
    # parameters follows it)
    l_experiment = [(name_key, global_dict[name_key], calc_chi_sq_for_kind)
                    for prefix, calc_chi_sq_for_kind in EXPERIMENTS
                    for name_key in global_dict.keys() if name_key.startswith(prefix)]
    for name_key_exp, dict_exp, calc_chi_sq_for_kind in l_experiment:
        if flag_use_precalculated_data and (name_key_exp in dict_in_out):
            dict_in_out_exp = dict_in_out[name_key_exp]
        else:
            dict_in_out_exp = {}
            dict_in_out[name_key_exp] = dict_in_out_exp
        chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter_name = calc_chi_sq_for_kind(
            dict_exp, dict_crystals,
            dict_in_out=dict_in_out_exp,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)
        dict_in_out_exp["chi_sq"], dict_in_out_exp["n_point"] = float(chi_sq), int(n_point)
        l_chi_sq.append(chi_sq)
        l_n_point.append(n_point)
        l_der_chi_sq.append(der_chi_sq)
        l_dder_chi_sq.append(dder_chi_sq)
        l_parameter_name.append(parameter_name)
        parameter_name_full.extend(parameter_name)
        l_experiments.append(name_key_exp)

    chi_sq_sum = sum(l_chi_sq) #Unity weighting scheme
    n_point_sum = sum(l_n_point)

    # dict keeps the first-seen order; set order depends on PYTHONHASHSEED
    # and made the refinement path differ from one Python run to the next
    parameter_name_sum = list(dict.fromkeys(parameter_name_full))
    der_chi_sq_sum = numpy.zeros((len(parameter_name_sum),), dtype=float)
    dder_chi_sq_sum = numpy.zeros((len(parameter_name_sum), len(parameter_name_sum)), dtype=float)
    if flag_calc_analytical_derivatives:
        for l_pn, dc, ddc in zip(l_parameter_name, l_der_chi_sq, l_dder_chi_sq):
            for i_pn_1, pn_1 in enumerate(l_pn):
                ind_1 = parameter_name_sum.index(pn_1)
                der_chi_sq_sum[ind_1] += dc[i_pn_1]
                dder_chi_sq_sum[ind_1, ind_1] += ddc[i_pn_1, i_pn_1]
                if len(l_pn) > (i_pn_1+1):
                    for i_pn_2, pn_2 in enumerate(l_pn[i_pn_1+1:]):
                        ind_2 = parameter_name_sum.index(pn_2)
                        dder_chi_sq_sum[ind_1, ind_2] += ddc[i_pn_1, i_pn_2+i_pn_1+1]
                        dder_chi_sq_sum[ind_2, ind_1] += ddc[i_pn_2+i_pn_1+1, i_pn_1]
    return ChiSqResult(chi_sq_sum, n_point_sum, der_chi_sq_sum, dder_chi_sq_sum, parameter_name_sum)
