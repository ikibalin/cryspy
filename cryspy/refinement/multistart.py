"""Multistart refinement: the minima of chi_sq from quasi-random start values.

The refined parameters are treated as numbers only (cryspy/numerics/
multistart.py): the starts are spread around the minimum of the usual
refinement on the scale of every parameter, the refinements start from the
points chosen by the rule of MLSL, and the deepest minimum is kept.
"""
import copy
import logging
from collections.abc import Callable

import numpy

from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.base.parameter_paths import take_dict_paths_and_bounds, take_parameter_records
from cryspy.exceptions import RefinementError
from cryspy.numerics.inversed_hessian import calc_sigma_by_inversed_hessian
from cryspy.numerics.multistart import (
    calc_chi_sq_p_value,
    minimize_multistart,
    take_radius,
    take_scale,
    take_scaled_sigma,
)
from cryspy.refinement.by_dictionary import (
    calc_punishment_function,
    rhochi_calc_chi_sq_by_dictionary,
    rhochi_rietveld_refinement_by_dictionary,
    set_dependent_parameters,
    set_restraints_scale,
    split_parameters_by_constraints,
)
from cryspy.refinement.rhochi import (
    calculate_by_rhochi,
    form_hessian_labels,
    form_matching_preparation,
    refine_by_rhochi,
    rhochi_check_items,
)

logger = logging.getLogger(__name__)

# relative decrease of chi_sq that makes a minimum deeper (smaller: the tolerance of a refinement)
DEEPER_MINIMUM = 1e-3
MULTISTART_SEED = 0  # seed of the starts: the same object gives the same starts
# a start far from the present values may make the calculation fail (a negative cell, a singular matrix)
# a start whose calculation does not fit in memory is a failed start too
FAILED_START_ERRORS = (ArithmeticError, ValueError, IndexError, MemoryError, numpy.linalg.LinAlgError,
                       RefinementError)


class _MultistartProblem:
    """chi_sq of the dictionary of an object as a function of its free
    refined parameters, and the local refinement from given values."""

    def __init__(self, obj_dict: dict, parameter_paths: dict, callback: Callable | None,
                 parameter_bounds: dict | None = None):
        self.obj_dict = obj_dict
        self.parameter_paths = parameter_paths
        self.parameter_bounds = parameter_bounds
        self.callback = callback
        self.dict_in_out: dict = {}
        result = rhochi_calc_chi_sq_by_dictionary(
            obj_dict, dict_in_out=self.dict_in_out, flag_use_precalculated_data=False,
            flag_calc_analytical_derivatives=False)
        self.n_point = int(result.n_point)
        self.parameter_names = result.parameter_names
        set_restraints_scale(obj_dict, result.chi_sq, result.n_point)
        self.names_free, self.names_dep, self.matrix_m, self.vector_c = split_parameters_by_constraints(
            obj_dict, result.parameter_names)
        self.n_local_done = 0
        self.flag_stopped = False
        self.sigma_first: numpy.ndarray | None = None

    def take_values(self, global_dict: dict) -> numpy.ndarray:
        return numpy.array([global_dict[way[0]][way[1]][way[2]] for way in self.names_free], dtype=float)

    def set_values(self, global_dict: dict, values: numpy.ndarray) -> None:
        for way, value in zip(self.names_free, values):
            global_dict[way[0]][way[1]][way[2]] = value
        set_dependent_parameters(global_dict, self.names_dep, self.matrix_m, self.vector_c, values)

    def calc_chi_sq(self, values: numpy.ndarray) -> float:
        """chi_sq with the punishment function (restraints, soft
        constraints) as in the refinement; inf where the calculation fails."""
        self.set_values(self.obj_dict, values)
        try:
            with numpy.errstate(all="ignore"):
                chi_sq = rhochi_calc_chi_sq_by_dictionary(
                    self.obj_dict, dict_in_out=self.dict_in_out, flag_use_precalculated_data=True,
                    flag_calc_analytical_derivatives=False)[0]
                return float(chi_sq + calc_punishment_function(self.obj_dict))
        except FAILED_START_ERRORS:
            return numpy.inf

    def refine_locally(self, values: numpy.ndarray) -> tuple[numpy.ndarray, float]:
        """The usual refinement (the least squares) from the values on a copy of the
        dictionary; StopIteration when the callback stops it."""
        global_dict = copy.deepcopy(self.obj_dict)
        self.set_values(global_dict, values)
        self.n_local_done += 1
        n_local_done = self.n_local_done

        def progress(info: dict):
            return self.callback(dict(info, local_refinement=n_local_done))
        try:
            with numpy.errstate(all="ignore"):
                result = rhochi_rietveld_refinement_by_dictionary(
                    global_dict, progress_callback=None if self.callback is None else progress,
                    parameter_paths=self.parameter_paths, parameter_bounds=self.parameter_bounds)
        except FAILED_START_ERRORS as error:
            logger.info(f"Local refinement {n_local_done:} failed ({error:}).")
            return numpy.asarray(values, dtype=float), numpy.inf
        if result.optimize_result.get("stopped", False):
            self.flag_stopped = True
            raise StopIteration
        if self.sigma_first is None and "hess_inv" in result.optimize_result:
            self.sigma_first = calc_sigma_by_inversed_hessian(result.optimize_result["hess_inv"])
        values_minimum = self.take_values(global_dict)
        chi_sq = self.calc_chi_sq(values_minimum)
        logger.info(f"Local refinement {n_local_done:}: chi_sq/n = {chi_sq / self.n_point:.4g}.")
        return values_minimum, chi_sq


def take_object_values(cryspy_object: GlobalN, l_path: list[str]) -> list[float]:
    """Values of the parameters of the paths in the object (nan for a path
    without a parameter: an old label of form_hessian_labels)."""
    d_record = {"".join(record.path.split()): record for record in take_parameter_records(cryspy_object)}
    return [float(d_record[path].value) if path in d_record else numpy.nan for path in l_path]


# `callback` is keyword-only and has no annotation: see rhochi_rietveld_refinement.
def rhochi_multistart(cryspy_object: GlobalN, n_start: int = 64, n_local: int = 4,  # noqa: PLR0913
                      profile_matching: bool = False, fixed_intensities: bool = False, *,
                      callback=None) -> dict:
    """Search for a deeper minimum of chi_sq from many start values (multistart).

    A refinement may stop in a local minimum of chi_sq: another set of
    values of the marked parameters fits better. This procedure refines
    the marked parameters as usual, then calculates chi_sq at n_start
    quasi-random start values around the result (on the scale of every
    parameter: its value or its error, from 1/100 to 100 times and with the
    other sign for a quarter of them) and refines again from the most
    promising ones (the rule of Multi-Level Single Linkage: the best points
    with no better point near them; Rinnooy Kan, Timmer, Math. Program. 39
    (1987) 57), at most n_local times. The meaning of
    the parameters is not used. The object gets the deepest minimum found,
    refined with errors. A minimum found by most refinements is likely the
    global one; no deeper minimum and a large chi_sq/n mean that the model
    itself misses something.

    callback (keyword-only, optional): see rhochi_rietveld_refinement; info
    has also "local_refinement", the number of the refinement (1 is the
    usual one). Returning False stops the search: the object gets the
    deepest minimum found by then.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals, the experiments and the parameters
        marked to refine; it gets the parameters of the deepest minimum.
    n_start : int
        Number of start values where chi_sq is calculated (64 is usual).
    n_local : int
        Largest number of refinements from the start values.
    profile_matching : bool
        Fit the powder patterns by profile matching instead of the structure.
    fixed_intensities : bool
        In the profile matching keep the integrated intensities of the loops of peaks fixed.

    Returns
    -------
    dict
        The result of the final refinement (as rhochi_rietveld_refinement)
        with "multistart": "minima" (a dict for every distinct minimum by
        increasing chi_sq: "chi_sq", "chi_sq_per_n", "n_found",
        "parameter_values"), "parameter_path" (of the values), "n_point",
        "chi_sq_first" (the minimum of the usual refinement), "deeper"
        (True when the deepest minimum is deeper than it), "n_local",
        "n_start", "n_minima_estimate" (Boender, Rinnooy Kan) and
        "p_value" (chi-squared test of the deepest minimum: a tiny value
        means a local minimum or an incomplete model).
    """
    rhochi_check_items(cryspy_object)
    if n_start < 2 or n_local < 1:
        raise ValueError("n_start must be at least 2 and n_local at least 1.")
    prepare_dictionary = (form_matching_preparation(cryspy_object, fixed_intensities)
                          if profile_matching else None)
    obj_dict = cryspy_object.get_dictionary()
    if prepare_dictionary is not None:
        prepare_dictionary(obj_dict)
    d_path, d_bound = take_dict_paths_and_bounds(cryspy_object, obj_dict)
    problem = _MultistartProblem(obj_dict, d_path, callback, d_bound)
    if len(problem.names_free) == 0:
        raise ValueError("Nothing is refined: mark the parameters to refine first.")
    logger.info(f"Multistart: {len(problem.names_free):} free parameters, {n_start:} starts, "
                f"at most {n_local:} refinements from them.")
    try:
        values_first, chi_sq_first = problem.refine_locally(problem.take_values(obj_dict))
    except StopIteration:
        values_first, chi_sq_first = problem.take_values(obj_dict), numpy.inf
    if problem.flag_stopped:
        d_search = {"minima": [{"x": values_first, "f": chi_sq_first, "n_found": 1}], "n_local": 1,
                    "n_start": 0, "n_minima_estimate": numpy.inf, "stopped": True}
    else:
        sigma = take_scaled_sigma(problem.sigma_first, chi_sq_first, problem.n_point)
        scale = take_scale(values_first, sigma)
        d_search = minimize_multistart(problem.calc_chi_sq, problem.refine_locally, values_first, scale,
                                       n_start=n_start, n_local=n_local,
                                       radius=take_radius(scale, sigma), seed=MULTISTART_SEED,
                                       f_value=chi_sq_first)
    l_path = form_hessian_labels(problem.names_free, d_path)
    # values in the units of the object (the dictionary keeps some in others), the deepest minimum last
    for d_minimum in d_search["minima"][::-1]:
        problem.set_values(obj_dict, d_minimum["x"])
        cryspy_object.take_parameters_from_dictionary(obj_dict, l_parameter_name=None, l_sigma=None)
        d_minimum["values"] = take_object_values(cryspy_object, l_path)
    d_best = d_search["minima"][0]
    if problem.flag_stopped:
        result = dict(calculate_by_rhochi(cryspy_object, prepare_dictionary=prepare_dictionary), stopped=True)
    else:
        # the errors, the inversed Hessian and the calculated patterns of the deepest minimum
        result = refine_by_rhochi(cryspy_object, callback=callback, prepare_dictionary=prepare_dictionary)
    n_point = problem.n_point
    result["multistart"] = {
        "minima": [{"chi_sq": d_minimum["f"], "chi_sq_per_n": d_minimum["f"] / n_point,
                    "n_found": d_minimum["n_found"], "parameter_values": d_minimum["values"]}
                   for d_minimum in d_search["minima"]],
        "parameter_path": l_path,
        "n_point": n_point, "chi_sq_first": chi_sq_first,
        "deeper": bool(d_best["f"] < chi_sq_first * (1. - DEEPER_MINIMUM)),
        "n_local": d_search["n_local"], "n_start": d_search["n_start"],
        "n_minima_estimate": d_search["n_minima_estimate"],
        "p_value": calc_chi_sq_p_value(d_best["f"], n_point, len(problem.names_free))}
    return result
