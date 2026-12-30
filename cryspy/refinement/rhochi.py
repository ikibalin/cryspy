import logging
from collections.abc import Callable

import numpy

from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.base.parameter_paths import (
    is_number,
    take_dict_paths,
    take_dict_paths_and_bounds,
    take_parameter_records,
)
from cryspy.cif.categories.inversed_hessian import (
    InversedHessian,
    inversed_hessian_to_correlation,
)
from cryspy.exceptions import RefinementError
from cryspy.model.crystal import Crystal
from cryspy.model.experiment_classes import EXPERIMENT_CLASSES
from cryspy.model.pd import Pd
from cryspy.model.pd2d import Pd2d
from cryspy.model.tof import TOF
from cryspy.numerics.inversed_hessian import (
    calc_sigma_by_inversed_hessian,
    estimate_inversed_hessian_matrix,
    is_positive_definite,
)
from cryspy.numerics.profiles.background_points import (
    MAX_BACKGROUND_INFLATION,
    calc_background_basis,
    calc_background_inflation,
)
from cryspy.numerics.progress import PROGRESS
from cryspy.refinement.by_dictionary import (
    LEAST_SQUARES,
    calc_punishment_function,
    rhochi_calc_chi_sq_by_dictionary,
    rhochi_lsq_by_dictionary,
    rhochi_rietveld_refinement_by_dictionary,
    set_dependent_parameters,
    set_restraints_scale,
    split_parameters_by_constraints,
)
from cryspy.refinement.stages.chi_sq import take_measured_signal
from cryspy.refinement.stages.phase import form_missing_crystal_message, form_no_phase_message

logger = logging.getLogger(__name__)

na = numpy.newaxis

NO_EXPERIMENT_MESSAGE = (
    "The object has no experiment (a data block with measured data), so the model has nothing to "
    "be compared with. Read the measured data, or simulate them from the crystals: "
    "simulation_unpolarized_neutron_powder_diffraction (a powder pattern at a constant wavelength), "
    "simulation_unpolarized_tof_powder_diffraction (time of flight), simulation_single_crystal.")


def check_experiments(cryspy_object: GlobalN) -> None:
    """Raise RefinementError when the object has no experiment to compare the model with."""
    if not any(isinstance(item, EXPERIMENT_CLASSES) for item in cryspy_object.items):
        raise RefinementError(NO_EXPERIMENT_MESSAGE)


def rhochi_check_items(cryspy_object: GlobalN):
    """Check items for RhoChi refinement procedure.

    Output is list of experiments and list of crystals taken from cryspy_object
    """
    if not(isinstance(cryspy_object, GlobalN)):
        raise RefinementError("Incorrect type of object: GlobalN is expected")

    cl_exps = EXPERIMENT_CLASSES
    if not any(isinstance(item, Crystal) for item in cryspy_object.items):
        l_label = [str(phase.label) for item in cryspy_object.items
                   if isinstance(item, cl_exps) and item.is_attribute("phase")
                   for phase in getattr(item.phase, "items", [item.phase]) if phase.is_attribute("label")]
        if l_label:
            raise RefinementError(form_missing_crystal_message([], l_label))
        l_no_phase = [item.get_name() for item in cryspy_object.items
                      if isinstance(item, Pd) and not item.is_attribute("phase")]
        if l_no_phase:
            raise RefinementError(form_no_phase_message(", ".join(l_no_phase)))
        raise RefinementError("Crystal is not defined")
    check_experiments(cryspy_object)



# `callback` is keyword-only and has no annotation on purpose: CrysPy Editor
# builds its menus and argument widgets from the positional arguments and
# their annotations, so the procedure stays a one-click (autorun) procedure.
def rhochi_rietveld_refinement(cryspy_object: GlobalN, *, callback=None) -> dict:
    """Run refinement by RhoChi procedure.

    callback (keyword-only, optional) is called after every iteration of the
    minimizer as callback(info); info is a dict with "iteration", "chi_sq",
    "n_point", "chi_sq_per_n", "parameter_names" and "parameter_values".
    Returning False stops the refinement: the object keeps the parameters
    of the last completed iteration and the output dict has "stopped": True.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals, the experiments and the parameters
        marked to refine; it gets the refined values.
    """
    # check object
    rhochi_check_items(cryspy_object)

    return refine_by_rhochi(cryspy_object, callback=callback)


def update_restraint_differences(cryspy_object) -> None:
    """diff = value - target of the restraints of the crystals after a
    refinement (restr_distance, restr_angle, restr_torsion)."""
    for item in cryspy_object.items:
        if hasattr(type(item), "update_restraints") and any(
                item.is_attribute(name) for name in
                ("restr_distance", "restr_angle", "restr_torsion")):
            item.update_restraints()


def rhochi_profile_matching(
        cryspy_object: GlobalN, fixed_intensities: bool = False, *,
        callback=None) -> dict:
    """Run profile matching (Le Bail fit) of the powder patterns by RhoChi procedure.

    The integrated intensities of the reflections of the powder patterns
    (pd, tof, pd2d) are not calculated from the crystal structure, so a
    crystal without atoms (a cell and a space group) is enough. Without
    fixed intensities they are fitted to the pattern (>= 0; up and down
    separately for polarized neutrons) at every step, together with the
    parameters marked for refinement (cell, zero shift, peak width and
    asymmetry, background), and written to the loop pd_peak, tof_peak or
    pd2d_peak of every phase; with nothing marked only the intensities are
    fitted. The background points of a 1D pattern that the free
    intensities make up (a sum of the peaks gives their background:
    variance inflation above MAX_BACKGROUND_INFLATION, where the peaks
    overlap into a continuum) are kept at their values in this fit, the
    others are refined; their marks stay for the next refinement. In a 2D
    pattern the intensity of a reflection is the same at
    all the azimuths. With fixed
    intensities those of pd_peak are kept and the marked parameters of the
    peak positions and shapes are refined. The atoms and the scale factors
    of the phases are not used. Other experiments are refined as usual.

    callback (keyword-only, optional): see rhochi_rietveld_refinement.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals and the experiments.
    fixed_intensities : bool
        Keep the integrated intensities of the loops of peaks fixed (refine only the peak positions and shapes).

    Returns
    -------
    dict
        "chi_sq", "n_point" or the results of the refinement (as
        rhochi_rietveld_refinement); "parameter_name" is empty when nothing
        was marked; "background_not_refined": {data name of the
        experiment: 2theta (degrees) of the marked background points kept}.
    """
    rhochi_check_items(cryspy_object)
    prepare_dictionary = form_matching_preparation(cryspy_object, fixed_intensities)
    d_kept = {} if fixed_intensities else take_background_points_not_determined(cryspy_object, prepare_dictionary)
    l_item = [item for experiment in cryspy_object.items
              if isinstance(experiment, Pd) and experiment.data_name in d_kept
              for item in experiment.pd_background.items
              if numpy.any(numpy.isclose(item.ttheta, d_kept[experiment.data_name]))]
    for item in l_item:
        item.intensity_refinement = False
    try:
        if len(cryspy_object.get_variable_names()) == 0:  # only the intensities are fitted
            result = dict(calculate_by_rhochi(cryspy_object, prepare_dictionary=prepare_dictionary),
                          parameter_name=[])
        else:
            result = refine_by_rhochi(
                cryspy_object, callback=callback, prepare_dictionary=prepare_dictionary)
    finally:
        for item in l_item:
            item.intensity_refinement = True
    result["background_not_refined"] = d_kept
    return result


def take_background_points_not_determined(cryspy_object: GlobalN, prepare_dictionary: Callable) -> dict:
    """{data name of a 1D powder experiment (Pd): 2theta (degrees) of its
    marked background points not determined by a profile matching with
    free intensities}: their variance inflation by the peaks
    (calc_background_inflation) is above MAX_BACKGROUND_INFLATION at the
    present parameters."""
    l_pd = [item for item in cryspy_object.items if isinstance(item, Pd) and item.is_attribute("pd_background")
            and any(bool(point.intensity_refinement) for point in item.pd_background.items)]
    if len(l_pd) == 0:
        return {}
    obj_dict = cryspy_object.get_dictionary()
    prepare_dictionary(obj_dict)
    dict_in_out: dict = {}
    rhochi_calc_chi_sq_by_dictionary(obj_dict, dict_in_out=dict_in_out)
    d_kept = {}
    for experiment in l_pd:
        dict_pd, dict_in_out_pd = obj_dict[experiment.get_name()], dict_in_out[experiment.get_name()]
        l_profile = [dict_phase["profile_pv"] for dict_phase in dict_in_out_pd.get("phases", {}).values()
                     if "profile_pv" in dict_phase]
        if len(l_profile) == 0:
            continue
        sigma = take_measured_signal(dict_pd)["signal_sigma"]
        rows = numpy.logical_not(dict_pd["excluded_points"]) & (sigma > 0.)
        column = dict_in_out_pd["lorentz_factor"][:, na] * numpy.concatenate(l_profile, axis=1)
        background_ttheta = dict_pd["background_ttheta"]
        order = numpy.argsort(background_ttheta)  # the points of the loop may be in any order
        basis = numpy.empty((int(numpy.count_nonzero(rows)), background_ttheta.size))
        basis[:, order] = calc_background_basis(dict_pd["ttheta"][rows], background_ttheta[order])
        inflation = calc_background_inflation(basis, column[rows], sigma[rows])
        flag = dict_pd["flags_background_intensity"] & (inflation > MAX_BACKGROUND_INFLATION)
        if numpy.any(flag):
            d_kept[experiment.data_name] = numpy.degrees(dict_pd["background_ttheta"][flag])
            logger.info("%s: background points at %s degrees kept in the profile matching (variance "
                        "inflation by the peaks above %g)", experiment.data_name,
                        ", ".join(f"{value:.2f}" for value in d_kept[experiment.data_name]),
                        MAX_BACKGROUND_INFLATION)
    return d_kept


def form_matching_preparation(cryspy_object: GlobalN, fixed_intensities: bool = False) -> Callable:
    """prepare_dictionary (see refine_by_rhochi) of the profile matching of
    all the powder patterns (pd, tof, pd2d): free intensities, or the fixed
    ones of their loops of peaks."""
    matching_mode = "fixed_intensities" if fixed_intensities else "refine_intensities"
    l_pd = [item for item in cryspy_object.items if isinstance(item, (Pd, TOF, Pd2d))]
    if len(l_pd) == 0:
        raise ValueError("Profile matching needs a powder experiment (pd, tof, pd2d).")

    def prepare_dictionary(obj_dict: dict):
        for experiment in l_pd:
            dict_pd = obj_dict[experiment.get_name()]
            dict_pd["matching_mode"] = matching_mode
            if fixed_intensities:
                dict_pd["matching_peaks"] = experiment.get_matching_peaks()
    return prepare_dictionary


def calc_profile_matching(cryspy_object: GlobalN, l_name: list[str] | None = None) -> dict:
    """The profile matching of the powder patterns (pd, tof, pd2d) without a refinement:
    the integrated intensities are fitted (>= 0) at the present cell, zero
    shift, background and peak shape, and pd_proc gets the fit (for the
    diagnosis of the profile). l_name: the names of the experiments
    (get_name) matched, the others are calculated from their model; None
    for all."""
    rhochi_check_items(cryspy_object)
    l_pd = [item for item in cryspy_object.items if isinstance(item, (Pd, TOF, Pd2d))
            and (l_name is None or item.get_name() in l_name)]

    def prepare_dictionary(obj_dict: dict):
        for experiment in l_pd:
            obj_dict[experiment.get_name()]["matching_mode"] = "refine_intensities"
    return calculate_by_rhochi(cryspy_object, prepare_dictionary=prepare_dictionary)


def rhochi_rietveld_refinement_with_parameters(
        cryspy_object: GlobalN,
        optimization_method: str = "least_squares", *, callback=None) -> dict:
    """Run refinement by RhoChi procedure with non-default parameters.

    callback (keyword-only, optional): see rhochi_rietveld_refinement.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals and the experiments.
    optimization_method : str, optional
        Minimization method: 'least_squares' (the default, the least squares
        of the residuals: a trust region of the Levenberg-Marquardt type),
        'BFGS', 'basinhopping' or other methods of scipy.optimize.minimize
        (https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html).
    """
    return refine_by_rhochi(
        cryspy_object, optimization_method=optimization_method, callback=callback)


def take_inversed_hessian_matrix(hess_inv) -> numpy.ndarray:
    """The inverse Hessian a minimizer gives, as a matrix: L-BFGS-B gives
    a linear operator (LbfgsInvHessProduct)."""
    if hasattr(hess_inv, "todense"):
        hess_inv = hess_inv.todense()
    return numpy.asarray(hess_inv, dtype=float)


def refine_by_rhochi(
        cryspy_object: GlobalN, optimization_method: str = "least_squares", *,
        callback=None, prepare_dictionary=None) -> dict:
    """Refinement of the marked parameters of the object by RhoChi, common to
    the procedures (rhochi_rietveld_refinement, rhochi_profile_matching).

    callback: see rhochi_rietveld_refinement. prepare_dictionary is called
    with the dictionary of the object before the refinement and before the
    estimation of the errors (rhochi_profile_matching sets the matching
    mode of the powder experiments in it).
    """

    # check object
    rhochi_check_items(cryspy_object)

    obj_dict = cryspy_object.get_dictionary()
    if prepare_dictionary is not None:
        prepare_dictionary(obj_dict)
    flag_scipy_refinements = True
    flag_stopped = False
    if flag_scipy_refinements:

        DICT_PARAMS["previous_arg"] = ()
        DICT_PARAMS["iteration"] = 0
        d_path, d_bound = take_dict_paths_and_bounds(cryspy_object, obj_dict)
        chi_sq, parameter_name, dict_in_out, res = rhochi_rietveld_refinement_by_dictionary(
            obj_dict, method=optimization_method, callback=_f_callback,
            progress_callback=callback, parameter_paths=d_path, parameter_bounds=d_bound)
        flag_stopped = bool(res.get("stopped", False))
        # paths as in the log of the refinement, in the order of parameter_name
        dict_out = {"chi_sq": chi_sq, "parameter_name": parameter_name,
                    "parameter_path": form_hessian_labels(parameter_name, d_path),
                    "stopped": flag_stopped,
                    "n_point": sum(n_point for _, n_point in take_experiment_results(dict_in_out).values())}
        covariance_ls = None
        if "hess_inv" in res.keys():
            hess_inv = take_inversed_hessian_matrix(res["hess_inv"])
            sigma_free = calc_sigma_by_inversed_hessian(hess_inv)
            # a parameter the residuals do not depend on has sigma 0 (no column of the Jacobian) and no correlation
            sigma_product = sigma_free[:, na] * sigma_free[na, :]
            correlation_matrix = numpy.divide(2. * hess_inv, sigma_product, out=numpy.zeros_like(hess_inv),
                                              where=sigma_product > 0.)
            dict_out["correlation_matrix"] = correlation_matrix
            if optimization_method.lower() == LEAST_SQUARES:
                # the Gauss-Newton covariance at the minimum (BFGS accumulates its matrix along its path)
                covariance_ls = (res["parameter_names_free"], hess_inv)
        # the sigmas come with the inverse Hessian (estimate_inversed_hessian_by_rhochi below)
        sigma_p = numpy.zeros((len(parameter_name),), dtype=float)
    else:
        chi_sq, delta_p, parameter_name, der_chi_sq, dder_chi_sq, dict_in_out = rhochi_lsq_by_dictionary(obj_dict)
        hessian = numpy.linalg.inv(dder_chi_sq)
        sigma_p = calc_sigma_by_inversed_hessian(hessian)
        correlation_matrix = 2. * hessian/(sigma_p[:, na]*sigma_p[na, :])
        sigma_p[numpy.isnan(sigma_p)] = 0.
        correlation_matrix[numpy.isnan(correlation_matrix)] = 0.
        dict_out = {"chi_sq": chi_sq, "parameter_name": parameter_name,"der_chi_sq":der_chi_sq,
            "dder_chi_sq": dder_chi_sq, "correlation_matrix": correlation_matrix}
    if flag_stopped:
        # sigmas of a stopped refinement are unknown: keep the previous ones
        cryspy_object.take_parameters_from_dictionary(obj_dict, l_parameter_name = None, l_sigma=None)
    else:
        cryspy_object.take_parameters_from_dictionary(obj_dict, l_parameter_name = parameter_name, l_sigma=sigma_p)
    cryspy_object.take_parameters_from_dictionary(dict_in_out, l_parameter_name = None, l_sigma=None)
    update_restraint_differences(cryspy_object)

    if flag_stopped:
        log_refined_parameters(cryspy_object)
        return dict_out
    logger.info("The sigmas are estimated by numerical second derivatives of chi_sq.")
    estimate_inversed_hessian_by_rhochi(cryspy_object, prepare_dictionary=prepare_dictionary,
                                        covariance_ls=covariance_ls)
    log_refined_parameters(cryspy_object)
    return dict_out


def report_refined_parameters(cryspy_object: GlobalN) -> str:
    """Lines " - path value ± sigma [mark]" of the refined parameters by their full paths.

    Paths such as "crystal_fe.atom_site[Fe1].occupancy". The refinement logs
    them, CrysPy Editor shows them when a file is opened.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals and the experiments.

    Returns
    -------
    str
        The lines; an empty string when nothing is refined.
    """
    ls_line = []
    for record in take_parameter_records(cryspy_object):
        if not record.flag_refinement:
            continue
        mark = str(getattr(record.item, f"{record.attribute:}_mark", ""))
        s_mark = f" [{mark:}]" if mark != "" else ""
        if is_number(record.value):
            s_value = f"{record.value:.5f} ± {record.sigma:.5f}"
        else:
            s_value = str(record.value)
        ls_line.append(f" - {record.path:} {s_value:}{s_mark:}")
    return "\n".join(ls_line)


def log_refined_parameters(cryspy_object: GlobalN):
    """Log the refined parameters by their full paths
    ('crystal_fe.atom_site[Fe1].occupancy'), with sigmas and marks."""
    report = report_refined_parameters(cryspy_object)
    if report == "":
        return
    logger.info("Optimal parameters:")
    for line in report.split("\n"):
        logger.info(line)


def rhochi_no_refinement(cryspy_object: GlobalN) -> dict:
    """Run calculations by RhoChi procedure.

    The calculated values of the experiments are written into the object;
    no parameter is refined.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals and the experiments.

    Returns
    -------
    dict
        "chi_sq" and "n_point" of all experiments.
    """
    check_experiments(cryspy_object)
    return calculate_by_rhochi(cryspy_object)


def calculate_by_rhochi(cryspy_object: GlobalN, *, prepare_dictionary=None) -> dict:
    """Calculation of the object by RhoChi without refinement, common to the
    procedures (rhochi_no_refinement, rhochi_profile_matching);
    prepare_dictionary: see refine_by_rhochi. Returns "chi_sq", "n_point"
    and "experiments": {name of the dictionary (pd_pnpd): (chi_sq, n_point)}."""
    flag_calc_analytical_derivatives = False
    flag_use_precalculated_data = False

    obj_dict = cryspy_object.get_dictionary()
    if prepare_dictionary is not None:
        prepare_dictionary(obj_dict)
    dict_in_out = {}

    chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter_names = rhochi_calc_chi_sq_by_dictionary(
        obj_dict,
        dict_in_out=dict_in_out,
        flag_use_precalculated_data=flag_use_precalculated_data,
        flag_calc_analytical_derivatives=flag_calc_analytical_derivatives,
    )

    cryspy_object.take_parameters_from_dictionary(obj_dict, l_parameter_name = None, l_sigma=None)
    cryspy_object.take_parameters_from_dictionary(dict_in_out, l_parameter_name = None, l_sigma=None)

    dict_out = {"chi_sq": chi_sq, "n_point": n_point, "experiments": take_experiment_results(dict_in_out)}
    return dict_out


def take_experiment_results(dict_in_out: dict) -> dict:
    """{name of the dictionary of an experiment (pd_pnpd): (chi_sq, n_point)}
    of the cache of a calculation or a refinement."""
    return {name: (value["chi_sq"], value["n_point"]) for name, value in dict_in_out.items()
            if isinstance(value, dict) and "chi_sq" in value}


DICT_PARAMS = {"previous_arg": (), "iteration": 0}

def _f_callback(*arg, d_info: dict = None) -> bool:
    flag_out = False
    res_x = arg[0]
    if len(DICT_PARAMS["previous_arg"]) != len(res_x):
        DICT_PARAMS["previous_arg"] = res_x
    else:
        DICT_PARAMS["iteration"] += 1
        diff = numpy.array(res_x, dtype=float) - numpy.array(DICT_PARAMS["previous_arg"], dtype=float)
        shift = numpy.sqrt(numpy.square(diff).sum()) * 100
        logger.info(f"Average shift of parameters is {shift:.5f} ({DICT_PARAMS['iteration']:}).", extra=PROGRESS)
        DICT_PARAMS["previous_arg"] = res_x
    return flag_out


def form_hessian_labels(parameter_names, parameter_paths: dict = None) -> list:
    """Labels of the parameters of the inversed Hessian matrix.

    The label is the path of the parameter as in the log of the refinement
    ('crystal_fe.atom_site[Fe1].occupancy'). A parameter without a known
    path keeps the old label 'fe,atom_occupancy,(0,)'. Spaces are removed:
    the labels are separated by spaces in the rcif text of the matrix.
    """
    l_label = []
    for way in parameter_names:
        way_sh = (way[0], way[1], tuple(int(hh) for hh in way[2]))
        if parameter_paths is not None and way_sh in parameter_paths:
            label = parameter_paths[way_sh]
        else:
            l_h = str(way_sh[0]).split("_")
            s_1 = "_".join(l_h[1:]) if len(l_h) > 1 else l_h[0]
            l_h = str(way_sh[1]).split("_")
            s_2 = "_".join(l_h[1:]) if len(l_h) > 1 else l_h[0]
            label = f"{s_1:},{s_2:},{way_sh[2]:}"
        l_label.append("".join(str(label).split()))
    return l_label


def rhochi_inversed_hessian(global_object: GlobalN):
    """Estimate inversed Hessian matrix.

    The matrix of the refined parameters is found by numerical
    derivatives of chi_sq (with steps of 1 % of the values first, then with
    the sigmas they give) and added to the object (inversed_hessian);
    the sigmas of the parameters are the square roots of twice its
    diagonal (the covariance is twice the inverse Hessian of chi_sq).

    Parameters
    ----------
    global_object : GlobalN
        The object with the refined parameters.
    """
    return estimate_inversed_hessian_by_rhochi(global_object)


def take_way_key(way) -> tuple:
    """(block name, key, index as a tuple of int) of a parameter of the dictionaries."""
    return (way[0], way[1], tuple(int(hh) for hh in numpy.atleast_1d(way[2])))


def take_covariance_in_order(covariance: tuple, names_free: list) -> numpy.ndarray | None:
    """The matrix of covariance = (names, inverse Hessian of chi_sq) with the
    rows and columns in the order of names_free; None when they name other
    parameters."""
    l_key = [take_way_key(way) for way in covariance[0]]
    l_key_free = [take_way_key(way) for way in names_free]
    if sorted(l_key) != sorted(l_key_free):
        return None
    l_index = [l_key.index(key) for key in l_key_free]
    return numpy.asarray(covariance[1], dtype=float)[numpy.ix_(l_index, l_index)]


def estimate_free_inversed_hessian(tempfunc, param_0: list, hess_inv_ls: numpy.ndarray | None = None):
    """Inverse Hessian of chi_sq (tempfunc) at the free parameters param_0
    by finite differences whose steps are the sigmas: of the least squares
    (hess_inv_ls, their inverse Hessian pinv(2 J^T J), taken when the
    estimate is not positive definite), otherwise of a first estimate with
    steps of 1 %. None when the Hessian is singular."""
    if hess_inv_ls is not None:
        hess_inv = estimate_inversed_hessian_matrix(
            tempfunc, param_0, steps=calc_sigma_by_inversed_hessian(hess_inv_ls))[0]
        if hess_inv is None or not is_positive_definite(hess_inv):
            logger.info("The numerical inverse Hessian is not positive definite: the sigmas and the correlations "
                        "are those of the least squares.")
            return hess_inv_ls
        return hess_inv
    hess_inv = estimate_inversed_hessian_matrix(tempfunc, param_0)[0]
    if hess_inv is None or not is_positive_definite(hess_inv):
        return hess_inv
    # steps of 1 % are too large for a cell length: again with the sigmas found
    hess_inv_2 = estimate_inversed_hessian_matrix(
        tempfunc, param_0, steps=calc_sigma_by_inversed_hessian(hess_inv))[0]
    return hess_inv_2 if hess_inv_2 is not None and is_positive_definite(hess_inv_2) else hess_inv


def estimate_inversed_hessian_by_rhochi(global_object: GlobalN, *, prepare_dictionary=None,
                                        covariance_ls: tuple | None = None):
    """Inversed Hessian matrix by numerical derivatives, common to the
    procedures; prepare_dictionary: see refine_by_rhochi. covariance_ls:
    (names of the free parameters, inverse Hessian of chi_sq) of a
    least-squares refinement: its sigmas are the steps of the derivatives
    (estimate_free_inversed_hessian)."""
    if global_object.is_attribute("inversed_hessian"):
        global_object.items.remove(global_object.inversed_hessian)

    global_dict = global_object.get_dictionary()

    flag_calc_analytical_derivatives = False
    flag_use_precalculated_data = False

    obj_dict = global_object.get_dictionary()
    if prepare_dictionary is not None:
        prepare_dictionary(global_dict)
        prepare_dictionary(obj_dict)
    dict_in_out = {}
    # paths are found before the values in global_dict are changed
    d_path = take_dict_paths(global_object, global_dict)

    chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter_names = rhochi_calc_chi_sq_by_dictionary(
        obj_dict,
        dict_in_out=dict_in_out,
        flag_use_precalculated_data=flag_use_precalculated_data,
        flag_calc_analytical_derivatives=flag_calc_analytical_derivatives,
    )

    set_restraints_scale(global_dict, chi_sq, n_point)
    # constrained parameters (equal marks, constraint loop) follow the free ones
    names_free, names_dep, matrix_m, vector_c = split_parameters_by_constraints(
        global_dict, parameter_names)
    param_0 = [global_dict[way[0]][way[1]][way[2]] for way  in names_free]

    flag_use_precalculated_data = True
    def tempfunc(l_param):
        for way, param in zip(names_free, l_param):
            global_dict[way[0]][way[1]][way[2]] = param
        set_dependent_parameters(global_dict, names_dep, matrix_m, vector_c, l_param)
        chi_sq = rhochi_calc_chi_sq_by_dictionary(
            global_dict,
            dict_in_out=dict_in_out,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)[0]
        # restraints narrow the errors as they narrow the minimum
        return chi_sq + calc_punishment_function(global_dict)

    hess_inv_ls = None if covariance_ls is None else take_covariance_in_order(covariance_ls, names_free)
    hess_inv = estimate_free_inversed_hessian(tempfunc, param_0, hess_inv_ls)
    if (hess_inv is None) or numpy.all(hess_inv == numpy.zeros_like(hess_inv)):
        return
    if len(names_dep) > 0:
        # covariance of all parameters: p = J p_free
        jacobian = numpy.zeros((len(parameter_names), len(names_free)), dtype=float)
        for i_name, name in enumerate(parameter_names):
            if name in names_free:
                jacobian[i_name, names_free.index(name)] = 1.
            else:
                jacobian[i_name] = matrix_m[names_dep.index(name)]
        hess_inv = jacobian.dot(hess_inv).dot(jacobian.transpose())
    corr_matrix, sigmas = inversed_hessian_to_correlation(hess_inv)
    global_object.take_parameters_from_dictionary(
        global_dict, l_parameter_name = parameter_names, l_sigma=sigmas)

    # the order of the log of the refinement ('Optimal parameters')
    l_label = form_hessian_labels(parameter_names, d_path)
    l_undetermined = [label for label, sigma in zip(l_label, sigmas) if sigma == 0.]
    if l_undetermined:
        logger.warning("chi_sq does not depend on %s: the sigma is 0, fix it or change the range.",
                       ", ".join(l_undetermined))
    l_path = list(d_path.values())
    l_order = sorted(range(len(l_label)), key=lambda ind: (
        l_path.index(l_label[ind]) if l_label[ind] in l_path else len(l_path), ind))
    l_label = [l_label[ind] for ind in l_order]
    hess_inv = hess_inv[l_order, :][:, l_order]

    inv_hessian = InversedHessian()
    inv_hessian.set_labels(l_label)
    inv_hessian.set_inversed_hessian(hess_inv)
    inv_hessian.form_inversed_hessian()
    inv_hessian.form_object()

    global_object.add_items([inv_hessian, ])

    return inv_hessian
