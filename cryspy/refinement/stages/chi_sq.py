"""Parts of chi_sq shared by every kind of experiment: the refined
parameters of a dictionary (data block) with their names, and chi_sq of the
difference of the signals for the two polarizations of the beam, chi_sq
of a powder pattern.

A parameter is named by a "way" into the dictionaries of the refinement:
(type name of the block, key, ..., index in the array), e.g.
("crystal_fe", "atom_fract_xyz", (0, 1)).
"""
import numpy

from cryspy.numerics.agreement_factors import calc_chi_sq_by_signal


def get_flags(obj_dict: dict) -> dict:
    """{way without the type name: refinement flags} of every refined array
    of a dictionary and of the dictionaries inside it: key ``flags_<name>``
    gives (name, ) or (key of the inner dictionary, name)."""
    dict_out_refinement = {}
    for key in obj_dict.keys():
        if key.startswith("flags_"):
            label = key[key.find("_")+1:]
            flags = obj_dict[key]
            if numpy.any(flags):
                dict_out_refinement[(label, )] = flags
        if isinstance(obj_dict[key], dict):
            data_dict = obj_dict[key]
            for key_2 in data_dict.keys():
                if key_2.startswith("flags_"):
                    label_2 = key_2[key_2.find("_")+1:]
                    flags_2 = data_dict[key_2]
                    if numpy.any(flags_2):
                        dict_out_refinement[(key, label_2)] = flags_2
    return dict_out_refinement


def take_way_names(type_name: str, way: tuple, flags) -> list:
    """Names of the refined elements of one array: (type name, ) + way +
    (index of the element, ) for every true flag, in the order of the
    elements."""
    ind_1d = numpy.atleast_1d(numpy.argwhere(flags))
    return [(type_name, ) + way + (tuple(ind_1d[ind, :]), ) for ind in range(ind_1d.shape[0])]


def take_parameter_names(obj_dict: dict) -> list:
    """Names of all refined parameters of a dictionary (data block), in the
    order of get_flags."""
    l_name = []
    for way, flags in get_flags(obj_dict).items():
        l_name.extend(take_way_names(obj_dict["type_name"], way, flags))
    return l_name


def calc_chi_sq_of_difference(signal_exp_plus, signal_exp_minus, signal_plus, signal_minus,
                              flag_skip_nan: bool = False, l_residual: list | None = None) -> tuple:
    """chi_sq and the number of points of the difference of the signals of
    the two polarizations (up - down).

    Parameters
    ----------
    signal_exp_plus, signal_exp_minus : numpy.ndarray
        (2, ...) measured signal and its sigma for each polarization.
    signal_plus, signal_minus : numpy.ndarray
        (...) calculated signals (the background cancels in the difference).
    flag_skip_nan : bool
        Leave out the points where the measured difference is not a number
        (the points of a 2D pattern without data).
    l_residual : list, optional
        The residuals are appended to it (calc_chi_sq_by_signal).

    Returns
    -------
    (float, int)
        chi_sq and the number of points; the sigma of the difference is the
        square root of the sum of the squared sigmas.
    """
    signal_exp_diff = signal_exp_plus[0] - signal_exp_minus[0]
    signal_sigma_diff = numpy.sqrt(numpy.square(signal_exp_plus[1]) + numpy.square(signal_exp_minus[1]))
    signal_diff = signal_plus - signal_minus
    if not flag_skip_nan:
        chi_sq = calc_chi_sq_by_signal(signal_exp_diff, signal_sigma_diff, signal_diff, l_residual=l_residual)[0]
        return chi_sq, signal_exp_diff.shape[0]
    in_points = numpy.logical_not(numpy.isnan(signal_exp_diff))
    chi_sq = calc_chi_sq_by_signal(signal_exp_diff, signal_sigma_diff, signal_diff, included_points=in_points,
                                   l_residual=l_residual)[0]
    return chi_sq, numpy.sum(in_points)


def take_measured_signal(dict_exp: dict, dict_in_out: dict = None) -> dict:
    """Measured signal of a powder pattern (pd, pd2d, tof) and which parts
    of chi_sq it gives: the sum of the two polarizations (or the
    unpolarized signal) and their difference.

    Parameters
    ----------
    dict_exp : dict
        Dictionary of the experiment: ``signal_exp`` (2, ...) or
        ``signal_exp_plus`` and ``signal_exp_minus`` (2, ...), the signal
        and its sigma; optional ``flag_chi_sq_sum`` and
        ``flag_chi_sq_difference`` (True by default) for polarized data.
    dict_in_out : dict, optional
        The measured signals are written into it.

    Returns
    -------
    dict
        "flag_chi_sq_sum", "flag_chi_sq_difference"; "signal_exp" and
        "signal_sigma" (...) of the sum (or of the unpolarized signal);
        "signal_exp_plus", "signal_exp_minus" (2, ...) or None.
    """
    if ("signal_exp_plus" in dict_exp) and ("signal_exp_minus" in dict_exp):
        signal_exp_plus, signal_exp_minus = dict_exp["signal_exp_plus"], dict_exp["signal_exp_minus"]
        if dict_in_out is not None:
            dict_in_out["signal_exp_plus"] = signal_exp_plus
            dict_in_out["signal_exp_minus"] = signal_exp_minus
        return {
            "flag_chi_sq_sum": dict_exp.get("flag_chi_sq_sum", True),
            "flag_chi_sq_difference": dict_exp.get("flag_chi_sq_difference", True),
            "signal_exp": signal_exp_plus[0] + signal_exp_minus[0],
            "signal_sigma": numpy.sqrt(numpy.square(signal_exp_plus[1]) + numpy.square(signal_exp_minus[1])),
            "signal_exp_plus": signal_exp_plus, "signal_exp_minus": signal_exp_minus}
    if dict_in_out is not None:
        dict_in_out["signal_exp"] = dict_exp["signal_exp"]
    return {
        "flag_chi_sq_sum": True, "flag_chi_sq_difference": False,
        "signal_exp": dict_exp["signal_exp"][0], "signal_sigma": dict_exp["signal_exp"][1],
        "signal_exp_plus": None, "signal_exp_minus": None}


def calc_chi_sq_of_pattern(measured: dict, signal_plus, signal_minus, signal_background, excluded_points,
                           flag_skip_nan: bool = False, flag_signal_model: bool = False,
                           l_residual: list | None = None) -> tuple:
    """chi_sq of a powder pattern (pd, pd2d, tof): of the sum of the two
    polarizations (or of the unpolarized signal) without the excluded
    points, and of their difference (all points).

    Parameters
    ----------
    measured : dict
        Measured signal (take_measured_signal).
    signal_plus, signal_minus, signal_background : numpy.ndarray
        (...) calculated signals of the two polarizations (halves of the
        unpolarized one) and the background.
    excluded_points : numpy.ndarray
        (...) True for the points left out of the sum.
    flag_skip_nan : bool
        Leave out the points without data (NaN; 2D patterns).
    flag_signal_model : bool
        Give the derivatives of chi_sq of the sum over its model.
    l_residual : list, optional
        The residuals of the sum and of the difference are appended to it
        (calc_chi_sq_by_signal).

    Returns
    -------
    (float, int, dict)
        chi_sq (1e30 for NaN), the number of points, and the derivatives of
        chi_sq of the sum (calc_chi_sq_by_signal; empty without the sum).
    """
    chi_sq, n_point, dder_sum = 0., 0, {}
    if measured["flag_chi_sq_sum"]:
        in_points = numpy.logical_not(excluded_points)
        if flag_skip_nan:
            in_points = numpy.logical_and(in_points, numpy.logical_not(numpy.isnan(measured["signal_exp"])))
        chi_sq_sum, dder_sum = calc_chi_sq_by_signal(
            measured["signal_exp"], measured["signal_sigma"], signal_plus + signal_minus + signal_background,
            included_points=in_points, flag_signal_model=flag_signal_model, l_residual=l_residual)
        chi_sq += chi_sq_sum
        n_point += numpy.sum(in_points)
    if measured["flag_chi_sq_difference"]:
        chi_sq_diff, n_point_diff = calc_chi_sq_of_difference(
            measured["signal_exp_plus"], measured["signal_exp_minus"], signal_plus, signal_minus,
            flag_skip_nan=flag_skip_nan, l_residual=l_residual)
        chi_sq += chi_sq_diff
        n_point += n_point_diff
    if numpy.isnan(chi_sq):
        chi_sq = 1e30
    return chi_sq, n_point, dder_sum


def collect_parameter_derivatives(obj_dict: dict, l_dder_signal: list, shape_point: tuple) -> tuple:
    """Derivatives of one or more calculated signals over the refined
    parameters of a dictionary (data block), in the order of
    take_parameter_names: the elements of every array with true
    ``flags_<name>``.

    Parameters
    ----------
    obj_dict : dict
        Dictionary with the arrays and their ``flags_<name>`` (get_flags).
    l_dder_signal : list of dict
        For every signal {name of an array: (*shape_point, *shape of the
        array) derivative of the signal over every element of the array}.
        An array in some of the dictionaries only has zero derivatives of
        the other signals; an array in none of them has NaN (no analytical
        derivative).
    shape_point : tuple
        Shape of the signals.

    Returns
    -------
    l_dder : list of numpy.ndarray
        (*shape_point, n_parameter) for every signal.
    l_parameter_name : list
        Names of the parameters (take_way_names).
    """
    index_point = (slice(None), ) * len(shape_point)
    l_parameter_name, l_l_part = [], [[] for _ in l_dder_signal]
    for way, flags in get_flags(obj_dict).items():
        way_name = take_way_names(obj_dict["type_name"], way, flags)
        l_parameter_name.extend(way_name)
        l_known = [dder[way[0]][index_point + (flags, )] if way[0] in dder else None for dder in l_dder_signal]
        known = next((part for part in l_known if part is not None), None)
        if known is None:
            unknown = numpy.full(shape_point + (len(way_name), ), numpy.nan, dtype=float)
        for l_part, part in zip(l_l_part, l_known):
            if part is None:
                part = unknown if known is None else numpy.zeros_like(known)
            l_part.append(part)
    l_dder = [numpy.concatenate(l_part, axis=-1) if l_part else numpy.zeros(shape_point + (0, ), dtype=float)
              for l_part in l_l_part]
    return l_dder, l_parameter_name


def form_unknown_derivatives(l_obj_dict: list, flag_calc_analytical_derivatives: bool) -> tuple:
    """Derivatives of chi_sq over the refined parameters of the dictionaries
    (an experiment and its crystals) when they are not calculated: NaN
    (unknown, not zero, so that nothing takes chi_sq for independent of
    them) with flag_calc_analytical_derivatives, else zero.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray, list)
        (n_parameter, ), (n_parameter, n_parameter) and the names of the
        parameters (take_parameter_names of every dictionary in turn).
    """
    l_parameter_name = []
    for obj_dict in l_obj_dict:
        l_parameter_name.extend(take_parameter_names(obj_dict))
    fill = numpy.nan if flag_calc_analytical_derivatives else 0.
    n_parameter = len(l_parameter_name)
    return (numpy.full((n_parameter, ), fill, dtype=float),
            numpy.full((n_parameter, n_parameter), fill, dtype=float), l_parameter_name)


def form_residual(l_residual: list) -> numpy.ndarray:
    """The residuals of an experiment collected by calc_chi_sq_by_signal
    (l_residual), one flat array (n_residual,)."""
    if len(l_residual) == 0:
        return numpy.zeros((0,), dtype=float)
    return numpy.concatenate(l_residual)
