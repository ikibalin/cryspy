"""Parts of chi_sq shared by every kind of experiment: the refined
parameters of a dictionary (data block) with their names, and chi_sq of the
difference of the signals for the two polarizations of the beam.

A parameter is named by a "way" into the dictionaries of the refinement:
(type name of the block, key, ..., index in the array), e.g.
("crystal_fe", "atom_fract_xyz", (0, 1)).
"""
import numpy

from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal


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
                              flag_skip_nan: bool = False) -> tuple:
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
        chi_sq = calc_chi_sq_by_signal(signal_exp_diff, signal_sigma_diff, signal_diff)[0]
        return chi_sq, signal_exp_diff.shape[0]
    in_points = numpy.logical_not(numpy.isnan(signal_exp_diff))
    chi_sq = calc_chi_sq_by_signal(signal_exp_diff, signal_sigma_diff, signal_diff, included_points=in_points)[0]
    return chi_sq, numpy.sum(in_points)
