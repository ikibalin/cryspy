"""March-Dollase texture of several phases of a time-of-flight pattern:
every phase takes its own row."""
import copy
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.procedure_rhochi.rhochi_tof import calc_chi_sq_for_tof_by_dictionary

FILE_CECUAL = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
    "rhochi_unpolarized_tof_powder_CeCuAl", "rhochi_unpolarized_tof_powder_CeCuAl.rcif")


def take_two_textured_phases(l_g1: list) -> tuple:
    """CeCuAl twice (phases a and b, half of the scale each) with the
    texture parameters G1 of l_g1."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(FILE_CECUAL).get_dictionary()
    dict_tof = global_dict["tof_tof1"]
    dict_crystal_a = global_dict["crystal_cecual"]
    dict_crystal_a["name"] = "a"
    dict_crystal_b = copy.deepcopy(dict_crystal_a)
    dict_crystal_b["name"] = "b"
    for key in ("phase_scale", "phase_ig", "flags_phase_scale", "flags_phase_ig"):
        dict_tof[key] = numpy.concatenate([dict_tof[key], dict_tof[key]])
    dict_tof["phase_scale"] = 0.5 * dict_tof["phase_scale"]
    dict_tof["phase_name"] = numpy.array(["a", "b"])
    dict_tof["texture_name"] = numpy.array(["a", "b"])
    dict_tof["texture_g1"] = numpy.array(l_g1, dtype=float)
    dict_tof["texture_g2"] = numpy.array([0.2, 0.2])
    dict_tof["texture_axis"] = numpy.array([[0., 0.], [0., 0.], [1., 1.]])
    dict_tof["flags_texture_g1"] = numpy.zeros(2, dtype=bool)
    dict_tof["flags_texture_g2"] = numpy.zeros(2, dtype=bool)
    dict_tof["flags_texture_axis"] = numpy.zeros((3, 2), dtype=bool)
    return dict_tof, [dict_crystal_a, dict_crystal_b]


def test_each_phase_takes_its_texture():
    """The second phase took its row from the arrays already cut to the
    row of the first one (IndexError). With the same texture for both,
    the pattern is that of one phase with the whole scale; swapping two
    different textures between the identical phases keeps it."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dict_tof, l_crystal = take_two_textured_phases([0.9, 0.9])
        dict_in_out = {}
        calc_chi_sq_for_tof_by_dictionary(dict_tof, l_crystal, dict_in_out=dict_in_out)
        signal_same = dict_in_out["signal_plus"] + dict_in_out["signal_minus"]
        signal_a = dict_in_out["dict_in_out_a"]["signal_plus"]
        assert numpy.allclose(signal_same, 4. * signal_a, rtol=1e-12)

        dict_in_out_1, dict_in_out_2 = {}, {}
        calc_chi_sq_for_tof_by_dictionary(*take_two_textured_phases([0.8, 1.1]), dict_in_out=dict_in_out_1)
        calc_chi_sq_for_tof_by_dictionary(*take_two_textured_phases([1.1, 0.8]), dict_in_out=dict_in_out_2)
    assert numpy.allclose(dict_in_out_1["signal_plus"], dict_in_out_2["signal_plus"], rtol=1e-12)
    assert not numpy.allclose(dict_in_out_1["dict_in_out_a"]["signal_plus"],
                              dict_in_out_2["dict_in_out_a"]["signal_plus"], rtol=1e-3)


if __name__ == "__main__":
    pytest.main([__file__])
