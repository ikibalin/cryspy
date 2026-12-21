"""Extinction of the crystallites of a powder (pd, tof, pd2d).

The category extinction (gauss, lorentz: radius and mosaicity; qani: q_ij)
was read in powder experiments but not used. It weakens the strong
reflections now, on copies of the intensities: the cache of the phase
keeps the intensities without extinction.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.refinement.experiments.pd import calc_chi_sq_for_pd_by_dictionary
from cryspy.refinement.experiments.pd2d import calc_chi_sq_for_pd2d_by_dictionary
from cryspy.refinement.experiments.tof import calc_chi_sq_for_tof_by_dictionary

DIR = os.path.dirname(os.path.abspath(__file__))
EXPERIMENTS = {
    "pd": (os.path.join(DIR, "sycos_sysin", "LaB6.rcif"), calc_chi_sq_for_pd_by_dictionary),
    "tof": (os.path.join(DIR, "test_tof", "model_pV.rcif"), calc_chi_sq_for_tof_by_dictionary),
    "pd2d": (os.path.join(DIR, "Fe3O4_150K_6T_powder_2d_test", "Fe3O4_150K_6.0T.rcif"),
             calc_chi_sq_for_pd2d_by_dictionary),
}


def take_dictionaries(kind: str):
    obj = cryspy.file_to_globaln(EXPERIMENTS[kind][0])
    obj.fix_variables()
    global_dict = obj.get_dictionary()
    dict_exp = [value for key, value in global_dict.items() if key.startswith(kind + "_")][0]
    dict_crystals = [value for key, value in global_dict.items() if key.startswith("crystal_")]
    return dict_exp, dict_crystals


def set_sphere_extinction(dict_exp: dict, radius: float, flag_radius: bool = False):
    dict_exp["extinction_model"] = "gauss"
    dict_exp["extinction_radius"] = numpy.array([radius], dtype=float)
    dict_exp["extinction_mosaicity"] = numpy.array([10.], dtype=float)
    dict_exp["flags_extinction_radius"] = numpy.array([flag_radius], dtype=bool)
    dict_exp["flags_extinction_mosaicity"] = numpy.array([False], dtype=bool)


def calc_signal(kind: str, dict_exp: dict, dict_crystals: list, dict_in_out: dict,
                flag_use_precalculated_data: bool = False):
    result = EXPERIMENTS[kind][1](dict_exp, dict_crystals, dict_in_out=dict_in_out,
                                  flag_use_precalculated_data=flag_use_precalculated_data)
    return numpy.asarray(dict_in_out["signal_plus"]) + numpy.asarray(dict_in_out["signal_minus"]), result


@pytest.mark.parametrize("kind", ["pd", "tof", "pd2d"])
def test_extinction_weakens_the_pattern_and_keeps_the_cache(kind):
    dict_exp, dict_crystals = take_dictionaries(kind)
    dict_in_out = {}
    signal_0, result_0 = calc_signal(kind, dict_exp, dict_crystals, dict_in_out)

    set_sphere_extinction(dict_exp, radius=20., flag_radius=True)
    signal_ext, result_ext = calc_signal(kind, dict_exp, dict_crystals, dict_in_out,
                                         flag_use_precalculated_data=True)
    assert numpy.all(numpy.isfinite(signal_ext))
    assert numpy.nansum(signal_ext) < 0.95 * numpy.nansum(signal_0)
    assert numpy.all(signal_ext <= signal_0 * (1. + 1e-9) + 1e-9)
    assert any(name[1] == "extinction_radius" for name in result_ext.parameter_names)

    # the cached intensities are the ones without extinction
    dict_exp["extinction_model"] = "none"
    signal_1, result_1 = calc_signal(kind, dict_exp, dict_crystals, dict_in_out,
                                     flag_use_precalculated_data=True)
    assert numpy.allclose(signal_1, signal_0, rtol=1e-10, equal_nan=True)
    assert result_1.chi_sq == pytest.approx(result_0.chi_sq, rel=1e-10)


def test_small_crystallites_change_nothing():
    dict_exp, dict_crystals = take_dictionaries("pd")
    signal_0 = calc_signal("pd", dict_exp, dict_crystals, {})[0]
    set_sphere_extinction(dict_exp, radius=1e-4)
    signal_ext = calc_signal("pd", dict_exp, dict_crystals, {})[0]
    assert numpy.allclose(signal_ext, signal_0, rtol=1e-8)


def test_qani_of_powder():
    dict_exp, dict_crystals = take_dictionaries("pd")
    signal_0 = calc_signal("pd", dict_exp, dict_crystals, {})[0]
    dict_exp["extinction_model"] = "qani"
    for name in ("q_hh", "q_kk", "q_ll", "q_hk", "q_hl", "q_kl"):
        value = 20. if name in ("q_hh", "q_kk", "q_ll") else 0.
        dict_exp[f"extinction_{name}"] = numpy.array([value], dtype=float)
        dict_exp[f"flags_extinction_{name}"] = numpy.array([False], dtype=bool)
    signal_ext = calc_signal("pd", dict_exp, dict_crystals, {})[0]
    assert numpy.all(numpy.isfinite(signal_ext))
    assert numpy.sum(signal_ext) < 0.95 * numpy.sum(signal_0)
