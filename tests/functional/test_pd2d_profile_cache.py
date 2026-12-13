"""The peak profile of a 2D powder pattern is reused between refinement steps.

The profile was kept in the dictionary of the phase but looked for in the
dictionary of the experiment, so it was calculated again at every step. A
step that changes nothing the profile depends on takes it from dict_in_out
now; a refined phase parameter IG changes the profile and recalculates it.
Without dict_in_out the calculation failed on its first entry.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.refinement.experiments import pd2d as rhochi_pd2d

F_NAME = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "Fe3O4_150K_6T_powder_2d_test", "Fe3O4_150K_6.0T.rcif")


def take_dictionaries():
    obj = cryspy.file_to_globaln(F_NAME)
    obj.fix_variables()
    global_dict = obj.get_dictionary()
    dict_pd2d = [value for key, value in global_dict.items() if key.startswith("pd2d_")][0]
    dict_crystals = [value for key, value in global_dict.items() if key.startswith("crystal_")]
    return dict_pd2d, dict_crystals


def test_profile_taken_from_cache(monkeypatch):
    dict_pd2d, dict_crystals = take_dictionaries()
    n_call = []
    calc_profile = rhochi_pd2d.calc_profile_pseudo_voigt_2d

    def counted(*args, **kwargs):
        n_call.append(1)
        return calc_profile(*args, **kwargs)

    monkeypatch.setattr(rhochi_pd2d, "calc_profile_pseudo_voigt_2d", counted)
    dict_in_out = {}
    chi_sq_1 = rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(
        dict_pd2d, dict_crystals, dict_in_out=dict_in_out)[0]
    n_first = len(n_call)
    assert n_first > 0
    chi_sq_2 = rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(
        dict_pd2d, dict_crystals, dict_in_out=dict_in_out, flag_use_precalculated_data=True)[0]
    assert len(n_call) == n_first
    assert chi_sq_2 == pytest.approx(chi_sq_1, rel=1e-12)


def test_refined_ig_recalculates_profile():
    dict_pd2d, dict_crystals = take_dictionaries()
    dict_in_out = {}
    rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(dict_pd2d, dict_crystals, dict_in_out=dict_in_out)

    dict_pd2d["phase_ig"] = numpy.array(dict_pd2d["phase_ig"], dtype=float) + 0.05
    dict_pd2d["flags_phase_ig"] = numpy.ones_like(dict_pd2d["flags_phase_ig"], dtype=bool)
    chi_sq_cached = rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(
        dict_pd2d, dict_crystals, dict_in_out=dict_in_out, flag_use_precalculated_data=True)[0]
    chi_sq_fresh = rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(
        dict_pd2d, dict_crystals, dict_in_out={})[0]
    assert chi_sq_cached == pytest.approx(chi_sq_fresh, rel=1e-12)


def test_without_dict_in_out():
    dict_pd2d, dict_crystals = take_dictionaries()
    chi_sq = rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(dict_pd2d, dict_crystals)[0]
    chi_sq_with_dict = rhochi_pd2d.calc_chi_sq_for_pd2d_by_dictionary(
        dict_pd2d, dict_crystals, dict_in_out={})[0]
    assert chi_sq == pytest.approx(chi_sq_with_dict, rel=1e-12)
