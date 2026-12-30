"""Multistart refinement (rhochi_multistart, tool refine_multistart): a deeper
minimum of chi_sq from quasi-random start values, the meaning of the
parameters not used."""
import os

import cryspy

F_HOTI = os.path.join(os.path.dirname(__file__), "HoTi_single_test", "main.rcif")


def load_in_local_minimum():
    """Flip ratios of Ho2Ti2O7 with the Cani tensor of Ho started at
    chi_11 = 0.51, chi_12 = 0.205: the refinement stops at chi_sq/n near
    1040 (chi_11 0.25, chi_12 0.17), the model of main.rcif (chi_11 =
    3.329, chi_12 = 3.254) gives 12."""
    obj = cryspy.load_file(F_HOTI)
    call = cryspy.call_assistant_tool
    call(obj, "fix_parameters", {})
    item = obj.crystal_ho2ti2o7.atom_site_susceptibility["Ho1"]
    item.chi_11, item.chi_12 = 0.51, 0.205
    call(obj, "refine_parameters", {"pattern": "atom_site_susceptibility"})
    return obj, item


def test_refinement_stops_in_the_local_minimum():
    obj, item = load_in_local_minimum()
    result = cryspy.call_assistant_tool(obj, "refine", {})
    assert result["metrics"]["chi_sq_per_n"] > 500., result["text"]
    assert item.chi_11 < 1.
    text = cryspy.call_assistant_tool(obj, "diagnose_fit", {})["text"]
    assert "- LOCAL_MINIMUM_POSSIBLE:" in text and "refine_multistart" in text


def test_multistart_finds_the_deeper_minimum():
    obj, item = load_in_local_minimum()
    result = cryspy.rhochi_multistart(obj, n_start=64, n_local=4)
    d_multistart = result["multistart"]
    assert d_multistart["deeper"]
    assert abs(item.chi_11 - 3.329) < 0.05 and abs(item.chi_12 - 3.254) < 0.05
    assert item.chi_11_sigma > 0.
    l_minimum = d_multistart["minima"]
    assert l_minimum[0]["chi_sq_per_n"] < 20. < 500. < l_minimum[-1]["chi_sq_per_n"]
    assert d_multistart["parameter_path"] == ["crystal_ho2ti2o7.atom_site_susceptibility[Ho1].chi_11",
                                              "crystal_ho2ti2o7.atom_site_susceptibility[Ho1].chi_12"]
    # the values in the units of the object, not of the dictionary
    assert abs(l_minimum[0]["parameter_values"][0] - item.chi_11) < 0.01


def test_tool_reports_the_minima_and_ends_the_hint():
    obj, item = load_in_local_minimum()
    call = cryspy.call_assistant_tool
    call(obj, "refine", {})
    result = call(obj, "refine_multistart", {})
    text = result["text"]
    assert "A deeper minimum is found and kept" in text, text
    assert "atom_site_susceptibility[Ho1].chi_11: 0.25" in text
    assert "<- kept" in text and "(the usual refinement)" in text
    assert result["metrics"]["chi_sq_per_n_change"] < -0.9
    assert result["metrics"]["multistart"]["deeper"]
    # at the deepest minimum the misfit is of the model: the hint is not repeated
    assert "LOCAL_MINIMUM_POSSIBLE" not in call(obj, "diagnose_fit", {})["text"]
    result = call(obj, "refine_multistart", {"n_local": 2})
    assert "No deeper minimum" in result["text"], result["text"]
    call(obj, "undo_refinement", {})
    call(obj, "undo_refinement", {})
    assert item.chi_11 < 1.
