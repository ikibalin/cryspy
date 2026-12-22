"""Multistart refinement (rhochi_multistart): a deeper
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
