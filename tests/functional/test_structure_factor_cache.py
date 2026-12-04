"""The structure factors kept for the next call (flag_use_precalculated_data)
follow every refined parameter that changes them."""
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.A_functions_base.structure_factor import calc_f_nucl_by_dictionary

DIR_EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples")
FILE_PBSO4 = os.path.join(DIR_EXAMPLES, "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif")


def take_crystal_dictionary() -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(FILE_PBSO4).get_dictionary()
    dict_crystal = [block for name, block in global_dict.items() if name.startswith("crystal_")][0]
    for key in dict_crystal.keys():
        if key.startswith("flags_"):
            dict_crystal[key] = numpy.zeros_like(dict_crystal[key], dtype=bool)
    return dict_crystal


@pytest.mark.parametrize("key", ["atom_occupancy", "atom_b_iso", "unit_cell_parameters"])
def test_nuclear_structure_factor_follows_a_parameter_refined_alone(key):
    """With only the occupancy refined the kept f_asym was taken: the
    structure factor did not change with the occupancy."""
    dict_crystal = take_crystal_dictionary()
    dict_crystal["atom_b_iso"][...] = 0.5
    dict_crystal[f"flags_{key}"][0] = True
    dict_in_out = {"index_hkl": numpy.array([[1, 0, 2, 1], [0, 1, 1, 2], [0, 0, 1, 3]], dtype=int)}
    calc_f_nucl_by_dictionary(dict_crystal, dict_in_out)
    dict_crystal[key][0] *= 1.05
    f_kept = calc_f_nucl_by_dictionary(dict_crystal, dict_in_out, flag_use_precalculated_data=True)[0]
    f_fresh = calc_f_nucl_by_dictionary(dict_crystal, {"index_hkl": dict_in_out["index_hkl"]})[0]
    assert numpy.allclose(f_kept, f_fresh, rtol=1e-12, atol=0.)
