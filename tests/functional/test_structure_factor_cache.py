"""The structure factors kept for the next call (flag_use_precalculated_data)
follow every refined parameter that changes them."""
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.A_functions_base.structure_factor import calc_f_nucl_by_dictionary
from cryspy.procedure_rhochi.rhochi_by_dictionary import rhochi_calc_chi_sq_by_dictionary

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


def calc_chi_sq(global_dict: dict, dict_in_out: dict, flag_use_precalculated_data: bool = False) -> float:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return rhochi_calc_chi_sq_by_dictionary(
            global_dict, dict_in_out=dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data)[0]


@pytest.mark.parametrize("file_name", [
    "rhochi_single_susceptibility_Ho2Ti2O7/rhochi_single_susceptibility_Ho2Ti2O7.rcif",
    "rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2/rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2.rcif"])
@pytest.mark.parametrize("key", ["mag_atom_kappa", "mag_atom_lande_factor"])
def test_magnetic_form_factor_refined_alone(file_name, key):
    """The magnetic structure factors (paramagnetic: Ho2Ti2O7, ordered:
    URu2Si2) told no change of kappa or of the Lande factor: the kept
    intensities were taken and chi_sq did not change with them."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(os.path.join(DIR_EXAMPLES, file_name)).get_dictionary()
    for block in global_dict.values():
        if isinstance(block, dict):
            for name in block.keys():
                if name.startswith("flags_"):
                    block[name] = numpy.zeros_like(block[name], dtype=bool)
    dict_crystal = [block for name, block in global_dict.items() if name.startswith("crystal_")][0]
    dict_crystal[f"flags_{key}"][0] = True
    dict_in_out = {}
    calc_chi_sq(global_dict, dict_in_out)
    dict_crystal[key][0] *= 1.05
    chi_sq_kept = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)
    assert chi_sq_kept == pytest.approx(calc_chi_sq(global_dict, {}), rel=1e-9)


def take_global_dictionary_without_refinement(file_name: str) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(os.path.join(DIR_EXAMPLES, file_name)).get_dictionary()
    for block in global_dict.values():
        if isinstance(block, dict):
            for name in block.keys():
                if name.startswith("flags_"):
                    block[name] = numpy.zeros_like(block[name], dtype=bool)
    return global_dict


@pytest.mark.parametrize("file_name", [
    "rhochi_unpolarized_powder_1d_PbSO4/rhochi_unpolarized_powder_1d_PbSO4.rcif",
    "rhochi_unpolarized_powder_1d_xrays_PbSO4/rhochi_unpolarized_powder_1d_xrays_PbSO4.rcif"])
def test_powder_wavelength_refined_alone(file_name):
    """The kept reflections (their range of sin(theta)/lambda) and, for
    X-rays, the kept structure factors (the dispersion) did not follow the
    wavelength refined alone."""
    global_dict = take_global_dictionary_without_refinement(file_name)
    dict_pd = [block for name, block in global_dict.items() if name.startswith("pd_")][0]
    dict_pd["flags_wavelength"][0] = True
    dict_in_out = {}
    calc_chi_sq(global_dict, dict_in_out)
    dict_pd["wavelength"][0] *= 1.01
    chi_sq_kept = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)
    assert chi_sq_kept == pytest.approx(calc_chi_sq(global_dict, {}), rel=1e-9)


@pytest.mark.parametrize("block_prefix, key", [("pd2d_", "wavelength"), ("crystal_", "unit_cell_parameters")])
def test_powder_2d_refined_alone(block_prefix, key):
    """DyAl (2D pattern with texture): the kept reflections did not follow
    the wavelength refined alone, and the kept directions of the
    reflections of the textured peaks did not follow a new cell (the
    calculation failed: the lists had different lengths)."""
    global_dict = take_global_dictionary_without_refinement(
        "rhochi_polarized_powder_2d_DyAl_5K_5T/rhochi_polarized_powder_2d_DyAl_5K_5T.rcif")
    block = [block for name, block in global_dict.items() if name.startswith(block_prefix)][0]
    block[f"flags_{key}"][0] = True
    dict_in_out = {}
    calc_chi_sq(global_dict, dict_in_out)
    block[key][0] *= 1.01
    chi_sq_kept = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)
    assert chi_sq_kept == pytest.approx(calc_chi_sq(global_dict, {}), rel=1e-9)


def test_time_of_flight_conversion_refined_alone():
    """CeCuAl: the kept reflections did not follow dtt1 refined alone (the
    range of d follows the conversion of time)."""
    global_dict = take_global_dictionary_without_refinement(
        "rhochi_unpolarized_tof_powder_CeCuAl/rhochi_unpolarized_tof_powder_CeCuAl.rcif")
    dict_tof = [block for name, block in global_dict.items() if name.startswith("tof_")][0]
    dict_tof["flags_dtt1"][0] = True
    dict_in_out = {}
    calc_chi_sq(global_dict, dict_in_out)
    dict_tof["dtt1"][0] *= 1.01
    chi_sq_kept = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)
    assert chi_sq_kept == pytest.approx(calc_chi_sq(global_dict, {}), rel=1e-9)
