"""Profile matching (free integrated intensities) of time-of-flight (tof) and 2D powder (pd2d) patterns.

rhochi_profile_matching and calc_profile_matching took only the 1D powder
patterns at constant wavelength (pd): a tof or pd2d pattern of a crystal
without atoms was calculated as the background alone.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.refinement.rhochi import calc_profile_matching

DIR = os.path.dirname(os.path.abspath(__file__))
F_TOF = os.path.join(DIR, "test_tof", "model_pV.rcif")
F_PD2D = os.path.join(DIR, "Fe3O4_150K_6T_powder_2d_test", "Fe3O4_150K_6.0T.rcif")


def take_block(rcif, class_name: str):
    return [block for block in rcif.items if type(block).__name__ == class_name][0]


def remove_atoms(crystal):
    """The crystal keeps its cell and space group, the atoms do not scatter."""
    for item in crystal.atom_site.items:
        item.occupancy = 0.


def test_tof_free_intensities_fit_better_than_the_model_and_are_kept():
    rcif = cryspy.file_to_globaln(F_TOF)
    rcif.fix_variables()
    chi_sq_model = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    chi_sq_free = calc_profile_matching(rcif)["chi_sq"]
    assert chi_sq_free < chi_sq_model
    tof = take_block(rcif, "TOF")
    tof_peak = [item for item in tof.items if type(item).__name__ == "TOFPeakL"][-1]
    intensity = numpy.array(tof_peak.intensity_plus, dtype=float) + numpy.array(tof_peak.intensity_minus, dtype=float)
    assert numpy.all(intensity >= 0.) and numpy.any(intensity > 0.)
    # the fixed intensities of tof_peak give the same pattern
    chi_sq_fixed = cryspy.rhochi_profile_matching(rcif, fixed_intensities=True)["chi_sq"]
    assert chi_sq_fixed == pytest.approx(chi_sq_free, rel=1e-4)


def test_tof_crystal_without_atoms_is_profile_matched():
    rcif = cryspy.file_to_globaln(F_TOF)
    rcif.fix_variables()
    chi_sq_free = calc_profile_matching(rcif)["chi_sq"]
    remove_atoms(take_block(rcif, "Crystal"))
    chi_sq_background = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    result = cryspy.rhochi_profile_matching(rcif)
    assert result["chi_sq"] == pytest.approx(chi_sq_free, rel=1e-6)
    assert result["chi_sq"] < 0.5 * chi_sq_background


def test_pd2d_free_intensities_and_fixed_ones():
    rcif = cryspy.file_to_globaln(F_PD2D)
    pd2d = take_block(rcif, "Pd2d")
    # the free intensities need the sum of the polarized pattern
    pd2d.chi2.sum = True
    rcif.fix_variables()
    chi_sq_model = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    chi_sq_free = cryspy.rhochi_profile_matching(rcif)["chi_sq"]
    assert chi_sq_free < chi_sq_model
    pd2d_peak = [item for item in pd2d.items if type(item).__name__ == "Pd2dPeakL"][-1]
    assert pd2d_peak.is_attribute("intensity_plus")
    rcif_2 = cryspy.str_to_globaln(rcif.to_cif())
    chi_sq_fixed = cryspy.rhochi_profile_matching(rcif_2, fixed_intensities=True)["chi_sq"]
    assert chi_sq_fixed == pytest.approx(chi_sq_free, rel=1e-3)
