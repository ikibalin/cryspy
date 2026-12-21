"""Background tools of the time-of-flight (tof) and 2D powder (pd2d) experiments.

define_background_points, adapt_background_points (tof) and
estimate_background were methods of the 1D powder experiment at constant
wavelength (pd) only; estimate_background of tof did nothing and the one of
pd2d had no description, so AI assistants did not offer it.
"""
import os

import numpy
import pytest

import cryspy

DIR = os.path.dirname(os.path.abspath(__file__))
F_TOF = os.path.join(DIR, "test_tof", "model_pV.rcif")
F_PD2D = os.path.join(DIR, "Fe3O4_150K_6T_powder_2d_test", "Fe3O4_150K_6.0T.rcif")


def take_block(rcif, class_name: str):
    return [block for block in rcif.items if type(block).__name__ == class_name][0]


def calc_chi_sq(rcif) -> float:
    rcif.fix_variables()
    return cryspy.rhochi_no_refinement(rcif)["chi_sq"]


def test_tof_points_defined_estimated_and_adapted():
    rcif = cryspy.file_to_globaln(F_TOF)
    tof = take_block(rcif, "TOF")
    assert tof.is_attribute("tof_background")
    tof.define_background_points(step_time=300.)
    # the points take the place of the cosines
    assert not tof.is_attribute("tof_background")
    background = tof.tof_backgroundpoint
    assert len(background.items) >= 2 and all(background.intensity_refinement)
    chi_sq_defined = calc_chi_sq(rcif)

    result = tof.estimate_background()
    assert result.fun > 0.
    chi_sq_estimated = calc_chi_sq(rcif)
    assert chi_sq_estimated < chi_sq_defined

    text = tof.adapt_background_points(least_distance=0.05)
    assert "background points" in text and "minus the calculated peaks" in text
    time = numpy.array(background.time, dtype=float)
    assert numpy.all(numpy.diff(numpy.sort(time)) > 0.)
    chi_sq_adapted = calc_chi_sq(rcif)
    assert chi_sq_adapted < 1.5 * chi_sq_estimated


def test_tof_cosines_estimated():
    rcif = cryspy.file_to_globaln(F_TOF)
    tof = take_block(rcif, "TOF")
    chi_sq_0 = calc_chi_sq(rcif)
    coefficients_0 = tof.tof_background.get_coefficients()
    tof.tof_background.coeff1 = 0.5 * float(tof.tof_background.coeff1)
    chi_sq_off = calc_chi_sq(rcif)
    tof.estimate_background()
    chi_sq_estimated = calc_chi_sq(rcif)
    assert chi_sq_estimated < chi_sq_off
    assert chi_sq_estimated <= chi_sq_0 * 1.0001
    assert tof.tof_background.get_coefficients().size == coefficients_0.size


def test_pd2d_grid_defined_and_estimated():
    rcif = cryspy.file_to_globaln(F_PD2D)
    pd2d = take_block(rcif, "Pd2d")
    # the file fits up - down only, where the background cancels
    pd2d.chi2.sum = True
    pd2d.define_background_points(step_gamma=20., step_nu=10.)
    background = pd2d.pd2d_background
    assert numpy.all(numpy.asarray(background.intensity_refinement))
    chi_sq_defined = calc_chi_sq(rcif)
    result = pd2d.estimate_background()
    assert result.success
    chi_sq_estimated = calc_chi_sq(rcif)
    assert chi_sq_estimated < chi_sq_defined
    # the grid is kept and written back
    rcif_2 = cryspy.str_to_globaln(rcif.to_cif())
    background_2 = take_block(rcif_2, "Pd2d").pd2d_background
    assert numpy.allclose(numpy.asarray(background_2.intensity, dtype=float),
                          numpy.asarray(background.intensity, dtype=float), atol=1e-4)


def test_methods_are_offered_to_assistants():
    from cryspy.assistant.methods import take_methods
    from cryspy.model.pd2d import Pd2d
    from cryspy.model.tof import TOF
    tof_methods, pd2d_methods = take_methods(TOF), take_methods(Pd2d)
    for name in ("define_background_points", "adapt_background_points", "estimate_background"):
        assert name in tof_methods
    for name in ("define_background_points", "estimate_background"):
        assert name in pd2d_methods


pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning")
