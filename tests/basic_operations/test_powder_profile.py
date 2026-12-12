"""Peak profiles of the powder experiments (procedure_rhochi.rhochi_powder_profile)."""
import numpy
import pytest

from cryspy.procedure_rhochi.rhochi_powder_profile import (
    calc_cw_profile,
    calc_ttheta_shift,
    form_cw_profile_parameters,
    take_cw_profile,
)

DICT_PD = {"resolution_parameters": numpy.array([0.02, -0.01, 0.01, 0.0, 0.05]),
           "offset_ttheta": numpy.radians(0.1)}


def test_shift_of_ttheta_by_the_offsets():
    """Zero: the same at every angle; SyCos (degrees) times cos(2theta)."""
    ttheta = numpy.radians(numpy.array([0., 60., 90.]))
    assert numpy.allclose(calc_ttheta_shift(DICT_PD, ttheta), numpy.radians(0.1))
    d_pd = dict(DICT_PD, offset_ttheta=0., offset_sycos=0.2)
    assert numpy.allclose(calc_ttheta_shift(d_pd, ttheta), numpy.radians([0.2, 0.1, 0.]))


def test_profile_parameters_of_a_phase():
    """The resolution of the phase is added to the one of the experiment;
    no asymmetry, cutoff and axial divergence by default."""
    profile = take_cw_profile(DICT_PD, numpy.array([0.01, 0., 0., 0.1, 0.]), 0.003)
    assert form_cw_profile_parameters(profile) == pytest.approx(
        (0.03, -0.01, 0.01, 0.003, 0.1, 0.05, 0., 0., 0., 0.))
    assert profile["cutoff_fwhm"] == 0. and profile["axial_divergence"] is None


def test_profile_is_normalized_and_the_extra_width_zero_is_the_profile():
    profile = take_cw_profile(DICT_PD)
    ttheta = numpy.radians(numpy.linspace(30., 50., 40001))
    ttheta_hkl = numpy.radians(numpy.array([38., 42.]))
    profile_pv = calc_cw_profile(profile, ttheta, ttheta_hkl)
    assert profile_pv.shape == (40001, 2)
    # the area over 2theta in degrees is 1 (Lorentzian tails beyond 8 deg: 2 %)
    area = profile_pv.sum(axis=0) * (20. / 40000.)
    assert numpy.allclose(area, 1., atol=0.02)
    profile_extra = calc_cw_profile(profile, ttheta, ttheta_hkl, y_hkl=numpy.zeros(2))
    assert numpy.allclose(profile_extra, profile_pv, rtol=1e-6, atol=1e-9 * profile_pv.max())
    profile_broad = calc_cw_profile(profile, ttheta, ttheta_hkl, y_hkl=numpy.array([0.1, 0.]))
    assert profile_broad[:, 0].max() < profile_pv[:, 0].max()
