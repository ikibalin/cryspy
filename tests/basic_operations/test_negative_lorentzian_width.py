"""A negative Lorentzian width of the powder peaks is taken as zero.

H_L = X tan(theta) + Y / cos(theta) of a constant-wavelength powder becomes
negative for a negative Y (refined, or read from a FullProf file). The
Thompson-Cox-Hastings pseudo-Voigt (J. Appl. Cryst. 20, 79 (1987)) then
takes a fifth root of a negative sum (NaN profiles) or gets a negative
mixing eta (peaks with negative tails). The width is clipped at zero, as
H_G^2 is: the peaks are Gaussian where the formula gives H_L < 0.
"""
import numpy

from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_h_g,
    calc_h_l,
    calc_profile_pseudo_voigt,
    calc_profile_pseudo_voigt_extra_lorentz,
    calc_resolution_by_ttheta,
)

STEP = 1e-6
# the resolution of the example Mg2Sb3Yb3O14 (only_for_test): H_L < 0 over its range
U, V, W, X_NEGATIVE, Y_NEGATIVE = 0.301, 0.014, 1.78, 0.344, -0.38


def calc_gauss(delta_deg, h_fwhm):
    """Normalized Gaussian of the full width at half maximum h_fwhm, 1/degrees."""
    return 2. / h_fwhm * numpy.sqrt(numpy.log(2.) / numpy.pi) * numpy.exp(
        -4. * numpy.log(2.) * numpy.square(delta_deg / h_fwhm))


def test_negative_lorentzian_width_is_taken_as_zero():
    ttheta = numpy.radians(numpy.linspace(20., 140., 13))
    tan_th, inv_cos_th = numpy.tan(0.5 * ttheta), 1. / numpy.cos(0.5 * ttheta)
    h_l = calc_h_l(X_NEGATIVE, Y_NEGATIVE, numpy.radians(numpy.linspace(20., 70., 11)))[0]
    assert numpy.all(h_l == 0.)
    # H_L = 0.5 tan(theta) - 0.3 / cos(theta) changes its sign inside the range
    h_l_formula = 0.5 * tan_th - 0.3 * inv_cos_th
    assert h_l_formula.min() < 0. < h_l_formula.max()
    h_l = calc_h_l(0.5, -0.3, ttheta)[0]
    assert numpy.allclose(h_l, numpy.maximum(h_l_formula, 0.), rtol=1e-12, atol=0.)
    assert numpy.allclose(calc_h_l(0.5, 0.1, ttheta)[0], 0.5 * tan_th + 0.1 * inv_cos_th, rtol=1e-12, atol=0.)


def test_derivatives_of_the_clipped_lorentzian_width():
    """Central differences where H_L > 0, zero where it is clipped (the
    points within a few steps of the kink are left out)."""
    ttheta = numpy.radians(numpy.linspace(20., 140., 13))
    x, y = 0.5, -0.3
    h_l, dder = calc_h_l(x, y, ttheta, flag_x=True, flag_y=True)
    der_x = (calc_h_l(x + STEP, y, ttheta)[0] - calc_h_l(x - STEP, y, ttheta)[0]) / (2. * STEP)
    der_y = (calc_h_l(x, y + STEP, ttheta)[0] - calc_h_l(x, y - STEP, ttheta)[0]) / (2. * STEP)
    h_l_formula = x * numpy.tan(0.5 * ttheta) + y / numpy.cos(0.5 * ttheta)
    far_from_kink = numpy.abs(h_l_formula) > 100. * STEP
    assert numpy.any(h_l_formula[far_from_kink] < 0.) and numpy.any(h_l_formula[far_from_kink] > 0.)
    # H_L is linear in X and Y: the central difference is exact to the rounding, about 1e-10
    assert numpy.allclose(dder["x"][far_from_kink], der_x[far_from_kink], rtol=0., atol=1e-8)
    assert numpy.allclose(dder["y"][far_from_kink], der_y[far_from_kink], rtol=0., atol=1e-8)
    assert numpy.all(dder["x"][h_l_formula < 0.] == 0.) and numpy.all(dder["y"][h_l_formula < 0.] == 0.)


def test_widths_and_mixing_with_a_negative_lorentzian_width():
    ttheta = numpy.radians(numpy.linspace(20., 70., 11))
    for y in (Y_NEGATIVE, -0.8, -1.5):  # -0.38 gave eta down to -0.44, -0.8 and -1.5 gave NaN
        h_pv, eta, h_g, h_l = calc_resolution_by_ttheta(ttheta, U, V, W, 0., X_NEGATIVE, y)[:4]
        assert numpy.all(numpy.isfinite(h_pv)) and numpy.all(numpy.isfinite(eta)), y
        assert numpy.all(h_l == 0.) and numpy.all(eta == 0.), y
        # the Thompson-Cox-Hastings width of a Gaussian is its own
        assert numpy.allclose(h_pv, h_g, rtol=1e-12, atol=0.), y


def test_profile_with_a_negative_lorentzian_width_is_gaussian():
    """Without the asymmetry the profile is the normalized Gaussian of the
    width H_G (the Lorentzian part is gone): finite and positive."""
    ttheta = numpy.radians(numpy.linspace(30., 50., 401))
    ttheta_hkl = numpy.radians(numpy.array([36., 40.]))
    for y in (Y_NEGATIVE, -1.5):  # -0.38 gave negative tails, -1.5 a NaN profile
        profile = calc_profile_pseudo_voigt(
            ttheta, ttheta_hkl, U, V, W, 0., X_NEGATIVE, y, 0., 0., 0., 0.)[0]
        h_g = calc_h_g(U, V, W, 0., ttheta)[0]
        delta_deg = numpy.degrees(ttheta[:, None] - ttheta_hkl[None, :])
        assert numpy.allclose(profile, calc_gauss(delta_deg, h_g[:, None]), rtol=1e-10, atol=1e-14), y
        assert numpy.all(profile >= 0.), y


def test_extra_lorentzian_width_adds_to_the_clipped_one():
    """The extra width of the magnetic reflections (magnetic_broadening) is
    added to the Lorentzian width of the nuclear peaks, zero here: the
    profile is the one of the Lorentzian width y_hkl / cos(theta) alone."""
    ttheta = numpy.radians(numpy.linspace(30., 50., 401))
    ttheta_hkl = numpy.radians(numpy.array([40.]))
    y_hkl = 0.2
    profile = calc_profile_pseudo_voigt_extra_lorentz(
        ttheta, ttheta_hkl, U, V, W, 0., X_NEGATIVE, Y_NEGATIVE, numpy.array([y_hkl]), 0., 0., 0., 0.)[0]
    profile_expected = calc_profile_pseudo_voigt(ttheta, ttheta_hkl, U, V, W, 0., 0., y_hkl, 0., 0., 0., 0.)[0]
    assert numpy.allclose(profile, profile_expected, rtol=1e-10, atol=1e-14)
