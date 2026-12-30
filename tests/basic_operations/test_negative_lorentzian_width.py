"""A negative Lorentzian width of the powder peaks is taken as zero.

H_L = X tan(theta) + Y / cos(theta) of a constant-wavelength powder becomes
negative for a negative Y (refined, or read from a FullProf file). The
Thompson-Cox-Hastings pseudo-Voigt (J. Appl. Cryst. 20, 79 (1987)) then
takes a fifth root of a negative sum (NaN profiles) or gets a negative
mixing eta (peaks with negative tails). The width is clipped at zero, as
H_G^2 is: the peaks are Gaussian where the formula gives H_L < 0. The same
holds for the Lorentzian width gamma of the time-of-flight peaks.
"""
import os

import numpy

import cryspy
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_h_g,
    calc_h_l,
    calc_profile_pseudo_voigt,
    calc_profile_pseudo_voigt_extra_lorentz,
    calc_resolution_by_ttheta,
)
from cryspy.numerics.profiles.powder_diffraction_tof import (
    calc_d_by_time_for_thermal_neutrons,
    calc_peak_shape_function,
    calc_sigma_gamma,
)
from cryspy.numerics.profiles.powder_diffraction_tof_zcode import calc_h_l as calc_h_l_zcode
from cryspy.numerics.profiles.powder_diffraction_tof_zcode import calc_profile_by_zcode_parameters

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


# a time-of-flight pattern: points of d from 1.5 to 2.08 A (dtt1 6000 microseconds/A), two reflections
TIME = numpy.linspace(9000., 12500., 701)
D_POINT = TIME / 6000.
TIME_HKL = numpy.array([9600., 12000.])
SIGMAS = (6.196, 61.676, 0.)  # sigma^2 = sigma0 + sigma1 d^2 + sigma2 d^4, microseconds^2
FILE_TOF = os.path.join(os.path.dirname(os.path.dirname(__file__)), "functional", "tof", "tof_sigma.rcif")


def test_negative_lorentzian_width_of_tof_is_taken_as_zero():
    # gamma = 3 d - 5 microseconds changes its sign at d = 5/3 A
    gamma_formula = 3. * D_POINT - 5.
    assert gamma_formula.min() < 0. < gamma_formula.max()
    sigma, gamma = calc_sigma_gamma(D_POINT, *SIGMAS, -5., 3., 0.)
    assert numpy.allclose(gamma, numpy.maximum(gamma_formula, 0.), rtol=1e-12, atol=0.)
    assert numpy.allclose(sigma, numpy.sqrt(SIGMAS[0] + SIGMAS[1] * D_POINT**2), rtol=1e-12, atol=0.)
    assert numpy.allclose(calc_h_l_zcode(D_POINT, -5., 3., 0.), numpy.maximum(gamma_formula, 0.), rtol=1e-12, atol=0.)


def test_tof_profiles_with_a_negative_lorentzian_width_are_those_of_zero_width():
    """gamma0 = -5 microseconds gave negative profiles, -40 NaN ones (the
    Gaussian FWHM is about 30 microseconds)."""
    sigma = numpy.sqrt(SIGMAS[0] + SIGMAS[1] * D_POINT**2)
    h_g = numpy.sqrt(8. * numpy.log(2.)) * sigma
    delta_time = TIME[:, None] - TIME_HKL[None, :]
    for peak_shape, alphas, betas, d_option in (
            ("pseudo-Voigt", (0., 0.2971), (0.04182, 0.00224), {}),
            ("non-conv-pseudo-Voigt", None, None, {}),
            ("Ikeda-Carpenter", (20., 0.5), (40.,), {"kappa": 30., "ttheta_bank": numpy.radians(150.)})):
        profile_zero = calc_peak_shape_function(
            alphas, betas, SIGMAS, D_POINT, TIME, TIME_HKL, gammas=(0., 0., 0.), peak_shape=peak_shape, **d_option)
        for gamma0 in (-5., -40.):
            profile = calc_peak_shape_function(
                alphas, betas, SIGMAS, D_POINT, TIME, TIME_HKL, gammas=(gamma0, 0., 0.), peak_shape=peak_shape,
                **d_option)
            assert numpy.allclose(profile, profile_zero, rtol=1e-12, atol=0.), (peak_shape, gamma0)
    # the pseudo-Voigt of zero Lorentzian width is the Gaussian one of Jorgensen
    profile_gauss = calc_peak_shape_function(
        (0., 0.2971), (0.04182, 0.00224), SIGMAS, D_POINT, TIME, TIME_HKL, peak_shape="Gauss")
    profile = calc_peak_shape_function(
        (0., 0.2971), (0.04182, 0.00224), SIGMAS, D_POINT, TIME, TIME_HKL, gammas=(-40., 0., 0.),
        peak_shape="pseudo-Voigt")
    assert numpy.allclose(profile, profile_gauss, rtol=1e-10, atol=1e-300)
    # and the one without the moderator is the normalized Gaussian of the FWHM H_G
    profile = calc_peak_shape_function(
        None, None, SIGMAS, D_POINT, TIME, TIME_HKL, gammas=(-40., 0., 0.), peak_shape="non-conv-pseudo-Voigt")
    assert numpy.allclose(profile, calc_gauss(delta_time, h_g[:, None]), rtol=1e-10, atol=1e-300)
    # the Z-code profile (type0m) within 150 microseconds of a peak: farther its
    # exponentials overflow whatever the width
    time_z = numpy.linspace(9450., 9750., 301)
    delta_time_z, d_z = time_z[:, None] - 9600., (time_z / 6000.)[:, None]
    zcode = (0.5, 2., 1., 0.1, 0.01, 0.05, 0.01, 0.02)  # r_01, r_02, r_03, alpha_1, alpha_2, beta_00, beta_01, beta_10
    profile_zero = calc_profile_by_zcode_parameters(delta_time_z, d_z, *SIGMAS, 0., 0., 0., *zcode)
    profile = calc_profile_by_zcode_parameters(delta_time_z, d_z, *SIGMAS, -40., 0., 0., *zcode)
    assert numpy.all(numpy.isfinite(profile)) and numpy.allclose(profile, profile_zero, rtol=1e-12, atol=0.)


def test_tof_peak_width_is_the_one_of_the_profile():
    """The FWHM of the peaks (indexing, unexplained peaks) is the Gaussian
    one where the Lorentzian width is negative, not that of |gamma|."""
    tof = cryspy.load_file(FILE_TOF).tof_tof1
    tof.tof_profile.gamma0, tof.tof_profile.gamma1, tof.tof_profile.gamma2 = -40., 0., 0.
    parameters, profile = tof.tof_parameters, tof.tof_profile
    time = numpy.array([5000., 10000., 15000.])
    d = calc_d_by_time_for_thermal_neutrons(
        time, float(parameters.zero), float(parameters.dtt1), float(parameters.dtt2))
    sigma_sq = float(profile.sigma0) + float(profile.sigma1) * d**2 + float(profile.sigma2) * d**4
    assert numpy.allclose(tof.take_peak_width(time), numpy.sqrt(8. * numpy.log(2.) * sigma_sq), rtol=1e-12, atol=0.)
