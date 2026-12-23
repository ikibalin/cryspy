"""Backgrounds fitted by linear least squares: points (pd, tof), cosines of time (tof), a grid (pd2d)."""
import numpy
import pytest

from cryspy.cif.categories.tof_background import TOFBackground
from cryspy.cif.categories.tof_background_by_points import TOFBackgroundPointL
from cryspy.numerics.matrices import calc_bilinear_interpolation_on_grid
from cryspy.numerics.profiles.background_points import fit_background_grid


def test_grid_fit_recovers_a_bilinear_background():
    gamma_grid, nu_grid = numpy.array([0., 20., 50., 90.]), numpy.array([-10., 0., 15.])
    intensity_grid = numpy.array([[10., 12., 9.], [11., 15., 13.], [8., 7., 14.], [9., 10., 12.]])
    gamma, nu = numpy.linspace(-5., 95., 41), numpy.linspace(-12., 18., 13)
    background = calc_bilinear_interpolation_on_grid(gamma_grid, nu_grid, intensity_grid, gamma, nu)
    weight = numpy.ones(background.shape)
    weight[::3, ::2] = 0.  # points left out
    intensity_fit, chi_sq = fit_background_grid(gamma, nu, background, weight, gamma_grid, nu_grid)
    assert numpy.allclose(intensity_fit, intensity_grid)
    assert chi_sq == pytest.approx(0., abs=1e-12)


def test_grid_fit_skips_missing_points_and_weights():
    gamma_grid, nu_grid = numpy.array([0., 40.]), numpy.array([0., 10.])
    gamma, nu = numpy.linspace(0., 40., 9), numpy.linspace(0., 10., 5)
    target = numpy.full((9, 5), 5.)
    target[0, 0] = numpy.nan  # a point without measurement
    weight = numpy.full((9, 5), 4.)
    intensity_fit, chi_sq = fit_background_grid(gamma, nu, target, weight, gamma_grid, nu_grid)
    assert numpy.allclose(intensity_fit, 5.) and numpy.isfinite(chi_sq)


def test_points_of_time_of_flight_fitted_exactly():
    time = numpy.linspace(2000., 18000., 400)
    background = TOFBackgroundPointL()
    background.numpy_time = numpy.array([2000., 6000., 11000., 18000.])
    background.numpy_intensity = numpy.zeros(4)
    background.numpy_intensity_refinement = numpy.array([True, False, True, True])
    background.numpy_to_items()
    target = numpy.interp(time, [2000., 6000., 11000., 18000.], [100., 80., 60., 75.])
    chi_sq = background.form_intensities_by_fit(time, target, numpy.ones(time.size), numpy.ones(time.size, dtype=bool))
    assert numpy.allclose(numpy.array(background.intensity, dtype=float), [100., 80., 60., 75.])
    assert chi_sq == pytest.approx(0., abs=1e-9)
    # the flags of refinement are kept
    assert list(background.intensity_refinement) == [True, False, True, True]
    assert numpy.allclose(background.take_background_at(time), target)


def test_cosines_of_time_fitted_exactly():
    time = numpy.linspace(3000., 19000., 500)
    background = TOFBackground(time_max=19000., coeff1=0., coeff2=0., coeff3=0.)
    coefficients = numpy.array([200., 30., -15.])
    target = coefficients @ background.take_cosines(time)
    sigma = numpy.full(time.size, 2.)
    chi_sq = background.form_intensities_by_fit(time, target, sigma, numpy.ones(time.size, dtype=bool))
    assert numpy.allclose(background.get_coefficients(), coefficients)
    assert chi_sq == pytest.approx(0., abs=1e-9)
    assert numpy.allclose(background.take_background_at(time), target)


def test_background_from_a_pattern_with_broad_peaks_and_tiny_sigmas_stays_under_it():
    """Broad overlapping peaks, a peak at the end and sigmas far below the
    noise used to give a background thousands of counts below zero."""
    from cryspy.cif.categories.pd_background import PdBackgroundL
    ttheta = numpy.arange(4., 80.01, 0.2)
    background = 60. + 0.5 * ttheta
    l_center = [10.6, 12.3, 27.0, 32.3, 35.3, 52.0, 54.0, 55.3, 64.4, 67.3, 75.6, 77.3, 79.8]
    peaks = sum(1.e5 * numpy.exp(-4. * numpy.log(2.) * numpy.square((ttheta - center) / 0.6)) for center in l_center)
    intensity = background + peaks
    sigma = numpy.full(ttheta.size, 0.1)
    pd_background = PdBackgroundL()
    pd_background.form_points_by_profile(ttheta, intensity, sigma, 1.)
    position = numpy.array(pd_background.ttheta, dtype=float)
    value = numpy.array(pd_background.intensity, dtype=float)
    measured_at_points = numpy.interp(position, ttheta, intensity)
    assert numpy.all(value > 0.)
    # under the pattern within the noise: the fitted shift is of the order of sigma
    assert numpy.all(value <= measured_at_points + 3. * 0.1)
    # where the peaks leave the background free it is found within 5 counts
    x_free = numpy.array([16., 20., 24., 42., 46.])
    assert numpy.allclose(numpy.interp(x_free, position, value), 60. + 0.5 * x_free, atol=5.)


def test_width_of_the_strongest_peak():
    from cryspy.numerics.profiles.background_points import calc_width_of_strongest_peak
    x = numpy.linspace(0., 20., 2001)
    y = 10. + 100. * numpy.exp(-4. * numpy.log(2.) * numpy.square((x - 8.) / 1.5)) + \
        30. * numpy.exp(-4. * numpy.log(2.) * numpy.square((x - 15.) / 3.))
    assert calc_width_of_strongest_peak(x, y) == pytest.approx(1.5, abs=0.02)
    # a rise at low angles above the peaks (small-angle scattering) is no peak
    y_rise = y + 500. * numpy.exp(-x / 0.7)
    assert calc_width_of_strongest_peak(x, y_rise) == pytest.approx(1.5, abs=0.05)
    assert calc_width_of_strongest_peak(x, 100. - x) == pytest.approx(10., abs=0.02)  # no peak: to the half
