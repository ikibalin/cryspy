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
