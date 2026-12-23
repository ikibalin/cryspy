"""Extinction of powders: the sphere models and qani applied to the reflections of a powder."""
import numpy
import pytest

from cryspy.numerics.scattering.extinction import (
    calc_becker_coppens_y,
    calc_extinction_of_powder,
    calc_extinction_qani,
    calc_extinction_sphere,
)

COS_2THETA = numpy.cos(numpy.radians(numpy.array([20., 60., 90., 145., 170.])))
F_SQ = numpy.array([1., 10., 100., 1000., 10000.])


@pytest.mark.parametrize("model", ["gauss", "lorentz"])
def test_sphere_of_powder_is_the_one_of_single_crystal(model):
    y = calc_extinction_of_powder(model, F_SQ, COS_2THETA, 1.5, 300., radius=5., mosaicity=10.)
    y_crystal = calc_extinction_sphere(F_SQ, 5., 10., 300., COS_2THETA, 1.5, model)[0]
    assert numpy.allclose(y, y_crystal)
    assert numpy.all((y > 0.) & (y <= 1.))


@pytest.mark.parametrize("model", ["gauss", "lorentz"])
def test_small_crystallites_have_no_extinction(model):
    y = calc_extinction_of_powder(model, F_SQ, COS_2THETA, 1.5, 300., radius=1e-6, mosaicity=10.)
    assert numpy.allclose(y, 1., atol=1e-9)


def test_extinction_grows_with_radius():
    l_y = [calc_extinction_of_powder("gauss", F_SQ, COS_2THETA, 1.5, 300., radius=radius, mosaicity=10.)
           for radius in (1., 10., 100.)]
    assert numpy.all(l_y[0] >= l_y[1]) and numpy.all(l_y[1] >= l_y[2])


def test_unknown_model_gives_ones():
    f_sq = numpy.ones((2, 5))
    assert numpy.array_equal(calc_extinction_of_powder("none", f_sq, COS_2THETA, 1.5, 300.), f_sq)


def test_intensity_on_a_grid_of_points():
    # a 2D powder pattern has one intensity per point of the grid and reflection
    f_sq = numpy.outer(numpy.array([0.5, 1., 2.]), F_SQ)
    y = calc_extinction_of_powder("gauss", f_sq, COS_2THETA, 1.5, 300., radius=20., mosaicity=10.)
    assert y.shape == f_sq.shape
    for f_sq_row, y_row in zip(f_sq, y):
        assert numpy.allclose(y_row, calc_extinction_sphere(f_sq_row, 20., 10., 300., COS_2THETA, 1.5, "gauss")[0])


def test_qani_is_averaged_over_equivalent_reflections():
    # (1 0 0) and (0 1 0) are equivalent: the powder sees the mean of their extinction
    index_hkl_equivalent = numpy.array([[[1, 0]], [[0, 1]], [[0, 0]]], dtype=int)
    q_ij = (40., 0., 0., 0., 0., 0.)
    f_sq, cos_2theta = numpy.array([100.]), numpy.array([0.5])
    y = calc_extinction_of_powder("qani", f_sq, cos_2theta, 1.5, 300., q_ij=q_ij,
                                  index_hkl_equivalent=index_hkl_equivalent)
    y_100 = calc_extinction_qani(numpy.array([[1], [0], [0]]), f_sq, *q_ij, cos_2theta, 1.5)[0]
    y_010 = calc_extinction_qani(numpy.array([[0], [1], [0]]), f_sq, *q_ij, cos_2theta, 1.5)[0]
    assert y_100[0] < 1. and numpy.isclose(y_010[0], 1.)
    assert numpy.allclose(y, 0.5 * (y_100 + y_010))


def test_becker_coppens_y_stays_physical_at_back_scattering():
    # A < 0 at back scattering: the fit alone gives NaN for large x, y has to stay in (0, 1]
    # and fall with x; the leading term (1 + 2 x)^(-1/2) is taken there
    cos_2theta = numpy.cos(numpy.radians(145.))
    coeff_a = 0.20 + 0.45 * cos_2theta
    coeff_b = 0.22 - 0.12 * (0.5 - cos_2theta)**2
    x = numpy.logspace(-3, 6, 200)
    y, der_y_x = calc_becker_coppens_y(x, 2., coeff_a, coeff_b)
    assert numpy.all(numpy.isfinite(y)) and numpy.all((y > 0.) & (y <= 1.))
    assert numpy.allclose(y[-1], 1. / numpy.sqrt(1. + 2. * x[-1]))
    # the derivative by x against a finite difference where the fit holds and where it does not
    for x_0 in (0.5, 1e5):
        delta = 1e-6 * x_0
        der_numerical = (calc_becker_coppens_y(x_0 + delta, 2., coeff_a, coeff_b)[0] -
                         calc_becker_coppens_y(x_0 - delta, 2., coeff_a, coeff_b)[0]) / (2. * delta)
        assert numpy.isclose(calc_becker_coppens_y(x_0, 2., coeff_a, coeff_b)[1], der_numerical, rtol=1e-5)


def test_becker_coppens_y_is_the_fit_where_it_holds():
    x = numpy.array([0.01, 0.3, 2.])
    coeff_a, coeff_b = 0.4, 0.1
    y = calc_becker_coppens_y(x, 2.12, coeff_a, coeff_b)[0]
    assert numpy.allclose(y, 1. / numpy.sqrt(1. + 2.12 * x + coeff_a * x**2 / (1. + coeff_b * x)))
