"""Analytical derivatives of the extinction of a sphere (Becker & Coppens,
Acta Cryst. A30 (1974) 129) against finite differences: the secondary
extinction of a Gaussian distribution had a wrong derivative over the
radius, that of a Lorentzian one none over the radius and the mosaicity,
and the derivative over the mosaicity was zero at mosaicity 0."""
import numpy
import pytest

from cryspy.numerics.scattering.extinction import calc_extinction_sphere

F_SQ = numpy.array([10., 200., 3000.])
COS_2THETA = numpy.array([0.3, 0.1, -0.2])
VOLUME, WAVELENGTH = 300., 0.84


def calc_y(radius, mosaicity, model):
    return calc_extinction_sphere(F_SQ, radius, mosaicity, VOLUME, COS_2THETA, WAVELENGTH, model)[0]


@pytest.mark.parametrize("model", ["gauss", "lorentz"])
@pytest.mark.parametrize("radius, mosaicity", [(78.5, 2909.6), (5., 60.), (30., 0.)])
def test_derivatives_over_radius_and_mosaicity(model, radius, mosaicity):
    _, dder = calc_extinction_sphere(F_SQ, radius, mosaicity, VOLUME, COS_2THETA, WAVELENGTH, model,
                                     flag_f_sq=True, flag_radius=True, flag_mosaicity=True)
    step = 1e-6 * radius
    numerical = (calc_y(radius + step, mosaicity, model) - calc_y(radius - step, mosaicity, model)) / (2. * step)
    assert dder["radius"] == pytest.approx(numerical, rel=1e-5)
    step = 1e-6 * max(mosaicity, 1.)
    if mosaicity > 0.:
        numerical = (calc_y(radius, mosaicity + step, model) - calc_y(radius, mosaicity - step, model)) / (2. * step)
    else:  # the mosaicity is not negative: the derivative from the right
        numerical = (calc_y(radius, step, model) - calc_y(radius, 0., model)) / step
    assert numpy.all(numpy.abs(numerical) > 0.)
    assert dder["mosaicity"] == pytest.approx(numerical, rel=1e-3)
