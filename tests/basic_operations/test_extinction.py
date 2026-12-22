import numpy
import pytest

from cryspy.numerics.scattering.extinction import (
    calc_extinction_sphere,
    calc_extinction_sphere_primary,
    calc_extinction_sphere_secondary_gauss,
    calc_extinction_sphere_secondary_lorentz,
)

f_sq = numpy.array([4, 5], dtype=float)
radius = numpy.array([100], dtype=float)
mosaicity = numpy.array([200], dtype=float)*(180*60)/numpy.pi
volume_unit_cell = numpy.array([1000], dtype=float)
cos_2theta = numpy.array([0.4, 0.3], dtype=float)
wavelength = numpy.array([0.8], dtype=float)
model_extinction_g = "gauss"
model_extinction_l = "lorentz"

flag_f_sq = True
flag_radius = True
flag_mosaicity = True
flag_volume_unit_cell = True
flag_cos_2theta = True
flag_wavelength = True

y_g_s   = numpy.array([0.93118955, 0.91576117], dtype=float)
y_l_s   = numpy.array([0.94069951, 0.92734411], dtype=float)
y_s_p   = numpy.array([0.96343063, 0.95486817 ], dtype=float)
y_s_s_g = numpy.array([0.96653513, 0.9590446], dtype=float)
y_s_s_l = numpy.array([0.97640606, 0.97117502], dtype=float)


def test_calc_extinction_sphere():
    res, dder = calc_extinction_sphere(f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
        model_extinction_g, flag_f_sq=flag_f_sq, flag_radius=flag_radius,
        flag_mosaicity=flag_mosaicity,
        flag_volume_unit_cell=flag_volume_unit_cell, flag_cos_2theta=flag_cos_2theta,
        flag_wavelength=flag_wavelength)
    print("res: ", res)
    print(y_g_s)

    assert numpy.all(numpy.isclose(res, y_g_s))

    res, dder = calc_extinction_sphere(f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
        model_extinction_l, flag_f_sq=flag_f_sq, flag_radius=flag_radius,
        flag_mosaicity=flag_mosaicity,
        flag_volume_unit_cell=flag_volume_unit_cell, flag_cos_2theta=flag_cos_2theta,
        flag_wavelength=flag_wavelength)
    print("res: ", res)
    print(y_l_s)

    assert numpy.all(numpy.isclose(res, y_l_s))


def test_calc_extinction_sphere_primary():
    res, dder = calc_extinction_sphere_primary(f_sq, radius, volume_unit_cell, cos_2theta, wavelength,
    flag_f_sq=flag_f_sq, flag_radius=flag_radius, flag_volume_unit_cell=flag_volume_unit_cell,
    flag_cos_2theta=flag_cos_2theta, flag_wavelength=flag_wavelength)
    print("res: ", res)
    print(y_s_p)

    assert numpy.all(numpy.isclose(res, y_s_p))


def test_calc_extinction_sphere_secondary_gauss():
    res, dder = calc_extinction_sphere_secondary_gauss(f_sq, radius, mosaicity, volume_unit_cell,
        cos_2theta, wavelength, flag_f_sq=flag_f_sq, flag_radius=flag_radius, flag_mosaicity=flag_mosaicity,
        flag_volume_unit_cell=flag_volume_unit_cell, flag_cos_2theta=flag_cos_2theta, flag_wavelength=flag_wavelength)
    print("res: ", res)
    print(y_s_s_g)

    assert numpy.all(numpy.isclose(res, y_s_s_g))


def test_calc_extinction_sphere_secondary_lorentz():
    res, dder = calc_extinction_sphere_secondary_lorentz(f_sq, radius, mosaicity, volume_unit_cell,
        cos_2theta, wavelength, flag_f_sq=flag_f_sq, flag_radius=flag_radius,
        flag_mosaicity=flag_mosaicity, flag_volume_unit_cell=flag_volume_unit_cell,
        flag_cos_2theta=flag_cos_2theta, flag_wavelength=flag_wavelength)
    print("res: ", res)
    print(y_s_s_l)

    assert numpy.all(numpy.isclose(res, y_s_s_l))




def test_extinction_qani_derivative_over_cos_2theta():
    """d y / d cos 2theta of the anisotropic extinction against a finite difference."""
    from cryspy.numerics.scattering.extinction import calc_extinction_qani
    np_hkl = numpy.array([[1, 2], [0, -1], [3, 1]], dtype=float)
    args = dict(f_sq=numpy.array([40., 15.]), q_hh=2., q_kk=1., q_ll=0.5,
                q_hk=0.1, q_hl=-0.2, q_kl=0.05, wavelength=1.4)
    cos_2theta = numpy.array([0.4, -0.3])
    delta = 1e-7
    y, dder = calc_extinction_qani(np_hkl, cos_2theta=cos_2theta, flag_cos_2theta=True, **args)
    numerical = (calc_extinction_qani(np_hkl, cos_2theta=cos_2theta + delta, **args)[0] -
                 calc_extinction_qani(np_hkl, cos_2theta=cos_2theta - delta, **args)[0]) / (2. * delta)
    assert numpy.allclose(dder["cos_2theta"], numerical, rtol=1e-5)
    assert numpy.all(numpy.abs(numerical) > 1e-6)


@pytest.mark.parametrize("func", [calc_extinction_sphere_secondary_gauss, calc_extinction_sphere_secondary_lorentz])
def test_negative_radius_and_mosaicity_give_no_secondary_extinction(func):
    """A trial step of a refinement can make both negative: their product is
    positive, but the crystal has no secondary extinction (y = 1), as for one
    negative value, and no square root of a negative number."""
    for radius_trial, mosaicity_trial in ((-100., -200.), (-100., 200.), (100., -200.)):
        y, dder = func(f_sq, numpy.array([radius_trial]), numpy.array([mosaicity_trial]), volume_unit_cell,
                       cos_2theta, wavelength, flag_radius=True, flag_mosaicity=True)
        assert numpy.allclose(y, 1.)
        assert numpy.allclose(dder["radius"], 0.) and numpy.allclose(dder["mosaicity"], 0.)
