"""Derivatives of the FWHM of the pseudo-Voigt profile (Thompson, Cox and
Hastings, J. Appl. Cryst. 20, 79 (1987)) against central finite
differences."""
import numpy

from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_h_pv

STEP = 1e-6


def test_derivatives_of_h_pv_match_finite_differences():
    h_g = numpy.array([0.10, 0.30, 0.50])
    h_l = numpy.array([0.02, 0.20, 0.40])
    _, dder = calc_h_pv(h_g, h_l, flag_h_g=True, flag_h_l=True)
    der_h_g = (calc_h_pv(h_g + STEP, h_l)[0] - calc_h_pv(h_g - STEP, h_l)[0]) / (2. * STEP)
    der_h_l = (calc_h_pv(h_g, h_l + STEP)[0] - calc_h_pv(h_g, h_l - STEP)[0]) / (2. * STEP)
    # a central difference of a smooth function with step 1e-6 is exact to about 1e-9
    assert numpy.allclose(dder["h_g"], der_h_g, rtol=1e-6, atol=1e-9)
    assert numpy.allclose(dder["h_l"], der_h_l, rtol=1e-6, atol=1e-9)
