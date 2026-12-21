"""Text tables of 2D powders and widths of constant-wavelength peaks."""
import numpy
import pytest

from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_resolution_by_ttheta,
)
from cryspy.numerics.strings import form_grid_text, parse_grid_text


def test_grid_text_of_numbers_is_read_back():
    column_values = numpy.array([4.5, 10.0, 15.5])
    row_values = numpy.array([-2.0, 0.0, 3.25, 7.0])
    values = numpy.arange(12, dtype=float).reshape(3, 4) * 1.5
    text = form_grid_text(column_values, row_values, values)
    assert text.split("\n")[0].split()[0] == "4"
    column_read, row_read, values_read = parse_grid_text(text)
    assert numpy.allclose(column_read, column_values)
    assert numpy.allclose(row_read, row_values)
    assert values_read.shape == (3, 4)
    assert numpy.allclose(values_read, values)


def test_grid_text_of_booleans_and_words_is_read_back():
    column_values = [1.0, 2.0]
    row_values = [5.0, 6.0, 7.0]
    flags = numpy.array([[True, False, True], [False, False, True]])
    column_read, row_read, flags_read = parse_grid_text(
        form_grid_text(column_values, row_values, flags), dtype=bool)
    assert flags_read.dtype == bool
    assert numpy.array_equal(flags_read, flags)
    words = [["1.0(2)", "None", "3.5"], ["4", "5.25(10)", "None"]]
    words_read = parse_grid_text(
        form_grid_text(column_values, row_values, words), dtype=str)[2]
    assert words_read.tolist() == words


def test_resolution_follows_caglioti_and_thompson_cox_hastings():
    """Independent formulas: Caglioti H_G, H_L = X tanθ + Y/cosθ and the
    pseudo-Voigt polynomial of Thompson, Cox and Hastings (1987)."""
    u, v, w, i_g, x, y = 0.2, -0.1, 0.05, 0.01, 0.03, 0.02
    ttheta = numpy.radians(numpy.array([10.0, 45.0, 120.0]))
    h_pv, eta, h_g, h_l, a_g, b_g, a_l, b_l = calc_resolution_by_ttheta(
        ttheta, u, v, w, i_g, x, y)
    tan_th, cos_th = numpy.tan(0.5 * ttheta), numpy.cos(0.5 * ttheta)
    h_g_ref = numpy.sqrt(u * tan_th**2 + v * tan_th + w + i_g / cos_th**2)
    h_l_ref = x * tan_th + y / cos_th
    h_pv_ref = (h_g_ref**5 + 2.69269 * h_g_ref**4 * h_l_ref
                + 2.42843 * h_g_ref**3 * h_l_ref**2
                + 4.47163 * h_g_ref**2 * h_l_ref**3
                + 0.07842 * h_g_ref * h_l_ref**4 + h_l_ref**5) ** 0.2
    q = h_l_ref / h_pv_ref
    eta_ref = 1.36603 * q - 0.47719 * q**2 + 0.11116 * q**3
    assert numpy.allclose(h_g, h_g_ref)
    assert numpy.allclose(h_l, h_l_ref)
    assert numpy.allclose(h_pv, h_pv_ref)
    assert numpy.allclose(eta, eta_ref)
    # the Gauss and Lorentz functions are normalized to 1 on z in degrees
    z = numpy.linspace(-200.0, 200.0, 400001)
    step = z[1] - z[0]
    for i_point in range(ttheta.size):
        gauss = a_g[i_point] * numpy.exp(-b_g[i_point] * z**2)
        assert gauss.sum() * step == pytest.approx(1.0, rel=1e-6)
        lorentz = a_l[i_point] / (1.0 + b_l[i_point] * z**2)
        # a normalized Lorentzian holds (2/pi) arctan(sqrt(b) Z) within |z| < Z
        inside = 2.0 / numpy.pi * numpy.arctan(numpy.sqrt(b_l[i_point]) * z[-1])
        assert lorentz.sum() * step == pytest.approx(inside, rel=1e-6)


def test_resolution_takes_a_scalar_angle():
    h_pv = calc_resolution_by_ttheta(numpy.radians(30.0), 0.1, 0.0, 0.02, 0.0, 0.01, 0.0)[0]
    assert numpy.ndim(h_pv) == 0
    assert float(h_pv) > 0.0
