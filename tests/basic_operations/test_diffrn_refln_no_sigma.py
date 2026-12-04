"""Reflections without a positive sigma are excluded from chi_sq."""
import warnings

import numpy
import pytest

from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal
from cryspy.C_item_loop_classes.cl_1_diffrn_refln import DiffrnReflnL

S_LOOP = """
loop_
_diffrn_refln_index_h
_diffrn_refln_index_k
_diffrn_refln_index_l
_diffrn_refln_intensity
_diffrn_refln_intensity_sigma
 0 0 2 10.0 1.0
 0 3 0  0.0 0.0
 0 0 0.5 5.0 0.5
"""


def test_reflection_with_zero_sigma_is_excluded_with_a_warning():
    loop = DiffrnReflnL.from_cif(S_LOOP)
    with pytest.warns(UserWarning, match="no positive sigma"):
        res = loop.get_dictionary()
    assert list(res["flip_ratio_excluded"]) == [False, True, False]


def test_chi_sq_is_finite_at_excluded_points_without_sigma():
    signal = numpy.array([10., 0., 5.])
    sigma = numpy.array([1., 0., 0.5])
    model = numpy.array([9., 1., 5.])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        chi_sq, dder = calc_chi_sq_by_signal(
            signal, sigma, model, included_points=numpy.array([True, False, True]),
            flag_signal_model=True)
    assert chi_sq == pytest.approx(1.)
    assert numpy.all(numpy.isfinite(dder["signal_model"]))


def test_report_with_a_friedel_pair_without_sigma():
    """The report of the measured reflections averaged the Friedel pairs
    with weights sigma**-2 and failed (ZeroDivisionError) on a row with
    sigma 0; such a pair is left out of the average."""
    loop = DiffrnReflnL.from_cif(S_LOOP + " 0 -3 0 4.0 0.4\n 0 0 -2 11.0 1.0\n")
    text = loop.report_agreement_factor_exp()
    assert "| Number of reflections | 5 |" in text


def test_report_of_the_agreement_leaves_out_the_rows_out_of_chi_sq():
    """report_chi_sq_exp divided by sigma 0 of an excluded row; it reports
    the rows of chi_sq only."""
    s_loop = S_LOOP.replace("_diffrn_refln_intensity_sigma", "_diffrn_refln_intensity_sigma\n"
                            "_diffrn_refln_intensity_calc\n_diffrn_refln_excluded")
    s_loop = s_loop.replace(" 0 0 2 10.0 1.0", " 0 0 2 10.0 1.0 9.0 False").replace(
        " 0 3 0  0.0 0.0", " 0 3 0  0.0 0.0 0.0 True").replace(" 0 0 0.5 5.0 0.5", " 0 0 0.5 5.0 0.5 0.0 False")
    loop = DiffrnReflnL.from_cif(s_loop)
    text = loop.report_chi_sq_exp()
    assert "| Number of reflections | 2 |" in text
