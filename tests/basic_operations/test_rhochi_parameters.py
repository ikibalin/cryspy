"""Parts of chi_sq shared by the experiments (procedure_rhochi.rhochi_parameters)."""
import numpy
import pytest

from cryspy.procedure_rhochi.rhochi_parameters import (
    calc_chi_sq_of_difference,
    calc_chi_sq_of_pattern,
    get_flags,
    take_measured_signal,
    take_parameter_names,
    take_way_names,
)


def test_names_of_the_refined_parameters():
    d_block = {"type_name": "crystal_fe",
               "atom_fract_xyz": numpy.zeros((3, 2)),
               "flags_atom_fract_xyz": numpy.array([[False, True], [False, False], [True, False]]),
               "atom_b_iso": numpy.zeros(2), "flags_atom_b_iso": numpy.array([False, False]),
               "inner": {"scale": numpy.ones(1), "flags_scale": numpy.array([True])}}
    assert list(get_flags(d_block)) == [("atom_fract_xyz", ), ("inner", "scale")]
    assert take_way_names("crystal_fe", ("atom_b_iso", ), numpy.array([True, False])) == [
        ("crystal_fe", "atom_b_iso", (0, ))]
    assert take_parameter_names(d_block) == [
        ("crystal_fe", "atom_fract_xyz", (0, 1)), ("crystal_fe", "atom_fract_xyz", (2, 0)),
        ("crystal_fe", "inner", "scale", (0, ))]


def test_chi_sq_of_the_difference_of_polarizations():
    plus = numpy.array([[10., 8., numpy.nan], [1., 1., 1.]])
    minus = numpy.array([[4., 6., 1.], [1., 1., 1.]])
    signal_plus, signal_minus = numpy.array([9., 8., 0.]), numpy.array([4., 5., 0.])
    # difference 6, 2 against 5, 3 with sigma sqrt(2): (1 + 1) / 2
    chi_sq, n_point = calc_chi_sq_of_difference(plus, minus, signal_plus, signal_minus, flag_skip_nan=True)
    assert chi_sq == pytest.approx(1.) and n_point == 2
    assert calc_chi_sq_of_difference(plus[:, :2], minus[:, :2], signal_plus[:2], signal_minus[:2]) == (
        pytest.approx(1.), 2)


def test_chi_sq_of_an_unpolarized_pattern():
    d_exp = {"signal_exp": numpy.array([[10., 20., 30.], [1., 2., 3.]])}
    dict_in_out = {}
    measured = take_measured_signal(d_exp, dict_in_out)
    assert dict_in_out["signal_exp"] is d_exp["signal_exp"]
    assert measured["flag_chi_sq_sum"] and not measured["flag_chi_sq_difference"]
    # the model is the sum of the halves and the background: 9 + 22 (+1, -1 sigma); point 3 excluded
    half = numpy.array([2., 5., 0.])
    chi_sq, n_point, dder = calc_chi_sq_of_pattern(
        measured, half, half, numpy.array([5., 12., 0.]), numpy.array([False, False, True]),
        flag_signal_model=True)
    assert chi_sq == pytest.approx(2.) and n_point == 2
    assert numpy.allclose(dder["signal_model"], [-2., 1., 0.])


def test_chi_sq_of_a_polarized_pattern():
    """The sum of the polarizations (excluded points and NaN left out) and
    their difference (NaN left out) with sigma added in quadrature."""
    plus = numpy.array([[10., 8., numpy.nan], [1., 1., 1.]])
    minus = numpy.array([[4., 6., 1.], [1., 1., 1.]])
    signal_plus, signal_minus = numpy.array([9., 8., 0.]), numpy.array([4., 5., 0.])
    background = numpy.array([2., 1., 0.])
    measured = take_measured_signal({"signal_exp_plus": plus, "signal_exp_minus": minus})
    assert numpy.allclose(measured["signal_sigma"], numpy.sqrt(2.))
    # sum 14, 14 against 15, 14: 1/2; difference 6, 2 against 5, 3: (1 + 1)/2
    chi_sq, n_point, _ = calc_chi_sq_of_pattern(
        measured, signal_plus, signal_minus, background, numpy.zeros(3, dtype=bool), flag_skip_nan=True)
    assert chi_sq == pytest.approx(1.5) and n_point == 4
    measured = take_measured_signal({"signal_exp_plus": plus, "signal_exp_minus": minus,
                                     "flag_chi_sq_difference": False})
    assert calc_chi_sq_of_pattern(
        measured, signal_plus, signal_minus, background, numpy.array([False, False, True]))[:2] == (
        pytest.approx(0.5), 2)
    # a point without data, not skipped: chi_sq is not a number
    assert calc_chi_sq_of_pattern(
        measured, signal_plus, signal_minus, background, numpy.zeros(3, dtype=bool))[0] == 1e30


def test_registry_of_the_powder_experiments():
    """The kinds of powder experiments are one registry, in the order in
    which their chi_sq and parameters are summed (pd, pd2d, tof)."""
    from cryspy.procedure_rhochi.rhochi_by_dictionary import POWDER_EXPERIMENTS
    from cryspy.procedure_rhochi.rhochi_pd import calc_chi_sq_for_pd_by_dictionary
    assert [prefix for prefix, _ in POWDER_EXPERIMENTS] == ["pd_", "pd2d_", "tof_"]
    assert POWDER_EXPERIMENTS[0][1] is calc_chi_sq_for_pd_by_dictionary
