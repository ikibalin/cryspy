"""Parts of chi_sq shared by the experiments (refinement.stages.chi_sq)."""
import numpy
import pytest

from cryspy.numerics.agreement_factors import (
    calc_chi_sq_by_signal,
    calc_chi_sq_derivatives_by_model_derivatives,
)
from cryspy.refinement.stages.chi_sq import (
    calc_chi_sq_of_difference,
    calc_chi_sq_of_pattern,
    collect_parameter_derivatives,
    form_unknown_derivatives,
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


def test_collector_of_the_derivatives_by_the_flags():
    """Columns in the order of the names; an array known for one signal has
    zero derivatives of the other one, an array known for none NaN."""
    d_block = {"type_name": "pd_a",
               "scale": numpy.ones(2), "flags_scale": numpy.array([False, True]),
               "offset": numpy.zeros(1), "flags_offset": numpy.array([True]),
               "width": numpy.zeros(3), "flags_width": numpy.array([True, False, True])}
    dder_scale = numpy.arange(8.).reshape(4, 2)
    dder_width = numpy.arange(12.).reshape(4, 3)
    (dder_plus, dder_minus), l_name = collect_parameter_derivatives(
        d_block, [{"scale": dder_scale}, {"width": dder_width}], (4, ))
    assert l_name == [("pd_a", "scale", (1, )), ("pd_a", "offset", (0, )),
                      ("pd_a", "width", (0, )), ("pd_a", "width", (2, ))]
    assert numpy.array_equal(dder_plus[:, 0], dder_scale[:, 1])
    assert numpy.array_equal(dder_minus[:, 0], numpy.zeros(4))
    assert numpy.isnan(dder_plus[:, 1]).all() and numpy.isnan(dder_minus[:, 1]).all()
    assert numpy.array_equal(dder_minus[:, 2:], dder_width[:, [0, 2]])
    assert numpy.array_equal(dder_plus[:, 2:], numpy.zeros((4, 2)))
    der_chi_sq, dder_chi_sq, l_name_all = form_unknown_derivatives([d_block, d_block], True)
    assert l_name_all == l_name + l_name and numpy.isnan(dder_chi_sq).all() and dder_chi_sq.shape == (8, 8)
    assert not form_unknown_derivatives([d_block], False)[0].any()


def test_gauss_newton_derivatives_of_chi_sq():
    """A model linear in its parameters: the Gauss-Newton derivatives are
    exact; checked against finite differences. A NaN column (no analytical
    derivative) gives NaN in its row and column only."""
    rng = numpy.random.default_rng(5)
    design = rng.normal(size=(6, 5, 3))  # a 2D pattern (6, 5) and 3 parameters
    signal_exp, sigma = rng.normal(size=(6, 5)), 0.5 + rng.random((6, 5))
    included = rng.random((6, 5)) > 0.2

    def chi_sq_of(parameter):
        return calc_chi_sq_by_signal(signal_exp, sigma, design @ parameter, included_points=included,
                                     flag_signal_model=True)

    parameter = numpy.array([0.3, -0.2, 0.5])
    _, dder_model = chi_sq_of(parameter)
    der_chi_sq, dder_chi_sq = calc_chi_sq_derivatives_by_model_derivatives(
        dder_model["signal_model"], dder_model["signal_model_signal_model"], design)
    step = 1e-5
    for i_p in range(3):
        shift = numpy.zeros(3)
        shift[i_p] = step
        der_numerical = (chi_sq_of(parameter + shift)[0] - chi_sq_of(parameter - shift)[0]) / (2. * step)
        assert der_chi_sq[i_p] == pytest.approx(der_numerical, rel=1e-6)
        der_shifted = calc_chi_sq_derivatives_by_model_derivatives(
            chi_sq_of(parameter + shift)[1]["signal_model"], dder_model["signal_model_signal_model"], design)[0]
        assert numpy.allclose(dder_chi_sq[i_p], (der_shifted - der_chi_sq) / step, rtol=1e-5)
    design[0, 0, 1] = numpy.nan
    der_nan, dder_nan = calc_chi_sq_derivatives_by_model_derivatives(
        dder_model["signal_model"], dder_model["signal_model_signal_model"], design)
    assert numpy.isnan(der_nan[1]) and numpy.isnan(dder_nan[1]).all() and numpy.isnan(dder_nan[:, 1]).all()
    assert numpy.allclose(dder_nan[numpy.ix_([0, 2], [0, 2])], dder_chi_sq[numpy.ix_([0, 2], [0, 2])])


def test_registry_of_the_experiments(monkeypatch):
    """The kinds of experiments are one registry, in the order in which their
    chi_sq and parameters are summed; the single crystal finds the crystal
    of its phase."""
    from cryspy.exceptions import RefinementError
    from cryspy.refinement import by_dictionary as rhochi_by_dictionary
    from cryspy.refinement.experiments.pd import calc_chi_sq_for_pd_by_dictionary
    assert [prefix for prefix, _ in rhochi_by_dictionary.EXPERIMENTS] == [
        "diffrn_", "pd_", "pd2d_", "tof_", "magnetization_"]
    assert rhochi_by_dictionary.EXPERIMENTS[1][1] is calc_chi_sq_for_pd_by_dictionary

    l_crystal = []

    def fake_diffrn(dict_diffrn, dict_crystal, **kwargs):
        l_crystal.append(dict_crystal)
        return 0., 0, numpy.zeros(0), numpy.zeros((0, 0)), []

    d_fe, d_co = {"name": "Fe"}, {"name": "co"}
    monkeypatch.setattr(rhochi_by_dictionary, "calc_chi_sq_for_diffrn_by_dictionary", fake_diffrn)
    calc = rhochi_by_dictionary.calc_chi_sq_for_diffrn_by_crystals
    calc({"phase_name": numpy.array(["CO"])}, [d_fe, d_co])
    calc({"phase_name": numpy.array([""])}, [d_fe, d_co])
    assert l_crystal == [d_co, d_fe]
    with pytest.raises(RefinementError, match="The phase 'ni' names no crystal"):
        calc({"phase_name": numpy.array(["Ni"])}, [d_fe, d_co])
