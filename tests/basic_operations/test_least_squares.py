"""Least squares of the residuals (refinement/by_dictionary.py,
minimize_least_squares) and the residuals of chi_sq
(numerics/agreement_factors.py)."""
import numpy
import pytest

from cryspy.numerics.agreement_factors import calc_chi_sq_by_signal
from cryspy.refinement.by_dictionary import minimize_least_squares


def test_residuals_give_the_chi_sq():
    """The residuals collected by calc_chi_sq_by_signal are those of chi_sq:
    without the excluded points, the NaN skipped, clipped at residual_max."""
    rng = numpy.random.default_rng(0)
    signal_exp, signal_model = rng.normal(10., 3., 50), numpy.full(50, 10.)
    signal_sigma = numpy.full(50, 0.5)
    signal_exp[3] = numpy.nan
    included = numpy.ones(50, dtype=bool)
    included[:5] = False
    for kwargs in ({"included_points": included}, {"flag_skip_nan": True, "residual_max": 1.}):
        l_residual = []
        chi_sq = calc_chi_sq_by_signal(signal_exp, signal_sigma, signal_model, l_residual=l_residual, **kwargs)[0]
        residual = numpy.concatenate(l_residual)
        assert float(residual @ residual) == pytest.approx(chi_sq, rel=1e-12)
    assert residual.size == 49 and residual.max() <= 1.


def test_a_badly_scaled_problem_is_solved():
    """A peak of 1e4 counts with sigmas of 0.1 (chi_sq of 1e9 at the start,
    as in testRR) and parameters of different scales (height 1e4, width
    0.3, background 5): the least squares find the parameters of the
    model, independent of the scale of chi_sq."""
    x = numpy.linspace(-3., 3., 200)
    p_true = numpy.array([1e4, 0.3, 5.])

    def calc_model(p):
        return p[0] * numpy.exp(-0.5 * numpy.square(x / p[1])) + p[2]

    rng = numpy.random.default_rng(1)
    y_exp = calc_model(p_true) + rng.normal(0., 0.1, x.size)
    l_iteration = []
    result = minimize_least_squares(lambda p: (y_exp - calc_model(p)) / 0.1, numpy.array([7e3, 0.45, 50.]),
                                    l_iteration.append)
    # the covariance of the parameters is 2 hess_inv (hess_inv: the inverse of the Hessian 2 J^T J of chi_sq)
    sigma = numpy.sqrt(2. * numpy.diag(result.hess_inv))
    assert numpy.all(numpy.abs(result.x - p_true) < 4. * sigma)
    assert numpy.all(sigma < 1e-2 * p_true)
    assert result.fun == pytest.approx(x.size, rel=0.3)  # chi_sq/n near 1
    assert len(l_iteration) == result.nit - 1  # every iteration but the first


def test_the_callback_stops_the_least_squares():
    class Stop(Exception):
        pass

    def stop(_):
        raise Stop()

    with pytest.raises(Stop):
        minimize_least_squares(lambda p: numpy.array([p[0] - 1., 10. * (p[1] - p[0] ** 2)]),
                               numpy.array([-1.2, 1.]), stop)


def test_bounds_keep_the_parameters_where_the_model_is_defined():
    """The unbounded minimum of p[0] is -1 and the model is not defined
    above p[1] = 2 (NaN): with the bounds p[0] stays at 0, p[1] reaches 2
    from below and the Jacobian is taken backwards there."""
    l_param = []

    def calc_residual(p):
        l_param.append(p.copy())
        if p[1] > 2.:
            return numpy.full(2, numpy.nan)
        return numpy.array([p[0] + 1., 3. - p[1]])

    result = minimize_least_squares(calc_residual, numpy.array([1., 0.5]), lambda _: None,
                                    bounds=(numpy.array([0., -numpy.inf]), numpy.array([numpy.inf, 2.])))
    assert result.x == pytest.approx([0., 2.], abs=1e-6)
    assert result.fun == pytest.approx(2., rel=1e-6)
    point = numpy.array(l_param)
    assert point[:, 0].min() >= 0. and point[:, 1].max() <= 2.


def test_start_beyond_a_bound_is_clipped():
    result = minimize_least_squares(lambda p: numpy.array([p[0] - 3.]), numpy.array([-5.]), lambda _: None,
                                    bounds=(numpy.array([0.]), numpy.array([10.])))
    assert result.x == pytest.approx([3.], abs=1e-6)


def test_a_parameter_without_effect_keeps_its_value():
    """The residuals do not depend on p[2] (the scale of a phase in a
    profile matching): it stays at its start value with sigma 0, and the
    others reach the minimum. scipy.optimize.least_squares alone moved it
    by about a hundred (the singular value of its column of zeros is a
    rounding error, not zero)."""
    x = numpy.linspace(0., 1., 30)
    y_exp = 2. + 3. * x + 0.5 * numpy.sin(7. * x)

    def calc_residual(p):
        return (y_exp - p[0] - p[1] * x - p[3] * numpy.sin(7. * x)) / 0.1

    for start in ([1., 1., 1., 0.], [10., -4., 1., 2.], [0.5, 0.5, 5., 0.1]):
        result = minimize_least_squares(calc_residual, numpy.array(start), lambda _: None)
        assert result.x == pytest.approx([2., 3., start[2], 0.5], abs=1e-6)
        assert numpy.all(result.hess_inv[2] == 0.) and numpy.all(result.hess_inv[:, 2] == 0.)
        assert result.hess_inv[0, 0] > 0.


def test_a_parameter_that_matters_later_is_minimized():
    """p[1] does not change the residuals while p[0] = 0 (a direction of a
    moment of zero size): the least squares go on with it once p[0] has
    moved, and every iteration but the first calls the callback."""
    x = numpy.linspace(0., 1., 30)
    y_exp = 2. * x + 1. * numpy.square(x)

    def calc_residual(p):
        return (y_exp - p[0] * x - p[0] * p[1] * numpy.square(x)) / 0.1

    l_iteration = []
    result = minimize_least_squares(calc_residual, numpy.array([0., 0.1]), l_iteration.append)
    assert result.x == pytest.approx([2., 0.5], abs=1e-6)
    assert numpy.all(numpy.diag(result.hess_inv) > 0.)
    assert len(l_iteration) == result.nit - 1
