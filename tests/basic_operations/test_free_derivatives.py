"""Derivatives of chi_sq over the free parameters of the constraints, used
as the analytical gradient of the refinement."""
import numpy
import pytest

from cryspy.refinement.by_dictionary import calc_finite_difference_step, take_free_derivatives

WAY_A, WAY_B, WAY_C, WAY_D = (("crystal_x", name, (0, )) for name in ("a", "b", "c", "d"))


def test_free_derivatives_without_constraints_are_the_derivatives():
    der_free = take_free_derivatives(
        numpy.array([1., numpy.nan]), [WAY_A, WAY_B], [WAY_B, WAY_A], [], numpy.zeros((0, 2)))
    assert numpy.isnan(der_free[0]) and der_free[1] == 1.


def test_free_derivatives_take_the_dependent_ones_by_the_chain_rule():
    """c = 1 + 2 a: d chi_sq/da = 1 + 2 * 3; b keeps its unknown
    derivative, and the unknown derivative of d = 5 + b reaches b only."""
    matrix_m = numpy.array([[2., 0.], [0., 1.]])
    der_free = take_free_derivatives(
        numpy.array([1., numpy.nan, 3., numpy.nan]), [WAY_A, WAY_B, WAY_C, WAY_D], [WAY_A, WAY_B],
        [WAY_C, WAY_D], matrix_m)
    assert der_free[0] == pytest.approx(7.)
    assert numpy.isnan(der_free[1])


def test_free_derivatives_against_finite_differences_of_a_quadratic():
    """chi_sq = a^2 + b c with c = 1 + 2 a - b: d/da = 2a + 2b,
    d/db = c - b."""
    a, b = 0.3, -1.2
    c = 1. + 2. * a - b
    der_free = take_free_derivatives(
        numpy.array([2. * a, c, b]), [WAY_A, WAY_B, WAY_C], [WAY_A, WAY_B], [WAY_C], numpy.array([[2., -1.]]))

    def chi_sq(a, b):
        return a ** 2 + b * (1. + 2. * a - b)
    step = 1e-6
    numerical = [(chi_sq(a + step, b) - chi_sq(a - step, b)) / (2. * step),
                 (chi_sq(a, b + step) - chi_sq(a, b - step)) / (2. * step)]
    assert der_free == pytest.approx(numerical, rel=1e-8)


def test_finite_difference_step_is_relative_above_one():
    step = calc_finite_difference_step([0., 0.5, -200.])
    assert step[0] == step[1] == pytest.approx(numpy.sqrt(numpy.finfo(float).eps))
    assert step[2] == pytest.approx(200. * step[0])
