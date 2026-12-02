"""The multiplicative step of MEM (mempy.calc_mem_step_factor)."""
import numpy

from cryspy.A_functions_base.mempy import MAX_MEM_STEP_EXPONENT, calc_mem_step_factor


def test_step_factor_is_exp_below_the_limit():
    exponent = numpy.array([-800., -3., 0., 2.5, 299.])
    numpy.testing.assert_array_equal(calc_mem_step_factor(exponent), numpy.exp(exponent))


def test_step_factor_stays_finite():
    # exp(800) overflows: the density would become inf and then NaN
    factor = calc_mem_step_factor(numpy.array([800., 1e6]))
    assert numpy.all(numpy.isfinite(factor))
    numpy.testing.assert_array_equal(factor, numpy.exp(MAX_MEM_STEP_EXPONENT))
