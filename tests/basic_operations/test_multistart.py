"""Multistart minimization (cryspy/numerics/multistart.py) on analytic functions."""
import math

import numpy
import pytest
import scipy.optimize

from cryspy.numerics.multistart import (
    SHARE_FLIPPED,
    calc_chi_sq_p_value,
    calc_critical_distance,
    estimate_number_of_minima,
    form_start_points,
    map_values_to_unit,
    minimize_multistart,
    select_mlsl_starts,
    take_radius,
    take_scale,
    take_scaled_sigma,
)


def calc_double_well(x):
    """Separable double well: the minimum near (-1, ..., -1) is the deepest,
    the one near (+1, ..., +1), where the tests start, the shallowest."""
    x = numpy.asarray(x, dtype=float)
    return float(numpy.sum((x**2 - 1.)**2 + 0.3 * x))


def form_local_minimize(func, counter):
    def local_minimize(x):
        counter.append(1)
        res = scipy.optimize.minimize(func, x, method="BFGS")
        return res.x, res.fun
    return local_minimize


def test_scale_is_the_larger_of_value_and_sigma():
    scale = take_scale(numpy.array([2., -0.1, 0.]), numpy.array([0.5, 0.3, 0.]))
    assert numpy.allclose(scale, [2., 0.3, 1.])


def test_start_points_spread_magnitudes_and_flip_signs():
    value = numpy.array([1., -2., 0.5])
    scale = take_scale(value)
    start, unit = form_start_points(value, scale, 64, radius=3., seed=1)
    assert start.shape == (64, 3) and unit.shape == (64, 6)
    ratio = numpy.abs(start) / scale
    # the magnitude covers both sides of the scale, from scale/e^3 to scale*e^3
    assert ratio.min() >= math.exp(-3.) and ratio.max() <= math.exp(3.)
    assert ratio.min() < 0.2 and ratio.max() > 5.
    share_flipped = numpy.mean(numpy.sign(start) != numpy.sign(value))
    assert share_flipped == pytest.approx(SHARE_FLIPPED, abs=0.07)
    # the same seed gives the same starts
    start_again, _ = form_start_points(value, scale, 64, radius=3., seed=1)
    assert numpy.allclose(start, start_again)


def test_unit_mapping_is_inverted():
    value = numpy.array([1., -2., 0.5])
    scale = take_scale(value)
    start, unit = form_start_points(value, scale, 16, seed=2)
    unit_back = map_values_to_unit(start, value, scale)
    n_param = value.size
    assert numpy.allclose(unit_back[:, :n_param], unit[:, :n_param])
    assert numpy.all((unit_back[:, n_param:] < SHARE_FLIPPED) == (unit[:, n_param:] < SHARE_FLIPPED))


def test_critical_distance_decreases_with_the_sample():
    assert calc_critical_distance(1000, 3) < calc_critical_distance(100, 3) < calc_critical_distance(10, 3)


def test_mlsl_skips_points_near_a_better_one_or_a_minimum():
    unit = numpy.array([[0.50, 0.9], [0.51, 0.9], [0.95, 0.9], [0.05, 0.9]])
    f_value = numpy.array([1., 0.5, 2., 3.])
    l_index = select_mlsl_starts(unit, f_value, numpy.zeros((0, 2)), share=1., sigma=0.1)
    # point 0 has the better point 1 next to it
    assert l_index == [1, 2, 3]
    l_index = select_mlsl_starts(unit, f_value, numpy.array([[0.95, 0.9]]), share=1., sigma=0.1)
    assert l_index == [1, 3]
    # another sign is another region: point 1 flipped does not hide point 0
    unit[1, 1] = 0.1
    assert select_mlsl_starts(unit, f_value, numpy.zeros((0, 2)), share=1., sigma=0.1) == [1, 0, 2, 3]


def test_number_of_minima_estimate():
    assert estimate_number_of_minima(10, 2) == pytest.approx(2. * 9. / 6.)
    assert estimate_number_of_minima(4, 2) == math.inf
    # many minimizations that find one minimum suggest that there is one
    assert estimate_number_of_minima(50, 1) == pytest.approx(49. / 47.)


def test_chi_sq_p_value():
    # chi_sq equal to the degrees of freedom is usual, three times larger is not
    assert calc_chi_sq_p_value(100., 110, 10) == pytest.approx(0.48, abs=0.02)
    assert calc_chi_sq_p_value(300., 110, 10) < 1e-15


@pytest.mark.parametrize("n_param, n_local", [(1, 4), (3, 12)])
def test_multistart_leaves_the_shallow_minimum(n_param, n_local):
    # 2^n_param minima: the deepest one has all signs flipped
    value = numpy.ones(n_param)
    counter = []
    local_minimize = form_local_minimize(calc_double_well, counter)
    x_local, f_local = local_minimize(value)
    assert numpy.all(x_local > 0.)
    counter.clear()
    d_out = minimize_multistart(calc_double_well, local_minimize, value, take_scale(value), n_start=64,
                                n_local=n_local)
    x_best = d_out["minima"][0]["x"]
    assert numpy.allclose(x_best, -1.04, atol=0.02)
    assert d_out["minima"][0]["f"] < f_local - 0.5 * n_param
    assert d_out["n_local"] == len(counter) <= n_local + 1
    f_found = [d_minimum["f"] for d_minimum in d_out["minima"]]
    assert f_found == sorted(f_found)


def test_multistart_of_a_single_minimum_keeps_it():
    def calc_bowl(x):
        return float(numpy.sum((numpy.asarray(x) - 2.)**2))
    value = numpy.array([2.5, 1.5])
    d_out = minimize_multistart(calc_bowl, form_local_minimize(calc_bowl, []), value, take_scale(value),
                                n_start=32, n_local=6)
    assert numpy.allclose(d_out["minima"][0]["x"], 2., atol=1e-4)
    assert len(d_out["minima"]) == 1
    assert d_out["minima"][0]["n_found"] == d_out["n_local"]


def test_starts_of_a_well_known_parameter_stay_within_its_sigmas():
    """A cell length 10.27 known to 0.002 and a parameter 0.5 known to 0.5:
    the starts took the cell length 100 times larger (1000 Å), whose
    reflections did not fit in memory (MemoryError in R&R). Its starts stay
    within MAX_SIGMAS sigmas, the other one keeps two orders of magnitude."""
    value, sigma = numpy.array([10.27, 0.5]), numpy.array([0.002, 0.5])
    scale = take_scale(value, sigma)
    radius = take_radius(scale, sigma)
    assert radius[1] == pytest.approx(math.log(100.))
    assert radius[0] == pytest.approx(math.log1p(1000. * 0.002 / 10.27))
    assert numpy.all(take_radius(scale) == pytest.approx(math.log(100.)))
    l_point = []

    def func(x):
        l_point.append(numpy.abs(x))
        return float(numpy.sum(numpy.square((x - value) / sigma)))

    def local_minimize(x):
        return value.copy(), 0.

    minimize_multistart(func, local_minimize, value, scale, n_start=32, n_local=2, radius=radius)
    point = numpy.array(l_point)
    assert numpy.all(point[:, 0] <= 10.27 * numpy.exp(radius[0]) * (1. + 1e-12))
    assert numpy.all(point[:, 0] >= 10.27 * numpy.exp(-radius[0]) * (1. - 1e-12))
    assert point[:, 1].max() > 5.  # the parameter of a large sigma is still taken far
    start, unit = form_start_points(value, scale, 16, radius)
    assert numpy.allclose(map_values_to_unit(start, value, scale, radius)[:, :2], unit[:, :2])


def test_sigmas_are_scaled_by_the_goodness_of_fit():
    """A local minimum with chi_sq/n = 1040 and sigma 0.0018 of chi_11 =
    0.25 (Ho2Ti2O7, the deeper minimum at 3.33 is 1700 sigmas away): the
    sigma scaled by sqrt(chi_sq/n) gives the starts two orders of
    magnitude, the sigma itself only a factor 8. A fit within the errors
    keeps its sigmas."""
    sigma = numpy.array([0.0018])
    assert take_scaled_sigma(sigma, 1040. * 94, 94) == pytest.approx(0.0018 * math.sqrt(1040.))
    assert take_scaled_sigma(sigma, 0.5 * 94, 94) == pytest.approx(0.0018)
    assert take_scaled_sigma(None, 1., 1) is None
    scale = take_scale(numpy.array([0.25]), sigma)
    assert take_radius(scale, sigma)[0] < math.log(10.)
    assert take_radius(scale, take_scaled_sigma(sigma, 1040. * 94, 94))[0] == pytest.approx(math.log(100.))
