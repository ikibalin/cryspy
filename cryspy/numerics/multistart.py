"""Multistart minimization: the minima of a function from quasi-random starts.

Purely numerical, the meaning of the parameters is not used. The starts are
spread around the minimum found from the present values, on the scale of
each parameter (its value or its standard deviation, whichever is larger):
the magnitude from scale / e^radius to scale * e^radius on a logarithmic
axis (radius at most MAX_SIGMAS standard deviations of the parameter,
scaled by the goodness of fit: take_scaled_sigma)
and the opposite sign for a share of the starts, sampled by a
scrambled Sobol sequence (a quasi-random sequence that fills the space
evenly). The function is calculated at every start, which is cheap; the
local minimizations, which are not, start only from the points chosen by
the rule of the Multi-Level Single Linkage (MLSL): a point among the best
ones with no better point and no known minimum within the critical
distance (A. H. G. Rinnooy Kan, G. T. Timmer, Math. Program. 39 (1987) 27
and 57). The number of minima is estimated by the Bayesian rule of
C. G. E. Boender, A. H. G. Rinnooy Kan, Math. Program. 37 (1987) 59: w
distinct minima found by N local minimizations suggest w (N - 1) / (N - w
- 2) minima in all. No numerical method proves that a minimum is global;
these give the probability that a deeper one was missed.

For least squares the chi-squared test says whether a minimum may be
local: at the minimum of a complete model with right standard deviations
chi_sq follows the chi-squared distribution with n_point - n_parameter
degrees of freedom. A tiny p-value means a local minimum or an incomplete
model; the multistart tells which (no deeper minimum: the model).
"""
import math
from collections.abc import Callable

import numpy
import scipy.stats
from scipy.stats import qmc

SHARE_FLIPPED = 0.25  # share of the starts of a parameter with the opposite sign
MLSL_SIGMA = 4.  # constant of the critical distance of MLSL (> 2 for its convergence, 4 as Rinnooy Kan, Timmer)
SHARE_REDUCED = 0.2  # share of the best sample points from which local minimizations may start (gamma of MLSL)
# half-width of the logarithmic axis of the magnitude: from scale / 100 to scale * 100 (a refinement
# stuck at a small value finds a minimum two orders of magnitude away)
RADIUS = math.log(100.)
SAME_MINIMUM = 1e-2  # two local minima are one when their parameters differ by less than this share of the scale
# the starts of a parameter stay within this many standard deviations of the first minimum: a parameter
# known to 1e-4 of its value (a cell length) is not taken 100 times larger, where chi_sq is higher by
# ~1e12 and its calculation may not even fit in memory (the reflections of a 1000 Å cell)
MAX_SIGMAS = 1000.


def take_scale(value: numpy.ndarray, sigma: numpy.ndarray | None = None) -> numpy.ndarray:
    """Scale of every parameter, shape (n_param,): the larger of |value|
    and sigma; 1 when both are 0 (no other length is known)."""
    scale = numpy.abs(numpy.asarray(value, dtype=float))
    if sigma is not None:
        scale = numpy.maximum(scale, numpy.abs(numpy.asarray(sigma, dtype=float)))
    return numpy.where(scale > 0., scale, 1.)


def take_scaled_sigma(sigma: numpy.ndarray | None, chi_sq: float, n_point: int) -> numpy.ndarray | None:
    """Standard deviations of the parameters multiplied by sqrt(chi_sq/n)
    when it is above 1, as the esds scaled by the goodness of fit.

    A standard deviation is the curvature of chi_sq at the minimum: it
    shrinks as chi_sq grows (sigmas of the data too small, or a local
    minimum far from the data), while the distance to another minimum does
    not. Scaled, it is the uncertainty the misfit allows, independent of
    the scale of chi_sq.

    Parameters
    ----------
    sigma : numpy.ndarray or None
        Standard deviations, shape (n_param,), units of the parameters.
    chi_sq : float
        chi_sq of the minimum.
    n_point : int
        Number of points (or reflections) of chi_sq.

    Returns
    -------
    numpy.ndarray or None
        The scaled standard deviations, None without sigma.
    """
    if sigma is None:
        return None
    chi_sq_per_n = chi_sq / max(n_point, 1)
    factor = math.sqrt(chi_sq_per_n) if numpy.isfinite(chi_sq_per_n) and chi_sq_per_n > 1. else 1.
    return factor * numpy.abs(numpy.asarray(sigma, dtype=float))


def take_radius(scale: numpy.ndarray, sigma: numpy.ndarray | None = None) -> numpy.ndarray:
    """Half-width of the logarithmic axis of every parameter, shape
    (n_param,): RADIUS, or less, so that the magnitudes stay within
    MAX_SIGMAS standard deviations of the scale, ln(1 + MAX_SIGMAS sigma /
    scale); RADIUS for all without sigma."""
    scale = numpy.asarray(scale, dtype=float)
    if sigma is None:
        return numpy.full(scale.shape, RADIUS)
    relative = numpy.abs(numpy.asarray(sigma, dtype=float)) / scale
    return numpy.minimum(RADIUS, numpy.log1p(MAX_SIGMAS * relative))


def take_sign(value: numpy.ndarray) -> numpy.ndarray:
    """+1 or -1 of every value (+1 for 0)."""
    return numpy.where(numpy.asarray(value, dtype=float) < 0., -1., 1.)


def map_unit_to_values(unit: numpy.ndarray, value: numpy.ndarray, scale: numpy.ndarray,
                       radius: float | numpy.ndarray = RADIUS) -> numpy.ndarray:
    """Start points (n_point, n_param) of the points of the unit cube
    (n_point, 2 n_param): the first n_param coordinates give the magnitude
    scale * exp(radius (2 u - 1)), the others the sign, that of the value
    or the opposite one below SHARE_FLIPPED."""
    n_param = value.size
    radius = numpy.broadcast_to(numpy.asarray(radius, dtype=float), (n_param,))
    magnitude = scale[numpy.newaxis, :] * numpy.exp(radius[numpy.newaxis, :] * (2. * unit[:, :n_param] - 1.))
    sign = take_sign(value)[numpy.newaxis, :]
    return numpy.where(unit[:, n_param:] < SHARE_FLIPPED, -sign, sign) * magnitude


def map_values_to_unit(point: numpy.ndarray, value: numpy.ndarray, scale: numpy.ndarray,
                       radius: float | numpy.ndarray = RADIUS) -> numpy.ndarray:
    """Points of the unit cube (n_point, 2 n_param) of the points
    (n_point, n_param), the inverse of map_unit_to_values (a magnitude
    beyond the axis gives a coordinate outside [0, 1], a zero one 0)."""
    point = numpy.atleast_2d(numpy.asarray(point, dtype=float))
    magnitude = numpy.abs(point) / scale[numpy.newaxis, :]
    radius = numpy.broadcast_to(numpy.asarray(radius, dtype=float), (scale.size,))
    flag = magnitude > 0.
    u_magnitude = numpy.where(
        flag, 0.5 * (numpy.log(numpy.where(flag, magnitude, 1.)) / radius[numpy.newaxis, :] + 1.), 0.)
    flag_flipped = take_sign(point) != take_sign(value)[numpy.newaxis, :]
    u_sign = numpy.where(flag_flipped, 0.5 * SHARE_FLIPPED, 0.5 * (1. + SHARE_FLIPPED))
    return numpy.concatenate([u_magnitude, u_sign], axis=1)


def form_start_points(value: numpy.ndarray, scale: numpy.ndarray, n_start: int,
                      radius: float | numpy.ndarray = RADIUS,
                      seed: int = 0) -> tuple[numpy.ndarray, numpy.ndarray]:
    """Start points (n_start, n_param) and their points of the unit cube
    (n_start, 2 n_param) from a scrambled Sobol sequence (seeded: the same
    starts every time)."""
    value = numpy.asarray(value, dtype=float)
    sampler = qmc.Sobol(d=2 * value.size, scramble=True, seed=seed)
    # a power of 2 keeps the balance of the Sobol sequence
    unit = sampler.random_base2(int(math.ceil(math.log2(max(n_start, 2)))))[:n_start]
    return map_unit_to_values(unit, value, scale, radius), unit


def calc_critical_distance(n_sample: int, n_dimension: int, sigma: float = MLSL_SIGMA) -> float:
    """Critical distance of MLSL in the unit cube of n_dimension for
    n_sample points: pi^(-1/2) (Gamma(1 + n/2) sigma ln(N) / N)^(1/n)."""
    n_sample = max(n_sample, 2)
    return (math.gamma(1. + 0.5 * n_dimension) * sigma * math.log(n_sample) / n_sample) ** (1. / n_dimension) \
        / math.sqrt(math.pi)


def calc_unit_distance(unit: numpy.ndarray, unit_point: numpy.ndarray) -> numpy.ndarray:
    """Distances (n_point,) of the points of the unit cube (n_point, 2 n_param)
    to one point (2 n_param,): over the coordinates of the magnitudes, and
    infinite between different signs (other regions of the parameters)."""
    n_param = unit.shape[1] // 2
    flag_same_sign = numpy.all((unit[:, n_param:] < SHARE_FLIPPED) == (unit_point[n_param:] < SHARE_FLIPPED), axis=1)
    distance = numpy.linalg.norm(unit[:, :n_param] - unit_point[:n_param], axis=1)
    return numpy.where(flag_same_sign, distance, numpy.inf)


def select_mlsl_starts(unit: numpy.ndarray, f_value: numpy.ndarray, unit_minimum: numpy.ndarray,
                       share: float = SHARE_REDUCED, sigma: float = MLSL_SIGMA) -> list[int]:
    """Indices of the sample points, the best first, from which the local
    minimizations start by the rule of MLSL: among the share of the best
    points, those with no better point and no known minimum (unit_minimum,
    (n_minimum, 2 n_param)) within the critical distance (calc_unit_distance)."""
    f_value = numpy.asarray(f_value, dtype=float)
    n_sample = f_value.size
    distance_critical = calc_critical_distance(n_sample, unit.shape[1] // 2, sigma)
    l_selected = []
    for index in numpy.argsort(f_value)[:max(1, int(math.ceil(share * n_sample)))]:
        if not numpy.isfinite(f_value[index]):
            continue
        if numpy.any((f_value < f_value[index]) & (calc_unit_distance(unit, unit[index]) <= distance_critical)):
            continue
        if unit_minimum.size > 0 and numpy.any(calc_unit_distance(unit_minimum, unit[index]) <= distance_critical):
            continue
        l_selected.append(int(index))
    return l_selected


def estimate_number_of_minima(n_local: int, n_distinct: int) -> float:
    """Expected number of minima after n_local local minimizations that found
    n_distinct ones (Boender, Rinnooy Kan): w (N - 1) / (N - w - 2); inf
    when N <= w + 2 (too few minimizations to say)."""
    if n_local <= n_distinct + 2:
        return math.inf
    return n_distinct * (n_local - 1) / (n_local - n_distinct - 2)


def calc_chi_sq_p_value(chi_sq: float, n_point: int, n_parameter: int) -> float:
    """Probability of a chi_sq at least as large for a complete model with
    right standard deviations (chi-squared distribution with n_point -
    n_parameter degrees of freedom)."""
    return float(scipy.stats.chi2.sf(chi_sq, max(n_point - n_parameter, 1)))


def minimize_multistart(func: Callable, local_minimize: Callable, value, scale, n_start: int = 64,  # noqa: PLR0913
                        n_local: int = 4, radius: float | numpy.ndarray = RADIUS, seed: int = 0,
                        f_value: float | None = None) -> dict:
    """Minima of func from the present values and from quasi-random starts.

    Parameters
    ----------
    func : callable
        func(x) -> float, the function at the parameters x (n_param,);
        non-finite values are skipped.
    local_minimize : callable
        local_minimize(x) -> (x_minimum, f_minimum), a local minimization
        from x. It or func raises StopIteration to stop the search: the
        minima found by then are returned ("stopped": True).
    value : array-like
        Present parameters (n_param,): the first local minimization starts
        from them, the starts are spread around its minimum.
    scale : array-like
        Scale of every parameter (n_param,), take_scale.
    n_start : int
        Number of the sample points where func is calculated in a round:
        the starts are spread around the deepest minimum known, and again
        around a deeper one found (a new round), while local minimizations
        are left.
    n_local : int
        Largest number of local minimizations from the sample points (the
        one from the present values is not counted).
    radius : float or array-like
        Half-width of the logarithmic axis of the magnitudes, one or of
        every parameter (n_param,), take_radius.
    seed : int
        Seed of the scrambled Sobol sequence.
    f_value : float, optional
        func at value when value is already a local minimum: the first
        local minimization is skipped.

    Returns
    -------
    dict
        "minima": [{"x", "f", "n_found"}] by increasing f, the first is the
        deepest; "n_local": the local minimizations done (with the first);
        "n_start": the sample points of all rounds; "n_minima_estimate" (estimate_number_of_minima).
    """
    scale = numpy.asarray(scale, dtype=float)
    if f_value is None:
        x_first, f_first = local_minimize(numpy.asarray(value, dtype=float))
    else:
        x_first, f_first = value, f_value
    l_minimum: list[dict] = [{"x": numpy.asarray(x_first, dtype=float), "f": float(f_first), "n_found": 1}]
    d_count = {"n_local": 1, "n_sample": 0}
    try:
        search_minima(func, local_minimize, l_minimum, scale, d_count, n_start, n_local, radius, seed)
        flag_stopped = False
    except StopIteration:
        flag_stopped = True
    l_minimum.sort(key=lambda d_minimum: d_minimum["f"])
    return {"minima": l_minimum, "n_local": d_count["n_local"], "n_start": d_count["n_sample"],
            "n_minima_estimate": estimate_number_of_minima(d_count["n_local"], len(l_minimum)),
            "stopped": flag_stopped}


def add_minimum(l_minimum: list[dict], x_minimum: numpy.ndarray, f_minimum: float, scale: numpy.ndarray) -> None:
    """Count a local minimum: n_found + 1 of a known one within SAME_MINIMUM
    of the scale, or a new one."""
    x_minimum = numpy.asarray(x_minimum, dtype=float)
    for d_minimum in l_minimum:
        if numpy.all(numpy.abs(x_minimum - d_minimum["x"]) <= SAME_MINIMUM * scale):
            d_minimum["n_found"] += 1
            return
    l_minimum.append({"x": x_minimum, "f": float(f_minimum), "n_found": 1})


def search_minima(func: Callable, local_minimize: Callable, l_minimum: list[dict], scale: numpy.ndarray,  # noqa: PLR0913
                  d_count: dict, n_start: int, n_local: int, radius: float | numpy.ndarray,
                  seed: int) -> None:
    """Rounds of minimize_multistart: l_minimum and the counts d_count are
    changed in place. A deeper minimum found becomes the center of the
    starts of a new round while local minimizations are left."""
    for i_round in range(n_local):
        x_center, f_center = l_minimum[0]["x"], l_minimum[0]["f"]
        start, unit = form_start_points(x_center, scale, n_start, radius, seed + i_round)
        d_count["n_sample"] += start.shape[0]
        f_start = numpy.array([func(point) for point in start], dtype=float)
        f_start[~numpy.isfinite(f_start)] = numpy.inf
        distance_critical = calc_critical_distance(f_start.size, x_center.size)
        n_local_round = 0
        unit_known = map_values_to_unit(numpy.array([d["x"] for d in l_minimum]), x_center, scale, radius)
        for index in select_mlsl_starts(unit, f_start, unit_known):
            if d_count["n_local"] > n_local:
                break
            # a minimum found meanwhile takes the starts near it (MLSL)
            unit_known = map_values_to_unit(numpy.array([d["x"] for d in l_minimum]), x_center, scale, radius)
            if numpy.any(calc_unit_distance(unit_known, unit[index]) <= distance_critical):
                continue
            d_count["n_local"] += 1
            n_local_round += 1
            x_minimum, f_minimum = local_minimize(start[index])
            add_minimum(l_minimum, x_minimum, f_minimum, scale)
        l_minimum.sort(key=lambda d_minimum: d_minimum["f"])
        if n_local_round == 0 or d_count["n_local"] > n_local or l_minimum[0]["f"] >= f_center:
            return
