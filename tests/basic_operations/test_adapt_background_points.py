"""Background points of a powder pattern placed between its peaks, with and
without the calculated peaks (numerics/profiles/background_points.py), on
synthetic patterns whose true background is known."""
import numpy
import pytest

from cryspy.numerics.profiles.background_points import (
    LEAST_DISTANCE,
    adapt_background_points,
    calc_background_by_points,
    calc_least_distance,
    calc_share_of_stretches_below,
)
from cryspy.refinement.experiments.pd import calc_background

FWHM = 0.4  # degrees


def form_pattern(seed: int = 7, flag_unexplained: bool = False):
    """2theta 10-130° in 0.05° steps: a background that falls and has a broad
    hump at 40°, peaks every 3.7° (the calculated ones), Poisson-like noise;
    flag_unexplained adds a narrow peak at 61.3° the model does not have."""
    rng = numpy.random.default_rng(seed)
    ttheta = numpy.arange(10., 130., 0.05)
    background = 300. * numpy.exp(-ttheta / 60.) + 40. * numpy.exp(-numpy.square((ttheta - 40.) / 8.))
    sigma_g = FWHM / 2.3548
    y_peaks = numpy.zeros_like(ttheta)
    for position in numpy.arange(12.3, 128., 3.7):
        y_peaks += 2000. * numpy.exp(-0.5 * numpy.square((ttheta - position) / sigma_g))
    y_true = background + y_peaks
    if flag_unexplained:
        y_true = y_true + 400. * numpy.exp(-0.5 * numpy.square((ttheta - 61.3) / sigma_g))
    sigma = numpy.sqrt(y_true)
    y_obs = y_true + sigma * rng.standard_normal(ttheta.size)
    return ttheta, y_obs, sigma, y_peaks, background


def adapt(ttheta, y_obs, sigma, y_peaks, x_point, y_point=None, least_distance: float = LEAST_DISTANCE):
    return adapt_background_points(ttheta, y_obs, sigma, y_peaks, numpy.ones(ttheta.size, dtype=bool),
                                   numpy.full(ttheta.size, FWHM), x_point, y_point, least_distance=least_distance)


def form_peaks(ttheta) -> numpy.ndarray:
    """The peaks of form_pattern (every 3.7° from 12.3°, 2000 counts)."""
    sigma_g = FWHM / 2.3548
    return sum(2000. * numpy.exp(-0.5 * numpy.square((ttheta - position) / sigma_g))
               for position in numpy.arange(12.3, 128., 3.7))


def calc_error_in_sigma(ttheta, sigma, background, d_result) -> float:
    """Largest error of the adapted background, in sigma of one point."""
    fitted = calc_background_by_points(ttheta, d_result["x_point"], d_result["y_point"])
    return float(numpy.max(numpy.abs(fitted - background) / sigma))


def test_interpolation_is_that_of_the_calculation():
    """The background of the adapted points is the one the calculation of
    the pattern takes (linear between the points, linear beyond the ends)."""
    ttheta = numpy.linspace(3., 90., 300)
    x_point, y_point = numpy.array([10., 25., 60.]), numpy.array([100., 80., 30.])
    expected = calc_background(ttheta, x_point, y_point)[0]
    assert numpy.allclose(calc_background_by_points(ttheta, x_point, y_point), expected, rtol=1e-12)


def test_from_the_two_ends_points_fill_the_pattern():
    """Started from zero intensities at the ends only (no assumption that the
    background is small): the adapted background follows the true one within
    the sigma of one point, its chi_sq/n is that of the noise, the points are
    no closer than the least distance, and the zero points are measured as
    far worse than the adapted ones."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern()
    d_result = adapt(ttheta, y_obs, sigma, y_peaks, numpy.array([10., 130.]), numpy.zeros(2))
    x_point = d_result["x_point"]
    assert x_point[0] == ttheta[0] and x_point[-1] == ttheta[-1]
    assert 4 <= x_point.size <= 20 and set(x_point[1:-1]) <= set(d_result["added"])
    assert numpy.all(numpy.isin(x_point, ttheta))  # at positions of the pattern
    # the hump at 40° gets points near it
    assert numpy.any(numpy.abs(x_point - 40.) < 10.)
    assert numpy.all(numpy.diff(x_point) >= calc_least_distance(ttheta, numpy.full(ttheta.size, FWHM),
                                                                 0.5 * (x_point[1:] + x_point[:-1])))
    assert calc_error_in_sigma(ttheta, sigma, background, d_result) < 1.
    assert d_result["chi_sq_present"] > 50. * d_result["chi_sq"]
    # no misfit above the noise: chi_sq/n <= 1 within its scatter (below 1
    # under the peaks, whose points weigh less than 1/sigma²)
    assert d_result["chi_sq"] / d_result["n_point"] < 1.1


def test_points_too_close_to_be_refined_are_removed():
    """A point every 0.5° (as many points of a background found from the
    pattern alone): the points left are at least three peak widths apart and
    describe the background as well."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=11)
    x_dense = numpy.arange(10., 130.1, 0.5)
    d_result = adapt(ttheta, y_obs, sigma, y_peaks, x_dense)
    x_point = d_result["x_point"]
    assert x_point.size < 25 and len(d_result["removed"]) > 200
    assert numpy.min(numpy.diff(x_point)) >= 3. * FWHM - 1e-9
    assert calc_error_in_sigma(ttheta, sigma, background, d_result) < 1.


def test_points_from_another_pattern_are_refitted():
    """Points of a background taken from another pattern (other intensities,
    other positions) are the start: their intensities are fitted again."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=3)
    d_result = adapt(ttheta, y_obs, sigma, y_peaks, numpy.array([5., 30., 55., 80., 105., 140.]))
    assert calc_error_in_sigma(ttheta, sigma, background, d_result) < 1.
    # the points outside the pattern are replaced by its ends
    assert d_result["x_point"][0] == ttheta[0] and d_result["x_point"][-1] == ttheta[-1]


def test_a_peak_the_model_does_not_explain_is_not_background():
    """A narrow peak the calculated pattern does not have (an impurity) is
    left out of the fit: no point goes to it and the background under it
    stays the true one."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=5, flag_unexplained=True)
    d_result = adapt(ttheta, y_obs, sigma, y_peaks, numpy.array([10., 130.]))
    assert d_result["n_peak_point"] > 0
    assert numpy.all(numpy.abs(d_result["x_point"] - 61.3) > 2. * FWHM)
    fitted = calc_background_by_points(ttheta, d_result["x_point"], d_result["y_point"])
    flag = numpy.abs(ttheta - 61.3) < FWHM
    assert numpy.max(numpy.abs(fitted - background)[flag] / sigma[flag]) < 1.


def test_excluded_points_carry_no_weight():
    """Excluded points (and those out of the range) are not fitted: wrong
    data there change nothing, and the ends are those of the included
    points."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=9)
    flag_in = (ttheta > 15.) & ~((ttheta > 70.) & (ttheta < 75.))
    y_wrong = numpy.where(flag_in, y_obs, 1e5)
    d_result = adapt_background_points(ttheta, y_wrong, sigma, y_peaks, flag_in, numpy.full(ttheta.size, FWHM),
                                       numpy.array([10., 130.]))
    assert d_result["x_point"][0] == ttheta[flag_in][0]
    fitted = calc_background_by_points(ttheta, d_result["x_point"], d_result["y_point"])
    assert numpy.max(numpy.abs(fitted - background)[flag_in] / sigma[flag_in]) < 1.


def test_without_calculated_peaks_the_points_lie_between_the_peaks():
    """Before any crystal (no calculated peaks) the peaks are found in the
    measured pattern and cut out: every point lies where the peaks are below
    the noise, the points are at least the least distance (5°) apart, and the
    background is the true one within the sigma of one point."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=13)
    d_result = adapt(ttheta, y_obs, sigma, numpy.zeros_like(ttheta), numpy.array([10., 130.]), numpy.zeros(2))
    x_point = d_result["x_point"]
    index = numpy.searchsorted(ttheta, x_point)
    assert numpy.all(form_peaks(ttheta)[index] < sigma[index])
    assert numpy.min(numpy.diff(x_point)) >= LEAST_DISTANCE
    assert d_result["n_peak_point"] > 0.3 * ttheta.size
    assert calc_error_in_sigma(ttheta, sigma, background, d_result) < 1.


def test_least_distance_is_a_parameter():
    """A larger least distance gives fewer points, none closer than it."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=17)
    d_5 = adapt(ttheta, y_obs, sigma, numpy.zeros_like(ttheta), numpy.array([10., 130.]))
    d_15 = adapt(ttheta, y_obs, sigma, numpy.zeros_like(ttheta), numpy.array([10., 130.]), least_distance=15.)
    assert numpy.min(numpy.diff(d_15["x_point"])) >= 15.
    assert d_15["x_point"].size < d_5["x_point"].size


def test_points_that_describe_the_pattern_are_kept():
    """A repeated adaptation keeps the points: the present points describe
    the pattern as well as the adapted ones (their chi_sq is the same)."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=19)
    d_first = adapt(ttheta, y_obs, sigma, numpy.zeros_like(ttheta), numpy.array([10., 130.]))
    d_again = adapt(ttheta, y_obs, sigma, numpy.zeros_like(ttheta), d_first["x_point"], d_first["y_point"])
    assert numpy.allclose(d_again["x_point"], d_first["x_point"]) and not d_again["added"]
    # the same within 1 %: the peaks are found again around the kept points
    assert d_again["chi_sq_present"] == pytest.approx(d_again["chi_sq"], rel=0.01)


def test_between_overlapping_peaks_the_points_go_to_the_valleys():
    """A cluster of overlapping broad peaks (every 2° at 94-104°, as at high
    angles) without calculated peaks: the points in the cluster are at the
    floors of its valleys, not on its peaks, and the background outside the
    cluster stays the true one."""
    ttheta, y_obs, sigma, y_peaks, background = form_pattern(seed=23)
    centres = numpy.arange(94., 104.1, 2.)
    cluster = sum(300. * numpy.exp(-0.5 * numpy.square((ttheta - centre) / (1. / 2.3548))) for centre in centres)
    d_result = adapt(ttheta, y_obs + cluster, numpy.sqrt(numpy.square(sigma) + cluster), numpy.zeros_like(ttheta),
                     numpy.array([10., 130.]))
    x_point = d_result["x_point"]
    x_in = x_point[(x_point > centres[0]) & (x_point < centres[-1])]
    assert numpy.all(numpy.min(numpy.abs(x_in[:, None] - centres[None, :]), axis=1) > 0.6)
    fitted = calc_background_by_points(ttheta, x_point, d_result["y_point"])
    flag_out = (ttheta < 90.) | (ttheta > 108.)
    assert numpy.max(numpy.abs(fitted - background)[flag_out] / sigma[flag_out]) < 1.


def test_a_background_under_the_floors_of_the_pattern_is_found():
    """A background fitted to the pattern is most of the floor of every
    stretch of 5 degrees, also when the tails of the peaks raise the floor
    by many sigma; zero intensities (points of a new experiment) or a third
    of the true background are not."""
    ttheta, y_obs, sigma, _, background = form_pattern(seed=3)
    assert calc_share_of_stretches_below(ttheta, y_obs, sigma, background) < 0.1
    assert calc_share_of_stretches_below(ttheta, y_obs, sigma, numpy.zeros_like(ttheta)) == 1.
    assert calc_share_of_stretches_below(ttheta, y_obs, sigma, 0.3 * background) == 1.
    # the tails of peaks raise the floor of a dense pattern by many sigma: not too low
    y_tails = y_obs + 0.4 * background
    assert calc_share_of_stretches_below(ttheta, y_tails, numpy.sqrt(y_tails), background) == 0.
    assert calc_share_of_stretches_below(ttheta[:10], y_obs[:10], sigma[:10], background[:10]) == 0.


def test_background_points_under_a_continuum_of_peaks_have_a_high_inflation():
    """Peaks 3 apart below 40 and 0.5 apart above 45 (the continuum of the
    overlapping reflections at high angles): a sum of them (>= 0) gives
    the hat functions of the points at 70, 85 and 100 almost exactly, so a
    profile matching with free intensities cannot tell their background
    from the peaks; a point whose hat reaches the separate peaks or the
    gap between them is determined."""
    from cryspy.numerics.profiles.background_points import (
        MAX_BACKGROUND_INFLATION,
        calc_background_basis,
        calc_background_inflation,
    )
    x = numpy.linspace(0., 100., 1001)
    position = numpy.concatenate([numpy.arange(5., 40., 3.), numpy.arange(45., 106., 0.5)])
    column = numpy.exp(-0.5 * numpy.square((x[:, numpy.newaxis] - position[numpy.newaxis, :]) / 0.6))
    x_point = numpy.array([10., 30., 50., 70., 85., 100.])
    basis = calc_background_basis(x, x_point)
    assert numpy.allclose(basis.sum(axis=1), 1.)  # a constant background is the sum of the hats
    inflation = calc_background_inflation(basis, column, numpy.ones(x.size))
    assert numpy.all(inflation[:3] < 10.) and numpy.all(inflation[3:] > MAX_BACKGROUND_INFLATION)
    assert numpy.all(calc_background_inflation(basis, column[:, :0], numpy.ones(x.size)) == 1.)
