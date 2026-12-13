"""Background and peaks of a measured 1D powder pattern, without a model.

- ``calc_background_point_indices``: the fewest points of a smooth
  background whose linear interpolation stays within a tolerance, kept
  about ``min_distance`` apart (the background is a slow function: few
  points are refined steadily, many points take the intensity of the
  peaks).
- ``find_pattern_peaks``: the peaks of the pattern above the background
  (position by a parabola through the three highest points, height in
  sigma), for the indexing and for the peaks the model does not explain.
- ``calc_peak_widths`` and ``flag_single_peaks``: the full width at half
  maximum of the peaks found and whether a peak is one reflection, not a
  blend of several (much wider than a single peak at its position): the
  position of a blend is not that of a reflection, and the indexing
  takes the single peaks only.

All positions are in the units of x (2theta in degrees, or time in μs).
"""
import numpy

MIN_DISTANCE_BACKGROUND = 5.  # degrees between background points: a wish, not a hard limit
PEAK_SIGMA = 5.  # height of a peak above the background, in sigma
N_SMOOTH = 3  # points of the smoothing of the residual in sigma
# a peak wider than this times a single peak at its position is a blend of reflections
MAX_WIDTH_RATIO = 1.5


def calc_background_point_indices(x, y_bkg, tolerance: float, min_distance: float = MIN_DISTANCE_BACKGROUND,
                                  max_points: int = 60) -> numpy.ndarray:
    """Indices of the fewest points of the background y_bkg (n,) at x (n,)
    whose linear interpolation deviates from y_bkg by less than tolerance.

    The ends are taken first; then the point of the largest deviation is
    added, among the points at least min_distance from the taken ones. When
    no such point deviates by more than tolerance but a closer one deviates
    by more than 3 tolerance (a sharp bend of the background), points at
    min_distance/2 are allowed: the distance is a wish, not a limit.

    Returns
    -------
    numpy.ndarray
        Sorted indices into x.
    """
    x, y_bkg = numpy.asarray(x, dtype=float), numpy.asarray(y_bkg, dtype=float)
    if x.size <= 2:
        return numpy.arange(x.size)
    l_index = [0, x.size - 1]
    while len(l_index) < max_points:
        index = numpy.array(sorted(l_index))
        deviation = numpy.abs(y_bkg - numpy.interp(x, x[index], y_bkg[index]))
        distance = numpy.min(numpy.abs(x[:, numpy.newaxis] - x[index][numpy.newaxis, :]), axis=1)
        flag = (distance >= min_distance) & (deviation > tolerance)
        if not numpy.any(flag):
            flag = (distance >= 0.5 * min_distance) & (deviation > 3. * tolerance)
            if not numpy.any(flag):
                break
        l_index.append(int(numpy.argmax(numpy.where(flag, deviation, -1.))))
    return numpy.array(sorted(l_index))


def find_pattern_peaks(x, y, sigma, y_bkg, min_sigma: float = PEAK_SIGMA, max_peaks: int = 60) -> list:
    """Peaks of a measured pattern above its background.

    Parameters
    ----------
    x, y, sigma, y_bkg : numpy.ndarray
        (n,) position (sorted), intensity, its sigma, background.
    min_sigma : float
        Least height of a peak above the background in sigma (of the
        residual smoothed over N_SMOOTH points).
    max_peaks : int
        The strongest peaks kept.

    Returns
    -------
    list of (float, float)
        (position, height in sigma), sorted by the position. The position is
        the top of a parabola through the three highest points.
    """
    x, y = numpy.asarray(x, dtype=float), numpy.asarray(y, dtype=float)
    sigma = numpy.where(numpy.asarray(sigma, dtype=float) > 0., sigma, numpy.inf)
    z_value = (y - numpy.asarray(y_bkg, dtype=float)) / sigma
    smooth = numpy.convolve(z_value, numpy.ones(N_SMOOTH) / N_SMOOTH, mode="same") * numpy.sqrt(N_SMOOTH)
    l_peak = []
    for index in numpy.flatnonzero(smooth > min_sigma):
        if index == 0 or index == x.size - 1:
            continue
        lo, hi = max(index - 2, 0), min(index + 3, x.size)
        # the top of the intensity only: on a top of two points of coarse
        # steps the highest significance may be the next point (sigma
        # differs point by point), and both points were lost
        if y[index] < y[lo:hi].max():
            continue
        y_0, y_1, y_2 = y[index - 1], y[index], y[index + 1]
        denominator = y_0 - 2. * y_1 + y_2
        delta = 0.5 * (y_0 - y_2) / denominator if denominator < 0. else 0.
        step = 0.5 * (x[index + 1] - x[index - 1])
        l_peak.append((float(x[index] + numpy.clip(delta, -0.5, 0.5) * step), float(smooth[index])))
    l_peak.sort(key=lambda peak: -peak[1])
    l_out: list = []
    for position, height in l_peak:  # one peak in a window of 3 steps
        step = float(numpy.median(numpy.diff(x))) if x.size > 1 else 0.
        if all(abs(position - other) > 3. * step for other, _ in l_out):
            l_out.append((position, height))
        if len(l_out) == max_peaks:
            break
    return sorted(l_out)


def calc_peak_widths(x, y, y_bkg, positions) -> numpy.ndarray:
    """Full width at half maximum of the peaks of a measured pattern.

    Parameters
    ----------
    x, y, y_bkg : numpy.ndarray
        (n,) position (sorted), intensity and background.
    positions : array-like
        (n_peak,) positions of the peaks (find_pattern_peaks).

    Returns
    -------
    numpy.ndarray
        (n_peak,) widths in the units of x: between the points where the
        intensity above the background falls to half of that at the peak
        (linear interpolation); a blend of reflections gives the width of
        the whole group.
    """
    x = numpy.asarray(x, dtype=float)
    residual = numpy.asarray(y, dtype=float) - numpy.asarray(y_bkg, dtype=float)
    l_width = []
    for position in numpy.atleast_1d(numpy.asarray(positions, dtype=float)):
        index = int(numpy.argmin(numpy.abs(x - position)))
        half = 0.5 * residual[index]
        below = numpy.flatnonzero(residual <= half)
        left, right = below[below < index], below[below > index]
        if half <= 0. or left.size == 0 or right.size == 0:
            l_width.append(numpy.inf)  # no half height on a side: not a measured single peak
            continue
        i_left, i_right = left[-1], right[0]
        x_left = numpy.interp(half, residual[i_left:i_left + 2], x[i_left:i_left + 2])
        x_right = numpy.interp(half, residual[i_right - 1:i_right + 1][::-1], x[i_right - 1:i_right + 1][::-1])
        l_width.append(float(x_right - x_left))
    return numpy.array(l_width)


def flag_single_peaks(positions, widths, max_ratio: float = MAX_WIDTH_RATIO) -> numpy.ndarray:
    """Whether every peak is a single reflection, not a blend of several.

    The width of a single reflection is found from the pattern itself
    (estimate_single_peak_widths), not from the resolution of the
    instrument: the resolution of a new experiment is often a default
    that is not refined yet.

    Parameters
    ----------
    positions, widths : array-like
        (n_peak,) positions and full widths at half maximum, units of x.
    max_ratio : float
        A peak wider than max_ratio times a single one is a blend.

    Returns
    -------
    numpy.ndarray
        (n_peak,) bool.
    """
    widths = numpy.asarray(widths, dtype=float)
    return widths <= max_ratio * estimate_single_peak_widths(positions, widths, max_ratio)


def estimate_single_peak_widths(positions, widths, max_ratio: float = MAX_WIDTH_RATIO,
                                n_cycle: int = 5) -> numpy.ndarray:
    """Width of a single reflection at the positions: a straight line in
    the position through the peaks that are not much wider than it (the
    width of the peaks grows slowly and smoothly with 2theta or time;
    blends are much wider)."""
    positions = numpy.asarray(positions, dtype=float)
    widths = numpy.asarray(widths, dtype=float)
    flag = numpy.isfinite(widths)
    if numpy.count_nonzero(flag) == 0:
        return numpy.full(positions.shape, numpy.inf)
    # start from the narrower half: a pattern may have as many blends as single peaks
    flag &= widths <= numpy.median(widths[flag])
    expected = numpy.full(positions.shape, float(numpy.median(widths[flag])))
    for _ in range(n_cycle):
        if numpy.count_nonzero(flag) < 3:
            break
        coefficients = numpy.polyfit(positions[flag], widths[flag], 1)
        expected = numpy.maximum(numpy.polyval(coefficients, positions), 0.5 * numpy.min(widths[flag]))
        flag_new = numpy.isfinite(widths) & (widths <= max_ratio * expected)
        if numpy.array_equal(flag_new, flag):
            break
        flag = flag_new
    return expected
