"""Background and peaks of a measured 1D powder pattern, without a model.

- ``calc_background_point_indices``: the fewest points of a smooth
  background whose linear interpolation stays within a tolerance, kept
  about ``min_distance`` apart (the background is a slow function: few
  points are refined steadily, many points take the intensity of the
  peaks).
- ``find_pattern_peaks``: the peaks of the pattern above the background
  (position by a parabola through the three highest points, height in
  sigma, ``calc_peak_significance``), for the indexing and for the peaks
  the model does not explain.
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
N_NEIGHBOUR_PEAKS = 8  # the nearest peaks the width of a single peak is estimated from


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


def calc_peak_significance(y, sigma, y_bkg) -> numpy.ndarray:
    """Height of a pattern above its background in sigma, smoothed: the
    running mean of (y - y_bkg)/sigma over N_SMOOTH points in sigma of
    the mean (the noise of a pattern on its background has the sigma 1).

    Parameters
    ----------
    y, sigma, y_bkg : numpy.ndarray
        (n,) intensity, its sigma (a point with sigma 0 counts as 0) and
        the background.

    Returns
    -------
    numpy.ndarray
        (n,) significance, dimensionless.
    """
    sigma = numpy.where(numpy.asarray(sigma, dtype=float) > 0., sigma, numpy.inf)
    z_value = (numpy.asarray(y, dtype=float) - numpy.asarray(y_bkg, dtype=float)) / sigma
    return numpy.convolve(z_value, numpy.ones(N_SMOOTH) / N_SMOOTH, mode="same") * numpy.sqrt(N_SMOOTH)


def find_pattern_peaks(x, y, sigma, y_bkg, min_sigma: float = PEAK_SIGMA, max_peaks: int = 60) -> list:
    """Peaks of a measured pattern above its background.

    Parameters
    ----------
    x, y, sigma, y_bkg : numpy.ndarray
        (n,) position (sorted), intensity, its sigma, background.
    min_sigma : float
        Least height of a peak above the background in sigma
        (calc_peak_significance).
    max_peaks : int
        The strongest peaks kept.

    Returns
    -------
    list of (float, float)
        (position, height in sigma), sorted by the position. The position is
        the top of a parabola through the three highest points.
    """
    x, y = numpy.asarray(x, dtype=float), numpy.asarray(y, dtype=float)
    smooth = calc_peak_significance(y, sigma, y_bkg)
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
        (n_peak,) widths in the units of x: twice the narrower half width,
        from the peak to the point where the intensity above the background
        falls to half of that at the peak (linear interpolation). The
        narrower side is the free one: a neighbouring peak widens only the
        side towards it, and the top of a peak with a weak shoulder is the
        position of its strong reflection, a good line. A blend of
        reflections without a free side gives the width of the group; a
        peak without half height on either side gives inf.
    """
    x = numpy.asarray(x, dtype=float)
    residual = numpy.asarray(y, dtype=float) - numpy.asarray(y_bkg, dtype=float)
    l_width = []
    for position in numpy.atleast_1d(numpy.asarray(positions, dtype=float)):
        index = int(numpy.argmin(numpy.abs(x - position)))
        half = 0.5 * residual[index]
        below = numpy.flatnonzero(residual <= half)
        left, right = below[below < index], below[below > index]
        half_width = numpy.inf
        if half > 0. and left.size:
            i_left = left[-1]
            half_width = x[index] - numpy.interp(half, residual[i_left:i_left + 2], x[i_left:i_left + 2])
        if half > 0. and right.size:
            i_right = right[0]
            x_right = numpy.interp(half, residual[i_right - 1:i_right + 1][::-1], x[i_right - 1:i_right + 1][::-1])
            half_width = min(half_width, x_right - x[index])
        l_width.append(2. * float(half_width))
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
    return widths <= max_ratio * estimate_single_peak_widths(positions, widths)


def estimate_single_peak_widths(positions, widths, n_neighbour: int = N_NEIGHBOUR_PEAKS) -> numpy.ndarray:
    """Width of a single reflection at the positions: the lower quartile of
    the widths of the n_neighbour nearest peaks (the peak itself included).

    Blends are wider than the single peaks around them, and the width of a
    single peak changes slowly with 2theta or time, but not along a
    straight line (it grows as tan(theta) at high angles, Caglioti, Paoletti
    & Ricci, Nucl. Instrum. 3, 223 (1958), and the peaks at low angles are
    broadened by the axial divergence): it is estimated among the
    neighbours. At high angles, where most peaks are blends, the estimate is
    too wide; the indexing takes the lines of the lowest angles.

    Parameters
    ----------
    positions, widths : array-like
        (n_peak,) positions and full widths at half maximum (inf: not
        measured), units of x.
    n_neighbour : int
        Number of the nearest peaks the width is taken from.

    Returns
    -------
    numpy.ndarray
        (n_peak,) width of a single reflection, units of x (inf when no
        neighbour has a measured width).
    """
    positions = numpy.asarray(positions, dtype=float)
    widths = numpy.asarray(widths, dtype=float)
    if positions.size == 0:
        return numpy.zeros(0)
    n_neighbour = min(int(n_neighbour), positions.size)
    neighbour = numpy.argsort(numpy.abs(positions[:, numpy.newaxis] - positions[numpy.newaxis, :]),
                              axis=1, kind="stable")[:, :n_neighbour]
    width_neighbour = numpy.where(numpy.isfinite(widths), widths, numpy.nan)[neighbour]
    flag_measured = numpy.any(numpy.isfinite(width_neighbour), axis=1)
    expected = numpy.full(positions.shape, numpy.inf)
    expected[flag_measured] = numpy.nanquantile(width_neighbour[flag_measured], 0.25, axis=1)
    return expected
