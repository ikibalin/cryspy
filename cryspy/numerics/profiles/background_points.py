"""Background points of a powder pattern adapted to the calculated peaks.

The background of a powder pattern is the linear interpolation between
points (2theta, intensity). With the calculated peaks known (a Rietveld or
a profile matching calculation), the intensity of the points is a linear
least squares problem on y_obs - y_peaks, and the set of points itself can
be adapted to the pattern:

- the intensities of the points are fitted (weighted linear least
  squares), the points under the peaks with lower weights: the calculated
  peaks are known to ``PEAK_UNCERTAINTY`` of their intensity only;
- the start is the present points with the gaps between them filled by
  points the least distance apart, so that removal, which sees pairs of
  points, does most of the choice;
- a point whose removal does not change the fit significantly
  (Δχ² < ``DELTA_CHI_SQ_REMOVE``) or which is closer than the least
  distance to its neighbour is removed: points too close to each other
  correlate and cannot be refined;
- a point is added in the interval of the worst fit where it improves the
  fit significantly (Δχ² > ``DELTA_CHI_SQ_ADD``), at least the least
  distance from the other points;
- narrow peaks the model does not explain (an impurity, satellites) are
  not background: the points of an excess above the local level of the
  residual (its running median over ``N_FWHM_BASELINE`` peak widths)
  narrower than ``N_FWHM_PEAK`` peak widths get no weight.

The least distance between points is ``N_FWHM_DISTANCE`` peak widths
(FWHM) and ``N_STEP_DISTANCE`` steps of the pattern. The first and the last
points are at the ends of the fitted range. The background is as the
calculation takes it (refinement/experiments/pd.py calc_background): linear
between the points. Nothing assumes that the background is zero or small:
points taken from another pattern are fitted as any others.
"""
import numpy
import scipy.linalg
import scipy.ndimage

DELTA_CHI_SQ_ADD = 25.  # a point is added when chi_sq gets better by more (5 sigma for one parameter)
DELTA_CHI_SQ_REMOVE = 9.  # a point is removed when chi_sq gets worse by less (3 sigma)
PEAK_UNCERTAINTY = 0.1  # relative uncertainty of the calculated peaks: their points weigh less
N_FWHM_DISTANCE = 3.  # least distance between points, in peak widths: a point spans 6 widths, not a peak
N_STEP_DISTANCE = 10.  # least distance between points, in steps of the pattern
N_FWHM_PEAK = 3.  # an excess narrower than this (in peak widths) is a peak, not background
N_FWHM_BASELINE = 9.  # window of the running median that takes the bends of the background out, in peak widths
PEAK_EXCESS_SIGMA = 5.  # least excess of an unexplained peak above the background, in sigma
N_SMOOTH = 3  # points of the smoothing of the residual
MAX_ITERATIONS = 200  # additions and removals of points in one adaptation


def calc_background_by_points(x, x_point, y_point) -> numpy.ndarray:
    """Linear interpolation between the points (x_point sorted), extended
    linearly beyond the end points, as the calculation of the pattern takes
    it: the background at x (n,)."""
    x, x_point, y_point = (numpy.asarray(value, dtype=float) for value in (x, x_point, y_point))
    if x_point.size == 1:
        return numpy.full(x.shape, float(y_point[0]))
    index = numpy.clip(numpy.searchsorted(x_point, x, side="right") - 1, 0, x_point.size - 2)
    fraction = (x - x_point[index]) / (x_point[index + 1] - x_point[index])
    return (1. - fraction) * y_point[index] + fraction * y_point[index + 1]


def fit_background_points(x, target, weight, x_point) -> tuple:
    """Intensities of the points fitting target (n,) with the weights (n,)
    by linear least squares, and chi_sq = Σ weight (target - background)².

    Every position of the pattern depends on two neighbouring points, so
    the normal equations are tridiagonal: solved in O(n) operations. A point
    without weighted data around it is held near zero by a tiny ridge and
    changes nothing."""
    x_point = numpy.asarray(x_point, dtype=float)
    n_point = x_point.size
    if n_point == 1:
        y_value = float(numpy.sum(weight * target) / max(numpy.sum(weight), 1e-300))
        return numpy.array([y_value]), float(numpy.sum(weight * numpy.square(target - y_value)))
    index = numpy.clip(numpy.searchsorted(x_point, x, side="right") - 1, 0, n_point - 2)
    fraction = (x - x_point[index]) / (x_point[index + 1] - x_point[index])
    a_0, a_1 = 1. - fraction, fraction
    diagonal = (numpy.bincount(index, weight * a_0 * a_0, n_point)
                + numpy.bincount(index + 1, weight * a_1 * a_1, n_point))
    upper = numpy.bincount(index, weight * a_0 * a_1, n_point - 1)
    rhs = numpy.bincount(index, weight * a_0 * target, n_point) + numpy.bincount(index + 1, weight * a_1 * target,
                                                                                 n_point)
    ridge = 1e-12 * max(float(diagonal.max()), 1e-300)
    banded = numpy.zeros((2, n_point), dtype=float)
    banded[0, 1:] = upper
    banded[1] = diagonal + ridge
    y_point = scipy.linalg.solveh_banded(banded, rhs)
    residual = target - a_0 * y_point[index] - a_1 * y_point[index + 1]
    return y_point, float(numpy.sum(weight * numpy.square(residual)))


def calc_background_weights(y_obs, sigma, y_peaks, flag_in) -> numpy.ndarray:
    """1 / (sigma² + (PEAK_UNCERTAINTY y_peaks)²) of the included points
    (n,), 0 for the others: under a peak the background is known worse."""
    sigma = numpy.asarray(sigma, dtype=float)
    weight = 1. / (numpy.square(sigma) + numpy.square(PEAK_UNCERTAINTY * numpy.asarray(y_peaks, dtype=float)))
    flag = numpy.asarray(flag_in, dtype=bool) & numpy.isfinite(weight) & numpy.isfinite(y_obs) & (sigma > 0.)
    return numpy.where(flag, weight, 0.)


def flag_unexplained_peak_points(x, target, weight, background, fwhm) -> numpy.ndarray:
    """(n,) points of narrow excesses of target over the background, as
    peaks the model does not explain (or misfits of its peaks): the
    residual minus its running median over N_FWHM_BASELINE peak widths (a
    bend of the background, broader, is taken out), weighted and smoothed
    over N_SMOOTH points, above PEAK_EXCESS_SIGMA in runs narrower than
    N_FWHM_PEAK peak widths, widened by one width on each side. The
    weights (calc_background_weights) keep the uncertainty of the
    calculated peaks."""
    x = numpy.asarray(x, dtype=float)
    residual = numpy.asarray(target, dtype=float) - background
    step = float(numpy.median(numpy.diff(x))) if x.size > 1 else 1.
    n_window = 2 * int(0.5 * N_FWHM_BASELINE * float(numpy.median(fwhm)) / step) + 1
    baseline = scipy.ndimage.median_filter(residual, size=max(n_window, 3), mode="nearest")
    z_value = (residual - baseline) * numpy.sqrt(weight)
    smooth = numpy.convolve(z_value, numpy.ones(N_SMOOTH) / N_SMOOTH, mode="same") * numpy.sqrt(N_SMOOTH)
    flag_excess = smooth > PEAK_EXCESS_SIGMA
    flag_peak = numpy.zeros(x.size, dtype=bool)
    edges = numpy.flatnonzero(numpy.diff(numpy.concatenate(([0], flag_excess.astype(int), [0]))))
    for start, stop in zip(edges[::2], edges[1::2]):
        width = float(numpy.median(fwhm[start:stop]))
        if x[stop - 1] - x[start] < N_FWHM_PEAK * width:
            flag_peak |= (x >= x[start] - width) & (x <= x[stop - 1] + width)
    return flag_peak


def calc_least_distance(x, fwhm, x_where) -> numpy.ndarray:
    """Least distance between background points at x_where: N_FWHM_DISTANCE
    peak widths and N_STEP_DISTANCE steps of the pattern."""
    step = float(numpy.median(numpy.diff(x))) if x.size > 1 else 0.
    return numpy.maximum(N_FWHM_DISTANCE * numpy.interp(x_where, x, fwhm), N_STEP_DISTANCE * step)


def thin_background_points(x, fwhm, x_point) -> tuple:
    """The points from the left, each kept when it is at least the least
    distance from the last one kept and from the last point (the ends are
    kept): a quick start for remove_background_points from many points.
    Returns (x_point, removed positions)."""
    x_point = numpy.asarray(x_point, dtype=float)
    least = calc_least_distance(x, fwhm, x_point)
    l_kept, l_removed = [x_point[0]], []
    for x_value, least_value in zip(x_point[1:-1], least[1:-1]):
        if x_value - l_kept[-1] >= least_value and x_point[-1] - x_value >= least_value:
            l_kept.append(x_value)
        else:
            l_removed.append(float(x_value))
    l_kept.append(x_point[-1])
    return numpy.array(l_kept), l_removed


def choose_points_to_remove(delta, flag) -> list:
    """Indices (into delta) of the inner points removed at once: the
    flagged ones by increasing delta, none next to one already chosen (the
    removal of a point changes the need of its neighbours)."""
    l_index: list = []
    for ind in numpy.argsort(numpy.where(flag, delta, numpy.inf)):
        if not flag[ind]:
            break
        if all(abs(int(ind) - other) > 1 for other in l_index):
            l_index.append(int(ind))
    return l_index


def remove_background_points(x, target, weight, fwhm, x_point) -> tuple:
    """Remove the inner points, the least needed first, while some are
    closer than the least distance to a neighbour or their removal worsens
    chi_sq by less than DELTA_CHI_SQ_REMOVE; points not next to each other
    are removed together. Returns (x_point, removed positions)."""
    x_point = numpy.asarray(x_point, dtype=float)
    l_removed = []
    for _ in range(MAX_ITERATIONS):
        if x_point.size <= 2:
            break
        chi_sq = fit_background_points(x, target, weight, x_point)[1]
        delta = numpy.array([fit_background_points(x, target, weight, numpy.delete(x_point, ind))[1] - chi_sq
                             for ind in range(1, x_point.size - 1)])
        gap = numpy.diff(x_point)
        least = calc_least_distance(x, fwhm, 0.5 * (x_point[1:] + x_point[:-1]))
        # an inner point too close to a neighbour; the end points are kept
        flag_close = (gap[:-1] < least[:-1]) | (gap[1:] < least[1:])
        flag = flag_close if numpy.any(flag_close) else delta < DELTA_CHI_SQ_REMOVE
        l_index = choose_points_to_remove(delta, flag)
        if not l_index:
            break
        l_removed += [float(x_point[ind + 1]) for ind in l_index]
        x_point = numpy.delete(x_point, [ind + 1 for ind in l_index])
    return x_point, l_removed


def seed_background_points(x, fwhm, x_point) -> numpy.ndarray:
    """The present points with the gaps between them filled by points the
    least distance apart, at positions of the pattern: the start of the
    removal (a pair of points that is needed where one is not is found by
    removal, not by addition)."""
    l_point = list(x_point)
    position = float(x[0])
    while position < x[-1]:
        least = float(calc_least_distance(x, fwhm, numpy.array([position]))[0])
        index = int(numpy.searchsorted(x, position + least))  # the first position at least that far
        if index >= x.size:
            break
        position = float(x[index])
        if position < x[-1] and numpy.min(numpy.abs(numpy.asarray(x_point) - position)) >= 0.5 * least:
            l_point.append(position)
        if position + least >= x[-1]:
            break
    return numpy.unique(l_point)


def take_candidate_points(x, residual, weight, least, x_point) -> numpy.ndarray:
    """Positions where a new point may go: at least the least distance
    from the points, with weighted data, on a grid of half the least
    distance and at the largest smoothed residual of every interval."""
    distance = numpy.min(numpy.abs(x[:, numpy.newaxis] - x_point[numpy.newaxis, :]), axis=1)
    flag = (distance >= least) & (weight > 0.)
    if not numpy.any(flag):
        return numpy.zeros(0, dtype=float)
    smooth = numpy.abs(numpy.convolve(residual, numpy.ones(N_SMOOTH * 3) / (N_SMOOTH * 3), mode="same"))
    interval = numpy.searchsorted(x_point, x, side="right")
    l_candidate = []
    for i_interval in numpy.unique(interval[flag]):
        flag_interval = flag & (interval == i_interval)
        x_interval = x[flag_interval]
        l_candidate.append(float(x_interval[numpy.argmax(smooth[flag_interval])]))
        # the grid: every point at least half the least distance from the last one taken
        x_last = -numpy.inf
        for x_value, least_value in zip(x_interval, least[flag_interval]):
            if x_value - x_last >= 0.5 * least_value:
                l_candidate.append(float(x_value))
                x_last = x_value
    return numpy.unique(l_candidate)


def add_background_points(x, target, weight, fwhm, x_point) -> tuple:
    """Add points one by one, each where it improves chi_sq most (of
    take_candidate_points), while it improves chi_sq by more than
    DELTA_CHI_SQ_ADD. Returns (x_point, added positions)."""
    x_point = numpy.asarray(x_point, dtype=float)
    least = calc_least_distance(x, fwhm, x)
    l_added = []
    for _ in range(MAX_ITERATIONS):
        y_point, chi_sq = fit_background_points(x, target, weight, x_point)
        residual = (target - calc_background_by_points(x, x_point, y_point)) * numpy.sqrt(weight)
        best_delta, best_x = 0., None
        for x_new in take_candidate_points(x, residual, weight, least, x_point):
            delta = chi_sq - fit_background_points(x, target, weight, numpy.sort(numpy.append(x_point, x_new)))[1]
            if delta > best_delta:
                best_delta, best_x = delta, float(x_new)
        if best_x is None or best_delta <= DELTA_CHI_SQ_ADD:
            break
        l_added.append(best_x)
        x_point = numpy.sort(numpy.append(x_point, best_x))
    return x_point, l_added


def adapt_background_points(x, y_obs, sigma, y_peaks, flag_in, fwhm, x_point) -> dict:
    """Points of the background of a powder pattern adapted to the
    calculated peaks: their intensities fitted, points added where the
    background bends and removed where they are not needed or too close
    to be refined (see the module).

    Parameters
    ----------
    x : numpy.ndarray
        (n,) sorted positions of the pattern (measured 2theta in degrees, the
        axis of the background points).
    y_obs, sigma : numpy.ndarray
        (n,) measured intensity and its sigma (for polarized neutrons the
        sum of up and down).
    y_peaks : numpy.ndarray
        (n,) calculated intensity without the background (the same sum).
    flag_in : numpy.ndarray
        (n,) bool, the points of chi_sq (the range, not excluded).
    fwhm : numpy.ndarray
        (n,) full width at half maximum of the peaks at x, in the units of x.
    x_point : numpy.ndarray
        (m,) positions of the present background points (may be empty);
        those outside the included points are dropped.

    Returns
    -------
    dict
        "x_point", "y_point" (k,) the adapted points; "added", "removed"
        the positions of the adapted points that were not given and of the
        given points left out (those out of the range are replaced by its
        ends); "chi_sq_before" (the present points within
        the range and the ends, intensities fitted) and "chi_sq" (the
        adapted points): weighted chi_sq of the background fit;
        "n_point" the number of points with weight; "n_peak_point" the
        points of unexplained peaks left out.
    """
    x, y_obs, sigma, y_peaks, fwhm = (numpy.asarray(value, dtype=float) for value in (x, y_obs, sigma, y_peaks, fwhm))
    target = y_obs - y_peaks
    weight = calc_background_weights(y_obs, sigma, y_peaks, flag_in)
    flag_weight = weight > 0.
    if numpy.count_nonzero(flag_weight) < 2:
        raise ValueError("The pattern has fewer than 2 points in the range: no background can be fitted.")
    x_min, x_max = float(x[flag_weight].min()), float(x[flag_weight].max())
    x_input = numpy.asarray(x_point, dtype=float)
    x_inner = numpy.unique(x_input[(x_input > x_min) & (x_input < x_max)])
    x_point_before = numpy.concatenate(([x_min], x_inner, [x_max]))
    x_flagged = x[flag_weight]
    x_point = seed_background_points(x_flagged, numpy.interp(x_flagged, x, fwhm), x_point_before)
    x_point = thin_background_points(x, fwhm, x_point)[0]
    for _ in range(2):  # the unexplained peaks are found against the adapted background
        y_point = fit_background_points(x, target, weight, x_point)[0]
        flag_peak = flag_unexplained_peak_points(
            x, target, weight, calc_background_by_points(x, x_point, y_point), fwhm) & flag_weight
        weight_fit = numpy.where(flag_peak, 0., weight)
        x_point = remove_background_points(x, target, weight_fit, fwhm, x_point)[0]
        x_point = add_background_points(x, target, weight_fit, fwhm, x_point)[0]
        x_point = remove_background_points(x, target, weight_fit, fwhm, x_point)[0]
    y_point, chi_sq = fit_background_points(x, target, weight_fit, x_point)
    chi_sq_before = fit_background_points(x, target, weight_fit, x_point_before)[1]
    return {"x_point": x_point, "y_point": y_point,
            "added": sorted(float(value) for value in numpy.setdiff1d(x_point, x_input)),
            "removed": sorted(float(value) for value in numpy.setdiff1d(x_input, x_point)),
            "chi_sq_before": chi_sq_before, "chi_sq": chi_sq,
            "n_point": int(numpy.count_nonzero(weight_fit > 0.)),
            "n_peak_point": int(numpy.count_nonzero(flag_peak))}
