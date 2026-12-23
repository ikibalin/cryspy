"""Background points of a powder pattern, placed between its peaks.

The background of a powder pattern is the linear interpolation between
points (2theta, intensity), extended linearly beyond the end points. The
points are found at two stages of an analysis:

- before any crystal (before the indexing): from the measured pattern
  alone, its peaks cut out;
- after a calculation (profile matching or Rietveld): from the measured
  pattern minus the calculated peaks. The points under calculated peaks
  weigh less (the peaks are known to ``PEAK_UNCERTAINTY`` of their
  intensity), and the peaks the model does not explain are cut out.

The peaks are found by iteration. The background is fitted to the points
that are not peaks (weighted linear least squares). The points above it by
more than ``PEAK_SIGMA`` sigma (the residual smoothed over ``N_SMOOTH``
points) are the cores of peaks; a core grows along its tails while they are
above ``TAIL_SIGMA`` and is widened by half a peak width. Where peaks
overlap so that less than ``MIN_FREE_SHARE`` of a stretch of the least
distance is free, the lowest points of the stretch (the floors of the
valleys) are taken as background; without calculated peaks they keep the
tails of the peaks, which the adaptation with the calculated peaks removes.
The first points are put at the lowest places of the pattern, so that the
first background lies under the peaks.

The points stay between the peaks and at least the least distance apart:
``least_distance`` (``LEAST_DISTANCE`` degrees by default), never less than
``N_FWHM_DISTANCE`` peak widths and ``N_STEP_DISTANCE`` steps of the
pattern. Points closer together correlate and cannot be refined. The
present points are kept (one on a peak moves to the nearest free position),
the gaps between them are filled by points the least distance apart, and a
point is removed when the fit gets worse by less than
``DELTA_CHI_SQ_REMOVE`` without it. The present points stay unless the new
ones fit better by ``DELTA_CHI_SQ_KEEP`` (for every added point): a repeated
adaptation changes nothing. Nothing assumes a zero or small
background: points taken from another pattern are refitted like any other.
"""
import numpy
import scipy.linalg
import scipy.optimize
import scipy.signal

from cryspy.numerics.agreement_factors import calc_chi_sq_by_signal

na = numpy.newaxis

LEAST_DISTANCE = 5.  # default least distance between points, degrees of 2theta
N_FWHM_DISTANCE = 3.  # least distance between points, in peak widths
N_STEP_DISTANCE = 10.  # least distance between points, in steps of the pattern
DELTA_CHI_SQ_REMOVE = 9.  # a point is removed when chi_sq gets worse by less (3 sigma)
DELTA_CHI_SQ_KEEP = 25.  # the present points are replaced when the new ones fit better by more (5 sigma)
PEAK_UNCERTAINTY = 0.1  # relative uncertainty of the calculated peaks: their points weigh less
PEAK_SIGMA = 3.  # least excess of the core of a peak, in sigma of the smoothed residual
TAIL_SIGMA = 1.  # a peak extends along its tails while the excess is above this, in sigma
N_SMOOTH = 3  # points of the smoothing of the residual
MIN_FREE_SHARE = 0.1  # least share of a stretch of the least distance taken as background
MAX_FLOOR_EXCESS = 0.5  # a background fitted to the pattern leaves at most this share of its floor above it
N_FLAG_CYCLES = 20  # iterations of the peaks and of the background fitted without them
N_OUTER = 3  # iterations of the peaks and of the positions of the points
# variance inflation above which a background point is not determined by a profile matching with free
# intensities: a sum of peaks (>= 0) gives its background to 1 % (R^2 = 0.99), the usual limit of
# a severe collinearity (Belsley, Kuh & Welsch, Regression Diagnostics, 1980)
MAX_BACKGROUND_INFLATION = 100.
MAX_ITERATIONS = 200  # removals of points in one adaptation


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


def calc_background_basis(x, x_point) -> numpy.ndarray:
    """Derivatives (n, n_point) of the background at x (n,) by the
    intensities of the points (calc_background_by_points is linear in
    them): the hat functions of the points, extended linearly beyond the
    end points."""
    x_point = numpy.asarray(x_point, dtype=float)
    return numpy.stack([calc_background_by_points(x, x_point, unit) for unit in numpy.eye(x_point.size)],
                       axis=1)


def calc_background_inflation(basis, column, sigma) -> numpy.ndarray:
    """Variance inflation of the intensities of the background points in a
    profile matching with free intensities of the reflections (>= 0).

    The profile matching fits the integrated intensities of the
    reflections at every step. Where the peaks overlap into a continuum (at
    high angles), a lower background is made up by higher intensities and
    the fit drifts along this direction (a background of -20000 under
    measured counts of 600). For a point j the share of its hat function
    b_j a sum of peaks c >= 0 does not give, |b_j - P c|^2 / |b_j|^2 (non-
    negative least squares in the weights of the points), is 1 - R^2 of
    the variance inflation factor VIF = 1 / (1 - R^2): a point with a high
    one is not determined by the profile matching.

    Parameters
    ----------
    basis : numpy.ndarray
        Hat functions of the points at the measured points, shape
        (n, n_point) (calc_background_basis).
    column : numpy.ndarray
        Peaks of the reflections at the measured points, shape (n, n_hkl),
        in any scale.
    sigma : numpy.ndarray
        Sigma of the measured points, shape (n,), > 0.

    Returns
    -------
    numpy.ndarray
        VIF of every point (n_point,), >= 1; inf for a point the peaks
        give exactly.
    """
    weight = 1. / numpy.asarray(sigma, dtype=float)
    peaks = numpy.asarray(column, dtype=float) * weight[:, na]
    norm = numpy.sqrt(numpy.square(peaks).sum(axis=0))
    peaks = peaks[:, norm > 1e-12 * max(float(norm.max(initial=0.)), 1e-300)]
    peaks = peaks / numpy.sqrt(numpy.square(peaks).sum(axis=0))[na, :]
    inflation = numpy.ones(basis.shape[1])
    for i_point in range(basis.shape[1]):
        hat = basis[:, i_point] * weight
        norm_hat = float(hat @ hat)
        if peaks.shape[1] == 0 or norm_hat == 0.:
            continue
        residual = scipy.optimize.nnls(peaks, hat, maxiter=50 * peaks.shape[1])[1]
        unexplained = residual ** 2 / norm_hat
        inflation[i_point] = 1. / unexplained if unexplained > 0. else numpy.inf
    return inflation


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
    rhs = (numpy.bincount(index, weight * a_0 * target, n_point)
           + numpy.bincount(index + 1, weight * a_1 * target, n_point))
    ridge = 1e-12 * max(float(diagonal.max()), 1e-300)
    banded = numpy.zeros((2, n_point), dtype=float)
    banded[0, 1:] = upper
    banded[1] = diagonal + ridge
    y_point = scipy.linalg.solveh_banded(banded, rhs)
    residual = target - a_0 * y_point[index] - a_1 * y_point[index + 1]
    return y_point, float(numpy.sum(weight * numpy.square(residual)))


def calc_share_of_stretches_below(x, y_obs, sigma, y_bkg, least_distance: float = LEAST_DISTANCE,
                                  free_share: float = MIN_FREE_SHARE) -> float:
    """Share of the stretches of the pattern where the background lies far
    under even the lowest points of the pattern.

    The pattern is cut into stretches of ``least_distance``. The floor of a
    stretch is the ``free_share`` quantile of its points (the lowest ones,
    between the peaks). The background is too low there when the floor of
    y_obs - y_bkg is above ``PEAK_SIGMA`` sigma and above
    ``MAX_FLOOR_EXCESS`` of the floor of y_obs: a background fitted to the
    pattern is most of its floor, also where the tails of overlapping peaks
    raise the floor by many sigma (refined backgrounds of dense patterns:
    at most half of the floor above them); one of zero intensities, or
    taken from another pattern, is not, and the floors of the pattern
    would be taken as peaks (and widen them).

    Parameters
    ----------
    x : numpy.ndarray
        Positions of the measured points (n_point), degrees of 2theta, sorted.
    y_obs, sigma, y_bkg : numpy.ndarray
        Measured intensities, their sigma and the background at the points (n_point).
    least_distance : float
        Length of a stretch, degrees of 2theta.
    free_share : float
        Share of the lowest points of a stretch taken as its floor.

    Returns
    -------
    float
        Share of the stretches (with at least 1 / free_share points) where
        the background is too low; 0 for a pattern shorter than a stretch.
    """
    index_stretch = numpy.floor((x - x[0]) / least_distance).astype(int)
    n_least = int(numpy.ceil(1. / free_share))
    l_flag = []
    for index in numpy.unique(index_stretch):
        flag = index_stretch == index
        if numpy.count_nonzero(flag) < n_least:
            continue
        excess = y_obs[flag] - y_bkg[flag]
        floor_excess = float(numpy.quantile(excess, free_share))
        l_flag.append(float(numpy.quantile(excess / sigma[flag], free_share)) > PEAK_SIGMA
                      and floor_excess > MAX_FLOOR_EXCESS * float(numpy.quantile(y_obs[flag], free_share)))
    return float(numpy.mean(l_flag)) if l_flag else 0.


def calc_background_weights(y_obs, sigma, y_peaks, flag_in) -> numpy.ndarray:
    """1 / (sigma² + (PEAK_UNCERTAINTY y_peaks)²) of the included points
    (n,), 0 for the others: under a peak the background is known worse."""
    sigma = numpy.asarray(sigma, dtype=float)
    weight = 1. / (numpy.square(sigma) + numpy.square(PEAK_UNCERTAINTY * numpy.asarray(y_peaks, dtype=float)))
    flag = numpy.asarray(flag_in, dtype=bool) & numpy.isfinite(weight) & numpy.isfinite(y_obs) & (sigma > 0.)
    return numpy.where(flag, weight, 0.)


def calc_least_distance(x, fwhm, x_where, least_distance: float = LEAST_DISTANCE) -> numpy.ndarray:
    """Least distance between background points at x_where: least_distance,
    and not less than N_FWHM_DISTANCE peak widths and N_STEP_DISTANCE steps
    of the pattern."""
    step = float(numpy.median(numpy.diff(x))) if x.size > 1 else 0.
    return numpy.maximum(numpy.maximum(N_FWHM_DISTANCE * numpy.interp(x_where, x, fwhm), N_STEP_DISTANCE * step),
                         float(least_distance))


def smooth_values(values) -> numpy.ndarray:
    """Running mean over N_SMOOTH points (the ends averaged over fewer)."""
    kernel = numpy.ones(N_SMOOTH)
    total = numpy.convolve(values, kernel, mode="same")
    count = numpy.convolve(numpy.ones(len(values)), kernel, mode="same")
    return total / count


def flag_peak_points(x, target, weight, background, fwhm) -> numpy.ndarray:
    """(n,) bool, the points of peaks above the background (see the module):
    cores above PEAK_SIGMA, grown along the tails above TAIL_SIGMA, widened
    by half a peak width."""
    flag_weight = weight > 0.
    z_value = numpy.where(flag_weight, (target - background) * numpy.sqrt(weight), 0.)
    smooth = smooth_values(z_value) * numpy.sqrt(N_SMOOTH)  # in sigma of the mean
    flag_core, flag_tail = smooth > PEAK_SIGMA, smooth > TAIL_SIGMA
    flag_peak = numpy.zeros(x.size, dtype=bool)
    edges = numpy.flatnonzero(numpy.diff(numpy.concatenate(([0], flag_tail.astype(int), [0]))))
    for start, stop in zip(edges[::2], edges[1::2]):
        if not numpy.any(flag_core[start:stop]):
            continue
        half_width = 0.5 * float(numpy.median(fwhm[start:stop]))
        flag_peak |= (x >= x[start] - half_width) & (x <= x[stop - 1] + half_width)
    return flag_peak & flag_weight


def free_lowest_points(x, target, weight, flag_peak, least) -> numpy.ndarray:
    """flag_peak without the lowest points (smoothed target) of every
    stretch of the least distance whose free share is below MIN_FREE_SHARE:
    between overlapping peaks the floor of the valleys is the background
    (without calculated peaks it keeps their tails)."""
    flag_peak = numpy.array(flag_peak, dtype=bool)
    target_smooth = smooth_values(target)
    i_start = 0
    while i_start < x.size:
        i_stop = max(int(numpy.searchsorted(x, x[i_start] + least[i_start])), i_start + 1)
        block = numpy.arange(i_start, i_stop)
        block = block[weight[block] > 0.]
        n_need = int(numpy.ceil(MIN_FREE_SHARE * block.size))
        if block.size and numpy.count_nonzero(~flag_peak[block]) < n_need:
            flag_peak[block[numpy.argsort(target_smooth[block])[:n_need]]] = False
        i_start = i_stop
    return flag_peak


def find_peak_points(x, target, weight, fwhm, least, x_point) -> numpy.ndarray:
    """(n,) bool, the peaks of target against the background of the points
    x_point fitted without them, iterated until they no longer change."""
    flag_peak = numpy.zeros(x.size, dtype=bool)
    for _ in range(N_FLAG_CYCLES):
        y_point = fit_background_points(x, target, numpy.where(flag_peak, 0., weight), x_point)[0]
        background = calc_background_by_points(x, x_point, y_point)
        flag_new = flag_peak_points(x, target, weight, background, fwhm)
        flag_new = free_lowest_points(x, target, weight, flag_new, least)
        if numpy.array_equal(flag_new, flag_peak):
            break
        flag_peak = flag_new
    return flag_peak


def snap_position(x, position: float, half_window: float, flag_place, flag_weight, y_low):
    """The free position (flag_place) nearest to position within the
    window; without one, the lowest point (y_low) of the window; None when
    the window has no weighted point."""
    flag_window = (x >= position - half_window) & (x <= position + half_window)
    flag = flag_window & flag_place
    if numpy.any(flag):
        x_free = x[flag]
        return float(x_free[numpy.argmin(numpy.abs(x_free - position))])
    flag = flag_window & flag_weight
    if numpy.any(flag):
        return float(x[flag][numpy.argmin(y_low[flag])])
    return None


def place_background_points(x, least, flag_place, flag_weight, y_low, x_point) -> numpy.ndarray:
    """The points x_point (the first and the last are the ends of the
    range, kept), the inner ones on a peak moved to a free position within
    half the least distance, and the gaps filled by points the least
    distance (n,) apart at free positions (snap_position)."""
    l_point = [float(x_point[0]), float(x_point[-1])]
    for position in x_point[1:-1]:
        index = int(numpy.argmin(numpy.abs(x - position)))
        snapped = position if flag_place[index] else snap_position(
            x, position, 0.5 * least[index], flag_place, flag_weight, y_low)
        l_point.append(position if snapped is None else snapped)
    x_sorted = numpy.unique(l_point)
    l_point = [float(x_sorted[0])]
    for x_left, x_right in zip(x_sorted[:-1], x_sorted[1:]):
        least_gap = float(numpy.interp(0.5 * (x_left + x_right), x, least))
        n_new = max(int((x_right - x_left) / least_gap) - 1, 0)
        spacing = (x_right - x_left) / (n_new + 1)
        for i_new in range(1, n_new + 1):
            snapped = snap_position(x, x_left + i_new * spacing, 0.5 * spacing, flag_place, flag_weight, y_low)
            if snapped is not None:
                l_point.append(snapped)
        l_point.append(float(x_right))
    return numpy.unique(l_point)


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


def remove_background_points(x, target, weight, fwhm, x_point, least_distance: float = LEAST_DISTANCE) -> tuple:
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
        least = calc_least_distance(x, fwhm, 0.5 * (x_point[1:] + x_point[:-1]), least_distance)
        # an inner point too close to a neighbour; the end points are kept
        flag_close = (gap[:-1] < least[:-1]) | (gap[1:] < least[1:])
        flag = flag_close if numpy.any(flag_close) else delta < DELTA_CHI_SQ_REMOVE
        l_index = choose_points_to_remove(delta, flag)
        if not l_index:
            break
        l_removed += [float(x_point[ind + 1]) for ind in l_index]
        x_point = numpy.delete(x_point, [ind + 1 for ind in l_index])
    return x_point, l_removed


def adapt_background_points(x, y_obs, sigma, y_peaks, flag_in, fwhm, x_point, y_point=None,
                            least_distance: float = LEAST_DISTANCE) -> dict:
    """Points of the background of a powder pattern between its peaks: the
    peaks cut out, the points placed between them at least least_distance
    apart, their intensities fitted (see the module).

    Parameters
    ----------
    x : numpy.ndarray
        (n,) sorted positions of the pattern (measured 2theta in degrees, the
        axis of the background points).
    y_obs, sigma : numpy.ndarray
        (n,) measured intensity and its sigma (for polarized neutrons the
        sum of up and down).
    y_peaks : numpy.ndarray
        (n,) calculated intensity without the background (the same sum);
        zeros before any crystal.
    flag_in : numpy.ndarray
        (n,) bool, the points of chi_sq (in the range, not excluded).
    fwhm : numpy.ndarray
        (n,) full width at half maximum of the peaks at x, in the units of x.
    x_point : numpy.ndarray
        (m,) positions of the present background points (may be empty);
        those outside the included points are dropped.
    y_point : numpy.ndarray, optional
        (m,) intensities of the present points, to measure how well they
        describe the pattern ("chi_sq_present").
    least_distance : float
        Least distance between the points, in the units of x (not less than
        N_FWHM_DISTANCE peak widths and N_STEP_DISTANCE steps).

    Returns
    -------
    dict
        "x_point", "y_point" (k,) the adapted points; "added", "removed"
        the positions of the adapted points that were not given and of the
        given points left out; "chi_sq" the weighted chi_sq of the adapted
        background and "chi_sq_present" that of the present points as they
        are (None without y_point), both on the points that are not peaks;
        "n_point" the number of these points; "n_peak_point" the points of
        peaks left out; "weight" (n,) the weights of the fit, zero on the
        peaks.
    """
    x, y_obs, sigma, y_peaks, fwhm = (numpy.asarray(value, dtype=float) for value in (x, y_obs, sigma, y_peaks, fwhm))
    target = y_obs - y_peaks
    weight = calc_background_weights(y_obs, sigma, y_peaks, flag_in)
    flag_weight = weight > 0.
    if numpy.count_nonzero(flag_weight) < 2:
        raise ValueError("The pattern has fewer than 2 points in the range: no background can be fitted.")
    x_min, x_max = float(x[flag_weight].min()), float(x[flag_weight].max())
    x_input = numpy.asarray(x_point, dtype=float)
    x_given = numpy.concatenate(([x_min], numpy.unique(x_input[(x_input > x_min) & (x_input < x_max)]), [x_max]))
    x_now = x_given
    least = calc_least_distance(x, fwhm, x, least_distance)
    y_low = smooth_values(target)
    # no free position known yet: the first points go to the lowest places
    x_now = place_background_points(x, least, numpy.zeros(x.size, dtype=bool), flag_weight, y_low, x_now)
    for _ in range(N_OUTER):
        flag_peak = find_peak_points(x, target, weight, fwhm, least, x_now)
        weight_fit = numpy.where(flag_peak, 0., weight)
        flag_place = flag_weight & ~flag_peak & (y_peaks <= sigma)
        x_new = place_background_points(x, least, flag_place, flag_weight, y_low, x_now)
        x_new = remove_background_points(x, target, weight_fit, fwhm, x_new, least_distance)[0]
        if x_new.size == x_now.size and numpy.allclose(x_new, x_now):
            break
        x_now = x_new
    flag_peak = find_peak_points(x, target, weight, fwhm, least, x_now)
    weight_fit = numpy.where(flag_peak, 0., weight)
    y_now, chi_sq = fit_background_points(x, target, weight_fit, x_now)
    # the present positions stay unless the new ones fit significantly better (DELTA_CHI_SQ_KEEP for
    # every added point, at least once): a repeated adaptation changes nothing
    if x_given.size > 2 and numpy.all(
            numpy.diff(x_given) >= calc_least_distance(x, fwhm, 0.5 * (x_given[1:] + x_given[:-1]), least_distance)):
        y_given, chi_sq_given = fit_background_points(x, target, weight_fit, x_given)
        if chi_sq_given - chi_sq < DELTA_CHI_SQ_KEEP * max(x_now.size - x_given.size, 1):
            x_now, y_now, chi_sq = x_given, y_given, chi_sq_given
    chi_sq_present = None
    if y_point is not None and x_input.size > 0 and x_input.size == numpy.size(y_point):
        order = numpy.argsort(x_input)
        background = calc_background_by_points(x, x_input[order], numpy.asarray(y_point, dtype=float)[order])
        chi_sq_present = float(numpy.sum(weight_fit * numpy.square(target - background)))
    return {"x_point": x_now, "y_point": y_now,
            "added": sorted(float(value) for value in numpy.setdiff1d(x_now, x_input)),
            "removed": sorted(float(value) for value in numpy.setdiff1d(x_input, x_now)),
            "chi_sq": chi_sq, "chi_sq_present": chi_sq_present,
            "n_point": int(numpy.count_nonzero(weight_fit > 0.)),
            "n_peak_point": int(numpy.count_nonzero(flag_peak)), "weight": weight_fit}


def calc_background_by_smoothing(y_exp, step_n: int = 10) -> numpy.ndarray:
    """Background under the peaks of a pattern (n,) by repeated smoothing.

    Every point is replaced by the mean of its step_n neighbours on both
    sides as long as the mean is lower (100 cycles), so the peaks narrower
    than the window are cut off. The step of the pattern is taken as
    uniform: step_n is the half width of the window in points.

    Parameters
    ----------
    y_exp : numpy.ndarray
        Measured intensity, shape (n,).
    step_n : int
        Half width of the smoothing window, points.

    Returns
    -------
    numpy.ndarray
        Background, shape (n,).
    """
    n_points = numpy.arange(1, step_n+1)
    y_aver = y_exp.sum()/y_exp.size
    y_min = y_exp.min()
    flag = y_exp < y_aver + 2*(y_aver-y_min)

    y_bkg_es = numpy.copy(y_exp)

    n_total = y_bkg_es.size
    for iii in range(100):
        y_bkg_new = numpy.zeros_like(y_bkg_es)
        for i_point in range(n_total):
            ind_left = i_point - n_points
            ind_right = i_point + n_points
            # near the ends only the pairs inside the pattern; at an end
            # point (no pair) its neighbours inside, so that a peak at an
            # end is cut off as well
            flag_pair = (ind_left >= 0) & (ind_right < n_total)
            if numpy.any(flag_pair):
                y_bkg_new[i_point] = 0.5 * (y_bkg_es[ind_left[flag_pair]] +
                                            y_bkg_es[ind_right[flag_pair]]).mean()
            else:
                ind_side = ind_right if i_point == 0 else ind_left
                ind_side = ind_side[(ind_side >= 0) & (ind_side < n_total)]
                y_bkg_new[i_point] = y_bkg_es[ind_side].mean() if ind_side.size > 0 else y_bkg_es[i_point]

        if iii != 99:
            flag = y_bkg_new > y_bkg_es
            y_bkg_new[flag] = y_bkg_es[flag]
        y_bkg_es = y_bkg_new
    y_bkg = y_bkg_es
    return y_bkg


def calc_width_of_strongest_peak(x, y_exp) -> float:
    """Full width at half maximum of the strongest peak of a pattern.

    The strongest peak is the local maximum of the largest prominence
    (scipy.signal.find_peaks), so that a rise of the intensity at an end of
    the pattern (small-angle scattering at low angles) is not taken for a
    peak; its width is taken at half its prominence. Without a local
    maximum the half maximum is taken between the top of the strongest
    point and the lowest intensity, between the first points below it on
    both sides (0 when there are fewer than three points).

    Parameters
    ----------
    x : numpy.ndarray
        Positions of the points in increasing order, shape (n,).
    y_exp : numpy.ndarray
        Measured intensity, shape (n,).

    Returns
    -------
    float
        Width in the units of x.
    """
    x = numpy.asarray(x, dtype=float)
    y_exp = numpy.asarray(y_exp, dtype=float)
    if x.size < 3:
        return 0.
    y_exp = numpy.where(numpy.isfinite(y_exp), y_exp, numpy.nanmin(y_exp))
    index_peak, d_property = scipy.signal.find_peaks(y_exp, prominence=0.)
    if index_peak.size > 0:
        i_top = int(index_peak[numpy.argmax(d_property["prominences"])])
        _, _, left, right = scipy.signal.peak_widths(y_exp, [i_top], rel_height=0.5)
        index = numpy.arange(x.size, dtype=float)
        return float(numpy.interp(right[0], index, x) - numpy.interp(left[0], index, x))
    i_top = int(numpy.argmax(y_exp))
    half = 0.5 * (y_exp[i_top] + numpy.min(y_exp))
    l_below = numpy.flatnonzero(y_exp[:i_top] < half)
    r_below = numpy.flatnonzero(y_exp[i_top:] < half)
    x_left = x[l_below[-1]] if l_below.size > 0 else x[0]
    x_right = x[i_top + r_below[0]] if r_below.size > 0 else x[-1]
    return float(x_right - x_left)


def calc_chi_sq_of_shifted_background(y_bkg, y_exp, sy_exp, delta) -> float:
    """Chi-square of the background y_bkg (n,) shifted by delta against the
    measured y_exp with the sigma sy_exp; points above it by more than one
    sigma (peaks) count as one sigma."""
    return calc_chi_sq_by_signal(y_exp, sy_exp, y_bkg + delta, residual_max=1.)[0]


def fit_background_grid(x, y, target, weight, x_grid, y_grid) -> tuple:
    """Intensities on a rectangular grid of points fitting a 2D pattern by linear least squares.

    The background of a 2D powder pattern is the bilinear interpolation of
    the intensities given at the nodes of the grid (x_grid, y_grid), the
    value of the nearest edge outside of it (calc_bilinear_interpolation_on_grid).
    It is linear in the intensities: the weighted least squares are solved
    exactly. A node without weighted data around it is held near zero by a
    tiny ridge and changes nothing.

    Parameters
    ----------
    x, y : numpy.ndarray
        Coordinates of the points of the pattern along its two axes,
        shapes (n_x,) and (n_y,) (e.g. gamma and nu in degrees).
    target : numpy.ndarray
        Intensity to fit (measured minus calculated peaks), shape (n_x, n_y).
    weight : numpy.ndarray
        Weights 1/sigma^2, zero for the points left out, shape (n_x, n_y).
    x_grid, y_grid : numpy.ndarray
        Nodes of the grid along the two axes, shapes (n_x_grid,), (n_y_grid,),
        the units of x and y, in increasing order.

    Returns
    -------
    (numpy.ndarray, float)
        Intensities at the nodes, shape (n_x_grid, n_y_grid), and
        chi_sq = sum of weight (target - background)^2.
    """
    x_grid, y_grid = numpy.asarray(x_grid, dtype=float), numpy.asarray(y_grid, dtype=float)
    n_x_grid, n_y_grid = x_grid.size, y_grid.size

    def take_neighbours(coordinate, grid):
        coordinate = numpy.clip(numpy.asarray(coordinate, dtype=float), grid[0], grid[-1])
        if grid.size == 1:
            return numpy.zeros(coordinate.shape, dtype=int), numpy.zeros(coordinate.shape, dtype=float)
        index = numpy.clip(numpy.searchsorted(grid, coordinate, side="right") - 1, 0, grid.size - 2)
        return index, (coordinate - grid[index]) / (grid[index + 1] - grid[index])

    i_x, f_x = take_neighbours(x, x_grid)
    i_y, f_y = take_neighbours(y, y_grid)
    target = numpy.asarray(target, dtype=float)
    weight = numpy.where(numpy.isfinite(target), numpy.asarray(weight, dtype=float), 0.)
    target = numpy.where(weight > 0., target, 0.)
    n_node = n_x_grid * n_y_grid
    l_node, l_value = [], []
    for d_x, w_x in ((0, 1. - f_x), (1, f_x)):
        for d_y, w_y in ((0, 1. - f_y), (1, f_y)):
            node_x = numpy.minimum(i_x + d_x, n_x_grid - 1)
            node_y = numpy.minimum(i_y + d_y, n_y_grid - 1)
            l_node.append(node_x[:, na] * n_y_grid + node_y[na, :])
            l_value.append(w_x[:, na] * w_y[na, :])
    node = numpy.stack(l_node, axis=0).reshape(4, -1)
    value = numpy.stack(l_value, axis=0).reshape(4, -1)
    weight_flat, target_flat = weight.ravel(), target.ravel()
    normal = numpy.zeros((n_node, n_node), dtype=float)
    rhs = numpy.zeros(n_node, dtype=float)
    for i_corner in range(4):
        rhs += numpy.bincount(node[i_corner], weight_flat * value[i_corner] * target_flat, n_node)
        for j_corner in range(4):
            numpy.add.at(normal, (node[i_corner], node[j_corner]),
                         weight_flat * value[i_corner] * value[j_corner])
    ridge = 1e-12 * max(float(numpy.max(numpy.diag(normal))), 1e-300)
    z_flat = scipy.linalg.solve(normal + ridge * numpy.eye(n_node), rhs, assume_a="sym")
    background = numpy.einsum("cn,cn->n", value, z_flat[node])
    chi_sq = float(numpy.sum(weight_flat * numpy.square(target_flat - background)))
    return z_flat.reshape(n_x_grid, n_y_grid), chi_sq
