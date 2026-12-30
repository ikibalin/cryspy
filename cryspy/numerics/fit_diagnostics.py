"""Signatures of the misfit of a model to diffraction data.

The residuals of a fit tell what is wrong with the model: calculated peaks
shifted (zero shift, unit cell), too narrow or too broad (profile),
intensities off by a trend with sin(theta)/lambda (displacement
parameters), by the size of the reflection (extinction) or one by one
(structure, texture), a background too low or too high, peaks that the
model has not got at all (an impurity, a wrong cell, magnetic
reflections). The functions find these signatures by linear least
squares on numpy arrays, so that an assistant gets them as facts, each a
line starting with a keyword.

Powder profiles are treated window by window (one window per group of
overlapping calculated peaks): inside a window the residual
``r = y_obs - y_calc`` is fitted by

    r = a n + b dn/dx + c d2n/dx2 + e,

where n is the calculated net intensity (without background) and x the
position (2theta in degrees or time of flight in μs). For a peak
``y_obs = (1 + a) n(x - delta)`` of the width ``s + ds`` one gets
``b = -(1 + a) delta`` and, for a peak of fixed area,
``c = (1 + a) s ds`` (``dn/ds = s d2n/dx2`` for a Gaussian), so the
windows give the shift, the relative change of the width and the
intensity ratio of every peak group. The approach follows the reading of
difference curves of B. H. Toby, Powder Diffr. 21 (2006) 67 and
J. Appl. Cryst. 57 (2024) 175, and L. B. McCusker et al., J. Appl. Cryst.
32 (1999) 36.
"""
import numpy

from cryspy.numerics.agreement_factors import calc_agreement_factors
from cryspy.numerics.crystallography.magnetic_k_symmetry import flag_centring_forbidden, flag_fractional_indices
from cryspy.numerics.plot_peak_labels import form_fractional_hkl_labels
from cryspy.numerics.profiles.powder_peaks import calc_peak_significance, calc_peak_widths, find_pattern_peaks

na = numpy.newaxis

MIN_WINDOW_POINTS = 5
PEAK_LEVEL = 0.1  # a window is where the net intensity exceeds this part of its peak
MIN_PEAK_SIGMA = 3.  # weaker calculated peaks (in sigma of the data) are not analysed
UNEXPLAINED_SIGMA = 5.  # a residual peak above this (in sigma) is reported
N_LEVEL_CYCLES = 20  # iterations of the line of the residual without the points of peaks above it
# single crystals: R_F2 = sum|I_obs - I_calc|/sum I_obs up to 10 % is a good fit of the
# intensities; with it a chi_sq/n of 10 or more (errors 3 times the sigmas) comes from
# sigmas that are too small (counting statistics only, data reduction), not from the model
R_F2_GOOD = 0.1
CHI_SQ_PER_N_SIGMA = 10.
SCATTER_LIMIT = 0.15  # weighted rms of log(I_obs/I_calc) of the peak groups
# |relative width change| of a peak group above which its intensity ratio (a linear
# expansion of the residual) is biased by more than 5 %: such groups do not judge the intensities
MAX_WIDTH_CHANGE = 0.3
BACKGROUND_SIGMA = 2.  # mean residual (in sigma) of a background region
MIN_SHIFT = 0.05  # smaller shifts (in peak widths) are not reported


def find_peak_windows(net, sigma, level: float = PEAK_LEVEL,
                      min_peak_sigma: float = MIN_PEAK_SIGMA):
    """Windows (start, stop) of the groups of calculated peaks.

    Parameters
    ----------
    net : numpy.ndarray
        (n,) calculated net intensity (without background).
    sigma : numpy.ndarray
        (n,) sigma of the measured intensity.
    level : float
        A window is a run of points with the net intensity above this part
        of the highest point of the run.
    min_peak_sigma : float
        Runs whose highest net intensity is below this many sigma are left out.

    Returns
    -------
    list of (int, int)
        Index ranges ``[start, stop)``.
    """
    flag = net > max(min_peak_sigma * float(numpy.median(sigma)) * level, 0.)
    l_window, start = [], None
    for index, value in enumerate(numpy.append(flag, False)):
        if value and start is None:
            start = index
        elif not value and start is not None:
            l_window.append((start, index))
            start = None
    l_split = []
    for start, stop in l_window:
        l_split.extend(split_window_at_valleys(net, start, stop))
    l_window = l_split
    out = []
    for start, stop in l_window:
        i_max = start + int(numpy.argmax(net[start:stop]))
        if net[i_max] < min_peak_sigma * sigma[i_max] or stop - start < MIN_WINDOW_POINTS:
            continue
        # shrink to the part above level of the highest point, keep a margin
        above = numpy.flatnonzero(net[start:stop] >= level * net[i_max])
        margin = max(2, (above[-1] - above[0]) // 4)
        out.append((max(start, start + above[0] - margin),
                    min(stop, start + above[-1] + margin + 1)))
    return out


VALLEY_LEVEL = 0.5  # a valley deeper than this part of the lower neighbour peak splits a window


def split_window_at_valleys(net, start: int, stop: int, level: float = VALLEY_LEVEL):
    """Split a run of overlapping peaks at the deep valleys of the net
    intensity, so that every window holds one peak or a few close ones."""
    segment = net[start:stop]
    if segment.size < 3:
        return [(start, stop)]
    inner = segment[1:-1]
    i_max = numpy.flatnonzero((inner >= segment[:-2]) & (inner > segment[2:])) + 1
    i_min = numpy.flatnonzero((inner <= segment[:-2]) & (inner < segment[2:])) + 1
    l_cut = []
    for index in i_min:
        left, right = i_max[i_max < index], i_max[i_max > index]
        if left.size == 0 or right.size == 0:
            continue
        lower = min(segment[left[-1]], segment[right[0]])
        if segment[index] < level * lower:
            l_cut.append(index)
    bounds = [0] + l_cut + [segment.size]
    return [(start + lo, start + hi) for lo, hi in zip(bounds[:-1], bounds[1:])]


def calc_window_signature(x, residual, sigma, net):
    """Shift, relative width change and intensity ratio of one peak group.

    Parameters
    ----------
    x : numpy.ndarray
        (m,) positions (2theta in degrees or time of flight).
    residual : numpy.ndarray
        (m,) ``y_obs - y_calc``.
    sigma : numpy.ndarray
        (m,) sigma of y_obs.
    net : numpy.ndarray
        (m,) calculated net intensity.

    Returns
    -------
    dict or None
        ``position`` (centre of mass of net), ``ratio`` (1 + a),
        ``shift`` (delta, units of x: positive when the observed peak is at
        larger x), ``width`` (ds/s), ``width_s`` (s, units of x), ``chi_sq``
        of the window before and ``chi_sq_left`` after the fit, the
        z-values ``z_shift`` and ``z_width``; None when the fit fails.
    """
    weight = 1. / numpy.square(sigma)
    derivative_1 = numpy.gradient(net, x)
    derivative_2 = numpy.gradient(derivative_1, x)
    basis = numpy.stack([net, derivative_1, derivative_2, numpy.ones_like(net)], axis=1)
    normal = basis.transpose() @ (basis * weight[:, na])
    try:
        covariance = numpy.linalg.inv(normal)
    except numpy.linalg.LinAlgError:
        return None
    coefficient = covariance @ (basis.transpose() @ (weight * residual))
    a_value, b_value, c_value, _ = coefficient
    ratio = 1. + a_value
    if ratio <= 0.:
        return None
    total = float(net.sum())
    position = float((net * x).sum() / total)
    width_s = float(numpy.sqrt(max((net * numpy.square(x - position)).sum() / total, 1e-30)))
    error = numpy.sqrt(numpy.diag(covariance))
    chi_sq_left = float((weight * numpy.square(residual - basis @ coefficient)).sum())
    return {"position": position, "ratio": float(ratio),
            "shift": float(-b_value / ratio), "width": float(c_value / (ratio * width_s ** 2)),
            "width_s": width_s, "chi_sq": float((weight * numpy.square(residual)).sum()),
            "chi_sq_left": chi_sq_left,
            "z_shift": float(abs(b_value) / error[1]) if error[1] > 0 else 0.,
            "z_width": float(abs(c_value) / error[2]) if error[2] > 0 else 0.}


def _weighted_line(x, y, weight):
    """Slope and intercept of y = p0 + p1 x and the sigma of p1."""
    basis = numpy.stack([numpy.ones_like(x), x], axis=1)
    normal = basis.transpose() @ (basis * weight[:, na])
    covariance = numpy.linalg.pinv(normal)
    coefficient = covariance @ (basis.transpose() @ (weight * y))
    return coefficient[1], coefficient[0], float(numpy.sqrt(max(covariance[1, 1], 0.)))


def calc_chi_sq_decrease(residual, sigma, derivatives) -> tuple:
    """Decrease of chi_sq expected when parameters not refined yet are
    refined together: one Gauss-Newton step from the present values (the
    score test of the parameters).

    Parameters
    ----------
    residual : numpy.ndarray
        (n,) y_obs - y_calc.
    sigma : numpy.ndarray
        (n,) sigma of y_obs (points with sigma <= 0 or not finite are left out).
    derivatives : numpy.ndarray
        (n_parameter, n) derivatives of y_calc by the parameters.

    Returns
    -------
    (float, numpy.ndarray)
        The decrease of chi_sq (>= 0) and the step of the parameters
        (n_parameter,) that gives it.
    """
    residual, sigma = numpy.asarray(residual, dtype=float), numpy.asarray(sigma, dtype=float)
    derivatives = numpy.atleast_2d(numpy.asarray(derivatives, dtype=float))
    flag = numpy.isfinite(sigma) & (sigma > 0.) & numpy.isfinite(residual) & numpy.all(
        numpy.isfinite(derivatives), axis=0)
    weight = numpy.where(flag, 1. / numpy.square(numpy.where(flag, sigma, 1.)), 0.)
    residual = numpy.where(flag, residual, 0.)
    derivatives = numpy.where(flag[na, :], derivatives, 0.)
    gradient = derivatives @ (weight * residual)
    normal = (derivatives * weight[na, :]) @ derivatives.transpose()
    step = numpy.linalg.lstsq(normal, gradient, rcond=None)[0]
    return max(float(gradient @ step), 0.), step


def calc_residual_level(x, y_obs, sigma, y_calc, net) -> numpy.ndarray:
    """Level of the residual y_obs - y_calc that a misfit of the calculated
    background gives (a constant, a slope): the straight line fitted to the
    residual where the model has no peak (net intensity below 3 sigma), the
    points above the line by more than 3 sigma left out by iteration. The
    peaks the model does not explain stand above the line, also where they
    overlap so densely that no point between them is background (a local
    median there would be the peaks).

    Parameters
    ----------
    x, y_obs, sigma, y_calc, net : numpy.ndarray
        (n,) position, measured intensity, its sigma, calculated intensity
        with the background, calculated net intensity.

    Returns
    -------
    numpy.ndarray
        (n,) level, in the units of the intensities; zero when fewer than
        3 points have no calculated peak.
    """
    x, y_obs, sigma, y_calc, net = (numpy.asarray(value, dtype=float) for value in (x, y_obs, sigma, y_calc, net))
    residual = y_obs - y_calc
    flag_free = (sigma > 0.) & numpy.isfinite(sigma) & numpy.isfinite(residual) & (net < 3. * sigma)
    level = numpy.zeros(x.size)
    if numpy.count_nonzero(flag_free) < 3:
        return level
    x_centred = x - float(numpy.mean(x[flag_free]))
    weight = numpy.where(flag_free, 1. / numpy.square(numpy.where(flag_free, sigma, 1.)), 0.)
    flag = flag_free
    for _ in range(N_LEVEL_CYCLES):
        slope, intercept, _ = _weighted_line(x_centred[flag], residual[flag], weight[flag])
        level = intercept + slope * x_centred
        flag_next = flag_free & (residual <= level + 3. * sigma)
        if numpy.count_nonzero(flag_next) < 3 or numpy.array_equal(flag_next, flag):
            break
        flag = flag_next
    return level


def find_unexplained_peaks(x, y_obs, sigma, y_calc, net, max_peaks: int = 3,
                           limit: float = UNEXPLAINED_SIGMA):
    """Peaks of the measured pattern that the model does not explain.

    The peaks above the calculated pattern and the level of the residual
    (calc_residual_level: a misfit of the background is no peak) by more
    than ``limit`` sigma (powder_peaks.find_pattern_peaks) where the
    calculated net intensity is below 3 sigma. A weaker maximum that
    does not rise by ``limit`` sigma above the lowest point between it and
    a stronger unexplained peak is a part of that peak (the noise on the
    top of a diffuse peak), not one more.

    Parameters
    ----------
    x, y_obs, sigma, y_calc, net : numpy.ndarray
        (n,) position (sorted; 2theta in degrees or time of flight in μs),
        measured intensity, its sigma, calculated intensity with the
        background, calculated net intensity.
    max_peaks : int or None
        The strongest peaks kept; None for all.
    limit : float
        Least height above the calculated pattern, in sigma.

    Returns
    -------
    list of (float, float)
        (position, height in sigma), the strongest first.
    """
    x, sigma, net = (numpy.asarray(value, dtype=float) for value in (x, sigma, net))
    y_level = numpy.asarray(y_calc, dtype=float) + calc_residual_level(x, y_obs, sigma, y_calc, net)
    significance = calc_peak_significance(y_obs, sigma, y_level)
    l_peak: list = []
    l_index: list = []
    l_found = find_pattern_peaks(x, y_obs, sigma, y_level, min_sigma=limit, max_peaks=x.size)
    for position, height in sorted(l_found, key=lambda peak: -peak[1]):
        index = int(numpy.argmin(numpy.abs(x - position)))
        if net[index] >= 3. * sigma[index] or any(
                height - significance[min(index, other):max(index, other) + 1].min() < limit for other in l_index):
            continue
        l_peak.append((position, height))
        l_index.append(index)
    return l_peak if max_peaks is None else l_peak[:max_peaks]


BROAD_RATIO = 2.  # an unexplained peak wider than this many calculated peaks is diffuse
BROAD_RANGE = 10.  # the calculated peaks within this distance (units of x) give the width there


def calc_width_ratios(x, y_obs, y_calc, positions, position_window, width_window) -> numpy.ndarray:
    """FWHM of the excess y_obs - y_calc at the positions over the FWHM of
    the calculated peaks around them (the median of the windows within
    BROAD_RANGE, all of them when none is; 0 without windows).

    Parameters
    ----------
    x, y_obs, y_calc : numpy.ndarray
        (n,) position (sorted), measured and calculated intensity.
    positions : array-like
        (n_peak,) positions of the excess peaks.
    position_window, width_window : numpy.ndarray
        (n_window,) centre and rms width (units of x) of the calculated
        peak groups (calc_window_signature); a Gaussian has FWHM 2.3548 s.
    """
    positions = numpy.atleast_1d(numpy.asarray(positions, dtype=float))
    if position_window.size == 0:
        return numpy.zeros(positions.size)
    width_peak = calc_peak_widths(x, y_obs, y_calc, positions)
    l_ratio = []
    for position, width in zip(positions, width_peak):
        flag = numpy.abs(position_window - position) <= BROAD_RANGE
        width_calc = 2.3548 * float(numpy.median(width_window[flag] if flag.any() else width_window))
        l_ratio.append(width / width_calc if width_calc > 0. and numpy.isfinite(width) else 0.)
    return numpy.array(l_ratio)


def diagnose_intensity_ratios(position, ratio, weight, x, sthovl, flag_time: bool) -> list:
    """SCALE, INTENSITY_TREND and INTENSITY_SCATTER of a powder pattern from
    the intensity ratios I_obs/I_calc of its peak groups (diagnose_powder_profile).

    Parameters
    ----------
    position : numpy.ndarray
        (m,) centres of the peak groups (units of x).
    ratio : numpy.ndarray
        (m,) I_obs/I_calc of the peak groups.
    weight : numpy.ndarray
        (m,) weights of the peak groups.
    x : numpy.ndarray
        (n,) 2theta in degrees, or time of flight in μs when ``flag_time``.
    sthovl : numpy.ndarray or None
        (n,) sin(theta)/lambda in Å⁻¹ of the points (2theta or 1/time is
        used when None).
    flag_time : bool
        x is the time of flight.

    Returns
    -------
    list of (str, str)
        (keyword, text) of the signatures found.
    """
    unit = "μs" if flag_time else "°"
    l_out = []
    log_ratio = numpy.log(ratio)
    mean_log = float(numpy.average(log_ratio, weights=weight))
    if abs(mean_log) > 0.05:
        l_out.append(("SCALE", f"observed peaks are {numpy.exp(mean_log):.3g} times the "
                      "calculated ones on average: scale factor."))
    if sthovl is not None:
        variable = numpy.interp(position, x, sthovl)
        s_variable = "sin(theta)/lambda"
    else:
        variable = 1. / position if flag_time else position
        s_variable = "1/time" if flag_time else "2theta"
    slope, _, slope_sigma = _weighted_line(variable, log_ratio, weight)
    span = float(numpy.max(variable) - numpy.min(variable))
    if slope_sigma > 0. and abs(slope) > 3. * slope_sigma and abs(slope * span) > 0.1:
        direction = "falls" if slope < 0 else "grows"
        # a magnetic intensity missing from the model falls with the magnetic form factor too
        hint = ("calculated intensities fall off too slowly: larger displacement parameters, or a "
                "magnetic intensity missing from the model (induced or ordered moments)"
                if slope < 0 else "calculated intensities fall off too fast: smaller "
                "displacement parameters (or absorption)")
        l_out.append(("INTENSITY_TREND", f"I_obs/I_calc {direction} with {s_variable:} "
                      f"(by a factor {numpy.exp(abs(slope) * span):.2g} over the range): {hint:}."))
    scatter = float(numpy.sqrt(numpy.average(numpy.square(log_ratio - mean_log), weights=weight)))
    if scatter > SCATTER_LIMIT:
        l_worst = numpy.argsort(-numpy.abs(log_ratio - mean_log))[:3]
        s_worst = ", ".join(f"{position[i]:.4g}{unit:} ({ratio[i]:.2g})" for i in l_worst)
        l_out.append(("INTENSITY_SCATTER", f"peak groups misfit one by one (rms of "
                      f"log(I_obs/I_calc) = {scatter:.2f}; worst: {s_worst:}): atomic "
                      "positions, occupancies, missing atoms, texture or a wrong magnetic model."))
    return l_out


def diagnose_powder_profile(x, y_obs, sigma, y_calc, net, sthovl=None,  # noqa: C901, PLR0912, PLR0915
                            flag_time: bool = False):
    """Signatures of the misfit of a powder profile.

    Parameters
    ----------
    x : numpy.ndarray
        (n,) 2theta in degrees, or time of flight in μs when ``flag_time``.
    y_obs, sigma, y_calc, net : numpy.ndarray
        (n,) measured intensity, its sigma, calculated intensity with the
        background, calculated net intensity (all peaks, no background).
    sthovl : numpy.ndarray, optional
        (n,) sin(theta)/lambda in Å⁻¹ of the points, for the trend of the
        intensities (2theta or 1/time is used otherwise).
    flag_time : bool
        x is the time of flight.

    Returns
    -------
    list of (str, str)
        (keyword, text): SHIFT, WIDTH, INTENSITY_TREND, INTENSITY_SCATTER,
        SCALE, BACKGROUND, UNEXPLAINED_PEAK, FIT; only the signatures found.
    """
    x, y_obs, sigma = (numpy.asarray(v, dtype=float) for v in (x, y_obs, sigma))
    y_calc, net = numpy.asarray(y_calc, dtype=float), numpy.asarray(net, dtype=float)
    sigma = numpy.where(sigma > 0., sigma, numpy.inf)
    residual = y_obs - y_calc
    unit = "μs" if flag_time else "°"
    l_out = []
    chi_sq_total = float(numpy.square(residual / sigma).sum())
    l_sign, flag_window = [], numpy.zeros(x.size, dtype=bool)
    for start, stop in find_peak_windows(net, sigma):
        flag_window[start:stop] = True
        signature = calc_window_signature(
            x[start:stop], residual[start:stop], sigma[start:stop], net[start:stop])
        if signature is not None:
            l_sign.append(signature)
    chi_sq_peaks = sum(sign["chi_sq"] for sign in l_sign)
    if len(l_sign) >= 2:
        position = numpy.array([sign["position"] for sign in l_sign])
        weight = numpy.array([sign["chi_sq"] - sign["chi_sq_left"] + 1. for sign in l_sign])
        shift = numpy.array([sign["shift"] for sign in l_sign])
        width_s = numpy.array([sign["width_s"] for sign in l_sign])
        z_shift = numpy.array([sign["z_shift"] for sign in l_sign])
        # significant and not negligible against the peak width
        if numpy.median(z_shift) > 3. and numpy.median(numpy.abs(shift) / width_s) > MIN_SHIFT:
            # 2theta: a zero shift is constant, a wrong cell grows as tan(theta);
            # time of flight: zero is constant, a wrong cell (or dtt1) grows as t
            variable = position if flag_time else numpy.tan(numpy.radians(position) / 2.)
            slope, intercept, _ = _weighted_line(variable, shift, weight)
            spread_const = numpy.average(numpy.square(shift - numpy.average(shift, weights=weight)),
                                         weights=weight)
            spread_line = numpy.average(numpy.square(shift - intercept - slope * variable),
                                        weights=weight)
            mean_shift = float(numpy.average(shift, weights=weight))
            kind = ("grows with the position (unit cell" + (" or dtt1)" if flag_time else ")")
                    if spread_line < 0.5 * spread_const else "nearly constant (zero shift)")
            s_far = ""
            if numpy.median(numpy.abs(shift) / width_s) > 1.:
                s_far = (" The shift is larger than the peak width: refine may fail, use "
                         "scan_parameter for the zero shift or the cell first.")
            l_out.append(("SHIFT", f"observed peaks are shifted by {mean_shift:+.3g} {unit:} on "
                          f"average from the calculated ones, {kind:}.{s_far:}"))
        z_width = numpy.array([sign["z_width"] for sign in l_sign])
        width = numpy.array([sign["width"] for sign in l_sign])
        if numpy.median(z_width) > 3. and abs(numpy.average(width, weights=weight)) > 0.03:
            mean_width = float(numpy.average(width, weights=weight))
            half = position < numpy.median(position)
            s_where = ""
            if numpy.any(half) and numpy.any(~half):
                low = numpy.average(width[half], weights=weight[half])
                high = numpy.average(width[~half], weights=weight[~half])
                s_where = (f" ({100 * low:+.0f} % at small, {100 * high:+.0f} % at large "
                           f"{'time' if flag_time else '2theta'})")
            l_out.append(("WIDTH", f"observed peaks are {'broader' if mean_width > 0 else 'narrower'} "
                          f"than calculated by about {100 * abs(mean_width):.0f} %{s_where:}: "
                          "profile parameters."))
        flag_ratio = numpy.abs(width) <= MAX_WIDTH_CHANGE
        if numpy.count_nonzero(flag_ratio) >= 2:
            l_out.extend(diagnose_intensity_ratios(
                position[flag_ratio], numpy.array([sign["ratio"] for sign in l_sign])[flag_ratio],
                weight[flag_ratio], x, sthovl, flag_time))
        elif len(l_out) > 0 and l_out[-1][0] == "WIDTH":
            l_out[-1] = ("WIDTH", l_out[-1][1] + (
                f" The intensities are compared when the widths agree within {100 * MAX_WIDTH_CHANGE:.0f} %: "
                "the scale and the structure are judged after the width is fitted."))
    flag_bkg = ~flag_window & numpy.isfinite(sigma)
    if numpy.count_nonzero(flag_bkg) >= 10:
        index = numpy.flatnonzero(flag_bkg)
        l_part = numpy.array_split(index, min(5, index.size // 5))
        l_text = []
        for part in l_part:
            mean = float(numpy.mean(residual[part] / sigma[part]) * numpy.sqrt(part.size))
            mean_z = float(numpy.mean(residual[part] / sigma[part]))
            if abs(mean) > BACKGROUND_SIGMA * 3. and abs(mean_z) > 0.5:
                l_text.append(f"{'too low' if mean_z > 0 else 'too high'} at {x[part[0]]:.4g}-"
                              f"{x[part[-1]]:.4g} {unit:} ({mean_z:+.1f} sigma)")
        if l_text:
            l_out.append(("BACKGROUND", "the calculated background is " + "; ".join(l_text)
                          + ": background points or coefficients."))
    l_peak = find_unexplained_peaks(x, y_obs, sigma, y_calc, net)
    if l_peak:
        position_window = numpy.array([sign["position"] for sign in l_sign])
        width_window = numpy.array([sign["width_s"] for sign in l_sign])
        ratio_width = calc_width_ratios(x, y_obs, y_calc, [position for position, _ in l_peak],
                                        position_window, width_window)
        s_peak = ", ".join(f"{position:.4g}{unit:} ({height:.0f} sigma"
                           + (f", {ratio:.1f} times wider than the calculated peaks)" if ratio > BROAD_RATIO else ")")
                           for (position, height), ratio in zip(l_peak, ratio_width))
        s_broad = (" A peak much wider than the calculated ones is no reflection of a phase but diffuse "
                   "scattering: the reflections of layers with stacking faults (a sharp edge and a long tail to "
                   "one side, the Warren shape) or a short-range order."
                   if numpy.any(ratio_width > BROAD_RATIO) else "")
        l_out.append(("UNEXPLAINED_PEAK", f"measured peaks without calculated ones at {s_peak:}: "
                      f"an impurity phase, a wrong cell or space group, or magnetic reflections.{s_broad:}"))
    share = chi_sq_peaks / chi_sq_total if chi_sq_total > 0 else 0.
    l_out.append(("FIT", f"chi_sq/n = {chi_sq_total / max(x.size, 1):.4g}; {100 * share:.0f} % of chi_sq "
                  f"is in {len(l_sign):} peak groups, the rest in the background regions."))
    return l_out


def diagnose_single_crystal(index_hkl, i_obs, i_sigma, i_calc, sthovl,
                            n_parameter: int = 0, max_worst: int = 5, centring_shift=None):
    """Signatures of the misfit of single-crystal intensities.

    Parameters
    ----------
    index_hkl : numpy.ndarray
        (3, n) Miller indices.
    i_obs, i_sigma, i_calc : numpy.ndarray
        (n,) measured intensities, their sigmas, calculated intensities.
    sthovl : numpy.ndarray
        (n,) sin(theta)/lambda in Å⁻¹.
    n_parameter : int
        Number of refined parameters (0: not reported).
    max_worst : int
        Number of the worst reflections listed.
    centring_shift : array-like, optional
        (n_shift, 3) centring translations of the lattice of the crystal
        (SpaceGroup.shift): reflections without intensity forbidden by them
        are told apart.

    Returns
    -------
    list of (str, str)
        NO_INTENSITY, EXTINCTION, INTENSITY_TREND, SCALE, WORST, DATA, SIGMA, FIT.
    """
    index_hkl = numpy.asarray(index_hkl, dtype=float)
    i_obs, i_sigma = numpy.asarray(i_obs, dtype=float), numpy.asarray(i_sigma, dtype=float)
    i_calc, sthovl = numpy.asarray(i_calc, dtype=float), numpy.asarray(sthovl, dtype=float)
    # the ratios I_obs/I_calc: without the reflections the model gives no intensity
    flag = (i_sigma > 0.) & (i_calc > 0.) & ~_flag_no_intensity(i_calc) & (i_obs > 2. * i_sigma)
    l_out = []
    l_out.extend(_diagnose_no_intensity(index_hkl, i_obs, i_sigma, i_calc, centring_shift))
    z_value = (i_obs - i_calc) / numpy.where(i_sigma > 0., i_sigma, numpy.inf)
    if numpy.count_nonzero(flag) >= 10:
        log_ratio = numpy.log(i_obs[flag] / i_calc[flag])
        # error of log(I_obs) is sigma/I_obs
        weight = numpy.square(i_obs[flag] / i_sigma[flag])
        weight = weight / weight.max()
        mean_log = float(numpy.average(log_ratio, weights=weight))
        order = numpy.argsort(-i_calc[flag])
        n_strong = max(3, order.size // 10)
        strong, rest = order[:n_strong], order[n_strong:]
        ratio_strong = float(numpy.exp(numpy.median(log_ratio[strong])))
        ratio_rest = float(numpy.exp(numpy.median(log_ratio[rest])))
        if ratio_strong < 0.9 * ratio_rest:
            l_out.append(("EXTINCTION", f"the strongest 10 % of reflections are weaker than the others "
                          f"compared with the model (median I_obs/I_calc {ratio_strong:.2f} for them, "
                          f"{ratio_rest:.2f} for the others; both are measured, none is expected): "
                          "extinction: give extinction.radius (e.g. 30) or extinction.mosaicity (e.g. 60) "
                          "a start value with set_parameter, then refine it (a value of 0 does not move)."))
        elif ratio_strong > 1.1 * ratio_rest:
            l_out.append(("EXTINCTION", f"the strongest reflections are stronger than calculated "
                          f"(I_obs/I_calc = {ratio_strong:.2f} against {ratio_rest:.2f}): the "
                          "extinction correction is too large."))
        if abs(mean_log) > 0.05:
            l_out.append(("SCALE", f"I_obs/I_calc = {numpy.exp(mean_log):.3g} on average: scale factor."))
        slope, _, slope_sigma = _weighted_line(sthovl[flag], log_ratio, weight)
        span = float(sthovl[flag].max() - sthovl[flag].min())
        if slope_sigma > 0. and abs(slope) > 3. * slope_sigma and abs(slope * span) > 0.1:
            hint = ("larger displacement parameters" if slope < 0 else
                    "smaller displacement parameters")
            l_out.append(("INTENSITY_TREND", f"I_obs/I_calc {'falls' if slope < 0 else 'grows'} "
                          f"with sin(theta)/lambda (factor {numpy.exp(abs(slope) * span):.2g} over "
                          f"the range): {hint:}."))
    l_worst = numpy.argsort(-numpy.abs(z_value))[:max_worst]
    s_worst = ", ".join(
        f"{form_fractional_hkl_labels(*index_hkl[:, i:i + 1])[0]:} "
        f"{z_value[i]:+.1f}" for i in l_worst if numpy.isfinite(z_value[i]))
    if s_worst:
        l_out.append(("WORST", f"reflections with the largest (I_obs - I_calc)/sigma: {s_worst:}."))
    if n_parameter > 0:
        ratio = i_obs.size / n_parameter
        s_low = " (low: refine fewer parameters)" if ratio < 10 else ""
        l_out.append(("DATA", f"{i_obs.size:} reflections for {n_parameter:} refined parameters "
                      f"({ratio:.0f} per parameter){s_low:}."))
    d_factor = calc_agreement_factors(i_obs, i_sigma, i_calc)
    chi_sq_per_n, r_f2 = float(d_factor["chi_sq_per_n"]), float(d_factor["r_p"])
    if r_f2 <= R_F2_GOOD and chi_sq_per_n >= CHI_SQ_PER_N_SIGMA:
        l_out.append(("SIGMA", f"chi_sq/n = {chi_sq_per_n:.4g} with R_F2 = {100 * r_f2:.1f} %: the model "
                      "describes the intensities well; so high a chi_sq/n points to sigmas of the "
                      "reflections that are too small (data reduction), not to a wrong model. Judge the "
                      "model by R_F2; check the integration of the WORST reflections (background, "
                      "integration window, overlapping peaks) in the data reduction."))
    l_out.append(("FIT", f"chi_sq/n = {chi_sq_per_n:.4g}, R_F2 = {100 * r_f2:.1f} %."))
    return l_out


def _flag_no_intensity(i_calc):
    """Calculated intensities that are zero: below 1e-8 of the strongest one
    (rounding noise of a structure factor that vanishes by symmetry)."""
    i_max = float(numpy.max(numpy.abs(i_calc), initial=0.))
    return numpy.abs(i_calc) <= 1e-8 * max(i_max, 1e-30)


def _diagnose_no_intensity(index_hkl, i_obs, i_sigma, i_calc, centring_shift=None) -> list:
    """Observed reflections (I_obs > 3 sigma) that the model gives no
    intensity at all: no parameter of the model can fit them, the model
    lacks a part (R_F2 = 1 when it is so for all of them)."""
    flag_zero = _flag_no_intensity(i_calc)
    flag_observed = (i_sigma > 0.) & (i_obs > 3. * i_sigma)
    n_zero = int(numpy.count_nonzero(flag_zero & flag_observed))
    if n_zero == 0:
        return []
    s_out = (f"{n_zero:} of {int(numpy.count_nonzero(flag_observed)):} observed reflections have "
             "no calculated intensity: refining parameters cannot fit them, the model lacks what "
             "scatters there")
    flag_fraction = flag_fractional_indices(index_hkl)
    n_satellite = int(numpy.count_nonzero(flag_zero & flag_observed & flag_fraction))
    if n_satellite > 0:
        i_first = int(numpy.flatnonzero(flag_zero & flag_observed & flag_fraction)[0])
        s_hkl = form_fractional_hkl_labels(*index_hkl[:, i_first:i_first + 1])[0]
        s_out += (f"; {n_satellite:} of them have fractional indices, e.g. "
                  f"{s_hkl:}: satellites of a propagation vector; the model has no magnetic "
                  "(modulated) structure with this vector or not the magnetic domains "
                  "(other arms of the star of k) that give them")
    n_forbidden = 0 if centring_shift is None else int(numpy.count_nonzero(
        flag_zero & flag_observed & flag_centring_forbidden(index_hkl, centring_shift)))
    if n_forbidden > 0:
        s_out += (f"; {n_forbidden:} of them have integer indices forbidden by the centring of the "
                  "lattice: satellites of an integer k that breaks the centring (as (0, 0, 1) of an "
                  "R lattice in hexagonal axes; find_propagation_vectors gives it), which a k = 0 "
                  "structure cannot give, or a wrong lattice of the model")
    n_integer = n_zero - n_satellite - n_forbidden
    if n_integer > 0:
        s_out += (f"; {n_integer:} of them have integer indices: the nuclear structure gives them "
                  "no intensity (forbidden by its symmetry or zero by the positions), so they are "
                  "magnetic reflections of a structure with k = (0, 0, 0), or the space group or "
                  "atoms of the model are wrong")
    return [("NO_INTENSITY", s_out + ".")]


def diagnose_flip_ratios(index_hkl, fr_obs, fr_sigma, fr_calc, sthovl,
                         n_parameter: int = 0, max_worst: int = 5):
    """Signatures of the misfit of flip ratios.

    Parameters
    ----------
    index_hkl : numpy.ndarray
        (3, n) Miller indices.
    fr_obs, fr_sigma, fr_calc : numpy.ndarray
        (n,) measured flip ratios, their sigmas and the calculated ones.
    sthovl : numpy.ndarray
        (n,) sin(theta)/lambda in Å⁻¹.

    Returns
    -------
    list of (str, str)
        NO_MAGNETIC_SIGNAL, TREND, WORST, DATA, FIT.
    """
    fr_obs, fr_sigma = numpy.asarray(fr_obs, dtype=float), numpy.asarray(fr_sigma, dtype=float)
    fr_calc, sthovl = numpy.asarray(fr_calc, dtype=float), numpy.asarray(sthovl, dtype=float)
    z_value = (fr_obs - fr_calc) / numpy.where(fr_sigma > 0., fr_sigma, numpy.inf)
    finite = numpy.isfinite(z_value)
    l_out = []
    if numpy.allclose(fr_calc, 1., atol=1e-6):
        l_out.append(("NO_MAGNETIC_SIGNAL", "all calculated flip ratios are 1: the model has no "
                      "magnetic scattering (field, susceptibility or moments missing; "
                      "check_flip_ratio_model)."))
    if numpy.count_nonzero(finite) >= 10:
        # the magnetic signal is |FR - 1|: a model too weak at large sin(theta)/lambda
        # points to the form factor (kappa)
        signal = numpy.sign(fr_calc[finite] - 1.) * z_value[finite]
        slope, _, slope_sigma = _weighted_line(sthovl[finite], signal, numpy.ones(signal.size))
        if slope_sigma > 0. and abs(slope) > 3. * slope_sigma:
            l_out.append(("TREND", f"the calculated magnetic signal |FR-1| is too "
                          f"{'weak' if slope > 0 else 'strong'} at large sin(theta)/lambda: "
                          "the magnetic form factor (kappa) or the anisotropy of the susceptibility."))
    l_worst = numpy.argsort(-numpy.where(finite, numpy.abs(z_value), -1.))[:max_worst]
    s_worst = ", ".join(
        f"{form_fractional_hkl_labels(*index_hkl[:, i:i + 1])[0]:} "
        f"{z_value[i]:+.1f}" for i in l_worst if finite[i])
    if s_worst:
        l_out.append(("WORST", f"flip ratios with the largest (FR_obs - FR_calc)/sigma: {s_worst:}."))
    if n_parameter > 0:
        l_out.append(("DATA", f"{fr_obs.size:} flip ratios for {n_parameter:} refined parameters."))
    l_out.append(("FIT", f"chi_sq/n = {float(numpy.mean(numpy.square(z_value[finite]))):.4g}."))
    return l_out
