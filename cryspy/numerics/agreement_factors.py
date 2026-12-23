"""Agreement factors between experimental and calculated profiles.

calc_chi_sq_by_signal is the one chi-square used by the refinement
(RhoChi), the background fits and the reports of the experiments.
"""
import numpy

na = numpy.newaxis


def calc_chi_sq_by_signal(
        signal_exp: numpy.ndarray, signal_sigma: numpy.ndarray,
        signal_model: numpy.ndarray, included_points: numpy.ndarray | None = None,
        residual_max: float | None = None, flag_skip_nan: bool = False,
        flag_signal_model: bool = False, l_residual: list | None = None):
    """Chi-square of a signal: sum of ((exp - model)/sigma)^2.

    Parameters
    ----------
    signal_exp, signal_sigma, signal_model : numpy.ndarray
        Experimental signal, its sigma and the model (any shape, the same
        for all three or broadcastable, arbitrary units).
    included_points : numpy.ndarray, optional
        Boolean mask of the points taken into account (not excluded, not
        NaN); all points by default.
    residual_max : float, optional
        Residuals (exp - model)/sigma above it are taken equal to it, so
        that the points far above the model (peaks over a background)
        weigh as residual_max^2 only.
    flag_skip_nan : bool
        Leave out the points where the residual is NaN (not measured
        points of 2d patterns).
    flag_signal_model : bool
        Calculate the derivatives over signal_model.
    l_residual : list, optional
        The residuals (exp - model)/sigma of the points taken into
        account, flattened, are appended to it: chi_sq is the sum of
        their squares (the vector of the least squares).

    Returns
    -------
    chi_sq : float
    dder : dict
        With flag_signal_model, "signal_model" is d chi_sq/d model and
        "signal_model_signal_model" the diagonal of the second derivative
        (2/sigma^2); both have the shape of the signal and are zero at
        the excluded points and at the clipped residuals.
    """
    if included_points is not None:
        # excluded points may have no sigma (0): they do not enter chi_sq
        shape = numpy.broadcast_shapes(numpy.shape(signal_exp), numpy.shape(signal_model),
                                       numpy.shape(signal_sigma), numpy.shape(included_points))
        signal_sigma = numpy.where(numpy.broadcast_to(included_points, shape), signal_sigma, 1.)
    residual = (signal_exp - signal_model) / signal_sigma
    if included_points is None:
        included_points = numpy.ones(residual.shape, dtype=bool)
    else:
        included_points = numpy.broadcast_to(included_points, residual.shape)
    if flag_skip_nan:
        included_points = numpy.logical_and(included_points, numpy.logical_not(numpy.isnan(residual)))
    flag_free = included_points
    if residual_max is not None:
        flag_free = numpy.logical_and(included_points, residual <= residual_max)
        residual = numpy.minimum(residual, residual_max)
    chi_sq = numpy.sum(numpy.square(residual[included_points]))
    if l_residual is not None:
        l_residual.append(numpy.ravel(residual[included_points]))
    dder = {}
    if flag_signal_model:
        dder["signal_model"] = numpy.where(flag_free, -2. * residual / signal_sigma, 0.)
        dder["signal_model_signal_model"] = numpy.where(
            flag_free, 2. / numpy.square(signal_sigma), 0.)
    return chi_sq, dder


def calc_chi_sq_derivatives_by_model_derivatives(
        der_chi_sq_model: numpy.ndarray, dder_chi_sq_model_model: numpy.ndarray,
        der_model_parameter: numpy.ndarray) -> tuple:
    """First and second derivatives of chi_sq over the parameters by the
    chain rule through the model, in the Gauss-Newton approximation (the
    second derivatives of the model are left out).

    Parameters
    ----------
    der_chi_sq_model, dder_chi_sq_model_model : numpy.ndarray
        (...) d chi_sq / d model and the diagonal of d2 chi_sq / d model2 at
        every point (calc_chi_sq_by_signal; zero at the excluded points).
    der_model_parameter : numpy.ndarray
        (..., n_parameter) d model / d parameter; a column with NaN (a
        parameter without an analytical derivative) gives NaN in its row
        and column of the result.

    Returns
    -------
    der_chi_sq : numpy.ndarray
        (n_parameter, ) d chi_sq / d parameter.
    dder_chi_sq : numpy.ndarray
        (n_parameter, n_parameter) d2 chi_sq / d parameter_i d parameter_j.
    """
    axis_point = tuple(range(der_model_parameter.ndim - 1))
    n_parameter = der_model_parameter.shape[-1]
    flag_known = numpy.logical_not(numpy.isnan(der_model_parameter).any(axis=axis_point))
    # only the known columns are multiplied: a 2D pattern times n_parameter^2 is large
    der_known = der_model_parameter[..., flag_known]
    der_chi_sq = numpy.full((n_parameter, ), numpy.nan, dtype=float)
    dder_chi_sq = numpy.full((n_parameter, n_parameter), numpy.nan, dtype=float)
    der_chi_sq[flag_known] = (der_chi_sq_model[..., na] * der_known).sum(axis=axis_point)
    dder_chi_sq[numpy.ix_(flag_known, flag_known)] = (
        dder_chi_sq_model_model[..., na, na] * der_known[..., :, na] * der_known[..., na, :]).sum(axis=axis_point)
    return der_chi_sq, dder_chi_sq


def calc_agreement_factors(
        signal_exp: numpy.ndarray, signal_sigma: numpy.ndarray,
        signal_calc: numpy.ndarray, flag_in: numpy.ndarray | None = None) -> dict:
    """Calculate chi_sq, R-factors of a profile.

    Parameters
    ----------
    signal_exp, signal_sigma, signal_calc : numpy.ndarray
        Experimental signal, its sigma and calculated signal (any shape,
        the same for all three, arbitrary units). Points with not finite
        values are skipped (not measured points of 2d patterns).
    flag_in : numpy.ndarray, optional
        True for the points taken into account (not excluded).

    Returns
    -------
    dict
        "n_point", "chi_sq" (sum of ((exp - calc)/sigma)^2),
        "chi_sq_per_n", "r_p" (sum|exp - calc|/sum|exp|),
        "r_wp" (sqrt(sum w (exp - calc)^2 / sum w exp^2), w = 1/sigma^2).
    """
    signal_exp = numpy.asarray(signal_exp, dtype=float).flatten()
    signal_sigma = numpy.asarray(signal_sigma, dtype=float).flatten()
    signal_calc = numpy.asarray(signal_calc, dtype=float).flatten()
    flag = (numpy.isfinite(signal_exp) & numpy.isfinite(signal_sigma) &
            numpy.isfinite(signal_calc) & (signal_sigma > 0.))
    if flag_in is not None:
        flag = flag & numpy.asarray(flag_in, dtype=bool).flatten()
    n_point = int(flag.sum())
    res = {"n_point": n_point, "chi_sq": numpy.nan, "chi_sq_per_n": numpy.nan,
           "r_p": numpy.nan, "r_wp": numpy.nan}
    if n_point == 0:
        return res
    y_exp, y_sigma, y_calc = signal_exp[flag], signal_sigma[flag], signal_calc[flag]
    weight = 1./numpy.square(y_sigma)
    chi_sq = float(calc_chi_sq_by_signal(y_exp, y_sigma, y_calc)[0])
    res["chi_sq"] = chi_sq
    res["chi_sq_per_n"] = chi_sq/n_point
    denom_p = numpy.sum(numpy.abs(y_exp))
    if denom_p > 0.:
        res["r_p"] = float(numpy.sum(numpy.abs(y_exp - y_calc))/denom_p)
    denom_wp = numpy.sum(weight*numpy.square(y_exp))
    if denom_wp > 0.:
        res["r_wp"] = float(numpy.sqrt(
            numpy.sum(weight*numpy.square(y_exp - y_calc))/denom_wp))
    return res


def report_powder_agreement(
        dict_signal: dict, flag_sum: bool = True, flag_diff: bool | None = None) -> str:
    """Report (markdown) on agreement of powder profiles with the model.

    Parameters
    ----------
    dict_signal : dict
        Arrays of the processed profile named as attributes of PdProcL,
        TOFProcL, Pd2dProc: "intensity_plus_net", "intensity_minus_net",
        "intensity_bkg_calc" (model), "intensity", "intensity_sigma"
        (unpolarized experiment) or "intensity_plus", "intensity_plus_sigma",
        "intensity_minus", "intensity_minus_sigma" (polarized experiment),
        "excluded" (excluded points, optional).
    flag_sum : bool
        Sum of up and down signals is fitted.
    flag_diff : bool
        Difference of up and down signals is fitted (polarized experiment);
        None means "if the experiment is polarized".

    The sum signal is compared to plus_net + minus_net + bkg_calc without
    the excluded points; the difference to plus_net - minus_net at all
    points, as chi_sq is calculated in the refinement.
    """
    keys = dict_signal.keys()
    if not (("intensity_plus_net" in keys) and ("intensity_minus_net" in keys)
            and ("intensity_bkg_calc" in keys)):
        return ""
    plus_net = numpy.asarray(dict_signal["intensity_plus_net"], dtype=float)
    minus_net = numpy.asarray(dict_signal["intensity_minus_net"], dtype=float)
    bkg = numpy.asarray(dict_signal["intensity_bkg_calc"], dtype=float)
    flag_polarized = all([key in keys for key in (
        "intensity_plus", "intensity_plus_sigma", "intensity_minus",
        "intensity_minus_sigma")])
    if flag_polarized:
        up = numpy.asarray(dict_signal["intensity_plus"], dtype=float)
        s_up = numpy.asarray(dict_signal["intensity_plus_sigma"], dtype=float)
        down = numpy.asarray(dict_signal["intensity_minus"], dtype=float)
        s_down = numpy.asarray(dict_signal["intensity_minus_sigma"], dtype=float)
        signal_sum = up + down
        sigma_sum = numpy.sqrt(numpy.square(s_up) + numpy.square(s_down))
    elif ("intensity" in keys) and ("intensity_sigma" in keys):
        signal_sum = numpy.asarray(dict_signal["intensity"], dtype=float)
        sigma_sum = numpy.asarray(dict_signal["intensity_sigma"], dtype=float)
    else:
        return ""
    if flag_diff is None:
        flag_diff = flag_polarized
    flag_diff = flag_diff and flag_polarized

    if "excluded" in keys:
        flag_excluded = numpy.asarray(dict_signal["excluded"], dtype=bool)
    else:
        flag_excluded = numpy.zeros(signal_sum.shape, dtype=bool)
    flag_measured = numpy.isfinite(signal_sum)
    n_measured = int(flag_measured.sum())
    n_excluded = int((flag_excluded & flag_measured).sum())

    ls_out = ["# Agreement with the model", ""]
    ls_out.append(f"| Measured points | {n_measured:} |")
    ls_out.append(f"| Excluded points | {n_excluded:} |")
    l_signal = []
    res = calc_agreement_factors(
        signal_sum, sigma_sum, plus_net + minus_net + bkg,
        flag_in=numpy.logical_not(flag_excluded))
    s_name = "up + down" if flag_polarized else "intensity"
    s_fitted = "yes" if (flag_sum or not flag_polarized) else "no"
    l_signal.append((s_name, s_fitted, res))
    if flag_polarized:
        res = calc_agreement_factors(
            up - down, sigma_sum, plus_net - minus_net)
        s_fitted = "yes" if flag_diff else "no"
        l_signal.append(("up − down", s_fitted, res))
    ls_out.append("")
    ls_out.append("| Signal | Fitted | Points | χ²/n | R_p | R_wp |")
    ls_out.append("|:---|:---:|---:|---:|---:|---:|")
    for s_name, s_fitted, res in l_signal:
        ls_out.append(
            f"| {s_name:} | {s_fitted:} | {res['n_point']:} | "
            f"{res['chi_sq_per_n']:.2f} | {100*res['r_p']:.2f}% | "
            f"{100*res['r_wp']:.2f}% |")
    return "\n".join(ls_out)
