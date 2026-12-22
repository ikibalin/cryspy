"""Results of the refinements of an object kept for AI assistants.

An assistant (a language model) refines step by step and decides itself
whether a step is good. CrysPy gives it the facts: the change of
chi-square per point (the number of points may change between
calculations) and, for single crystals, of R_F2 since the previous
calculation, warnings about unphysical values, and the way back. Before every refinement the parameters are kept,
so that undo_refinement returns them:

    >>> keep_snapshot(cryspy_object)
    >>> result = rhochi_rietveld_refinement(cryspy_object)
    >>> restore_snapshot(cryspy_object)  # the refinement made it worse

The history of an object lives while the object lives (weak references),
nothing is written to the object itself.
"""
import math
import weakref
from collections.abc import Callable

from cryspy.assistant.experiments import find_scales_of_satellites_only
from cryspy.assistant.parameters import take_parameter_records
from cryspy.cif.base.datan import DataN

MAX_SNAPSHOTS = 10
CHI_SQ_TOLERANCE = 1e-3  # relative increase of chi_sq/n or R_F2 taken as "not worse"
CORRELATION_WARNING = 0.95
OCCUPANCY_MAX = 1.05  # partial occupancies may slightly exceed 1 within sigma
KAPPA_RANGE = (0.5, 2.)  # the magnetic form factor is rarely expanded or contracted more

D_HISTORY: weakref.WeakKeyDictionary = weakref.WeakKeyDictionary()


class History:
    """Metrics of the last calculation, the refinement flags at that
    moment (checkpoint) and the snapshots before the refinements."""

    def __init__(self) -> None:
        self.d_metrics: dict | None = None
        self.l_flag_checkpoint: list | None = None
        # the parameters at the last calculation and whether the calculated
        # data (pd_proc, ...) are still of the present object: a tool that
        # changes the object without calculating it makes them stale
        self.l_value_checkpoint: list | None = None
        self.flag_data_current: bool = False
        self.n_checkpoint: int = 0
        self.l_snapshot: list[dict] = []
        # mode of the last refinement: "" (Rietveld), "refine_intensities" or
        # "fixed_intensities" (profile matching); refine_one_by_one follows it
        self.matching_mode: str = ""
        # a profile matching was done since the object was opened: the
        # profile is described (pd_peak of a file may be of an old one)
        self.flag_profile_matched: bool = False
        # the parameters after the last multistart (refine_multistart): at
        # these values the search for a deeper minimum is done
        self.l_value_multistart: list | None = None
        # the parameters at the end of the last refinement: a local minimum
        # is possible only at the values a refinement stopped at
        self.l_value_refined: list | None = None


def take_history(cryspy_object) -> History:
    if cryspy_object not in D_HISTORY:
        D_HISTORY[cryspy_object] = History()
    return D_HISTORY[cryspy_object]


def take_flags(cryspy_object) -> list:
    return [(record.path, record.flag_refinement)
            for record in take_parameter_records(cryspy_object)]


def take_values(cryspy_object) -> list:
    return [(record.path, record.value) for record in take_parameter_records(cryspy_object)]


def keep_checkpoint(cryspy_object, d_metrics: dict):
    """Remember the metrics, the refinement flags and the values of the
    parameters after a calculation: its calculated data are current."""
    history = take_history(cryspy_object)
    history.d_metrics = d_metrics
    history.l_flag_checkpoint = take_flags(cryspy_object)
    history.l_value_checkpoint = take_values(cryspy_object)
    history.flag_data_current = True
    history.n_checkpoint += 1


def mark_data_stale(cryspy_object):
    """The object was changed after its last calculation (a tool that does
    not calculate it): its calculated data are not of the present object."""
    take_history(cryspy_object).flag_data_current = False


def take_last_fit(cryspy_object) -> str | None:
    """The kind of fit (FIT_MODEL, FIT_PROFILE_MATCHING) of the last
    calculation in this session, None without one."""
    d_metrics = take_history(cryspy_object).d_metrics
    return None if d_metrics is None else d_metrics.get("fit", FIT_MODEL)


def is_data_current(cryspy_object) -> bool:
    """The calculated data of the object are of its last calculation in this
    session and nothing was changed since: no tool changed the object
    without calculating it, and the parameters have the values of the
    calculation (an exact comparison: the same values are stored back, any
    change by hand or by the editor shows)."""
    history = take_history(cryspy_object)
    return history.flag_data_current and history.l_value_checkpoint == take_values(cryspy_object)


def keep_snapshot(cryspy_object):
    """Keep the values and sigmas before a refinement, with the refinement
    flags of the last checkpoint: undo returns the parameters marked after
    it (by refine_parameters) to their previous state too."""
    history = take_history(cryspy_object)
    l_value = [(record.path, record.value, record.sigma)
               for record in take_parameter_records(cryspy_object)]
    l_flag = history.l_flag_checkpoint
    if l_flag is None:
        l_flag = take_flags(cryspy_object)
    history.l_snapshot.append(
        {"values": l_value, "flags": l_flag, "metrics": history.d_metrics})
    del history.l_snapshot[:-MAX_SNAPSHOTS]


def restore_snapshot(cryspy_object) -> dict | None:
    """Return the parameters to the last snapshot; None if there is none.

    Constrained parameters are restored too, so the object stays
    consistent without applying the constraints again."""
    history = take_history(cryspy_object)
    if len(history.l_snapshot) == 0:
        return None
    snapshot = history.l_snapshot.pop()
    d_record = {record.path: record for record in take_parameter_records(cryspy_object)}
    for path, value, sigma in snapshot["values"]:
        record = d_record.get(path)
        if record is not None:
            record.set_value(value)
            setattr(record.item, f"{record.attribute:}_sigma", sigma)
    for path, flag in snapshot["flags"]:
        record = d_record.get(path)
        if record is not None and not record.flag_constraint:
            record.set_refinement(flag)
    history.d_metrics = snapshot["metrics"]
    history.l_flag_checkpoint = snapshot["flags"]
    return snapshot


def take_max_correlation(result: dict) -> float | None:
    matrix = result.get("correlation_matrix", None)
    if matrix is None or len(matrix) < 2:
        return None
    n_param = len(matrix)
    return max(abs(float(matrix[ind_1][ind_2]))
               for ind_1 in range(n_param) for ind_2 in range(ind_1 + 1, n_param))


def calc_r_f2(diffrn_refln) -> float | None:
    """R_F2 = sum |I_obs - I_calc| / sum I_obs of the measured reflections
    which are not excluded (unpolarized single crystal: I = F^2 with
    extinction and scale); None without measured intensities."""
    numerator, denominator = 0., 0.
    for item in diffrn_refln.items:
        if not (item.is_attribute("intensity") and item.is_attribute("intensity_calc")):
            continue
        if item.is_attribute("excluded") and bool(item.excluded):
            continue
        numerator += abs(float(item.intensity) - float(item.intensity_calc))
        denominator += abs(float(item.intensity))
    if denominator == 0.:
        return None
    return numerator / denominator


def take_r_f2(cryspy_object) -> dict[str, float]:
    """R_F2 of every single crystal experiment with intensities, by the
    name of its data block."""
    d_r_f2 = {}
    for data in getattr(cryspy_object, "items", []):
        if isinstance(data, DataN) and data.is_attribute("diffrn_refln"):
            r_f2 = calc_r_f2(data.diffrn_refln)
            if r_f2 is not None:
                d_r_f2[str(data.data_name)] = r_f2
    return d_r_f2


def calc_change(value: float, previous: float) -> float | None:
    if previous > 0. and math.isfinite(value):
        return (value - previous) / previous
    return None


FIT_MODEL = "model"
FIT_PROFILE_MATCHING = "profile matching"
PREVIOUS_CALCULATION = "the previous calculation"
START_OF_REFINEMENT = "the start of this refinement"


def is_same_fit(d_previous: dict | None, fit: str) -> bool:
    """Whether the previous metrics are of the same kind of fit: the
    chi_sq/n of a profile matching (free intensities of the peaks) is far
    below the one of a model at the same parameters, the two are not
    compared (metrics without "fit" are of a model)."""
    return (d_previous or {}).get("fit", FIT_MODEL) == fit


def add_other_fit(d_metrics: dict, d_other: dict | None):
    """Name in d_metrics the chi_sq/n of the calculation before, of
    another fit (see is_same_fit), as not comparable (format_metrics)."""
    d_other = d_other or {}
    if "chi_sq_per_n" in d_other and not is_same_fit(d_other, d_metrics.get("fit", FIT_MODEL)):
        d_metrics["chi_sq_per_n_other_fit"] = d_other["chi_sq_per_n"]
        d_metrics["other_fit"] = d_other.get("fit", FIT_MODEL)


def take_comparable_previous(d_metrics: dict, d_previous: dict | None) -> dict:
    """The metrics of d_previous compared with d_metrics (of the fit
    d_metrics["fit"]): of another fit only the number of points, its
    chi_sq/n is named as not comparable (add_other_fit)."""
    d_previous = d_previous or {}
    if not is_same_fit(d_previous, d_metrics["fit"]):
        add_other_fit(d_metrics, d_previous)
        return {key: value for key, value in d_previous.items() if key == "n_point"}
    if "label" in d_previous:
        d_metrics["previous_label"] = d_previous["label"]
    return d_previous


def form_metrics(result: dict, cryspy_object, n_point: int | None = None,
                 d_previous: dict | None = None, flag_model_change: bool = False,
                 d_value_before: dict | None = None, fit: str = FIT_MODEL) -> dict:
    """Numbers of a calculation or refinement for the assistant and for
    the checks of a recipe; d_previous: the metrics of the previous
    calculation, compared by chi_sq/n and R_F2 when they are of the same
    fit (FIT_MODEL or FIT_PROFILE_MATCHING, see is_same_fit); its "label"
    names it in the text (PREVIOUS_CALCULATION by default).
    flag_model_change: the model was changed on purpose (e.g. the type of
    a tensor), so a worse chi_sq/n is not a warning. d_value_before:
    {path: value} of the refined parameters before a refinement (see
    find_warnings)."""
    d_metrics: dict = {"fit": fit}
    d_previous = take_comparable_previous(d_metrics, d_previous)
    chi_sq = float(result["chi_sq"]) if "chi_sq" in result else None
    if chi_sq is not None:
        d_metrics["chi_sq"] = chi_sq
    if n_point is None and "n_point" in result:
        n_point = int(result["n_point"])
    if n_point is None:  # a refinement without iterations: the same data as before
        n_point = d_previous.get("n_point", None)
    if n_point is not None and n_point > 0:
        d_metrics["n_point"] = n_point
        if chi_sq is not None:
            d_metrics["chi_sq_per_n"] = chi_sq / n_point
    if "chi_sq_per_n" in d_metrics and "chi_sq_per_n" in d_previous:
        d_metrics["chi_sq_per_n_previous"] = d_previous["chi_sq_per_n"]
        change = calc_change(d_metrics["chi_sq_per_n"], d_previous["chi_sq_per_n"])
        if change is not None:
            d_metrics["chi_sq_per_n_change"] = change
    d_r_f2 = take_r_f2(cryspy_object)
    if len(d_r_f2) > 0:
        d_metrics["r_f2"] = d_r_f2
        d_r_f2_previous = {name: value for name, value in d_previous.get("r_f2", {}).items()
                           if name in d_r_f2}
        if len(d_r_f2_previous) > 0:
            d_metrics["r_f2_previous"] = d_r_f2_previous
    if "parameter_name" in result:
        d_metrics["n_refined"] = len(result["parameter_name"])
    max_correlation = take_max_correlation(result)
    if max_correlation is not None:
        d_metrics["max_correlation"] = max_correlation
    if result.get("stopped", False):
        d_metrics["stopped"] = True
    d_metrics["warnings"] = find_warnings(d_metrics, cryspy_object, flag_compare=not flag_model_change,
                                          d_value_before=d_value_before)
    return d_metrics


def form_value_warning(title: str, l_record: list, is_unphysical: Callable[[float], bool],
                       d_value_before: dict | None = None) -> str | None:
    """'<title>: <paths>.' for the refined parameters with an unphysical
    value; those that were so before the refinement (d_value_before:
    {path: value}) are named again: undo_refinement returns them to the
    same value, so the cause is elsewhere."""
    l_path = [record.path for record in l_record if is_unphysical(record.value)]
    if len(l_path) == 0:
        return None
    text = f"{title:}: {', '.join(l_path[:10]):}."
    d_value_before = d_value_before or {}
    l_before = [path for path in l_path if path in d_value_before and is_unphysical(d_value_before[path])]
    if len(l_before) > 0:
        text += (f" Already so before this refinement: {', '.join(l_before[:10]):} (undo_refinement does "
                 "not change them: the cause is elsewhere in the model or in the start values).")
    return text


SATELLITE_SCALE = (
    "The scale of {names} is refined on magnetic satellites only: the scale and the moments are "
    "fully correlated. Give it the scale of an experiment with nuclear reflections of the same "
    "crystal (the same mark, as 40.5()s) or fix it; without nuclear reflections the scale is not "
    "refined, it is changed by hand only when the moments are unphysical.")


def find_warnings(d_metrics: dict, cryspy_object, flag_compare: bool = True,
                  d_value_before: dict | None = None) -> list[str]:
    """Signs that the result is wrong or unphysical, as text for the
    assistant; it decides whether to undo the refinement. flag_compare:
    a worse chi_sq/n or R_F2 than in the previous calculation is a sign.
    d_value_before: {path: value} of the refined parameters before the
    refinement: an unphysical value that was so before is told apart."""
    l_warning = []
    chi_sq = d_metrics.get("chi_sq", None)
    if chi_sq is not None and not math.isfinite(chi_sq):
        l_warning.append("chi_sq is not a finite number: the refinement diverged.")
    s_previous = d_metrics.get("previous_label", PREVIOUS_CALCULATION)
    change = d_metrics.get("chi_sq_per_n_change", None) if flag_compare else None
    if change is not None and change > CHI_SQ_TOLERANCE:
        l_warning.append(f"chi_sq/n got worse by {100 * change:.2g} % since {s_previous:}.")
    for name, previous in (d_metrics.get("r_f2_previous", {}) if flag_compare else {}).items():
        change = calc_change(d_metrics["r_f2"][name], previous)
        if change is not None and change > CHI_SQ_TOLERANCE:
            l_warning.append(f"R_F2 of {name:} got worse by {100 * change:.2g} % since {s_previous:}.")
    l_satellite = find_scales_of_satellites_only(cryspy_object)
    if l_satellite:
        l_warning.append(SATELLITE_SCALE.format(names=", ".join(l_satellite)))
    # only the refined parameters: a fixed value is not a result of this refinement
    l_refined = [record for record in take_parameter_records(cryspy_object) if record.flag_refinement]
    l_check = [
        ("Negative isotropic thermal parameters (unphysical)",
         [record for record in l_refined if "iso_or_equiv" in record.attribute],
         lambda value: value < 0.),
        ("Occupancies outside [0, 1]",
         [record for record in l_refined if record.attribute == "occupancy"],
         lambda value: not 0. <= value <= OCCUPANCY_MAX),
        (f"kappa outside [{KAPPA_RANGE[0]:}, {KAPPA_RANGE[1]:}] (unphysical magnetic form factor)",
         [record for record in l_refined if record.attribute == "kappa"],
         lambda value: not KAPPA_RANGE[0] <= value <= KAPPA_RANGE[1]),
        ("Polarization or flipper efficiency outside [-1, 1]",
         [record for record in l_refined if record.attribute in ("polarization", "efficiency")],
         lambda value: abs(value) > 1.),
        # the diagonal of a susceptibility tensor of a paramagnet is positive in every basis
        ("Negative susceptibility (unphysical for a paramagnet)",
         [record for record in l_refined if record.attribute in ("chi_11", "chi_22", "chi_33")],
         lambda value: value < 0.)]
    for title, l_record, is_unphysical in l_check:
        warning = form_value_warning(title, l_record, is_unphysical, d_value_before)
        if warning is not None:
            l_warning.append(f"{warning:} {D_UNPHYSICAL_HINT[title]:}" if title in D_UNPHYSICAL_HINT else warning)
    max_correlation = d_metrics.get("max_correlation", None)
    if max_correlation is not None and max_correlation >= CORRELATION_WARNING:
        l_warning.append(f"Strong correlation of refined parameters (|r| = {max_correlation:.3f}).")
    if d_metrics.get("stopped", False):
        l_warning.append("The refinement was stopped before convergence.")
    return l_warning


def find_stuck_at_zero(l_value_before: list[tuple], cryspy_object) -> list[str]:
    """Refined parameters that were zero and stayed zero: their effect is
    quadratic around zero (extinction radius and mosaicity, magnetic
    moments, Fourier components), so the gradient is zero there and the
    minimizer cannot move them. l_value_before: (path, value) of the
    refined parameters before the refinement."""
    d_after = {record.path: record.value for record in take_parameter_records(cryspy_object)
               if record.flag_refinement}
    return [path for path, value in l_value_before
            if value == 0. and path in d_after and abs(d_after[path]) < 1e-12]


def format_change(change: float | None) -> str:
    if change is None:
        return ""
    if change < -CHI_SQ_TOLERANCE:
        s_verdict = "better"
    elif change > CHI_SQ_TOLERANCE:
        s_verdict = "worse"
    else:
        s_verdict = "unchanged"
    return f" ({100 * change:+.3g} %, {s_verdict:})"


# what an unphysical value may say: it is judged by the user or the assistant, not undone by itself
D_UNPHYSICAL_HINT = {
    "Negative susceptibility (unphysical for a paramagnet)":
        "The atom may carry no moment (an ion without a moment by the charge balance, as Ti4+): compare "
        "with a model without its susceptibility (save_model, remove_item of its row of "
        "atom_site_susceptibility, refine, compare chi_sq/n); keep the simpler model when it is not "
        "significantly worse.",
    "Negative isotropic thermal parameters (unphysical)":
        "With a good fit they may point to an absorption or an extinction not corrected (or to sigmas "
        "of the data): judge them before undoing.",
}
ONE_BY_ONE_HINT = ("chi_sq/n got better: instead of undoing it all, refine_one_by_one with the same pattern "
                   "(after undo_refinement) keeps the parameters that improve the fit significantly without "
                   "high correlations.")


def format_metrics(d_metrics: dict, flag_undo_hint: bool = True) -> str:
    """Comparison with the previous calculation (chi_sq/n, R_F2 of single
    crystals) and the warnings as text."""
    ls_out = []
    if "chi_sq_per_n_other_fit" in d_metrics and "chi_sq_per_n" in d_metrics:
        ls_out.append(
            f"chi_sq/n = {d_metrics['chi_sq_per_n']:.5g} ({d_metrics['fit']:}); the previous calculation "
            f"was a {d_metrics['other_fit']:} (chi_sq/n = {d_metrics['chi_sq_per_n_other_fit']:.5g}): the two "
            "are not comparable, the next steps are compared with this one.")
    if "chi_sq_per_n_previous" in d_metrics:
        ls_out.append(f"chi_sq/n since {d_metrics.get('previous_label', PREVIOUS_CALCULATION):}: "
                      f"{d_metrics['chi_sq_per_n_previous']:.5g} -> {d_metrics['chi_sq_per_n']:.5g}"
                      + format_change(d_metrics.get("chi_sq_per_n_change", None)))
    d_r_f2_previous = d_metrics.get("r_f2_previous", {})
    for name, r_f2 in d_metrics.get("r_f2", {}).items():
        if name in d_r_f2_previous:
            ls_out.append(f"R_F2 of {name:}: {d_r_f2_previous[name]:.4f} -> {r_f2:.4f}"
                          + format_change(calc_change(r_f2, d_r_f2_previous[name])))
        else:
            ls_out.append(f"R_F2 of {name:} = {r_f2:.4f}")
    for warning in d_metrics.get("warnings", []):
        ls_out.append(f"Warning: {warning:}")
    for note in d_metrics.get("notes", []):
        ls_out.append(f"Note: {note:}")
    if flag_undo_hint and len(d_metrics.get("warnings", [])) > 0:
        ls_out.append("undo_refinement returns the parameters before this refinement.")
        change = d_metrics.get("chi_sq_per_n_change", None)
        if d_metrics.get("n_refined", 0) > 1 and change is not None and change < 0.:
            # a better fit is not thrown away with the parameter that spoils it
            ls_out.append(ONE_BY_ONE_HINT)
    return "\n".join(ls_out)
