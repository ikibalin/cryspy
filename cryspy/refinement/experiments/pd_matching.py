"""Profile matching of a powder pattern (pd, tof, pd2d).

The procedure rhochi_profile_matching sets ``matching_mode`` in the
dictionary of every powder experiment ("refine_intensities" or
"fixed_intensities", with ``matching_peaks`` from pd_peak, tof_peak or
pd2d_peak). In the
matching mode the integrated intensities of the reflections are not
calculated from the crystal structure: the pattern is the sum of the peaks of
all reflections of every phase with free integrated intensities

    y(2θ) = bkg(2θ) + Σ_hkl I_hkl P(2θ - 2θ_hkl) L(2θ) / L(2θ_hkl),

where P is the pseudo-Voigt profile of the phase, L the Lorentz factor and
I_hkl the integrated intensity written to the loop pd_peak (the same value
as ``intensity_plus + intensity_minus`` of a Rietveld calculation, so a
pattern calculated from pd_peak is the Rietveld pattern). In time of flight
P is the peak shape of the experiment times the incident spectrum, in a 2D
pattern the profile at every point of the grid (gamma, nu) times the
Lorentz factor; there I_hkl is the same at all the azimuths (no texture, no
dependence on the angle to the field).

- ``refine_intensities``: for the current peak positions and shapes the
  model is linear in I_hkl, so the intensities minimizing chi_sq with
  I_hkl >= 0 are found by the non-negative linear least squares (Pawley fit
  with the positivity constraint; Lawson & Hanson NNLS, scipy.optimize.nnls)
  at every calculation. The cell, the zero shift, the resolution and the
  other parameters of the peak positions and shapes are refined with the
  optimal intensities (variable projection). Polarized data: the intensities
  I+ and I- (up and down) are fitted to the sum and the difference of the
  pattern, each >= 0.
- ``fixed_intensities``: I_hkl are taken from pd_peak and kept fixed.

Reflections at the same position in one phase (2θ equal within 1e-9 rad)
cannot be separated: they get one intensity, shared in proportion to their
multiplicity (Le Bail equipartition). Reflections without measured points
get zero intensity.
"""
from dataclasses import dataclass

import numpy
import scipy.optimize

from cryspy.numerics.crystallography.unit_cell import calc_sthovl_by_unit_cell_parameters
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_lorentz_factor,
    calc_ttheta_by_sthovl,
)
from cryspy.refinement.stages.profile import calc_cw_profile, calc_ttheta_shift

na = numpy.newaxis

MATCHING_MODES = ("off", "refine_intensities", "fixed_intensities")


@dataclass
class MatchingPhase:
    """Peaks of one phase in the matching mode.

    Attributes
    ----------
    column : numpy.ndarray
        Peaks of unit integrated intensity at the points, shape (n_point, n_hkl).
    multiplicity : numpy.ndarray
        Multiplicities of the reflections, shape (n_hkl,).
    position_hkl : numpy.ndarray
        Positions of the reflections, shape (n_hkl,): 2θ without the offsets
        (radians) or time of flight (microseconds); equal positions of one
        phase cannot be separated.
    dict_in_out_phase : dict
        Output dictionary of the phase (pd_peak is written from it).
    iint_plus, iint_minus : numpy.ndarray or None
        Integrated intensities up and down, shape (n_hkl,): fixed ones from
        pd_peak or fitted by fit_matching_intensities.
    """
    column: numpy.ndarray
    multiplicity: numpy.ndarray
    position_hkl: numpy.ndarray
    dict_in_out_phase: dict
    iint_plus: numpy.ndarray = None
    iint_minus: numpy.ndarray = None


def take_matching_mode(dict_pd: dict) -> str:
    """Matching mode of the experiment ("off" when not given)."""
    matching_mode = dict_pd.get("matching_mode", "off")
    if matching_mode not in MATCHING_MODES:
        raise ValueError(
            f"Unknown matching mode '{matching_mode:}': use one of "
            f"{', '.join(MATCHING_MODES):}.")
    return matching_mode


def take_fixed_peaks(dict_pd: dict, p_name: str) -> dict:
    """Reflections and fixed intensities of a phase from the loop pd_peak."""
    dict_peaks = dict_pd.get("matching_peaks", {}).get(p_name)
    if dict_peaks is None:
        raise ValueError(
            f"Profile matching with fixed intensities: the experiment '{dict_pd['name']:}' "
            f"has no loop of peaks (pd_peak, tof_peak, pd2d_peak) with intensities for the phase '{p_name:}'. "
            "Run a calculation or the profile matching with free intensities first: "
            "it writes the loop.")
    return dict_peaks


def take_matching_reflections(matching_mode: str, dict_exp: dict, dict_in_out_phase: dict, p_name: str,
                              index_hkl, multiplicity_hkl) -> tuple:
    """Reflections of a phase in the matching mode and their fixed intensities.

    The dictionary of the phase is cleared: it keeps only the matching
    results (no structure factors of an earlier Rietveld calculation).

    Returns
    -------
    tuple
        index_hkl (3, n_hkl), multiplicity_hkl (n_hkl,) and the integrated
        intensities up and down (n_hkl,) of the loop of peaks for
        "fixed_intensities", None for "refine_intensities".
    """
    dict_in_out_phase.clear()
    if matching_mode != "fixed_intensities":
        return index_hkl, multiplicity_hkl, None, None
    dict_peaks = take_fixed_peaks(dict_exp, p_name)
    return (dict_peaks["index_hkl"], dict_peaks["multiplicity"], dict_peaks["intensity_plus"],
            dict_peaks["intensity_minus"])


def calc_matching_phase(  # noqa: PLR0913
        matching_mode: str, dict_pd: dict, dict_in_out_phase: dict, p_name: str,
        index_hkl: numpy.ndarray, multiplicity_hkl: numpy.ndarray,
        unit_cell_parameters: numpy.ndarray, wavelength: float,
        ttheta_zs: numpy.ndarray, lorentz_factor: numpy.ndarray,
        profile: dict, k: float, cthm: float) -> MatchingPhase:
    """Peaks of one phase in the matching mode.

    Parameters
    ----------
    index_hkl, multiplicity_hkl : numpy.ndarray
        Reflections of the phase, shapes (3, n_hkl) and (n_hkl,); ignored for
        "fixed_intensities", where the reflections of pd_peak are used.
    unit_cell_parameters : numpy.ndarray
        a, b, c (Å), alpha, beta, gamma (radians), shape (6,).
    wavelength : float
        Wavelength (Å).
    ttheta_zs : numpy.ndarray
        2θ of the points corrected for the offsets (radians), shape (n_point,).
    lorentz_factor : numpy.ndarray
        Lorentz factor at ttheta_zs, shape (n_point,).
    profile : dict
        Parameters of the profile of the phase (take_cw_profile).

    Returns
    -------
    MatchingPhase
        Peaks of the phase; the intensities are set for "fixed_intensities".
    """
    index_hkl, multiplicity_hkl, iint_plus, iint_minus = take_matching_reflections(
        matching_mode, dict_pd, dict_in_out_phase, p_name, index_hkl, multiplicity_hkl)

    sthovl_hkl = calc_sthovl_by_unit_cell_parameters(index_hkl, unit_cell_parameters)[0]
    ttheta_hkl = calc_ttheta_by_sthovl(sthovl_hkl, wavelength)
    profile_pv = calc_cw_profile(profile, ttheta_zs, ttheta_hkl)
    lf_hkl = calc_lorentz_factor(ttheta_hkl, k=k, cthm=cthm, flag_ttheta=None)[0]
    # 2θ beyond the reflection limit (sinθ/λ > 1/λ) has no peak
    flag_reached = sthovl_hkl * wavelength < 1.
    column = numpy.where(
        flag_reached[na, :],
        lorentz_factor[:, na] * profile_pv / numpy.where(flag_reached, lf_hkl, 1.)[na, :],
        0.)

    dict_in_out_phase["index_hkl"] = index_hkl
    dict_in_out_phase["multiplicity_hkl"] = multiplicity_hkl
    dict_in_out_phase["ttheta_hkl"] = ttheta_hkl + calc_ttheta_shift(dict_pd, ttheta_hkl)
    dict_in_out_phase["profile_pv"] = profile_pv
    return MatchingPhase(
        column=column, multiplicity=multiplicity_hkl, position_hkl=ttheta_hkl,
        dict_in_out_phase=dict_in_out_phase, iint_plus=iint_plus, iint_minus=iint_minus)


def group_equal_positions(l_phase: list[MatchingPhase]):
    """Columns of the reflections that cannot be separated merged.

    Returns the merged columns (n_point, n_group), the group of every
    reflection (concatenated over the phases) and the share of the group
    intensity of every reflection (in proportion to its multiplicity).
    """
    l_key = []
    for i_phase, phase in enumerate(l_phase):
        position_hkl = numpy.round(phase.position_hkl / 1e-9)
        l_key.append(numpy.stack([numpy.full(position_hkl.shape, i_phase), position_hkl], axis=1))
    key = numpy.concatenate(l_key, axis=0)
    column = numpy.concatenate([phase.column for phase in l_phase], axis=1)
    multiplicity = numpy.concatenate(
        [numpy.asarray(phase.multiplicity, dtype=float) for phase in l_phase])
    multiplicity = numpy.where(multiplicity > 0, multiplicity, 1.)
    if key.shape[0] == 0:
        return column, numpy.zeros((0,), dtype=int), multiplicity
    key_unique, index_first, index_group = numpy.unique(
        key, axis=0, return_index=True, return_inverse=True)
    index_group = numpy.ravel(index_group)
    multiplicity_group = numpy.bincount(index_group, weights=multiplicity,
                                        minlength=key_unique.shape[0])
    share = multiplicity / multiplicity_group[index_group]
    return column[:, index_first], index_group, share


def solve_nonnegative(a: numpy.ndarray, b: numpy.ndarray) -> numpy.ndarray:
    """x >= 0 minimizing |a x - b|^2 (columns of a without data get 0)."""
    x = numpy.zeros((a.shape[1],), dtype=float)
    norm = numpy.sqrt(numpy.square(a).sum(axis=0))
    if norm.size == 0 or a.shape[0] == 0:
        return x
    active = norm > 1e-12 * norm.max()
    if not numpy.any(active):
        return x
    # columns scaled to the unit norm: the bounded solver converges on
    # intensities differing by orders of magnitude
    a_active = a[:, active] / norm[na, active]
    x_active = scipy.optimize.nnls(a_active, b)[0]
    # the intensities of the passive set solved exactly: the iterations of
    # NNLS stop at a tolerance, which would make chi_sq noisy for the
    # numerical derivatives of the refined parameters
    passive = x_active > 0.
    if numpy.any(passive):
        x_passive = numpy.linalg.lstsq(a_active[:, passive], b, rcond=None)[0]
        if numpy.all(x_passive >= 0.):
            x_active[passive] = x_passive
    x[active] = x_active / norm[active]
    return x


def fit_matching_intensities(
        l_phase: list[MatchingPhase], signal_sum: numpy.ndarray, sigma_sum: numpy.ndarray,
        in_points: numpy.ndarray, signal_diff: numpy.ndarray = None,
        sigma_diff: numpy.ndarray = None):
    """Integrated intensities >= 0 of the reflections of all phases.

    Parameters
    ----------
    l_phase : list of MatchingPhase
        Peaks of every phase (calc_matching_phase).
    signal_sum, sigma_sum : numpy.ndarray
        Measured (up + down) intensity minus the background and its sigma,
        shape (n_point,); None when the sum is not fitted (polarized data
        with chi2 sum False).
    in_points : numpy.ndarray
        Points of the sum taken into account (not excluded), shape (n_point,).
    signal_diff, sigma_diff : numpy.ndarray, optional
        Measured up - down intensity and its sigma for polarized data
        (chi2 diff True); then I+ and I- are fitted separately.

    Sets iint_plus, iint_minus (n_hkl,) of every phase of l_phase.
    """
    column, index_group, share = group_equal_positions(l_phase)
    l_a, l_b = [], []
    n_group = column.shape[1]
    flag_diff = signal_diff is not None
    if signal_sum is not None:
        rows = in_points & (sigma_sum > 0) & numpy.isfinite(signal_sum)
        a_sum = column[rows] / sigma_sum[rows, na]
        l_a.append(numpy.concatenate([a_sum, a_sum], axis=1) if flag_diff else a_sum)
        l_b.append(signal_sum[rows] / sigma_sum[rows])
    elif not flag_diff:
        raise ValueError("Profile matching: nothing to fit (chi2 sum and diff are False).")
    if flag_diff:
        if signal_sum is None:
            raise ValueError(
                "Profile matching needs the sum of the polarized "
                "pattern (chi2 sum True): the difference alone does not define "
                "the intensities.")
        rows = in_points & (sigma_diff > 0) & numpy.isfinite(signal_diff)
        a_diff = column[rows] / sigma_diff[rows, na]
        l_a.append(numpy.concatenate([a_diff, -a_diff], axis=1))
        l_b.append(signal_diff[rows] / sigma_diff[rows])
    x = solve_nonnegative(numpy.concatenate(l_a, axis=0), numpy.concatenate(l_b, axis=0))
    if flag_diff:
        iint_plus = x[:n_group][index_group] * share
        iint_minus = x[n_group:][index_group] * share
    else:
        # unpolarized (or the sum only): up and down are equal halves
        iint_plus = 0.5 * x[index_group] * share
        iint_minus = iint_plus
    i_start = 0
    for phase in l_phase:
        n_hkl = phase.column.shape[1]
        phase.iint_plus = iint_plus[i_start:i_start + n_hkl]
        phase.iint_minus = iint_minus[i_start:i_start + n_hkl]
        i_start += n_hkl


def calc_matching_signal(phase: MatchingPhase):
    """Up and down signals of a phase from its intensities; the intensities
    are written to dict_in_out_phase as in a Rietveld calculation (pd_peak)."""
    column = phase.column
    signal_plus = column @ phase.iint_plus
    signal_minus = column @ phase.iint_minus
    dict_in_out_phase = phase.dict_in_out_phase
    dict_in_out_phase["iint_plus_with_factors"] = phase.iint_plus
    dict_in_out_phase["iint_minus_with_factors"] = phase.iint_minus
    dict_in_out_phase["signal_plus"] = signal_plus
    dict_in_out_phase["signal_minus"] = signal_minus
    return signal_plus, signal_minus


def sum_matching_signals(matching_mode: str, l_phase: list[MatchingPhase], measured: dict,
                         signal_background, excluded_points) -> tuple:
    """Signals up and down of the phases in the matching mode, with their intensities fitted for "refine_intensities".

    Parameters
    ----------
    matching_mode : str
        "refine_intensities" or "fixed_intensities".
    l_phase : list of MatchingPhase
        Peaks of every phase; the columns have the points of the pattern
        flattened (n_point, n_hkl).
    measured : dict
        take_measured_signal of the experiment.
    signal_background : numpy.ndarray
        Background at the points, the shape of the pattern.
    excluded_points : numpy.ndarray
        Points left out, the shape of the pattern.

    Returns
    -------
    tuple
        Signals up and down summed over the phases, the shape of the pattern.
    """
    shape = numpy.shape(signal_background)
    in_points = numpy.logical_not(numpy.asarray(excluded_points, dtype=bool)).ravel()
    if matching_mode == "refine_intensities":
        signal_net_sum, sigma_sum, signal_diff, sigma_diff = None, None, None, None
        if measured["flag_chi_sq_sum"]:
            signal_net_sum = (numpy.asarray(measured["signal_exp"]) - signal_background).ravel()
            sigma_sum = numpy.asarray(measured["signal_sigma"]).ravel()
        if measured["flag_chi_sq_difference"]:
            signal_exp_plus, signal_exp_minus = measured["signal_exp_plus"], measured["signal_exp_minus"]
            signal_diff = (signal_exp_plus[0] - signal_exp_minus[0]).ravel()
            sigma_diff = numpy.sqrt(numpy.square(signal_exp_plus[1]) + numpy.square(signal_exp_minus[1])).ravel()
        fit_matching_intensities(l_phase, signal_net_sum, sigma_sum, in_points,
                                 signal_diff=signal_diff, sigma_diff=sigma_diff)
    total_signal_plus = numpy.zeros(int(numpy.prod(shape)), dtype=float)
    total_signal_minus = numpy.zeros(int(numpy.prod(shape)), dtype=float)
    for phase in l_phase:
        signal_plus, signal_minus = calc_matching_signal(phase)
        phase.dict_in_out_phase["signal_plus"] = signal_plus.reshape(shape)
        phase.dict_in_out_phase["signal_minus"] = signal_minus.reshape(shape)
        total_signal_plus += signal_plus
        total_signal_minus += signal_minus
    return total_signal_plus.reshape(shape), total_signal_minus.reshape(shape)
