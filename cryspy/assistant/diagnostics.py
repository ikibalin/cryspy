"""Diagnosis of the misfit of the experiments of an object (tool diagnose_fit).

The numbers come from ``numerics.fit_diagnostics``; here the
measured and calculated data are taken from the data blocks after a
calculation: 1D powder (pd_proc), time of flight (tof_proc), single-crystal
intensities and flip ratios (diffrn_refln).
"""

import numpy

from cryspy.assistant import experiments
from cryspy.numerics.fit_diagnostics import (
    diagnose_flip_ratios,
    diagnose_powder_profile,
    diagnose_single_crystal,
)
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_sthovl_by_ttheta


def take_columns(loop, names) -> dict:
    """Columns of a loop as float arrays (missing ones are left out)."""
    out = {}
    for name in names:
        if loop.is_attribute(name):
            out[name] = numpy.array(
                [numpy.nan if value is None else value for value in getattr(loop, name)], dtype=float)
    return out


def take_included(loop) -> numpy.ndarray:
    if loop.is_attribute("excluded"):
        return ~numpy.array([bool(value) for value in loop.excluded], dtype=bool)
    return numpy.ones(len(loop.items), dtype=bool)


L_PROFILE_COLUMNS = ("ttheta", "ttheta_corrected", "time", "intensity", "intensity_sigma",
                     "intensity_plus", "intensity_plus_sigma", "intensity_minus",
                     "intensity_minus_sigma", "intensity_plus_net", "intensity_minus_net",
                     "intensity_bkg_calc")


def diagnose_profile(block) -> list[tuple]:
    """Signatures of a 1D powder or time-of-flight experiment (the sum of
    up and down intensities for polarized neutrons)."""
    flag_time = block.is_attribute("tof_proc")
    loop = block.tof_proc if flag_time else block.pd_proc
    columns = take_columns(loop, L_PROFILE_COLUMNS)
    if "intensity" in columns:
        y_obs, sigma = columns["intensity"], columns["intensity_sigma"]
    else:
        y_obs = columns["intensity_plus"] + columns["intensity_minus"]
        sigma = numpy.sqrt(numpy.square(columns["intensity_plus_sigma"])
                           + numpy.square(columns["intensity_minus_sigma"]))
    net = columns["intensity_plus_net"] + columns["intensity_minus_net"]
    y_calc = net + columns["intensity_bkg_calc"]
    flag = take_included(loop) & numpy.isfinite(y_obs) & numpy.isfinite(y_calc)
    if flag_time:
        x, sthovl = columns["time"], None
    else:
        x = columns["ttheta"]
        ttheta = columns.get("ttheta_corrected", x)
        sthovl = calc_sthovl_by_ttheta(numpy.radians(ttheta), float(block.setup.wavelength))
        sthovl = sthovl[flag]
    return diagnose_powder_profile(x[flag], y_obs[flag], sigma[flag], y_calc[flag], net[flag],
                                   sthovl=sthovl, flag_time=flag_time)


def take_sthovl(cryspy_object, block, index_hkl) -> numpy.ndarray:
    l_crystal = experiments.take_experiment_crystals(cryspy_object, block)
    if len(l_crystal) == 0:
        return numpy.zeros(index_hkl.shape[1])
    return numpy.asarray(l_crystal[0].cell.calc_sthovl(*index_hkl), dtype=float)


def diagnose_diffrn(cryspy_object, block, n_parameter: int) -> list[tuple]:
    """Signatures of single-crystal intensities or flip ratios."""
    loop = block.diffrn_refln
    flag = take_included(loop)
    index_hkl = numpy.array([loop.index_h, loop.index_k, loop.index_l], dtype=float)[:, flag]
    sthovl = take_sthovl(cryspy_object, block, index_hkl)
    if loop.is_attribute("fr"):
        columns = take_columns(loop, ("fr", "fr_sigma", "fr_calc"))
        return diagnose_flip_ratios(index_hkl, columns["fr"][flag], columns["fr_sigma"][flag],
                                    columns["fr_calc"][flag], sthovl, n_parameter)
    columns = take_columns(loop, ("intensity", "intensity_sigma", "intensity_calc"))
    from cryspy.assistant.experiments import take_experiment_crystals
    from cryspy.refinement.magnetic_irreps import take_centring_shift
    l_crystal = take_experiment_crystals(cryspy_object, block)
    centring_shift = take_centring_shift(l_crystal[0]) if len(l_crystal) == 1 else None
    return diagnose_single_crystal(index_hkl, columns["intensity"][flag],
                                   columns["intensity_sigma"][flag],
                                   columns["intensity_calc"][flag], sthovl, n_parameter,
                                   centring_shift=centring_shift)


def diagnose_widths_of_reflections(cryspy_object, block) -> list[str]:
    """SELECTIVE_WIDTH or ALL_BROAD lines of a 1D powder experiment (no layer scan)."""
    from cryspy.refinement.stacking_fault import (
        calc_peak_width_diagnosis,
        form_diagnosis_lines,
    )
    obj_dict = cryspy_object.get_dictionary()
    dict_pd = obj_dict.get(f"pd_{block.data_name.lower():}")
    if dict_pd is None:
        return []
    dict_crystals = [value for value in obj_dict.values() if isinstance(value, dict)
                     and str(value.get("type_name", "")).startswith("crystal")]
    ls_out = []
    for name in dict_pd["phase_name"]:
        try:
            result = calc_peak_width_diagnosis(
                dict_pd, dict_crystals, name.lower(), flag_scan_layers=False)
        except (KeyError, ValueError, IndexError):
            continue
        line = form_diagnosis_lines(result, name.lower(), flag_table=False)[0]
        if line.startswith(("SELECTIVE_WIDTH", "ALL_BROAD")):
            key, rest = line.split(" (", 1)
            phase, text = rest.split("): ", 1)
            ls_out.append(f"{key:}: phase {phase:}: {text:} The procedure diagnose_peak_widths "
                          "gives the table of the reflections and the layers.")
    return ls_out


NEXT_INDEX = ("no crystal describes the pattern: define the background from the measured pattern first "
              "(call_method adapt_background_points), find its cell from the peaks (index_powder_pattern), add "
              "the cell of the best figure of merit (add_indexed_phase) and describe the profile by profile "
              "matching (diagnose_fit with profile_matching true).")
NEXT_PROFILE = ("the profile first, without the structure: profile matching (recipe profile_matching; "
                "diagnose_fit with profile_matching true) for the zero shift, the cell, the background and "
                "the peak shape; no parameter of the intensities (atoms, B_iso, occupancy, texture, magnetic "
                "moments) before the profile is described.")
NEXT_PEAKS = ("the peaks the model does not explain: the satellites of a propagation vector or the "
              "reflections the space group forbids (find_propagation_vectors), an impurity phase "
              "(index_powder_pattern); when nothing explains them and no change of the model is proposed, "
              "exclude them (method exclude_unexplained_peaks) and describe the profile by profile "
              "matching to the end.")
NEXT_RIETVELD = ("the profile is described: the Rietveld refinement with the background, the zero shift, the "
                 "cell and the peak shape fixed, of the parameters of the intensities: the scale, the atomic "
                 "positions, then B_iso; texture and occupancy only when they really improve the fit.")


def form_profile_steps(l_key) -> str:
    """What the profile matching refines for the findings."""
    ls_step = []
    if "SHIFT" in l_key:
        ls_step.append("the zero shift (offset_ttheta) or the cell (as SHIFT says)")
    if "BACKGROUND" in l_key:
        ls_step.append("the background points: adapt them to the calculated pattern first (call_method "
                       "adapt_background_points: places them between the peaks and fits their intensities), then "
                       "refine their intensities")
    if "WIDTH" in l_key:
        ls_step.append("the peak width: the resolution of the instrument (W, then U and V) unless it is known "
                       "from a standard (ask the person); when it is known, the broadening of the phase "
                       "(phase igsize: size; phase x, y: strain) only")
    return "; ".join(ls_step)


def form_magnetic_note(cryspy_object, block) -> str:
    """Magnetic parameters only for the potentially magnetic atoms; the
    susceptibility first for polarized data."""
    from cryspy.cif.functions.magnetic_ions import guess_magnetic_atoms
    l_magnetic = sorted({label for crystal in experiments.take_experiment_crystals(cryspy_object, block)
                         for label in guess_magnetic_atoms(crystal)})
    if not l_magnetic:
        return " No atom of the crystal is potentially magnetic: no magnetic parameter is refined."
    s_polarized = (" For polarized data describe the difference first by the susceptibility of these atoms, "
                   "then think of an ordered magnetic structure."
                   if "polarized" in experiments.take_experiment_kinds(cryspy_object, block) else
                   " When the nuclear model does not describe some peaks, think of a magnetic phase "
                   "(find_propagation_vectors).")
    return f" Magnetic parameters only for the potentially magnetic atoms {', '.join(l_magnetic)}.{s_polarized}"


def advise_powder_step(cryspy_object, block, l_sign: list, flag_matching: bool) -> str:
    """NEXT: the next step of the route of a powder refinement (help page
    powder_strategy) by the findings of a 1D powder pattern."""
    l_key = {key for key, _ in l_sign}
    s_profile = form_profile_steps(l_key)
    if s_profile and not flag_matching:
        return f"NEXT: {NEXT_PROFILE} Here: {s_profile}."
    if s_profile:
        # the peaks the model does not explain also lift the background around them
        s_peaks = f" Then {NEXT_PEAKS}" if "UNEXPLAINED_PEAK" in l_key else ""
        return f"NEXT: refine in the profile matching {s_profile}.{s_peaks}"
    if "UNEXPLAINED_PEAK" in l_key:
        return f"NEXT: {NEXT_PEAKS}"
    if flag_matching:
        return f"NEXT: {NEXT_RIETVELD}{form_magnetic_note(cryspy_object, block)}"
    if l_key & {"SCALE", "INTENSITY_TREND", "INTENSITY_SCATTER"}:
        return ("NEXT: the parameters of the intensities with the profile fixed (scale, atomic positions, "
                "B_iso; texture and occupancy only when they really improve the fit)."
                + form_magnetic_note(cryspy_object, block))
    return "NEXT: nothing systematic is left; compare chi_sq/n with the quality of the data."


def diagnose_object(cryspy_object, experiment: str = "", flag_matching: bool = False) -> str:
    """Text of the signatures of every experiment (or of the one named);
    flag_matching: the calculation was a profile matching (free
    intensities), so the findings are of the profile alone."""
    n_parameter = len(cryspy_object.get_variable_names())
    ls_out = []
    for block in experiments.take_experiments(cryspy_object):
        name = block.get_name()
        if experiment and experiment not in (name, block.data_name):
            continue
        flag_pd = type(block).__name__ == "Pd"
        s_missing = experiments.describe_phases_without_crystal(cryspy_object, block)
        if s_missing:
            ls_out += [f"{name:}:", f"- {s_missing:}"]
            continue
        if flag_pd and not experiments.take_experiment_crystals(cryspy_object, block):
            ls_out += [f"{name:}:", f"- NEXT: {NEXT_INDEX}"]
            continue
        # a profile matching fits free intensities: its peaks need no scattering atom
        if not flag_matching and name in experiments.take_experiments_without_peaks(cryspy_object):
            ls_out += [f"{name:}:", f"- NO_CALCULATED_PEAKS: {experiments.NO_PEAKS_TEXT}"]
            continue
        try:
            if block.is_attribute("pd_proc") or block.is_attribute("tof_proc"):
                l_sign = diagnose_profile(block)
            elif block.is_attribute("diffrn_refln"):
                l_sign = diagnose_diffrn(cryspy_object, block, n_parameter)
            else:
                ls_out.append(f"{name:}: no diagnosis for this kind of experiment.")
                continue
        except (AttributeError, KeyError, TypeError, ValueError) as error:
            ls_out.append(f"{name:}: no diagnosis ({error:}).")
            continue
        ls_out.append(f"{name:}:")
        ls_out.extend(f"- {key:}: {text:}" for key, text in l_sign)
        if block.is_attribute("pd_proc") and flag_pd:
            ls_out.extend(f"- {line:}" for line in diagnose_widths_of_reflections(
                cryspy_object, block))
            ls_out.append(f"- {advise_powder_step(cryspy_object, block, l_sign, flag_matching)}")
    if not ls_out:
        return f"Error: no experiment '{experiment:}' in the object."
    return "\n".join(ls_out)
