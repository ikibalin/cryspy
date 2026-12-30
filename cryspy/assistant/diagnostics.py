"""Diagnosis of the misfit of the experiments of an object (tool diagnose_fit).

The numbers come from ``numerics.fit_diagnostics``; here the
measured and calculated data are taken from the data blocks after a
calculation: 1D powder (pd_proc), time of flight (tof_proc), single-crystal
intensities and flip ratios (diffrn_refln).
"""

import re

import numpy

from cryspy.assistant import experiments
from cryspy.assistant.history import take_history
from cryspy.numerics.fit_diagnostics import (
    calc_chi_sq_decrease,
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


def take_profile_arrays(block) -> tuple:
    """(columns, y_obs, sigma, y_calc, net, flag) of the calculated profile
    of a 1D powder or time-of-flight experiment (the sum of up and down
    intensities for polarized neutrons; flag: the points included)."""
    loop = block.tof_proc if block.is_attribute("tof_proc") else block.pd_proc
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
    return columns, y_obs, sigma, y_calc, net, flag


def diagnose_profile(block) -> list[tuple]:
    """Signatures of a 1D powder or time-of-flight experiment (the sum of
    up and down intensities for polarized neutrons)."""
    flag_time = block.is_attribute("tof_proc")
    columns, y_obs, sigma, y_calc, net, flag = take_profile_arrays(block)
    if flag_time:
        x, sthovl = columns["time"], None
    else:
        x = columns["ttheta"]
        ttheta = columns.get("ttheta_corrected", x)
        sthovl = calc_sthovl_by_ttheta(numpy.radians(ttheta), float(block.setup.wavelength))
        sthovl = sthovl[flag]
    l_sign = diagnose_powder_profile(x[flag], y_obs[flag], sigma[flag], y_calc[flag], net[flag],
                                     sthovl=sthovl, flag_time=flag_time)
    if "intensity" not in columns:  # polarized: a small model compared it with chi_sq/n of the refinement
        l_sign = [(key, text.replace("chi_sq/n = ", "chi_sq/n of the sum up + down = ", 1) + SUM_ONLY
                   if key == "FIT" else text) for key, text in l_sign]
    return l_sign


SUM_ONLY = (" (the calculation and the refinement add the difference up - down to chi_sq, so their chi_sq/n "
            "differs; compare a diagnosis with a diagnosis)")


ASYMMETRY_STEP = 0.01  # step of the asymmetry parameters for their derivatives
MIN_ASYMMETRY_SHARE = 0.02  # ASYMMETRY when refining it lowers chi_sq by more than this share


def diagnose_asymmetry(block, calculate) -> list[tuple]:
    """ASYMMETRY of a 1D powder pattern: refining its asymmetry parameters
    not refined yet (pd_instr_reflex_asymmetry p1-p4) would lower chi_sq by
    more than MIN_ASYMMETRY_SHARE (calc_chi_sq_decrease, derivatives by
    a step of ASYMMETRY_STEP). calculate() recalculates the object as for
    the diagnosis (one calculation per parameter and one to restore it)."""
    if not block.is_attribute("pd_instr_reflex_asymmetry") or not block.is_attribute("pd_proc"):
        return []
    item = block.pd_instr_reflex_asymmetry
    l_name = [name for name in item.ATTR_REF if not getattr(item, f"{name}_refinement", False)]
    if not l_name:
        return []
    _, y_obs, sigma, y_calc, _, flag = take_profile_arrays(block)
    l_derivative = []
    try:
        for name in l_name:
            value = float(getattr(item, name))
            setattr(item, name, value + ASYMMETRY_STEP)
            try:
                calculate()
                l_derivative.append((take_profile_arrays(block)[3] - y_calc) / ASYMMETRY_STEP)
            finally:
                setattr(item, name, value)
    finally:
        calculate()
    residual = y_obs - y_calc
    chi_sq = float(numpy.sum(numpy.square(residual[flag] / sigma[flag])))
    decrease, _ = calc_chi_sq_decrease(residual[flag], sigma[flag], numpy.array(l_derivative)[:, flag])
    if chi_sq <= 0. or decrease < MIN_ASYMMETRY_SHARE * chi_sq:
        return []
    return [("ASYMMETRY", f"the observed peaks are more asymmetric than the calculated ones: refining the peak "
             f"asymmetry ({', '.join(l_name)} of pd_instr_reflex_asymmetry; p1, p2 act on the peaks below 90°, "
             f"p3, p4 above) would lower chi_sq by about {100. * decrease / chi_sq:.0f} %. Its origin decides "
             "how to describe it: the axial divergence of the instrument makes all the peaks asymmetric, most at "
             "low angles and the other way above 90° (p1-p4); stacking faults make only the reflections of some "
             "hkl asymmetric and broad, at any angle (SELECTIVE_WIDTH; procedure diagnose_peak_widths, then "
             "add_stacking_fault).")]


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
              "(index_powder_pattern), and for the much wider ones stacking faults (procedure "
              "diagnose_peak_widths, then add_stacking_fault); when nothing explains them and no change of "
              "the model is proposed, exclude them (method exclude_unexplained_peaks) and describe the profile "
              "by profile matching to the end.")
NEXT_STRUCTURE = ("the profile is described and its parameters are kept (in Rock and Roll: in the report); the "
                  "intensities need the structure now: the atoms of the crystal, from the person, from a known "
                  "structure of the compound (add_crystal_from_cod with its formula) or from a structure solution, "
                  "then the Rietveld refinement with the profile fixed.")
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
    if "ASYMMETRY" in l_key and "SELECTIVE_WIDTH" in l_key:
        ls_step.append("the asymmetric and broad reflections of some hkl: stacking faults first (procedure "
                       "diagnose_peak_widths, then add_stacking_fault), the instrumental asymmetry "
                       "(pd_instr_reflex_asymmetry p1-p4) only for what is left")
    elif "ASYMMETRY" in l_key:
        ls_step.append("the peak asymmetry after the zero shift and the peak width: the instrumental one "
                       "(pd_instr_reflex_asymmetry p1, p2; p3, p4 for peaks above 90°) when all the peaks are "
                       "asymmetric, stacking faults (diagnose_peak_widths) when only reflections of some hkl are")
    if "WIDTH" in l_key:
        ls_step.append("the peak width: the resolution of the instrument (W, then U and V) unless it is known "
                       "from a standard (ask the person); when it is known, the broadening of the phase "
                       "(phase igsize: size; phase x, y: strain) only")
    return "; ".join(ls_step)


SUSCEPTIBILITY_FIRST = (
    " The magnetic atoms {atoms} have no susceptibility yet: give it first (tool check_polarized_powder_model, "
    "recipe refine_polarized_powder). In a field their induced moments add a magnetic intensity that falls "
    "with the magnetic form factor: a nuclear model shows it as SCALE and INTENSITY_TREND (I_obs/I_calc "
    "falls), which displacement parameters must not take up.")


def is_susceptibility_missing(cryspy_object, block) -> bool:
    """A polarized experiment whose crystals have no susceptibility of
    their atoms (atom_site_susceptibility)."""
    return ("polarized" in experiments.take_experiment_kinds(cryspy_object, block)
            and not any(crystal.is_attribute("atom_site_susceptibility")
                        for crystal in experiments.take_experiment_crystals(cryspy_object, block)))


def form_magnetic_note(cryspy_object, block) -> str:
    """Magnetic parameters only for the potentially magnetic atoms; the
    susceptibility first for polarized data."""
    from cryspy.cif.functions.magnetic_ions import guess_magnetic_atoms
    l_magnetic = sorted({label for crystal in experiments.take_experiment_crystals(cryspy_object, block)
                         for label in guess_magnetic_atoms(crystal)})
    if not l_magnetic:
        return " No atom of the crystal is potentially magnetic: no magnetic parameter is refined."
    if is_susceptibility_missing(cryspy_object, block):
        return SUSCEPTIBILITY_FIRST.format(atoms=", ".join(l_magnetic))
    s_polarized = (" For polarized data describe the difference first by the susceptibility of these atoms, "
                   "then think of an ordered magnetic structure."
                   if "polarized" in experiments.take_experiment_kinds(cryspy_object, block) else
                   " When the nuclear model does not describe some peaks, think of a magnetic phase "
                   "(find_propagation_vectors).")
    return f" Magnetic parameters only for the potentially magnetic atoms {', '.join(l_magnetic)}.{s_polarized}"


BACKGROUND_PULLED = (
    "The background points were refined in this fit and are still off between the peaks: the misfit of the "
    "peaks pulls them (least squares lift the background under badly described peaks), so placing them "
    "again does not help; it is done after the peak shape is described.")


def is_background_refined(block) -> bool:
    """The intensities of all the background points of a 1D powder pattern
    are marked for refinement (they were fitted with the last fit)."""
    if not block.is_attribute("pd_background"):
        return False
    l_flag = [bool(getattr(item, "intensity_refinement", False)) for item in block.pd_background.items]
    return len(l_flag) > 0 and all(l_flag)


def advise_powder_step(cryspy_object, block, l_sign: list, flag_matching: bool,
                       flag_no_atoms: bool = False) -> str:
    """NEXT: the next step of the route of a powder refinement (help page
    powder_strategy) by the findings of a 1D powder pattern; flag_no_atoms:
    its crystals have no atoms yet. A BACKGROUND of a profile matching
    whose background points were refined is not advised again
    (BACKGROUND_PULLED): an assistant placed them again and again."""
    l_key = {key for key, _ in l_sign}
    s_pulled = ""
    if flag_matching and "BACKGROUND" in l_key and is_background_refined(block):
        l_key.discard("BACKGROUND")
        s_pulled = f"{BACKGROUND_PULLED:} "
    return f"NEXT: {s_pulled:}{form_powder_step(cryspy_object, block, l_key, flag_matching, flag_no_atoms):}"


PROFILE_MATCHED = (
    "The profile was described by a profile matching: the background and the widths found now "
    "follow the systematic misfit of the intensities (SCALE, INTENSITY_TREND: least squares lift the "
    "background under too weak peaks), so the intensities come first. ")


def is_profile_matched(cryspy_object) -> bool:
    """A profile matching was done since the object was opened (pd_peak of
    a file may be of an old profile: a small model skipped the profile
    matching of a file with it)."""
    return take_history(cryspy_object).flag_profile_matched


def form_powder_step(cryspy_object, block, l_key: set, flag_matching: bool, flag_no_atoms: bool) -> str:
    """The next step of advise_powder_step by the keys of the findings. A
    model whose profile was matched before and whose intensities are off
    goes on with the intensities (PROFILE_MATCHED), not back to the
    profile: a small model went back and forth."""
    s_profile = form_profile_steps(l_key)
    flag_intensity = bool(l_key & set(L_INTENSITY_KEYS))
    # a systematic error of the intensities (not a scatter of some peaks) lifts the background
    flag_systematic = bool(l_key & {"SCALE", "INTENSITY_TREND"})
    if s_profile and not flag_matching and flag_systematic and not flag_no_atoms and is_profile_matched(cryspy_object):
        s_intensity = form_intensity_step(cryspy_object, block)
        s_peaks = f" Then {NEXT_PEAKS}" if "UNEXPLAINED_PEAK" in l_key else ""
        return PROFILE_MATCHED + s_intensity[:1].upper() + s_intensity[1:] + s_peaks
    if s_profile and not flag_matching:
        return f"{NEXT_PROFILE} Here: {s_profile}."
    if s_profile:
        # the peaks the model does not explain also lift the background around them
        s_peaks = f" Then {NEXT_PEAKS}" if "UNEXPLAINED_PEAK" in l_key else ""
        return f"refine in the profile matching {s_profile}.{s_peaks}"
    if "UNEXPLAINED_PEAK" in l_key:
        return NEXT_PEAKS
    if flag_no_atoms:
        return NEXT_STRUCTURE
    if flag_matching:
        return f"{NEXT_RIETVELD}{form_magnetic_note(cryspy_object, block)}"
    if flag_intensity:
        return form_intensity_step(cryspy_object, block)
    return "nothing systematic is left; compare chi_sq/n with the quality of the data."


def form_intensity_step(cryspy_object, block) -> str:
    """The parameters of the intensities; the susceptibility before them
    for a polarized experiment without it."""
    s_magnetic = form_magnetic_note(cryspy_object, block)
    s_intensity = ("the parameters of the intensities with the profile fixed (scale, atomic positions, "
                   "B_iso; texture and occupancy only when they really improve the fit).")
    if is_susceptibility_missing(cryspy_object, block) and "susceptibility yet" in s_magnetic:
        return f"{s_magnetic.strip():} Then {s_intensity:}"
    return s_intensity + s_magnetic


# what a profile matching fits: these findings of its free intensities say nothing
L_INTENSITY_KEYS = ("SCALE", "INTENSITY_TREND", "INTENSITY_SCATTER")


def take_signatures(cryspy_object, block, n_parameter: int) -> list[tuple] | str:
    """Signatures of the calculated data of an experiment, or why there
    is no diagnosis."""
    try:
        if block.is_attribute("pd_proc") or block.is_attribute("tof_proc"):
            return diagnose_profile(block)
        if block.is_attribute("diffrn_refln"):
            return diagnose_diffrn(cryspy_object, block, n_parameter)
    except (AttributeError, KeyError, TypeError, ValueError) as error:
        return f"no diagnosis ({error:})."
    return "no diagnosis for this kind of experiment."


def take_fit_chi_sq_per_n(l_sign: list[tuple]) -> float:
    """chi_sq/n of the FIT finding (0 without it)."""
    for key, text in l_sign:
        match = re.search(r"chi_sq/n = ([0-9]+(?:\.[0-9]+)?(?:e[-+]?[0-9]+)?)", text) if key == "FIT" else None
        if match:
            return float(match.group(1))
    return 0.


def diagnose_object(cryspy_object, experiment: str = "", flag_matching: bool = False,
                    calculate=None) -> str:
    """Text of the signatures of every experiment (or of the one named);
    flag_matching: the calculation was a profile matching (free
    intensities), so the findings are of the profile alone. The patterns
    whose crystals have no atoms yet are diagnosed so (their intensities
    are fitted, NO_ATOMS). calculate(): the calculation of the object as
    for the diagnosis, for the derivatives of ASYMMETRY (left out
    without it)."""
    n_parameter = len(cryspy_object.get_variable_names())
    l_without_peaks = experiments.take_experiments_without_peaks(cryspy_object)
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
        # without atoms the intensities are fitted (calculate_object): a profile matching
        flag_matching_block = flag_matching or name in l_without_peaks
        l_sign = take_signatures(cryspy_object, block, n_parameter)
        if isinstance(l_sign, str):
            ls_out.append(f"{name:}: {l_sign:}")
            continue
        ls_out.append(f"{name:}:")
        if name in l_without_peaks:
            ls_out.append(f"- NO_ATOMS: {experiments.NO_PEAKS_TEXT}")
        if flag_matching_block:
            l_sign = [(key, text) for key, text in l_sign if key not in L_INTENSITY_KEYS]
            if flag_pd and calculate is not None:
                l_sign = diagnose_asymmetry(block, calculate) + l_sign
        ls_out.extend(f"- {key:}: {text:}" for key, text in l_sign)
        s_anisotropy = experiments.describe_anisotropy_allowed(cryspy_object, block)
        if s_anisotropy and take_fit_chi_sq_per_n(l_sign) > experiments.ANISOTROPY_MIN_CHI_SQ_PER_N:
            ls_out.append(f"- ANISOTROPY_ALLOWED: {s_anisotropy:}")
        if block.is_attribute("pd_proc") and flag_pd:
            # SELECTIVE_WIDTH, ALL_BROAD: the widths of the reflections tell the origin of an asymmetry
            l_width = [tuple(line.split(": ", 1)) for line in diagnose_widths_of_reflections(cryspy_object, block)]
            ls_out.extend(f"- {key:}: {text:}" for key, text in l_width)
            s_next = advise_powder_step(cryspy_object, block, l_sign + l_width, flag_matching_block,
                                        name in l_without_peaks)
            ls_out.append(f"- {s_next:}")
    if not ls_out:
        return f"Error: no experiment '{experiment:}' in the object."
    return "\n".join(ls_out)
