"""Indexing of a 1D powder pattern and a new phase of the cell found.

index_powder_pattern finds the peaks of the measured pattern (all of them
when the experiment has no crystal yet, the peaks the model does not
explain otherwise: an impurity phase) and the unit cells that index them
(numerics.profiles.powder_indexing); add_indexed_phase adds the crystal of
the chosen cell to the object and to the phases of the experiment, for the
profile matching (rhochi_profile_matching) that refines the cell, the zero
shift, the background and the peak shape without a structure.

The background is defined before the indexing and independently of it
and of the phases (Pd.adapt_background_points): the indexing and the
phase added do not change it. A measured pattern alone (a data block
with pd_meas only, unpolarized or polarized, as a file of measured data is
read) becomes a powder experiment first (define_powder_experiment).
"""
import re
import weakref

import numpy

from cryspy.cif.base.datan import DataN
from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.categories.pd_instr_resolution import PdInstrResolution
from cryspy.cif.categories.pd_meas import PdMeasL
from cryspy.cif.categories.phase import Phase, PhaseL
from cryspy.cif.categories.setup import Setup
from cryspy.exceptions import ArgumentsNeeded, CrysPyError
from cryspy.io.cryspy_objects import str_to_globaln
from cryspy.model.crystal import Crystal
from cryspy.model.pd import Pd
from cryspy.numerics.crystallography.space_group import (
    get_crystal_system_by_it_number,
    get_it_number_it_coordinate_system_code_by_name_hm,
)
from cryspy.numerics.profiles.background_points import calc_share_of_stretches_below
from cryspy.numerics.profiles.powder_indexing import index_powder_lines
from cryspy.numerics.profiles.powder_peaks import (
    MAX_WIDTH_RATIO,
    calc_peak_widths,
    estimate_single_peak_widths,
    find_pattern_peaks,
    flag_single_peaks,
)
from cryspy.refinement.rhochi import rhochi_no_refinement

# the last indexing of an object in this session: add_indexed_phase takes a row of it
D_LAST_INDEXING = {}
N_MAX_LINES = 20  # the lines of the lowest 2theta taken
MIN_LINE_SIGMA = 10.  # a line is a peak of at least this height in sigma
MAX_BACKGROUND_ABOVE_SHARE = 0.1  # the background is above the measured pattern by 3 sigma at most at this share
MAX_BACKGROUND_BELOW_SHARE = 0.5  # the background misses the floors of the pattern in at most this share of stretches
WIDTH_GUESS = 0.5  # degrees: FWHM of the peaks of a measured pattern alone before they are refined
MIN_RELIABLE_M20 = 10.  # a cell of a lower M20 is not reliable
# a line wider than this times the first single peaks is imprecise (blends of high angles taken for single peaks)
MAX_LINE_WIDTH_RATIO = 2.
N_FIRST_LINES = 5  # the first single peaks whose median width is the scale of MAX_LINE_WIDTH_RATIO
# the space group of a new phase: of the highest point group of the lattice and its centring,
# without other extinctions, for the profile matching
D_SPACE_GROUP = {("cubic", "P"): "P m -3 m", ("cubic", "I"): "I m -3 m", ("cubic", "F"): "F m -3 m",
                 ("hexagonal", "P"): "P 6/m m m", ("hexagonal", "R"): "R -3 m",
                 ("tetragonal", "P"): "P 4/m m m", ("tetragonal", "I"): "I 4/m m m",
                 ("orthorhombic", "P"): "P m m m", ("orthorhombic", "C"): "C m m m",
                 ("orthorhombic", "I"): "I m m m", ("orthorhombic", "F"): "F m m m",
                 ("monoclinic", "P"): "P 1 2/m 1", ("monoclinic", "C"): "C 1 2/m 1",
                 ("monoclinic", "A"): "A 1 2/m 1", ("monoclinic", "I"): "I 1 2/m 1"}


def take_powder_patterns(rcif_object: GlobalN) -> list[DataN]:
    """The powder experiments (Pd), then the data blocks with a measured 1D
    powder pattern alone (pd_meas without the other categories of Pd)."""
    l_pd = [item for item in rcif_object.items if isinstance(item, Pd)]
    return l_pd + [item for item in rcif_object.items if isinstance(item, DataN) and not isinstance(item, Pd)
                   and any(isinstance(block, PdMeasL) for block in item.items)]


def is_polarized(experiment: DataN) -> bool:
    return not experiment.pd_meas.is_attribute("intensity")


def take_phase_crystals(rcif_object: GlobalN, experiment: DataN) -> list:
    l_name = [str(item.label).lower() for item in experiment.phase.items] if experiment.is_attribute("phase") else []
    return [item for item in rcif_object.items if isinstance(item, Crystal) and item.data_name.lower() in l_name]


def take_measured_pattern(experiment: Pd) -> dict:
    """The measured pattern of a powder experiment and its background:
    "ttheta" (degrees), "y_obs", "sigma" (polarized data: the sum of up and
    down, the unpolarized pattern), "y_bkg" (the background points of the
    experiment) and "flag_in" (the points in the range and not excluded),
    sorted by 2theta.

    The background is defined before the indexing, not by it: CrysPyError
    when the experiment has no background points or when they lie above
    the measured pattern by more than 3 sigma at more than
    MAX_BACKGROUND_ABOVE_SHARE of its points (they sit on peaks: the peaks
    found would not be reliable), or when it lies far under even the
    lowest points of the pattern in more than MAX_BACKGROUND_BELOW_SHARE
    of its stretches (zero intensities, points of another pattern: the
    floors of the pattern would be taken as peaks;
    calc_share_of_stretches_below). A
    background below the tails of the peaks, as it is under broad or
    overlapping peaks, is right."""
    name = experiment.get_name()
    if not (experiment.is_attribute("pd_background") and experiment.pd_background.items):
        raise CrysPyError(f"{name} has no background points: define the background from the measured pattern "
                          "first (call_method adapt_background_points), then index it.")
    ttheta = numpy.array(experiment.pd_meas.ttheta, dtype=float)
    y_obs, sigma = (numpy.asarray(value, dtype=float) for value in experiment.pd_meas.take_intensity_sum())
    order = numpy.argsort(ttheta)
    ttheta, y_obs, sigma = ttheta[order], y_obs[order], sigma[order]
    flag_in = experiment.take_included_flags(ttheta) & numpy.isfinite(y_obs) & (sigma > 0.)
    y_bkg = experiment.pd_background.interpolate_by_points(ttheta)
    share_above = float(numpy.mean(y_bkg[flag_in] - y_obs[flag_in] > 3. * sigma[flag_in])) if flag_in.any() else 0.
    if share_above > MAX_BACKGROUND_ABOVE_SHARE:
        raise CrysPyError(
            f"The {len(experiment.pd_background.items)} background points of {name} lie above the measured pattern "
            f"(by more than 3 sigma) at {100. * share_above:.0f} % of its points: they sit on peaks, and the peaks "
            "found would not be reliable. Define the background first (call_method adapt_background_points), "
            "then index it.")
    share_below = calc_share_of_stretches_below(ttheta[flag_in], y_obs[flag_in], sigma[flag_in], y_bkg[flag_in]) \
        if flag_in.any() else 0.
    if share_below > MAX_BACKGROUND_BELOW_SHARE:
        raise CrysPyError(
            f"The {len(experiment.pd_background.items)} background points of {name} lie far under even the lowest "
            f"points of the measured pattern (by more than 3 sigma and more than half of the measured intensity) in "
            f"{100. * share_below:.0f} % of its stretches: they are "
            "not fitted to it (zero intensities or taken from another pattern), and the floors of the pattern would "
            "be taken as peaks. Define the background first (call_method adapt_background_points), then index it.")
    return {"ttheta": ttheta, "y_obs": y_obs, "sigma": sigma, "y_bkg": y_bkg, "flag_in": flag_in}



def take_calculated_peaks(rcif_object: GlobalN, experiment: Pd) -> bool:
    """Whether the phases of the powder experiment give calculated peaks
    (calculated first): not when it has no crystal or only crystals without
    scattering atoms (the placeholder X1)."""
    if not take_phase_crystals(rcif_object, experiment):
        return False
    rhochi_no_refinement(rcif_object)
    proc = experiment.pd_proc
    net = numpy.array(proc.intensity_plus_net, dtype=float) + numpy.array(proc.intensity_minus_net, dtype=float)
    return bool(numpy.any(numpy.abs(net) > 0.))


def take_lines(rcif_object: GlobalN, experiment: Pd) -> dict:
    """The lines of the pattern: "position" (2theta corrected for the zero
    shift, degrees), "tolerance" (degrees), "kind" ("all" or
    "unexplained"), "blend" (2theta of the blends left out) and "width"
    (FWHM of a single peak at the lowest line, degrees; None when not
    measured).

    Without calculated peaks (no crystal, or a crystal without atoms) the
    lines are the single peaks of the pattern in its range and outside its
    excluded regions, above its background points (take_measured_pattern):
    a peak much wider than the others around it is a blend of reflections
    (the overlapping lines at high angles of broad peaks), its position is
    no reflection and spoils the indexing; a line more than
    MAX_LINE_WIDTH_RATIO times wider than the first ones has an imprecise
    position and lets wrong cells index the lines."""
    offset = float(experiment.setup.offset_ttheta) if experiment.setup.is_attribute("offset_ttheta") else 0.
    ttheta = numpy.array(experiment.pd_meas.ttheta, dtype=float)
    step = float(numpy.median(numpy.abs(numpy.diff(ttheta))))
    blend, single_width = numpy.zeros(0), numpy.zeros(0)
    if take_calculated_peaks(rcif_object, experiment):
        peak = numpy.array(sorted(position for position, _, _ in experiment.take_unexplained_peaks()))
        position, kind = peak, "unexplained"
    else:
        d_pattern = take_measured_pattern(experiment)
        flag_in = d_pattern["flag_in"]
        ttheta, y_obs, sigma, y_bkg = (d_pattern[key][flag_in] for key in ("ttheta", "y_obs", "sigma", "y_bkg"))
        peak = numpy.array([position for position, _ in
                            find_pattern_peaks(ttheta, y_obs, sigma, y_bkg, min_sigma=MIN_LINE_SIGMA)])
        width = calc_peak_widths(ttheta, y_obs, y_bkg, peak)
        flag = flag_single_peaks(peak, width) if peak.size else numpy.zeros(0, dtype=bool)
        if flag.any():
            # the position of a broad line is imprecise: it only lets wrong cells index the lines
            flag &= width <= MAX_LINE_WIDTH_RATIO * numpy.median(width[flag][:N_FIRST_LINES])
        single_width = estimate_single_peak_widths(peak[flag], width[flag])[:N_MAX_LINES] if flag.any() \
            else numpy.zeros(0)
        position, blend, kind = peak[flag] - offset, peak[~flag] - offset, "all"
    position = position[:N_MAX_LINES]
    tolerance = numpy.maximum(0.25 * experiment.take_peak_width(position + offset), 0.5 * step) \
        if position.size else numpy.zeros(0)
    return {"position": position, "tolerance": tolerance, "kind": kind,
            "blend": blend[blend <= position.max()] if position.size else blend,
            "width": float(single_width[0]) if single_width.size else None}


def take_indexed_experiment(rcif_object: GlobalN) -> Pd:
    """The first powder experiment; CrysPyError when the object has none
    (a measured pattern alone becomes one by define_powder_experiment)."""
    l_pattern = take_powder_patterns(rcif_object)
    if not l_pattern:
        raise CrysPyError("Indexing needs a measured 1D powder pattern (pd_meas): the object has none.")
    if not isinstance(l_pattern[0], Pd):
        raise CrysPyError(
            f"{l_pattern[0].data_name} is a measured pattern without setup: make it a powder experiment first "
            "(define_powder_experiment: its wavelength and radiation), then define its background "
            "(call_method adapt_background_points) and index it.")
    return l_pattern[0]


def take_best_m20(l_cell: list) -> float:
    """The highest M20 of the cells (index_powder_lines)."""
    return max(d_cell["m20"] for d_cell in l_cell)


def index_powder_pattern(rcif_object: GlobalN) -> str:
    """Find the unit cell from the peaks of a powder pattern (indexing).

    The peaks of the first 1D powder experiment, unpolarized or polarized
    (the sum of up and down), are indexed: its single peaks in its range
    and outside its excluded regions (above its background points by 10
    sigma; broad blends of reflections left out) when its model gives no
    peaks (no crystal, or a crystal without atoms), otherwise the peaks its
    model does not explain (an impurity phase). The background is defined
    before, not by the indexing (adapt_background_points of the
    experiment): without background points, or with points that sit on
    peaks (above the measured pattern at a tenth of its points), the
    indexing stops and says so. The cells are searched with the zero shift
    of the experiment; when no cell is reliable with it (no model has
    fixed it yet), the zero shift is refined with each cell. The lattice
    systems from cubic to monoclinic are tried (trial indices of the first
    lines, least squares) with their lattice
    centrings (P, I, F, C, A, B, R), and the cells are ranked by the figure
    of merit of de Wolff M20 (above 10: usually right; below 10 no cell is
    reliable); a lattice found in several systems is given in the highest
    one. The space group is found later. Add the cell of a row with
    add_indexed_phase and refine it by profile matching. Nothing in the
    object is changed.

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the powder experiment.

    Returns
    -------
    str
        Markdown table of the cells.
    """
    experiment = take_indexed_experiment(rcif_object)
    wavelength = float(experiment.setup.wavelength)
    d_line = take_lines(rcif_object, experiment)
    position, kind, blend = d_line["position"], d_line["kind"], d_line["blend"]
    s_lines = "the peaks its model does not explain" if kind == "unexplained" else "its single peaks"
    if position.size < 4:
        return (f"# Indexing of {experiment.data_name}\n\nOnly {position.size} lines in {s_lines}: at least 4 "
                "are needed (measure a wider range or find the peaks of the impurity by eye).")
    l_cell = index_powder_lines(position, wavelength, d_line["tolerance"])
    # without a model the zero shift of the experiment may be a default: when no cell is reliable with
    # it, it is refined with the cells (a free zero shift also lets wrong cells index the lines: not first)
    flag_zero_shift = False
    if kind == "all" and (not l_cell or take_best_m20(l_cell) < MIN_RELIABLE_M20):
        l_cell_zero = index_powder_lines(position, wavelength, d_line["tolerance"], flag_zero_shift=True)
        # by the figure of the ranking: the zero shift is one more parameter fitted to the lines
        if l_cell_zero and (not l_cell or l_cell_zero[0]["m20_per_freedom"] > l_cell[0]["m20_per_freedom"]):
            l_cell, flag_zero_shift = l_cell_zero, True
    D_LAST_INDEXING[id(rcif_object)] = {"object": weakref.ref(rcif_object), "cells": l_cell,
                                        "experiment": experiment.data_name, "flag_zero_shift": flag_zero_shift}
    ls_out = [f"# Indexing of {experiment.data_name}", "",
              f"{position.size} lines of {s_lines} (2theta corrected for the zero shift): "
              + ", ".join(f"{value:.3f}" for value in position) + "."]
    if blend.size:
        s_blend = ", ".join(f"{value:.3f}" for value in blend)
        ls_out.append(f"Left out: {blend.size} broad peaks (blends of reflections, wider than {MAX_WIDTH_RATIO} "
                      f"times the single peaks around them, or lines wider than {MAX_LINE_WIDTH_RATIO:g} times the "
                      f"first ones, whose positions are imprecise), at {s_blend}.")
    if d_line["width"] is not None:
        ls_out.append(f"A single peak at {position[0]:.2f}° is {d_line['width']:.3f}° wide (FWHM; the resolution "
                      f"of the experiment gives {float(experiment.take_peak_width(position[0])[0]):.3f}°).")
    if not l_cell:
        ls_out.append("No cell indexes them (cubic to monoclinic): a triclinic cell, several phases, or a "
                      "zero shift to correct first.")
        return "\n".join(ls_out)
    if take_best_m20(l_cell) < MIN_RELIABLE_M20:
        ls_out.append(f"No reliable cell: the best M20 is {take_best_m20(l_cell):.1f}, below "
                      f"{MIN_RELIABLE_M20:g}. Do not take a cell of the table without a check: ask the person for "
                      "the cell or the compound (a known phase, a database), or check the lines (a second phase, "
                      "a zero shift, blends). The cells are ranked by M20 per degree of freedom, M20 (n - p)/n "
                      "with p the parameters of the cell and the zero shift fitted to the n lines: a lower "
                      "symmetry fits the errors of the lines by its freedom alone.")
    s_zero_head, s_zero_line = (" Zero shift (°) |", "---|") if flag_zero_shift else ("", "")
    ls_out += ["", "| Rank | System | Lattice | a, b, c (Å) | alpha, beta, gamma (°) | Volume (Å^3) |"
               f"{s_zero_head} M20 | Lines indexed |", f"|---|---|---|---|---|---|{s_zero_line}---|---|"]
    for rank, d_cell in enumerate(l_cell, start=1):
        cell = d_cell["cell"]
        s_zero = f" {d_cell['zero']:+.3f} |" if flag_zero_shift else ""
        ls_out.append(f"| {rank} | {d_cell['system']} | {d_cell['centring']} | "
                      f"{cell[0]:.4f}, {cell[1]:.4f}, {cell[2]:.4f} | "
                      f"{cell[3]:.2f}, {cell[4]:.2f}, {cell[5]:.2f} | {d_cell['volume']:.1f} |{s_zero} "
                      f"{d_cell['m20']:.1f} | {d_cell['n_indexed']} of {d_cell['n_line']} |")
    ls_out += ["", "M20 above 10 with all lines indexed: usually the right cell; a cell of the same lines with "
               "a much larger volume is a super-cell." + (" No cell was reliable with the zero shift of the "
               "experiment: it is refined with each cell; add_indexed_phase adds it to the zero shift of the "
               "experiment."
               if flag_zero_shift else "") + " Add one with add_indexed_phase (rank), then refine "
               "it by profile matching."]
    return "\n".join(ls_out)


def define_powder_experiment(rcif_object: GlobalN, wavelength: float = 0., radiation: str = "") -> str:
    """Make a measured powder pattern alone a powder experiment.

    The first data block with a measured 1D powder pattern only (pd_meas,
    unpolarized or polarized, as a file of measured data is read) becomes
    a powder experiment (Pd) with the same name: a setup of the wavelength
    and the radiation without zero shift, the resolution of a Gaussian
    peak of FWHM 0.5° (W = 0.25; refined later by the profile matching)
    and an empty list of phases. It has no background points yet: define
    them next from the measured pattern (adapt_background_points), then
    index it (index_powder_pattern). A polarized pattern is of neutrons
    and gets no magnetic field, polarization or flipping efficiency (to
    give before a refinement of the magnetic structure; profile matching
    needs none).

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the measured pattern.
    wavelength : float
        Wavelength of the measured pattern, Å. Asked when not given (0),
        after the object is found to have a measured pattern.
    radiation : str
        Radiation: neutrons or X-rays (polarized data: neutrons).

    Returns
    -------
    str
        The powder experiment made.
    """
    l_pattern = take_powder_patterns(rcif_object)
    l_data = [item for item in l_pattern if not isinstance(item, Pd)]
    if not l_pattern:
        raise CrysPyError("The object has no measured powder pattern (a data block with pd_meas): read the "
                          "measured data first; a pattern of the crystals without data is made by "
                          "simulation_unpolarized_neutron_powder_diffraction.")
    if not l_data:
        raise CrysPyError("The object has no measured powder pattern without setup (a data block with pd_meas "
                          "only): its powder experiments are defined already: "
                          + ", ".join(item.get_name() for item in l_pattern) + ".")
    data = l_data[0]
    if not float(wavelength) > 0.:
        raise ArgumentsNeeded(
            [{"name": "wavelength", "question": f"the wavelength of the measured pattern {data.data_name} (Å)",
              "type": "number"}],
            f"{data.data_name} becomes a powder experiment: its wavelength is needed.")
    if is_polarized(data):
        radiation = "neutrons"
    elif radiation not in ("neutrons", "X-rays"):
        raise ArgumentsNeeded(
            [{"name": "radiation", "question": f"the radiation of the measured pattern {data.data_name}",
              "type": "string", "enum": ["neutrons", "X-rays"], "options": ["neutrons", "X-rays"],
              "proposal": "neutrons"}],
            f"{data.data_name} becomes a powder experiment: its radiation is needed.")
    experiment = Pd(data_name=data.data_name)
    l_item = [Setup(wavelength=float(wavelength), offset_ttheta=0., radiation=radiation),
              PdInstrResolution(u=0., v=0., w=WIDTH_GUESS ** 2, x=0., y=0.), PhaseL()]
    experiment.add_items(l_item + [item for item in data.items if type(item) in Pd.CLASSES])
    rcif_object.items[rcif_object.items.index(data)] = experiment
    return (f"The measured pattern {data.data_name} is now a powder experiment ({experiment.get_name()}: "
            f"wavelength {float(wavelength):.4f} Å, {radiation}, zero shift 0, resolution W "
            f"{WIDTH_GUESS ** 2:g} (FWHM {WIDTH_GUESS:g}°, refined by the profile matching), no phase). "
            "Define its background next (call_method adapt_background_points), then index it "
            "(index_powder_pattern)."
            + (" Give its magnetic field (setup.field), polarization and flipping efficiency (diffrn_radiation) "
               "before a refinement of the magnetic structure." if is_polarized(data) else ""))


def add_indexed_phase(rcif_object: GlobalN, rank: int = 1) -> str:
    """Add the phase of a cell of the last indexing to the powder experiment.

    A new crystal with the cell of the row of index_powder_pattern and the
    space group of its lattice without other extinctions (P m -3 m, F m -3 m,
    I 4/m m m, R -3 m, C m m m, P 1 2/m 1, ...) is added to the object and to
    the phases of the experiment. A phase of the experiment whose label
    names no crystal gets it instead of a new phase: the crystal takes its
    label. A zero shift found by the indexing is added to that of the
    experiment; nothing else of the experiment (its background, its peak
    shape) is changed. It is for the profile matching
    (rhochi_profile_matching): it refines the cell, the zero shift, the
    background and the peak shape with free intensities. A crystal needs an
    atom: it gets the placeholder X1 (H with zero occupancy), which the
    profile matching does not use and which scatters nothing. The space
    group and the atoms are found later.

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the powder experiment.
    rank : int
        Rank of the chosen cell of the table (1 is the best M20).

    Returns
    -------
    str
        The phase added.
    """
    d_indexing = D_LAST_INDEXING.get(id(rcif_object))
    if d_indexing is None or d_indexing["object"]() is not rcif_object:
        raise CrysPyError("No indexing of this object: run index_powder_pattern first.")
    l_cell = d_indexing["cells"]
    rank = int(rank)
    if not 1 <= rank <= len(l_cell):
        raise CrysPyError(f"rank must be from 1 to {len(l_cell)} (the rows of the last indexing).")
    d_cell = l_cell[rank - 1]
    experiment = next(item for item in rcif_object.items
                      if isinstance(item, Pd) and item.data_name == d_indexing["experiment"])
    s_zero = ""
    if d_indexing["flag_zero_shift"]:
        offset = float(experiment.setup.offset_ttheta) if experiment.setup.is_attribute("offset_ttheta") else 0.
        experiment.setup.offset_ttheta = offset + float(d_cell["zero"])
        s_zero = (f"The zero shift of {experiment.data_name} is {offset + float(d_cell['zero']):+.3f}° "
                  f"(was {offset:+.3f}°, the indexing found {float(d_cell['zero']):+.3f}°). ")
    l_name = [item.data_name.lower() for item in rcif_object.items if isinstance(item, Crystal)]
    # a phase of the experiment that names no crystal gets the indexed one
    phase = take_phase_without_crystal(experiment, l_name)
    if phase is not None and RE_DATA_NAME.fullmatch(str(phase.label)):
        name = str(phase.label)
    else:
        name = next(f"phase_{number}" for number in range(1, 1000) if f"phase_{number}" not in l_name)
    a, b, c, alpha, beta, gamma = (float(value) for value in d_cell["cell"])
    space_group = D_SPACE_GROUP[d_cell["system"], d_cell["centring"]]
    crystal = form_crystal_by_cell(name, space_group, (a, b, c, alpha, beta, gamma))
    rcif_object.add_items([crystal])
    if not experiment.is_attribute("phase"):
        experiment.add_items([PhaseL()])
    if phase is None:
        experiment.phase.items.append(Phase(label=name, scale=1., igsize=0.))
        s_phase = "is added to"
    else:
        s_phase = (f"takes the place of the phase {phase.label} without a crystal in" if name != str(phase.label)
                   else "is the crystal of the phase of the same label in")
        phase.label = name
    del D_LAST_INDEXING[id(rcif_object)]
    return s_zero + (f"The phase {name} ({d_cell['system']}, {space_group}, a = {a:.4f}, b = {b:.4f}, "
            f"c = {c:.4f} Å, alpha = {alpha:.2f}, beta = {beta:.2f}, gamma = {gamma:.2f}°) {s_phase} "
            f"{experiment.data_name}. Refine it by profile matching (rhochi_profile_matching): the "
            "zero shift, the cell, the background and the peak shape.")


def form_crystal_by_cell(name: str, space_group: str, cell: tuple) -> Crystal:
    """A crystal (data block crystal_<name>) with the space group, the cell
    (a, b, c in Å, alpha, beta, gamma in degrees) and the placeholder atom
    X1 (H with zero occupancy: a crystal needs an atom, and it scatters
    nothing) for the profile matching."""
    a, b, c, alpha, beta, gamma = (float(value) for value in cell)
    text = (f"global_\n\ndata_{name}\n_space_group_name_H-M_alt '{space_group}'\n"
            f"_cell_length_a {a:.5f}\n_cell_length_b {b:.5f}\n_cell_length_c {c:.5f}\n"
            f"_cell_angle_alpha {alpha:.3f}\n_cell_angle_beta {beta:.3f}\n_cell_angle_gamma {gamma:.3f}\n"
            "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n"
            "_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_adp_type\n_atom_site_B_iso_or_equiv\n"
            "X1 H 0 0 0 0 Biso 0\n")
    return str_to_globaln(text).items[0]


def check_crystal_by_cell(rcif_object: GlobalN, label: str, space_group: str, length_b: float) -> str:
    """The crystal system of the space group of a new crystal; CrysPyError
    for a label that cannot name a data block or names a crystal already,
    an unknown symbol, or a lattice of three lengths without b."""
    if not RE_DATA_NAME.fullmatch(label):
        raise CrysPyError(f"The label '{label}' must be letters, digits and '_' only: it names the data block.")
    if any(isinstance(item, Crystal) and str(item.data_name).lower() == label.lower() for item in rcif_object.items):
        raise CrysPyError(f"The crystal {label} is in the object already.")
    it_number = get_it_number_it_coordinate_system_code_by_name_hm(space_group)[0]
    if it_number is None:
        raise CrysPyError(f"'{space_group}' is not a known Hermann-Mauguin symbol of a space group.")
    system = get_crystal_system_by_it_number(it_number)
    if system in ("orthorhombic", "monoclinic", "triclinic") and float(length_b) <= 0.:
        raise CrysPyError(f"The cell lengths a, b and c of the {system} space group {space_group} must be given (Å).")
    return system


def add_crystal_by_cell(rcif_object: GlobalN, label: str, space_group: str, length_a: float,
                        length_b: float = 0., length_c: float = 0., angle_alpha: float = 90.,
                        angle_beta: float = 90., angle_gamma: float = 90.) -> str:
    """Add a crystal with a known cell and space group for the profile matching.

    The crystal of a phase whose cell is known (from the person, a paper or
    a database) but which is not in the object: it gets the label (data
    block crystal_<label>), the space group, the cell and the placeholder
    atom X1 (H with zero occupancy), which the profile matching does not use
    and which scatters nothing; the atoms are found later. The powder
    experiments get it as a phase, unless they have a phase of this label
    already (its crystal was missing). Lengths not given follow from the
    lattice of the space group (b = a for tetragonal, ...).

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the powder experiments.
    label : str
        Label of the phase and name of the crystal ('fe3o4' makes crystal_fe3o4).
    space_group : str
        Hermann-Mauguin symbol of the space group ('P b c n', 'Fd-3m').
    length_a : float
        Cell length a in Å.
    length_b : float
        Cell length b in Å; 0 when the lattice fixes it (b = a).
    length_c : float
        Cell length c in Å; 0 when the lattice fixes it (c = a).
    angle_alpha : float
        Cell angle alpha in degrees.
    angle_beta : float
        Cell angle beta in degrees.
    angle_gamma : float
        Cell angle gamma in degrees.

    Returns
    -------
    str
        The crystal added and the experiments it is a phase of.
    """
    label = str(label).strip()
    system = check_crystal_by_cell(rcif_object, label, str(space_group).strip(), length_b)
    length_b = float(length_b) or float(length_a)
    length_c = float(length_c) or (float(length_a) if system == "cubic" else 0.)
    if float(length_a) <= 0. or length_c <= 0.:
        raise CrysPyError(f"The cell lengths of the {system} space group {space_group} must be given (Å).")
    if system in ("hexagonal", "trigonal") and not str(space_group).strip().endswith(":R"):
        angle_gamma = 120.
    crystal = form_crystal_by_cell(label, str(space_group).strip(), (
        length_a, length_b, length_c, angle_alpha, angle_beta, angle_gamma))
    rcif_object.add_items([crystal])
    ls_phase, ls_added = [], []
    for experiment in rcif_object.items:
        if not isinstance(experiment, Pd):
            continue
        if not experiment.is_attribute("phase"):
            experiment.add_items([PhaseL()])
        if any(str(phase.label).lower() == label.lower() for phase in experiment.phase.items):
            ls_phase.append(experiment.data_name)
        else:
            experiment.phase.items.append(Phase(label=label, scale=1., igsize=0.))
            ls_added.append(experiment.data_name)
    text = (f"The crystal {label} ({space_group}, a = {float(length_a):.4f}, b = {length_b:.4f}, "
            f"c = {length_c:.4f} Å, alpha = {float(angle_alpha):.2f}, beta = {float(angle_beta):.2f}, "
            f"gamma = {float(angle_gamma):.2f}°) is added with the placeholder atom X1.")
    if ls_phase:
        text += f" It is the crystal of the phase {label} of {', '.join(ls_phase)}."
    if ls_added:
        text += f" It is added as a phase (scale 1) to {', '.join(ls_added)}."
    return text + (" Refine the profile by profile matching (rhochi_profile_matching): the zero shift, the cell, "
                   "the background and the peak shape.")


RE_DATA_NAME = re.compile(r"[A-Za-z0-9_]+")  # a label that can be the name of a data block


def take_phase_without_crystal(experiment: DataN, l_crystal_name: list):
    """The first phase of the experiment whose label names no crystal of
    l_crystal_name (data names, lower case); None when there is none."""
    if not experiment.is_attribute("phase"):
        return None
    for phase in experiment.phase.items:
        if phase.is_attribute("label") and str(phase.label).lower() not in l_crystal_name:
            return phase
    return None


