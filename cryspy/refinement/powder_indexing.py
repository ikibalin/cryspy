"""Indexing of a 1D powder pattern and a new phase of the cell found.

index_powder_pattern finds the peaks of the measured pattern (all of them
when the experiment has no crystal yet, the peaks the model does not
explain otherwise: an impurity phase) and the unit cells that index them
(numerics.profiles.powder_indexing); add_indexed_phase adds the crystal of
the chosen cell to the object and to the phases of the experiment, for the
profile matching (rhochi_profile_matching) that refines the cell, the zero
shift, the background and the peak shape without a structure.

The pattern is that of a powder experiment (Pd) or a measured pattern
alone: a data block with pd_meas only (unpolarized or polarized), as a
file of measured data is read. The wavelength of the latter is asked;
add_indexed_phase makes it a powder experiment.
"""
import re
import weakref

import numpy

from cryspy.cif.base.datan import DataN
from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.categories.pd_background import estimate_background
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
BACKGROUND_WINDOW = 2.  # degrees: the smoothing of the background without background points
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


def take_measured_pattern(experiment: DataN) -> tuple:
    """(2theta, intensity, its sigma, background) of the measured pattern;
    polarized data give the sum of up and down (the unpolarized pattern)."""
    meas = experiment.pd_meas
    ttheta = numpy.array(meas.ttheta, dtype=float)
    y_obs, sigma = meas.take_intensity_sum()
    if experiment.is_attribute("pd_background") and len(experiment.pd_background.items) >= 2:
        y_bkg = experiment.pd_background.interpolate_by_points(ttheta)
    else:
        step = float(numpy.median(numpy.diff(ttheta)))
        y_bkg = estimate_background(y_obs, step_n=max(int(BACKGROUND_WINDOW / step), 1))
    return ttheta, y_obs, sigma, y_bkg


def take_lines(rcif_object: GlobalN, experiment: DataN) -> dict:
    """The lines of the pattern: "position" (2theta corrected for the zero
    shift, degrees), "tolerance" (degrees), "kind" ("all" or
    "unexplained"), "blend" (2theta of the blends left out) and "width"
    (FWHM of a single peak at the lowest line, degrees; None when not
    measured).

    Without a crystal the lines are the single peaks of the pattern: a peak
    much wider than the others at its 2theta is a blend of reflections
    (the overlapping lines at high angles of broad peaks), its position is
    no reflection and spoils the indexing. A measured pattern alone has no
    zero shift and no resolution: the tolerance comes from the widths of
    its single peaks."""
    flag_pd = isinstance(experiment, Pd)
    offset = float(experiment.setup.offset_ttheta) \
        if flag_pd and experiment.setup.is_attribute("offset_ttheta") else 0.
    ttheta = numpy.array(experiment.pd_meas.ttheta, dtype=float)
    step = float(numpy.median(numpy.diff(ttheta)))
    blend, single_width = numpy.zeros(0), numpy.zeros(0)
    if flag_pd and take_phase_crystals(rcif_object, experiment):
        rhochi_no_refinement(rcif_object)
        peak = numpy.array(sorted(position for position, _, _ in experiment.take_unexplained_peaks()))
        position, kind = peak, "unexplained"
    else:
        ttheta, y_obs, sigma, y_bkg = take_measured_pattern(experiment)
        peak = numpy.array([position for position, _ in
                            find_pattern_peaks(ttheta, y_obs, sigma, y_bkg, min_sigma=MIN_LINE_SIGMA)])
        width = calc_peak_widths(ttheta, y_obs, y_bkg, peak)
        flag = flag_single_peaks(peak, width) if peak.size else numpy.zeros(0, dtype=bool)
        single_width = estimate_single_peak_widths(peak[flag], width[flag])[:N_MAX_LINES] if flag.any() \
            else numpy.zeros(0)
        position, blend, kind = peak[flag] - offset, peak[~flag] - offset, "all"
    position = position[:N_MAX_LINES]
    if position.size == 0:
        tolerance = numpy.zeros(0)
    elif flag_pd:
        tolerance = numpy.maximum(0.25 * experiment.take_peak_width(position + offset), 0.5 * step)
    else:
        tolerance = numpy.maximum(0.25 * single_width, 0.5 * step)
    return {"position": position, "tolerance": tolerance, "kind": kind,
            "blend": blend[blend <= position.max()] if position.size else blend,
            "width": float(single_width[0]) if single_width.size else None}


def index_powder_pattern(rcif_object: GlobalN, wavelength: float = 0.) -> str:
    """Find the unit cell from the peaks of a powder pattern (indexing).

    The peaks of the first 1D powder experiment, or of a measured powder
    pattern alone (a data block with pd_meas only), unpolarized or
    polarized (the sum of up and down), are indexed: its single peaks (above the
    background by 10 sigma; broad blends of reflections left out) when it
    has no crystal, otherwise the peaks its model does not explain (an
    impurity phase). The lattice systems from cubic to monoclinic are tried
    (trial indices of the first lines, least squares) with their lattice
    centrings (P, I, F, C, A, B, R), and the cells are ranked by the figure
    of merit of de Wolff M20 (above 10: usually right); a lattice found in
    several systems is given in the highest one. The space group is found
    later. Add the cell of a row with
    add_indexed_phase and refine it by profile matching. Nothing in the
    object is changed.

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the powder experiment.
    wavelength : float
        Wavelength of the measured pattern, Å. Needed only for a pattern
        without setup (a data block with pd_meas only); 0 takes the one of
        the experiment.

    Returns
    -------
    str
        Markdown table of the cells.
    """
    l_pattern = take_powder_patterns(rcif_object)
    if not l_pattern:
        raise CrysPyError("Indexing needs a measured 1D powder pattern (pd_meas): the object has none.")
    experiment = l_pattern[0]
    if isinstance(experiment, Pd):
        wavelength = float(experiment.setup.wavelength)
    elif not float(wavelength) > 0.:
        raise ArgumentsNeeded(
            [{"name": "wavelength", "question": f"the wavelength of the measured pattern {experiment.data_name} (Å)",
              "type": "number"}],
            f"{experiment.data_name} is a measured pattern without setup: its wavelength is needed.")
    d_line = take_lines(rcif_object, experiment)
    position, kind, blend = d_line["position"], d_line["kind"], d_line["blend"]
    s_lines = "the peaks its model does not explain" if kind == "unexplained" else "its single peaks"
    if position.size < 4:
        return (f"# Indexing of {experiment.data_name}\n\nOnly {position.size} lines in {s_lines}: at least 4 "
                "are needed (measure a wider range or find the peaks of the impurity by eye).")
    # a measured pattern alone has no known zero shift: it is refined with the cells
    flag_zero_shift = not isinstance(experiment, Pd)
    l_cell = index_powder_lines(position, float(wavelength), d_line["tolerance"], flag_zero_shift=flag_zero_shift)
    D_LAST_INDEXING[id(rcif_object)] = {"object": weakref.ref(rcif_object), "cells": l_cell,
                                        "experiment": experiment.data_name, "wavelength": float(wavelength),
                                        "width": d_line["width"]}
    ls_out = [f"# Indexing of {experiment.data_name}", "",
              f"{position.size} lines of {s_lines} (2theta corrected for the zero shift): "
              + ", ".join(f"{value:.3f}" for value in position) + "."]
    if blend.size:
        s_blend = ", ".join(f"{value:.3f}" for value in blend)
        ls_out.append(f"Left out: {blend.size} broad peaks, blends of reflections (wider than "
                      f"{MAX_WIDTH_RATIO} times a single peak), at {s_blend}.")
    if not l_cell:
        ls_out.append("No cell indexes them (cubic to monoclinic): a triclinic cell, several phases, or a "
                      "zero shift to correct first.")
        return "\n".join(ls_out)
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
               "a much larger volume is a super-cell." + (" The zero shift of the pattern, not known, is refined "
               "with each cell." if flag_zero_shift else "") + " Add one with add_indexed_phase (rank), then refine "
               "it by profile matching."]
    return "\n".join(ls_out)


def form_powder_experiment(data: DataN, wavelength: float, radiation: str, width: float | None) -> Pd:
    """A powder experiment (Pd) of a measured pattern alone: its categories,
    a setup of the wavelength (Å) and the radiation without zero shift, the
    resolution of a Gaussian peak of the FWHM width (degrees; W only), an
    empty list of phases and background points found from the pattern."""
    width = 0.5 if width is None else float(width)
    experiment = Pd(data_name=data.data_name)
    l_item = [Setup(wavelength=float(wavelength), offset_ttheta=0., radiation=radiation),
              PdInstrResolution(u=0., v=0., w=width ** 2, x=0., y=0.), PhaseL()]
    experiment.add_items(l_item + [item for item in data.items if type(item) in Pd.CLASSES])
    # the window of the smoothing wider than the peaks
    experiment.define_background_points(step_ttheta=3. * width)
    return experiment


def add_indexed_phase(rcif_object: GlobalN, rank: int = 1, radiation: str = "") -> str:
    """Add the phase of a cell of the last indexing to the powder experiment.

    A new crystal with the cell of the row of index_powder_pattern and the
    space group of its lattice without other extinctions (P m -3 m, F m -3 m,
    I 4/m m m, R -3 m, C m m m, P 1 2/m 1, ...) is added to the object and to
    the phases of the experiment. A phase of the experiment whose label
    names no crystal gets it instead of a new phase: the crystal takes its
    label, and its space group when the label is a Hermann-Mauguin symbol of
    the indexed lattice whose axes the indexing fixes (cubic, tetragonal,
    hexagonal: 'P 63/m m c'). It is for the profile matching
    (rhochi_profile_matching): it refines the cell, the zero shift, the
    background and the peak shape with free intensities. A crystal needs an
    atom: it gets the placeholder X1 (H with zero occupancy), which the
    profile matching does not use and which scatters nothing. The space
    group and the atoms are found later.

    A measured pattern alone (a data block with pd_meas only) becomes a
    powder experiment first: the wavelength and the zero shift of the indexing,
    the resolution of the width of its single peaks and background points
    found from the pattern; a polarized pattern gets no magnetic field,
    polarization or flipping efficiency (to give before a refinement of the
    magnetic structure; profile matching needs none).

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the powder experiment.
    rank : int
        Rank of the chosen cell of the table (1 is the best M20).
    radiation : str
        Radiation of a measured pattern alone that becomes a powder
        experiment: neutrons or X-rays (polarized data: neutrons).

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
    data = next(item for item in rcif_object.items
                if isinstance(item, DataN) and item.data_name == d_indexing["experiment"])
    s_new = ""
    if not isinstance(data, Pd):
        if is_polarized(data):
            radiation = "neutrons"
        elif radiation not in ("neutrons", "X-rays"):
            raise ArgumentsNeeded(
                [{"name": "radiation", "question": f"the radiation of the measured pattern {data.data_name}",
                  "type": "string", "enum": ["neutrons", "X-rays"], "options": ["neutrons", "X-rays"],
                  "proposal": "neutrons"}],
                f"{data.data_name} becomes a powder experiment: its radiation is needed.")
        experiment = form_powder_experiment(data, d_indexing["wavelength"], radiation, d_indexing["width"])
        experiment.setup.offset_ttheta = float(d_cell["zero"])
        rcif_object.items[rcif_object.items.index(data)] = experiment
        s_new = (f"The measured pattern {data.data_name} is now a powder experiment ({experiment.get_name()}: "
                 f"wavelength {d_indexing['wavelength']:.4f} Å, {radiation}, zero shift {d_cell['zero']:+.3f}° "
                 "of the indexing, resolution W "
                 f"{float(experiment.pd_instr_resolution.w):.4f} from the width of its peaks, "
                 f"{len(experiment.pd_background.items)} background points)"
                 + (": give its magnetic field (setup.field), polarization and flipping efficiency "
                    "(diffrn_radiation) before a refinement of the magnetic structure. " if is_polarized(data)
                    else ". "))
    else:
        experiment = data
    l_name = [item.data_name.lower() for item in rcif_object.items if isinstance(item, Crystal)]
    # a phase of the experiment that names no crystal gets the indexed one
    phase = take_phase_without_crystal(experiment, l_name)
    if phase is not None and RE_DATA_NAME.fullmatch(str(phase.label)):
        name = str(phase.label)
    else:
        name = next(f"phase_{number}" for number in range(1, 1000) if f"phase_{number}" not in l_name)
    a, b, c, alpha, beta, gamma = (float(value) for value in d_cell["cell"])
    space_group = D_SPACE_GROUP[d_cell["system"], d_cell["centring"]]
    s_label = ""
    if phase is not None:
        space_group_label, s_label = choose_space_group_of_label(
            str(phase.label), d_cell["system"], d_cell["centring"])
        space_group = space_group_label or space_group
    crystal = form_crystal_by_cell(name, space_group, (a, b, c, alpha, beta, gamma))
    rcif_object.add_items([crystal])
    if phase is None:
        experiment.phase.items.append(Phase(label=name, scale=1., igsize=0.))
        s_phase = "is added to"
    else:
        s_phase = (f"takes the place of the phase {phase.label} without a crystal in" if name != str(phase.label)
                   else "is the crystal of the phase of the same label in")
        phase.label = name
    del D_LAST_INDEXING[id(rcif_object)]
    return s_new + (f"The phase {name} ({d_cell['system']}, {space_group}, a = {a:.4f}, b = {b:.4f}, "
            f"c = {c:.4f} Å, alpha = {alpha:.2f}, beta = {beta:.2f}, gamma = {gamma:.2f}°) {s_phase} "
            f"{experiment.data_name}. {s_label}Refine it by profile matching (rhochi_profile_matching): the "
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
        Label of the phase and name of the crystal ('Pbcn' makes crystal_Pbcn).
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
# systems whose axes the indexing gives as a space group symbol takes them (c the unique axis)
SYSTEMS_WITH_FIXED_AXES = ("cubic", "tetragonal", "hexagonal")


def take_phase_without_crystal(experiment: DataN, l_crystal_name: list):
    """The first phase of the experiment whose label names no crystal of
    l_crystal_name (data names, lower case); None when there is none."""
    if not experiment.is_attribute("phase"):
        return None
    for phase in experiment.phase.items:
        if phase.is_attribute("label") and str(phase.label).lower() not in l_crystal_name:
            return phase
    return None


def choose_space_group_of_label(label: str, system: str, centring: str) -> tuple:
    """(space group, text) for an indexed cell of the system and lattice
    centring when the label of its phase is a Hermann-Mauguin symbol
    ('Pbcn'): the symbol when it is of the same system and centring and the
    indexing fixes the axes (cubic, tetragonal, hexagonal); otherwise None
    and, for a symbol of the lattice, the advice to choose its axes."""
    it_number = get_it_number_it_coordinate_system_code_by_name_hm(label)[0]
    if it_number is None:
        return None, ""
    system_label = get_crystal_system_by_it_number(it_number)
    system_label = "hexagonal" if system_label == "trigonal" else system_label
    if system_label != system or label.strip()[0].upper() != centring:
        return None, (f"The label {label} is the space group No. {it_number} of another lattice than the "
                      f"indexed {system} {centring} one: check the cell or the label. ")
    if system in SYSTEMS_WITH_FIXED_AXES:
        return label, f"The space group {label} is taken from the label of the phase. "
    return None, (f"The label {label} is a space group of this lattice, but the axes of the indexing may be "
                  f"permuted relative to its setting: the profile matching uses the lattice alone; then set "
                  f"the space group {label} in the orientation of the axes whose absences fit the peaks. ")
