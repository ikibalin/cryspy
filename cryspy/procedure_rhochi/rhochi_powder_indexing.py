"""Indexing of a 1D powder pattern and a new phase of the cell found.

index_powder_pattern finds the peaks of the measured pattern (all of them
when the experiment has no crystal yet, the peaks the model does not
explain otherwise: an impurity phase) and the unit cells that index them
(A_functions_base.powder_indexing); add_indexed_phase adds the crystal of
the chosen cell to the object and to the phases of the experiment, for the
profile matching (rhochi_profile_matching) that refines the cell, the zero
shift, the background and the peak shape without a structure.
"""
import weakref

import numpy

from cryspy.A_functions_base.powder_indexing import index_powder_lines
from cryspy.A_functions_base.powder_peaks import (
    MAX_WIDTH_RATIO,
    calc_peak_widths,
    find_pattern_peaks,
    flag_single_peaks,
)
from cryspy.B_parent_classes.cl_4_global import GlobalN
from cryspy.C_item_loop_classes.cl_1_pd_background import estimate_background
from cryspy.C_item_loop_classes.cl_1_phase import Phase
from cryspy.E_data_classes.cl_1_crystal import Crystal
from cryspy.E_data_classes.cl_2_pd import Pd
from cryspy.exceptions import CrysPyError
from cryspy.H_functions_global.function_1_cryspy_objects import str_to_globaln
from cryspy.procedure_rhochi.rhochi import rhochi_no_refinement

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


def take_phase_crystals(rcif_object: GlobalN, experiment: Pd) -> list:
    l_name = [str(item.label).lower() for item in experiment.phase.items] if experiment.is_attribute("phase") else []
    return [item for item in rcif_object.items if isinstance(item, Crystal) and item.data_name.lower() in l_name]


def take_measured_pattern(experiment: Pd) -> tuple:
    """(2theta, intensity, its sigma, background) of the measured pattern;
    polarized data give the sum of up and down (the unpolarized pattern)."""
    meas = experiment.pd_meas
    ttheta = numpy.array(meas.ttheta, dtype=float)
    if meas.is_attribute("intensity"):
        y_obs, sigma = numpy.array(meas.intensity, dtype=float), numpy.array(meas.intensity_sigma, dtype=float)
    else:
        y_obs = numpy.array(meas.intensity_plus, dtype=float) + numpy.array(meas.intensity_minus, dtype=float)
        sigma = numpy.hypot(numpy.array(meas.intensity_plus_sigma, dtype=float),
                            numpy.array(meas.intensity_minus_sigma, dtype=float))
    if experiment.is_attribute("pd_background") and len(experiment.pd_background.items) >= 2:
        y_bkg = experiment.pd_background.interpolate_by_points(ttheta)
    else:
        step = float(numpy.median(numpy.diff(ttheta)))
        y_bkg = estimate_background(y_obs, step_n=max(int(BACKGROUND_WINDOW / step), 1))
    return ttheta, y_obs, sigma, y_bkg


def take_lines(rcif_object: GlobalN, experiment: Pd) -> tuple:
    """(2theta of the lines corrected for the zero shift, their tolerance in
    degrees, "all" or "unexplained", 2theta of the blends left out).

    Without a crystal the lines are the single peaks of the pattern: a peak
    much wider than the others at its 2theta is a blend of reflections
    (the overlapping lines at high angles of broad peaks), its position is
    no reflection and spoils the indexing."""
    offset = float(experiment.setup.offset_ttheta) if experiment.setup.is_attribute("offset_ttheta") else 0.
    ttheta = numpy.array(experiment.pd_meas.ttheta, dtype=float)
    step = float(numpy.median(numpy.diff(ttheta)))
    blend = numpy.zeros(0)
    if take_phase_crystals(rcif_object, experiment):
        rhochi_no_refinement(rcif_object)
        position = numpy.array(sorted(position for position, _, _ in experiment.take_unexplained_peaks()))
        kind = "unexplained"
    else:
        ttheta, y_obs, sigma, y_bkg = take_measured_pattern(experiment)
        peak = numpy.array([position for position, _ in
                            find_pattern_peaks(ttheta, y_obs, sigma, y_bkg, min_sigma=MIN_LINE_SIGMA)])
        flag = flag_single_peaks(peak, calc_peak_widths(ttheta, y_obs, y_bkg, peak)) if peak.size \
            else numpy.zeros(0, dtype=bool)
        position, blend = peak[flag] - offset, peak[~flag] - offset
        kind = "all"
    position = position[:N_MAX_LINES]
    tolerance = numpy.maximum(0.25 * experiment.take_peak_width(position + offset), 0.5 * step) \
        if position.size else numpy.zeros(0)
    return position, tolerance, kind, blend[blend <= position.max()] if position.size else blend


def index_powder_pattern(rcif_object: GlobalN) -> str:
    """Find the unit cell from the peaks of a powder pattern (indexing).

    The peaks of the first 1D powder experiment (unpolarized or polarized:
    the sum of up and down) are indexed: its single peaks (above the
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

    Returns
    -------
    str
        Markdown table of the cells.
    """
    l_pd = [item for item in rcif_object.items if isinstance(item, Pd)]
    if not l_pd:
        raise CrysPyError("Indexing needs a 1D powder experiment (pd).")
    experiment = l_pd[0]
    position, tolerance, kind, blend = take_lines(rcif_object, experiment)
    s_lines = "the peaks its model does not explain" if kind == "unexplained" else "its single peaks"
    if position.size < 4:
        return (f"# Indexing of {experiment.data_name}\n\nOnly {position.size} lines in {s_lines}: at least 4 "
                "are needed (measure a wider range or find the peaks of the impurity by eye).")
    l_cell = index_powder_lines(position, float(experiment.setup.wavelength), tolerance)
    D_LAST_INDEXING[id(rcif_object)] = {"object": weakref.ref(rcif_object), "cells": l_cell,
                                        "experiment": experiment.data_name}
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
    ls_out += ["", "| Rank | System | Lattice | a, b, c (Å) | alpha, beta, gamma (°) | Volume (Å^3) | M20 | "
               "Lines indexed |", "|---|---|---|---|---|---|---|---|"]
    for rank, d_cell in enumerate(l_cell, start=1):
        cell = d_cell["cell"]
        ls_out.append(f"| {rank} | {d_cell['system']} | {d_cell['centring']} | "
                      f"{cell[0]:.4f}, {cell[1]:.4f}, {cell[2]:.4f} | "
                      f"{cell[3]:.2f}, {cell[4]:.2f}, {cell[5]:.2f} | {d_cell['volume']:.1f} | "
                      f"{d_cell['m20']:.1f} | {d_cell['n_indexed']} of {d_cell['n_line']} |")
    ls_out += ["", "M20 above 10 with all lines indexed: usually the right cell; a cell of the same lines with "
               "a much larger volume is a super-cell. Add one with add_indexed_phase (rank), then refine it by "
               "profile matching."]
    return "\n".join(ls_out)


def add_indexed_phase(rcif_object: GlobalN, rank: int = 1) -> str:
    """Add the phase of a cell of the last indexing to the powder experiment.

    A new crystal with the cell of the row of index_powder_pattern and the
    space group of its lattice without other extinctions (P m -3 m, F m -3 m,
    I 4/m m m, R -3 m, C m m m, P 1 2/m 1, ...) is added to the object and to
    the phases of the experiment, for the profile matching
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
    l_name = [item.data_name.lower() for item in rcif_object.items if isinstance(item, Crystal)]
    name = next(f"phase_{number}" for number in range(1, 1000) if f"phase_{number}" not in l_name)
    a, b, c, alpha, beta, gamma = (float(value) for value in d_cell["cell"])
    space_group = D_SPACE_GROUP[d_cell["system"], d_cell["centring"]]
    text = (f"global_\n\ndata_{name}\n_space_group_name_H-M_alt '{space_group}'\n"
            f"_cell_length_a {a:.5f}\n_cell_length_b {b:.5f}\n_cell_length_c {c:.5f}\n"
            f"_cell_angle_alpha {alpha:.3f}\n_cell_angle_beta {beta:.3f}\n_cell_angle_gamma {gamma:.3f}\n"
            "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n"
            "_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_adp_type\n_atom_site_B_iso_or_equiv\n"
            "X1 H 0 0 0 0 Biso 0\n")
    crystal = str_to_globaln(text).items[0]
    rcif_object.add_items([crystal])
    experiment = next(item for item in rcif_object.items
                      if isinstance(item, Pd) and item.data_name == d_indexing["experiment"])
    experiment.phase.items.append(Phase(label=name, scale=1., igsize=0.))
    del D_LAST_INDEXING[id(rcif_object)]
    return (f"The phase {name} ({d_cell['system']}, {space_group}, a = {a:.4f}, b = {b:.4f}, "
            f"c = {c:.4f} Å, alpha = {alpha:.2f}, beta = {beta:.2f}, gamma = {gamma:.2f}°) is added to "
            f"{experiment.data_name}. Refine it by profile matching (rhochi_profile_matching): the zero shift, "
            "the cell, the background and the peak shape.")
