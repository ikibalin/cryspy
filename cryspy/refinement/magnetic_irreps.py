"""Choice of the magnetic representation of a propagation vector by the data.

For every irreducible representation of the group of k (and every mode of
the multidimensional ones) a copy of the object gets the propagation vector
(Crystal.add_propagation_vector), its Fourier components are refined against
the experiments of the object and the chi_sq values are compared, as the
representation analysis of SARAh, BasIreps or ISODISTORT followed by a
refinement of every model (FullProf, Jana2020).
"""
import copy
import logging
import warnings
import weakref
from fractions import Fraction

import numpy

from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.functions.magnetic_k import (
    add_magnetic_scattering,
    classify_moment_modulation,
    form_irrep_name,
    split_labels,
    take_k_group,
    take_model_candidates,
    take_parent_space_group,
)
from cryspy.exceptions import CrysPyError
from cryspy.io.cryspy_objects import str_to_globaln
from cryspy.model.crystal import Crystal
from cryspy.numerics.agreement_factors import calc_agreement_factors
from cryspy.numerics.crystallography.magnetic_k_symmetry import (
    flag_centring_forbidden,
    snap_k_vector,
    take_centring_k,
)
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_sthovl_by_ttheta, calc_ttheta_by_sthovl
from cryspy.refinement.by_dictionary import (
    rhochi_rietveld_refinement_by_dictionary,
)
from cryspy.refinement.rhochi import rhochi_no_refinement

logger = logging.getLogger(__name__)
# {id of an object: its last ranking of representations (rhochi_keep_ranked_magnetic_model)}
D_LAST_RANKING = {}


def take_crystal(rcif_object: GlobalN, crystal_name: str = "") -> Crystal:
    """The crystal named ``crystal_name`` (data name without 'crystal_'),
    or the only crystal of the object."""
    l_crystal = [item for item in rcif_object.items if isinstance(item, Crystal)]
    if crystal_name:
        l_crystal = [item for item in l_crystal
                     if item.data_name.lower() == crystal_name.strip().lower()]
    if len(l_crystal) != 1:
        names = [item.data_name for item in rcif_object.items if isinstance(item, Crystal)]
        raise CrysPyError(
            f"Give the name of the crystal ({', '.join(names) or 'no crystals'}).")
    return l_crystal[0]


def take_moment_ranges(crystal: Crystal) -> dict:
    """{label: (smallest, largest |M| over the cells and the atoms of the
    orbit in μB, kind of modulation)} of the magnetic atoms."""
    from cryspy.numerics.scattering.structure_factor_magnetic_k import (
        calc_moment_modulation_by_dictionary,
    )
    with warnings.catch_warnings():
        # symmform and gauge warnings were given by the refinement already
        warnings.simplefilter("ignore")
        dict_crystal = crystal.get_dictionary()
    modulation = calc_moment_modulation_by_dictionary(dict_crystal)
    k_entry = numpy.asarray(modulation["k_vector"], dtype=float)
    d_range = {}
    for i_atom, label in enumerate(modulation["label"]):
        k_vector = k_entry if k_entry.ndim == 1 else k_entry[:, i_atom]
        moment_min, moment_max, kind = classify_moment_modulation(
            modulation["amplitude"][:, i_atom], k_vector,
            dict_crystal["unit_cell_parameters"])
        if label in d_range:
            old_min, old_max, old_kind = d_range[label]
            moment_min, moment_max = min(old_min, moment_min), max(old_max, moment_max)
            kind = old_kind if old_kind == kind else "mixed"
        d_range[label] = (moment_min, moment_max, kind)
    return d_range


def add_domains_to_experiments(rcif_object: GlobalN, crystal: Crystal) -> int:
    """Magnetic domains of the crystal (equal fractions, not refined) in
    every single-crystal experiment of its phase; the number of domains."""
    from cryspy.cif.functions.magnetic_k import (
        calc_magnetic_domain_matrices,
    )
    from cryspy.model.diffrn import Diffrn
    n_domain = int(calc_magnetic_domain_matrices(crystal).shape[1])
    if n_domain < 2:
        return n_domain
    for item in rcif_object.items:
        if isinstance(item, Diffrn) and item.is_attribute("phase") and \
                str(item.phase.label).lower() == crystal.data_name.lower():
            item.define_magnetic_domains(crystal, flag_refine=False)
    return n_domain


def is_satellite_of_k(index_hkl, k_vector, tolerance: float = 1e-4, centring_shift=None):
    """Reflections (3, n) that are satellites H = h ± k of k (h integer, H
    not). An integer k that breaks the centring of the lattice
    (centring_shift given) has its satellites at the integer indices the
    centring forbids: h is then a vector of the reciprocal lattice of the
    centred cell. A fractional k keeps h integer, so that the satellites of
    the other arms of its star (magnetic domains) count too."""
    index_hkl = numpy.asarray(index_hkl, dtype=float)
    k_vector = numpy.asarray(k_vector, dtype=float)[:, numpy.newaxis]
    flag_integer_k = bool(numpy.all(numpy.abs(k_vector - numpy.round(k_vector)) < tolerance))
    shift = centring_shift if (centring_shift is not None and flag_integer_k) else [(0., 0., 0.)]

    def is_lattice(vectors):
        flag_integer = numpy.all(numpy.abs(vectors - numpy.round(vectors)) < tolerance, axis=0)
        return flag_integer & ~flag_centring_forbidden(vectors, shift, tolerance)

    flag = numpy.zeros(index_hkl.shape[1], dtype=bool)
    for sign in (1., -1.):
        flag |= is_lattice(index_hkl - sign * k_vector)
    return flag & ~is_lattice(index_hkl)


def calc_satellite_agreement(rcif_object: GlobalN, k_vector):
    """R_F2 = sum |I_obs - I_calc| / sum I_obs, chi_sq/n and the number of
    the satellites of k measured in the single-crystal intensity
    experiments (excluded reflections are left out); (None, None, 0)
    without them."""
    from cryspy.model.diffrn import Diffrn
    l_crystal = [item for item in rcif_object.items if isinstance(item, Crystal)]
    centring_shift = take_centring_shift(l_crystal[0]) if len(l_crystal) == 1 else None
    l_obs, l_sigma, l_calc = [], [], []
    for item in rcif_object.items:
        if not (isinstance(item, Diffrn) and item.is_attribute("diffrn_refln")):
            continue
        refln = item.diffrn_refln
        if not (refln.is_attribute("intensity") and refln.is_attribute("intensity_calc")):
            continue
        index_hkl = numpy.array([refln.index_h, refln.index_k, refln.index_l], dtype=float)
        flag = is_satellite_of_k(index_hkl, k_vector, centring_shift=centring_shift)
        if refln.is_attribute("excluded"):
            flag &= numpy.logical_not(numpy.array(refln.excluded, dtype=bool))
        l_obs.append(numpy.array(refln.intensity, dtype=float)[flag])
        l_sigma.append(numpy.array(refln.intensity_sigma, dtype=float)[flag])
        l_calc.append(numpy.array(refln.intensity_calc, dtype=float)[flag])
    if not l_obs or sum(array.size for array in l_obs) == 0:
        return None, None, 0
    d_factor = calc_agreement_factors(numpy.concatenate(l_obs), numpy.concatenate(l_sigma),
                                      numpy.concatenate(l_calc))
    if d_factor["n_point"] == 0 or not numpy.isfinite(d_factor["r_p"]):
        return None, None, 0
    return float(d_factor["r_p"]), float(d_factor["chi_sq_per_n"]), int(d_factor["n_point"])


def refine_representation(rcif_object: GlobalN, crystal_name: str, k_vector,  # noqa: PLR0913
                          magnetic_atoms: str, number, mode, moment: float,
                          use_minus_k_operations: bool, magnetic_ion: str = "",
                          lande: float = 0., with_domains: bool = True) -> dict:
    """Copy of the object with the representation Γ<number> (mode) of k
    (number may be '1,2' for a superposition of one-dimensional ones), its
    Fourier components refined; chi_sq, n_point, the number of free
    parameters, the moment ranges, R_F2 of the satellites of k and the
    number of magnetic domains given to the single-crystal experiments."""
    # a copy through the rcif text: GlobalN cannot be deep-copied
    obj = str_to_globaln(rcif_object.to_cif())
    crystal = take_crystal(obj, crystal_name)
    crystal.add_propagation_vector(
        float(k_vector[0]), float(k_vector[1]), float(k_vector[2]), magnetic_atoms,
        str(number), moment, use_minus_k_operations, mode or 1, magnetic_ion, lande)
    # only the Fourier components: the nuclear structure, the scale and the
    # extinction stay those of the paramagnetic refinement, so that all
    # representations are compared on the same model and the nuclear fit of
    # a kept row stays (the satellites have the scale of the nuclear reflections)
    obj.fix_variables()
    for item in crystal.atom_site_moment_fourier.items:
        item.cos_refinement, item.sin_refinement = True, True
    n_domain = add_domains_to_experiments(obj, crystal) if with_domains else 1
    with warnings.catch_warnings():
        # the Fourier components the data cannot define are fixed with a
        # warning per representation; the table gives the free ones
        warnings.simplefilter("ignore")
        obj_dict = obj.get_dictionary()
        _, parameter_name, _, _ = rhochi_rietveld_refinement_by_dictionary(obj_dict)
        obj.take_parameters_from_dictionary(obj_dict, l_parameter_name=parameter_name,
                                            l_sigma=None)
        d_out = rhochi_no_refinement(obj)
    n_fourier = sum(1 for name in parameter_name if "atom_fourier" in str(name))
    r_satellite, chi_sq_satellite, n_satellite = calc_satellite_agreement(obj, k_vector)
    return {"object": obj, "chi_sq": float(d_out["chi_sq"]),
            "n_point": int(d_out["n_point"]), "n_fourier": n_fourier,
            "n_parameter": len(parameter_name),
            "moments": take_moment_ranges(crystal),
            "r_satellite": r_satellite, "chi_sq_per_n_satellite": chi_sq_satellite,
            "n_satellite": n_satellite, "n_domain": n_domain}


# models fit equally well when chi_sq/n differs by less than 5 % of the best
# one or by less than 0.05 (data fitted within the sigmas)
CHI_SQ_SIMILAR = 0.05


def take_recommended_row(l_row: list) -> dict:
    """The row with the fewest Fourier parameters among those whose chi_sq/n
    (take_compared_chi_sq) is within CHI_SQ_SIMILAR (relative, or absolute
    near a perfect fit) of the best one (rows sorted by it): more
    parameters always fit a little better by themselves."""
    limit = take_compared_chi_sq(l_row[0]) * (1. + CHI_SQ_SIMILAR) + CHI_SQ_SIMILAR
    l_similar = [row for row in l_row if take_compared_chi_sq(row) <= limit]
    return min(l_similar, key=lambda row: (row["n_fourier"], take_compared_chi_sq(row)))


def take_compared_chi_sq(row: dict) -> float:
    """chi_sq/n the representations are compared by: of the satellites of k
    measured on single crystals (only they change with the moments of k:
    the nuclear reflections and the satellites of another k add the same
    to every row), else of all the points (a powder has no separate
    satellites)."""
    if row["chi_sq_per_n_satellite"] is not None:
        return row["chi_sq_per_n_satellite"]
    return row["chi_sq"] / max(row["n_point"], 1)


def take_rank_candidates(k_group: dict, k_vector, try_superpositions: bool) -> list:
    """(model number, irrep text, mode) of every candidate, numbered as in
    Crystal.report_magnetic_models (take_model_candidates)."""
    return [(i_model + 1, irrep, mode) for i_model, (irrep, mode) in enumerate(
        take_model_candidates(k_group, k_vector, try_superpositions))]


def rhochi_rank_magnetic_representations(  # noqa: C901, PLR0912, PLR0913, PLR0915
        rcif_object: GlobalN, k_1: float, k_2: float, k_3: float,
        magnetic_atoms: str, moment: float = 1.0, crystal_name: str = "",
        use_minus_k_operations: bool = True,
        magnetic_ion: str = "", lande: float = 0.0, with_domains: bool = True,
        try_superpositions: bool = True) -> str:
    """Refine the magnetic structure of every representation of k and compare chi_sq.

    The paramagnetic crystal (space_group, fitted to the nuclear data) gets
    the propagation vector k with every one-dimensional irreducible
    representation of the group of k and with every mode (isotropy
    subgroup) of the multidimensional ones, as add_propagation_vector does,
    in a copy of the object. The Fourier components (cos and sin) of the
    magnetic atoms allowed by the representation are refined against all
    experiments of the object (powder patterns, single-crystal intensities
    with fractional indices of the satellites, flip ratios); all the other
    parameters are fixed: the nuclear structure, the scale (the satellites
    have the scale of the nuclear reflections) and the extinction stay those
    of the paramagnetic refinement, the same for every representation. Single-crystal experiments of the crystal get
    its magnetic domains with equal fractions (with_domains), as
    Diffrn.define_magnetic_domains does: the arms of the star of k and the
    orientation domains change the satellites seen by the data. With
    try_superpositions the sums of two one-dimensional representations
    (irrep '1,2': cycloids, helices, canted structures) are refined too.
    The table lists chi_sq/n of all experiments, R_F2 of the satellites of
    this k only (independent of the satellites of other propagation
    vectors), the number of the refined Fourier components and the moment
    ranges, the best first. A crystal with a propagation vector already
    gets k as a second one (multi-k, see add_propagation_vector). The
    object is not changed: rhochi_keep_ranked_magnetic_model gives it the
    refined model of a row of the table.

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the crystal and the experiments.
    k_1 : float
        First component of the propagation vector (reciprocal lattice units).
    k_2 : float
        Second component of the propagation vector (reciprocal lattice units).
    k_3 : float
        Third component of the propagation vector (reciprocal lattice units).
    magnetic_atoms : str
        Labels of the magnetic atoms: separated by commas, as Fe1, Fe2.
    moment : float
        Start moment of the magnetic atoms, μB (not zero: the intensities
        of the satellites do not change at zero moment to first order).
    crystal_name : str
        Name of the crystal; empty when the object has one crystal.
    use_minus_k_operations : bool
        Add the operations mapping k to -k when the representation allows it.
    magnetic_ion : str
        Magnetic ion of the form factor (as Tb3+) for the magnetic atoms
        without atom_site_scat; empty takes the type_symbol of the atom
        when it has a charge.
    lande : float
        Lande factor of these atoms; 0 takes g_J of Hund's rules for a 4f
        ion and 2 otherwise.
    with_domains : bool
        Magnetic domains of every model in the single-crystal experiments
        (equal fractions).
    try_superpositions : bool
        Sums of two one-dimensional representations refined as well.

    Returns
    -------
    str
        Markdown table of the representations, the best first.
    """
    if abs(moment) < 1e-6:
        raise CrysPyError("Give a start moment (μB) that is not zero.")
    crystal = take_crystal(rcif_object, crystal_name)
    crystal_name = crystal.data_name
    k_vector, l_note = snap_k_vector([k_1, k_2, k_3])
    # the form factor every model gets: the Lande factor taken for lande 0 is shown
    l_scat_added = add_magnetic_scattering(
        copy.deepcopy(crystal), split_labels(magnetic_atoms), magnetic_ion, lande)
    l_candidate = take_rank_candidates(
        crystal.take_group_of_k(k_vector), k_vector, try_superpositions)
    l_row, l_fail = [], []
    for model, number, mode in l_candidate:
        name = form_irrep_name(number.split(","), mode)
        logger.info(f"Refinement of {name}.")
        try:
            d_res = refine_representation(
                rcif_object, crystal_name, k_vector, magnetic_atoms, number, mode,
                moment, use_minus_k_operations, magnetic_ion, lande, with_domains)
        except CrysPyError as error:
            l_fail.append(f"- {name}: {str(error).splitlines()[0]}")
            continue
        d_res["name"], d_res["number"], d_res["mode"] = name, number, mode
        d_res["model"] = model
        l_row.append(d_res)
    if not l_row:
        raise CrysPyError("No representation could be refined:\n" + "\n".join(l_fail))
    l_row.sort(key=take_compared_chi_sq)
    flag_satellite = all(row["chi_sq_per_n_satellite"] is not None for row in l_row)

    k_text = ", ".join(f"{float(value):g}" for value in k_vector)
    ls_out = [f"# Representations of k = ({k_text}) refined against the data", ""]
    if l_note:
        ls_out += ["k is taken as commensurate: " + ", ".join(l_note) + ".", ""]
    if l_scat_added:
        ls_out += ["Magnetic form factor of every model (atom_site_scat): "
                   + "; ".join(l_scat_added) + ".", ""]
    s_chi_sq = "chi_sq/n satellites of k" if flag_satellite else "chi_sq/n all points"
    ls_out += [f"| Rank | Model | Representation | {s_chi_sq} | R_F2 satellites of k "
               "| Fourier parameters | Domains | Moments (μB) |",
               "|---|---|---|---|---|---|---|---|"]
    for i_row, row in enumerate(l_row):
        text_moment = "; ".join(
            f"{label} {low:.2f}–{high:.2f} {kind}"
            for label, (low, high, kind) in row["moments"].items())
        text_r = "–" if row["r_satellite"] is None else f"{100. * row['r_satellite']:.1f} %"
        ls_out.append(
            f"| {i_row + 1} | {row['model']} | {row['name']} | {take_compared_chi_sq(row):.3f} "
            f"| {text_r} | {row['n_fourier']} | {row['n_domain']} | {text_moment} |")
    n_satellite = l_row[0]["n_satellite"]
    if flag_satellite:
        ls_out += ["", "chi_sq/n and R_F2 are those of the satellites of k measured on single "
                   "crystals: only they change with the moments of k (the nuclear reflections "
                   "and the satellites of another k add the same to every row)."]
    else:
        ls_out += ["", "chi_sq/n is that of all the points: the data have no single-crystal "
                   "satellites of k to compare the representations by."]
    ls_out += ["", f"n = {l_row[0]['n_point']} points, {n_satellite} satellites of k in the "
               "single-crystal experiments. A representation with more Fourier "
               "parameters fits better by itself: prefer it only when chi_sq/n is clearly "
               "lower. The moments are the range of one wave; with several propagation "
               "vectors report_magnetic_moments gives the total moment, which should stay "
               "below g·J of the free ion. Every model starts from one start moment; a model "
               "far from the minimum can be tried again with add_propagation_vector and a "
               "refinement."]
    if any(row["mode"] is not None for row in l_row):
        ls_out += ["", "Γn mode m: representation Γn has dimension 2 or more, so its "
                   "Fourier components are a combination of several basis functions; mode m "
                   "is one isotropy subgroup (direction of the order parameter in the space "
                   "of Γn, numbered as in report_irreps_of_k, mode 1 keeps the most "
                   "symmetry). The other directions of the same mode are its magnetic "
                   "domains."]
    if l_fail:
        ls_out += ["", "Not refined:"] + l_fail
    best = take_recommended_row(l_row)
    rank_best = l_row.index(best) + 1
    if best is not l_row[0]:
        ls_out += ["", f"Recommended: {best['name']} (rank {rank_best}, {best['n_fourier']} "
                   f"Fourier parameters instead of {l_row[0]['n_fourier']}): its chi_sq/n is "
                   f"within {100. * CHI_SQ_SIMILAR:.0f} % of the best, so the simpler model "
                   f"is preferred."]
    else:
        ls_out += ["", f"Recommended: {best['name']} (rank 1), the best chi_sq/n."]
    # the refined models of the rows: rhochi_keep_ranked_magnetic_model keeps one later
    D_LAST_RANKING[id(rcif_object)] = {"object": weakref.ref(rcif_object), "rows": l_row,
                                       "crystal_name": crystal_name, "with_domains": with_domains}
    ls_out += ["", f"The object is not changed: rhochi_keep_ranked_magnetic_model with the rank of "
               f"a row (rank {rank_best} is recommended) gives the object that refined model with "
               "its magnetic domains, as in the table."]
    return "\n".join(ls_out)


def keep_ranked_row(rcif_object: GlobalN, crystal_name: str, kept: dict, rank: int,
                    with_domains: bool) -> str:
    """Replace the crystal of the object by the refined crystal of a row of
    the ranking and the single-crystal experiments by those with its
    magnetic domains; the text that says so."""
    crystal = take_crystal(rcif_object, crystal_name)
    i_item = rcif_object.items.index(crystal)
    rcif_object.items[i_item] = take_crystal(kept["object"], crystal_name)
    text_domain = ""
    if kept["n_domain"] > 1 and with_domains:
        # the experiments keep the magnetic domains the model was refined with
        from cryspy.model.diffrn import Diffrn
        d_kept = {item.data_name: item for item in kept["object"].items
                  if isinstance(item, Diffrn)}
        for i_item, item in enumerate(rcif_object.items):
            if isinstance(item, Diffrn) and item.data_name in d_kept:
                rcif_object.items[i_item] = d_kept[item.data_name]
        text_domain = f" The single-crystal experiments have its {kept['n_domain']} " \
            "magnetic domains (equal fractions)."
    return (f"The crystal now has k with {kept['name']} (rank {rank}), refined: the object gives "
            f"the chi_sq/n and R_F2 of the table.{text_domain} Another row is kept by "
            "rhochi_keep_ranked_magnetic_model, or by add_propagation_vector on the paramagnetic crystal.")


def rhochi_keep_ranked_magnetic_model(rcif_object: GlobalN, rank: int) -> str:
    """Apply the chosen magnetic structure of the ranking table to the crystal.

    Applies (keeps) the recommended or chosen representation of the last
    ranking of the magnetic representations of k: the crystal of the object
    is replaced by the crystal refined for this row by
    rhochi_rank_magnetic_representations, with its Fourier components
    (magnetic moments), and the single-crystal experiments get its magnetic
    domains, so that the object gives the chi_sq/n and R_F2 of the table. Nothing is refined
    again; the ranking is the last one of this object in this session (the
    crystal and the experiments are those of the ranking).

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the crystal and the experiments.
    rank : int
        Rank of the chosen row of the table (1 is the best chi_sq/n).

    Returns
    -------
    str
        What is kept.
    """
    d_ranking = D_LAST_RANKING.get(id(rcif_object))
    if d_ranking is None or d_ranking["object"]() is not rcif_object:
        raise CrysPyError("No ranking of the representations of this object: run "
                          "rhochi_rank_magnetic_representations first.")
    l_row = d_ranking["rows"]
    rank = int(rank)
    if not 1 <= rank <= len(l_row):
        raise CrysPyError(f"rank must be from 1 to {len(l_row)} (the rows of the last ranking).")
    del D_LAST_RANKING[id(rcif_object)]  # its crystal and experiments are those of the object now
    return keep_ranked_row(rcif_object, d_ranking["crystal_name"], l_row[rank - 1], rank,
                           d_ranking["with_domains"])


def take_canonical_k(fraction, tolerance: float = 1e-4, centring_shift=None):
    """The propagation vector of a satellite as k or -k reduced to [0, 1):
    the one of the two that is lexicographically smaller, so that h + k
    and h - k give the same k. An integer k that breaks the centring of the
    lattice (centring_shift given) is its class of take_centring_k."""
    vector = numpy.asarray(fraction, dtype=float)
    if centring_shift is not None and numpy.all(numpy.abs(vector - numpy.round(vector)) < tolerance):
        return tuple(float(value) for value in take_centring_k(vector[:, numpy.newaxis], centring_shift)[:, 0])
    l_k = []
    for sign in (1., -1.):
        k_vector = numpy.mod(sign * numpy.asarray(fraction, dtype=float), 1.)
        k_vector[numpy.abs(k_vector - 1.) < tolerance] = 0.
        k_vector[numpy.abs(k_vector) < tolerance] = 0.
        l_k.append(tuple(float(value) for value in numpy.round(k_vector, 4)))
    return min(l_k)


def take_propagation_vectors(rcif_object: GlobalN) -> dict:
    """Propagation vectors of the measured satellites (see
    find_propagation_vectors) as data.

    Returns
    -------
    dict
        "vectors": [{"k" (tuple of 3 floats, snapped to fractions),
        "n_satellite", "experiments" ({name: (count, summed intensity)}),
        "point" (label of the special point of the Brillouin zone of the
        only crystal, see name_special_k_point; '' if none)}],
        the vector with more satellites first (reflections with integer
        indices forbidden by the centring of the lattice are satellites of
        a k that breaks the centring, take_centring_k); "n_integer"
        (reflections with integer indices the centring allows);
        "n_centring_forbidden" (those it forbids); "experiments" (names of
        the single-crystal experiments with reflections).
    """
    from cryspy.model.diffrn import Diffrn
    d_k, l_experiment, n_integer, n_forbidden = {}, [], 0, 0
    l_crystal = [item for item in rcif_object.items if isinstance(item, Crystal)]
    crystal = l_crystal[0] if len(l_crystal) == 1 else None
    centring_shift = take_centring_shift(crystal)
    for item in rcif_object.items:
        if not (isinstance(item, Diffrn) and item.is_attribute("diffrn_refln")):
            continue
        refln = item.diffrn_refln
        index_hkl = numpy.array([refln.index_h, refln.index_k, refln.index_l], dtype=float)
        if refln.is_attribute("intensity"):
            intensity = numpy.array(refln.intensity, dtype=float)
        else:
            intensity = numpy.full(index_hkl.shape[1], numpy.nan)
        flag_fractional = numpy.any(numpy.abs(index_hkl - numpy.round(index_hkl)) > 1e-4, axis=0)
        # integer indices forbidden by the centring: satellites of a k that breaks it
        flag_forbidden = flag_centring_forbidden(index_hkl, centring_shift)
        k_centring = take_centring_k(index_hkl, centring_shift)
        n_integer += int((~flag_fractional & ~flag_forbidden).sum())
        n_forbidden += int(flag_forbidden.sum())
        l_experiment.append(item.data_name)
        flag_satellite = flag_fractional | flag_forbidden
        for hkl, k_hkl, value in zip(index_hkl[:, flag_satellite].transpose(),
                                     k_centring[:, flag_satellite].transpose(), intensity[flag_satellite]):
            key = take_canonical_k(hkl - numpy.round(hkl)) if numpy.any(
                numpy.abs(hkl - numpy.round(hkl)) > 1e-4) else tuple(float(value) for value in k_hkl)
            d_exp = d_k.setdefault(key, {})
            count, total = d_exp.get(item.data_name, (0, 0.))
            d_exp[item.data_name] = (count + 1, total + (0. if numpy.isnan(value) else value))
    if not l_experiment:
        d_powder = take_powder_propagation_vectors(rcif_object)
        if d_powder is not None:
            return d_powder
        raise CrysPyError("The object has no single-crystal experiments with reflections and no 1D powder "
                          "experiment.")
    l_key = sorted(d_k, key=lambda key: -sum(count for count, _ in d_k[key].values()))
    l_vector = []
    for key in l_key:
        k_vector = snap_k_vector(list(key))[0]
        l_vector.append({"k": tuple(float(value) for value in k_vector),
                         "n_satellite": sum(count for count, _ in d_k[key].values()),
                         "experiments": d_k[key],
                         "point": "" if crystal is None else name_special_k_point(crystal, k_vector)})
    return {"vectors": l_vector, "n_integer": n_integer, "n_centring_forbidden": n_forbidden,
            "experiments": l_experiment}


def take_phase_crystal(rcif_object: GlobalN, experiment) -> Crystal | None:
    """The crystal of the first phase of a powder experiment."""
    name = str(experiment.phase.items[0].label).lower()
    for item in rcif_object.items:
        if isinstance(item, Crystal) and item.data_name.lower() == name:
            return item
    return None


def take_powder_propagation_vectors(rcif_object: GlobalN) -> dict | None:
    """Propagation vectors that explain the peaks of the 1D powder patterns
    the model does not explain (Pd.take_unexplained_peaks after a
    calculation), as take_propagation_vectors gives them; None without a
    1D powder experiment.

    The candidates (powder_k_search.rank_k_candidates) are k = 0 at the
    reflections of the centred lattice the space group forbids and the
    commensurate vectors with components 0, 1/4, 1/3, 1/2; the tolerance is
    a quarter of the peak width (at least half a step); only the vectors
    significant against the chance among all candidates are given. "n_satellite" is the number of the peaks explained,
    "n_chance" those expected by chance; "unexplained" lists the peaks
    {experiment: [(2theta, height in sigma)]}.
    """
    from cryspy.model.pd import Pd
    from cryspy.numerics.profiles.powder_k_search import rank_k_candidates
    from cryspy.refinement.stages.phase import calc_index_hkl_multiplicity_for_phase
    l_pd = [item for item in rcif_object.items if isinstance(item, Pd)]
    if not l_pd:
        return None
    rhochi_no_refinement(rcif_object)
    d_k, d_unexplained, d_forbidden = {}, {}, {}
    for experiment in l_pd:
        crystal = take_phase_crystal(rcif_object, experiment)
        l_peak = experiment.take_unexplained_peaks() if experiment.is_attribute("pd_proc") else []
        d_unexplained[experiment.data_name] = [(position, height) for position, height, _ in l_peak]
        if crystal is None or not l_peak:
            continue
        ttheta = numpy.array(experiment.pd_proc.ttheta, dtype=float)
        ttheta_range = (float(ttheta.min()), float(ttheta.max()))
        step = float(numpy.median(numpy.diff(ttheta)))
        peak_ttheta = numpy.array([position for position, _, _ in l_peak])
        # the top of a parabola gives the position to a fraction of the width and of the step
        tolerance = numpy.maximum(numpy.array([0.25 * fwhm for _, _, fwhm in l_peak]), 0.5 * step)
        wavelength = float(experiment.setup.wavelength)
        unit_cell_parameters = crystal.cell.get_unit_cell_parameters()
        centring_shift = take_centring_shift(crystal)
        sthovl_max = calc_sthovl_by_ttheta(numpy.radians(ttheta_range[1]), wavelength)
        # reflections of the centred lattice the space group forbids: satellites of k = 0
        index_lattice = calc_lattice_points_of_range(unit_cell_parameters, sthovl_max, centring_shift)
        # the reflections the nuclear structure allows (the screw axes and glide planes applied)
        index_allowed = calc_index_hkl_multiplicity_for_phase(
            dict(crystal.get_dictionary(), flag_only_nuclear=True), 0., sthovl_max, unit_cell_parameters)[0]
        ttheta_lattice = calc_ttheta_of_index(index_lattice, unit_cell_parameters, wavelength)
        ttheta_allowed = calc_ttheta_of_index(index_allowed, unit_cell_parameters, wavelength)
        forbidden = ttheta_lattice[numpy.min(numpy.abs(
            ttheta_lattice[:, numpy.newaxis] - ttheta_allowed[numpy.newaxis, :]), axis=1) > 1e-4] \
            if ttheta_allowed.size else ttheta_lattice
        # a single peak is never significant among all candidates, but a strong peak at a
        # reflection the space group forbids is worth naming (an induced or ordered moment, k = 0)
        d_forbidden[experiment.data_name] = find_forbidden_reflections_at_peaks(
            peak_ttheta, tolerance, index_lattice, ttheta_allowed, unit_cell_parameters, wavelength)
        for d_rank in rank_k_candidates(peak_ttheta, tolerance, unit_cell_parameters, wavelength, ttheta_range,
                                        centring_shift=centring_shift, forbidden_ttheta=forbidden):
            key = take_canonical_k(d_rank["k"])
            d_exp = d_k.setdefault(key, {"experiments": {}, "n_chance": 0., "score": 0.})
            height = float(sum(l_peak[i][1] for i in d_rank["matched"]))
            d_exp["experiments"][experiment.data_name] = (int(d_rank["matched"].size), height)
            d_exp["n_chance"] += d_rank["n_chance"]
            d_exp["score"] += d_rank["score"]
    crystal = take_phase_crystal(rcif_object, l_pd[0])
    l_vector = []
    for key in sorted(d_k, key=lambda key: -d_k[key]["score"]):
        k_vector = snap_k_vector(list(key))[0]
        l_vector.append({"k": tuple(float(value) for value in k_vector),
                         "n_satellite": sum(count for count, _ in d_k[key]["experiments"].values()),
                         "n_chance": d_k[key]["n_chance"], "experiments": d_k[key]["experiments"],
                         "point": "" if crystal is None else name_special_k_point(crystal, k_vector)})
    return {"vectors": l_vector, "n_integer": 0, "n_centring_forbidden": 0,
            "experiments": [experiment.data_name for experiment in l_pd], "powder": True,
            "unexplained": d_unexplained, "forbidden": d_forbidden}


def find_forbidden_reflections_at_peaks(peak_ttheta, tolerance, index_lattice, ttheta_allowed,
                                        unit_cell_parameters, wavelength: float) -> list[tuple]:
    """(2theta of the peak, (h, k, l)) of the peaks within tolerance of a
    reflection of the centred lattice that the space group forbids (and no
    allowed reflection has the same 2theta).

    peak_ttheta (n_peak,) and tolerance (n_peak,) in degrees; index_lattice
    (3, n) of the centred lattice; ttheta_allowed: 2theta of the allowed
    reflections, degrees; unit_cell_parameters: a, b, c (Å), angles
    (radians); wavelength in Å."""
    if numpy.size(index_lattice) == 0:
        return []
    from cryspy.numerics.crystallography.unit_cell import calc_sthovl_by_unit_cell_parameters
    index_lattice = numpy.asarray(index_lattice, dtype=float)
    sthovl = calc_sthovl_by_unit_cell_parameters(index_lattice, unit_cell_parameters)[0]
    flag = wavelength * sthovl < 1.
    index_lattice = index_lattice[:, flag]
    ttheta = numpy.degrees(calc_ttheta_by_sthovl(sthovl[flag], wavelength))
    if numpy.size(ttheta_allowed) > 0:
        flag_forbidden = numpy.min(numpy.abs(ttheta[:, numpy.newaxis] - numpy.asarray(ttheta_allowed)[
            numpy.newaxis, :]), axis=1) > 1e-4
        index_lattice, ttheta = index_lattice[:, flag_forbidden], ttheta[flag_forbidden]
    l_out = []
    for position, width in zip(numpy.atleast_1d(peak_ttheta), numpy.atleast_1d(tolerance)):
        ind = numpy.flatnonzero(numpy.abs(ttheta - position) <= width)
        if ind.size == 0:
            continue
        # of the equivalent indices the one with the largest components first, as (2, 0, 0)
        best = ind[numpy.lexsort(-index_lattice[::-1, ind])[0]]
        l_out.append((float(position), tuple(int(round(value)) for value in index_lattice[:, best])))
    return l_out


def form_powder_propagation_text(rcif_object: GlobalN, d_found: dict) -> str:
    """Markdown of the propagation vectors of the peaks of the powder
    patterns the model does not explain (take_powder_propagation_vectors)."""
    from cryspy.cif.functions.magnetic_ions import guess_magnetic_atoms
    from cryspy.model.pd import Pd
    ls_out = ["# Propagation vectors of the unexplained powder peaks", ""]
    l_peak_text = [f"{name}: " + ", ".join(f"{position:.3f}° ({height:.0f} sigma)" for position, height in l_peak)
                   for name, l_peak in d_found["unexplained"].items() if l_peak]
    if not l_peak_text:
        ls_out.append("The model explains every peak of the powder patterns (no measured peak above the "
                      "calculated pattern by 5 sigma where the model has none): nothing to search.")
        return "\n".join(ls_out)
    ls_out += ["Peaks the model does not explain (2theta corrected for the zero shift):"]
    ls_out += [f"- {text}" for text in l_peak_text]
    ls_out.append("")
    d_forbidden = d_found.get("forbidden", {})
    ls_out.extend(form_forbidden_peak_lines(rcif_object, d_forbidden))
    if not d_found["vectors"]:
        n_peak = sum(len(l_peak) for l_peak in d_found["unexplained"].values())
        n_forbidden = sum(len(l_peak) for l_peak in d_forbidden.values())
        if n_forbidden >= n_peak:
            return "\n".join(ls_out)
        s_other = "the other peaks" if n_forbidden > 0 else "them"
        ls_out.append(f"No commensurate propagation vector (components 0, 1/4, 1/3, 1/2) explains {s_other} "
                      "better than chance: an impurity phase, peaks not related to this cell, or an "
                      "incommensurate k. When nothing explains them and no change of the model is proposed, "
                      "exclude them from chi_sq (method exclude_unexplained_peaks of the experiment)"
                      + (", but not the peaks at the forbidden reflections." if n_forbidden > 0 else "."))
        return "\n".join(ls_out)
    ls_out += ["| k | Point | Peaks explained | Expected by chance | Experiments (peaks, summed height in sigma) |",
               "|---|---|---|---|---|"]
    for d_vector in d_found["vectors"]:
        text_exp = "; ".join(f"{name} ({count}, {total:.0f})" for name, (count, total) in
                             d_vector["experiments"].items())
        ls_out.append(f"| {form_k_fraction_text(d_vector['k'])} | {d_vector['point'] or '–'} | "
                      f"{d_vector['n_satellite']} | {d_vector['n_chance']:.1f} | {text_exp} |")
    ls_out += ["", "k = (0, 0, 0): the peaks are at reflections of the lattice the space group forbids "
               "(magnetic with k = 0, or a lower symmetry). A commensurate k: satellites of a magnetic "
               "structure or of a superstructure (the cell multiplied along the axes where k is not 0). "
               "Peaks explained by more than chance support k; add it and compare the fit."]
    l_crystal = [take_phase_crystal(rcif_object, item) for item in rcif_object.items if isinstance(item, Pd)]
    l_magnetic = sorted({label for crystal in l_crystal if crystal is not None
                         for label in guess_magnetic_atoms(crystal)})
    if l_magnetic:
        ls_out.append(f"Potentially magnetic atoms: {', '.join(l_magnetic)}: a magnetic structure of k "
                      "(add_propagation_vector, rhochi_rank_magnetic_representations).")
    else:
        ls_out.append("No atom of the crystal is potentially magnetic: the peaks are not magnetic; a "
                      "commensurate k means a superstructure or a lower symmetry.")
    return "\n".join(ls_out)


def form_forbidden_peak_lines(rcif_object: GlobalN, d_forbidden: dict) -> list[str]:
    """Lines on the unexplained peaks at reflections the space group forbids
    (take_powder_propagation_vectors, "forbidden"): magnetic intensity with
    k = 0; in a polarized pattern in a field the moments induced with a
    local anisotropy."""
    from cryspy.model.pd import Pd
    ls_out = []
    for name, l_peak in d_forbidden.items():
        if not l_peak:
            continue
        s_peak = ", ".join(f"{position:.3f}° ({h:} {k:} {l:})" for position, (h, k, l) in l_peak)
        l_pd = [item for item in rcif_object.items if isinstance(item, Pd) and item.data_name == name]
        flag_polarized = bool(l_pd) and l_pd[0].is_attribute("pd_meas") and len(l_pd[0].pd_meas.items) > 0 \
            and l_pd[0].pd_meas.items[0].is_attribute("intensity_plus")
        text = (f"{name}: peaks at reflections the space group forbids: {s_peak}. They are not an impurity: "
                "magnetic intensity with k = 0 (a moment on a site, the reflection is forbidden only for "
                "the nuclear structure) or a lower symmetry; do not exclude them. ")
        if flag_polarized:
            text += ("In a field the induced moments give them when the susceptibility of the magnetic "
                     "atoms is anisotropic (local anisotropy: set_chi_type Cani, refine "
                     "atom_site_susceptibility).")
        else:
            text += "A magnetic structure with k = (0, 0, 0) (add_propagation_vector) or a lower space group."
        ls_out += [text, ""]
    return ls_out


def calc_lattice_points_of_range(unit_cell_parameters, sthovl_max: float, centring_shift) -> numpy.ndarray:
    """H ≠ 0 of the centred lattice up to sthovl_max, one of ±H."""
    from cryspy.numerics.crystallography.unit_cell import calc_sthovl_by_unit_cell_parameters
    from cryspy.numerics.profiles.powder_k_search import calc_lattice_points
    index = calc_lattice_points(unit_cell_parameters, sthovl_max, centring_shift)
    sthovl = calc_sthovl_by_unit_cell_parameters(index.astype(float), unit_cell_parameters)[0]
    return index[:, (sthovl > 0.) & (sthovl <= sthovl_max)]


def calc_ttheta_of_index(index_hkl, unit_cell_parameters, wavelength: float) -> numpy.ndarray:
    """Distinct 2theta (degrees) of the reflections index_hkl (3, n)."""
    from cryspy.numerics.crystallography.unit_cell import calc_sthovl_by_unit_cell_parameters
    if numpy.size(index_hkl) == 0:
        return numpy.zeros(0)
    sthovl = calc_sthovl_by_unit_cell_parameters(numpy.asarray(index_hkl, dtype=float), unit_cell_parameters)[0]
    sthovl = sthovl[wavelength * sthovl < 1.]
    return numpy.unique(numpy.round(numpy.degrees(calc_ttheta_by_sthovl(sthovl, wavelength)), 4))


def take_centring_shift(crystal):
    """Centring translations of the paramagnetic group of the crystal;
    (0, 0, 0) only when it is not known."""
    if crystal is None:
        return [(0., 0., 0.)]
    try:
        return [tuple(float(value) for value in shift) for shift in take_parent_space_group(crystal).shift]
    except (CrysPyError, AttributeError, TypeError):
        return [(0., 0., 0.)]


def form_k_fraction_text(k_vector) -> str:
    """'(1/2, 1/2, 0)' of a propagation vector (fractions up to 1/12)."""
    l_text = []
    for value in k_vector:
        fraction = Fraction(float(value)).limit_denominator(12)
        text = str(fraction) if abs(float(fraction) - float(value)) < 1e-4 else f"{float(value):g}"
        l_text.append(text)
    return "(" + ", ".join(l_text) + ")"


def name_special_k_point(crystal: Crystal, k_vector) -> str:
    """Label of the special point of the Brillouin zone (knowledge base,
    special_k_points.md) equal to k up to the operations of the
    paramagnetic group and a reciprocal lattice vector of the centred cell
    ('S' for (1/2, 1/2, 0) of C m c m); '' when it is not one of them or the
    lattice is not in the table."""
    from cryspy.cif.functions.magnetic_k import (
        take_parent_space_group,
    )
    from cryspy.numerics.knowledge_tables import take_special_k_points
    try:
        space_group = take_parent_space_group(crystal)
        lattice = f"{space_group.crystal_system} {str(space_group.name_hm_alt).strip()[0]}"
        k_group = take_k_group(space_group, numpy.asarray(k_vector, dtype=float))
    except (AttributeError, IndexError, CrysPyError):
        return ""
    l_point = take_special_k_points().get(lattice, [])
    rotation = numpy.asarray(k_group["parent_rotation"], dtype=float).reshape(3, 3, -1)
    centring = numpy.asarray(k_group["centring"], dtype=float)
    k_vector = numpy.asarray(k_vector, dtype=float)
    for label, k_point in l_point:
        for i_s in range(rotation.shape[2]):
            for sign in (1., -1.):
                # a reciprocal vector transforms with the transposed rotation
                difference = sign * rotation[:, :, i_s].transpose() @ k_vector - numpy.array(k_point)
                if not numpy.allclose(difference, numpy.round(difference), atol=1e-4):
                    continue
                phase = numpy.round(difference) @ centring
                if numpy.allclose(phase, numpy.round(phase), atol=1e-4):
                    return label
    return ""


def find_propagation_vectors(rcif_object: GlobalN) -> str:
    """Find the propagation vectors of the magnetic satellites in the data.

    The measured reflections of the single-crystal experiments with
    fractional indices H = h ± k (the satellites) give k as the fractional
    part of H; k and -k, and k shifted by a reciprocal lattice vector,
    are the same vector. Commensurate components are written as fractions
    with a denominator up to 12. The vectors are listed with the number of
    their satellites and the summed measured intensity in every
    experiment, so the magnetic structure can be built for each of them
    (add_propagation_vector, rhochi_rank_magnetic_representations). Nothing
    in the object is changed.

    Parameters
    ----------
    rcif_object : GlobalN
        The object with the single-crystal experiments.

    Returns
    -------
    str
        Markdown table of the propagation vectors.
    """
    d_found = take_propagation_vectors(rcif_object)
    if d_found.get("powder"):
        return form_powder_propagation_text(rcif_object, d_found)
    n_integer = d_found["n_integer"]
    ls_out = ["# Propagation vectors of the measured satellites", ""]
    if not d_found["vectors"]:
        ls_out.append(f"No satellites: all {n_integer} reflections have integer indices allowed by "
                      "the centring of the lattice (k = 0 or a paramagnetic state). Measured "
                      "reflections the nuclear model gives no or too little intensity "
                      "(NO_INTENSITY of diagnose_fit at integer indices) are magnetic with k = "
                      "(0, 0, 0): rank the representations of k = (0, 0, 0) as for any k.")
        return "\n".join(ls_out)
    ls_out += ["| k | Point | Satellites | Experiments (satellites, summed intensity) |",
               "|---|---|---|---|"]
    for d_vector in d_found["vectors"]:
        k_text = ", ".join(f"{float(value):g}" for value in d_vector["k"])
        text_exp = "; ".join(f"{name} ({count}, {total:.4g})"
                             for name, (count, total) in d_vector["experiments"].items())
        ls_out.append(f"| ({k_text}) | {d_vector['point'] or '–'} | {d_vector['n_satellite']} "
                      f"| {text_exp} |")
    ls_out += ["", f"{n_integer} reflections with integer indices allowed by the centring (nuclear "
               "and k = 0). Point: the special point of the Brillouin zone of the paramagnetic "
               "group (search_knowledge 'special points')."]
    if d_found["n_centring_forbidden"] > 0:
        ls_out.append(f"{d_found['n_centring_forbidden']} reflections have integer indices forbidden by "
                      "the centring of the lattice: they are satellites of an integer k that breaks "
                      "the centring (k is not 0 modulo the reciprocal lattice of the centred cell) "
                      "and are ranked and refined as the satellites of any k.")
    if len(d_found["vectors"]) > 1:
        ls_out.append(
            f"{len(d_found['vectors'])} propagation vectors: add them one by one (the first k with "
            "rhochi_rank_magnetic_representations and add_propagation_vector, then the "
            "second one on the crystal that has the first: a multi-k structure). Vectors of "
            "one star (related by the paramagnetic group) are one k with magnetic domains.")
    return "\n".join(ls_out)
