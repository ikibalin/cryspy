"""From a paramagnetic crystal to a magnetic structure with a propagation vector.

The functions work on the items and loops of a crystal data block and are
called by the methods ``Crystal.report_irreps_of_k``,
``Crystal.add_propagation_vector`` and ``Crystal.report_magnetic_domains``.
The numerical part is in ``numerics.crystallography.magnetic_k_symmetry``.
"""
import copy
import re
import warnings
from fractions import Fraction
from math import gcd

import numpy

from cryspy.cif.categories.magnetic_domain import parse_magnetic_operation
from cryspy.exceptions import CrysPyError
from cryspy.numerics.crystallography.magnetic_k_symmetry import (
    calc_axial_moment_matrix,
    calc_domain_operations,
    calc_fourier_site_projector,
    calc_isotropy_subgroups,
    calc_k_group_flags,
    calc_minus_k_flags,
    calc_one_dimensional_irreps,
    calc_small_irreps,
    combine_superspace_groups,
    form_fourier_symmform,
    form_operation_xyz,
    form_superspace_group,
    parse_symmform,
    split_atom_orbit,
)
from cryspy.numerics.crystallography.unit_cell import calc_reciprocal_by_unit_cell_parameters
from cryspy.numerics.knowledge_tables import (
    take_lande_factor,
    take_magnetic_ions,
)
from cryspy.numerics.scattering.structure_factor_magnetic_k import (
    calc_superspace_operation_arrays,
    is_k_equivalent_to_minus_k,
    parse_operation_xyz,
    parse_ssg_operation,
)

na = numpy.newaxis

# groups of k by their operations and k (take_k_group_by_operations): the
# models of a propagation vector share one, with its isotropy subgroups and
# superspace groups, instead of forming them again for every model
D_K_GROUP: dict = {}
N_K_GROUP = 8


def take_k_key(k_vector) -> tuple:
    """k as a key of the caches: rounded, without -0."""
    return tuple(numpy.round(numpy.asarray(k_vector, dtype=float), 10) + 0.)


def take_space_group_operations(space_group):
    """Rotations (9, n), translations (3, n) without the centring and the
    centring translations (3, n_c) (the first one is zero) of a SpaceGroup;
    the identity is the first operation."""
    l_rotation, l_translation = [], []
    for operation_xyz in space_group.full_space_group_symop.operation_xyz:
        rotation, translation = parse_operation_xyz(operation_xyz)
        if any(numpy.allclose(rotation, other) for other in l_rotation):
            continue  # the same operation with a centring translation
        l_rotation.append(rotation)
        l_translation.append(translation)
    centring = numpy.array(
        [[float(value) for value in shift] for shift in space_group.shift],
        dtype=float).transpose()
    return (numpy.stack(l_rotation, axis=1), numpy.stack(l_translation, axis=1),
            centring)


def take_k_group(space_group, k_vector):
    """Operations of the group of k of a SpaceGroup.

    Returns
    -------
    dict
        ``parent_rotation``, ``parent_translation`` (all operations),
        ``rotation``, ``translation`` (group of k), ``centring``,
        ``irreps`` (list of complex characters), ``moment`` (9, n_s) axial
        matrices; ``isotropy`` and ``superspace`` are filled when asked
        (take_isotropy_subgroups, form_superspace_by_irrep). The dict is
        shared by the calls with the same operations and k: read it, do not
        change it.
    """
    parent_rotation, parent_translation, centring = take_space_group_operations(
        space_group)
    return take_k_group_by_operations(parent_rotation, parent_translation, centring, k_vector)


def take_k_group_by_operations(parent_rotation, parent_translation, centring, k_vector):
    """Operations of the group of k of a space group given by its
    operations (9, n), (3, n) and centring translations (3, n_c); the same
    dict as :func:`take_k_group`.

    The group is formed once for the operations and k and then shared
    (D_K_GROUP): its isotropy subgroups and superspace groups are formed
    once for all the models of k. Read it, do not change it."""
    parent_rotation = numpy.asarray(parent_rotation, dtype=float)
    parent_translation = numpy.asarray(parent_translation, dtype=float)
    centring = numpy.asarray(centring, dtype=float)
    k_vector = numpy.asarray(k_vector, dtype=float)
    key = tuple((array.shape, array.tobytes())
                for array in (parent_rotation, parent_translation, centring)) + take_k_key(k_vector)
    if key in D_K_GROUP:
        return D_K_GROUP[key]
    flags = calc_k_group_flags(parent_rotation, k_vector, centring_translations=centring)
    rotation, translation = parent_rotation[:, flags], parent_translation[:, flags]
    irreps = calc_one_dimensional_irreps(rotation, translation, centring, k_vector)
    irreps_nd = [matrices for matrices in calc_small_irreps(
        rotation, translation, centring, k_vector) if matrices.shape[1] > 1]
    k_group = {
        "parent_rotation": parent_rotation, "parent_translation": parent_translation,
        "rotation": rotation, "translation": translation, "centring": centring,
        "irreps": irreps, "irreps_nd": irreps_nd, "isotropy": {}, "superspace": {},
        "moment": calc_axial_moment_matrix(rotation)}
    if len(D_K_GROUP) >= N_K_GROUP:
        del D_K_GROUP[next(iter(D_K_GROUP))]  # the oldest one
    D_K_GROUP[key] = k_group
    return k_group


def take_number_of_irreps(k_group: dict) -> int:
    """Number of the small representations: the one-dimensional ones
    (Γ1, Γ2, ...) and then the multidimensional ones."""
    return len(k_group["irreps"]) + len(k_group.get("irreps_nd", []))


def take_isotropy_subgroups(k_group: dict, number: int, k_vector) -> list:
    """Isotropy subgroups (modes) of the multidimensional representation
    Γ<number> (calc_isotropy_subgroups), calculated once per k_group."""
    if number not in k_group["isotropy"]:
        matrices = k_group["irreps_nd"][number - len(k_group["irreps"]) - 1]
        k_group["isotropy"][number] = calc_isotropy_subgroups(
            k_group["rotation"], k_group["translation"], k_group["centring"],
            k_vector, matrices)
    return k_group["isotropy"][number]


def take_irrep_candidates(k_group: dict, k_vector) -> list:
    """(number, mode) of every one-dimensional representation (mode None)
    and of every isotropy subgroup of the multidimensional ones, in the
    order of report_irreps."""
    n_one = len(k_group["irreps"])
    l_candidate = [(number, None) for number in range(1, n_one + 1)]
    for number in range(n_one + 1, take_number_of_irreps(k_group) + 1):
        n_mode = len(take_isotropy_subgroups(k_group, number, k_vector))
        l_candidate += [(number, mode) for mode in range(1, n_mode + 1)]
    return l_candidate


def take_model_candidates(k_group: dict, k_vector, try_superpositions: bool = True) -> list:
    """(irrep text, mode) of every magnetic model of k, numbered from 1 in
    this order: the one-dimensional representations, the modes (isotropy
    subgroups) of the multidimensional ones and, with try_superpositions,
    the sums of two one-dimensional ones ('1,2'). The superpositions come
    last, so the numbers of the others do not depend on try_superpositions."""
    l_candidate = [(str(number), mode)
                   for number, mode in take_irrep_candidates(k_group, k_vector)]
    if try_superpositions:
        l_one = [number for number, mode in l_candidate if mode is None]
        l_candidate += [(f"{first},{second}", None) for i_first, first in enumerate(l_one)
                        for second in l_one[i_first + 1:]]
    return l_candidate


def count_free_fourier_parameters(crystal) -> dict:
    """{atom label: number of free Fourier parameters} of the last wave
    vector (distinct symbols of cos_symmform and sin_symmform)."""
    if not crystal.is_attribute("atom_site_moment_fourier"):
        return {}
    l_item = crystal.atom_site_moment_fourier.items
    wave_last = max(int(item.wave_vector_seq_id or 1) for item in l_item)
    d_symbol = {}
    for item in l_item:
        if int(item.wave_vector_seq_id or 1) != wave_last:
            continue
        symbols = d_symbol.setdefault(item.atom_site_label, set())
        for symmform in (item.cos_symmform, item.sin_symmform):
            symbols.update(parse_symmform(symmform or "0").keys())
    return {label: len(symbols) for label, symbols in d_symbol.items()}


def take_magnetic_models(crystal, k_vector, magnetic_atoms: str,
                         use_minus_k_operations: bool = True,
                         try_superpositions: bool = True) -> list:
    """Every magnetic model of the propagation vector k for the magnetic
    atoms, without data: one dict per model of take_model_candidates.

    Every model is built by ``add_propagation_vector`` in a copy of the
    crystal (the crystal is not changed). Keys: ``model`` (number from 1),
    ``irrep``, ``mode``, ``name``; ``n_operation`` and ``n_centring`` of
    the superspace group; ``fourier`` {atom: number of free Fourier
    parameters}; ``domains`` (magnetic operations 'x,y,z,+1' of the
    domains, the first is the crystal itself); ``error`` (text) when the
    model cannot be built. Without ``magnetic_atoms`` the magnetic atoms of
    the crystal are taken (guess_magnetic_atoms: atom_site_scat, else the
    elements with magnetic ions); CrysPyError when it has none.
    """
    if not split_labels(str(magnetic_atoms or "")):
        # imported here: magnetic_ions reads the knowledge base
        from cryspy.cif.functions.magnetic_ions import (
            guess_magnetic_atoms,
        )
        l_label = guess_magnetic_atoms(crystal)
        if not l_label:
            raise CrysPyError(
                "Give magnetic_atoms (labels separated by commas, as Fe1, Fe2): the crystal "
                "has no atom_site_scat and no atom of a magnetic element; the atoms are "
                f"{[str(label) for label in crystal.atom_site.label]}.")
        magnetic_atoms = ", ".join(l_label)
    k_group = crystal.take_group_of_k(k_vector)
    l_model = []
    for i_model, (irrep, mode) in enumerate(take_model_candidates(
            k_group, k_vector, try_superpositions)):
        d_model = {"model": i_model + 1, "irrep": irrep, "mode": mode,
                   "name": form_irrep_name(irrep.split(","), mode), "error": ""}
        crystal_model = copy.deepcopy(crystal)
        try:
            crystal_model.add_propagation_vector(
                float(k_vector[0]), float(k_vector[1]), float(k_vector[2]),
                magnetic_atoms, irrep, 0., use_minus_k_operations, mode or 1,
                # the form factor does not change the symmetry: any ion for the
                # atoms of the copy without atom_site_scat
                "Fe3+")
            d_model["n_operation"] = len(crystal_model.space_group_symop_magn_ssg_operation.items)
            d_model["n_centring"] = len(crystal_model.space_group_symop_magn_ssg_centering.items) \
                if crystal_model.is_attribute("space_group_symop_magn_ssg_centering") else 1
            d_model["fourier"] = count_free_fourier_parameters(crystal_model)
            d_model["domains"] = form_magnetic_domain_operations(crystal_model)
        except CrysPyError as error:
            d_model["error"] = str(error).splitlines()[0]
        l_model.append(d_model)
    return l_model


def report_magnetic_models(l_model: list, k_vector) -> str:
    """Markdown table of take_magnetic_models."""
    k_text = ", ".join(f"{float(value):g}" for value in k_vector)
    ls_out = [f"# Magnetic models of k = ({k_text})", "",
              "| Model | Representation | Superspace group | Free Fourier parameters "
              "| Magnetic domains |", "|---|---|---|---|---|"]
    for d_model in l_model:
        if d_model["error"]:
            ls_out.append(f"| {d_model['model']} | {d_model['name']} | "
                          f"not possible: {d_model['error']} | | |")
            continue
        text_fourier = ", ".join(f"{label} {number}" for label, number in d_model["fourier"].items())
        domains = d_model["domains"]
        text_domain = f"{len(domains)}" + (": " + "; ".join(domains[1:]) if len(domains) > 1 else "")
        ls_out.append(
            f"| {d_model['model']} | {d_model['name']} | {d_model['n_operation']} operations, "
            f"{d_model['n_centring']} centrings | {text_fourier} | {text_domain} |")
    ls_out += ["", "A model has 0 free Fourier parameters of an atom when the representation "
               "does not allow a moment on it. The magnetic domains are the operations of the "
               "paramagnetic group (with time reversal) that are not in the magnetic group, "
               "Friedel pairs merged; the first domain is the crystal itself. "
               "Crystal.add_propagation_vector with the representation of a model (irrep 1 for Γ1, "
               "1,3 for Γ1⊕Γ3) and its mode gives the crystal the model; with measured data "
               "rhochi_rank_magnetic_representations refines them and rhochi_keep_ranked_magnetic_model "
               "keeps a row, "
               "Diffrn.define_magnetic_domains writes its domains in a single-crystal experiment."]
    return "\n".join(ls_out)


def form_phase_by_character(chi):
    """Moment phases (units of 2π, in [0, 1)) of the operations from the
    characters: ``chi = exp(-2 pi i phase)``."""
    phase = numpy.mod(-numpy.angle(chi) / (2. * numpy.pi), 1.)
    phase[numpy.isclose(phase, 1.)] = 0.
    return numpy.round(phase, 8)


def form_vector_text(vector) -> str:
    """'(0, 0, 1)' or '(1, 0.5i, 0)' for a complex vector."""
    l_text = []
    for value in vector:
        # + 0. turns -0 into 0
        real, imag = float(numpy.round(value.real, 4)) + 0., float(numpy.round(value.imag, 4)) + 0.
        if abs(imag) < 1e-4:
            l_text.append(f"{real:g}")
        elif abs(real) < 1e-4:
            l_text.append(f"{imag:g}i")
        else:
            l_text.append(f"{real:g}{imag:+g}i")
    return "(" + ", ".join(l_text) + ")"


def take_irrep_numbers(irrep, n_irrep: int, n_one_dimensional: int = None) -> list:
    """Numbers of the representations from 1, '2' or '2,3' (Γ2 ⊕ Γ3).

    Raises CrysPyError when a number is out of range or a multidimensional
    representation (number above ``n_one_dimensional``) is in a sum.
    """
    text = str(irrep).replace("Γ", "").replace("+", ",").replace("⊕", ",")
    try:
        numbers = sorted({int(part) for part in text.split(",") if part.strip()})
    except ValueError:
        raise CrysPyError(f"irrep '{irrep}' is not a number or a list such as 2,3.") from None
    if not numbers or not all(1 <= number <= n_irrep for number in numbers):
        raise CrysPyError(f"irrep must be from 1 to {n_irrep} (or a list such as 1,2).")
    if (n_one_dimensional is not None and len(numbers) > 1
            and any(number > n_one_dimensional for number in numbers)):
        raise CrysPyError("A sum of representations is supported for one-dimensional ones "
                          f"(1 to {n_one_dimensional}) only.")
    return numbers


def form_irrep_name(numbers: list, mode: int = None) -> str:
    """'Γ2', 'Γ2⊕Γ3' or 'Γ5 mode 2'."""
    name = "⊕".join(f"Γ{number}" for number in numbers)
    return name if mode is None else f"{name} mode {mode}"


def take_irrep_phases(k_group: dict, k_vector, irrep, mode: int = 1):
    """Operations of the group of k kept by a representation and their
    moment phases (units of 2π).

    A one-dimensional representation keeps all operations with the phases
    of its characters; a sum of them ('2,3') keeps the operations on which
    their characters are equal (the superposition is invariant there up to
    a shift along x4); a multidimensional representation keeps the
    operations of the isotropy subgroup ``mode`` (take_isotropy_subgroups)
    with the phases of ``D(g) eta = lambda_g eta``.

    Returns
    -------
    flags : numpy.ndarray
        (n_s,) bool over the operations of the group of k.
    phase : numpy.ndarray
        (n_kept,) phases of the kept operations.
    """
    n_one = len(k_group["irreps"])
    numbers = take_irrep_numbers(irrep, take_number_of_irreps(k_group), n_one)
    if numbers[0] > n_one:
        l_mode = take_isotropy_subgroups(k_group, numbers[0], k_vector)
        if not 1 <= int(mode) <= len(l_mode):
            raise CrysPyError(f"mode of Γ{numbers[0]} must be from 1 to {len(l_mode)} "
                              "(the isotropy subgroups in report_irreps_of_k).")
        isotropy = l_mode[int(mode) - 1]
        flags = isotropy["flags"]
        return flags, form_phase_by_character(isotropy["eigen"][flags])
    if int(mode) != 1:
        raise CrysPyError(f"mode is given only for a multidimensional representation; "
                          f"Γ{irrep} is one-dimensional (leave mode = 1).")
    l_chi = [k_group["irreps"][number - 1] for number in numbers]
    flags = numpy.all([numpy.isclose(chi, l_chi[0], atol=1e-6) for chi in l_chi], axis=0)
    return flags, form_phase_by_character(l_chi[0][flags])


def form_superspace_by_irrep(k_group: dict, k_vector, irrep,
                             use_minus_k_operations: bool = True, mode: int = 1) -> dict:
    """Magnetic superspace group of a representation (take_irrep_phases).

    Parameters
    ----------
    k_group : dict
        Result of :func:`take_k_group`.
    k_vector : numpy.ndarray
        (3,) propagation vector.
    irrep : int or str
        Number of the representation (1 for Γ1) or numbers separated by
        commas ('2,3' for Γ2 ⊕ Γ3).
    use_minus_k_operations : bool
        Add an operation of the space group mapping k to -k when the
        representation allows it (the highest superspace group).
    mode : int
        Isotropy subgroup of a multidimensional representation (from 1).

    Returns
    -------
    dict
        ``operations``, ``centrings`` (algebraic strings), ``arrays`` (see
        ``calc_superspace_operation_arrays``) and ``minus_k`` (True when the
        operations mapping k to -k are in the group). It is formed once
        for k_group (its key ``superspace``) and shared: read it, do not
        change it.
    """
    k_vector = numpy.asarray(k_vector, dtype=float)
    key = (str(irrep), bool(use_minus_k_operations), int(mode)) + take_k_key(k_vector)
    d_superspace = k_group.setdefault("superspace", {})  # formed once for every model of k
    if key in d_superspace:
        return d_superspace[key]
    flags, phase = take_irrep_phases(k_group, k_vector, irrep, mode)
    arguments = (k_group["rotation"][:, flags], k_group["translation"][:, flags],
                 phase, k_group["centring"], k_vector)
    ssg, minus_k = None, False
    flags = calc_minus_k_flags(k_group["parent_rotation"], k_vector,
                               centring_translations=k_group["centring"])
    if (use_minus_k_operations and numpy.any(flags)
            and not is_k_equivalent_to_minus_k(
                k_vector, centring_translations=k_group["centring"])):
        i_minus = int(numpy.flatnonzero(flags)[0])
        ssg = form_superspace_group(
            *arguments, minus_rotation=k_group["parent_rotation"][:, i_minus],
            minus_translation=k_group["parent_translation"][:, i_minus])
        minus_k = ssg is not None
    if ssg is None:
        ssg = form_superspace_group(*arguments)
    ssg["arrays"] = calc_superspace_operation_arrays(
        ssg["operations"], ssg["centrings"], k_vector)
    ssg["minus_k"] = minus_k
    d_superspace[key] = ssg
    return ssg


def calc_site_symmform(position, k_vector, arrays: dict) -> list:
    """Symmforms (6,) of cos x, y, z and sin x, y, z of an atom at a position
    in the superspace group given by its operation arrays."""
    projector = calc_fourier_site_projector(
        position, k_vector, arrays["rotation"], arrays["translation"],
        arrays["moment"], arrays["phase"], arrays["conjugate"])
    return form_fourier_symmform(projector), projector


def format_symmform(symmform: list) -> str:
    """'cos (0, myc1, 0), sin (mxs1, 0, mzs1)' or 'zero'."""
    if all(text == "0" for text in symmform):
        return "zero"
    return f"cos ({', '.join(symmform[:3])}), sin ({', '.join(symmform[3:])})"


def form_ssg_line(ssg: dict) -> str:
    return (f"Superspace group: {len(ssg['operations'])} operations, "
            f"{len(ssg['centrings'])} centrings"
            + (" (with the operations mapping k to -k)." if ssg["minus_k"]
               else " (group of k only)."))


def report_irreps(k_group: dict, k_vector, atoms: dict,
                  use_minus_k_operations: bool = True) -> str:
    """Markdown report: the operations of the group of k, the characters of
    its small representations (one-dimensional ones first), the superspace
    group of every one-dimensional representation and of every isotropy
    subgroup (mode) of the multidimensional ones, and the Fourier
    components allowed for every magnetic atom (symmforms as in MAGNDATA:
    ``M = cos cos(2 pi x4) + sin sin(2 pi x4)``, equal symbols are equal
    parameters).

    ``atoms`` is {label: fractional position (3,)}.
    """
    rotation, translation = k_group["rotation"], k_group["translation"]
    n_one = len(k_group["irreps"])
    l_character = list(k_group["irreps"]) + [
        numpy.trace(matrices, axis1=1, axis2=2) for matrices in k_group.get("irreps_nd", [])]
    l_dimension = [1] * n_one + [matrices.shape[1] for matrices in k_group.get("irreps_nd", [])]
    k_text = ", ".join(f"{float(value):g}" for value in k_vector)
    ls_out = [f"# Group of k = ({k_text})", "",
              f"{rotation.shape[1]} of {k_group['parent_rotation'].shape[1]} "
              "operations of the space group keep k (modulo the reciprocal lattice).",
              ""]
    header = "| Operation | " + " | ".join(
        f"Γ{i + 1}" + (f" (dim {dim})" if dim > 1 else "")
        for i, dim in enumerate(l_dimension)) + " |"
    ls_out += ["Characters of the small representations:", "",
               header, "|---" * (len(l_character) + 1) + "|"]
    for s in range(rotation.shape[1]):
        cells = [form_vector_text([chi[s]])[1:-1] for chi in l_character]
        ls_out.append(f"| {form_operation_xyz(rotation[:, s], translation[:, s])} | "
                      + " | ".join(cells) + " |")

    def atom_lines(ssg):
        return [f"- {label}: {format_symmform(calc_site_symmform(xyz, k_vector, ssg['arrays'])[0])}"
                for label, xyz in atoms.items()]

    for i_irrep in range(n_one):
        ssg = form_superspace_by_irrep(k_group, k_vector, i_irrep + 1, use_minus_k_operations)
        ls_out += ["", f"## Γ{i_irrep + 1}", "", form_ssg_line(ssg)] + atom_lines(ssg)
    for number in range(n_one + 1, len(l_character) + 1):
        l_mode = take_isotropy_subgroups(k_group, number, k_vector)
        ls_out += ["", f"## Γ{number} (dimension {l_dimension[number - 1]})", "",
                   f"{len(l_mode)} isotropy subgroups (order-parameter directions up to "
                   "domains); give mode with irrep:"]
        for mode in range(1, len(l_mode) + 1):
            ssg = form_superspace_by_irrep(
                k_group, k_vector, number, use_minus_k_operations, mode)
            isotropy = l_mode[mode - 1]
            ls_out += [f"### Γ{number} mode {mode}: {int(isotropy['flags'].sum())} of "
                       f"{rotation.shape[1]} operations of the group of k kept, "
                       f"{isotropy['dimension']} free order parameter(s). " + form_ssg_line(ssg)]
            ls_out += atom_lines(ssg)
    if n_one > 1:
        ls_out += ["", "A superposition of one-dimensional representations (a cycloid or "
                   "a helix from two modes) is given as irrep = '1,2': the superspace "
                   "group keeps the operations with equal characters."]
    return "\n".join(ls_out)


def describe_lande_source(ion: str) -> str:
    """Where the Lande factor of calc_lande_factor comes from, for the
    reports: lande 0 means 'take it from the knowledge base'."""
    d_ion = take_magnetic_ions().get(ion.strip())
    if d_ion is None or d_ion["lande"] is None:
        return f"spin-only value, {ion} has no g_J in the knowledge base (lande 0)"
    if "f" not in d_ion["configuration"]:  # 3d, 4d, 5d: orbital moment quenched
        return f"spin-only value of {ion} from the knowledge base (lande 0)"
    return (f"g_J of Hund's rules for {ion} ({d_ion['ground_term'] or d_ion['configuration']}) "
            "from the knowledge base (lande 0)")


def calc_lande_factor(ion: str) -> float:
    """Lande factor of a magnetic ion from the knowledge base of CrysPy
    (cryspy/knowledge/magnetic_ions_*.md): g_J of the Hund's rules ground
    multiplet for a 4f ion (Tb3+: 1.5), the spin-only value 2 for the 3d
    ions (orbital moment quenched by the crystal field) and for an ion that
    is not in the tables."""
    return take_lande_factor(ion)


def add_magnetic_scattering(crystal, labels: list, magnetic_ion: str = "",
                            lande: float = 0.) -> list:
    """Add atom_site_scat rows (magnetic ion and Lande factor) for the
    magnetic atoms that have none; return the labels added.

    The ion is ``magnetic_ion`` or, when it is empty, the type_symbol of
    the atom when it has a charge (Tb3+). ``lande`` 0 takes
    :func:`calc_lande_factor`. Raises CrysPyError when a label is not in
    atom_site (with the labels there) or the ion has no magnetic form factor.
    """
    from cryspy.cif.categories.atom_site_scat import (
        AtomSiteScat,
        AtomSiteScatL,
    )
    from cryspy.numerics.scattering.magnetic_form_factor import get_j0_j2_parameters
    l_label = [str(label) for label in crystal.atom_site.label]
    l_unknown = [label for label in labels if label not in l_label]
    if not labels or l_unknown:
        raise CrysPyError(f"Unknown magnetic atoms {l_unknown}; the atoms are {l_label}.")
    l_scat = (list(crystal.atom_site_scat.label)
              if crystal.is_attribute("atom_site_scat") else [])
    l_missing = [label for label in labels if label not in l_scat]
    if not l_missing:
        return []
    l_item, l_source = [], []
    for label in l_missing:
        ion = magnetic_ion.strip()
        if ion == "":
            type_symbol = str(crystal.atom_site[label].type_symbol)
            ion = type_symbol if ("+" in type_symbol or "-" in type_symbol) else ""
        if ion == "":
            raise CrysPyError(
                f"The magnetic atom {label} needs its magnetic ion for the form "
                "factor: give magnetic_ion (as Tb3+ or Fe3+) or add atom_site_scat.")
        j0_parameters = get_j0_j2_parameters(numpy.array([ion]))[0]
        if numpy.allclose(j0_parameters, 0.):
            raise CrysPyError(
                f"No magnetic form factor of the ion '{ion}' in the database; "
                "give magnetic_ion as Tb3+, Fe3+, Mn2+.")
        value = float(lande) if lande else calc_lande_factor(ion)
        l_item.append(AtomSiteScat(label=label, type_symbol=ion, lande=value))
        l_source.append("given" if lande else describe_lande_source(ion))
    if crystal.is_attribute("atom_site_scat"):
        crystal.atom_site_scat.items.extend(l_item)
    else:
        loop = AtomSiteScatL()
        loop.items = l_item
        crystal.add_items([loop])
    return [f"{item.label} {item.type_symbol} (Lande {item.lande:.4g}: {source})"
            for item, source in zip(l_item, l_source)]


def split_labels(text: str) -> list:
    return [label for label in re.split(r"[\s,;]+", text.strip()) if label]


def take_atom_positions(crystal, labels) -> dict:
    """Fractional positions (3,) of the atoms of atom_site with the given
    labels; a clear error names the labels that are not there."""
    d_site = {str(item.label): item for item in crystal.atom_site.items}
    missing = [label for label in labels if label not in d_site]
    if missing:
        raise CrysPyError(
            f"No atom {', '.join(missing)} in atom_site; the labels are "
            f"{', '.join(d_site.keys())}.")
    return {label: numpy.array([d_site[label].fract_x, d_site[label].fract_y,
                                d_site[label].fract_z], dtype=float) for label in labels}


def _rotate_aniso(item, rotation, unit_cell_parameters):
    """U' = D^-1 R D U D R^T D^-1 with D = diag(a*, b*, c*) (CIF U_ij refer
    to the reciprocal axes); the same for B_ij."""
    reciprocal = calc_reciprocal_by_unit_cell_parameters(unit_cell_parameters)[0][:3]
    matrix_d = numpy.diag(reciprocal)
    transform = numpy.linalg.inv(matrix_d) @ rotation @ matrix_d
    for prefix in ("u", "b"):
        names = [f"{prefix}_{i}{j}" for i, j in ("11", "22", "33", "12", "13", "23")]
        if not all(item.is_attribute(name) for name in names):
            continue
        values = [getattr(item, name) for name in names]
        tensor = numpy.array([[values[0], values[3], values[4]],
                              [values[3], values[1], values[5]],
                              [values[4], values[5], values[2]]], dtype=float)
        tensor = transform @ tensor @ transform.transpose()
        for name, (i, j) in zip(names, ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
            setattr(item, name, float(numpy.round(tensor[i, j], 8)))


def _reset_constraints(item):
    for name in getattr(item, "ATTR_CONSTR_FLAG", ()):
        setattr(item, name, False)


UNSUPPORTED_SPLIT = ("atom_site_moment", "atom_site_susceptibility", "atom_site_g_tensor",
                     "atom_site_exchange", "atom_site_crystal_field", "atom_rho_multipole",
                     "atom_local_axes")


def split_atoms(crystal, k_group: dict) -> dict:  # noqa: C901, PLR0912
    """New atom_site, atom_site_aniso and atom_site_scat loops: every atom
    whose orbit in the space group falls into several orbits of the group
    of k gives several atoms ('O1', 'O1_2', ...).

    Returns
    -------
    dict
        {loop name: new loop}, and "labels" {old label: [new labels]}.
    """
    unit_cell_parameters = crystal.cell.get_unit_cell_parameters()
    parent_rotation = k_group["parent_rotation"].reshape(3, 3, -1)
    atom_site = crystal.atom_site
    d_new = {"atom_site": [], "atom_site_aniso": [], "atom_site_scat": []}
    d_labels = {}
    for item in atom_site.items:
        xyz = numpy.array([item.fract_x, item.fract_y, item.fract_z], dtype=float)
        representatives = split_atom_orbit(
            xyz, k_group["parent_rotation"], k_group["parent_translation"],
            k_group["rotation"], k_group["translation"], k_group["centring"])
        d_labels[item.label] = []
        for i_new, (position, i_op) in enumerate(representatives):
            label = item.label if i_new == 0 else f"{item.label}_{i_new + 1}"
            d_labels[item.label].append(label)
            new_item = copy.deepcopy(item)
            _reset_constraints(new_item)
            for name in ("multiplicity", "wyckoff_symbol", "space_group_wyckoff",
                         "constr_number"):
                new_item.__dict__.pop(name, None)  # of the old space group
            new_item.label = label
            if i_new > 0:
                for name, value in zip(("fract_x", "fract_y", "fract_z"), position):
                    setattr(new_item, name, float(numpy.round(value, 8)))
            d_new["atom_site"].append(new_item)
            for loop_name in ("atom_site_aniso", "atom_site_scat"):
                if not crystal.is_attribute(loop_name):
                    continue
                for other in getattr(crystal, loop_name).items:
                    if other.label != item.label:
                        continue
                    new_other = copy.deepcopy(other)
                    _reset_constraints(new_other)
                    new_other.label = label
                    if loop_name == "atom_site_aniso" and i_new > 0:
                        _rotate_aniso(new_other, parent_rotation[:, :, i_op],
                                      unit_cell_parameters)
                    d_new[loop_name].append(new_other)
        if len(representatives) > 1:
            for loop_name in UNSUPPORTED_SPLIT:
                # atom_rho_multipole and atom_local_axes name the atom by atom_label
                if crystal.is_attribute(loop_name) and item.label in [
                        getattr(other, "label", getattr(other, "atom_label", None))
                        for other in getattr(crystal, loop_name).items]:
                    raise CrysPyError(
                        f"Atom '{item.label}' splits into "
                        f"{len(representatives)} atoms in the group of k, and "
                        f"its {loop_name} cannot be converted. Remove "
                        f"{loop_name} of this atom first (multipoles can be "
                        "added again by add_multipole_form_factor).")
    out = {"labels": d_labels}
    for loop_name, l_item in d_new.items():
        if l_item:
            loop = copy.deepcopy(getattr(crystal, loop_name))
            loop.items = l_item
            out[loop_name] = loop
    return out


def take_parent_space_group(crystal):
    """SpaceGroup of the crystal or of its parent_space_group, or an error."""
    if crystal.is_attribute("space_group"):
        return crystal.space_group
    if crystal.is_attribute("parent_space_group"):
        if not crystal.parent_space_group.is_cell_of_structure():
            raise CrysPyError(
                "parent_space_group is given in another cell "
                "(transform_Pp_abc or child_transform_Pp_abc is not a,b,c): "
                "its operations cannot be used in the cell of the structure.")
        return crystal.parent_space_group.take_space_group()
    raise CrysPyError(
        "The crystal has neither space_group nor parent_space_group: the "
        "paramagnetic space group is needed.")


def take_magnetic_group_operations(crystal):
    """Rotations (9, n), translations (3, n) and time reversal (n,) of the
    magnetic group of a crystal with the centrings: the superspace group
    (x1, x2, x3 parts) or the commensurate mCIF magnetic space group."""
    l_rotation, l_translation, l_theta = [], [], []
    if crystal.is_attribute("space_group_symop_magn_ssg_operation"):
        for item in crystal.space_group_symop_magn_ssg_operation.items:
            operation = parse_ssg_operation(item.algebraic)
            l_rotation.append(operation["rotation"])
            l_translation.append(operation["translation"])
            l_theta.append(operation["theta"])
        # with k != 0 the time reversal of the whole structure is a shift of
        # the phase of the modulation (x4 + 1/2), so it is always in the group
        l_rotation += [rotation for rotation in l_rotation]
        l_translation += [translation for translation in l_translation]
        l_theta += [-theta for theta in l_theta]
    elif crystal.is_attribute("space_group_symop_magn_operation"):
        l_operation = [parse_magnetic_operation(item.xyz)
                       for item in crystal.space_group_symop_magn_operation.items]
        l_centring = [(numpy.zeros(3), 1.)]
        if crystal.is_attribute("space_group_symop_magn_centering"):
            l_centring = [parse_magnetic_operation(item.xyz)[1:]
                          for item in crystal.space_group_symop_magn_centering.items]
        for rotation, translation, theta in l_operation:
            for centring, centring_theta in l_centring:
                l_rotation.append(rotation)
                l_translation.append(translation + centring)
                l_theta.append(theta * centring_theta)
    else:
        raise CrysPyError(
            "The crystal has no magnetic group (space_group_symop_magn_operation "
            "or a superspace group); use add_propagation_vector.")
    return (numpy.stack(l_rotation, axis=1), numpy.stack(l_translation, axis=1),
            numpy.array(l_theta, dtype=int))


def calc_magnetic_domain_operations(crystal):
    """Magnetic domains of a magnetic crystal as magnetic operations of its
    paramagnetic group.

    The paramagnetic group is ``space_group`` or ``parent_space_group``; a
    commensurate magnetic space group without them uses the spatial parts
    of its own operations (then only the time-reversed domain, 180°, is
    found). The domains are the cosets of the magnetic group in the grey
    paramagnetic group, Friedel pairs merged (see
    ``calc_domain_operations``).

    Returns
    -------
    rotation : numpy.ndarray
        (9, n_domain) rotations (fractional, direct space); the identity first.
    translation : numpy.ndarray
        (3, n_domain) translations, fractions of the cell.
    time_reversal : numpy.ndarray
        (n_domain,) +1 or -1.
    """
    sub_rotation, sub_translation, sub_theta = take_magnetic_group_operations(crystal)
    if (crystal.is_attribute("space_group") or crystal.is_attribute("parent_space_group")
            or crystal.is_attribute("space_group_symop_magn_ssg_operation")):
        parent_rotation, parent_translation = take_space_group_operations(
            take_parent_space_group(crystal))[:2]
    else:
        parent_rotation, parent_translation = sub_rotation, sub_translation
    return calc_domain_operations(parent_rotation, parent_translation,
                                  sub_rotation, sub_theta)


def form_magnetic_domain_operations(crystal) -> list:
    """Magnetic domains of a crystal as mCIF strings 'x,y,z,-1'; the first
    one (identity) is the domain described by the crystal itself."""
    rotation, translation, time_reversal = calc_magnetic_domain_operations(crystal)
    return [form_operation_xyz(rotation[:, i], translation[:, i])
            + (",+1" if time_reversal[i] > 0 else ",-1")
            for i in range(rotation.shape[1])]


def calc_magnetic_domain_matrices(crystal):
    """Matrices (9, n_domain) on hkl of the magnetic domains of a crystal,
    ``R^T`` of ``calc_magnetic_domain_operations``."""
    rotation = calc_magnetic_domain_operations(crystal)[0]
    return rotation.reshape(3, 3, -1).transpose(1, 0, 2).reshape(9, -1)


def form_start_fourier(projector, moment: float, cell_angles=(90., 90., 90.)):
    """Start values (6,) of cos x, y, z, sin x, y, z allowed by the site
    symmetry; zeros for ``moment`` = 0.

    The components are along the unit vectors of a, b, c (μB); the largest
    moment over x4 is ``moment`` (μB). A cos-only start (amplitude-modulated
    moments) is taken when the site symmetry allows it.
    ``cell_angles`` are alpha, beta, gamma in degrees (the lengths depend on
    them in a non-orthogonal cell).
    """
    values = numpy.zeros(6)
    if moment == 0. or numpy.allclose(projector, 0.):
        return values
    # a cos-only start (amplitude-modulated) when the symmetry allows it
    values = projector @ numpy.array([1., 1., 1., 0., 0., 0.])
    if numpy.linalg.norm(values) < 1e-8:
        values = projector @ numpy.ones(6)
    if numpy.linalg.norm(values) < 1e-8:
        i_col = int(numpy.argmax(numpy.linalg.norm(projector, axis=0)))
        values = projector[:, i_col]
    cos_alpha, cos_beta, cos_gamma = numpy.cos(numpy.radians(cell_angles))
    # metric of the unit vectors along a, b, c
    metric = numpy.array([[1., cos_gamma, cos_beta],
                          [cos_gamma, 1., cos_alpha],
                          [cos_beta, cos_alpha, 1.]])
    # largest moment over x4: M = cos cos(t) + sin sin(t) is an ellipse
    gram = numpy.array([[values[:3] @ metric @ values[:3], values[:3] @ metric @ values[3:]],
                        [values[:3] @ metric @ values[3:], values[3:] @ metric @ values[3:]]])
    amplitude = numpy.sqrt(numpy.linalg.eigvalsh(gram).max())
    return numpy.round(moment * values / amplitude, 6)


def form_superspace_items(k_vector, ssg: dict) -> list:
    """cell_wave_vector, superspace operations and centrings, and
    atom_site_Fourier_wave_vector loops of a superspace group."""
    from cryspy.cif.categories.atom_site_fourier_wave_vector import (
        AtomSiteFourierWaveVector,
        AtomSiteFourierWaveVectorL,
    )
    from cryspy.cif.categories.cell_wave_vector import (
        CellWaveVector,
        CellWaveVectorL,
    )
    from cryspy.cif.categories.space_group_symop_magn_ssg_centering import (
        SpaceGroupSymopMagnSsgCentering,
        SpaceGroupSymopMagnSsgCenteringL,
    )
    from cryspy.cif.categories.space_group_symop_magn_ssg_operation import (
        SpaceGroupSymopMagnSsgOperation,
        SpaceGroupSymopMagnSsgOperationL,
    )
    k_vectors = numpy.asarray(k_vector, dtype=float).reshape(3, -1)
    n_k = k_vectors.shape[1]
    loop_k = CellWaveVectorL()
    loop_k.items = [CellWaveVector(
        seq_id=i_k + 1, x=float(vector[0]), y=float(vector[1]), z=float(vector[2]))
        for i_k, vector in enumerate(k_vectors.transpose())]
    loop_op = SpaceGroupSymopMagnSsgOperationL()
    loop_op.items = [SpaceGroupSymopMagnSsgOperation(id=str(i + 1), algebraic=text)
                     for i, text in enumerate(ssg["operations"])]
    loop_centring = SpaceGroupSymopMagnSsgCenteringL()
    loop_centring.items = [SpaceGroupSymopMagnSsgCentering(id=str(i + 1), algebraic=text)
                           for i, text in enumerate(ssg["centrings"])]
    loop_harmonic = AtomSiteFourierWaveVectorL()
    if n_k == 1:
        loop_harmonic.items = [AtomSiteFourierWaveVector(seq_id=1, q1_coeff=1)]
    else:
        loop_harmonic.items = [AtomSiteFourierWaveVector(
            seq_id=i_k + 1, **{f"q{j_k + 1}_coeff": int(i_k == j_k) for j_k in range(n_k)})
            for i_k in range(n_k)]
    return [loop_k, loop_op, loop_centring, loop_harmonic]


def form_fourier_items(rows: list):
    """atom_site_moment_Fourier loop from rows (label, values (6,),
    symmforms (6,) and optionally refinement flags (6,) and the wave
    vector seq_id): one row per atom, wave and axis."""
    from cryspy.cif.categories.atom_site_moment_fourier import (
        AtomSiteMomentFourier,
        AtomSiteMomentFourierL,
    )
    l_item = []
    for row in rows:
        label, values, symmform = row[:3]
        flags = row[3] if len(row) > 3 else [False] * 6
        wave = int(row[4]) if len(row) > 4 else 1
        for i_axis, axis in enumerate("xyz"):
            l_item.append(AtomSiteMomentFourier(
                atom_site_label=label, axis=axis, wave_vector_seq_id=wave,
                cos=float(values[i_axis]), sin=float(values[3 + i_axis]),
                cos_symmform=symmform[i_axis], sin_symmform=symmform[3 + i_axis],
                cos_refinement=bool(flags[i_axis]),
                sin_refinement=bool(flags[3 + i_axis])))
    loop = AtomSiteMomentFourierL()
    loop.items = l_item
    loop.form_missing_ids()
    return loop


def form_parent_space_group(space_group):
    """ParentSpaceGroup item of a SpaceGroup."""
    from cryspy.cif.categories.parent_space_group import ParentSpaceGroup
    parent = ParentSpaceGroup(name_hm_alt=space_group.name_hm_alt)
    if space_group.is_attribute("it_number"):
        parent.it_number = space_group.it_number
    if space_group.is_attribute("it_coordinate_system_code"):
        parent.it_coordinate_system_code = space_group.it_coordinate_system_code
    return parent


def convert_magnetic_space_group(crystal) -> tuple:
    """Superspace description (k = 0) of a crystal with a (magnetic) space group.

    The operations ``x,y,z,theta`` of space_group_symop_magn_operation and
    _centering become ``x1,x2,x3,x4,theta`` (k = 0, epsilon = +1, tau = 0)
    and the moments of atom_site_moment become the cos components of
    atom_site_moment_Fourier (sin = 0): for k = 0, ``x4 = k.r = 0`` and
    ``M = Mcos``. Symmforms are taken from atom_site_moment.symmform or
    calculated from the site symmetry. A crystal with only space_group
    (no magnetic structure) gets its operations with theta = +1, and the
    space group is kept as parent_space_group.

    Returns
    -------
    tuple
        (list of new items and loops, report in markdown).
    """
    if crystal.is_attribute("space_group_symop_magn_ssg_operation"):
        raise CrysPyError("The crystal already has a superspace group.")
    if not crystal.is_attribute("space_group_symop_magn_operation"):
        return convert_space_group(crystal)

    def to_algebraic(xyz):
        parts = [part.strip() for part in xyz.split(",")]
        if len(parts) != 4:
            raise CrysPyError(f"Operation '{xyz}' must be 'x,y,z,+1'.")
        rotation, translation = parse_operation_xyz(",".join(parts[:3]))
        rows = form_operation_xyz(rotation, translation)
        rows = rows.replace("x", "x1").replace("y", "x2").replace("z", "x3")
        theta = "+1" if float(parts[3]) > 0 else "-1"
        return f"{rows},x4,{theta}"

    l_operation = [to_algebraic(item.xyz)
                   for item in crystal.space_group_symop_magn_operation.items]
    l_centring = [to_algebraic(item.xyz)
                  for item in crystal.space_group_symop_magn_centering.items] \
        if crystal.is_attribute("space_group_symop_magn_centering") else []
    if not l_centring:
        l_centring = ["x1,x2,x3,x4,+1"]
    k_vector = numpy.zeros(3)
    ssg = {"operations": l_operation, "centrings": l_centring}
    arrays = calc_superspace_operation_arrays(l_operation, l_centring, k_vector)
    rows = []
    if crystal.is_attribute("atom_site_moment"):
        for item in crystal.atom_site_moment.items:
            site = crystal.atom_site[item.label]
            position = numpy.array([site.fract_x, site.fract_y, site.fract_z])
            values = numpy.zeros(6)
            values[:3] = [getattr(item, f"crystalaxis_{axis}")
                          if item.is_attribute(f"crystalaxis_{axis}") else 0.
                          for axis in "xyz"]
            if item.is_attribute("symmform") and len(item.symmform.split(",")) == 3:
                symmform = [part.strip() for part in item.symmform.split(",")] + ["0"] * 3
            else:
                symmform = calc_site_symmform(position, k_vector, arrays)[0]
                symmform = symmform[:3] + ["0"] * 3
            flags = [bool(getattr(item, f"crystalaxis_{axis}_refinement"))
                     for axis in "xyz"] + [False] * 3
            rows.append((item.label, values, symmform, flags))
    l_new = form_superspace_items(k_vector, ssg)
    if rows:
        l_new.append(form_fourier_items(rows))
    report = (f"Magnetic space group ({len(l_operation)} operations, "
              f"{len(l_centring)} centrings) written as the superspace group "
              f"with k = 0; {len(rows)} moments became cos components of "
              "atom_site_moment_Fourier.")
    return l_new, report


def convert_space_group(crystal) -> tuple:
    """Superspace description (k = 0) of a crystal with space_group only.

    Returns
    -------
    tuple
        (list of new items and loops, report in markdown).
    """
    if not crystal.is_attribute("space_group"):
        raise CrysPyError("The crystal has neither space_group nor a magnetic "
                          "space group (space_group_symop_magn_operation).")
    l_unsupported = [name for name in (
        "atom_site_susceptibility", "atom_site_moment", "atom_local_axes") if crystal.is_attribute(name)]
    if l_unsupported:
        raise CrysPyError(
            f"{', '.join(l_unsupported)} use the space group: the superspace "
            "description does not support them yet.")
    space_group = crystal.space_group
    rotation, translation, centring = take_space_group_operations(space_group)

    def to_algebraic(matrix, shift):
        rows = form_operation_xyz(matrix, shift)
        return rows.replace("x", "x1").replace("y", "x2").replace("z", "x3") + ",x4,+1"

    identity = numpy.eye(3).flatten()
    ssg = {"operations": [to_algebraic(rotation[:, i], translation[:, i])
                          for i in range(rotation.shape[1])],
           "centrings": [to_algebraic(identity, centring[:, i])
                         for i in range(centring.shape[1])]}
    l_new = form_superspace_items(numpy.zeros(3), ssg)
    l_new.append(form_parent_space_group(space_group))
    report = (f"Space group {space_group.name_hm_alt} ({rotation.shape[1]} operations, "
              f"{centring.shape[1]} centrings) written as the superspace group with "
              "k = 0 (space_group_symop_magn_ssg_operation, _centering); the space "
              "group is kept as parent_space_group. No magnetic moments: add them "
              "with add_item (atom_site_moment_Fourier) or start from the "
              "paramagnetic crystal with add_propagation_vector.")
    return l_new, report


def _take_commensurate_denominator(k_vector, max_denominator: int = 12):
    """q with k.L in (1/q) Z for every lattice vector L, or None."""
    denominator = 1
    for value in k_vector:
        fraction = Fraction(float(value)).limit_denominator(max_denominator)
        if abs(float(fraction) - value) > 1e-8:
            return None
        denominator = denominator * fraction.denominator // gcd(denominator, fraction.denominator)
    return denominator if denominator <= max_denominator else None


MAX_SUPERCELL_DENOMINATOR = 24


def take_supercell_multipliers(k_vectors, max_denominator: int = MAX_SUPERCELL_DENOMINATOR):
    """Multipliers (3,) of a, b, c of the magnetic supercell of commensurate k.

    The multiplier of an axis is the least common multiple of the
    denominators of the components of all propagation vectors along it, so
    that ``k.L`` is an integer for every lattice vector L of the supercell
    (a diagonal supercell, not always the smallest one).

    Parameters
    ----------
    k_vectors : numpy.ndarray
        (3,) or (3, n_k) propagation vectors (reciprocal lattice units).
    max_denominator : int
        Largest denominator of a commensurate component.

    Returns
    -------
    numpy.ndarray
        (3,) int.
    """
    k_vectors = numpy.asarray(k_vectors, dtype=float).reshape(3, -1)
    multipliers = numpy.ones(3, dtype=int)
    for i_axis in range(3):
        for value in k_vectors[i_axis]:
            fraction = Fraction(float(value)).limit_denominator(max_denominator)
            if abs(float(fraction) - value) > 1e-6:
                raise CrysPyError(
                    f"The propagation vector is incommensurate (component {value:g} "
                    f"is not a fraction with a denominator up to {max_denominator}): "
                    "it has no magnetic supercell.")
            multipliers[i_axis] = (multipliers[i_axis] * fraction.denominator
                                   // gcd(int(multipliers[i_axis]), fraction.denominator))
    return multipliers


def _calc_unit_axes(unit_cell_parameters):
    """Cartesian unit vectors (3, 3) along a, b, c (columns) and the direct
    basis (columns a, b, c in Å); angles in radians."""
    a, b, c, alpha, beta, gamma = unit_cell_parameters
    c_x = c * numpy.cos(beta)
    c_y = c * (numpy.cos(alpha) - numpy.cos(beta) * numpy.cos(gamma)) / numpy.sin(gamma)
    basis = numpy.array([[a, b * numpy.cos(gamma), c_x],
                         [0., b * numpy.sin(gamma), c_y],
                         [0., 0., numpy.sqrt(max(c * c - c_x * c_x - c_y * c_y, 0.))]])
    return basis / numpy.linalg.norm(basis, axis=0)[na, :], basis


def classify_moment_modulation(amplitude, k_vector, unit_cell_parameters):
    """Smallest and largest moment (μB) and the kind of the modulation.

    The moment of the atom in the cell L is ``Re(A exp(-2 pi i k.L)) = a
    cos(t) + b sin(t)`` with ``a = Re A``, ``b = Im A`` and ``t = 2 pi k.L``:
    an ellipse (or a segment) in real space. For a commensurate k only the
    values ``t = 2 pi n / q`` occur.

    Parameters
    ----------
    amplitude : numpy.ndarray
        (3,) complex A along the unit vectors of a, b, c (μB).
    k_vector : numpy.ndarray
        (3,) propagation vector (reciprocal lattice units).
    unit_cell_parameters : numpy.ndarray
        a, b, c (Å), alpha, beta, gamma (radians).

    Returns
    -------
    tuple
        (moment_min, moment_max, kind) with kind such as 'helix',
        'cycloid', 'amplitude-modulated'.
    """
    unit_axes, basis = _calc_unit_axes(unit_cell_parameters)
    vector_a = unit_axes @ amplitude.real
    vector_b = unit_axes @ amplitude.imag
    denominator = _take_commensurate_denominator(k_vector)
    if denominator is not None:
        angle = 2. * numpy.pi * numpy.arange(denominator) / denominator
    else:
        angle = numpy.linspace(0., 2. * numpy.pi, 721)
    moment = numpy.linalg.norm(
        vector_a[:, na] * numpy.cos(angle)[na, :] + vector_b[:, na] * numpy.sin(angle)[na, :],
        axis=0)
    moment_min, moment_max = float(moment.min()), float(moment.max())
    if moment_max < 1e-6:
        return 0., 0., "zero"
    normal = numpy.cross(vector_a, vector_b)
    flag_collinear = numpy.linalg.norm(normal) < 1e-6 * moment_max ** 2
    if denominator is not None and denominator <= 2:
        kind = "collinear, sign alternates" if denominator == 2 else "collinear"
    elif flag_collinear:
        kind = "collinear, amplitude-modulated"
    else:
        k_cart = 2. * numpy.pi * numpy.linalg.inv(basis).transpose() @ numpy.asarray(k_vector)
        cos_angle = abs(normal @ k_cart) / (numpy.linalg.norm(normal) * numpy.linalg.norm(k_cart))
        shape = "circular" if moment_max - moment_min < 1e-3 * moment_max else "elliptic"
        if cos_angle > 0.99:
            kind = f"{shape} helix (rotation plane ⊥ k)"
        elif cos_angle < 0.01:
            kind = f"{shape} cycloid (k in the rotation plane)"
        else:
            kind = (f"{shape} spiral, rotation plane at "
                    f"{numpy.degrees(numpy.arcsin(cos_angle)):.0f}° to k")
    if denominator is not None and denominator > 2:
        kind += f", commensurate (period {denominator} cells)"
    return moment_min, moment_max, kind


def report_moment_modulation(modulation: dict, unit_cell_parameters,
                             max_atoms: int = 60) -> str:
    """Markdown table of the moments of the magnetic atoms of the cell
    (:func:`calc_moment_modulation_by_dictionary`)."""
    k_vectors = numpy.asarray(modulation.get("k_vectors", modulation["k_vector"]),
                              dtype=float).reshape(3, -1)
    k_entry = numpy.asarray(modulation["k_vector"], dtype=float)
    n_atom = len(modulation["label"])
    if k_entry.ndim == 1:
        k_entry = numpy.repeat(k_entry[:, na], n_atom, axis=1)
    l_k_text = ["(" + ", ".join(f"{float(value):g}" for value in k_vector) + ")"
                for k_vector in k_vectors.transpose()]
    flag_multi = len(l_k_text) > 1
    if flag_multi:
        ls_out = [f"Magnetic moments for {len(l_k_text)} propagation vectors "
                  f"{', '.join(f'k{i + 1} = {text}' for i, text in enumerate(l_k_text))}: "
                  f"{n_atom} Fourier waves of the magnetic atoms in the cell.",
                  "M(r) = sum over k of Re(A exp(-2 pi i k.L)) in the cell L; |M| is the "
                  "range of one wave over the cells.",
                  "", "| atom | from | k | x | y | z | A_a, A_b, A_c (μB) | |M| min–max (μB) | modulation |",
                  "|---|---|---|---|---|---|---|---|---|"]
    else:
        ls_out = [f"Magnetic moments for k = {l_k_text[0][1:-1].join('()')}: "
                  f"{n_atom} magnetic atoms in the cell.",
                  "M(r) = Re(A exp(-2 pi i k.L)) in the cell L; |M| is the range over the cells.",
                  "", "| atom | from | x | y | z | A_a, A_b, A_c (μB) | |M| min–max (μB) | modulation |",
                  "|---|---|---|---|---|---|---|---|"]
    for i_atom in range(min(n_atom, max_atoms)):
        amplitude = modulation["amplitude"][:, i_atom]
        k_vector = k_entry[:, i_atom]
        moment_min, moment_max, kind = classify_moment_modulation(
            amplitude, k_vector, unit_cell_parameters)
        xyz = modulation["fract_xyz"][:, i_atom]
        text_a = ", ".join(form_vector_text([value])[1:-1] for value in amplitude)
        text_k = ""
        if flag_multi:
            i_k = int(numpy.argmin(numpy.abs(k_vectors - k_vector[:, na]).sum(axis=0)))
            text_k = f" k{i_k + 1} |"
        ls_out.append(
            f"| {i_atom + 1} | {modulation['label'][i_atom]} |{text_k} {xyz[0]:.4f} | "
            f"{xyz[1]:.4f} | {xyz[2]:.4f} | {text_a} | {moment_min:.3f}–{moment_max:.3f} | {kind} |")
    if n_atom > max_atoms:
        ls_out.append(f"[... {n_atom - max_atoms} more atoms are cut ...]")
    if flag_multi:
        ls_out.extend(report_total_moments(modulation, max_atoms))
    return "\n".join(ls_out)


def calc_total_moment_range(amplitudes, k_vectors, n_cell: int = 12):
    """Smallest and largest total moment of one position over the cells
    when several waves add up, M(L) = sum_n Re(A_n exp(-2 pi i k_n.L)).

    Parameters
    ----------
    amplitudes : array (3, n_wave), complex
        Amplitudes of the waves along the unit vectors of a, b, c, μB.
    k_vectors : array (3, n_wave)
        Propagation vectors of the waves, reciprocal lattice units.
    n_cell : int
        Cells along each axis: 0 .. n_cell - 1 (12 is a period of every
        commensurate k with a denominator up to 4 and 6 and samples an
        incommensurate one).

    Returns
    -------
    (float, float)
        Smallest and largest |M| over the cells, μB.
    """
    grid = numpy.arange(n_cell, dtype=float)
    cells = numpy.stack(numpy.meshgrid(grid, grid, grid, indexing="ij"), axis=0).reshape(3, -1)
    phase = numpy.exp(-2j * numpy.pi * (k_vectors[:, :, na] * cells[:, na, :]).sum(axis=0))
    moment = numpy.real((amplitudes[:, :, na] * phase[na, :, :]).sum(axis=1))
    length = numpy.sqrt(numpy.square(moment).sum(axis=0))
    return float(length.min()), float(length.max())


def report_total_moments(modulation: dict, max_atoms: int = 60) -> list:
    """Markdown lines with the total moment of every magnetic position of a
    multi-k structure: the waves of all propagation vectors at the same
    position add up (amplitudes along a, b, c in μB)."""
    position = numpy.round(numpy.mod(numpy.asarray(modulation["fract_xyz"], dtype=float), 1.), 5)
    k_entry = numpy.asarray(modulation["k_vector"], dtype=float)
    if k_entry.ndim == 1:
        k_entry = numpy.repeat(k_entry[:, na], position.shape[1], axis=1)
    d_position = {}
    for i_atom in range(position.shape[1]):
        key = (modulation["label"][i_atom],) + tuple(position[:, i_atom] % 1. + 0.)
        d_position.setdefault(key, []).append(i_atom)
    ls_out = ["", "Total moment of every position (all waves added; compare the largest with "
              "g·J of the free ion, e.g. 9 μB for Tb3+):", "",
              "| from | x | y | z | waves | |M| min–max (μB) |", "|---|---|---|---|---|---|"]
    for i_row, (key, l_index) in enumerate(d_position.items()):
        if i_row >= max_atoms:
            ls_out.append(f"[... {len(d_position) - max_atoms} more positions are cut ...]")
            break
        amplitude = numpy.asarray(modulation["amplitude"], dtype=complex)[:, l_index]
        moment_min, moment_max = calc_total_moment_range(amplitude, k_entry[:, l_index])
        ls_out.append(f"| {key[0]} | {key[1]:.4f} | {key[2]:.4f} | {key[3]:.4f} | "
                      f"{len(l_index)} | {moment_min:.3f}–{moment_max:.3f} |")
    return ls_out


def report_free_ion_comparison(modulation: dict, d_label_ion: dict) -> list:
    """Markdown lines: the largest moment of every magnetic atom (over the
    cells and its positions, all waves added) against the free-ion moment
    of its ion in the knowledge base (g_J·J of a 4f ion, g·S of a 3d ion):
    a larger one is unphysical. d_label_ion: {label: ion} of atom_site_scat."""
    position = numpy.round(numpy.mod(numpy.asarray(modulation["fract_xyz"], dtype=float), 1.), 5)
    k_entry = numpy.asarray(modulation["k_vector"], dtype=float)
    if k_entry.ndim == 1:
        k_entry = numpy.repeat(k_entry[:, na], position.shape[1], axis=1)
    d_position = {}
    for i_atom in range(position.shape[1]):
        key = (modulation["label"][i_atom],) + tuple(position[:, i_atom] % 1. + 0.)
        d_position.setdefault(key, []).append(i_atom)
    d_label_max = {}
    for key, l_index in d_position.items():
        amplitude = numpy.asarray(modulation["amplitude"], dtype=complex)[:, l_index]
        moment_max = calc_total_moment_range(amplitude, k_entry[:, l_index])[1]
        d_label_max[key[0]] = max(d_label_max.get(key[0], 0.), moment_max)
    d_ion = take_magnetic_ions()
    ls_out = ["", "Physical size of the moments: the largest |M| of every magnetic atom (over the "
              "cells, all waves added) against the free-ion moment of its ion (knowledge base):"]
    for label, moment_max in d_label_max.items():
        ion = str(d_label_ion.get(label, "")).strip()
        free = d_ion.get(ion, {}).get("moment") if ion else None
        if free is None:
            ls_out.append(f"- {label} ({ion or 'no ion'}): {moment_max:.3f} μB; the free-ion moment "
                          "is not in the knowledge base.")
        elif moment_max <= float(free) * 1.05:
            ls_out.append(f"- {label} ({ion}): {moment_max:.3f} μB, free ion {float(free):g} μB: physical.")
        else:
            ls_out.append(f"- {label} ({ion}): {moment_max:.3f} μB, free ion {float(free):g} μB: larger, "
                          "unphysical (the scale of the satellites, the model or the start values).")
    return ls_out


def take_operations_of_superspace(l_operation, l_centring, k_vectors, tolerance: float = 1e-5):
    """Space group (x1, x2, x3 part) of a superspace group: operations
    (9, n), (3, n) modulo the centring translations (3, n_c), which include
    zero."""
    arrays = calc_superspace_operation_arrays(l_operation, l_centring, k_vectors)
    rotation, translation = arrays["rotation"], numpy.mod(arrays["translation"], 1.)
    translation[numpy.abs(translation - 1.) < tolerance] = 0.
    identity = numpy.eye(3).flatten()
    l_centring_3d = [numpy.zeros(3)]
    for i_s in range(rotation.shape[1]):
        if numpy.allclose(rotation[:, i_s], identity) and not any(
                numpy.allclose(translation[:, i_s], other, atol=tolerance)
                for other in l_centring_3d):
            l_centring_3d.append(translation[:, i_s])
    centring = numpy.stack(l_centring_3d, axis=1)
    l_index, l_key = [], set()
    for i_s in range(rotation.shape[1]):
        key = tuple(numpy.round(rotation[:, i_s]).astype(int)) + tuple(
            numpy.round(numpy.mod(translation[:, i_s] + tolerance, 1.) - tolerance, 5) + 0.)
        if key in l_key:
            continue
        l_index.append(i_s)
        for i_c in range(centring.shape[1]):
            shifted = numpy.mod(translation[:, i_s] + centring[:, i_c] + tolerance, 1.) - tolerance
            l_key.add(tuple(numpy.round(rotation[:, i_s]).astype(int))
                      + tuple(numpy.round(shifted, 5) + 0.))
    # the identity first
    l_index.sort(key=lambda i_s: not numpy.allclose(rotation[:, i_s], identity))
    return rotation[:, l_index], translation[:, l_index], centring


def take_wave_vectors(crystal):
    """Propagation vectors (3, n_k) of ``cell_wave_vector`` in the order of
    seq_id: k1 belongs to x4, k2 to x5 (3+d superspace)."""
    items = sorted(crystal.cell_wave_vector.items, key=lambda item: int(item.seq_id))
    if len(items) == 0:
        raise CrysPyError("cell_wave_vector has no propagation vector.")
    for item in items:
        if item.x_refinement or item.y_refinement or item.z_refinement:
            warnings.warn(
                "The refinement of the propagation vector (cell_wave_vector) is "
                "not implemented: k is kept fixed.", UserWarning, stacklevel=2)
    return numpy.array([[item.x, item.y, item.z] for item in items], dtype=float).transpose()


def add_wave_to_superspace(crystal, k_new, l_magnetic, irrep, moment: float,  # noqa: C901, PLR0912, PLR0915
                           use_minus_k_operations: bool, mode: int) -> tuple:
    """Add a propagation vector to a crystal with a superspace group (3+d).

    The x1, x2, x3 part of the present group is a space group G; the group
    of k_new in G and its representation give a (3+1) group of the new
    wave, which is combined with the present group
    (``combine_superspace_groups``): the result keeps the operations of
    both. Atoms whose orbits split become several atoms; the present waves
    of the split atoms are taken from the modulation of the present
    structure, the new wave gets start values for ``l_magnetic``.

    Returns
    -------
    tuple
        (list of new items and loops, split labels {old: [new]}, report,
        name of the representation, superspace group of the result).
    """
    from cryspy.numerics.scattering.structure_factor_magnetic_k import (
        calc_moment_modulation_by_dictionary,
    )
    k_old = take_wave_vectors(crystal)
    for vector in k_old.transpose():
        for sign in (1., -1.):
            difference = k_new - sign * vector
            if numpy.allclose(difference, numpy.round(difference), atol=1e-4):
                raise CrysPyError(
                    f"the crystal has k = {form_vector_text(k_new)} already (or its negative, "
                    "modulo the reciprocal lattice), so it is not added a second time; its "
                    "magnetic structure is there: report_magnetic_moments gives its moments and "
                    "whether they are physical.")
    l_operation = [item.algebraic for item in crystal.space_group_symop_magn_ssg_operation.items]
    l_centring = [item.algebraic for item in crystal.space_group_symop_magn_ssg_centering.items] \
        if crystal.is_attribute("space_group_symop_magn_ssg_centering") else []
    rotation, translation, centring = take_operations_of_superspace(
        l_operation, l_centring, k_old)
    k_group = take_k_group_by_operations(rotation, translation, centring, k_new)
    numbers = take_irrep_numbers(irrep, take_number_of_irreps(k_group), len(k_group["irreps"]))
    irrep_name = form_irrep_name(numbers, mode if numbers[0] > len(k_group["irreps"]) else None)
    atoms = take_atom_positions(crystal, l_magnetic)
    report = report_irreps(k_group, k_new, atoms, use_minus_k_operations)
    try:
        ssg_new = form_superspace_by_irrep(k_group, k_new, irrep, use_minus_k_operations, mode)
    except CrysPyError as error:
        raise CrysPyError(f"{error}\n\n{report}") from None
    ssg = combine_superspace_groups(l_operation, l_centring,
                                    ssg_new["operations"], ssg_new["centrings"])
    k_all = numpy.concatenate([k_old, numpy.asarray(k_new, dtype=float)[:, na]], axis=1)
    arrays = calc_superspace_operation_arrays(ssg["operations"], ssg["centrings"], k_all)
    ssg["arrays"] = arrays

    modulation = calc_moment_modulation_by_dictionary(crystal.get_dictionary())
    d_split = split_atoms(crystal, dict(
        k_group, parent_rotation=rotation, parent_translation=translation,
        rotation=arrays["rotation"], translation=arrays["translation"]))
    old_magnetic = list(dict.fromkeys(item.atom_site_label
                                      for item in crystal.atom_site_moment_fourier.items))
    old_flags = {}
    for item in crystal.atom_site_moment_fourier.items:
        old_flags.setdefault(item.atom_site_label, [False] * 6)
        i_axis = "xyz".index(str(item.axis).lower()) if str(item.axis).lower() in "xyz" \
            else "abc".index(str(item.axis).lower())
        old_flags[item.atom_site_label][i_axis] |= bool(item.cos_refinement)
        old_flags[item.atom_site_label][3 + i_axis] |= bool(item.sin_refinement)
    cell_angles = (crystal.cell.angle_alpha, crystal.cell.angle_beta, crystal.cell.angle_gamma)
    rows, l_text = [], []
    new_atom_site = d_split["atom_site"]
    for label in list(dict.fromkeys(old_magnetic + list(l_magnetic))):
        for new_label in d_split["labels"][label]:
            item = new_atom_site[new_label]
            xyz = numpy.array([item.fract_x, item.fract_y, item.fract_z], dtype=float)
            xyz_cell = numpy.mod(xyz, 1.)
            xyz_cell[numpy.isclose(xyz_cell, 1., atol=1e-6)] = 0.
            for i_k in range(k_all.shape[1]):
                k_vector = k_all[:, i_k]
                symmform, projector = calc_site_symmform(xyz, k_vector, dict(
                    arrays, phase=arrays["phase_all"][i_k],
                    conjugate=arrays["conjugate_all"][i_k]))
                if i_k < k_old.shape[1]:
                    if label not in old_magnetic:
                        continue
                    flag = (modulation["k_index"] == i_k) & numpy.all(numpy.abs(
                        modulation["fract_xyz"] - xyz_cell[:, na]) < 1e-4, axis=0)
                    if not numpy.any(flag):
                        continue
                    # A = (Mcos + i Msin) exp(-2 pi i k.p) at p in the cell [0, 1)
                    fourier = modulation["amplitude"][:, numpy.argmax(flag)] * numpy.exp(
                        2j * numpy.pi * (k_vector @ xyz_cell))
                    values = numpy.round(numpy.concatenate([fourier.real, fourier.imag]), 6)
                    flags = old_flags.get(label, [False] * 6)
                else:
                    if label not in l_magnetic:
                        continue
                    values = form_start_fourier(projector, moment, cell_angles)
                    flags = [False] * 6
                rows.append((new_label, values, symmform, flags, i_k + 1))
                if i_k == k_all.shape[1] - 1:
                    l_text.append(f"{new_label}: {format_symmform(symmform)}")
    l_new = form_superspace_items(k_all, ssg)
    l_new.append(form_fourier_items(rows))
    for loop_name in ("atom_site", "atom_site_aniso", "atom_site_scat"):
        if loop_name in d_split:
            l_new.append(d_split[loop_name])
    report_new = "; ".join(l_text)
    return l_new, d_split["labels"], report, irrep_name, ssg, report_new
