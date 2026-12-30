"""
Magnetic structure factors: structure factor tensor, ordered magnetic moments
and bulk susceptibility.

Split from structure_factor.py, which still exports these names.
"""

import numpy

from cryspy.numerics.crystallography.debye_waller_factor import calc_dwf
from cryspy.numerics.crystallography.symmetry_elements import (
    calc_full_symm_elems_by_reduced,
    calc_multiplicity_by_atom_symm_elems,
)
from cryspy.numerics.crystallography.unit_cell import (
    calc_eq_ccs_by_unit_cell_parameters,
    calc_m_m_by_unit_cell_parameters,
    calc_m_m_norm_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
)
from cryspy.numerics.matrix_operations import (
    calc_det_m,
    calc_m1_m2_inv_m1,
    calc_m_q_inv_m,
    calc_m_v,
    calc_vector_product_v1_v2_v1,
)
from cryspy.numerics.scattering.magnetic_form_factor import (
    calc_form_factor,
    calc_magnetic_form_factor_with_multipoles_by_dictionary,
    take_radial_slater,
)
from cryspy.numerics.scattering.structure_factor import (
    MAGNETIC_SCATTERING_LENGTH,
    calc_f_by_f_asym_a_pr,
    calc_pr1,
    calc_pr2,
    calc_pr3,
    calc_pr4,
    calc_pr5,
    calc_sft_ccs_asym_a_by_pr,
    get_atom_symm_elems_by_atom_fract_xyz,
)

na = numpy.newaxis


def take_symmetry_elements_by_dictionary(dict_crystal: dict) -> tuple:
    """Symmetry elements of a crystal dictionary for the structure factors.

    Returns
    -------
    tuple
        reduced_symm_elems (13, n_symm), centrosymmetry (bool),
        centrosymmetry_position (4,) or None, translation_elems (4, n_trans):
        the reduced elements of a space group, or all the elements of
        full_symm_elems or full_mcif_elems (spatial part) with no
        translations and no centre of symmetry.
    """
    if all(key in dict_crystal for key in ("reduced_symm_elems", "centrosymmetry", "translation_elems")):
        centrosymmetry = dict_crystal["centrosymmetry"]
        centrosymmetry_position = dict_crystal["centrosymmetry_position"] if centrosymmetry else None
        return (dict_crystal["reduced_symm_elems"], centrosymmetry, centrosymmetry_position,
                dict_crystal["translation_elems"])
    translation_elems = numpy.array([[0], [0], [0], [1]], dtype=int)
    for key in ("full_symm_elems", "full_mcif_elems"):
        if key in dict_crystal:
            return dict_crystal[key][:13], False, None, translation_elems
    raise AttributeError("The symmetry elements have to be defined.")


def take_atom_fract_xyz_by_dictionary(dict_crystal: dict, atom_index):
    """Fractional coordinates (3, n) of the atoms atom_index (in atom_label)
    in the unit cell, with the constraints of their special positions."""
    return calc_m_v(
        dict_crystal["atom_site_sc_fract"][:, atom_index],
        numpy.mod(dict_crystal["atom_fract_xyz"][:, atom_index], 1),
        flag_m=False, flag_v=False)[0] + dict_crystal["atom_site_sc_b"][:, atom_index]


def take_atom_arguments_by_dictionary(dict_crystal: dict, atom_index, mag_atom_index) -> dict:
    """Arguments of the magnetic structure factor of the atoms atom_index
    (in atom_label) whose form factors are the rows mag_atom_index of
    atom_site_scat (mag_atom_*), with the flags of their refinement.

    The coordinates are taken with the constraints of the special positions,
    the displacements beta with the ones of atom_site_aniso.
    """
    atom_fract_xyz = take_atom_fract_xyz_by_dictionary(dict_crystal, atom_index)
    atom_beta = dict_crystal["atom_beta"]
    if "atom_site_aniso_sc_beta" in dict_crystal:
        atom_sc_beta = numpy.zeros((6,) + atom_beta.shape, dtype=float)
        atom_sc_beta[:, :, dict_crystal["atom_site_aniso_index"]] = dict_crystal["atom_site_aniso_sc_beta"]
        atom_beta = (atom_sc_beta * atom_beta[na, :, :]).sum(axis=1)
    return {
        "atom_fract_xyz": atom_fract_xyz,
        "atom_occupancy": dict_crystal["atom_occupancy"][atom_index],
        "atom_b_iso": dict_crystal["atom_b_iso"][atom_index],
        "atom_beta": atom_beta[:, atom_index],
        "atom_lande_factor": dict_crystal["mag_atom_lande_factor"][mag_atom_index],
        "atom_kappa": dict_crystal["mag_atom_kappa"][mag_atom_index],
        "atom_j0_parameters": dict_crystal["mag_atom_j0_parameters"][:, mag_atom_index],
        "atom_j2_parameters": dict_crystal["mag_atom_j2_parameters"][:, mag_atom_index],
        "atom_radial_slater": take_radial_slater(dict_crystal, mag_atom_index),
        "flag_unit_cell_parameters": bool(numpy.any(dict_crystal["flags_unit_cell_parameters"])),
        "flag_atom_fract_xyz": bool(numpy.any(dict_crystal["flags_atom_fract_xyz"][:, atom_index])),
        "flag_atom_occupancy": bool(numpy.any(dict_crystal["flags_atom_occupancy"][atom_index])),
        "flag_atom_b_iso": bool(numpy.any(dict_crystal["flags_atom_b_iso"][atom_index])),
        "flag_atom_beta": bool(numpy.any(dict_crystal["flags_atom_beta"][:, atom_index])),
        "flag_atom_lande_factor": bool(numpy.any(
            dict_crystal["flags_mag_atom_lande_factor"][mag_atom_index])),
        "flag_atom_kappa": bool(numpy.any(dict_crystal["flags_mag_atom_kappa"][mag_atom_index])),
    }


MAGNETIC_FORM_FACTOR_KEYS = (
    "mag_atom_lande_factor", "mag_atom_kappa", "mag_atom_j0_parameters", "mag_atom_j2_parameters")


def calc_sft_ccs_by_dictionary(
    dict_crystal, dict_in_out, flag_use_precalculated_data: bool = False
):
    """Calculate structure factor tensor in CCS (X||a*, Z||c) based on the information given in dictionary.
    Output information is written in the same dictionary.
    """
    if "unit_cell_parameters" not in dict_crystal:
        raise AttributeError("The following attributes have to be defined {'unit_cell_parameters'}")
    reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems = \
        take_symmetry_elements_by_dictionary(dict_crystal)
    if "index_hkl" not in dict_in_out:
        raise AttributeError("The following attributes have to be defined {'index_hkl'}")
    index_hkl = dict_in_out["index_hkl"]
    if any(key not in dict_crystal for key in MAGNETIC_FORM_FACTOR_KEYS):
        return numpy.zeros((9, index_hkl.shape[-1]), dtype=complex), {}

    d_atom = take_atom_arguments_by_dictionary(
        dict_crystal, dict_crystal["atom_para_index"], dict_crystal["mag_atom_para_index"])
    sft_ccs, dder = calc_sft_ccs(
        index_hkl, reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems,
        dict_crystal["unit_cell_parameters"],
        d_atom["atom_fract_xyz"], d_atom["atom_occupancy"], dict_crystal["atom_para_susceptibility"],
        d_atom["atom_b_iso"], d_atom["atom_beta"], d_atom["atom_lande_factor"], d_atom["atom_kappa"],
        d_atom["atom_j0_parameters"], d_atom["atom_j2_parameters"], dict_crystal["atom_para_sc_chi"],
        dict_in_out=dict_in_out, atom_para_radial_slater=d_atom["atom_radial_slater"],
        flag_only_orbital=dict_in_out.get("flag_only_orbital", False),
        flag_unit_cell_parameters=d_atom["flag_unit_cell_parameters"],
        flag_atom_para_fract_xyz=d_atom["flag_atom_fract_xyz"],
        flag_atom_para_occupancy=d_atom["flag_atom_occupancy"],
        flag_atom_para_susceptibility=bool(numpy.any(dict_crystal["flags_atom_para_susceptibility"])),
        flag_atom_para_b_iso=d_atom["flag_atom_b_iso"],
        flag_atom_para_beta=d_atom["flag_atom_beta"],
        flag_atom_para_lande_factor=d_atom["flag_atom_lande_factor"],
        flag_atom_para_kappa=d_atom["flag_atom_kappa"],
        flag_use_precalculated_data=flag_use_precalculated_data,
    )
    return sft_ccs, dder


def take_or_calc(dict_in_out: dict, key: str, flag_use_precalculated_data: bool, flag_changed: bool,
                 func, flag_dict: bool = True):
    """The value of dict_in_out[key] kept by the call before, or func() when
    it is not kept or the parameters it depends on changed (flag_changed);
    a calculated value is kept when flag_dict."""
    if flag_use_precalculated_data and (key in dict_in_out) and not flag_changed:
        return dict_in_out[key]
    value = func()
    if flag_dict:
        dict_in_out[key] = value
    return value


def calc_magnetic_atom_factors(  # noqa: PLR0913
    index_hkl, reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems,
    unit_cell_parameters, atom_fract_xyz, atom_b_iso, atom_beta, atom_lande_factor, atom_kappa,
    atom_j0_parameters, atom_j2_parameters, dict_in_out: dict | None = None,
    atom_radial_slater=None,
    flag_only_orbital: bool = False, flag_unit_cell_parameters: bool = False,
    flag_atom_fract_xyz: bool = False, flag_atom_b_iso: bool = False, flag_atom_beta: bool = False,
    flag_atom_lande_factor: bool = False, flag_atom_kappa: bool = False,
    flag_use_precalculated_data: bool = False,
) -> dict:
    """Factors of the magnetic structure factor of a set of atoms that do not
    depend on their moments: multiplicities, the phases pr_1 ... pr_4, the
    Cartesian rotations pr_5 of the symmetry elements, the magnetic form
    factors and the Debye-Waller factors.

    Shared by the structure factor tensor of the susceptibility
    (calc_sft_ccs) and the structure factor of the induced moments
    (calc_f_m_by_induced_moments_by_dictionary). The values of the call
    before are kept in dict_in_out (cleared when index_hkl changes) and
    taken again with flag_use_precalculated_data unless their parameters
    are refined.

    Returns
    -------
    dict
        "multiplicity" (n_atom,), "pr_1" (n_hkl, n_symm, n_atom), "pr_2"
        (n_hkl, n_symm), "pr_3" (n_hkl,), "pr_4" (n_hkl,), "pr_5"
        (9, n_symm), "form_factor" (n_hkl, n_atom), "debye_waller"
        (n_hkl, n_symm, n_atom) and the flags "flag_pr_1", "flag_pr_5",
        "flag_form_factor", "flag_debye_waller" of their change.
    """
    flag_dict = dict_in_out is not None
    if dict_in_out is None:
        dict_in_out = {}
    if "index_hkl" in dict_in_out and (
            dict_in_out["index_hkl"].shape != index_hkl.shape or numpy.any(dict_in_out["index_hkl"] != index_hkl)):
        dict_in_out.clear()
    dict_in_out["index_hkl"] = index_hkl
    reduced_symm_elems = reduced_symm_elems[:13]

    def calc_multiplicity():
        full_symm_elems = take_or_calc(
            dict_in_out, "full_symm_elems", True, False,
            lambda: calc_full_symm_elems_by_reduced(
                reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems),
            flag_dict=flag_dict)
        return calc_multiplicity_by_atom_symm_elems(
            full_symm_elems, get_atom_symm_elems_by_atom_fract_xyz(atom_fract_xyz))

    d_out = {
        "multiplicity": take_or_calc(dict_in_out, "atom_para_multiplicity", flag_use_precalculated_data,
                                     False, calc_multiplicity, flag_dict),
        "pr_1": take_or_calc(dict_in_out, "pr_1_atom_para", flag_use_precalculated_data, flag_atom_fract_xyz,
                             lambda: calc_pr1(index_hkl, reduced_symm_elems, atom_fract_xyz,
                                              flag_fract_xyz=flag_atom_fract_xyz)[0], flag_dict),
        "pr_2": take_or_calc(dict_in_out, "pr_2", flag_use_precalculated_data, False,
                             lambda: calc_pr2(index_hkl, reduced_symm_elems), flag_dict),
        "pr_3": take_or_calc(dict_in_out, "pr_3", flag_use_precalculated_data, False,
                             lambda: calc_pr3(index_hkl, translation_elems), flag_dict),
        "pr_4": take_or_calc(dict_in_out, "pr_4", flag_use_precalculated_data, False,
                             lambda: calc_pr4(index_hkl, centrosymmetry_position), flag_dict),
        "pr_5": take_or_calc(dict_in_out, "pr_5", flag_use_precalculated_data, flag_unit_cell_parameters,
                             lambda: calc_pr5(reduced_symm_elems, unit_cell_parameters,
                                              flag_unit_cell_parameters=flag_unit_cell_parameters)[0],
                             flag_dict),
    }
    flag_sthovl = flag_unit_cell_parameters
    sthovl = take_or_calc(dict_in_out, "sthovl", flag_use_precalculated_data, flag_sthovl,
                          lambda: calc_sthovl_by_unit_cell_parameters(
                              index_hkl, unit_cell_parameters,
                              flag_unit_cell_parameters=flag_unit_cell_parameters)[0], flag_dict)
    flag_form_factor = flag_sthovl or flag_atom_lande_factor or flag_atom_kappa
    # the form factor kept for the other choice of the orbital part is not used
    flag_orbital_changed = dict_in_out.get("flag_only_orbital", flag_only_orbital) != flag_only_orbital
    dict_in_out["flag_only_orbital"] = flag_only_orbital
    d_out["form_factor"] = take_or_calc(
        dict_in_out, "atom_para_form_factor", flag_use_precalculated_data,
        flag_form_factor or flag_orbital_changed,
        lambda: calc_form_factor(
            sthovl[:, na], atom_lande_factor[na, :], atom_kappa[na, :], atom_j0_parameters[:, na, :],
            atom_j2_parameters[:, na, :], flag_lande_factor=flag_atom_lande_factor,
            flag_only_orbital=flag_only_orbital, flag_sthovl=flag_sthovl, flag_kappa=flag_atom_kappa,
            radial_slater=atom_radial_slater)[0],
        flag_dict)
    flag_debye_waller = flag_sthovl or flag_atom_b_iso or flag_atom_beta
    # dimensions ["hkl", "reduced symmetry", "atom"]
    d_out["debye_waller"] = take_or_calc(
        dict_in_out, "atom_para_debye_waller_factor", flag_use_precalculated_data, flag_debye_waller,
        lambda: calc_dwf(
            index_hkl[:, :, na, na], sthovl[:, na, na], atom_b_iso[na, na, :], atom_beta[:, na, na, :],
            reduced_symm_elems[4:13, na, :, na], flag_sthovl=flag_sthovl, flag_b_iso=flag_atom_b_iso,
            flag_beta=flag_atom_beta)[0],
        flag_dict)
    d_out.update({"flag_pr_1": flag_atom_fract_xyz, "flag_pr_5": flag_unit_cell_parameters,
                  "flag_form_factor": flag_form_factor,
                  "flag_debye_waller": flag_atom_b_iso or flag_atom_beta})
    return d_out


def calc_sft_ccs(  # noqa: PLR0913
    index_hkl,
    reduced_symm_elems,
    centrosymmetry,
    centrosymmetry_position,
    translation_elems,
    unit_cell_parameters,
    atom_para_fract_xyz,
    atom_para_occupancy,
    atom_para_susceptibility,
    atom_para_b_iso,
    atom_para_beta,
    atom_para_lande_factor,
    atom_para_kappa,
    atom_para_j0_parameters,
    atom_para_j2_parameters,
    atom_para_sc_chi,
    dict_in_out: dict | None = None,
    atom_para_radial_slater=None,
    flag_only_orbital: bool = False,
    flag_unit_cell_parameters: bool = False,
    flag_atom_para_fract_xyz: bool = False,
    flag_atom_para_occupancy: bool = False,
    flag_atom_para_susceptibility: bool = False,
    flag_atom_para_b_iso: bool = False,
    flag_atom_para_beta: bool = False,
    flag_atom_para_lande_factor: bool = False,
    flag_atom_para_kappa: bool = False,
    flag_use_precalculated_data: bool = False,
):
    """Calculate structure factor tensor in Cartesian coordinate system with X||a*, Z||c in 10**-12 cm.
    Note, that the susceptibility parameters are given in mu_B.
    """
    flag_dict = dict_in_out is not None
    if dict_in_out is None:
        dict_in_out = {}
    d_factor = calc_magnetic_atom_factors(
        index_hkl, reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems,
        unit_cell_parameters, atom_para_fract_xyz, atom_para_b_iso, atom_para_beta, atom_para_lande_factor,
        atom_para_kappa, atom_para_j0_parameters, atom_para_j2_parameters, dict_in_out=dict_in_out,
        atom_radial_slater=atom_para_radial_slater,
        flag_only_orbital=flag_only_orbital, flag_unit_cell_parameters=flag_unit_cell_parameters,
        flag_atom_fract_xyz=flag_atom_para_fract_xyz, flag_atom_b_iso=flag_atom_para_b_iso,
        flag_atom_beta=flag_atom_para_beta, flag_atom_lande_factor=flag_atom_para_lande_factor,
        flag_atom_kappa=flag_atom_para_kappa, flag_use_precalculated_data=flag_use_precalculated_data)
    flag_debye_waller = d_factor["flag_debye_waller"]
    flag_sft_ccs_asym = (
        d_factor["flag_form_factor"]
        or flag_debye_waller
        or flag_atom_para_occupancy
        or flag_atom_para_susceptibility
        or d_factor["flag_pr_1"]
        or d_factor["flag_pr_5"]
    )
    dder_sft_ccs_asym: dict = {}

    def calc_asym():
        sft_ccs_asym, dder_asym = calc_sft_ccs_asym_a_by_pr(
            d_factor["multiplicity"], d_factor["debye_waller"], atom_para_occupancy, atom_para_susceptibility,
            atom_para_sc_chi, d_factor["pr_1"], d_factor["pr_2"], d_factor["pr_5"],
            flag_debye_waller=flag_debye_waller,
            flag_atom_para_occupancy=flag_atom_para_occupancy,
            flag_atom_para_susceptibility=flag_atom_para_susceptibility,
            flag_pr_1=d_factor["flag_pr_1"],
            flag_pr_5=d_factor["flag_pr_5"],
        )
        dder_sft_ccs_asym.update(dder_asym)
        return sft_ccs_asym

    sft_ccs_asym = take_or_calc(dict_in_out, "sft_ccs_asym", flag_use_precalculated_data, flag_sft_ccs_asym,
                                calc_asym, flag_dict)
    dder_sft_ccs: dict = {}

    def calc_tensor():
        sft_ccs, dder_tensor = calc_f_by_f_asym_a_pr(
            sft_ccs_asym, d_factor["form_factor"], d_factor["pr_3"], centrosymmetry, d_factor["pr_4"],
            flag_f_asym_a=flag_sft_ccs_asym, flag_scattering_length=d_factor["flag_form_factor"])
        dder_sft_ccs.update(dder_tensor)
        return sft_ccs

    sft_ccs = take_or_calc(dict_in_out, "sft_ccs", flag_use_precalculated_data, flag_sft_ccs_asym,
                           calc_tensor, flag_dict)

    dder: dict = {}
    # the callers keep their results unless a key is given: also for the
    # refined parameters without an analytical derivative
    for flag, key in ((flag_unit_cell_parameters, "unit_cell_parameters"),
                      (flag_atom_para_fract_xyz, "atom_para_fract_xyz"),
                      (flag_atom_para_occupancy, "atom_para_occupancy"),
                      (flag_atom_para_b_iso, "atom_para_b_iso"),
                      (flag_atom_para_beta, "atom_para_beta"),
                      (flag_atom_para_lande_factor, "atom_para_lande_factor"),
                      (flag_atom_para_kappa, "atom_para_kappa")):
        if flag:
            dder[key] = None
    if flag_atom_para_susceptibility:
        dder["atom_para_susceptibility"] = (
            dder_sft_ccs["f_asym_a_real"][:, na, :, :]
            * dder_sft_ccs_asym["atom_para_susceptibility"]
            + dder_sft_ccs["f_asym_a_imag"][:, na, :, :]
            * dder_sft_ccs_asym["atom_para_susceptibility"]
        )
    return sft_ccs, dder


def calc_f_m_by_induced_moments_by_dictionary(  # noqa: PLR0913
        dict_crystal: dict, dict_in_out: dict, index_hkl, field_ccs, temperature,
        flag_susceptibility: bool = True, flag_use_precalculated_data: bool = False,
        flag_atom_cef_parameters: bool = False):
    """Magnetic structure factor of the moments induced by the field.

    The moments of the copies of the atoms with a model of their induced
    moment (g-tensor, table of moments and, with flag_susceptibility, the
    susceptibility; numerics/magnetism/induced_moments.py) are summed with
    the phases, form factors and Debye-Waller factors of
    calc_magnetic_atom_factors, as the tensor of the susceptibility is in
    calc_sft_ccs. The field may differ from one reflection to another and
    have several directions for each one (powder averaging).

    Parameters
    ----------
    dict_crystal : dict
        Crystal dictionary.
    dict_in_out : dict
        Kept values of the factors (its own for these atoms).
    index_hkl : numpy.ndarray
        Reflections, shape (3, n_hkl).
    field_ccs : numpy.ndarray
        Magnetic field in T, Cartesian x || a*, z || c: shape (3,) for all
        the reflections, (3, n_hkl), or (3, n_hkl, n_direction).
    temperature : float
        Temperature in K (the g-tensor needs it).
    flag_susceptibility : bool
        Take the atoms with the susceptibility too.
    flag_use_precalculated_data : bool
        Take the kept factors when their parameters are not refined.
    flag_atom_cef_parameters : bool
        Give the derivatives over the Stevens parameters refined
        (flags_atom_cef_parameters).

    Returns
    -------
    tuple
        Structure factor in 10^-12 cm, complex, Cartesian; shape (3, n_hkl)
        or (3, n_hkl, n_direction) as the field; and the dictionary of the
        derivatives: "atom_cef_parameters" in 10^-12 cm/meV, shape of the
        structure factor + (27, n_atom_cef), when they are asked and
        refined.
    """
    from cryspy.numerics.magnetism.induced_moments import (
        calc_axial_rotations,
        calc_induced_moments_by_dictionary,
        take_induced_atom_index,
    )
    n_hkl = index_hkl.shape[1]
    field = numpy.asarray(field_ccs, dtype=float)
    if field.ndim == 1:
        field = numpy.repeat(field[:, na], n_hkl, axis=1)
    flag_directions = field.ndim == 3
    if not flag_directions:
        field = field[:, :, na]
    n_direction = field.shape[2]
    atom_index = take_induced_atom_index(dict_crystal, flag_susceptibility=flag_susceptibility)
    if atom_index.size == 0 or any(key not in dict_crystal for key in MAGNETIC_FORM_FACTOR_KEYS):
        f_m = numpy.zeros((3, n_hkl, n_direction), dtype=complex)
        return (f_m if flag_directions else f_m[:, :, 0]), {}
    mag_atom_index = take_mag_atom_index(dict_crystal, atom_index)
    d_atom = take_atom_arguments_by_dictionary(dict_crystal, atom_index, mag_atom_index)
    reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems = \
        take_symmetry_elements_by_dictionary(dict_crystal)
    d_factor = calc_magnetic_atom_factors(
        index_hkl, reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems,
        dict_crystal["unit_cell_parameters"], d_atom["atom_fract_xyz"], d_atom["atom_b_iso"],
        d_atom["atom_beta"], d_atom["atom_lande_factor"], d_atom["atom_kappa"],
        d_atom["atom_j0_parameters"], d_atom["atom_j2_parameters"], dict_in_out=dict_in_out,
        atom_radial_slater=d_atom["atom_radial_slater"],
        flag_unit_cell_parameters=d_atom["flag_unit_cell_parameters"],
        flag_atom_fract_xyz=d_atom["flag_atom_fract_xyz"], flag_atom_b_iso=d_atom["flag_atom_b_iso"],
        flag_atom_beta=d_atom["flag_atom_beta"], flag_atom_lande_factor=d_atom["flag_atom_lande_factor"],
        flag_atom_kappa=d_atom["flag_atom_kappa"], flag_use_precalculated_data=flag_use_precalculated_data)
    n_symm = d_factor["pr_2"].shape[1]
    moments, dder_moments = calc_induced_moments_by_dictionary(
        dict_crystal, field.reshape((3, -1)), temperature, calc_axial_rotations(d_factor["pr_5"]),
        flag_susceptibility=flag_susceptibility, flag_atom_cef_parameters=flag_atom_cef_parameters)
    moments = moments.reshape((3, n_hkl, n_direction, n_symm, atom_index.size))
    # weight of copy s of atom a at reflection h, as in calc_sft_ccs_asym_a_by_pr
    weight = (MAGNETIC_SCATTERING_LENGTH * d_factor["pr_2"][:, :, na] * d_factor["pr_1"]
              * d_factor["debye_waller"]
              * (d_factor["multiplicity"] * d_atom["atom_occupancy"])[na, na, :]) / n_symm
    f_asym_a = numpy.einsum("hsa,ihdsa->idha", weight, moments).reshape((3 * n_direction, n_hkl, -1))
    f_m = calc_f_by_f_asym_a_pr(f_asym_a, d_factor["form_factor"], d_factor["pr_3"], centrosymmetry,
                                d_factor["pr_4"])[0]
    f_m = f_m.reshape((3, n_direction, n_hkl)).transpose(0, 2, 1)
    dder = {}
    if "atom_cef_parameters" in dder_moments:
        # the atoms with the crystal field are the last ones of atom_index
        n_atom_cef = dict_crystal["atom_cef_index"].size
        der_moment = dder_moments["atom_cef_parameters"]
        der_moment = der_moment.reshape((3, n_hkl, n_direction, n_symm) + der_moment.shape[-2:])
        # every parameter of every atom as a component: (3 n_direction 27, n_hkl, n_atom_cef)
        f_asym_a_der = numpy.einsum("hsa,ihdspa->idpha", weight[:, :, -n_atom_cef:], der_moment).reshape(
            (-1, n_hkl, n_atom_cef))
        form_factor_cef = d_factor["form_factor"][..., -n_atom_cef:]
        der_f_m = numpy.stack([
            calc_f_by_f_asym_a_pr(f_asym_a_der[:, :, i_atom:i_atom + 1], form_factor_cef[..., i_atom:i_atom + 1],
                                  d_factor["pr_3"], centrosymmetry, d_factor["pr_4"])[0]
            for i_atom in range(n_atom_cef)], axis=-1)
        # (3, n_direction, 27, n_hkl, n_atom_cef) -> (3, n_hkl, n_direction, 27, n_atom_cef)
        der_f_m = der_f_m.reshape((3, n_direction, -1, n_hkl, n_atom_cef)).transpose(0, 3, 1, 2, 4)
        dder["atom_cef_parameters"] = der_f_m if flag_directions else der_f_m[:, :, 0]
    return (f_m if flag_directions else f_m[:, :, 0]), dder


def take_mag_atom_index(dict_crystal: dict, atom_index):
    """Rows of atom_site_scat (mag_atom_*) of the atoms atom_index."""
    mag_atom_label = list(dict_crystal["mag_atom_label"])
    l_index = []
    for label in dict_crystal["atom_label"][atom_index]:
        if label not in mag_atom_label:
            raise ValueError(
                f"The magnetic atom '{label:}' has no row in atom_site_scat: its magnetic form "
                "factor is not known.")
        l_index.append(mag_atom_label.index(label))
    return numpy.array(l_index, dtype=int)


def calc_f_m_perp_ordered_by_dictionary(  # noqa: PLR0915
    dict_crystal, dict_in_out, flag_use_precalculated_data: bool = False
):
    dict_crystal_keys = dict_crystal.keys()
    dict_in_out_keys = dict_in_out.keys()
    necessary_crystal_keys = set(["unit_cell_parameters", "full_mcif_elems"])
    diff_set_crystal = necessary_crystal_keys.difference(
        set(dict_crystal_keys)
    )
    if len(diff_set_crystal) != 0:
        raise AttributeError(
            f"The following attributes have to be defined {diff_set_crystal:}"
        )

    necessary_in_out_keys = set(
        [
            "index_hkl",
        ]
    )
    diff_set_in_out = necessary_in_out_keys.difference(set(dict_in_out_keys))
    if len(diff_set_in_out) != 0:
        raise AttributeError(
            f"The following attributes have to be defined {diff_set_in_out:}"
        )

    index_hkl = dict_in_out["index_hkl"]

    non_zero_keys = set(
        [
            "mag_atom_lande_factor",
            "mag_atom_kappa",
            "mag_atom_j0_parameters",
            "mag_atom_j2_parameters",
        ]
    )
    diff_set_crystal = non_zero_keys.difference(set(dict_crystal_keys))

    if len(diff_set_crystal) != 0:
        sft_ccs = numpy.zeros((3, index_hkl.shape[-1]), dtype=complex)
        dder: dict = {}
        return sft_ccs, dder

    if "flag_only_orbital" in dict_in_out_keys:
        flag_only_orbital = dict_in_out["flag_only_orbital"]
    else:
        flag_only_orbital = False

    full_mcif_elems = dict_crystal["full_mcif_elems"]

    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    atom_ordered_index = dict_crystal["atom_ordered_index"]
    atom_ordered_fract_xyz = dict_crystal["atom_fract_xyz"][
        :, atom_ordered_index
    ]
    atom_ordered_sc_fract = dict_crystal["atom_site_sc_fract"][
        :, atom_ordered_index
    ]
    atom_ordered_sc_b = dict_crystal["atom_site_sc_b"][:, atom_ordered_index]
    atom_ordered_fract_xyz = (
        calc_m_v(
            atom_ordered_sc_fract,
            numpy.mod(atom_ordered_fract_xyz, 1),
            flag_m=False,
            flag_v=False,
        )[0]
        + atom_ordered_sc_b
    )

    atom_ordered_occupancy = dict_crystal["atom_occupancy"][atom_ordered_index]
    atom_ordered_b_iso = dict_crystal["atom_b_iso"][atom_ordered_index]
    atom_beta = dict_crystal["atom_beta"]
    if "atom_site_aniso_sc_beta" in dict_crystal_keys:
        atom_site_aniso_sc_beta = dict_crystal["atom_site_aniso_sc_beta"]
        atom_site_aniso_index = dict_crystal["atom_site_aniso_index"]
        atom_sc_beta = numpy.zeros((6,) + atom_beta.shape, dtype=float)
        atom_sc_beta[:, :, atom_site_aniso_index] = atom_site_aniso_sc_beta
        atom_beta = (atom_sc_beta * numpy.expand_dims(atom_beta, axis=0)).sum(
            axis=1
        )
    atom_ordered_beta = atom_beta[:, atom_ordered_index]

    mag_atom_ordered_index = dict_crystal["mag_atom_ordered_index"]
    atom_ordered_lande_factor = dict_crystal["mag_atom_lande_factor"][
        mag_atom_ordered_index
    ]
    atom_ordered_kappa = dict_crystal["mag_atom_kappa"][mag_atom_ordered_index]
    atom_ordered_j0_parameters = dict_crystal["mag_atom_j0_parameters"][
        :, mag_atom_ordered_index
    ]
    atom_ordered_j2_parameters = dict_crystal["mag_atom_j2_parameters"][
        :, mag_atom_ordered_index
    ]
    atom_ordered_radial_slater = take_radial_slater(dict_crystal, mag_atom_ordered_index)

    atom_ordered_moment_crystalaxis_dn = dict_crystal[
        "atom_ordered_moment_crystalaxis_dn"
    ]
    flags_atom_ordered_moment_crystalaxis_dn = dict_crystal[
        "flags_atom_ordered_moment_crystalaxis_dn"
    ]
    flag_unit_cell_parameters = bool(numpy.any(
        dict_crystal["flags_unit_cell_parameters"]
    ))
    flag_atom_ordered_fract_xyz = bool(numpy.any(
        dict_crystal["flags_atom_fract_xyz"][:, atom_ordered_index]
    ))
    flag_atom_ordered_occupancy = bool(numpy.any(
        dict_crystal["flags_atom_occupancy"][atom_ordered_index]
    ))
    flag_atom_ordered_b_iso = bool(numpy.any(
        dict_crystal["flags_atom_b_iso"][atom_ordered_index]
    ))
    flag_atom_ordered_beta = bool(numpy.any(
        dict_crystal["flags_atom_beta"][:, atom_ordered_index]
    ))
    flag_atom_ordered_lande_factor = bool(numpy.any(
        dict_crystal["flags_mag_atom_lande_factor"][mag_atom_ordered_index]
    ))
    flag_atom_ordered_kappa = bool(numpy.any(
        dict_crystal["flags_mag_atom_kappa"][mag_atom_ordered_index]
    ))

    flag_sthovl = flag_unit_cell_parameters
    if (
        flag_use_precalculated_data
        and ("sthovl" in dict_in_out_keys)
        and not (flag_sthovl)
    ):
        sthovl = dict_in_out["sthovl"]
    else:
        sthovl, dder_sthovl = calc_sthovl_by_unit_cell_parameters(
            index_hkl,
            unit_cell_parameters,
            flag_unit_cell_parameters=flag_unit_cell_parameters,
        )
        dict_in_out["sthovl"] = sthovl

    atom_ordered_form_factor, dder_ff = calc_form_factor(
        sthovl[:, na],
        atom_ordered_lande_factor[na, :],
        atom_ordered_kappa[na, :],
        atom_ordered_j0_parameters[:, na, :],
        atom_ordered_j2_parameters[:, na, :],
        flag_lande_factor=flag_atom_ordered_lande_factor,
        flag_only_orbital=flag_only_orbital,
        flag_sthovl=flag_sthovl,
        flag_kappa=flag_atom_ordered_kappa,
        radial_slater=atom_ordered_radial_slater,
    )
    # [N_hkl, N_symm or 1, N_atom]: multipoles replace the spherical form
    # factor of their atoms (the same function serves superspace groups)
    magnetic_form_factor = calc_magnetic_form_factor_with_multipoles_by_dictionary(
        dict_crystal,
        index_hkl,
        full_mcif_elems[4:13, :],
        dict_crystal["atom_ordered_label"],
        atom_ordered_form_factor,
    )

    flag_atom_ordered_moment_crystalaxis_dn = bool(numpy.any(
        flags_atom_ordered_moment_crystalaxis_dn
    ))
    f_m_perp_o, dder = calc_f_m_perp_ordered(
        index_hkl,
        full_mcif_elems,
        unit_cell_parameters,
        atom_ordered_fract_xyz,
        atom_ordered_occupancy,
        atom_ordered_moment_crystalaxis_dn,
        atom_ordered_b_iso,
        atom_ordered_beta,
        atom_ordered_lande_factor,
        atom_ordered_kappa,
        atom_ordered_j0_parameters,
        atom_ordered_j2_parameters,
        magnetic_form_factor,
        dict_in_out=dict_in_out,
        atom_ordered_radial_slater=atom_ordered_radial_slater,
        flag_only_orbital=flag_only_orbital,
        flag_unit_cell_parameters=flag_unit_cell_parameters,
        flag_atom_ordered_fract_xyz=flag_atom_ordered_fract_xyz,
        flag_atom_ordered_occupancy=flag_atom_ordered_occupancy,
        flag_atom_ordered_moment_crystalaxis_dn=flag_atom_ordered_moment_crystalaxis_dn,
        flag_atom_ordered_b_iso=flag_atom_ordered_b_iso,
        flag_atom_ordered_beta=flag_atom_ordered_beta,
        flag_atom_ordered_lande_factor=flag_atom_ordered_lande_factor,
        flag_atom_ordered_kappa=flag_atom_ordered_kappa,
        flag_use_precalculated_data=flag_use_precalculated_data,
    )
    return f_m_perp_o, dder


def calc_f_m_perp_ordered(  # noqa: C901, PLR0912, PLR0913, PLR0915
    index_hkl,
    full_mcif_elems,
    unit_cell_parameters,
    atom_ordered_fract_xyz,
    atom_ordered_occupancy,
    atom_ordered_moment_crystalaxis_dn,
    atom_ordered_b_iso,
    atom_ordered_beta,
    atom_ordered_lande_factor,
    atom_ordered_kappa,
    atom_ordered_j0_parameters,
    atom_ordered_j2_parameters,
    magnetic_form_factor,
    dict_in_out: dict | None = None,
    atom_ordered_radial_slater=None,
    flag_only_orbital: bool = False,
    flag_unit_cell_parameters: bool = False,
    flag_atom_ordered_fract_xyz: bool = False,
    flag_atom_ordered_occupancy: bool = False,
    flag_atom_ordered_moment_crystalaxis_dn: bool = False,
    flag_atom_ordered_b_iso: bool = False,
    flag_atom_ordered_beta: bool = False,
    flag_atom_ordered_lande_factor: bool = False,
    flag_atom_ordered_kappa: bool = False,
    flag_use_precalculated_data: bool = False,
):

    flag_dict = dict_in_out is not None
    if dict_in_out is None:
        dict_in_out = {}
    dict_in_out_keys = dict_in_out.keys()
    if "index_hkl" in dict_in_out_keys:
        if numpy.any(dict_in_out["index_hkl"] != index_hkl):
            dict_in_out.clear()
            dict_in_out["index_hkl"] = index_hkl

    if flag_use_precalculated_data and (
        "atom_ordered_multiplicity" in dict_in_out_keys
    ):
        atom_ordered_multiplicity = dict_in_out["atom_ordered_multiplicity"]
    else:
        atom_symm_elems = get_atom_symm_elems_by_atom_fract_xyz(
            atom_ordered_fract_xyz
        )

        atom_ordered_multiplicity = calc_multiplicity_by_atom_symm_elems(
            full_mcif_elems[:13], atom_symm_elems
        )
        if flag_dict:
            dict_in_out["atom_ordered_multiplicity"] = (
                atom_ordered_multiplicity
            )

    if (
        flag_use_precalculated_data
        and ("pr_1_atom_ordered" in dict_in_out_keys)
        and not (flag_atom_ordered_fract_xyz)
    ):
        pr_1 = dict_in_out["pr_1_atom_ordered"]
    else:
        pr_1, dder_pr_1 = calc_pr1(
            index_hkl,
            full_mcif_elems[:13],
            atom_ordered_fract_xyz,
            flag_fract_xyz=flag_atom_ordered_fract_xyz,
        )
        if flag_dict:
            dict_in_out["pr_1_atom_ordered"] = pr_1

    if flag_use_precalculated_data and ("pr_2" in dict_in_out_keys):
        pr_2 = dict_in_out["pr_2"]
    else:
        pr_2 = calc_pr2(index_hkl, full_mcif_elems[:13])
        if flag_dict:
            dict_in_out["pr_2"] = pr_2

    flag_sthovl = flag_unit_cell_parameters
    if (
        flag_use_precalculated_data
        and ("sthovl" in dict_in_out_keys)
        and not (flag_sthovl)
    ):
        sthovl = dict_in_out["sthovl"]
    else:
        sthovl, dder_sthovl = calc_sthovl_by_unit_cell_parameters(
            index_hkl,
            unit_cell_parameters,
            flag_unit_cell_parameters=flag_unit_cell_parameters,
        )
        if flag_dict:
            dict_in_out["sthovl"] = sthovl

    flag_hh = True
    if "flag_only_orbital" in dict_in_out_keys:
        flag_hh = flag_only_orbital == dict_in_out["flag_only_orbital"]
    dict_in_out["flag_only_orbital"] = flag_only_orbital

    flag_atom_ordered_form_factor = (
        flag_atom_ordered_lande_factor
        or flag_sthovl
        or flag_atom_ordered_kappa
    )
    if (
        flag_use_precalculated_data
        and ("atom_ordered_form_factor" in dict_in_out_keys)
        and not (flag_atom_ordered_form_factor)
        and flag_hh
    ):
        atom_ordered_form_factor = dict_in_out["atom_ordered_form_factor"]
    else:
        atom_ordered_form_factor, dder_ff = calc_form_factor(
            sthovl[:, na],
            atom_ordered_lande_factor[na, :],
            atom_ordered_kappa[na, :],
            atom_ordered_j0_parameters[:, na, :],
            atom_ordered_j2_parameters[:, na, :],
            flag_lande_factor=flag_atom_ordered_lande_factor,
            flag_only_orbital=flag_only_orbital,
            flag_sthovl=flag_sthovl,
            flag_kappa=flag_atom_ordered_kappa,
            radial_slater=atom_ordered_radial_slater,
        )
        if flag_dict:
            dict_in_out["atom_ordered_form_factor"] = atom_ordered_form_factor

    # dimensions ["hkl", "reduced symmetry", "atom"]
    flag_debye_waller_factor = (
        flag_sthovl or flag_atom_ordered_b_iso or flag_atom_ordered_beta
    )
    if (
        flag_use_precalculated_data
        and ("atom_ordered_debye_waller_factor" in dict_in_out_keys)
        and not (flag_debye_waller_factor)
    ):
        debye_waller_factor = dict_in_out["atom_ordered_debye_waller_factor"]
    else:
        debye_waller_factor, dder_dw = calc_dwf(
            index_hkl[:, :, na, na],
            sthovl[:, na, na],
            atom_ordered_b_iso[na, na, :],
            atom_ordered_beta[:, na, na, :],
            full_mcif_elems[4:13, na, :, na],
            flag_sthovl=flag_sthovl,
            flag_b_iso=flag_atom_ordered_b_iso,
            flag_beta=flag_atom_ordered_beta,
        )
        if flag_dict:
            dict_in_out["atom_ordered_debye_waller_factor"] = (
                debye_waller_factor
            )


    # moments along the unit vectors of a, b, c (mCIF crystalaxis) in the
    # Cartesian system x || a*, z || c; the rotation of an operation acts
    # on them as R_ccs = M R M^-1 (M: the cell vectors in Cartesian axes).
    # In an oblique cell neither m_norm nor R may be applied twice.
    m_norm, der_m_norm = calc_m_m_norm_by_unit_cell_parameters(
        unit_cell_parameters,
        flag_unit_cell_parameters=flag_unit_cell_parameters,
    )
    atom_ordered_moment_ccs = calc_m_v(
        m_norm, atom_ordered_moment_crystalaxis_dn, flag_m=False, flag_v=False
    )[0]
    r_direct = full_mcif_elems[4:13, :]
    m_m = calc_m_m_by_unit_cell_parameters(
        unit_cell_parameters,
        flag_unit_cell_parameters=flag_unit_cell_parameters,
    )[0]
    r_ccs = calc_m1_m2_inv_m1(m_m, r_direct)[0]
    rm_ccs = calc_m_v(
        r_ccs[:, :, na],
        atom_ordered_moment_ccs[:, na, :],
        flag_m=False,
        flag_v=False,
    )[0]
    det_r, der_det_r = calc_det_m(r_ccs)
    theta_s = full_mcif_elems[13, :]
    # det_r is taken into account when multiplication on r_direct is performed
    moment_ccs = MAGNETIC_SCATTERING_LENGTH * rm_ccs * (theta_s * det_r)[na, :, na]

    # [N_atom]
    hh_1 = atom_ordered_multiplicity * atom_ordered_occupancy
    # [N_hkl, N_atom]
    hh_2 = hh_1[na, :]
    # [N_hkl, N_s, N_atom]
    hh_3 = pr_1 * debye_waller_factor * magnetic_form_factor * hh_2[:, na, :]
    # [3, N_hkl]
    f_m = (
        pr_2[na, :, :]
        * (hh_3[na, :, :, :] * moment_ccs[:, na, :, :]).sum(axis=3)
    ).sum(axis=2) / pr_2.shape[-1]
    eq_ccs, dder_eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
        index_hkl,
        unit_cell_parameters,
        flag_unit_cell_parameters=flag_unit_cell_parameters,
    )
    dict_in_out["eq_ccs"] = eq_ccs

    dict_in_out["f_m_o"] = f_m

    flag_f_m = False
    f_m_perp_o, dder_f_m_perp_o = calc_vector_product_v1_v2_v1(
        eq_ccs, f_m, flag_v1=flag_unit_cell_parameters, flag_v2=flag_f_m
    )
    dict_in_out["f_m_perp_o"] = f_m_perp_o
    # every refined parameter it depends on, without an analytical
    # derivative: the callers keep their results unless a key is given
    d_flag = {
        "unit_cell_parameters": flag_unit_cell_parameters,
        "atom_ordered_fract_xyz": flag_atom_ordered_fract_xyz,
        "atom_ordered_occupancy": flag_atom_ordered_occupancy,
        "atom_ordered_moment_crystalaxis_dn": flag_atom_ordered_moment_crystalaxis_dn,
        "atom_ordered_b_iso": flag_atom_ordered_b_iso,
        "atom_ordered_beta": flag_atom_ordered_beta,
        "atom_ordered_lande_factor": flag_atom_ordered_lande_factor,
        "atom_ordered_kappa": flag_atom_ordered_kappa,
    }
    dder = {name: None for name, flag in d_flag.items() if flag}
    return f_m_perp_o, dder


def calc_bulk_susceptibility_by_dictionary(
    dict_crystal, dict_in_out, flag_use_precalculated_data: bool = False
):
    """Susceptibility tensor of the unit cell (9, μB/T, Cartesian x || a*,
    z || c) of the atoms with atom_site_susceptibility and its error bars."""
    if "unit_cell_parameters" not in dict_crystal:
        raise AttributeError("The following attributes have to be defined {'unit_cell_parameters'}")
    reduced_symm_elems, centrosymmetry, centrosymmetry_position, translation_elems = \
        take_symmetry_elements_by_dictionary(dict_crystal)
    atom_para_index = dict_crystal["atom_para_index"]
    bulk_susceptibility, dder = calc_bulk_susceptibility(
        reduced_symm_elems[:13],
        centrosymmetry,
        centrosymmetry_position,
        translation_elems,
        dict_crystal["unit_cell_parameters"],
        take_atom_fract_xyz_by_dictionary(dict_crystal, atom_para_index),
        dict_crystal["atom_occupancy"][atom_para_index],
        dict_crystal["atom_para_susceptibility"],
        dict_crystal["atom_para_sc_chi"],
        dict_in_out=dict_in_out,
        flag_unit_cell_parameters=bool(numpy.any(dict_crystal["flags_unit_cell_parameters"])),
        flag_atom_para_fract_xyz=bool(numpy.any(dict_crystal["flags_atom_fract_xyz"][:, atom_para_index])),
        flag_atom_para_occupancy=bool(numpy.any(dict_crystal["flags_atom_occupancy"][atom_para_index])),
        flag_atom_para_susceptibility=bool(numpy.any(dict_crystal["flags_atom_para_susceptibility"])),
        flag_use_precalculated_data=flag_use_precalculated_data,
    )
    error_bars = numpy.zeros_like(bulk_susceptibility)
    if "atom_para_susceptibility" in dder.keys():
        dder_aps = dder["atom_para_susceptibility"]
        sigma_aps = dict_crystal["atom_para_susceptibility_sigma"]
        error_bars = numpy.sum(
            dder_aps * numpy.expand_dims(sigma_aps, axis=0), axis=1
        )

    return bulk_susceptibility, error_bars


def calc_bulk_susceptibility(  # noqa: PLR0913
    reduced_symm_elems,
    centrosymmetry,
    centrosymmetry_position,
    translation_elems,
    unit_cell_parameters,
    atom_para_fract_xyz,
    atom_para_occupancy,
    atom_para_susceptibility,
    atom_para_sc_chi,
    dict_in_out: dict | None = None,
    flag_unit_cell_parameters: bool = False,
    flag_atom_para_fract_xyz: bool = False,
    flag_atom_para_occupancy: bool = False,
    flag_atom_para_susceptibility: bool = False,
    flag_use_precalculated_data: bool = False,
):

    flag_dict = dict_in_out is not None
    if dict_in_out is None:
        dict_in_out = {}
    dict_in_out_keys = dict_in_out.keys()

    if flag_use_precalculated_data and (
        "atom_para_multiplicity" in dict_in_out_keys
    ):
        atom_para_multiplicity = dict_in_out["atom_para_multiplicity"]
    else:
        atom_symm_elems = get_atom_symm_elems_by_atom_fract_xyz(
            atom_para_fract_xyz
        )

        if "full_symm_elems" in dict_in_out_keys:
            full_symm_elems = dict_in_out["full_symm_elems"]
        else:
            full_symm_elems = calc_full_symm_elems_by_reduced(
                reduced_symm_elems,
                centrosymmetry,
                centrosymmetry_position,
                translation_elems,
            )
            if flag_dict:
                dict_in_out["full_symm_elems"] = full_symm_elems
        atom_para_multiplicity = calc_multiplicity_by_atom_symm_elems(
            full_symm_elems, atom_symm_elems
        )
        if flag_dict:
            dict_in_out["atom_para_multiplicity"] = atom_para_multiplicity

    flag_pr_5 = flag_unit_cell_parameters
    if (
        flag_use_precalculated_data
        and ("pr_5" in dict_in_out_keys)
        and not (flag_pr_5)
    ):
        pr_5 = dict_in_out["pr_5"]
    else:
        pr_5, dder_pr_5 = calc_pr5(
            reduced_symm_elems,
            unit_cell_parameters,
            flag_unit_cell_parameters=flag_unit_cell_parameters,
        )
        if flag_dict:
            dict_in_out["pr_5"] = pr_5

    mas_constr = (atom_para_sc_chi * atom_para_susceptibility[na, :, :]).sum(
        axis=1
    )

    hh, dder_hh = calc_m_q_inv_m(
        pr_5[:, :, na],
        mas_constr[:, na, :],
        flag_m=False,
        flag_q=flag_atom_para_susceptibility,
    )

    chi_bulk = (
        ((atom_para_multiplicity * atom_para_occupancy)[na, na, :] * hh).sum(
            axis=2
        )
    ).sum(axis=1) / pr_5.shape[-1]
    dder: dict = {}
    return chi_bulk, dder
