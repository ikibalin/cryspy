"""Neutron structure factors of a crystal phase at its reflections and the
integrated intensities of a 1D powder pattern (constant wavelength and time
of flight), shared by the calculations of pd, pd2d and tof.

The magnetic part is a paramagnetic one (the tensor of the susceptibility
of atom_site_susceptibility, atom_para_*), an ordered one (the moments of a
magnetic space group, atom_ordered_*) or both. The structure factors are in
10^-12 cm, the tensor and the moments in the Cartesian system x || a*,
z || c (CCS).
"""
import numpy

from cryspy.A_functions_base.integrated_intensity_powder_diffraction import (
    calc_powder_iint_1d_mix,
    calc_powder_iint_1d_ordered,
    calc_powder_iint_1d_para,
)
from cryspy.A_functions_base.matrix_operations import calc_m1_m2_m1t, calc_m_v
from cryspy.A_functions_base.structure_factor import (
    calc_f_m_perp_ordered_by_dictionary,
    calc_f_nucl_by_dictionary,
    calc_index_hkl_multiplicity_in_range,
    calc_sft_ccs_by_dictionary,
)
from cryspy.A_functions_base.unit_cell import calc_matrix_t


def calc_phase_structure_factors(dict_crystal: dict, dict_in_out_phase: dict, index_hkl, unit_cell_parameters,
                                 flag_unit_cell_parameters: bool = False,
                                 flag_use_precalculated_data: bool = False) -> dict:
    """Nuclear structure factor of a phase and its magnetic part at the
    reflections index_hkl (3, n_hkl).

    Returns
    -------
    dict
        "f_nucl" (n_hkl,) complex with "flag_f_nucl" (it changes with the
        refined parameters); with paramagnetic atoms "tensor_sigma" (9, n_hkl)
        with "flag_tensor_sigma"; with ordered moments "f_m_perp_o" (3, n_hkl)
        with "flag_f_m_perp_o"; "flag_para" and "flag_ordered".
    """
    dict_crystal_keys = dict_crystal.keys()
    f_nucl, dder_f_nucl = calc_f_nucl_by_dictionary(
        dict_crystal, dict_in_out_phase, flag_use_precalculated_data=flag_use_precalculated_data)
    d_out = {"f_nucl": f_nucl, "flag_f_nucl": len(dder_f_nucl.keys()) > 0,
             "flag_para": False, "flag_ordered": False}
    if "atom_para_index" in dict_crystal_keys and "atom_para_susceptibility" in dict_crystal_keys:
        sft_ccs, dder_sft_ccs = calc_sft_ccs_by_dictionary(
            dict_crystal, dict_in_out_phase, flag_use_precalculated_data=flag_use_precalculated_data)
        flag_sft_ccs = len(dder_sft_ccs.keys()) > 0
        matrix_t = calc_matrix_t(index_hkl, unit_cell_parameters,
                                 flag_unit_cell_parameters=flag_unit_cell_parameters)[0]
        d_out["tensor_sigma"] = calc_m1_m2_m1t(
            matrix_t, sft_ccs, flag_m1=flag_sft_ccs, flag_m2=flag_unit_cell_parameters)[0]
        d_out["flag_tensor_sigma"] = flag_sft_ccs or flag_unit_cell_parameters
        d_out["flag_para"] = True
    if "atom_ordered_index" in dict_crystal_keys:
        f_m_perp_o_ccs, dder_f_m_perp_o_ccs = calc_f_m_perp_ordered_by_dictionary(
            dict_crystal, dict_in_out_phase, flag_use_precalculated_data=flag_use_precalculated_data)
        flag_f_m_perp_o = len(dder_f_m_perp_o_ccs.keys()) > 0
        matrix_t = calc_matrix_t(index_hkl, unit_cell_parameters,
                                 flag_unit_cell_parameters=flag_unit_cell_parameters)[0]
        d_out["f_m_perp_o"] = calc_m_v(
            matrix_t, f_m_perp_o_ccs, flag_m=flag_unit_cell_parameters, flag_v=flag_f_m_perp_o)[0]
        d_out["flag_f_m_perp_o"] = flag_f_m_perp_o
        d_out["flag_ordered"] = True
    return d_out


def calc_powder_iint_1d_of_phase(d_factor: dict, beam_polarization, flipper_efficiency, magnetic_field,
                                 dict_in_out_phase: dict, flag_use_precalculated_data: bool = False,
                                 flags_beam_polarization: bool = False,
                                 flags_flipper_efficiency: bool = False) -> tuple:
    """Integrated intensities (I+, I-) of the reflections of a phase in a 1D
    powder pattern for the two polarizations of the beam, from the structure
    factors of calc_phase_structure_factors.

    The intensities of the call before are taken from dict_in_out_phase when
    flag_use_precalculated_data is set and nothing they depend on is
    refined. Without a magnetic part both are |F_N|^2. The polarization of
    the beam and the efficiency of the flipper are fractions, the magnetic
    field is in Tesla.
    """
    flag_para, flag_ordered = d_factor["flag_para"], d_factor["flag_ordered"]
    f_nucl = d_factor["f_nucl"]
    flag_changed = d_factor["flag_f_nucl"] or flags_beam_polarization or flags_flipper_efficiency or \
        (flag_para and d_factor["flag_tensor_sigma"]) or (flag_ordered and d_factor["flag_f_m_perp_o"])
    if (flag_para or flag_ordered) and flag_use_precalculated_data and not flag_changed and \
            "iint_plus" in dict_in_out_phase.keys() and "iint_minus" in dict_in_out_phase.keys():
        iint_plus, iint_minus = dict_in_out_phase["iint_plus"], dict_in_out_phase["iint_minus"]
    elif flag_para and flag_ordered:
        iint_plus, iint_minus = calc_powder_iint_1d_mix(
            f_nucl, d_factor["f_m_perp_o"], d_factor["tensor_sigma"], beam_polarization, flipper_efficiency,
            magnetic_field)[:2]
    elif flag_para:
        iint_plus, iint_minus = calc_powder_iint_1d_para(
            f_nucl, d_factor["tensor_sigma"], beam_polarization, flipper_efficiency, magnetic_field)[:2]
    elif flag_ordered:
        iint_plus = calc_powder_iint_1d_ordered(f_nucl, d_factor["f_m_perp_o"])[0]
        iint_minus = iint_plus
    else:
        iint_plus = numpy.square(numpy.abs(f_nucl))
        iint_minus = iint_plus
    dict_in_out_phase["iint_plus"] = iint_plus
    dict_in_out_phase["iint_minus"] = iint_minus
    return iint_plus, iint_minus


def take_texture_of_phase(dict_exp: dict, phase_name: str):
    """March-Dollase texture of a phase of a powder experiment (pd, pd2d,
    tof): (g1, g2, axis, flags_g1, flags_g2, flags_axis) of its row of
    texture_name, shapes (1,), (1,), (3, 1); None without texture."""
    if "texture_name" not in dict_exp.keys():
        return None
    ind_texture = numpy.argwhere(dict_exp["texture_name"] == phase_name)
    if ind_texture.shape[0] == 0:
        return None
    ind = ind_texture[0]
    return (dict_exp["texture_g1"][ind], dict_exp["texture_g2"][ind], dict_exp["texture_axis"][:, ind],
            dict_exp["flags_texture_g1"][ind], dict_exp["flags_texture_g2"][ind],
            dict_exp["flags_texture_axis"][:, ind])


def calc_index_hkl_multiplicity_for_phase(
        dict_crystal: dict, sthovl_min: float, sthovl_max: float,
        unit_cell_parameters: numpy.ndarray, flag_p1: bool = False):
    """Reflections of a phase in the range of sin(theta)/lambda (1/Å).

    flag_p1: all reflections of the P1 group (a texture breaks the
    equivalence of the symmetry-related reflections). Returns index_hkl
    (3, n_hkl) and multiplicity_hkl (n_hkl,).
    """
    flag_only_nuclear = dict_crystal.get('flag_only_nuclear', False)
    translation_elems_p1 = numpy.array([[0], [0], [0], [1]], dtype=int)
    if flag_p1:
        reduced_symm_elems_p1 = numpy.array(
            [[0], [0], [0], [1], [1], [0], [0], [0], [1], [0], [0], [0], [1]], dtype=int
        )
        return calc_index_hkl_multiplicity_in_range(
            sthovl_min,
            sthovl_max,
            unit_cell_parameters,
            reduced_symm_elems_p1,
            translation_elems_p1,
            False,
            flag_only_nuclear=flag_only_nuclear,
        )
    if "reduced_symm_elems" in dict_crystal.keys():
        return calc_index_hkl_multiplicity_in_range(
            sthovl_min, sthovl_max, unit_cell_parameters, dict_crystal["reduced_symm_elems"],
            dict_crystal["translation_elems"], dict_crystal["centrosymmetry"], flag_only_nuclear=flag_only_nuclear)
    return calc_index_hkl_multiplicity_in_range(
        sthovl_min, sthovl_max, unit_cell_parameters, dict_crystal["full_mcif_elems"][:13],
        translation_elems_p1, False, flag_only_nuclear=flag_only_nuclear)


def take_reflections_of_phase(dict_crystal: dict, dict_in_out_phase: dict, unit_cell_parameters,  # noqa: PLR0913
                              sthovl_min: float, sthovl_max: float, flag_p1: bool,
                              flag_use_precalculated_data: bool, flag_changed: bool) -> tuple:
    """Indices (3, n_hkl) and multiplicities (n_hkl,) of the reflections of
    a phase in the range of sin(theta)/lambda (Å^-1), all of P1 with
    flag_p1 (texture). The ones of the call before are taken unless
    flag_changed (the cell or the range is refined). Gives also whether
    the data kept for the reflections can still be used.
    """
    if (flag_use_precalculated_data and ("index_hkl" in dict_in_out_phase.keys()) and
            ("multiplicity_hkl" in dict_in_out_phase.keys()) and not flag_changed):
        return dict_in_out_phase["index_hkl"], dict_in_out_phase["multiplicity_hkl"], True
    index_hkl, multiplicity_hkl = calc_index_hkl_multiplicity_for_phase(
        dict_crystal, sthovl_min, sthovl_max, unit_cell_parameters, flag_p1=flag_p1)
    if ("index_hkl" in dict_in_out_phase.keys()) and flag_use_precalculated_data:
        if index_hkl.shape != dict_in_out_phase["index_hkl"].shape:
            flag_use_precalculated_data = False
        else:
            flag_use_precalculated_data = numpy.all(
                numpy.logical_and(dict_in_out_phase["index_hkl"], index_hkl))
    dict_in_out_phase["index_hkl"] = index_hkl
    dict_in_out_phase["multiplicity_hkl"] = multiplicity_hkl
    return index_hkl, multiplicity_hkl, flag_use_precalculated_data
