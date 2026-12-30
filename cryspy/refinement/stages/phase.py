"""Neutron structure factors of a crystal phase at its reflections and the
integrated intensities of a 1D powder pattern (constant wavelength and time
of flight) and of a 2D one, shared by the calculations of pd, pd2d and tof.

The magnetic part is a paramagnetic one (the tensor of the susceptibility
of atom_site_susceptibility, atom_para_*), an ordered one (the moments of a
magnetic space group, atom_ordered_*) or both. The structure factors are in
10^-12 cm, the tensor and the moments in the Cartesian system x || a*,
z || c (CCS).
"""
import numpy

from cryspy.exceptions import RefinementError
from cryspy.numerics.crystallography.symmetry_elements import calc_equivalent_reflections
from cryspy.numerics.crystallography.unit_cell import calc_matrix_t, calc_volume_uc_by_unit_cell_parameters
from cryspy.numerics.magnetism.induced_moments import has_nonlinear_moments
from cryspy.numerics.matrix_operations import calc_m1_m2_m1t, calc_m_v
from cryspy.numerics.profiles.integrated_intensity_powder_diffraction import (
    calc_powder_iint_1d_mix,
    calc_powder_iint_1d_ordered,
    calc_powder_iint_1d_para,
    calc_powder_iint_2d_mix,
    calc_powder_iint_2d_ordered,
    calc_powder_iint_2d_para,
)
from cryspy.numerics.profiles.preferred_orientation import calc_preferred_orientation_pd
from cryspy.numerics.scattering.extinction import R_ELECTRON, calc_extinction_of_powder
from cryspy.numerics.scattering.structure_factor import (
    calc_f_m_perp_ordered_by_dictionary,
    calc_f_nucl_by_dictionary,
    calc_index_hkl_multiplicity_in_range,
    calc_sft_ccs_by_dictionary,
)
from cryspy.numerics.scattering.structure_factor_magnetic import calc_f_m_by_induced_moments_by_dictionary
from cryspy.refinement.texture import calc_texture_sh_for_phase

na = numpy.newaxis


def take_crystal_of_phase(dict_crystals: list, phase_label: str) -> dict:
    """The crystal dictionary whose name is the label of the phase (case
    ignored); the first crystal for a phase without a label."""
    phase_label = phase_label.lower()
    for dict_crystal in dict_crystals:
        if dict_crystal["name"].lower() == phase_label:
            return dict_crystal
    if phase_label == "" and len(dict_crystals) > 0:
        return dict_crystals[0]
    raise RefinementError(form_missing_crystal_message(dict_crystals, [phase_label]))


def form_missing_crystal_message(dict_crystals: list, l_label: list, experiment: str = "") -> str:
    """The phases that name no crystal, the crystals there are and what to do."""
    s_experiment = f" of the experiment {experiment:}" if experiment else ""
    s_label = ", ".join(f"'{label:}'" for label in l_label)
    s_block = ", ".join(f"crystal_{label.lower():}" for label in l_label)
    l_crystal = [str(dict_crystal["name"]) for dict_crystal in dict_crystals]
    s_crystal = (f"the crystals of the object are {', '.join(l_crystal):}" if l_crystal
                 else "the object has no crystal")
    return (f"The phase {s_label:}{s_experiment:} names no crystal: there is no data block {s_block:} "
            f"({s_crystal:}). Add the crystal (its cell, space group and atoms) with the label of the "
            "phase, or rename the phase; when the cell is not known, index the powder pattern "
            "(index_powder_pattern, after its background is defined: adapt_background_points) and add the "
            "indexed phase (add_indexed_phase).")


# experiments whose model is their phases: without a phase loop nothing describes them
PREFIXES_OF_PHASES = ("pd_", "pd2d_", "tof_")


def form_no_phase_message(experiment: str) -> str:
    """What to do with a powder experiment without phases."""
    return (f"The experiment {experiment:} has no phase: no crystal describes its pattern. Add the crystal "
            "(its cell, space group and atoms) and a phase with its label; when the cell is not known, index "
            "the powder pattern (index_powder_pattern, after its background is defined: "
            "adapt_background_points) and add the indexed phase (add_indexed_phase).")


def check_phases_of_experiments(global_dict: dict) -> None:
    """Every phase of every experiment names a crystal of global_dict
    (data block crystal_<label>; a phase without a label takes the first
    crystal); RefinementError names the missing ones, and a powder
    experiment without phases."""
    dict_crystals = [value for key, value in global_dict.items() if key.startswith("crystal_")]
    l_name = [str(dict_crystal["name"]).lower() for dict_crystal in dict_crystals]
    for key, dict_exp in global_dict.items():
        if key.startswith(PREFIXES_OF_PHASES) and isinstance(dict_exp, dict) and "phase_name" not in dict_exp:
            raise RefinementError(form_no_phase_message(key))
        if key.startswith("crystal_") or not isinstance(dict_exp, dict) or "phase_name" not in dict_exp:
            continue
        l_missing = [str(label) for label in dict_exp["phase_name"]
                     if str(label).lower() not in l_name and (str(label) != "" or not l_name)]
        if l_missing:
            raise RefinementError(form_missing_crystal_message(dict_crystals, l_missing, key))


def take_unit_cell_of_phase(dict_crystal: dict) -> tuple:
    """Unit cell parameters (6,; a, b, c in Å, angles in radians) of a crystal
    and whether they are refined; refined ones are constrained by the
    symmetry of the crystal (sc_uc, v_uc)."""
    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    flag_unit_cell_parameters = numpy.any(dict_crystal.get("flags_unit_cell_parameters", False))
    if flag_unit_cell_parameters:
        unit_cell_parameters = numpy.dot(dict_crystal["sc_uc"], unit_cell_parameters) + dict_crystal["v_uc"]
    return unit_cell_parameters, flag_unit_cell_parameters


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


def take_polarization_of_experiment(dict_exp: dict) -> tuple:
    """Polarization of the beam, efficiency of the flipper, magnetic field
    (T) and the refinement flags of the first two of a 1D powder experiment
    (pd, tof); zeros for an unpolarized one."""
    if "beam_polarization" not in dict_exp:
        return 0., 0., 0., False, False
    return (dict_exp["beam_polarization"], dict_exp["flipper_efficiency"], dict_exp["magnetic_field"],
            dict_exp["flags_beam_polarization"], dict_exp["flags_flipper_efficiency"])


def take_field_averaging(dict_exp: dict, dict_crystal: dict, p_name: str) -> tuple:
    """Method ("analytical" or "numerical") and number of directions of the
    averaging over the field of a phase in a 1D powder (field_averaging).

    The moments not linear in the field (g-tensor, crystal field, table of
    moments) are averaged numerically; asking for the analytical averaging
    then is an error."""
    method, n_direction = "analytical", 36
    if "field_averaging_method" in dict_exp:
        method = str(dict_exp["field_averaging_method"][0]).lower()
        n_direction = int(dict_exp["field_averaging_n_directions"][0])
    if has_nonlinear_moments(dict_crystal):
        if "field_averaging_method" in dict_exp and method == "analytical":
            raise RefinementError(
                f"Phase {p_name}: the moments of the g-tensor, the crystal field or a table of moments are not "
                "linear in the field; the analytical averaging over the field applies to the susceptibility "
                "only. Give _field_averaging_method numerical.")
        method = "numerical"
    return method, n_direction


def calc_powder_iint_1d_numerical_of_phase(  # noqa: PLR0913
        dict_crystal: dict, d_factor: dict, index_hkl, unit_cell_parameters, beam_polarization,
        flipper_efficiency, magnetic_field, temperature, n_direction: int, dict_in_out_phase: dict,
        flag_use_precalculated_data: bool = False) -> tuple:
    """Integrated intensities (I+, I-) of a phase in a 1D powder in a
    magnetic field averaged numerically over the directions of the field.

    In the equatorial geometry the field h is perpendicular to the
    scattering vector Q; in a powder its direction around Q is random. For
    n_direction directions h = (cos phi, sin phi, 0) evenly spaced in the
    system of Q (z || Q, calc_matrix_t) the magnetic structure factor of
    the moments induced by the field (all models, numerics/magnetism) and
    of the ordered moments gives

        I+- = |F_N|^2 + |F_M_perp|^2 +- p 2 Re(F_N* F_M_perp.h),

    averaged over the directions (p = P for I+, P(2e-1) for I-); the chiral
    term i(F_M_perp* x F_M_perp).h is zero, F_M_perp x F_M_perp* being
    along Q. For the susceptibility with n_direction >= 3 it is the
    analytical average of calc_powder_iint_1d_para.
    """
    n_hkl = index_hkl.shape[1]
    phi = 2. * numpy.pi * numpy.arange(n_direction) / n_direction
    direction_q = numpy.stack([numpy.cos(phi), numpy.sin(phi), numpy.zeros_like(phi)], axis=0)
    matrix_t = calc_matrix_t(index_hkl, unit_cell_parameters)[0].reshape((3, 3, n_hkl))
    # the field in the Cartesian system of the crystal: T^-1 h = T^T h
    field_ccs = magnetic_field * numpy.einsum("ijh,id->jhd", matrix_t, direction_q)
    f_m_ccs = calc_f_m_by_induced_moments_by_dictionary(
        dict_crystal, dict_in_out_phase.setdefault("induced_factors", {}), index_hkl, field_ccs, temperature,
        flag_use_precalculated_data=flag_use_precalculated_data)[0]
    f_m_perp = numpy.einsum("ijh,jhd->ihd", matrix_t, f_m_ccs)[:2]
    if d_factor["flag_ordered"]:
        f_m_perp = f_m_perp + d_factor["f_m_perp_o"][:2, :, na]
    f_nucl = d_factor["f_nucl"]
    f_m_perp_sq = numpy.square(numpy.abs(f_m_perp)).sum(axis=0).mean(axis=-1)
    cross_term = 2. * (numpy.conj(f_nucl)[na, :, na] * f_m_perp * direction_q[:2, na, :]).real.sum(axis=0).mean(
        axis=-1)
    f_nucl_sq = numpy.square(numpy.abs(f_nucl))
    iint_plus = f_nucl_sq + f_m_perp_sq + beam_polarization * cross_term
    iint_minus = f_nucl_sq + f_m_perp_sq - beam_polarization * (2. * flipper_efficiency - 1.) * cross_term
    dict_in_out_phase["iint_plus"] = iint_plus
    dict_in_out_phase["iint_minus"] = iint_minus
    return iint_plus, iint_minus


def calc_powder_iint_1d_in_field_of_phase(  # noqa: PLR0913
        dict_exp: dict, dict_crystal: dict, d_factor: dict, index_hkl, unit_cell_parameters, p_name: str,
        dict_in_out_phase: dict, flag_use_precalculated_data: bool = False) -> tuple:
    """Integrated intensities (I+, I-) of a phase in a 1D powder experiment
    (pd, tof), averaged over the directions of the field analytically
    (calc_powder_iint_1d_of_phase) or numerically
    (calc_powder_iint_1d_numerical_of_phase), as take_field_averaging
    chooses."""
    beam_polarization, flipper_efficiency, magnetic_field, flags_beam_polarization, flags_flipper_efficiency = \
        take_polarization_of_experiment(dict_exp)
    method, n_direction = take_field_averaging(dict_exp, dict_crystal, p_name)
    if method == "numerical" and numpy.any(magnetic_field != 0.):
        temperature = dict_exp["temperature"][0] if "temperature" in dict_exp else None
        return calc_powder_iint_1d_numerical_of_phase(
            dict_crystal, d_factor, index_hkl, unit_cell_parameters, beam_polarization, flipper_efficiency,
            magnetic_field, temperature, n_direction, dict_in_out_phase,
            flag_use_precalculated_data=flag_use_precalculated_data)
    return calc_powder_iint_1d_of_phase(
        d_factor, beam_polarization, flipper_efficiency, magnetic_field, dict_in_out_phase,
        flag_use_precalculated_data=flag_use_precalculated_data,
        flags_beam_polarization=flags_beam_polarization, flags_flipper_efficiency=flags_flipper_efficiency)


def calc_powder_iint_2d_of_phase(d_factor: dict, beam_polarization, flipper_efficiency, magnetic_field,  # noqa: PLR0913
                                 alpha_det, dict_in_out_phase: dict, flag_use_precalculated_data: bool = False,
                                 flags_beam_polarization: bool = False, flags_flipper_efficiency: bool = False,
                                 flag_calc_analytical_derivatives: bool = False) -> tuple:
    """Integrated intensities (I+, I-) of the reflections of a phase on the
    points of a 2D powder pattern for the two polarizations of the beam,
    from the structure factors of calc_phase_structure_factors.

    alpha_det is the angle (radians) between the magnetic field and the
    scattering vector at every point; the rest as in
    calc_powder_iint_1d_of_phase. The intensities of the call before are
    taken from dict_in_out_phase when flag_use_precalculated_data is set
    and nothing they depend on is refined.
    """
    flag_para, flag_ordered = d_factor["flag_para"], d_factor["flag_ordered"]
    f_nucl, flag_f_nucl = d_factor["f_nucl"], d_factor["flag_f_nucl"]
    flag_tensor_sigma = flag_para and d_factor["flag_tensor_sigma"]
    flag_f_m_perp_o = flag_ordered and d_factor["flag_f_m_perp_o"]
    flag_changed = (flag_f_nucl or flag_tensor_sigma or flag_f_m_perp_o or flags_beam_polarization or
                    flags_flipper_efficiency)
    d_flag = {"flag_f_nucl": flag_f_nucl and flag_calc_analytical_derivatives,
              "flag_polarization": flags_beam_polarization and flag_calc_analytical_derivatives,
              "flag_flipper": flags_flipper_efficiency and flag_calc_analytical_derivatives}
    if (flag_para or flag_ordered) and flag_use_precalculated_data and not flag_changed and \
            "iint_plus" in dict_in_out_phase.keys() and "iint_minus" in dict_in_out_phase.keys():
        iint_plus, iint_minus = dict_in_out_phase["iint_plus"], dict_in_out_phase["iint_minus"]
    elif flag_para and flag_ordered:
        iint_plus, iint_minus = calc_powder_iint_2d_mix(
            f_nucl, d_factor["tensor_sigma"], d_factor["f_m_perp_o"], beam_polarization, flipper_efficiency,
            magnetic_field, alpha_det, dict_in_out_phase,
            flag_tensor_sigma=flag_tensor_sigma and flag_calc_analytical_derivatives,
            flag_f_m_perp_ordered=flag_f_m_perp_o and flag_calc_analytical_derivatives, **d_flag)[:2]
    elif flag_para:
        iint_plus, iint_minus = calc_powder_iint_2d_para(
            f_nucl, d_factor["tensor_sigma"], beam_polarization, flipper_efficiency, magnetic_field,
            alpha_det, dict_in_out_phase,
            flag_tensor_sigma=flag_tensor_sigma and flag_calc_analytical_derivatives, **d_flag)[:2]
    elif flag_ordered:
        iint_plus, iint_minus = calc_powder_iint_2d_ordered(
            f_nucl, d_factor["f_m_perp_o"], beam_polarization, flipper_efficiency, alpha_det, dict_in_out_phase,
            flag_f_m_perp=flag_f_m_perp_o and flag_calc_analytical_derivatives, **d_flag)[:2]
    else:
        iint_plus = numpy.square(numpy.abs(f_nucl))
        iint_minus = numpy.square(numpy.abs(f_nucl))
    dict_in_out_phase["iint_plus"] = iint_plus
    dict_in_out_phase["iint_minus"] = iint_minus
    return iint_plus, iint_minus


Q_IJ_NAMES = ("q_hh", "q_kk", "q_ll", "q_hk", "q_hl", "q_kl")


def calc_extinction_of_phase(  # noqa: PLR0913
        dict_exp: dict, dict_crystal: dict, iint_plus, iint_minus, index_hkl, unit_cell_parameters,
        cos_2theta, wavelength, flag_xrays: bool = False) -> tuple:
    """Extinction factors (y+, y-) of the reflections of a phase in a powder.

    The extinction of the experiment (category extinction: model gauss or
    lorentz with radius in μm and mosaicity in minutes of arc, or qani
    with q_hh ... q_kl) is applied to the integrated intensity of each
    polarization of the beam, calc_extinction_of_powder. X-ray structure
    factors (electrons) are taken in 10^-12 cm by the radius of the
    electron.

    Parameters
    ----------
    dict_exp : dict
        Dictionary of the experiment (pd, pd2d, tof).
    dict_crystal : dict
        Dictionary of the crystal of the phase (its symmetry for qani).
    iint_plus, iint_minus : numpy.ndarray
        Squared structure factors of the reflections for the beam up and
        down, 10^-12 cm units squared, shape (..., n_hkl).
    index_hkl : numpy.ndarray
        Reflections, shape (3, n_hkl).
    unit_cell_parameters : numpy.ndarray
        a, b, c (Å), alpha, beta, gamma (radians).
    cos_2theta : numpy.ndarray
        cos(2θ) of the reflections.
    wavelength : float or numpy.ndarray
        Wavelength, Å (of every reflection for time-of-flight).
    flag_xrays : bool
        The structure factors are the ones of X-rays (electrons).

    Returns
    -------
    tuple
        (y_plus, y_minus), or (None, None) without extinction.
    """
    model = str(dict_exp.get("extinction_model", "")).strip().lower()
    if model not in ("gauss", "lorentz", "qani"):
        return None, None
    volume_unit_cell = calc_volume_uc_by_unit_cell_parameters(unit_cell_parameters)[0]
    scale = R_ELECTRON**2 if flag_xrays else 1.
    d_argument = {"radius": float(numpy.atleast_1d(dict_exp.get("extinction_radius", 0.))[0]),
                  "mosaicity": float(numpy.atleast_1d(dict_exp.get("extinction_mosaicity", 0.))[0])}
    if model == "qani":
        d_argument["q_ij"] = tuple(float(numpy.atleast_1d(dict_exp.get(f"extinction_{name}", 0.))[0])
                                   for name in Q_IJ_NAMES)
        d_argument["index_hkl_equivalent"] = calc_equivalent_reflections(
            index_hkl, dict_crystal["reduced_symm_elems"], bool(dict_crystal.get("centrosymmetry", False)))
    y_plus, y_minus = (calc_extinction_of_powder(model, scale * numpy.asarray(iint, dtype=float), cos_2theta,
                                                 wavelength, volume_unit_cell, **d_argument)
                       for iint in (iint_plus, iint_minus))
    return y_plus, y_minus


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


def calc_texture_correction_of_phase(dict_exp: dict, dict_crystal: dict, dict_in_out_phase: dict,  # noqa: PLR0913
                                     p_name: str, index_hkl, unit_cell_parameters, theta_hkl,
                                     flag_use_precalculated_data: bool, flag_calc_analytical_derivatives: bool):
    """Correction of the intensities (n_hkl,) of the reflections of a phase
    in a 1D powder pattern (pd, tof) for its texture: March-Dollase
    (texture_*) or spherical harmonics (texture_sh); None without texture.

    theta_hkl is the Bragg angle in radians: (n_hkl,) for a constant
    wavelength, a scalar (half of the angle of the bank) for time of flight.
    """
    texture_of_phase = take_texture_of_phase(dict_exp, p_name)
    preferred_orientation = None
    if texture_of_phase is not None:
        (texture_g1, texture_g2, texture_axis,
         flags_texture_g1, flags_texture_g2, flags_texture_axis) = texture_of_phase
        flag_texture_g1 = numpy.any(flags_texture_g1)
        flag_texture_g2 = numpy.any(flags_texture_g2)
        flag_texture_axis = numpy.any(flags_texture_axis)
        if (flag_use_precalculated_data and ("preferred_orientation" in dict_in_out_phase.keys()) and
                not (flag_texture_g1 or flag_texture_g2 or flag_texture_axis)):
            preferred_orientation = dict_in_out_phase["preferred_orientation"]
        else:
            preferred_orientation = calc_preferred_orientation_pd(
                index_hkl, texture_g1, texture_g2, texture_axis, unit_cell_parameters,
                flag_texture_g1=flag_texture_g1 and flag_calc_analytical_derivatives,
                flag_texture_g2=flag_texture_g2 and flag_calc_analytical_derivatives,
                flag_texture_axis=flag_texture_axis and flag_calc_analytical_derivatives)[0]
            dict_in_out_phase["preferred_orientation"] = preferred_orientation

    texture_sh_correction = calc_texture_sh_for_phase(
        dict_exp, dict_crystal, dict_in_out_phase, p_name, index_hkl, unit_cell_parameters, theta_hkl, 0.,
        flag_use_precalculated_data=flag_use_precalculated_data)
    return choose_texture_correction(p_name, preferred_orientation, texture_sh_correction)


def choose_texture_correction(p_name: str, preferred_orientation, texture_sh_correction):
    """The texture correction of a phase: March-Dollase or spherical
    harmonics, the one that is not None; a phase with both is an error."""
    if texture_sh_correction is None:
        return preferred_orientation
    if preferred_orientation is not None:
        raise ValueError(
            f"Phase '{p_name:}' has both the March-Dollase texture and "
            "the spherical harmonics texture (texture_sh): keep one.")
    return texture_sh_correction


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
