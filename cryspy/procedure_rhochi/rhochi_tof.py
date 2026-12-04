import numpy

from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal
from cryspy.A_functions_base.powder_diffraction_tof import (
    calc_d_by_time_for_thermal_neutrons,
    calc_d_min_max_by_time_thermal_neutrons,
    calc_lorentz_factor,
    calc_peak_shape_function,
    calc_time_for_thermal_neutrons_by_d,
)
from cryspy.A_functions_base.powder_diffraction_tof_zcode import (
    calc_profile_by_zcode_parameters,
)
from cryspy.A_functions_base.preferred_orientation import calc_preferred_orientation_pd
from cryspy.A_functions_base.structure_factor import (
    calc_index_hkl_multiplicity_in_range,
)
from cryspy.A_functions_base.unit_cell import (
    calc_sthovl_by_unit_cell_parameters,
)
from cryspy.exceptions import CrysPyError

from .rhochi_parameters import calc_chi_sq_of_difference, take_parameter_names
from .rhochi_pd import calc_background
from .rhochi_powder_phase import calc_phase_structure_factors, calc_powder_iint_1d_of_phase, take_texture_of_phase
from .rhochi_texture import calc_texture_sh_for_phase

na = numpy.newaxis


def calc_background_by_cosines(
    x, background_coefficients, x_min: float = 0.0, x_max: float = None, flag_background_coefficients: bool = False
):
    if x_max is None:
        x_max = numpy.max(x)
    x_rel = ((x-x_min)/x_max)*numpy.pi
    val = numpy.linspace(
        0, background_coefficients.shape[0]-1, background_coefficients.shape[0])
    res = numpy.cos(numpy.expand_dims(val, axis=1) *
                    numpy.expand_dims(x_rel, axis=0))
    y = numpy.sum(numpy.expand_dims(
        background_coefficients, axis=1) * res, axis=0)
    dder = {}
    if flag_background_coefficients:
        dder["background_coefficients"] = res
    return y, dder


def calc_spectrum_incident(time, coefficients, type: str = "Maxwell", flag_coefficients: bool = False):
    exp = numpy.exp
    time_sq = numpy.square(time)
    time_4 = numpy.square(time_sq)
    a0, a1, a2, a3, a4 = coefficients[0], coefficients[1], coefficients[2], coefficients[3], coefficients[4]
    a5, a6, a7, a8 = coefficients[5], coefficients[6], coefficients[7], coefficients[8]
    if type == "Empirical-Exponents":
        res = a0 + a1 * exp(-a2 * time) + \
            a3 * exp(-a4 * time_sq) + \
            a5 * exp(-a6 * time*time_sq) + \
            a7 * exp(-a8 * time_4)
    else:  # type == "Maxwell"
        res = a0 + a1 * exp(-a2 * time_sq)/(time*time_4) + \
            a3 * exp(-a4 * time_sq) + \
            a5 * exp(-a6 * time*time_sq) + \
            a7 * exp(-a8 * numpy.square(time_sq))

    dder = {}
    if flag_coefficients:
        dder["coefficients"] = None
    return res, dder


def calc_d_by_time_of_pattern(dict_tof: dict) -> tuple:
    """d (n_point,; Å) of the points of the pattern, the range of
    sin(theta)/lambda (Å^-1) of its reflections and whether the conversion
    of time to d (zero, dtt1, dtt2 in microseconds) is refined."""
    time = dict_tof["time"]
    zero, dtt1 = dict_tof["zero"], dict_tof["dtt1"]
    if dict_tof["neutron_type"] != "thermal":
        raise AttributeError("Epithermal neutrons are not introudiced")
    dtt2 = dict_tof["dtt2"]
    d = calc_d_by_time_for_thermal_neutrons(time, zero, dtt1, dtt2)
    d_min_max = calc_d_min_max_by_time_thermal_neutrons(time, zero, dtt1, dtt2)
    flag_time = any(numpy.any(dict_tof[f"flags_{name}"]) for name in ("zero", "dtt1", "dtt2"))
    return d, 0.5/d_min_max[1], 0.5/d_min_max[0], flag_time


def calc_tof_background(dict_tof: dict, dict_in_out: dict, flag_use_precalculated_data: bool = False,
                        flag_calc_analytical_derivatives: bool = False):
    """Background (n_point,) of the pattern: by cosines of time
    (background_coefficients), by points (background_time) or zero; the
    one of the call before is taken when it is not refined."""
    time = dict_tof["time"]
    if "background_coefficients" in dict_tof.keys():
        flag_background = numpy.any(dict_tof["flags_background_coefficients"])
        if flag_use_precalculated_data and ("signal_background" in dict_in_out) and not flag_background:
            return dict_in_out["signal_background"]
        signal_background = calc_background_by_cosines(
            time, dict_tof["background_coefficients"],
            flag_background_coefficients=(flag_background and flag_calc_analytical_derivatives))[0]
    elif "background_time" in dict_tof.keys():
        flag_background = numpy.any(dict_tof["flags_background_intensity"])
        if flag_use_precalculated_data and ("signal_background" in dict_in_out) and not flag_background:
            return dict_in_out["signal_background"]
        signal_background = calc_background(
            time, dict_tof["background_time"], dict_tof["background_intensity"],
            flag_background_intensity=(flag_background and flag_calc_analytical_derivatives))[0]
    else:
        signal_background = numpy.zeros_like(time)
    dict_in_out["signal_background"] = signal_background
    return signal_background


def calc_tof_spectrum_incident(dict_tof: dict, dict_in_out: dict, flag_use_precalculated_data: bool = False):
    """Incident spectrum (n_point,) at the times of the pattern; one
    without spectrum_incident_type."""
    time = dict_tof["time"]
    if "spectrum_incident_type" not in dict_tof.keys():
        spectrum_incident = numpy.ones_like(time)
    elif (flag_use_precalculated_data and ("spectrum_incident" in dict_in_out) and
            not numpy.any(dict_tof["flags_spectrum_incident_coefficients"])):
        spectrum_incident = dict_in_out["spectrum_incident"]
    else:
        spectrum_incident = calc_spectrum_incident(
            time, dict_tof["spectrum_incident_coefficients"], type=dict_tof["spectrum_incident_type"])[0]
    dict_in_out["spectrum_incident"] = spectrum_incident
    return spectrum_incident


def calc_tof_profile(dict_tof: dict, d, time_hkl, d_hkl):
    """Profile of the peaks (n_point, n_hkl) of the reflections at time_hkl
    (microseconds, d-spacing d_hkl in Å) at the points of the pattern (time
    and d), by the peak shape of the experiment."""
    time = dict_tof["time"]
    peak_shape = dict_tof["profile_peak_shape"]
    if peak_shape == "type0m":
        delta_t_2d = numpy.expand_dims(time, axis=1) - numpy.expand_dims(time_hkl, axis=0)
        sigmas_sq = numpy.square(dict_tof["profile_sigmas"])
        gammas, rs = dict_tof["profile_gammas"], dict_tof["profile_rs"]
        alphas, betas = dict_tof["profile_alphas"], dict_tof["profile_betas"]
        return calc_profile_by_zcode_parameters(
            delta_t_2d, numpy.expand_dims(d_hkl, axis=0),
            sigmas_sq[0], sigmas_sq[1], sigmas_sq[2], gammas[0], gammas[1], gammas[2], rs[0], rs[1], rs[2],
            alphas[0], alphas[1], betas[0], betas[1], betas[2])
    d_option = {"peak_shape": peak_shape, "cutoff_fwhm": dict_tof.get("profile_cutoff_fwhm", 0.)}
    if peak_shape == "non-conv-pseudo-Voigt":
        return calc_peak_shape_function(
            None, None, dict_tof["profile_sigmas"], d, time, time_hkl, gammas=dict_tof["profile_gammas"],
            **d_option)
    if peak_shape not in ("pseudo-Voigt", "Gauss", "Ikeda-Carpenter"):
        raise ValueError(f"Unknown peak shape of a time-of-flight pattern: '{peak_shape:}'.")
    for name in ("size_g", "size_l", "strain_g", "strain_l"):
        d_option[name] = dict_tof.get(f"profile_{name:}", 0.)
    if peak_shape == "Ikeda-Carpenter":
        d_option["kappa"] = float(dict_tof["profile_kappa"][0])
        d_option["ttheta_bank"] = dict_tof["ttheta_bank"]
    gammas = None if peak_shape == "Gauss" else dict_tof["profile_gammas"]
    return calc_peak_shape_function(
        dict_tof["profile_alphas"], dict_tof["profile_betas"], dict_tof["profile_sigmas"], d, time, time_hkl,
        gammas=gammas, **d_option)


def take_reflections_of_phase(dict_crystal: dict, dict_in_out_phase: dict, unit_cell_parameters,
                              sthovl_min: float, sthovl_max: float, flag_phase_texture: bool,
                              flag_use_precalculated_data: bool, flag_changed: bool) -> tuple:
    """Indices (3, n_hkl) and multiplicities of the reflections of a phase
    in the range of sin(theta)/lambda; all of them in P1 with texture. The
    ones of the call before are taken unless flag_changed (the cell or the
    range is refined). Gives also whether the data kept for these
    reflections can still be used."""
    if (flag_use_precalculated_data and ("index_hkl" in dict_in_out_phase.keys()) and
            ("multiplicity_hkl" in dict_in_out_phase.keys()) and not flag_changed):
        return dict_in_out_phase["index_hkl"], dict_in_out_phase["multiplicity_hkl"], True
    if flag_phase_texture:
        reduced_symm_elems = numpy.array(
            [[0], [0], [0], [1], [1], [0], [0], [0], [1], [0], [0], [0], [1]], dtype=int)
        translation_elems = numpy.array([[0], [0], [0], [1]], dtype=int)
    else:
        reduced_symm_elems = dict_crystal["reduced_symm_elems"]
        translation_elems = dict_crystal["translation_elems"]
    index_hkl, multiplicity_hkl = calc_index_hkl_multiplicity_in_range(
        sthovl_min, sthovl_max, unit_cell_parameters, reduced_symm_elems, translation_elems,
        dict_crystal["centrosymmetry"], flag_only_nuclear=dict_crystal.get("flag_only_nuclear", False))
    if ("index_hkl" in dict_in_out_phase.keys()) and flag_use_precalculated_data:
        if index_hkl.shape != dict_in_out_phase["index_hkl"].shape:
            flag_use_precalculated_data = False
        else:
            flag_use_precalculated_data = numpy.all(
                numpy.logical_and(dict_in_out_phase["index_hkl"], index_hkl))
    dict_in_out_phase["index_hkl"] = index_hkl
    dict_in_out_phase["multiplicity_hkl"] = multiplicity_hkl
    return index_hkl, multiplicity_hkl, flag_use_precalculated_data


def calc_texture_correction_of_phase(dict_tof: dict, dict_crystal: dict, dict_in_out_phase: dict, p_name: str,
                                     index_hkl, unit_cell_parameters, flag_use_precalculated_data: bool,
                                     flag_calc_analytical_derivatives: bool):
    """Correction of the intensities (n_hkl,) of a phase for its texture:
    March-Dollase (texture_*) or spherical harmonics (texture_sh); None
    without texture."""
    texture_of_phase = take_texture_of_phase(dict_tof, p_name)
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
        dict_tof, dict_crystal, dict_in_out_phase, p_name, index_hkl,
        unit_cell_parameters, 0.5 * dict_tof["ttheta_bank"], 0.,
        flag_use_precalculated_data=flag_use_precalculated_data)
    if texture_sh_correction is None:
        return preferred_orientation
    if preferred_orientation is not None:
        raise ValueError(
            f"Phase '{p_name:}' has both the March-Dollase texture and "
            "the spherical harmonics texture (texture_sh): keep one.")
    return texture_sh_correction


def calc_signal_of_phase(dict_tof: dict, dict_crystal: dict, dict_in_out_phase: dict, p_name: str,  # noqa: PLR0913
                         p_scale: float, d_range: tuple, flag_use_precalculated_data: bool = False,
                         flag_calc_analytical_derivatives: bool = False) -> tuple:
    """Signals (I+, I-; n_point,) of one phase in the pattern, without the
    incident spectrum and the background."""
    if "atom_fourier_index" in dict_crystal.keys():
        raise CrysPyError(
            f"Phase {p_name}: magnetic structures with a propagation vector "
            "(atom_site_moment_Fourier) are not supported in time-of-flight powder experiments yet; the "
            "magnetic satellites would be missing. Use the 1D powder (pd) or "
            "single-crystal (diffrn_refln) experiments.")
    d, sthovl_min, sthovl_max, flag_time = d_range
    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    flag_unit_cell_parameters = numpy.any(dict_crystal["flags_unit_cell_parameters"])
    if flag_unit_cell_parameters:
        unit_cell_parameters = numpy.dot(dict_crystal["sc_uc"], unit_cell_parameters) + dict_crystal["v_uc"]

    # the range of d follows the conversion of time (zero, dtt1, ...)
    index_hkl, multiplicity_hkl, flag_use_precalculated_data = take_reflections_of_phase(
        dict_crystal, dict_in_out_phase, unit_cell_parameters, sthovl_min, sthovl_max,
        take_texture_of_phase(dict_tof, p_name) is not None, flag_use_precalculated_data,
        flag_unit_cell_parameters or flag_time)

    sthovl_hkl = calc_sthovl_by_unit_cell_parameters(
        index_hkl, unit_cell_parameters, flag_unit_cell_parameters=flag_unit_cell_parameters)[0]
    d_hkl = 0.5/sthovl_hkl
    time_hkl = calc_time_for_thermal_neutrons_by_d(d_hkl, dict_tof["zero"], dict_tof["dtt1"], dict_tof["dtt2"])
    d_4_hkl = numpy.power(d_hkl, 4)
    dict_in_out_phase["time_hkl"] = time_hkl
    dict_in_out_phase["d_hkl"] = d_hkl

    d_factor = calc_phase_structure_factors(
        dict_crystal, dict_in_out_phase, index_hkl, unit_cell_parameters,
        flag_unit_cell_parameters=flag_unit_cell_parameters,
        flag_use_precalculated_data=flag_use_precalculated_data)
    beam_polarization, flipper_efficiency, magnetic_field = 0., 0., 0.
    flags_beam_polarization, flags_flipper_efficiency = False, False
    if "beam_polarization" in dict_tof.keys():
        beam_polarization = dict_tof["beam_polarization"]
        flipper_efficiency = dict_tof["flipper_efficiency"]
        magnetic_field = dict_tof["magnetic_field"]
        flags_beam_polarization = dict_tof["flags_beam_polarization"]
        flags_flipper_efficiency = dict_tof["flags_flipper_efficiency"]
    iint_plus, iint_minus = calc_powder_iint_1d_of_phase(
        d_factor, beam_polarization, flipper_efficiency, magnetic_field, dict_in_out_phase,
        flag_use_precalculated_data=flag_use_precalculated_data,
        flags_beam_polarization=flags_beam_polarization, flags_flipper_efficiency=flags_flipper_efficiency)

    intensity_texture = calc_texture_correction_of_phase(
        dict_tof, dict_crystal, dict_in_out_phase, p_name, index_hkl, unit_cell_parameters,
        flag_use_precalculated_data, flag_calc_analytical_derivatives)

    flag_profile_shape = any(numpy.any(value) for key, value in dict_tof.items() if key.startswith("flags_profile_"))
    if (("profile_tof" in dict_in_out_phase.keys()) and flag_use_precalculated_data and
            not (flag_unit_cell_parameters or flag_time or flag_profile_shape)):
        profile_tof = dict_in_out_phase["profile_tof"]
    else:
        profile_tof = calc_tof_profile(dict_tof, d, time_hkl, d_hkl)
        dict_in_out_phase["profile_tof"] = profile_tof

    # 0.5 to have the same meaning for the scale factor as in FullProf
    lorentz_factor = calc_lorentz_factor(dict_tof["ttheta_bank"], flag_ttheta=False)[0]
    iint_m_plus = iint_plus * multiplicity_hkl
    iint_m_minus = iint_minus * multiplicity_hkl
    dict_in_out_phase["iint_plus_with_factors"] = 0.5 * p_scale * iint_m_plus*lorentz_factor*d_4_hkl
    dict_in_out_phase["iint_minus_with_factors"] = 0.5 * p_scale * iint_m_minus*lorentz_factor*d_4_hkl
    if intensity_texture is not None:
        signal_plus = 0.5 * p_scale * lorentz_factor * \
            (profile_tof * (iint_m_plus * d_4_hkl * intensity_texture)[na, :]).sum(axis=1)  # sum over hkl
        signal_minus = 0.5 * p_scale * lorentz_factor * \
            (profile_tof * (iint_m_minus * d_4_hkl * intensity_texture)[na, :]).sum(axis=1)
        dict_in_out_phase["iint_plus_with_factors"] *= intensity_texture
        dict_in_out_phase["iint_minus_with_factors"] *= intensity_texture
    else:
        signal_plus = 0.5 * p_scale * lorentz_factor * (profile_tof * (iint_m_plus * d_4_hkl)[na, :]).sum(axis=1)
        signal_minus = 0.5 * p_scale * lorentz_factor * (profile_tof * (iint_m_minus * d_4_hkl)[na, :]).sum(axis=1)
    dict_in_out_phase["signal_plus"] = signal_plus
    dict_in_out_phase["signal_minus"] = signal_minus
    return signal_plus, signal_minus


def calc_chi_sq_of_pattern(dict_tof: dict, dict_in_out: dict, signal_plus, signal_minus, signal_background) -> tuple:
    """chi_sq and the number of points of the sum of the polarized signals
    (or of the unpolarized one) without the excluded points, and of their
    difference."""
    dict_tof_keys = dict_tof.keys()
    if ("signal_exp_plus" in dict_tof_keys) and ("signal_exp_minus" in dict_tof_keys):
        signal_exp_plus = dict_tof["signal_exp_plus"]
        signal_exp_minus = dict_tof["signal_exp_minus"]
        dict_in_out["signal_exp_plus"] = signal_exp_plus
        dict_in_out["signal_exp_minus"] = signal_exp_minus
        flag_chi_sq_sum = dict_tof.get("flag_chi_sq_sum", True)
        flag_chi_sq_difference = dict_tof.get("flag_chi_sq_difference", True)
        signal_exp = signal_exp_plus[0, :] + signal_exp_minus[0, :]
        signal_sigma = numpy.sqrt(numpy.square(signal_exp_plus[1, :]) + numpy.square(signal_exp_minus[1, :]))
    else:
        signal_exp = dict_tof["signal_exp"][0, :]
        signal_sigma = dict_tof["signal_exp"][1, :]
        dict_in_out["signal_exp"] = dict_tof["signal_exp"]
        flag_chi_sq_sum, flag_chi_sq_difference = True, False

    chi_sq, n_point = 0., 0
    if flag_chi_sq_sum:
        in_points = numpy.logical_not(dict_tof["excluded_points"])
        chi_sq += calc_chi_sq_by_signal(
            signal_exp, signal_sigma, signal_plus + signal_minus + signal_background, included_points=in_points)[0]
        n_point += numpy.sum(in_points)
    if flag_chi_sq_difference:
        chi_sq_diff, n_point_diff = calc_chi_sq_of_difference(
            signal_exp_plus, signal_exp_minus, signal_plus, signal_minus)
        chi_sq += chi_sq_diff
        n_point += n_point_diff
    if numpy.isnan(chi_sq):
        chi_sq = 1e30
    return chi_sq, n_point


def calc_chi_sq_for_tof_by_dictionary(
        dict_tof, dict_crystals, dict_in_out: dict = None, flag_use_precalculated_data: bool = False,
        flag_calc_analytical_derivatives: bool = False):
    """chi_sq of a time-of-flight powder pattern (thermal neutrons): the
    sum of the signals of the phases times the incident spectrum, plus the
    background. dict_in_out keeps the data of the call for the next one
    (flag_use_precalculated_data) and the calculated signals.

    Returns (chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter names);
    the analytical derivatives are not implemented (NaN).
    """
    if dict_in_out is None:
        flag_use_precalculated_data = False
        dict_in_out = {}
    dict_in_out["time"] = dict_tof["time"]
    d_range = calc_d_by_time_of_pattern(dict_tof)
    dict_in_out["d"] = d_range[0]
    dict_in_out["excluded_points"] = dict_tof["excluded_points"]

    signal_background = calc_tof_background(
        dict_tof, dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data,
        flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)
    spectrum_incident = calc_tof_spectrum_incident(
        dict_tof, dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data)

    phase_name = [hh["name"].lower() for hh in dict_crystals]
    total_signal_plus = numpy.zeros_like(dict_tof["time"])
    total_signal_minus = numpy.zeros_like(dict_tof["time"])
    for p_name, p_scale in zip(dict_tof["phase_name"], dict_tof["phase_scale"]):
        p_name = p_name.lower()
        dict_in_out_phase = dict_in_out.setdefault(f"dict_in_out_{p_name:}", {})
        signal_plus, signal_minus = calc_signal_of_phase(
            dict_tof, dict_crystals[phase_name.index(p_name)], dict_in_out_phase, p_name, p_scale, d_range,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)
        total_signal_plus += signal_plus
        total_signal_minus += signal_minus

    total_signal_plus *= spectrum_incident
    total_signal_minus *= spectrum_incident
    dict_in_out["signal_plus"] = total_signal_plus
    dict_in_out["signal_minus"] = total_signal_minus
    chi_sq, n_point = calc_chi_sq_of_pattern(
        dict_tof, dict_in_out, total_signal_plus, total_signal_minus, signal_background)

    l_parameter_name = take_parameter_names(dict_tof)
    for dict_crystal in dict_crystals:
        l_parameter_name.extend(take_parameter_names(dict_crystal))
    # no analytical derivatives of a powder pattern yet: unknown (NaN), not
    # zero, so that nothing takes chi_sq for independent of the parameters
    fill = numpy.nan if flag_calc_analytical_derivatives else 0.
    der_chi_sq = numpy.full((len(l_parameter_name), ), fill, dtype=float)
    dder_chi_sq = numpy.full((len(l_parameter_name), len(l_parameter_name)), fill, dtype=float)
    return chi_sq, n_point, der_chi_sq, dder_chi_sq, l_parameter_name
