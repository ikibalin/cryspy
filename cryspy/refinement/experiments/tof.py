import numpy

from cryspy.exceptions import CrysPyError
from cryspy.numerics.crystallography.unit_cell import (
    calc_sthovl_by_unit_cell_parameters,
)
from cryspy.numerics.profiles.powder_diffraction_tof import (
    calc_d_by_time_for_thermal_neutrons,
    calc_d_min_max_by_time_thermal_neutrons,
    calc_lorentz_factor,
    calc_time_for_thermal_neutrons_by_d,
)
from cryspy.refinement.experiments.pd import calc_background, calc_index_hkl_multiplicity_for_phase
from cryspy.refinement.experiments.pd_matching import (
    MatchingPhase,
    sum_matching_signals,
    take_matching_mode,
    take_matching_reflections,
)
from cryspy.refinement.results import ChiSqResult
from cryspy.refinement.stacking_fault import (
    calc_stacking_fault_profile_tof,
    spread_faulted_reflections,
    take_stacking_fault_of_phase,
)
from cryspy.refinement.stages.chi_sq import (
    calc_chi_sq_of_pattern,
    form_residual,
    form_unknown_derivatives,
    take_measured_signal,
)
from cryspy.refinement.stages.phase import (
    calc_extinction_of_phase,
    calc_phase_structure_factors,
    calc_powder_iint_1d_in_field_of_phase,
    calc_texture_correction_of_phase,
    take_crystal_of_phase,
    take_reflections_of_phase,
    take_texture_of_phase,
    take_unit_cell_of_phase,
)
from cryspy.refinement.stages.profile import calc_tof_profile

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
    unit_cell_parameters, flag_unit_cell_parameters = take_unit_cell_of_phase(dict_crystal)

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
    iint_plus, iint_minus = calc_powder_iint_1d_in_field_of_phase(
        dict_tof, dict_crystal, d_factor, index_hkl, unit_cell_parameters, p_name, dict_in_out_phase,
        flag_use_precalculated_data=flag_use_precalculated_data)
    # extinction in the crystallites at the wavelength of every reflection, 2 d sin(theta_bank)
    ttheta_bank = float(numpy.atleast_1d(dict_tof["ttheta_bank"])[0])
    y_ext_plus, y_ext_minus = calc_extinction_of_phase(
        dict_tof, dict_crystal, iint_plus, iint_minus, index_hkl, unit_cell_parameters,
        numpy.full(d_hkl.shape, numpy.cos(ttheta_bank)), 2. * d_hkl * numpy.sin(0.5 * ttheta_bank))
    if y_ext_plus is not None:
        iint_plus, iint_minus = iint_plus * y_ext_plus, iint_minus * y_ext_minus

    intensity_texture = calc_texture_correction_of_phase(
        dict_tof, dict_crystal, dict_in_out_phase, p_name, index_hkl, unit_cell_parameters,
        0.5 * dict_tof["ttheta_bank"], flag_use_precalculated_data, flag_calc_analytical_derivatives)

    flag_profile_shape = any(numpy.any(value) for key, value in dict_tof.items() if key.startswith("flags_profile_"))
    if (("profile_tof" in dict_in_out_phase.keys()) and flag_use_precalculated_data and
            not (flag_unit_cell_parameters or flag_time or flag_profile_shape)):
        profile_tof = dict_in_out_phase["profile_tof"]
    else:
        profile_tof = calc_tof_profile(dict_tof, d, time_hkl, d_hkl)
        dict_in_out_phase["profile_tof"] = profile_tof

    # stacking_fault: the reflections that see the fault shift are spread
    # along the normal of the layers (local copies, the cache keeps the Bragg
    # profile and intensities)
    row_fault = take_stacking_fault_of_phase(dict_tof, p_name)
    if row_fault is not None:
        flag_faulted, profile_faulted, iint_faulted, f2_model = calc_stacking_fault_profile_tof(
            row_fault, dict_crystal, index_hkl, unit_cell_parameters, dict_tof, d, dict_cache=dict_in_out_phase)
        profile_tof, iint_plus, iint_minus = spread_faulted_reflections(
            profile_tof, iint_plus, iint_minus, multiplicity_hkl, numpy.square(numpy.abs(d_factor["f_nucl"])),
            flag_faulted, profile_faulted, iint_faulted, f2_model)
        dict_in_out_phase["stacking_fault_flag_hkl"] = flag_faulted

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


def calc_matching_phase_of_tof(  # noqa: PLR0913
        matching_mode: str, dict_tof: dict, dict_crystal: dict, dict_in_out_phase: dict, p_name: str,
        d_range: tuple, spectrum_incident) -> MatchingPhase:
    """Peaks of one phase of a time-of-flight pattern in the matching mode.

    The columns are the peak shapes of the experiment (calc_tof_profile)
    times the incident spectrum, so I_hkl is the integrated intensity of the
    reflection as in a Rietveld calculation (iint_plus_with_factors).

    Parameters
    ----------
    matching_mode : str
        "refine_intensities" or "fixed_intensities".
    d_range : tuple
        calc_d_by_time_of_pattern: d of the points (Å) and the range of
        sin(theta)/lambda (1/Å).
    spectrum_incident : numpy.ndarray
        Incident spectrum at the points, shape (n_point,).
    """
    d, sthovl_min, sthovl_max, _ = d_range
    unit_cell_parameters = take_unit_cell_of_phase(dict_crystal)[0]
    index_hkl, multiplicity_hkl = None, None
    if matching_mode == "refine_intensities":
        index_hkl, multiplicity_hkl = calc_index_hkl_multiplicity_for_phase(
            dict_crystal, sthovl_min, sthovl_max, unit_cell_parameters)
    index_hkl, multiplicity_hkl, iint_plus, iint_minus = take_matching_reflections(
        matching_mode, dict_tof, dict_in_out_phase, p_name, index_hkl, multiplicity_hkl)
    d_hkl = 0.5 / calc_sthovl_by_unit_cell_parameters(index_hkl, unit_cell_parameters)[0]
    time_hkl = calc_time_for_thermal_neutrons_by_d(d_hkl, dict_tof["zero"], dict_tof["dtt1"], dict_tof["dtt2"])
    profile_tof = calc_tof_profile(dict_tof, d, time_hkl, d_hkl)
    dict_in_out_phase.update({"index_hkl": index_hkl, "multiplicity_hkl": multiplicity_hkl, "time_hkl": time_hkl,
                              "d_hkl": d_hkl, "profile_tof": profile_tof})
    return MatchingPhase(
        column=profile_tof * numpy.asarray(spectrum_incident, dtype=float)[:, na], multiplicity=multiplicity_hkl,
        position_hkl=time_hkl, dict_in_out_phase=dict_in_out_phase, iint_plus=iint_plus, iint_minus=iint_minus)


def calc_chi_sq_for_tof_by_dictionary(
        dict_tof, dict_crystals, dict_in_out: dict = None, flag_use_precalculated_data: bool = False,
        flag_calc_analytical_derivatives: bool = False) -> ChiSqResult:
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

    total_signal_plus = numpy.zeros_like(dict_tof["time"])
    total_signal_minus = numpy.zeros_like(dict_tof["time"])
    matching_mode = take_matching_mode(dict_tof)
    l_matching_phase = []
    for p_name, p_scale in zip(dict_tof["phase_name"], dict_tof["phase_scale"]):
        p_name = p_name.lower()
        dict_in_out_phase = dict_in_out.setdefault("phases", {}).setdefault(p_name, {})
        if matching_mode != "off":
            # free (or fixed) integrated intensities instead of the structure factors
            l_matching_phase.append(calc_matching_phase_of_tof(
                matching_mode, dict_tof, take_crystal_of_phase(dict_crystals, p_name), dict_in_out_phase, p_name,
                d_range, spectrum_incident))
            continue
        signal_plus, signal_minus = calc_signal_of_phase(
            dict_tof, take_crystal_of_phase(dict_crystals, p_name), dict_in_out_phase, p_name, p_scale, d_range,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)
        total_signal_plus += signal_plus
        total_signal_minus += signal_minus

    total_signal_plus *= spectrum_incident
    total_signal_minus *= spectrum_incident
    measured = take_measured_signal(dict_tof, dict_in_out)
    if matching_mode != "off":
        signal_plus, signal_minus = sum_matching_signals(
            matching_mode, l_matching_phase, measured, signal_background, dict_tof["excluded_points"])
        total_signal_plus += signal_plus
        total_signal_minus += signal_minus
    dict_in_out["signal_plus"] = total_signal_plus
    dict_in_out["signal_minus"] = total_signal_minus
    l_residual: list = []
    chi_sq, n_point, _ = calc_chi_sq_of_pattern(
        measured, total_signal_plus, total_signal_minus, signal_background, dict_tof["excluded_points"],
        l_residual=l_residual)
    dict_in_out["residual"] = form_residual(l_residual)

    # no analytical derivatives of a powder pattern yet
    der_chi_sq, dder_chi_sq, l_parameter_name = form_unknown_derivatives(
        [dict_tof, *dict_crystals], flag_calc_analytical_derivatives)
    return ChiSqResult(chi_sq, n_point, der_chi_sq, dder_chi_sq, l_parameter_name)
