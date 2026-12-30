import numpy

from cryspy.exceptions import CrysPyError, RcifFormatError
from cryspy.numerics.agreement_factors import calc_chi_sq_derivatives_by_model_derivatives
from cryspy.numerics.crystallography.unit_cell import (
    calc_eq_ccs_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
)
from cryspy.numerics.magnetism.induced_moments import has_nonlinear_moments
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_lorentz_factor,
    calc_profile_pseudo_voigt_2d,
    calc_sthovl_by_ttheta,
    calc_ttheta_by_sthovl,
    calc_ttheta_phi_by_gamma_nu,
)
from cryspy.numerics.profiles.preferred_orientation import (
    calc_gamma_nu_for_textured_peaks,
    calc_preferred_orientation_pd2d,
)
from cryspy.refinement.experiments.pd import calc_index_hkl_multiplicity_for_phase
from cryspy.refinement.experiments.pd_matching import (
    MatchingPhase,
    sum_matching_signals,
    take_matching_mode,
    take_matching_reflections,
)
from cryspy.refinement.results import ChiSqResult
from cryspy.refinement.stages.chi_sq import (
    calc_chi_sq_of_pattern,
    collect_parameter_derivatives,
    form_residual,
    form_unknown_derivatives,
    take_measured_signal,
)
from cryspy.refinement.stages.phase import (
    calc_extinction_of_phase,
    calc_phase_structure_factors,
    calc_powder_iint_2d_of_phase,
    choose_texture_correction,
    take_crystal_of_phase,
    take_reflections_of_phase,
    take_texture_of_phase,
    take_unit_cell_of_phase,
)
from cryspy.refinement.stages.profile import form_cw_profile_parameters, take_cw_profile
from cryspy.refinement.texture import calc_texture_sh_for_phase

na = numpy.newaxis



# angles between the scattering vector and the field of the loop pd2d_peak
ALPHA_PERP_PAR = numpy.array([[0.5 * numpy.pi, 0.]], dtype=float)


def take_iint_perp_par(d_factor: dict, beam_polarization, flipper_efficiency, magnetic_field,
                       dict_in_out_phase: dict, n_hkl: int) -> None:
    """Integrated intensities of the reflections (n_hkl,) for the two
    polarizations at Q perpendicular (alpha = 90 degrees) and parallel
    (alpha = 0) to the field, kept as iint_plus_perp, iint_minus_perp,
    iint_plus_par, iint_minus_par of the phase with f_nucl for the loop
    pd2d_peak.
    The same formulas as the pattern (calc_powder_iint_2d_of_phase), with
    a cache of their own so that the intensities on the grid stay."""
    iint_plus, iint_minus = calc_powder_iint_2d_of_phase(
        d_factor, beam_polarization, flipper_efficiency, magnetic_field, ALPHA_PERP_PAR, {})
    iint_plus = numpy.broadcast_to(iint_plus, (1, 2, n_hkl))[0]
    iint_minus = numpy.broadcast_to(iint_minus, (1, 2, n_hkl))[0]
    dict_in_out_phase["iint_plus_perp"], dict_in_out_phase["iint_plus_par"] = iint_plus
    dict_in_out_phase["iint_minus_perp"], dict_in_out_phase["iint_minus_par"] = iint_minus
    dict_in_out_phase["f_nucl"] = d_factor["f_nucl"]

def calc_background(
    gamma, nu, background_gamma, background_nu, background_intensity, flag_background_intensity: bool = False
):
    # background_gamma, background_nu, background_intensity.transpose(), kind="linear", fill_value=None) #FIXME: not
    # sure about transpose
    # if flag_background_intensity:

    ga_p = background_gamma
    nu_p = background_nu
    signal_p = background_intensity
    ga = gamma

    if ga.min() < ga_p.min():
        ga_p = numpy.insert(ga_p, 0, ga.min(), axis=0)
        signal_p = numpy.insert(signal_p, 0, signal_p[0,:], axis=0)

    if ga.max() >= ga_p.max():
        ga_p = numpy.append(ga_p, ga.max()+0.001)
        signal_p = numpy.append(signal_p, signal_p[-1:,:], axis=0)

    if nu.min() < nu_p.min():
        nu_p = numpy.insert(nu_p, 0, nu.min(), axis=0)
        signal_p = numpy.insert(signal_p, 0, signal_p[:,0], axis=1)

    if nu.max() >= nu_p.max():
        nu_p = numpy.append(nu_p, nu.max()+0.001)
        signal_p = numpy.append(signal_p, signal_p[:,-1:], axis=1)

    ga_left = ga_p[:-1]
    ga_right = ga_p[1:]
    nu_left = nu_p[:-1]
    nu_right = nu_p[1:]

    flags_ga = numpy.logical_and(
        ga[:, na] >= ga_left[na, :],
        ga[:, na] < ga_right[na, :])

    flags_nu = numpy.logical_and(
        nu[:, na] >= nu_left[na, :],
        nu[:, na] < nu_right[na, :])

    arg_ga_1 = numpy.argwhere(flags_ga)[:,1]
    arg_ga_2 = arg_ga_1 + 1
    arg_nu_1 = numpy.argwhere(flags_nu)[:,1]
    arg_nu_2 = arg_nu_1 + 1

    f_11 = signal_p[arg_ga_1[:, na],arg_nu_1[na, :]]
    f_12 = signal_p[arg_ga_1[:, na],arg_nu_2[na, :]]
    f_21 = signal_p[arg_ga_2[:, na],arg_nu_1[na, :]]
    f_22 = signal_p[arg_ga_2[:, na],arg_nu_2[na, :]]

    c_11 = (ga_p[arg_ga_2] - ga)[:, na] * (nu_p[arg_nu_2] - nu)[na, :]
    c_12 = (ga_p[arg_ga_2] - ga)[:, na] * (nu - nu_p[arg_nu_1])[na, :]
    c_21 = (ga - ga_p[arg_ga_1])[:, na] * (nu_p[arg_nu_2] - nu)[na, :]
    c_22 = (ga - ga_p[arg_ga_1])[:, na] * (nu - nu_p[arg_nu_1])[na, :]
    denom = (ga_p[arg_ga_2] - ga_p[arg_ga_1])[:, na] * (nu_p[arg_nu_2] - nu_p[arg_nu_1])[na, :]

    signal = (c_11 * f_11 + c_12 * f_12 + c_21 * f_21 + c_22 * f_22)/denom
    dder = {}
    if flag_background_intensity:
        dder_b = numpy.zeros(ga.shape + nu.shape + ga_p.shape + nu_p.shape, dtype=float)
        dder_b[:, :, arg_ga_1[:, na],arg_nu_1[na, :]] += (c_11/denom)[na, na, :, :]
        dder_b[:, :, arg_ga_1[:, na],arg_nu_2[na, :]] += (c_12/denom)[na, na, :, :]
        dder_b[:, :, arg_ga_2[:, na],arg_nu_1[na, :]] += (c_21/denom)[na, na, :, :]
        dder_b[:, :, arg_ga_2[:, na],arg_nu_2[na, :]] += (c_22/denom)[na, na, :, :]
        dder["background_intensity"] = dder_b
    return signal, dder


def calc_matching_phase_of_pd2d(  # noqa: PLR0913
        matching_mode: str, dict_pd: dict, dict_crystal: dict, dict_in_out_phase: dict, p_name: str,
        unit_cell_parameters, sthovl_range: tuple, wavelength, ttheta_zs, phi_zs, lorentz_factor,
        p_resolution, p_ig, p_phi) -> MatchingPhase:
    """Peaks of one phase of a 2D powder pattern in the matching mode.

    The columns are the pseudo-Voigt profiles at the points of the grid
    (gamma, nu) times the Lorentz factor, flattened to (n_point, n_hkl): the
    integrated intensity I_hkl of a reflection is the same at all the
    azimuths (no texture, no dependence on the angle between Q and the
    field) and absorbs the scale factor of the phase.

    Parameters
    ----------
    sthovl_range : tuple
        Least and largest sin(theta)/lambda (1/Å) of the reflections.
    ttheta_zs, phi_zs : numpy.ndarray
        2theta and the azimuth phi of the points (radians), shape (n_gamma, n_nu).
    lorentz_factor : numpy.ndarray
        Lorentz factor at the points, shape (n_gamma, n_nu).
    p_resolution, p_ig, p_phi
        Resolution (u, v, w, x, y) and IG of the phase, and the azimuthal
        parameter of the profile.
    """
    index_hkl, multiplicity_hkl = None, None
    if matching_mode == "refine_intensities":
        index_hkl, multiplicity_hkl = calc_index_hkl_multiplicity_for_phase(
            dict_crystal, sthovl_range[0], sthovl_range[1], unit_cell_parameters)
    index_hkl, multiplicity_hkl, iint_plus, iint_minus = take_matching_reflections(
        matching_mode, dict_pd, dict_in_out_phase, p_name, index_hkl, multiplicity_hkl)
    wavelength = float(numpy.atleast_1d(wavelength)[0])
    sthovl_hkl = calc_sthovl_by_unit_cell_parameters(index_hkl, unit_cell_parameters)[0]
    # 2theta beyond the reflection limit (sin(theta)/lambda > 1/lambda) has no peak
    flag_reached = sthovl_hkl * wavelength < 1.
    ttheta_hkl = calc_ttheta_by_sthovl(numpy.where(flag_reached, sthovl_hkl, 0.), wavelength)
    u, v, w, i_g, x, y, p_1, p_2, p_3, p_4 = form_cw_profile_parameters(
        take_cw_profile(dict_pd, p_resolution, p_ig))
    profile_pv = calc_profile_pseudo_voigt_2d(
        ttheta_zs, phi_zs, ttheta_hkl, u, v, w, i_g, x, y, p_1, p_2, p_3, p_4, p_phi)[0]
    column = numpy.where(flag_reached[na, na, :], lorentz_factor[:, :, na] * profile_pv, 0.)
    dict_in_out_phase.update({"index_hkl": index_hkl, "multiplicity_hkl": multiplicity_hkl,
                              "ttheta_hkl": ttheta_hkl, "profile_pv": profile_pv})
    return MatchingPhase(
        column=column.reshape(-1, index_hkl.shape[1]), multiplicity=multiplicity_hkl, position_hkl=ttheta_hkl,
        dict_in_out_phase=dict_in_out_phase, iint_plus=iint_plus, iint_minus=iint_minus)


def calc_chi_sq_for_pd2d_by_dictionary(  # noqa: C901, PLR0912, PLR0915
        dict_pd, dict_crystals, dict_in_out: dict = None, flag_use_precalculated_data: bool=False,
        flag_calc_analytical_derivatives: bool = False) -> ChiSqResult:
    """Calculate chi_sq for diffrn experiment.
    """
    if dict_in_out is None:
        flag_use_precalculated_data = False
        dict_in_out = {}
    dict_pd_keys = dict_pd.keys()


    if "gamma" not in dict_pd:
        raise RcifFormatError(
            f"The 2D powder experiment '{dict_pd['name']:}' has no measured pattern on a grid "
            "of gamma and nu: give _pd2d_meas_gamma_nu_intensity_plus, "
            "_pd2d_meas_gamma_nu_intensity_minus and their _sigma, or "
            "_pd2d_meas_gamma_nu_intensity and _pd2d_meas_gamma_nu_intensity_sigma.")
    excluded_points = dict_pd["excluded_points"]
    dict_in_out["excluded_points"] = excluded_points

    gamma = dict_pd["gamma"]
    nu = dict_pd["nu"]
    offset_gamma = dict_pd["offset_gamma"]
    offset_nu = dict_pd["offset_nu"]
    flags_offset_gamma = dict_pd["flags_offset_gamma"]
    flags_offset_nu = dict_pd["flags_offset_nu"]

    gamma_zs = gamma - offset_gamma
    nu_zs = nu - offset_nu

    dict_in_out["gamma"] = gamma_zs
    dict_in_out["nu"] = nu_zs

    wavelength = dict_pd["wavelength"]
    flags_wavelength = dict_pd["flags_wavelength"]

    magnetic_field = dict_pd["magnetic_field"]

    flag_polarized, flag_unpolarized = False, False
    if "signal_exp_plus" in dict_pd_keys:
        flag_polarized = True
    elif "signal_exp" in dict_pd_keys:
        flag_unpolarized = True

    if flag_polarized:
        beam_polarization = dict_pd["beam_polarization"]
        flipper_efficiency = dict_pd["flipper_efficiency"]

        flags_beam_polarization = dict_pd["flags_beam_polarization"]
        flags_flipper_efficiency = dict_pd["flags_flipper_efficiency"]
    elif flag_unpolarized:
        beam_polarization = numpy.array([0.,], dtype=float)
        flipper_efficiency = numpy.array([0.,], dtype=float)
        flags_beam_polarization = numpy.array([False,], dtype=bool)
        flags_flipper_efficiency = numpy.array([False,], dtype=bool)

    alpha_det = numpy.arccos(
        numpy.sin(nu_zs)[na, :]/numpy.sqrt(
            2-2*numpy.cos(gamma_zs)[:, na] * numpy.cos(nu_zs)[na, :]
        )
    )
    dict_in_out["alpha_detector"] = alpha_det

    flag_ttheta = flags_offset_gamma or flags_offset_nu
    ttheta_zs, phi_zs, dder_ttheta_zs, dder_phi_zs = calc_ttheta_phi_by_gamma_nu(
        gamma_zs[:, na], nu_zs[na, :], flag_gamma=flags_offset_gamma, flag_nu=flags_offset_nu)

    ttheta_min = calc_ttheta_phi_by_gamma_nu(gamma_zs.min(), 0., flag_gamma=False, flag_nu=False)[0]
    ttheta_max = calc_ttheta_phi_by_gamma_nu(gamma_zs.max(), nu_zs.max(), flag_gamma=False, flag_nu=False)[0]

    # a margin of 2 degrees of 2theta
    sthovl_min = calc_sthovl_by_ttheta(ttheta_min - numpy.pi/45., numpy.max(wavelength))
    if sthovl_min < 0:
        sthovl_min = 0.00001
    sthovl_max = calc_sthovl_by_ttheta(ttheta_max + numpy.pi/45., numpy.min(wavelength))

    if "background_gamma" not in dict_pd:
        raise RcifFormatError(
            f"The 2D powder pattern of '{dict_pd['name']:}' has no background on a grid of "
            "gamma and nu: give _pd2d_background_gamma_nu_intensity (a background in "
            "2theta and phi is not used).")
    background_gamma = dict_pd["background_gamma"]
    background_nu = dict_pd["background_nu"]
    background_intensity = dict_pd["background_intensity"]
    flags_background_intensity = dict_pd["flags_background_intensity"]

    flag_background_intensity = numpy.any(flags_background_intensity)
    if (flag_use_precalculated_data and ("signal_background" in dict_in_out) and not(flag_background_intensity)):
        signal_background = dict_in_out["signal_background"]
    else:
        signal_background, dder_s_bkgr = calc_background(
            gamma,
            nu,
            background_gamma,
            background_nu,
            background_intensity,
            flag_background_intensity=(flag_background_intensity and flag_calc_analytical_derivatives),
        )
        dict_in_out["signal_background"] = signal_background

    pd_phase_name = dict_pd["phase_name"]
    pd_phase_scale = dict_pd["phase_scale"]
    pd_phase_resolution_parameters = dict_pd[
        "phase_resolution_parameters"
    ]  # U_phase, V_phase, W_phase, X_phase, Y_phase
    pd_phase_ig = dict_pd["phase_ig"] # IG_phase
    flags_pd_phase_scale = dict_pd["flags_phase_scale"]
    flags_pd_phase_resolution_parameters = dict_pd[
        "flags_phase_resolution_parameters"
    ]  # U_phase, V_phase, W_phase, X_phase, Y_phase
    flags_pd_phase_ig = dict_pd["flags_phase_ig"] # IG_phase


    p_phi = dict_pd["resolution_phi_parameter"]
    flag_p_phi = dict_pd["flags_resolution_phi_parameter"]

    flags_resolution_parameters = dict_pd["flags_resolution_parameters"]
    flags_asymmetry_parameters = dict_pd["flags_asymmetry_parameters"]
    flag_asymmetry_parameters = numpy.any(flags_asymmetry_parameters)



    lorentz_factor, dder_lf = calc_lorentz_factor(ttheta_zs, flag_ttheta=flag_ttheta)
    dict_in_out["lorentz_factor"] = lorentz_factor


    total_signal_plus = numpy.zeros_like(ttheta_zs)
    total_signal_minus = numpy.zeros_like(ttheta_zs)
    matching_mode = take_matching_mode(dict_pd)
    l_matching_phase = []
    for p_name, p_scale, p_resolution, p_ig, _flags_p_scale, flags_p_resolution, flags_p_ig in zip(pd_phase_name,
            pd_phase_scale, pd_phase_resolution_parameters.transpose(), pd_phase_ig,
            flags_pd_phase_scale, flags_pd_phase_resolution_parameters.transpose(), flags_pd_phase_ig):
        p_name=p_name.lower()
        texture_of_phase = take_texture_of_phase(dict_pd, p_name)
        flag_phase_texture = texture_of_phase is not None
        if flag_phase_texture:
            (texture_g1, texture_g2, texture_axis,
             flags_texture_g1, flags_texture_g2, flags_texture_axis) = texture_of_phase

        dict_crystal = take_crystal_of_phase(dict_crystals, p_name)
        if "atom_fourier_index" in dict_crystal.keys():
            raise CrysPyError(
                f"Phase {p_name}: magnetic structures with a propagation vector "
                "(atom_site_moment_Fourier) are not supported in 2D powder experiments yet; the "
                "magnetic satellites would be missing. Use the 1D powder (pd) or "
                "single-crystal (diffrn_refln) experiments.")
        dict_in_out_phase = dict_in_out.setdefault("phases", {}).setdefault(p_name, {})
        dict_in_out_phase_keys = dict_in_out_phase.keys()
        unit_cell_parameters, flag_unit_cell_parameters = take_unit_cell_of_phase(dict_crystal)
        if matching_mode != "off":
            # free (or fixed) integrated intensities instead of the structure factors
            l_matching_phase.append(calc_matching_phase_of_pd2d(
                matching_mode, dict_pd, dict_crystal, dict_in_out_phase, p_name, unit_cell_parameters,
                (sthovl_min, sthovl_max), wavelength, ttheta_zs, phi_zs, lorentz_factor, p_resolution, p_ig, p_phi))
            continue

        # the range of sin(theta)/lambda follows the wavelength (or the conversion of time)
        index_hkl, multiplicity_hkl, flag_use_precalculated_data = take_reflections_of_phase(
            dict_crystal, dict_in_out_phase, unit_cell_parameters, sthovl_min, sthovl_max, flag_phase_texture,
            flag_use_precalculated_data, flag_unit_cell_parameters or flag_ttheta or numpy.any(flags_wavelength))

        flag_sthovl_hkl = flag_unit_cell_parameters
        sthovl_hkl, dder_sthovl_hkl = calc_sthovl_by_unit_cell_parameters(index_hkl,
            unit_cell_parameters, flag_unit_cell_parameters=flag_unit_cell_parameters)

        flag_ttheta_hkl = flag_sthovl_hkl or flags_wavelength
        ttheta_hkl = calc_ttheta_by_sthovl(sthovl_hkl, wavelength)
        dict_in_out_phase["ttheta_hkl"] = ttheta_hkl

        if has_nonlinear_moments(dict_crystal):
            raise CrysPyError(
                f"Phase {p_name}: the moments of the g-tensor, the crystal field or a table of moments are not "
                "supported in 2D powder experiments yet. Use the 1D powder (pd, tof) or single-crystal experiments.")
        d_factor = calc_phase_structure_factors(
            dict_crystal, dict_in_out_phase, index_hkl, unit_cell_parameters,
            flag_unit_cell_parameters=flag_unit_cell_parameters,
            flag_use_precalculated_data=flag_use_precalculated_data)
        iint_plus_cached = dict_in_out_phase.get("iint_plus")
        iint_plus, iint_minus = calc_powder_iint_2d_of_phase(
            d_factor, beam_polarization, flipper_efficiency, magnetic_field, alpha_det, dict_in_out_phase,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flags_beam_polarization=flags_beam_polarization, flags_flipper_efficiency=flags_flipper_efficiency,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)
        # the intensities at Q perpendicular and parallel to the field change with those of the grid
        if not (iint_plus is iint_plus_cached and "iint_plus_perp" in dict_in_out_phase):
            take_iint_perp_par(d_factor, beam_polarization, flipper_efficiency, magnetic_field,
                               dict_in_out_phase, index_hkl.shape[1])
        # extinction of the grains, on local copies: the cache keeps the intensities without it
        y_ext_plus, y_ext_minus = calc_extinction_of_phase(
            dict_pd, dict_crystal, iint_plus, iint_minus, index_hkl, unit_cell_parameters,
            numpy.cos(ttheta_hkl), float(numpy.atleast_1d(wavelength)[0]))
        if y_ext_plus is not None:
            iint_plus, iint_minus = iint_plus * y_ext_plus, iint_minus * y_ext_minus

        if flag_phase_texture:
            flag_texture_g1 = numpy.any(flags_texture_g1)
            flag_texture_g2 = numpy.any(flags_texture_g2)
            flag_texture_axis = numpy.any(flags_texture_axis)
            flag_hh = numpy.any([flag_texture_g1, flag_texture_g2, flag_texture_axis])
            if (flag_use_precalculated_data and
                    ("preferred_orientation" in dict_in_out_phase_keys) and
                    not(flag_hh)):
                preferred_orientation = dict_in_out_phase["preferred_orientation"]
            else:
                preferred_orientation, dder_po = calc_preferred_orientation_pd2d(alpha_det,
                    index_hkl, texture_g1, texture_g2, texture_axis, unit_cell_parameters,
                    flag_texture_g1=flag_texture_g1 and flag_calc_analytical_derivatives,
                    flag_texture_g2=flag_texture_g2 and flag_calc_analytical_derivatives,
                    flag_texture_axis=flag_texture_axis and flag_calc_analytical_derivatives)
                dict_in_out_phase["preferred_orientation"] = preferred_orientation

                # it is not necessary calculations but it is better to now (gamma,nu)_max of peaks

                eq_axis = calc_eq_ccs_by_unit_cell_parameters(
                    texture_axis, unit_cell_parameters, flag_unit_cell_parameters=False)[0]
                # the directions of the reflections follow their list and the cell
                if flag_use_precalculated_data and not flag_unit_cell_parameters and \
                        "eq_ccs" in dict_in_out_phase_keys:
                    eq_ccs = dict_in_out_phase["eq_ccs"]
                else:
                    eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
                        index_hkl, unit_cell_parameters=unit_cell_parameters, flag_unit_cell_parameters=False
                    )[0]
                    dict_in_out_phase["eq_ccs"] = eq_ccs
                ttheta_hkl = dict_in_out_phase["ttheta_hkl"]
                gamma_hkl, nu_hkl = calc_gamma_nu_for_textured_peaks(
                    eq_axis, eq_ccs, ttheta_hkl, texture_g1)
                dict_in_out_phase["gamma_hkl"] = gamma_hkl
                dict_in_out_phase["nu_hkl"] = nu_hkl

        # azimuth of the points of the detector: phi of (ttheta, phi)
        texture_sh_correction = calc_texture_sh_for_phase(
            dict_pd, dict_crystal, dict_in_out_phase, p_name, index_hkl,
            unit_cell_parameters, 0.5 * ttheta_hkl[na, na, :], phi_zs[:, :, na],
            flag_use_precalculated_data=flag_use_precalculated_data)
        intensity_texture = choose_texture_correction(
            p_name, preferred_orientation if flag_phase_texture else None, texture_sh_correction)

        flag_rp = numpy.any(flags_p_resolution) or numpy.any(flags_resolution_parameters)

        u, v, w, p_ig, x, y, p_1, p_2, p_3, p_4 = form_cw_profile_parameters(
            take_cw_profile(dict_pd, p_resolution, p_ig))

        # the profile is kept for the phase (dict_in_out_phase), IG of the phase changes it too
        flag_profile_pv = flag_rp or flags_p_ig or flag_asymmetry_parameters or flag_p_phi
        if flag_use_precalculated_data and ("profile_pv" in dict_in_out_phase_keys) and not(flag_profile_pv):
            profile_pv = dict_in_out_phase["profile_pv"]
        else:
            profile_pv, dder_pv = calc_profile_pseudo_voigt_2d(ttheta_zs, phi_zs, ttheta_hkl, u, v, w, p_ig, x, y,
                p_1, p_2, p_3, p_4,
                p_phi,
                flag_ttheta=flag_ttheta, flag_ttheta_hkl=flag_ttheta_hkl, flag_u=flag_rp,
                flag_v=flag_rp and flag_calc_analytical_derivatives,
                flag_w=flag_rp and flag_calc_analytical_derivatives,
                flag_i_g=flags_p_ig and flag_calc_analytical_derivatives,
                flag_x=flag_rp and flag_calc_analytical_derivatives,
                flag_y=flag_rp and flag_calc_analytical_derivatives,
                flag_p_1=flag_asymmetry_parameters and flag_calc_analytical_derivatives,
                flag_p_2=flag_asymmetry_parameters and flag_calc_analytical_derivatives,
                flag_p_3=flag_asymmetry_parameters and flag_calc_analytical_derivatives,
                flag_p_4=flag_asymmetry_parameters and flag_calc_analytical_derivatives,
                flag_p_phi=flag_p_phi and flag_calc_analytical_derivatives)
            dict_in_out_phase["profile_pv"] = profile_pv


        # flags_p_scale
        iint_m_plus = iint_plus * multiplicity_hkl
        iint_m_minus = iint_minus * multiplicity_hkl


        if intensity_texture is not None:
            # 0.5 to have the same meaning for the scale factor as in FullProf
            signal_plus = (
                0.5 * p_scale * lorentz_factor * (profile_pv * iint_m_plus * intensity_texture).sum(axis=2)
            )  # sum over hkl
            signal_minus = 0.5 * p_scale * lorentz_factor * (profile_pv * iint_m_minus * intensity_texture).sum(axis=2)

        else:
            signal_plus = 0.5 * p_scale * lorentz_factor * (profile_pv * iint_m_plus).sum(axis=2)
            signal_minus = 0.5 * p_scale * lorentz_factor * (profile_pv * iint_m_minus).sum(axis=2)

        dict_in_out_phase["signal_plus"] = signal_plus
        dict_in_out_phase["signal_minus"] = signal_minus
        total_signal_plus += signal_plus
        total_signal_minus += signal_minus

    measured = take_measured_signal(dict_pd, dict_in_out)
    if matching_mode != "off":
        signal_plus, signal_minus = sum_matching_signals(
            matching_mode, l_matching_phase, measured, signal_background, excluded_points)
        total_signal_plus += signal_plus
        total_signal_minus += signal_minus
    dict_in_out["signal_plus"] = total_signal_plus
    dict_in_out["signal_minus"] = total_signal_minus

    flag_chi_sq_sum = measured["flag_chi_sq_sum"]
    l_residual: list = []
    chi_sq, n_point, dder_chi_sq_sum = calc_chi_sq_of_pattern(
        measured, total_signal_plus, total_signal_minus, signal_background, excluded_points,
        flag_skip_nan=True, flag_signal_model=flag_calc_analytical_derivatives, l_residual=l_residual)
    dict_in_out["residual"] = form_residual(l_residual)

    # only the background has analytical derivatives: the others are unknown (NaN)
    der_chi_sq, dder_chi_sq, l_parameter_name = form_unknown_derivatives(
        [dict_pd, *dict_crystals], flag_calc_analytical_derivatives)
    if flag_calc_analytical_derivatives and flag_chi_sq_sum:
        dder_signal = {}
        if flag_background_intensity:
            dder_signal["background_intensity"] = dder_s_bkgr["background_intensity"]
        (dder_signal_p, ), l_parameter_name_pd = collect_parameter_derivatives(
            dict_pd, [dder_signal], total_signal_plus.shape)
        n_parameter_pd = len(l_parameter_name_pd)
        der_chi_sq[:n_parameter_pd], dder_chi_sq[:n_parameter_pd, :n_parameter_pd] = (
            calc_chi_sq_derivatives_by_model_derivatives(
                dder_chi_sq_sum["signal_model"], dder_chi_sq_sum["signal_model_signal_model"], dder_signal_p))

    return ChiSqResult(chi_sq, n_point, der_chi_sq, dder_chi_sq, l_parameter_name)
