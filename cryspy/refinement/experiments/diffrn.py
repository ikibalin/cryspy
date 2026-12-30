import warnings

import numpy

from cryspy.exceptions import CrysPyWarning
from cryspy.numerics.agreement_factors import (
    calc_chi_sq_by_signal,
    calc_chi_sq_derivatives_by_model_derivatives,
)
from cryspy.numerics.crystallography.twin_domains import (
    calc_dder_domain_fractions,
    form_domains_by_dictionary,
)
from cryspy.numerics.crystallography.unit_cell import (
    calc_axial_vector_by_twin_domains,
    calc_eq_ccs_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
    calc_volume_uc_by_unit_cell_parameters,
)
from cryspy.numerics.magnetism.induced_moments import has_nonlinear_moments
from cryspy.numerics.matrix_operations import calc_m_v, calc_vector_product_v1_v2_v1, calc_vv_as_v1_v2_v1
from cryspy.numerics.scattering.absorption import (
    L_ABSORPTION_PARAMETERS,
    calc_transmission_by_dictionary,
    calc_transmission_derivatives_by_dictionary,
)
from cryspy.numerics.scattering.extinction import (
    calc_extinction_qani,
    calc_extinction_sphere,
)
from cryspy.numerics.scattering.flip_ratio import (
    calc_asymmetry_by_iint,
    calc_flip_ratio_by_iint,
    calc_intensities_by_structure_factors,
)
from cryspy.numerics.scattering.structure_factor import (
    calc_f_m_perp_by_sft,
    calc_f_m_perp_ordered_by_dictionary,
    calc_f_nucl_by_dictionary,
    calc_sft_ccs_by_dictionary,
)
from cryspy.numerics.scattering.structure_factor_magnetic import calc_f_m_by_induced_moments_by_dictionary
from cryspy.numerics.scattering.structure_factor_magnetic_k import (
    calc_f_m_perp_k_by_dictionary,
    is_magnetic_k_refined,
    warn_not_satellites,
)
from cryspy.refinement.results import ChiSqResult
from cryspy.refinement.stages.chi_sq import collect_parameter_derivatives, form_residual

na = numpy.newaxis


def warn_net_moment_against_field(dict_crystal: dict, axis_z, twin_time_reversal, n_hkl: int):
    """Warn about domains (twins and magnetic domains) whose net ordered
    moment is antiparallel to the field.

    In a field the ferromagnetic component of the ordered moments is
    usually along the field: a domain with a negative projection of its net
    moment theta M on its field direction is likely the time-reversed one
    (_jana_twin_time_reversal -1). Antiferromagnets (M = 0) give no warning.

    Parameters
    ----------
    dict_crystal : dict
        Crystal with ordered moments ("atom_ordered_index").
    axis_z : numpy.ndarray, shape (3, n_domain * n_hkl)
        Field direction in the Cartesian system (x||a*, z||c) of every
        domain, blocks of n_hkl reflections.
    twin_time_reversal : numpy.ndarray, shape (n_domain,)
        Time reversal theta = +1 or -1 of the domains, the first is +1.
    n_hkl : int
        Number of the measured reflections.
    """
    # net moment of the unit cell: the magnetic structure factor at q = 0
    with numpy.errstate(divide="ignore", invalid="ignore"):
        dict_in_out_0 = {"index_hkl": numpy.zeros((3, 1), dtype=float)}
        calc_f_m_perp_ordered_by_dictionary(dict_crystal, dict_in_out_0)
    if "f_m_o" not in dict_in_out_0:
        return
    moment_net = numpy.real(dict_in_out_0["f_m_o"][:, 0])
    if not numpy.all(numpy.isfinite(moment_net)):
        return
    axis_domains = axis_z[:, ::n_hkl]
    projection = twin_time_reversal * (moment_net[:, na] * axis_domains).sum(axis=0)
    # 1e-6: well above the rounding error of a compensated antiferromagnet
    l_domain = [str(ind + 1) for ind, value in enumerate(projection) if value < -1e-6]
    if len(l_domain) > 0:
        warnings.warn(
            f"The net ordered moment of domain(s) {', '.join(l_domain):} "
            "(1 = the first domain; twins times magnetic domains) is antiparallel to the "
            "magnetic field. In a field the ferromagnetic component is usually along it: "
            "check the moments or the time reversal of the domain (_jana_twin_time_reversal, "
            "the last term of _magnetic_domain_operation_xyz).",
            CrysPyWarning, stacklevel=3)





def form_extinction_by_dictionary(  # noqa: C901, PLR0913, PLR0915
        dict_diffrn: dict, dict_in_out: dict, index_hkl, unit_cell_parameters, volume_unit_cell, wavelength,
        flags_wavelength, flag_unit_cell_parameters: bool, flag_volume_unit_cell: bool,
        flag_use_precalculated_data: bool) -> tuple:
    """Extinction correction of a single crystal experiment: the anisotropic
    one (extinction_model "qani", q_hh ... q_kl) or the one of a sphere
    (radius in μm, mosaicity in minutes of arc) of calc_extinction_sphere.

    Returns
    -------
    func_extinction : callable or None
        (f_sq, flag_f_sq) -> (extinction factor, derivatives) for the
        squared structure factors of the reflections index_hkl; None
        without extinction_model.
    flag_extinction : bool
        The correction depends on a refined parameter.
    d_flags : dict
        Refinement flags of the parameters of the extinction, keyed by
        their names in the dictionary of the experiment.
    """
    dict_diffrn_keys = dict_diffrn.keys()
    dict_in_out_keys = dict_in_out.keys()
    flag_dict = True
    flags_extinction_radius, flags_extinction_mosaicity = False, False
    flags_extinction_q_hh, flags_extinction_q_kk, flags_extinction_q_ll,  = False, False, False
    flags_extinction_q_hk, flags_extinction_q_hl, flags_extinction_q_kl = False, False, False
    if "extinction_model" in dict_diffrn_keys:
        extinction_model = dict_diffrn["extinction_model"]
        if extinction_model == 'qani':
            q_hh = dict_diffrn["extinction_q_hh"]
            flags_extinction_q_hh = dict_diffrn["flags_extinction_q_hh"]
            q_kk = dict_diffrn["extinction_q_kk"]
            flags_extinction_q_kk = dict_diffrn["flags_extinction_q_kk"]
            q_ll = dict_diffrn["extinction_q_ll"]
            flags_extinction_q_ll = dict_diffrn["flags_extinction_q_ll"]
            q_hk = dict_diffrn["extinction_q_hk"]
            flags_extinction_q_hk = dict_diffrn["flags_extinction_q_hk"]
            q_hl = dict_diffrn["extinction_q_hl"]
            flags_extinction_q_hl = dict_diffrn["flags_extinction_q_hl"]
            q_kl = dict_diffrn["extinction_q_kl"]
            flags_extinction_q_kl = dict_diffrn["flags_extinction_q_kl"]
            flag_extincton = (
                flags_extinction_q_hh
                or flags_extinction_q_kk
                or flags_extinction_q_ll
                or flags_extinction_q_hk
                or flags_extinction_q_hl
                or flags_extinction_q_kl
            )
        else:
            extinction_radius = dict_diffrn["extinction_radius"]
            flags_extinction_radius = dict_diffrn["flags_extinction_radius"]
            extinction_mosaicity = dict_diffrn["extinction_mosaicity"]
            flags_extinction_mosaicity = dict_diffrn["flags_extinction_mosaicity"]
            flag_extincton = flags_extinction_radius or flags_extinction_mosaicity

        flag_sthovl = flag_unit_cell_parameters
        if (flag_use_precalculated_data and not(flag_sthovl) and ("sthovl" in dict_in_out_keys)):
            sthovl = dict_in_out["sthovl"]
        else:
            sthovl, dder_sthovl = calc_sthovl_by_unit_cell_parameters(
                index_hkl, unit_cell_parameters, flag_unit_cell_parameters=flag_unit_cell_parameters
            )
            if flag_dict:
                dict_in_out["sthovl"] = sthovl

        flag_cos_2theta = flag_sthovl or flags_wavelength
        if (flag_use_precalculated_data and not(flag_cos_2theta) and ("cos_2theta" in dict_in_out_keys)):
            cos_2theta = dict_in_out["cos_2theta"]
        else:
            cos_2theta = 1.-2*numpy.square(sthovl * wavelength)
            if flag_dict:
                dict_in_out["cos_2theta"] = cos_2theta

        flag_extincton = flag_extincton or flags_wavelength

        def func_extinction(f_sq, flag_f_sq: bool = False):
            if extinction_model == 'qani':
                return calc_extinction_qani(index_hkl,
                    f_sq, q_hh, q_kk, q_ll, q_hk, q_hl, q_kl, cos_2theta, wavelength,
                    flag_f_sq=flag_f_sq,
                    flag_cos_2theta=flag_cos_2theta, flag_wavelength=flags_wavelength,
                    flag_q_hh=flags_extinction_q_hh, flag_q_kk=flags_extinction_q_kk, flag_q_ll=flags_extinction_q_ll,
                    flag_q_hk=flags_extinction_q_hk, flag_q_hl=flags_extinction_q_hl, flag_q_kl=flags_extinction_q_kl)

            else:
                return calc_extinction_sphere(
                    f_sq, extinction_radius, extinction_mosaicity, volume_unit_cell, cos_2theta, wavelength,
                    extinction_model, flag_f_sq=flag_f_sq, flag_radius=flags_extinction_radius,
                    flag_mosaicity=flags_extinction_mosaicity,
                    flag_volume_unit_cell=flag_volume_unit_cell,
                    flag_cos_2theta=flag_cos_2theta,
                    flag_wavelength=flags_wavelength)
    else:
        extinction_model = ""
        extinction_radius = None
        extinction_mosaicity = None
        func_extinction = None
        flag_extincton = False
    d_flags = {
        "extinction_radius": flags_extinction_radius, "extinction_q_hh": flags_extinction_q_hh,
        "extinction_q_kk": flags_extinction_q_kk, "extinction_q_ll": flags_extinction_q_ll,
        "extinction_q_hk": flags_extinction_q_hk, "extinction_q_hl": flags_extinction_q_hl,
        "extinction_q_kl": flags_extinction_q_kl, "extinction_mosaicity": flags_extinction_mosaicity}
    return func_extinction, flag_extincton, d_flags



def calc_f_m_perp_of_nonlinear_moments(  # noqa: PLR0913
        dict_crystal: dict, dict_in_out_crystal: dict, index_hkl, magnetic_field, temperature, eq_ccs,
        flag_use_precalculated_data: bool = False, flag_atom_cef_parameters: bool = False):
    """Magnetic structure factor perpendicular to the scattering vector (CCS,
    10^-12 cm) of the moments induced by the field that are not linear in it
    (g-tensor, table of moments, crystal field); the susceptibility is in
    the tensor sft_ccs. magnetic_field is (3,) or (3, n_hkl) with the twin
    domains.

    Returns the structure factor (3, n_hkl) and the dictionary of its
    derivatives: "atom_cef_parameters" (3, n_hkl, 27, n_atom_cef) with
    flag_atom_cef_parameters and refined Stevens parameters."""
    f_m, dder_f_m = calc_f_m_by_induced_moments_by_dictionary(
        dict_crystal, dict_in_out_crystal.setdefault("induced_factors", {}), index_hkl, magnetic_field, temperature,
        flag_susceptibility=False, flag_use_precalculated_data=flag_use_precalculated_data,
        flag_atom_cef_parameters=flag_atom_cef_parameters)
    # v1 x v2 x v1 = (v1.v1) v2 - (v1.v2) v1, linear in v2
    projection = calc_vv_as_v1_v2_v1(eq_ccs)[0]
    dder = {key: numpy.einsum("ijh,jh...->ih...", projection, value) for key, value in dder_f_m.items()}
    return calc_vector_product_v1_v2_v1(eq_ccs, f_m)[0], dder


def calc_stevens_derivatives_of_intensity(dder_intensity: dict, dder_f_m_perp, dder_f_m_perp_2hkl):
    """Derivatives (27, n_atom_cef, n_point) of an intensity over the
    Stevens parameters from its derivatives over the perpendicular magnetic
    structure factors (dder_intensity: "f_m_perp_real", "f_m_perp_imag"
    (3, n_point) and those of the reflections 2h) and the derivatives of
    these (3, n_point, 27, n_atom_cef), complex; dder_f_m_perp_2hkl is None
    without the lambda/2 contamination. The points are on the last axis, as
    in the other derivatives of the intensities, so that the twin domains
    add them."""
    der = (dder_intensity["f_m_perp_real"][:, :, na, na] * dder_f_m_perp.real +
           dder_intensity["f_m_perp_imag"][:, :, na, na] * dder_f_m_perp.imag).sum(axis=0)
    if dder_f_m_perp_2hkl is not None:
        der = der + (dder_intensity["f_m_perp_2hkl_real"][:, :, na, na] * dder_f_m_perp_2hkl.real +
                     dder_intensity["f_m_perp_2hkl_imag"][:, :, na, na] * dder_f_m_perp_2hkl.imag).sum(axis=0)
    return numpy.moveaxis(der, 0, -1)


def calc_structure_factors_at_2hkl(  # noqa: C901, PLR0912, PLR0913, PLR0915
        dict_crystal: dict, dict_in_out: dict, c_lambda2, index_2hkl, unit_cell_parameters, magnetic_field, eq_ccs,
        moment_sign, flag_para: bool, flag_ordered: bool, flag_magnetic_k: bool, flag_magnetic_field: bool,
        flag_eq_ccs: bool, flag_f_m_perp: bool, flag_use_precalculated_data: bool, temperature=None,
        flag_atom_cef_parameters: bool = False) -> dict:
    """Structure factors at the reflections 2H of the lambda/2 contamination
    of a single crystal experiment: the nuclear one and the magnetic one
    perpendicular to the scattering vector (CCS) of the paramagnetic,
    ordered and modulated (propagation vector) parts.

    c_lambda2 is the weight of the contamination (None or NaN without it).

    Returns
    -------
    dict
        "c_lambda2" (float or None), "flag_c_lambda", "f_nucl_2hkl",
        "flag_f_nucl_2hkl", "f_m_perp_2hkl", "flag_f_m_perp_2hkl" (None and
        False without the contamination), "dder_sft_ccs_2hkl",
        "dder_f_m_perp_2hkl" (for the derivatives over the susceptibilities),
        "dder_f_m_perp_cef_2hkl" (3, n_hkl, 27, n_atom_cef) over the Stevens
        parameters (with flag_atom_cef_parameters, None else).
    """
    dict_in_out_keys = dict_in_out.keys()
    flag_dict = True
    dder_sft_ccs_2hkl, dder_f_m_perp_2hkl, dder_f_m_perp_cef_2hkl = None, None, None
    # c_lambda2 is None without the lambda/2 contamination
    flag_c_lambda = False
    if c_lambda2 is not None and numpy.size(c_lambda2) == 1:
        c_lambda2 = float(numpy.squeeze(c_lambda2))
        flag_c_lambda = bool(not numpy.isnan(c_lambda2))
    if flag_c_lambda:
        # the reflections 2h, 2k, 2l measured with lambda/2
        d_phase_2hkl = dict_in_out.setdefault("phases_2hkl", {})
        if flag_use_precalculated_data and (dict_crystal["name"] in d_phase_2hkl):
            dict_in_out_crystal_2hkl = d_phase_2hkl[dict_crystal["name"]]
            dict_in_out_crystal_2hkl["index_hkl"] = index_2hkl
        else:
            dict_in_out_crystal_2hkl = {"index_hkl": index_2hkl}
            d_phase_2hkl[dict_crystal["name"]] = dict_in_out_crystal_2hkl

        f_nucl_2hkl, dder_f_nucl_2hkl = calc_f_nucl_by_dictionary(
            dict_crystal, dict_in_out_crystal_2hkl, flag_use_precalculated_data=flag_use_precalculated_data
        )
        # lambda/2 contamination: 2H of a satellite can be a nuclear
        # reflection (k = 1/2) or another satellite (k = 1/3: 2H = h' - k).
        flag_integer_2hkl = numpy.all(
            numpy.abs(index_2hkl - numpy.round(index_2hkl)) < 1e-4, axis=0)
        f_nucl_2hkl = f_nucl_2hkl * flag_integer_2hkl
        flag_f_nucl_2hkl = len(dder_f_nucl_2hkl.keys()) > 0
        if flag_dict:
            dict_in_out["f_nucl_2hkl"] = f_nucl_2hkl

        flag_sft_ccs_2hkl = False
        if flag_para:
            sft_ccs_2hkl, dder_sft_ccs_2hkl = calc_sft_ccs_by_dictionary(
                dict_crystal, dict_in_out_crystal_2hkl, flag_use_precalculated_data=flag_use_precalculated_data
            )
            flag_sft_ccs_2hkl = len(dder_sft_ccs_2hkl.keys()) > 0
            if flag_dict:
                dict_in_out["sft_ccs_2hkl"] = sft_ccs_2hkl
        flag_f_m_perp_o_ccs_2hkl = False
        if flag_ordered:
            f_m_perp_o_ccs_2hkl, dder_f_m_perp_o_ccs_2hkl = calc_f_m_perp_ordered_by_dictionary(
                dict_crystal, dict_in_out_crystal_2hkl, flag_use_precalculated_data=flag_use_precalculated_data)
            flag_f_m_perp_o_ccs_2hkl =  dict_crystal["flags_atom_ordered_moment_crystalaxis_dn"].any()
            if flag_dict:
                dict_in_out["f_m_perp_o_ccs_2hkl"] = f_m_perp_o_ccs_2hkl

        # the moments not linear in the field are calculated again every time
        flag_f_m_perp_2hkl = flag_sft_ccs_2hkl or flag_magnetic_field or flag_eq_ccs or flag_f_m_perp_o_ccs_2hkl or \
            has_nonlinear_moments(dict_crystal)
        if (flag_use_precalculated_data and not(flag_f_m_perp) and "f_m_perp_2hkl" in dict_in_out_keys):
            f_m_perp_2hkl = dict_in_out["f_m_perp_2hkl"]
        else:
            if flag_para:
                f_m_perp_2hkl, dder_f_m_perp_2hkl = calc_f_m_perp_by_sft(
                    sft_ccs_2hkl,
                    magnetic_field,
                    eq_ccs,
                    flag_sft_ccs=flag_sft_ccs_2hkl,
                    flag_magnetic_field=flag_magnetic_field,
                    flag_eq_ccs=flag_eq_ccs,
                )
            else:
                f_m_perp_2hkl = numpy.zeros(eq_ccs.shape, dtype=complex)
            if flag_ordered:
                f_m_perp_2hkl += f_m_perp_o_ccs_2hkl * moment_sign
            if has_nonlinear_moments(dict_crystal):
                f_m_perp_nonlinear, dder_nonlinear = calc_f_m_perp_of_nonlinear_moments(
                    dict_crystal, dict_in_out_crystal_2hkl, index_2hkl, magnetic_field, temperature, eq_ccs,
                    flag_use_precalculated_data=flag_use_precalculated_data,
                    flag_atom_cef_parameters=flag_atom_cef_parameters)
                f_m_perp_2hkl = f_m_perp_2hkl + f_m_perp_nonlinear
                if "atom_cef_parameters" in dder_nonlinear:
                    dder_f_m_perp_cef_2hkl = dder_nonlinear["atom_cef_parameters"] * \
                        flag_integer_2hkl[na, :, na, na]
            f_m_perp_2hkl = f_m_perp_2hkl * flag_integer_2hkl
            if flag_magnetic_k:
                flag_satellite_2hkl = numpy.zeros(index_2hkl.shape[1], dtype=bool)
                for k_vector in dict_crystal["magnetic_k_vector"].transpose():
                    for sign in (1., -1.):
                        index_h = index_2hkl - sign * k_vector[:, numpy.newaxis]
                        flag_satellite_2hkl |= numpy.all(
                            numpy.abs(index_h - numpy.round(index_h)) < 1e-4, axis=0)
                if numpy.any(flag_satellite_2hkl):
                    f_m_perp_2hkl[:, flag_satellite_2hkl] += calc_f_m_perp_k_by_dictionary(
                        dict_crystal, index_2hkl[:, flag_satellite_2hkl], unit_cell_parameters) * \
                        numpy.broadcast_to(moment_sign, flag_satellite_2hkl.shape)[flag_satellite_2hkl]

            if flag_dict:
                dict_in_out["f_m_perp_2hkl"] = f_m_perp_2hkl

    else:
        f_nucl_2hkl = None
        flag_f_nucl_2hkl = False
        f_m_perp_2hkl = None
        flag_f_m_perp_2hkl = False
    return {"c_lambda2": c_lambda2, "flag_c_lambda": flag_c_lambda, "f_nucl_2hkl": f_nucl_2hkl,
            "flag_f_nucl_2hkl": flag_f_nucl_2hkl, "f_m_perp_2hkl": f_m_perp_2hkl,
            "flag_f_m_perp_2hkl": flag_f_m_perp_2hkl, "dder_sft_ccs_2hkl": dder_sft_ccs_2hkl,
            "dder_f_m_perp_2hkl": dder_f_m_perp_2hkl, "dder_f_m_perp_cef_2hkl": dder_f_m_perp_cef_2hkl}



def calc_transmission_of_reflections(  # noqa: PLR0913
        dict_diffrn: dict, dict_crystal: dict, dict_in_out: dict, index_hkl, n_hkl: int, unit_cell_parameters,
        wavelength, flags_wavelength, c_lambda2, flag_c_lambda: bool, flag_unit_cell_parameters: bool,
        flag_use_precalculated_data: bool) -> tuple:
    """Absorption of a single crystal experiment (absorption_correction_type
    sphere or gaussian): the transmission factor A of each measured
    reflection; the lambda/2 contamination has its own A (mu at lambda/2),
    so its weight c_lambda2 becomes c_lambda2 A(lambda/2) / A(lambda). mu
    comes from the composition of the crystal unless the experiment gives
    it.

    Returns
    -------
    tuple
        flag_absorption, flags_absorption (a parameter of the absorption is
        refined), index_hkl_measured, transmission (n_hkl,),
        transmission_half (or None) and c_lambda2; None for what is not
        defined without absorption.
    """
    dict_in_out_keys = dict_in_out.keys()
    flag_dict = True
    index_hkl_measured, transmission, transmission_half = None, None, None
    flag_absorption = dict_diffrn.get("absorption_correction_type", "none") in ("sphere", "gaussian")
    flags_absorption = flag_absorption and any(
        numpy.any(dict_diffrn.get(f"flags_{name:}", False)) for name in L_ABSORPTION_PARAMETERS)
    if flag_absorption:
        index_hkl_measured = dict_diffrn["index_hkl"]
        if (flag_use_precalculated_data and not(flags_absorption or flag_unit_cell_parameters or
                numpy.any(flags_wavelength)) and ("transmission" in dict_in_out_keys)):
            transmission = dict_in_out["transmission"]
            transmission_half = dict_in_out.get("transmission_half")
        else:
            res_transmission = calc_transmission_by_dictionary(
                dict_diffrn, index_hkl_measured, unit_cell_parameters, wavelength,
                flag_half_wavelength=flag_c_lambda,
                flag_warn=not flag_use_precalculated_data, dict_crystal=dict_crystal)
            if res_transmission is None:
                flag_absorption, flags_absorption = False, False
            else:
                transmission, transmission_half = res_transmission
                if flag_dict:
                    dict_in_out["transmission"] = transmission
                    dict_in_out["transmission_half"] = transmission_half
        if flag_absorption and flag_c_lambda and transmission_half is not None:
            n_domain = index_hkl.shape[1] // n_hkl
            c_lambda2 = c_lambda2 * numpy.tile(transmission_half / transmission, n_domain)

    return flag_absorption, flags_absorption, index_hkl_measured, transmission, transmission_half, c_lambda2


def calc_susceptibility_derivatives_of_intensity(  # noqa: PLR0913
        dder_plus: dict, dder_minus: dict, dder_f_m_perp: dict, dder_sft_ccs: dict,
        dder_f_m_perp_2hkl: dict | None, dder_sft_ccs_2hkl: dict | None, c_lambda2):
    """Derivatives of the intensities with up and down polarization over the atomic susceptibility.

    Menu: -

    The chain rule goes through the perpendicular magnetic structure
    factor of the reflections and, when the lambda/2 contamination
    ``c_lambda2`` is given, of the reflections 2h, 2k, 2l.

    Parameters
    ----------
    dder_plus, dder_minus : dict
        Derivatives of the intensities over ``f_m_perp_real``,
        ``f_m_perp_imag`` (and ``f_m_perp_2hkl_*``), the Cartesian
        component on the first axis.
    dder_f_m_perp, dder_f_m_perp_2hkl : dict
        Derivatives of the perpendicular magnetic structure factor over
        the real and imaginary parts of the structure-factor tensor.
    dder_sft_ccs, dder_sft_ccs_2hkl : dict
        Derivatives of the structure-factor tensor over
        ``mag_atom_susceptibility``.
    c_lambda2 : float or None
        Lambda/2 contamination, None when it is not taken into account.

    Returns
    -------
    dder_plus_mas, dder_minus_mas : numpy.ndarray
        Derivatives over the susceptibility components of every magnetic
        atom, in the layout of ``dder_sft_ccs["mag_atom_susceptibility"]``
        with the first two axes swapped.
    """
    dder_f_m_perp_mas = (
        dder_f_m_perp["sft_ccs_real"][:, :, na, :, na]
        * dder_sft_ccs["mag_atom_susceptibility"].real[na, :, :, :, :]
        + dder_f_m_perp["sft_ccs_imag"][:, :, na, :, na]
        * dder_sft_ccs["mag_atom_susceptibility"].imag[na, :, :, :, :]
    ).sum(axis=1)
    dder_plus_mas = (
        dder_plus["f_m_perp_real"][:, na, :, na] * dder_f_m_perp_mas.real +
        dder_plus["f_m_perp_imag"][:, na, :, na] * dder_f_m_perp_mas.imag).sum(axis=0)
    dder_minus_mas = (
        dder_minus["f_m_perp_real"][:, na, :, na] * dder_f_m_perp_mas.real +
        dder_minus["f_m_perp_imag"][:, na, :, na] * dder_f_m_perp_mas.imag).sum(axis=0)
    if c_lambda2 is not None:
        dder_f_m_perp_mas_2hkl = (
            dder_f_m_perp_2hkl["sft_ccs_real"][:, :, na, :, na]
            * dder_sft_ccs_2hkl["mag_atom_susceptibility"].real[na, :, :, :, :]
            + dder_f_m_perp_2hkl["sft_ccs_imag"][:, :, na, :, na]
            * dder_sft_ccs_2hkl["mag_atom_susceptibility"].imag[na, :, :, :, :]
        ).sum(axis=1)
        dder_plus_mas += (
        dder_plus["f_m_perp_2hkl_real"][:, na, :, na] * dder_f_m_perp_mas_2hkl.real +
        dder_plus["f_m_perp_2hkl_imag"][:, na, :, na] * dder_f_m_perp_mas_2hkl.imag).sum(axis=0)
        dder_minus_mas += (
        dder_minus["f_m_perp_2hkl_real"][:, na, :, na] * dder_f_m_perp_mas_2hkl.real +
        dder_minus["f_m_perp_2hkl_imag"][:, na, :, na] * dder_f_m_perp_mas_2hkl.imag).sum(axis=0)
    return numpy.swapaxes(dder_plus_mas, 0, 1), numpy.swapaxes(dder_minus_mas, 0, 1)


def calc_chi_sq_for_diffrn_by_dictionary(  # noqa: C901, PLR0912, PLR0915
        dict_diffrn, dict_crystal, dict_in_out: dict = None,
        flag_use_precalculated_data: bool=False,
        flag_calc_analytical_derivatives: bool = False) -> ChiSqResult:
    """Calculate chi_sq for diffrn experiment.
    """
    if dict_in_out is None:
        flag_dict = False
        flag_use_precalculated_data = False
        dict_in_out_keys = []
    else:
        flag_dict = True
        dict_in_out_keys = dict_in_out.keys()

    dict_diffrn_keys = dict_diffrn.keys()
    dict_crystal_keys = dict_crystal.keys()

    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    index_hkl = dict_diffrn["index_hkl"]
    n_hkl = index_hkl.shape[1]
    # domains: structural twins (jana_twin) times magnetic domains
    d_domain = form_domains_by_dictionary(dict_diffrn)
    if "magnetic_k_vector" in dict_crystal_keys:  # a satellite of another arm in a domain is one too
        l_index_domain = [] if d_domain is None else [
            calc_m_v(matrix, index_hkl)[0] for matrix in d_domain["matrices"][:, 1:].transpose()]
        warn_not_satellites(index_hkl, dict_crystal["magnetic_k_vector"], index_hkl_domains=l_index_domain)
    flag_twin = d_domain is not None
    flag_twin_fraction = False
    if flag_twin:
        flag_twin_fraction = bool(
            numpy.any(dict_diffrn.get("flags_twin_fraction", False)) or
            numpy.any(dict_diffrn.get("flags_magnetic_domain_fraction", False)))
        twin_fraction = d_domain["fraction"]
        # without the identity, the first domain
        twin_matrices = d_domain["matrices"][:, 1:]
        # Each domain maps the measured hkl of the first domain, so it is
        # applied to the original indices: N + 1 domains give N + 1 blocks of n_hkl.
        index_hkl_domains = [index_hkl, ]
        for twin_m in twin_matrices.transpose():
            index_hkl_domains.append(calc_m_v(twin_m, index_hkl)[0])
        index_hkl = numpy.concatenate(index_hkl_domains, axis=1)
    flags_unit_cell_parameters = dict_crystal["flags_unit_cell_parameters"]
    flag_unit_cell_parameters = numpy.any(flags_unit_cell_parameters)
    flag_volume_unit_cell = flag_unit_cell_parameters
    volume_unit_cell, dder_vuc = calc_volume_uc_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=flag_unit_cell_parameters
    )
    magnetic_field = dict_diffrn["magnetic_field"]
    flag_magnetic_field=False

    matrix_u = dict_diffrn["matrix_u"]
    # A twin domain is the whole crystal transformed by the magnetic twin
    # operation (T, theta): the laboratory field and polarization axis are
    # taken in the Cartesian system of every domain, the ordered moments
    # (k = 0 and k != 0) of a domain are theta m (time reversal theta = -1).
    # Field-induced moments (susceptibility) do not depend on theta.
    axis_z = matrix_u[6:9]
    moment_sign = 1.
    if flag_twin:
        axis_z = calc_axial_vector_by_twin_domains(
            axis_z, twin_matrices, unit_cell_parameters, n_hkl)
        magnetic_field = calc_axial_vector_by_twin_domains(
            magnetic_field, twin_matrices, unit_cell_parameters, n_hkl)
        twin_time_reversal = d_domain["time_reversal"]
        moment_sign = numpy.repeat(twin_time_reversal, n_hkl)
    if "wavelength_hkl" in dict_diffrn.keys():
        wavelength = dict_diffrn["wavelength_hkl"]
        flags_wavelength = False
    else:
        wavelength = dict_diffrn["wavelength"]
        flags_wavelength = dict_diffrn["flags_wavelength"]

    flip_ratio_excluded = dict_diffrn["flip_ratio_excluded"] # it also work for intensity

    flag_unpolarized, flag_asymmetry = False, False
    if "flip_ratio_es" in dict_diffrn_keys:
        flip_ratio_es = dict_diffrn["flip_ratio_es"]
        beam_polarization = dict_diffrn["beam_polarization"]
        flags_beam_polarization = dict_diffrn["flags_beam_polarization"]
        flipper_efficiency = dict_diffrn["flipper_efficiency"]
        flags_flipper_efficiency = dict_diffrn["flags_flipper_efficiency"]
        if "flag_asymmetry" in dict_diffrn_keys:
            flag_asymmetry = dict_diffrn["flag_asymmetry"]
    elif "intensity_es" in dict_diffrn_keys:
        intensity_es = dict_diffrn["intensity_es"]
        phase_scale = dict_diffrn["phase_scale"]
        beam_polarization = 1.
        flipper_efficiency = 1.
        flag_unpolarized = True
        flags_beam_polarization, flags_flipper_efficiency = False, False

    if "c_lambda2" in dict_diffrn_keys:
        c_lambda2 = dict_diffrn["c_lambda2"]
        flags_c_lambda2 = dict_diffrn["flags_c_lambda2"]
        index_2hkl = 2*index_hkl
    else:
        c_lambda2 = None
        flags_c_lambda2 = False
        index_2hkl = None
    dict_in_out["index_hkl"] = index_hkl
    flag_eq_ccs = flag_unit_cell_parameters
    if (flag_use_precalculated_data and not(flag_eq_ccs) and ("eq_ccs" in dict_in_out_keys)):
        eq_ccs = dict_in_out["eq_ccs"]
    else:
        eq_ccs, dder_eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=flag_unit_cell_parameters
        )
        if flag_dict:
            dict_in_out["eq_ccs"] = eq_ccs

    func_extinction, flag_extincton, d_flags_extinction = form_extinction_by_dictionary(
        dict_diffrn, dict_in_out, index_hkl, unit_cell_parameters, volume_unit_cell, wavelength, flags_wavelength,
        flag_unit_cell_parameters, flag_volume_unit_cell, flag_use_precalculated_data)

    d_phase = dict_in_out.setdefault("phases", {})
    if flag_use_precalculated_data and (dict_crystal["name"] in d_phase):
        dict_in_out_crystal_hkl = d_phase[dict_crystal["name"]]
        dict_in_out_crystal_hkl["index_hkl"] = index_hkl
    else:
        dict_in_out_crystal_hkl = {"index_hkl": index_hkl}
        d_phase[dict_crystal["name"]] = dict_in_out_crystal_hkl
    f_nucl, dder_f_nucl = calc_f_nucl_by_dictionary(
        dict_crystal, dict_in_out_crystal_hkl, flag_use_precalculated_data=flag_use_precalculated_data
    )
    flag_f_nucl = len(dder_f_nucl.keys()) > 0

    flag_para = False
    flag_sft_ccs = False
    if "atom_para_index" in dict_crystal.keys():
        sft_ccs, dder_sft_ccs = calc_sft_ccs_by_dictionary(
            dict_crystal, dict_in_out_crystal_hkl, flag_use_precalculated_data=flag_use_precalculated_data
        )
        flag_sft_ccs = len(dder_sft_ccs.keys()) > 0
        flag_para = True


    flag_ordered = False
    flag_f_m_perp_o_ccs = False
    if "atom_ordered_index" in dict_crystal_keys:
        f_m_perp_o_ccs, dder_f_m_perp_o_ccs = calc_f_m_perp_ordered_by_dictionary(
            dict_crystal, dict_in_out, flag_use_precalculated_data=flag_use_precalculated_data)
        flag_f_m_perp_o_ccs = len(dder_f_m_perp_o_ccs.keys()) > 0
        if "flags_atom_rho_multipole_plm" in dict_crystal_keys:
            flag_f_m_perp_o_ccs = flag_f_m_perp_o_ccs or dict_crystal["flags_atom_rho_multipole_plm"].any()
        if "flags_atom_rho_multipole_kappa" in dict_crystal_keys:
            flag_f_m_perp_o_ccs = flag_f_m_perp_o_ccs or dict_crystal["flags_atom_rho_multipole_kappa"].any()


        flag_ordered = True
        if flag_twin and ("flip_ratio_es" in dict_diffrn_keys) and not flag_use_precalculated_data:
            warn_net_moment_against_field(dict_crystal, axis_z, twin_time_reversal, n_hkl)

    if flag_para:
        flag_mag_atom_susceptibility = "mag_atom_susceptibility" in dder_sft_ccs.keys()

    # Structures with a propagation vector: the measured indices may be
    # fractional (H = h ± k); the nuclear part and the k = 0 magnetic part
    # scatter only at integer H.
    flag_magnetic_k = "atom_fourier_index" in dict_crystal_keys
    flag_f_m_perp_k = flag_magnetic_k and (
        flag_unit_cell_parameters or is_magnetic_k_refined(dict_crystal))
    flag_integer_hkl = numpy.all(
        numpy.abs(index_hkl - numpy.round(index_hkl)) < 1e-4, axis=0)
    if not numpy.all(flag_integer_hkl):
        f_nucl = f_nucl * flag_integer_hkl
        for key, value in dder_f_nucl.items():
            if value is not None:  # None: the parameter is not refined
                dder_f_nucl[key] = value * flag_integer_hkl

    # the moments not linear in the field are calculated again every time
    flag_nonlinear = has_nonlinear_moments(dict_crystal)
    temperature = dict_diffrn["temperature"][0] if "temperature" in dict_diffrn_keys else None
    flag_f_m_perp = flag_sft_ccs or flag_magnetic_field or flag_eq_ccs or flag_f_m_perp_o_ccs or \
        flag_f_m_perp_k or flag_nonlinear

    # derivatives of f_m_perp over the Stevens parameters (3, n_hkl, 27, n_atom_cef)
    dder_f_m_perp_cef = None
    if (flag_use_precalculated_data and not(flag_f_m_perp) and "f_m_perp" in dict_in_out_keys):
        f_m_perp = dict_in_out["f_m_perp"]
    else:
        if flag_para:
            f_m_perp, dder_f_m_perp = calc_f_m_perp_by_sft(
                sft_ccs,
                magnetic_field,
                eq_ccs,
                flag_sft_ccs=flag_sft_ccs,
                flag_magnetic_field=flag_magnetic_field,
                flag_eq_ccs=flag_eq_ccs,
            )
        else:
            f_m_perp = numpy.zeros(eq_ccs.shape, dtype=complex)
            dder_f_m_perp = {}

        if flag_ordered:
            f_m_perp += f_m_perp_o_ccs * moment_sign
            dder_f_m_perp.update(dder_f_m_perp_o_ccs)
        if flag_nonlinear:
            f_m_perp_nonlinear, dder_nonlinear = calc_f_m_perp_of_nonlinear_moments(
                dict_crystal, dict_in_out_crystal_hkl, index_hkl, magnetic_field, temperature, eq_ccs,
                flag_use_precalculated_data=flag_use_precalculated_data,
                flag_atom_cef_parameters=flag_calc_analytical_derivatives)
            f_m_perp = f_m_perp + f_m_perp_nonlinear
            dder_f_m_perp_cef = dder_nonlinear.get("atom_cef_parameters")
        if not numpy.all(flag_integer_hkl):
            f_m_perp = f_m_perp * flag_integer_hkl
            if dder_f_m_perp_cef is not None:
                dder_f_m_perp_cef = dder_f_m_perp_cef * flag_integer_hkl[na, :, na, na]
        if flag_magnetic_k:
            f_m_perp = f_m_perp + calc_f_m_perp_k_by_dictionary(
                dict_crystal, index_hkl, unit_cell_parameters) * moment_sign
        if flag_dict:
            dict_in_out["f_m_perp"] = f_m_perp

    d_2hkl = calc_structure_factors_at_2hkl(
        dict_crystal, dict_in_out, c_lambda2, index_2hkl, unit_cell_parameters, magnetic_field, eq_ccs, moment_sign,
        flag_para, flag_ordered, flag_magnetic_k, flag_magnetic_field, flag_eq_ccs, flag_f_m_perp,
        flag_use_precalculated_data, temperature=temperature,
        flag_atom_cef_parameters=dder_f_m_perp_cef is not None)
    c_lambda2, flag_c_lambda = d_2hkl["c_lambda2"], d_2hkl["flag_c_lambda"]
    f_nucl_2hkl, flag_f_nucl_2hkl = d_2hkl["f_nucl_2hkl"], d_2hkl["flag_f_nucl_2hkl"]
    f_m_perp_2hkl, flag_f_m_perp_2hkl = d_2hkl["f_m_perp_2hkl"], d_2hkl["flag_f_m_perp_2hkl"]
    dder_sft_ccs_2hkl, dder_f_m_perp_2hkl = d_2hkl["dder_sft_ccs_2hkl"], d_2hkl["dder_f_m_perp_2hkl"]

    # Absorption: the transmission factor A of each measured reflection
    # multiplies both intensities (it cancels in the flip ratio); the
    # lambda/2 contamination has its own A (mu at lambda/2), so its weight
    # c_lambda2 becomes c_lambda2 A(lambda/2) / A(lambda). mu comes from
    # the composition of the crystal unless the experiment gives it.
    (flag_absorption, flags_absorption, index_hkl_measured, transmission, transmission_half,
     c_lambda2) = calc_transmission_of_reflections(
        dict_diffrn, dict_crystal, dict_in_out, index_hkl, n_hkl, unit_cell_parameters, wavelength,
        flags_wavelength, c_lambda2, flag_c_lambda, flag_unit_cell_parameters, flag_use_precalculated_data)

    flag_flip_ratio = flag_extincton or flags_beam_polarization or flags_flipper_efficiency or \
        flag_f_nucl or flag_f_m_perp or flags_c_lambda2 or flag_f_nucl_2hkl or flag_f_m_perp_2hkl or\
        flag_twin_fraction or flags_absorption
    if (flag_use_precalculated_data and not(flag_flip_ratio)
            and "iint_plus" in dict_in_out_keys and "iint_minus" in dict_in_out_keys):
        iint_plus = dict_in_out["iint_plus"]
        iint_minus = dict_in_out["iint_minus"]
    else:
        iint_plus, iint_minus, dder_plus, dder_minus = calc_intensities_by_structure_factors(
            beam_polarization, flipper_efficiency, f_nucl, f_m_perp, axis_z,
            func_extinction=func_extinction,
            c_lambda2=c_lambda2, f_nucl_2hkl=f_nucl_2hkl, f_m_perp_2hkl=f_m_perp_2hkl,
            flag_beam_polarization=flags_beam_polarization, flag_flipper_efficiency=flags_flipper_efficiency,
            flag_f_nucl=flag_f_nucl, flag_f_m_perp=flag_f_m_perp,
            flag_c_lambda2=flags_c_lambda2,
            flag_f_nucl_2hkl=flag_f_nucl_2hkl, flag_f_m_perp_2hkl=flag_f_m_perp_2hkl,
            dict_in_out=dict_in_out)
        if dder_f_m_perp_cef is not None:
            for dder_intensity in (dder_plus, dder_minus):
                dder_intensity["atom_cef_parameters"] = calc_stevens_derivatives_of_intensity(
                    dder_intensity, dder_f_m_perp_cef, d_2hkl["dder_f_m_perp_cef_2hkl"])
        if flag_twin:
            iint_plus_twin = iint_plus.reshape((n_hkl, -1), order='F')
            iint_minus_twin = iint_minus.reshape((n_hkl, -1), order='F')
            iint_plus = (iint_plus_twin*numpy.expand_dims(twin_fraction, axis=0)).sum(axis=1)
            iint_minus = (iint_minus_twin*numpy.expand_dims(twin_fraction, axis=0)).sum(axis=1)
            for key, item in dder_plus.items():
                dder_plus[key] = (
                    item.reshape(
                        item.shape[:-1]
                        + (
                            n_hkl,
                            -1,
                        ),
                        order="F",
                    )
                    * numpy.expand_dims(twin_fraction, axis=tuple(range(item.ndim)))
                ).sum(axis=item.ndim)
            for key, item in dder_minus.items():
                dder_minus[key] = (
                    item.reshape(
                        item.shape[:-1]
                        + (
                            n_hkl,
                            -1,
                        ),
                        order="F",
                    )
                    * numpy.expand_dims(twin_fraction, axis=tuple(range(item.ndim)))
                ).sum(axis=item.ndim)
        # iint_plus = iint_plus * numpy.power(wavelength, 4) # FIXME: It should be for the TOF
        if flag_dict:
            dict_in_out["iint_plus"] = iint_plus
            dict_in_out["iint_minus"] = iint_minus

    if flag_absorption:
        iint_plus_raw, iint_minus_raw = iint_plus, iint_minus
        iint_plus = iint_plus_raw * transmission
        iint_minus = iint_minus_raw * transmission

    if flag_asymmetry:
        asymmetry_e = (flip_ratio_es[0] -1.)/(flip_ratio_es[0] + 1.)
        asymmetry_s = (
            numpy.sqrt(2.0)
            * flip_ratio_es[1]
            * numpy.sqrt(numpy.square(flip_ratio_es[0]) + 1.0)
            / numpy.square(flip_ratio_es[0] + 1.0)
        )
        exp_value = numpy.stack([asymmetry_e, asymmetry_s], axis=0)

        model_exp, dder_model_exp = calc_asymmetry_by_iint(
            iint_plus, iint_minus, c_lambda2=None, iint_2hkl=None,
            flag_iint_plus=True, flag_iint_minus=True,
            flag_c_lambda2=False, flag_iint_2hkl=False)
    elif flag_unpolarized:
        model_exp = (iint_plus + iint_minus)*phase_scale
        dict_in_out["intensity_calc"] = model_exp
        exp_value = intensity_es
        dder_model_exp = {
            "iint_plus": numpy.ones_like(iint_plus)*phase_scale,
            "iint_minus": numpy.ones_like(iint_minus)*phase_scale,
            }
    else:
        model_exp, dder_model_exp = calc_flip_ratio_by_iint(
            iint_plus, iint_minus, c_lambda2=None, iint_2hkl=None,
            flag_iint_plus=True, flag_iint_minus=True,
            flag_c_lambda2=False, flag_iint_2hkl=False)
        exp_value = flip_ratio_es

    index_true = numpy.logical_not(flip_ratio_excluded)
    l_residual: list = []
    chi_sq, dder_chi_sq_model = calc_chi_sq_by_signal(
        exp_value[0], exp_value[1], model_exp, included_points=index_true,
        flag_signal_model=True, l_residual=l_residual)
    der_model_int_plus = dder_model_exp["iint_plus"]
    der_model_int_minus = dder_model_exp["iint_minus"]
    if flag_absorption:
        # derivatives over the intensities without absorption
        der_model_int_plus = der_model_int_plus * transmission
        der_model_int_minus = der_model_int_minus * transmission

    n_hkl = index_true.sum()
    if flag_dict:
        dict_in_out["chi_sq"] = chi_sq
        dict_in_out["n_hkl"] = n_hkl
        dict_in_out["residual"] = form_residual(l_residual)

    der_chi_sq_model = dder_chi_sq_model["signal_model"][index_true]
    dder_chi_sq_model_model = dder_chi_sq_model["signal_model_signal_model"][index_true]

    dder_plus_crystal, dder_minus_crystal = {}, {}
    if flag_para and flag_mag_atom_susceptibility:
        (dder_plus_crystal["mag_atom_susceptibility"],
         dder_minus_crystal["mag_atom_susceptibility"]) = calc_susceptibility_derivatives_of_intensity(
            dder_plus, dder_minus, dder_f_m_perp, dder_sft_ccs, dder_f_m_perp_2hkl, dder_sft_ccs_2hkl,
            c_lambda2)

    if dder_f_m_perp_cef is not None:
        # derivatives of the intensities without absorption, points first
        dder_plus_crystal["atom_cef_parameters"] = numpy.moveaxis(dder_plus["atom_cef_parameters"], -1, 0)
        dder_minus_crystal["atom_cef_parameters"] = numpy.moveaxis(dder_minus["atom_cef_parameters"], -1, 0)

    dder_plus_diffrn, dder_minus_diffrn = {}, {}
    if flags_beam_polarization:
        dder_plus_diffrn["beam_polarization"] = dder_plus["beam_polarization"][:, na]
        dder_minus_diffrn["beam_polarization"] = dder_minus["beam_polarization"][:, na]
    if flags_flipper_efficiency:
        dder_minus_diffrn["flipper_efficiency"] = dder_minus["flipper_efficiency"][:, na]
    for name, flags in d_flags_extinction.items():
        if flags:  # "extinction_q_hh" is "q_hh" of calc_extinction_*
            dder_plus_diffrn[name] = dder_plus[name[len("extinction_"):]][:, na]
            dder_minus_diffrn[name] = dder_minus[name[len("extinction_"):]][:, na]
    if flags_c_lambda2:
        dder_plus_diffrn["c_lambda2"] = dder_plus["c_lambda2"][:, na]
        dder_minus_diffrn["c_lambda2"] = dder_minus["c_lambda2"][:, na]
        if flag_absorption and transmission_half is not None:
            ratio_half = transmission_half / transmission
            dder_plus_diffrn["c_lambda2"] = dder_plus_diffrn["c_lambda2"] * ratio_half[:, na]
            dder_minus_diffrn["c_lambda2"] = dder_minus_diffrn["c_lambda2"] * ratio_half[:, na]
    if flags_absorption:
        flag_half = flag_c_lambda and transmission_half is not None
        if flag_calc_analytical_derivatives:
            dder_transmission = calc_transmission_derivatives_by_dictionary(
                dict_diffrn, index_hkl_measured, unit_cell_parameters, wavelength,
                flag_half_wavelength=flag_half, dict_crystal=dict_crystal)
        else:
            dder_transmission = {}
        if flag_half and len(dder_transmission) > 0:
            # I = A I_1 + c A_half I_2: the lambda/2 part c (A_half/A) I_2 of
            # iint_raw is the same for both channels
            iint_plus_1 = calc_intensities_by_structure_factors(
                beam_polarization, flipper_efficiency, f_nucl, f_m_perp, axis_z,
                func_extinction=func_extinction)[0]
            if flag_twin:
                iint_plus_1 = (iint_plus_1.reshape((n_hkl, -1), order='F') *
                               numpy.expand_dims(twin_fraction, axis=0)).sum(axis=1)
            iint_half = iint_plus_raw - iint_plus_1
        else:
            iint_half = numpy.zeros_like(iint_plus_raw)
        for name in L_ABSORPTION_PARAMETERS:
            flags = dict_diffrn.get(f"flags_{name:}")
            if flags is None or not numpy.any(flags):
                continue
            # model = f(A iint_raw), d model / d iint_raw = f' A (see above), so
            # dder = d(A iint_raw)/dp / A
            if name in dder_transmission:
                der_a, der_a_half = dder_transmission[name]
                dlna = der_a / transmission[:, na]
                term_half = 0.
                if flag_half:
                    dlna_half = der_a_half / transmission_half[:, na]
                    term_half = iint_half[:, na] * (dlna_half - dlna)
                dder_plus_diffrn[name] = iint_plus_raw[:, na] * dlna + term_half
                dder_minus_diffrn[name] = iint_minus_raw[:, na] * dlna + term_half
            else:
                zeros = numpy.zeros((transmission.size, numpy.atleast_1d(flags).size), dtype=float)
                dder_plus_diffrn[name] = zeros
                dder_minus_diffrn[name] = zeros

    # the parameters of the domains and the scale, when no derivative of the
    # intensities is given for them above
    n_point = index_true.size
    for name in ("phase_scale", "twin_fraction", "magnetic_domain_fraction"):
        if (name in dder_plus_diffrn) or (name in dder_minus_diffrn) or not numpy.any(
                dict_diffrn.get(f"flags_{name:}", False)):
            continue
        if name == "phase_scale":
            # the scale cancels in flip ratios and asymmetries; unpolarized
            # intensities are scale (I+ + I-): d model / d scale = I+ + I-
            dder_plus_p = numpy.zeros(shape=(n_point, 1), dtype=float)
            dder_minus_p = numpy.zeros(shape=(n_point, 1), dtype=float)
            if flag_unpolarized:
                dder_plus_p[:, 0] = numpy.divide(
                    iint_plus, der_model_int_plus, out=numpy.zeros_like(iint_plus, dtype=float),
                    where=der_model_int_plus != 0.)
                dder_minus_p[:, 0] = numpy.divide(
                    iint_minus, der_model_int_minus, out=numpy.zeros_like(iint_minus, dtype=float),
                    where=der_model_int_minus != 0.)
        else:
            i_set = 0 if name == "twin_fraction" else 1
            dder_plus_p = calc_dder_domain_fractions(
                iint_plus_twin, d_domain["fraction_twin"], d_domain["fraction_magnetic"])[i_set]
            dder_minus_p = calc_dder_domain_fractions(
                iint_minus_twin, d_domain["fraction_twin"], d_domain["fraction_magnetic"])[i_set]
        dder_plus_diffrn[name], dder_minus_diffrn[name] = dder_plus_p, dder_minus_p

    # the parameters without analytical derivatives (wavelength, offsets,
    # resolution, ...) get NaN (unknown)
    (dder_plus_p, dder_minus_p), l_parameter_name = collect_parameter_derivatives(
        dict_diffrn, [dder_plus_diffrn, dder_minus_diffrn], (n_point, ))
    (dder_plus_p_crystal, dder_minus_p_crystal), l_parameter_name_crystal = collect_parameter_derivatives(
        dict_crystal, [dder_plus_crystal, dder_minus_crystal], (n_point, ))
    l_parameter_name.extend(l_parameter_name_crystal)
    der_chi_sq, dder_chi_sq = numpy.array([], dtype=float), numpy.array([[]], dtype=float)
    if len(l_parameter_name) > 0:
        dder_plus_p = numpy.concatenate([dder_plus_p, dder_plus_p_crystal], axis=1)
        dder_minus_p = numpy.concatenate([dder_minus_p, dder_minus_p_crystal], axis=1)
        der_model_p = der_model_int_plus[:, na]*dder_plus_p + der_model_int_minus[:, na]*dder_minus_p
        # chi_sq is summed over the reflections that are not excluded only
        der_chi_sq, dder_chi_sq = calc_chi_sq_derivatives_by_model_derivatives(
            der_chi_sq_model, dder_chi_sq_model_model, der_model_p[index_true])

    return ChiSqResult(chi_sq, n_hkl, der_chi_sq, dder_chi_sq, l_parameter_name)
