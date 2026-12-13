import logging
import warnings

import numpy
import scipy
import scipy.optimize

from cryspy.A_functions_base.absorption import calc_transmission_by_dictionary
from cryspy.A_functions_base.extinction import (
    calc_extinction_qani,
    calc_extinction_sphere,
)
from cryspy.A_functions_base.flip_ratio import (
    calc_asymmetry_by_iint,
    calc_flip_ratio_by_iint,
    calc_iint,
)
from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal
from cryspy.A_functions_base.function_1_error_simplex import (
    error_estimation_simplex,
)
from cryspy.A_functions_base.matrix_operations import calc_m_v, calc_vv_as_v1_v2_v1
from cryspy.A_functions_base.mempy import (
    calc_chi_atoms,
    calc_full_grid_auc_index,
    calc_mem_chi,
    calc_mem_col,
    calc_mem_m,
    calc_mem_m_k,
    calc_mem_nucl,
    calc_mem_step_factor,
    calc_model_value_by_precalculated_data,
    calc_point_amplitude_k,
    calc_point_ordered,
    calc_point_susceptibility,
    calc_symm_elem_points_by_index_points,
    form_basins_2,
    get_uniform_density_ani_2,
    get_uniform_density_col,
    renormailize_density_ani_2,
    renormailize_density_col,
)
from cryspy.A_functions_base.multipoles import calc_multipole_density
from cryspy.A_functions_base.orbital_functions import calc_density_spherical
from cryspy.A_functions_base.powder_diffraction_const_wavelength import calc_ttheta_by_sthovl
from cryspy.A_functions_base.progress import PROGRESS
from cryspy.A_functions_base.structure_factor import calc_f_nucl_by_dictionary
from cryspy.A_functions_base.structure_factor_magnetic_k import (
    calc_magnetic_space_group_of_k0_by_dictionary,
    calc_moment_modulation_by_dictionary,
)
from cryspy.A_functions_base.symmetry_elements import (
    calc_asymmetric_unit_cell_indexes,
)
from cryspy.A_functions_base.twin_domains import form_domains_by_dictionary
from cryspy.A_functions_base.unit_cell import (
    calc_axial_vector_by_twin_domains,
    calc_eq_ccs_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
    calc_volume_uc_by_unit_cell_parameters,
)
from cryspy.exceptions import CrysPyWarning
from cryspy.procedure_mempy.mempy_den_file import save_density_to_den_file

logger = logging.getLogger(__name__)


def form_mem_crystal_dictionary(dict_crystal: dict) -> dict:
    """Crystal dictionary in the form used by MEM.

    MEM of ordered moments works with the magnetic space group of the cell
    (``full_mcif_elems`` with the time reversal, ``atom_ordered_*``). A
    crystal given by a magnetic superspace group with k = 0 (as after
    ``Crystal.convert_to_superspace``) is the same structure: its
    magnetic space group and moments are taken from the superspace
    operations and the cos components of atom_site_moment_Fourier. With
    k ≠ 0 (commensurate or not) the dictionary is kept: the density of
    every magnetic atom is reconstructed in the cell and its moments are
    modulated by the Fourier amplitudes (``calc_mem_m_k``). Other
    dictionaries are returned unchanged.

    Parameters
    ----------
    dict_crystal : dict
        Crystal dictionary (``Crystal.get_dictionary()``).

    Returns
    -------
    dict
        The dictionary itself or a copy without the superspace keys.
    """
    if "magnetic_k_vector" not in dict_crystal.keys():
        return dict_crystal
    if not numpy.allclose(dict_crystal["magnetic_k_vector"], 0., atol=1e-5):
        return dict_crystal  # MEM with the modulated moments (calc_mem_m_k)
    dict_mem = {key: value for key, value in dict_crystal.items()
                if not (key.startswith("magnetic_k_") or "atom_fourier" in key)}
    dict_mem.update(calc_magnetic_space_group_of_k0_by_dictionary(dict_crystal))
    if "atom_ordered_label" in dict_mem.keys() and "mag_atom_label" in dict_mem.keys():
        flag_2d = numpy.expand_dims(dict_mem["atom_ordered_label"], axis=0) == \
            numpy.expand_dims(dict_mem["mag_atom_label"], axis=1)
        args = numpy.argwhere(flag_2d)
        dict_mem["mag_atom_ordered_index"] = args[args[:, 1].argsort()][:, 0]
    return dict_mem


def form_grid_amplitudes_k(dict_crystal: dict, mag_atom_label, n_abc) -> list:
    """Amplitudes of the modulated moments of every magnetic atom on the grid.

    For every atom of ``mag_atom_label`` and every propagation vector of
    its Fourier components: ``(k_vector, amplitude (3, n_grid))``, see
    ``calc_point_amplitude_k`` (grid order of ``calc_mem_m_k``).
    """
    modulation = calc_moment_modulation_by_dictionary(dict_crystal)
    n_abc = numpy.asarray(n_abc, dtype=int)
    index_grid = numpy.stack(numpy.meshgrid(
        *[numpy.arange(n) for n in n_abc], indexing="ij"), axis=0).reshape(3, -1)
    fract_grid = index_grid / n_abc[:, numpy.newaxis]
    labels = numpy.array(modulation["label"], dtype=str)
    l_atom_amplitude = []
    for label in mag_atom_label:
        l_k_amplitude = []
        for i_k in numpy.unique(modulation["k_index"][labels == label]):
            flag = (labels == label) & (modulation["k_index"] == i_k)
            k_vector = modulation["k_vectors"][:, i_k]
            amplitude = calc_point_amplitude_k(
                fract_grid, dict_crystal["unit_cell_parameters"],
                modulation["fract_xyz"][:, flag], modulation["amplitude"][:, flag],
                k_vector)
            l_k_amplitude.append((k_vector, amplitude))
        l_atom_amplitude.append(l_k_amplitude)
    return l_atom_amplitude




def take_twin_domains(dict_diffrn):
    """Fractions of the twin domains (the first one = 1 - sum of the others)
    and the indices of every domain, as in RhoChi (rhochi_diffrn.py): the
    structural twins (jana_twin) times the magnetic domains
    (magnetic_domain); each domain maps the measured hkl to its hkl.

    Returns
    -------
    twin_fraction : numpy.ndarray, shape (n_domain,)
    index_hkl_domains : numpy.ndarray, shape (3, n_domain * n_hkl)
        Blocks of n_hkl indices, the measured ones first.
    """
    index_hkl = dict_diffrn["index_hkl"]
    d_domain = form_domains_by_dictionary(dict_diffrn)
    if d_domain is None:
        return numpy.ones((1,), dtype=float), index_hkl
    l_index_hkl = [index_hkl] + [
        calc_m_v(twin_m, index_hkl)[0] for twin_m in d_domain["matrices"][:, 1:].transpose()]
    return d_domain["fraction"], numpy.concatenate(l_index_hkl, axis=1)


def sum_twin_domains(value_domains: numpy.ndarray, twin_fraction: numpy.ndarray) -> numpy.ndarray:
    """Sum over the domains of a value of shape (n_domain * n_hkl, ...) with
    the domain blocks along axis 0, weighted by the fractions."""
    n_domain = twin_fraction.size
    value = value_domains.reshape((n_domain, -1) + value_domains.shape[1:])
    return numpy.tensordot(twin_fraction, value, axes=(0, 0))

def take_included_reflections(dict_diffrn) -> numpy.ndarray:
    """Reflections of the experiment that enter chi_sq: not excluded by the
    user and with a positive sigma (see DiffrnReflnL.get_dictionary)."""
    n_hkl = dict_diffrn["index_hkl"].shape[1]
    return numpy.logical_not(dict_diffrn.get("flip_ratio_excluded", numpy.zeros(n_hkl, dtype=bool)))


def form_exp_value_sigma(l_exp_value_sigma: list, l_included: list):
    """Joined values and sigmas of all experiments with the mask of the
    included reflections. Excluded reflections get value 0 and sigma 1, so
    that they give finite zero terms (sigma 0 gave chi_sq inf, then nan)."""
    exp_value_sigma = numpy.concatenate(l_exp_value_sigma, axis=1)
    flag_included = numpy.concatenate(l_included, axis=0)
    flag_bad = numpy.logical_not(flag_included)
    exp_value_sigma[0, flag_bad] = 0.
    exp_value_sigma[1, flag_bad] = 1.
    return exp_value_sigma, flag_included

def take_measured_value_sigma(dict_diffrn: dict, flag_asymmetry: bool) -> numpy.ndarray:
    """Measured values and sigmas of one experiment that the MEM fits.

    The values are the flip ratios (polarized data) or the integrated
    intensities (unpolarized data). With ``flag_asymmetry`` they are the
    asymmetries (R - 1) / (R + 1) or the square roots of the intensities.
    The sigma of the square root is propagated to first order; the sigma
    of the asymmetry is the geometric sum of its derivatives over R.

    Parameters
    ----------
    dict_diffrn : dict
        Dictionary of the experiment with ``flip_ratio_es`` or
        ``intensity_es`` (value and sigma, shape ``(2, n_hkl)``).
    flag_asymmetry : bool
        Fit the asymmetries (square roots of the intensities) instead of the
        flip ratios (intensities).

    Returns
    -------
    value_sigma : numpy.ndarray, shape (2, n_hkl)
        Values and their sigmas.
    """
    flag_pol = "flip_ratio_es" in dict_diffrn.keys()
    if flag_pol:
        flip_ratio_es = dict_diffrn["flip_ratio_es"]
    else:
        intensity_es = dict_diffrn["intensity_es"]

    if flag_asymmetry:
        if flag_pol:
            asymmetry_e = (flip_ratio_es[0] - 1.0) / (
                flip_ratio_es[0] + 1.0
            )
            # the convention of MEMPy, kept on purpose: the geometric sum of
            # the derivatives of the asymmetry over R, not 2 sigma_R / (R + 1)^2
            asymmetry_s = (
                numpy.sqrt(2.0)
                * flip_ratio_es[1]
                * numpy.sqrt(numpy.square(flip_ratio_es[0]) + 1.0)
                / numpy.square(flip_ratio_es[0] + 1.0)
            )
            asymmetry_es = numpy.stack([asymmetry_e, asymmetry_s], axis=0)
            return asymmetry_es
        else:
            sqrt_int_e = numpy.sqrt(intensity_es[0])
            sqrt_int_s = 0.5 * intensity_es[1] / sqrt_int_e
            sqrt_int_es = numpy.stack([sqrt_int_e, sqrt_int_s], axis=0)
            return sqrt_int_es
    else:
        if flag_pol:
            return flip_ratio_es
        else:
            return intensity_es


def calc_multipole_prior_density(
        dict_crystal: dict, point_atom_symm_elems_auc, symm_elem_auc, unit_cell_parameters):
    """Prior magnetization density of the atoms given by multipoles.

    The density of every atom of ``atom_rho_multipole`` is calculated at the
    points of its basin in the asymmetric unit cell, in the local axes of
    the atom (``atom_local_axes``).

    Parameters
    ----------
    dict_crystal : dict
        Dictionary of the crystal with the keys ``atom_rho_multipole_*`` and
        ``atom_local_axes_*``.
    point_atom_symm_elems_auc : numpy.ndarray
        Symmetry elements that bring every point of the asymmetric unit cell
        to the basin of every magnetic atom, shape ``(14, n_point, n_atom)``.
    symm_elem_auc : numpy.ndarray
        Points of the asymmetric unit cell as symmetry elements.
    unit_cell_parameters : numpy.ndarray
        a, b, c (Angstrom), alpha, beta, gamma (radians).

    Returns
    -------
    atom_rho_multipole_label : numpy.ndarray
        Labels of the atoms given by multipoles.
    multipole_density_prior : numpy.ndarray
        Density of these atoms at the points, shape ``(n_point, n_atom)``.
    """
    atom_label = dict_crystal["atom_label"]
    atom_fract_xyz = dict_crystal["atom_fract_xyz"]
    atom_rho_multipole_label = dict_crystal["atom_rho_multipole_label"]
    atom_local_axes_label = dict_crystal["atom_local_axes_label"]
    atom_local_axes_matrix = dict_crystal["atom_local_axes_matrix"]
    l_hh_1, l_hh_2 = [], []
    for label in atom_rho_multipole_label:
        ind_1 = numpy.squeeze(numpy.argwhere(atom_label == label))
        ind_2 = numpy.squeeze(
            numpy.argwhere(atom_local_axes_label == label)
        )
        l_hh_1.append(atom_fract_xyz[..., ind_1])
        l_hh_2.append(atom_local_axes_matrix[..., ind_2])
    atom_rho_multipole_fract_xyz = numpy.stack(l_hh_1, axis=-1)
    atom_rho_multipole_transformation_matrix = numpy.stack(l_hh_2, axis=-1)
    atom_rho_multipole_plm = dict_crystal["atom_rho_multipole_plm"]
    atom_rho_multipole_lm = dict_crystal["atom_rho_multipole_lm"]
    l_kappa = dict_crystal["atom_rho_multipole_kappa"]

    l_n, l_zeta, l_coeff = dict_crystal["atom_rho_multipole_n_zeta_coeff"]

    multipole_density_prior = calc_multipole_density(
        point_atom_symm_elems_auc,
        symm_elem_auc,
        unit_cell_parameters,
        atom_rho_multipole_fract_xyz,
        atom_rho_multipole_transformation_matrix,
        atom_rho_multipole_lm,
        atom_rho_multipole_plm,
        l_n,
        l_zeta,
        l_coeff,
        l_kappa,
    )
    return atom_rho_multipole_label, multipole_density_prior


def calc_core_prior_density_ani(  # noqa: PLR0913
        dict_crystal: dict, mag_atom_label, point_atom_distance_auc, density_ani_prior_uniform,
        atom_rho_multipole_label, multipole_density_prior):
    """Prior magnetization density of every magnetic atom before renormalization.

    The density of an atom is given by its multipoles, else by the
    spherical density of its core shell (``atom_electron_configuration``),
    else it is uniform (with a warning).

    Parameters
    ----------
    dict_crystal : dict
        Dictionary of the crystal (``shell_<label>``, ``mag_atom_kappa``).
    mag_atom_label : numpy.ndarray
        Labels of the magnetic atoms, shape ``(n_atom,)``.
    point_atom_distance_auc : numpy.ndarray
        Distance from every point of the asymmetric unit cell to every
        magnetic atom (Angstrom), shape ``(n_point, n_atom)``.
    density_ani_prior_uniform : numpy.ndarray
        Uniform density, shape ``(n_point, n_atom)``.
    atom_rho_multipole_label : numpy.ndarray or list
        Labels of the atoms given by multipoles (empty without them).
    multipole_density_prior : numpy.ndarray or None
        Density of these atoms, shape ``(n_point, n_multipole_atom)``.

    Returns
    -------
    density_ani_prior : numpy.ndarray, shape (n_point, n_atom)
    """
    density_ani_prior = numpy.zeros_like(point_atom_distance_auc)
    for ind_ordered, label in enumerate(mag_atom_label):
        s_label = f"shell_{label:}"
        if label in atom_rho_multipole_label:
            logger.info(f"Prior density of {label} in channel ani is defined by multipoles.")
            ind = numpy.squeeze(
                numpy.argwhere(atom_rho_multipole_label == label)
            )
            density_ani_prior[:, ind_ordered] = (
                multipole_density_prior[:, ind]
            )
        elif s_label in dict_crystal.keys():
            dict_shell = dict_crystal[s_label]
            kappa = float(
                dict_crystal["mag_atom_kappa"][
                    dict_crystal["mag_atom_label"] == label
                ].squeeze()
            )
            den_atom = calc_density_spherical(
                point_atom_distance_auc[:, ind_ordered],
                dict_shell["core_population"],
                dict_shell["core_coeff"],
                dict_shell["core_zeta"],
                dict_shell["core_n"],
                kappa,
            )
            density_ani_prior[:, ind_ordered] = den_atom
            logger.info(f"Prior density of {label} in channel ani is spherical.")
        else:
            # a density spread over the whole cell has almost no Fourier
            # components: the MEM starts from nearly zero magnetic intensity
            warnings.warn(
                f"Prior density of {label} in channel ani is uniform: its electron "
                "configuration is not given. Give it in the loop atom_electron_configuration "
                f"(_atom_electron_configuration_label {label}, _atom_electron_configuration_core, "
                "e.g. 4f8 for Tb3+) to start from the core density.",
                CrysPyWarning, stacklevel=3)
            density_ani_prior[:, ind_ordered] = (
                density_ani_prior_uniform[:, ind_ordered]
            )
    return density_ani_prior


def calc_prior_density_nucl(  # noqa: PLR0913
        point_atom_nucl_distance_auc, flag_uniform_prior_density: bool, point_multiplicity,
        atom_multiplicity, volume_unit_cell: float, number_unit_cell: int):
    """Prior nuclear density: uniform, or every atom on the point nearest to it.

    Parameters
    ----------
    point_atom_nucl_distance_auc : numpy.ndarray
        Distance from every point of the asymmetric unit cell to every atom
        (Angstrom), shape ``(n_point, n_atom)``.
    flag_uniform_prior_density : bool
        Uniform prior density.
    point_multiplicity : numpy.ndarray
        Multiplicity of the points, shape ``(n_point,)``.
    atom_multiplicity : numpy.ndarray
        Multiplicity of the atoms, shape ``(n_atom,)``.
    volume_unit_cell : float
        Volume of the unit cell (Angstrom^3).
    number_unit_cell : int
        Number of points in the unit cell.

    Returns
    -------
    density_nucl_prior : numpy.ndarray, shape (n_point, n_atom)
    """
    density_nucl_prior_uniform = get_uniform_density_ani_2(
        point_multiplicity,
        atom_multiplicity,
        volume_unit_cell,
        number_unit_cell,
    )
    if flag_uniform_prior_density:
        density_nucl_prior = density_nucl_prior_uniform
        logger.info("Prior density in channel nucl is uniform.")
    else:
        arg_min = numpy.argmin(point_atom_nucl_distance_auc, axis=0)
        density_nucl_prior = numpy.zeros_like(point_atom_nucl_distance_auc)
        for ind, arg in enumerate(arg_min):
            density_nucl_prior[arg, ind] = 1.0
    density_nucl_prior = renormailize_density_ani_2(
        density_nucl_prior,
        point_multiplicity,
        atom_multiplicity,
        volume_unit_cell,
        number_unit_cell,
    )
    return density_nucl_prior


def form_mem_extinction(dict_diffrn: dict, index_hkl, cos_2theta, wavelength, volume_unit_cell: float):
    """Extinction correction of the MEM reconstruction, without derivatives over its parameters.

    Parameters
    ----------
    dict_diffrn : dict
        Dictionary of the experiment with ``extinction_model`` ("qani" or a
        model of calc_extinction_sphere) and its parameters.
    index_hkl : numpy.ndarray
        Miller indices, shape ``(3, n_hkl)``.
    cos_2theta : numpy.ndarray
        Cosine of the scattering angle, shape ``(n_hkl,)``.
    wavelength : float
        Wavelength (Angstrom).
    volume_unit_cell : float
        Volume of the unit cell (Angstrom^3).

    Returns
    -------
    func_extinction : callable or None
        ``func_extinction(f_sq, flag_f_sq)`` as calc_iint takes it, None
        without an extinction model.
    """
    if "extinction_model" in dict_diffrn.keys():
        extinction_model = dict_diffrn["extinction_model"]
        if extinction_model == "qani":
            q_hh = dict_diffrn["extinction_q_hh"]
            q_kk = dict_diffrn["extinction_q_kk"]
            q_ll = dict_diffrn["extinction_q_ll"]
            q_hk = dict_diffrn["extinction_q_hk"]
            q_hl = dict_diffrn["extinction_q_hl"]
            q_kl = dict_diffrn["extinction_q_kl"]
        else:
            extinction_radius = dict_diffrn["extinction_radius"]
            extinction_mosaicity = dict_diffrn["extinction_mosaicity"]

        def func_extinction(f_sq, flag_f_sq: bool = False):
            if extinction_model == "qani":
                return calc_extinction_qani(
                    index_hkl,
                    f_sq,
                    q_hh,
                    q_kk,
                    q_ll,
                    q_hk,
                    q_hl,
                    q_kl,
                    cos_2theta,
                    wavelength,
                    flag_f_sq=flag_f_sq,
                    flag_cos_2theta=False,
                    flag_wavelength=False,
                    flag_q_hh=False,
                    flag_q_kk=False,
                    flag_q_ll=False,
                    flag_q_hk=False,
                    flag_q_hl=False,
                    flag_q_kl=False,
                )

            else:
                return calc_extinction_sphere(
                    f_sq,
                    extinction_radius,
                    extinction_mosaicity,
                    volume_unit_cell,
                    cos_2theta,
                    wavelength,
                    extinction_model,
                    flag_f_sq=flag_f_sq,
                    flag_radius=False,
                    flag_mosaicity=False,
                    flag_volume_unit_cell=False,
                    flag_cos_2theta=False,
                    flag_wavelength=False,
                )

    else:
        func_extinction = None
    return func_extinction


def calc_mem_model_value_by_iint(dict_diffrn: dict, iint_plus, iint_minus, flag_asymmetry: bool):
    """Model values of one experiment fitted by the MEM and their derivatives over the intensities.

    The values are the flip ratios (polarized data, ``flip_ratio_es`` in
    ``dict_diffrn``) or the intensities times ``phase_scale``; with
    ``flag_asymmetry`` the asymmetries or the square roots of the
    intensities (see take_measured_value_sigma).

    Parameters
    ----------
    dict_diffrn : dict
        Dictionary of the experiment.
    iint_plus, iint_minus : numpy.ndarray
        Integrated intensities for the polarization up and down,
        shape ``(n_hkl,)``.
    flag_asymmetry : bool
        Fit the asymmetries (square roots of the intensities).

    Returns
    -------
    model_exp : numpy.ndarray, shape (n_hkl,)
    dder_model_exp : dict
        Derivatives over ``iint_plus`` and ``iint_minus``.
    """
    flag_pol = "flip_ratio_es" in dict_diffrn.keys()
    if flag_pol:
        if flag_asymmetry:
            model_exp, dder_model_exp = calc_asymmetry_by_iint(
                iint_plus,
                iint_minus,
                c_lambda2=None,
                iint_2hkl=None,
                flag_iint_plus=True,
                flag_iint_minus=True,
                flag_c_lambda2=False,
                flag_iint_2hkl=False,
            )
        else:
            model_exp, dder_model_exp = calc_flip_ratio_by_iint(
                iint_plus,
                iint_minus,
                c_lambda2=None,
                iint_2hkl=None,
                flag_iint_plus=True,
                flag_iint_minus=True,
                flag_c_lambda2=False,
                flag_iint_2hkl=False,
            )
    else:
        if flag_asymmetry:
            model_exp = numpy.sqrt(
                (iint_plus + iint_minus) * dict_diffrn["phase_scale"]
            )
            dder_model_exp = {
                "iint_plus": 0.5
                * dict_diffrn["phase_scale"]
                / model_exp,
                "iint_minus": 0.5
                * dict_diffrn["phase_scale"]
                / model_exp,
            }
        else:
            model_exp = (iint_plus + iint_minus) * dict_diffrn[
                "phase_scale"
            ]
            dder_model_exp = {
                "iint_plus": numpy.ones_like(iint_plus)
                * dict_diffrn["phase_scale"],
                "iint_minus": numpy.ones_like(iint_minus)
                * dict_diffrn["phase_scale"],
            }
    return model_exp, dder_model_exp


def calc_preliminary_information_by_dictionary(  # noqa: C901, PLR0912, PLR0915
    dict_crystal, dict_mem_parameters, l_dict_diffrn, dict_in_out
):
    dict_in_out_keys = dict_in_out.keys()

    n_abc = dict_mem_parameters["points_abc"]
    logger.info(f"Unit cell is devided on points {n_abc[0]:} x {n_abc[1]:} x {n_abc[2]:}.")
    channel_col = dict_mem_parameters["channel_col"]
    channel_ani = dict_mem_parameters["channel_ani"]
    channel_nucl = dict_mem_parameters["channel_nucl"]

    if channel_ani or channel_nucl:
        flag_uniform_prior_density = dict_mem_parameters[
            "flag_uniform_prior_density"
        ]

    flag_asymmetry = dict_mem_parameters["flag_asymmetry"]

    # **Input information about crystal**
    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    volume_unit_cell = calc_volume_uc_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False
    )[0]
    dict_in_out["volume_unit_cell"] = volume_unit_cell

    if "full_symm_elems" in dict_crystal.keys():
        full_symm_elems = dict_crystal["full_symm_elems"]
        full_symm_theta = None
    elif "full_mcif_elems" in dict_crystal.keys():
        full_mcif_elems = dict_crystal["full_mcif_elems"]
        full_symm_elems = full_mcif_elems[:-1, :]
        full_symm_theta = full_mcif_elems[-1, :]

    atom_label = dict_crystal["atom_label"]
    atom_fract_xyz = dict_crystal["atom_fract_xyz"]
    atom_multiplicity = dict_crystal["atom_multiplicity"]
    flag_moment_ordered = False
    flag_moment_k = False
    if channel_ani:

        if "atom_para_label" in dict_crystal.keys():
            atom_para_label = dict_crystal["atom_para_label"]
            atom_para_susceptibility = dict_crystal["atom_para_susceptibility"]
            atom_para_sc_chi = dict_crystal["atom_para_sc_chi"]
            mag_atom_label = atom_para_label
        elif "atom_fourier_index" in dict_crystal.keys():
            # moments modulated by the propagation vectors (k != 0)
            flag_moment_k = True
            mag_atom_label = numpy.array(
                list(dict.fromkeys(dict_crystal["atom_fourier_label"])), dtype=str)
        else:
            atom_ordered_label = dict_crystal["atom_ordered_label"]
            atom_ordered_m = dict_crystal["atom_ordered_moment_crystalaxis_dn"]
            atom_ordered_sc_m = dict_crystal["atom_ordered_sc_m"]
            flag_moment_ordered = True
            mag_atom_label = atom_ordered_label
        mag_atom_fract_xyz = numpy.stack(
            [
                atom_fract_xyz[:, atom_label == label][:, 0]
                for label in mag_atom_label
            ],
            axis=1,
        )
        mag_atom_multiplicity = numpy.stack(
            [
                atom_multiplicity[atom_label == label][0]
                for label in mag_atom_label
            ],
            axis=0,
        )
        dict_in_out["mag_atom_multiplicity"] = mag_atom_multiplicity

    # **Index in asymmetric unit cell**
    logger.info("Calculation of asymmetric unit cell...")
    index_auc, point_multiplicity = calc_asymmetric_unit_cell_indexes(
        n_abc, full_symm_elems
    )
    dict_in_out["point_multiplicity"] = point_multiplicity
    symm_elem_auc = calc_symm_elem_points_by_index_points(index_auc, n_abc)
    logger.info(f"Number of points in asymmetric unit cell is {index_auc.shape[1]:}.")
    dict_in_out["index_auc"] = index_auc
    dict_in_out["symm_elem_auc"] = symm_elem_auc

    # **Basin devision**
    # This part should be modified: flag_col and flag_ani is not needed
    if channel_ani:
        # point_atom_distance is [Npoint, Nmag_atom, ]
        # point_atom_symm_elems is [14, Npoint, Nmag_atom, ]
        if flag_moment_ordered:
            point_atom_distance_auc, point_atom_symm_elems_auc = form_basins_2(
                symm_elem_auc,
                full_mcif_elems,
                unit_cell_parameters,
                mag_atom_fract_xyz,
            )
        else:
            point_atom_distance_auc, point_atom_symm_elems_auc = form_basins_2(
                symm_elem_auc,
                full_symm_elems,
                unit_cell_parameters,
                mag_atom_fract_xyz,
            )
        dict_in_out["point_atom_symm_elems_auc"] = point_atom_symm_elems_auc
    if channel_nucl:
        if flag_moment_ordered:
            point_atom_nucl_distance_auc, point_atom_nucl_symm_elems_auc = (
                form_basins_2(
                    symm_elem_auc,
                    full_mcif_elems,
                    unit_cell_parameters,
                    atom_fract_xyz,
                )
            )
        else:
            point_atom_nucl_distance_auc, point_atom_nucl_symm_elems_auc = (
                form_basins_2(
                    symm_elem_auc,
                    full_symm_elems,
                    unit_cell_parameters,
                    atom_fract_xyz,
                )
            )
        dict_in_out["point_atom_nucl_symm_elems_auc"] = (
            point_atom_nucl_symm_elems_auc
        )

    logger.info(f"channel_col: {channel_col:}")
    logger.info(f"channel_ani: {channel_ani:}\n")
    logger.info(f"channel_nucl: {channel_nucl:}\n")

    # **Susceptibility tensor $(3\times 3)$ for each point in magnetic basin**
    if channel_ani:
        # does not depend from magnetic atom. Thus, common for all magnetic atoms
        if flag_moment_k:
            logger.info("Amplitudes of the modulated moments on the grid...")
            dict_in_out["grid_auc_index"] = calc_full_grid_auc_index(
                index_auc, n_abc, full_symm_elems)
            dict_in_out["amplitude_channel_ani_k"] = form_grid_amplitudes_k(
                dict_crystal, mag_atom_label, n_abc)
        elif flag_moment_ordered:
            logger.info("Calculation of restriction on moments...")
            # atom_symm_elems_auc_m is given for all magnetic atoms [14, Npoint, Nmag_atom]
            # atom_label_auc_ani is not needed
            # atom_ordered_label is [Nmag_atom,]
            # atom_ordered_m is [3, Nmag_atom]
            # atom_ordered_sc_m is [9, Nmag_atom]
            # symm_elem_auc_ani is common for all magnetic atoms as it just position
            # point_ordered is [3, Npoint, Nmag_atom] in dn
            point_ordered = calc_point_ordered(
                unit_cell_parameters,
                point_atom_symm_elems_auc,
                atom_ordered_m,
                atom_ordered_sc_m,
                full_mcif_elems,
                symm_elem_auc,
            )
            dict_in_out["moment_channel_ani"] = point_ordered
        else:
            logger.info("Calculation of restriction on susceptibility...")
            # point_susceptibility is [3, Npoint, Nmag_atom]
            # atom_para_sc_chi is [9, 9, Natom]
            point_susceptibility = calc_point_susceptibility(
                unit_cell_parameters,
                point_atom_symm_elems_auc,
                atom_para_susceptibility,
                atom_para_sc_chi,
                full_symm_elems,
                symm_elem_auc,
            )
            dict_in_out["susceptibility_channel_ani"] = point_susceptibility

    # **Prior density**
    number_unit_cell = numpy.prod(n_abc)
    dict_in_out["number_unit_cell"] = number_unit_cell
    logger.info("\nCalculation of prior density...")
    flag_multipole = all(
        [
            hh in dict_crystal.keys()
            for hh in ["atom_rho_multipole_label", "atom_local_axes_label"]
        ]
    )
    if flag_multipole and channel_ani:
        atom_rho_multipole_label, multipole_density_prior = calc_multipole_prior_density(
            dict_crystal, point_atom_symm_elems_auc, symm_elem_auc, unit_cell_parameters)
    else:
        atom_rho_multipole_label, multipole_density_prior = [], None

    if channel_ani:
        density_ani_prior_uniform = get_uniform_density_ani_2(
            point_multiplicity,
            mag_atom_multiplicity,
            volume_unit_cell,
            number_unit_cell,
        )
        if flag_uniform_prior_density:
            density_ani_prior = density_ani_prior_uniform
            logger.info("Prior density in channel ani is uniform.")
        else:
            density_ani_prior = calc_core_prior_density_ani(
                dict_crystal, mag_atom_label, point_atom_distance_auc, density_ani_prior_uniform,
                atom_rho_multipole_label, multipole_density_prior)
            density_ani_prior = renormailize_density_ani_2(
                density_ani_prior,
                point_multiplicity,
                mag_atom_multiplicity,
                volume_unit_cell,
                number_unit_cell,
            )
            logger.info("Prior density in channel ani is core.")
        dict_in_out["density_prior_channel_ani"] = density_ani_prior

    if channel_nucl:
        dict_in_out["density_prior_channel_nucl"] = calc_prior_density_nucl(
            point_atom_nucl_distance_auc, flag_uniform_prior_density, point_multiplicity,
            atom_multiplicity, volume_unit_cell, number_unit_cell)

    if channel_col:
        density_col_prior = get_uniform_density_col(
            point_multiplicity, volume_unit_cell, number_unit_cell
        )
        logger.info("Prior density in channel iso is uniform.")
        dict_in_out["density_prior_channel_col"] = density_col_prior

    # **Input information about experiments**
    flag_use_precalculated_data = False
    l_exp_value_sigma, l_included = [], []
    logger.info(f"Number of experiments is {len(l_dict_diffrn):}.")
    for dict_diffrn in l_dict_diffrn:
        if "dict_in_out_" + dict_diffrn["type_name"] in dict_in_out_keys:
            diffrn_dict_in_out = dict_in_out[
                "dict_in_out_" + dict_diffrn["type_name"]
            ]
        else:
            diffrn_dict_in_out = {}
            dict_in_out["dict_in_out_" + dict_diffrn["type_name"]] = (
                diffrn_dict_in_out
            )

        index_hkl_measured = dict_diffrn["index_hkl"]
        twin_fraction, index_hkl = take_twin_domains(dict_diffrn)
        diffrn_dict_in_out["twin_fraction"] = twin_fraction
        if twin_fraction.size > 1:
            logger.info(f"Twin (or magnetic) domains: {twin_fraction.size:}, fractions "
                        f"{', '.join(f'{value:.3f}' for value in twin_fraction):}.")


        h_ccs = dict_diffrn["magnetic_field"]
        eh_ccs = dict_diffrn["matrix_u"][6:]
        # A twin domain is the crystal transformed by the magnetic twin
        # operation (T, theta), as in RhoChi (rhochi_diffrn.py): the field and
        # the polarization axis are taken in the Cartesian system of every
        # domain, ordered moments of a domain are theta m.
        n_domain = twin_fraction.size
        flag_field_domains = n_domain > 1
        n_hkl_measured = index_hkl_measured.shape[1]
        if flag_field_domains:
            d_domain = form_domains_by_dictionary(dict_diffrn)
            h_ccs = calc_axial_vector_by_twin_domains(
                h_ccs, d_domain["matrices"][:, 1:], unit_cell_parameters, n_hkl_measured)
            eh_ccs = calc_axial_vector_by_twin_domains(
                eh_ccs, d_domain["matrices"][:, 1:], unit_cell_parameters, n_hkl_measured)
        diffrn_dict_in_out["axis_z"] = eh_ccs
        logger.info(f"Preliminary calculation for experiment {dict_diffrn['name']:}...")

        diffrn_dict_in_out["index_hkl"] = index_hkl
        # absorption: the transmission factors of the reflections multiply
        # both intensities; they cancel in the flip ratios
        res_transmission = calc_transmission_by_dictionary(
            dict_diffrn, index_hkl_measured, unit_cell_parameters,
            dict_diffrn.get("wavelength_hkl", dict_diffrn["wavelength"]), dict_crystal=dict_crystal)
        if res_transmission is not None:
            diffrn_dict_in_out["transmission"] = res_transmission[0]
            logger.info(
                "Absorption correction: transmission from "
                f"{res_transmission[0].min():.4f} to {res_transmission[0].max():.4f}.")
        diffrn_dict_in_out_keys = diffrn_dict_in_out.keys()
        if channel_col:
            if "dict_in_out_col" in diffrn_dict_in_out_keys:
                dict_in_out_col = diffrn_dict_in_out["dict_in_out_col"]
            else:
                dict_in_out_col = {}
                diffrn_dict_in_out["dict_in_out_col"] = dict_in_out_col

            mem_col = calc_mem_col(
                index_hkl,
                unit_cell_parameters,
                eh_ccs,
                full_symm_elems,
                symm_elem_auc,
                volume_unit_cell,
                number_unit_cell,
                full_symm_theta=full_symm_theta,
                point_multiplicity=point_multiplicity,
                dict_in_out=dict_in_out_col,
                flag_use_precalculated_data=flag_use_precalculated_data,
            )

            diffrn_dict_in_out["mem_col"] = mem_col

        if channel_ani:
            if "dict_in_out_chi" in diffrn_dict_in_out_keys:
                dict_in_out_chi = diffrn_dict_in_out["dict_in_out_chi"]
            else:
                dict_in_out_chi = {}
                diffrn_dict_in_out["dict_in_out_chi"] = dict_in_out_chi
            if flag_moment_k:
                mem_ani = calc_mem_m_k(
                    index_hkl, unit_cell_parameters, n_abc,
                    dict_in_out["grid_auc_index"],
                    dict_in_out["amplitude_channel_ani_k"],
                    volume_unit_cell, index_auc.shape[1])
            elif flag_moment_ordered:
                point_ordered = dict_in_out["moment_channel_ani"]
                mem_ani = calc_mem_m(
                    index_hkl,
                    unit_cell_parameters,
                    full_mcif_elems,
                    symm_elem_auc,
                    point_ordered,
                    volume_unit_cell,
                    number_unit_cell,
                    point_multiplicity=point_multiplicity,
                    dict_in_out=dict_in_out_chi,
                    flag_use_precalculated_data=flag_use_precalculated_data,
                )
            else:
                point_susceptibility = dict_in_out[
                    "susceptibility_channel_ani"
                ]
                if flag_field_domains:
                    # the induced moments depend on the field of the domain
                    l_mem_ani_domain = []
                    for i_domain in range(n_domain):
                        slice_hkl = slice(i_domain * n_hkl_measured, (i_domain + 1) * n_hkl_measured)
                        l_mem_ani_domain.append(calc_mem_chi(
                            index_hkl[:, slice_hkl],
                            unit_cell_parameters,
                            h_ccs[:, slice_hkl.start],
                            full_symm_elems,
                            symm_elem_auc,
                            point_susceptibility,
                            volume_unit_cell,
                            number_unit_cell,
                            point_multiplicity=point_multiplicity,
                            dict_in_out=dict_in_out_chi.setdefault(f"domain_{i_domain:}", {}),
                            flag_use_precalculated_data=flag_use_precalculated_data,
                        ))
                    mem_ani = numpy.concatenate(l_mem_ani_domain, axis=1)
                else:
                    mem_ani = calc_mem_chi(
                        index_hkl,
                        unit_cell_parameters,
                        h_ccs,
                        full_symm_elems,
                        symm_elem_auc,
                        point_susceptibility,
                        volume_unit_cell,
                        number_unit_cell,
                        point_multiplicity=point_multiplicity,
                        dict_in_out=dict_in_out_chi,
                        flag_use_precalculated_data=flag_use_precalculated_data,
                    )
            if flag_field_domains and (flag_moment_k or flag_moment_ordered):
                twin_time_reversal = d_domain["time_reversal"]
                mem_ani = mem_ani * numpy.repeat(twin_time_reversal, n_hkl_measured)[
                    numpy.newaxis, :, numpy.newaxis, numpy.newaxis]
            # mem_ani is [3, Nhkl, Npoint, Natom]
            diffrn_dict_in_out["mem_ani"] = mem_ani

        if channel_nucl:
            if "dict_in_out_nucl" in diffrn_dict_in_out_keys:
                dict_in_out_nucl = diffrn_dict_in_out["dict_in_out_nucl"]
            else:
                dict_in_out_nucl = {}
                diffrn_dict_in_out["dict_in_out_nucl"] = dict_in_out_nucl
            atom_scat_length_neutron = dict_crystal["atom_scat_length_neutron"]
            mem_nucl = calc_mem_nucl(
                index_hkl,
                unit_cell_parameters,
                full_symm_elems,
                symm_elem_auc,
                volume_unit_cell,
                number_unit_cell,
                atom_scat_length_neutron,
                point_multiplicity=point_multiplicity,
                dict_in_out=dict_in_out_nucl,
                flag_use_precalculated_data=flag_use_precalculated_data,
            )

            diffrn_dict_in_out["mem_nucl"] = mem_nucl

        f_nucl, dder = calc_f_nucl_by_dictionary(
            dict_crystal,
            diffrn_dict_in_out,
            flag_use_precalculated_data=flag_use_precalculated_data,
        )
        # satellites (fractional H) have no nuclear part
        flag_integer_hkl = numpy.all(
            numpy.abs(index_hkl - numpy.round(index_hkl)) < 1e-4, axis=0)
        f_nucl = f_nucl * flag_integer_hkl
        diffrn_dict_in_out["f_nucl"] = f_nucl

        l_included.append(take_included_reflections(dict_diffrn))
        l_exp_value_sigma.append(take_measured_value_sigma(dict_diffrn, flag_asymmetry))
    exp_value_sigma, flag_included = form_exp_value_sigma(l_exp_value_sigma, l_included)
    dict_in_out["exp_value_sigma"] = exp_value_sigma
    dict_in_out["flag_included"] = flag_included

    logger.info(f"Total number of reflections is {int(flag_included.sum()): }"
                f" ({int(flag_included.size - flag_included.sum()):} excluded).")
    if flag_asymmetry:
        logger.info("Density reconstruction is based on asymmetry parameters.")
    else:
        logger.info("Density reconstruction is based on flip ratios.")

    return


def mempy_reconstruction_by_dictionary(  # noqa: C901, PLR0912, PLR0915
    dict_crystal,
    dict_mem_parameters,
    l_dict_diffrn,
    dict_in_out,
    parameter_lambda: float = 1.0e-5,
    iteration_max: int = 1000,
    parameter_lambda_min: float = 1.0e-9,
    delta_density: float = 1.0e-5,
):
    # **Input information about mem parameters**

    logger.info("*******************************************")
    logger.info("MEM reconstruction by CrysPy (module MEMPy)")
    logger.info("*******************************************\n")

    logger.info("MEM iteration parameters")
    logger.info("------------------------")
    logger.info(f" starting lambda parameter:     {parameter_lambda*1e6:.3f}*10^-6")
    logger.info(f" maximal number of iterations:  {iteration_max:}")
    logger.info(f" minimal lambda parameter:      {parameter_lambda_min*1e6:}*10^-6")
    logger.info(f" delta_density:                 {delta_density*1e5:}*10^-5\n")

    logger.info("Density reconstruction")
    logger.info("----------------------")
    flag_multipole = all(
        [
            hh in dict_crystal.keys()
            for hh in ["atom_rho_multipole_label", "atom_local_axes_label"]
        ]
    )
    calc_preliminary_information_by_dictionary(
        dict_crystal, dict_mem_parameters, l_dict_diffrn, dict_in_out
    )

    atom_multiplicity = dict_crystal["atom_multiplicity"]
    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    volume_unit_cell = dict_in_out["volume_unit_cell"]

    flag_asymmetry = dict_mem_parameters["flag_asymmetry"]

    # **Preaparation to MEM itertion procedure**
    channel_col = dict_mem_parameters["channel_col"]
    channel_ani = dict_mem_parameters["channel_ani"]
    channel_nucl = dict_mem_parameters["channel_nucl"]
    if channel_col:
        density_col_prior = dict_in_out["density_prior_channel_col"]
        density_col = numpy.copy(density_col_prior)
        density_col_next = numpy.copy(density_col_prior)
        density_col_previous = numpy.copy(density_col_prior)
    if channel_ani:
        density_ani_prior = dict_in_out["density_prior_channel_ani"]
        density_ani = numpy.copy(density_ani_prior)
        density_ani_next = numpy.copy(density_ani_prior)
        density_ani_previous = numpy.copy(density_ani_prior)
    if channel_nucl:
        density_nucl_prior = dict_in_out["density_prior_channel_nucl"]
        density_nucl = numpy.copy(density_nucl_prior)
        density_nucl_next = numpy.copy(density_nucl_prior)
        density_nucl_previous = numpy.copy(density_nucl_prior)

    if channel_col:
        magnetization_plus = dict_mem_parameters["magnetization_plus"]
        magnetization_minus = dict_mem_parameters["magnetization_minus"]
        dict_in_out["magnetization_plus"] = magnetization_plus
        dict_in_out["magnetization_minus"] = magnetization_minus

    index_auc = dict_in_out["index_auc"]
    point_multiplicity = dict_in_out["point_multiplicity"]
    number_unit_cell = dict_in_out["number_unit_cell"]

    if "mag_atom_multiplicity" in dict_in_out.keys():
        mag_atom_multiplicity = dict_in_out["mag_atom_multiplicity"]

    if channel_col:
        logger.info(f"Magnetization of unit cell: {magnetization_plus+magnetization_minus:.3f}  mu_B")
        logger.info(
            f"(positive channel {magnetization_plus:.3f} mu_B, negative channel {magnetization_minus:.3f}  mu_B)"
        )
        logger.info(f"\nNumber of density points for channel_col is {index_auc.shape[1]}.")

    # **MEM iteration**
    logger.info("\nMEM iteration procedure")
    logger.info("-----------------------")
    gof_desired = dict_mem_parameters["gof_desired"]
    logger.info(f"Desired GoF is {gof_desired:.2f}.")
    c_desired = gof_desired
    exp_value_sigma = dict_in_out["exp_value_sigma"]
    flag_included = dict_in_out["flag_included"]
    n_included = max(int(flag_included.sum()), 1)

    c_previous = numpy.inf
    if channel_col:
        der_c_den_col_previous = numpy.zeros_like(density_col_prior)
    if channel_ani:
        der_c_den_ani_previous = numpy.zeros_like(density_ani_prior)
    if channel_nucl:
        der_c_den_nucl_previous = numpy.zeros_like(density_nucl_prior)
    iteration = 0
    flag_next = True
    while flag_next:
        iteration += 1

        if channel_col:
            density_col = numpy.copy(density_col_next)
        if channel_ani:
            density_ani = numpy.copy(density_ani_next)
        if channel_nucl:
            density_nucl = numpy.copy(density_nucl_next)
        l_model_value = []
        l_der_model_den_pm, l_der_model_den_ani, l_der_model_den_nucl = (
            [],
            [],
            [],
        )
        for dict_diffrn in l_dict_diffrn:
            diffrn_dict_in_out = dict_in_out[
                "dict_in_out_" + dict_diffrn["type_name"]
            ]
            index_hkl = diffrn_dict_in_out["index_hkl"]
            twin_fraction = diffrn_dict_in_out["twin_fraction"]
            flag_twin = twin_fraction.size > 1

            f_m_perp = numpy.zeros(index_hkl.shape, dtype=complex)
            if channel_col:
                # mem_col_exp is [3, Nhkl, Npoints]
                mem_col_exp = diffrn_dict_in_out["mem_col"]
                f_m_perp += mem_col_exp @ (
                    magnetization_plus * density_col[0]
                    + magnetization_minus * density_col[1])

            if channel_ani:
                # mem_ani_exp is [3, Nhkl, Npoints, Natom]
                mem_ani_exp = diffrn_dict_in_out["mem_ani"]
                f_m_perp += numpy.tensordot(mem_ani_exp, density_ani, axes=([2, 3], [0, 1]))

            if channel_nucl:
                mem_nucl_exp = diffrn_dict_in_out["mem_nucl"]
                # Nuclear density is equal for all hkl
                f_nucl = (
                    numpy.expand_dims(density_nucl, axis=0) * mem_nucl_exp
                ).sum(axis=(1, 2))
            else:
                f_nucl = diffrn_dict_in_out["f_nucl"]

            flag_pol = "flip_ratio_es" in dict_diffrn.keys()
            if flag_pol:
                beam_polarization = dict_diffrn["beam_polarization"]
                flipper_efficiency = dict_diffrn["flipper_efficiency"]
            else:
                beam_polarization = 1.0
                flipper_efficiency = 1.0

            matrix_u = dict_diffrn["matrix_u"]

            wavelength = dict_diffrn["wavelength"]
            sthovl = calc_sthovl_by_unit_cell_parameters(
                index_hkl,
                unit_cell_parameters,
                flag_unit_cell_parameters=False,
            )[0]
            cos_2theta = numpy.cos(calc_ttheta_by_sthovl(sthovl, wavelength))

            func_extinction = form_mem_extinction(
                dict_diffrn, index_hkl, cos_2theta, wavelength, volume_unit_cell)

            # per reflection for twin domains (calc_preliminary_information_by_dictionary)
            axis_z = diffrn_dict_in_out.get("axis_z", matrix_u[6:9])
            iint_plus, iint_minus, dder_plus, dder_minus = calc_iint(
                beam_polarization,
                flipper_efficiency,
                f_nucl,
                f_m_perp,
                axis_z,
                func_extinction=func_extinction,
                flag_beam_polarization=False,
                flag_flipper_efficiency=False,
                flag_f_nucl=channel_nucl,
                flag_f_m_perp=channel_col or channel_ani,
                dict_in_out=dict_in_out,
            )
            if flag_twin:
                # the measured intensity is the sum over the domains
                iint_plus = sum_twin_domains(iint_plus, twin_fraction)
                iint_minus = sum_twin_domains(iint_minus, twin_fraction)
            transmission = diffrn_dict_in_out.get("transmission")
            if transmission is not None:
                iint_plus = iint_plus * transmission
                iint_minus = iint_minus * transmission
            if flag_pol:
                diffrn_dict_in_out["flip_ratio"] = iint_plus / iint_minus
            else:
                diffrn_dict_in_out["intensity"] = (
                    iint_plus + iint_minus
                ) * dict_diffrn["phase_scale"]

            if channel_col or channel_ani:
                der_int_plus_fm_perp_real = dder_plus["f_m_perp_real"]
                der_int_plus_fm_perp_imag = dder_plus["f_m_perp_imag"]
                der_int_minus_fm_perp_real = dder_minus["f_m_perp_real"]
                der_int_minus_fm_perp_imag = dder_minus["f_m_perp_imag"]

            model_exp, dder_model_exp = calc_mem_model_value_by_iint(
                dict_diffrn, iint_plus, iint_minus, flag_asymmetry)

            l_model_value.append(model_exp)
            der_model_int_plus = numpy.expand_dims(
                dder_model_exp["iint_plus"], axis=0
            )
            der_model_int_minus = numpy.expand_dims(
                dder_model_exp["iint_minus"], axis=0
            )
            if transmission is not None:
                # derivatives over the intensities without absorption
                der_model_int_plus = der_model_int_plus * transmission
                der_model_int_minus = der_model_int_minus * transmission
            if flag_twin:
                # d model / d iint of a domain = fraction * d model / d iint
                weight_domains = numpy.repeat(twin_fraction, der_model_int_plus.shape[1])
                der_model_int_plus = numpy.tile(der_model_int_plus, twin_fraction.size) * weight_domains
                der_model_int_minus = numpy.tile(der_model_int_minus, twin_fraction.size) * weight_domains

            if channel_col or channel_ani:
                # d model/d f_m_perp as one complex number per component:
                # Re(mem*conj_der) = Re(mem)*d/d Re(f_m_perp) + Im(mem)*d/d Im(f_m_perp)
                conj_der_model_fm_perp = (
                    der_model_int_plus * der_int_plus_fm_perp_real
                    + der_model_int_minus * der_int_minus_fm_perp_real
                    - 1j * (der_model_int_plus * der_int_plus_fm_perp_imag
                            + der_model_int_minus * der_int_minus_fm_perp_imag))

            if channel_col:
                # der_model_den_pm_exp is [Nhkl, Npoints]
                der_model_den_pm_exp = numpy.einsum(
                    "ihp,ih->hp", mem_col_exp, conj_der_model_fm_perp).real
                if flag_twin:
                    der_model_den_pm_exp = sum_twin_domains(der_model_den_pm_exp, numpy.ones_like(twin_fraction))
                l_der_model_den_pm.append(der_model_den_pm_exp)

            if channel_ani:
                # der_model_den_ani_exp is [Nhkl, Npoints, Natom]
                der_model_den_ani_exp = numpy.einsum(
                    "ihpa,ih->hpa", mem_ani_exp, conj_der_model_fm_perp).real
                if flag_twin:
                    der_model_den_ani_exp = sum_twin_domains(der_model_den_ani_exp, numpy.ones_like(twin_fraction))
                l_der_model_den_ani.append(der_model_den_ani_exp)

            if channel_nucl:
                der_int_plus_f_nucl_real = dder_plus["f_nucl_real"]
                der_int_plus_f_nucl_imag = dder_plus["f_nucl_imag"]
                der_int_minus_f_nucl_real = dder_minus["f_nucl_real"]
                der_int_minus_f_nucl_imag = dder_minus["f_nucl_imag"]

                der_model_den_nucl = (
                    mem_nucl_exp.real
                    * numpy.expand_dims(
                        der_model_int_plus[0, :] * der_int_plus_f_nucl_real
                        + der_model_int_minus[0, :]
                        * der_int_minus_f_nucl_real,
                        axis=(1, 2),
                    )
                    +
                    # ).sum(axis=0) + (
                    mem_nucl_exp.imag
                    * numpy.expand_dims(
                        der_model_int_plus[0, :] * der_int_plus_f_nucl_imag
                        + der_model_int_minus[0, :]
                        * der_int_minus_f_nucl_imag,
                        axis=(1, 2),
                    )
                )  # .sum(axis=0)
                if flag_twin:
                    der_model_den_nucl = sum_twin_domains(der_model_den_nucl, numpy.ones_like(twin_fraction))
                l_der_model_den_nucl.append(der_model_den_nucl)

        model_value = numpy.concatenate(l_model_value, axis=0)

        diff_value = (exp_value_sigma[0] - model_value) / exp_value_sigma[1] * flag_included
        c = numpy.square(diff_value).sum(axis=0) / n_included

        if channel_col:
            der_model_den_pm = numpy.concatenate(l_der_model_den_pm, axis=0)
            der_c_den_pm = (
                (-2.0) / n_included
                * ((diff_value / exp_value_sigma[1]) @ der_model_den_pm)
            )

            der_c_den_col = numpy.stack(
                [
                    magnetization_plus * der_c_den_pm,
                    magnetization_minus * der_c_den_pm,
                ],
                axis=0,
            )

        if channel_ani:
            # der_model_den_ani is [Nhkl, Npoint, Natom]
            der_model_den_ani = numpy.concatenate(l_der_model_den_ani, axis=0)
            # der_c_den_ani is [Npoint, Natom]
            der_c_den_ani = (
                (-2.0) / n_included
                * numpy.tensordot(diff_value / exp_value_sigma[1], der_model_den_ani, axes=(0, 0))
            )

        if channel_nucl:
            der_model_den_nucl = numpy.concatenate(
                l_der_model_den_nucl, axis=0
            )
            der_c_den_nucl = (
                (-2.0)
                / n_included
                * (
                    numpy.expand_dims(
                        (diff_value / exp_value_sigma[1]), axis=(1, 2)
                    )
                    * der_model_den_nucl
                ).sum(axis=0)
            )

        if iteration >= iteration_max:
            flag_next = False
            logger.info(f"Maximal number of iteration is reached ({iteration:}).")

        if c > c_previous:
            parameter_lambda = 0.5 * parameter_lambda
            c = c_previous
            if channel_col:
                density_col = numpy.copy(density_col_previous)
                der_c_den_col = der_c_den_col_previous
            if channel_ani:
                density_ani = numpy.copy(density_ani_previous)
                der_c_den_ani = der_c_den_ani_previous
            if channel_nucl:
                density_nucl = numpy.copy(density_nucl_previous)
                der_c_den_nucl = der_c_den_nucl_previous
        else:
            c_previous = c
            parameter_lambda = 1.03 * parameter_lambda
            if channel_col:
                density_col_previous = numpy.copy(density_col)
                der_c_den_col_previous = der_c_den_col
            if channel_ani:
                density_ani_previous = numpy.copy(density_ani)
                der_c_den_ani_previous = der_c_den_ani
            if channel_nucl:
                density_nucl_previous = numpy.copy(density_nucl)
                der_c_den_nucl_previous = der_c_den_nucl

            logger.info(
                f"Iteration {iteration:5}, lambda {parameter_lambda * 1e6:.3f}*10^-6, chi_sq: {c:.2f}", extra=PROGRESS
            )

        if channel_col and flag_next:
            coeff = (
                parameter_lambda
                * number_unit_cell
                / (c_desired * volume_unit_cell)
            ) / point_multiplicity
            hh = (density_col + delta_density) * calc_mem_step_factor(-coeff * der_c_den_col) - delta_density
            hh = numpy.where(hh > 0, hh, 0)
            density_col_next = renormailize_density_col(
                hh, point_multiplicity, volume_unit_cell, number_unit_cell
            )

        if channel_ani and flag_next:
            coeff = (
                (
                    parameter_lambda
                    * number_unit_cell
                    / (c_desired * volume_unit_cell)
                )
                * numpy.expand_dims(mag_atom_multiplicity, axis=0)
                / numpy.expand_dims(point_multiplicity, axis=1)
            )
            hh = (density_ani + delta_density) * calc_mem_step_factor(-coeff * der_c_den_ani) - delta_density
            if not flag_multipole:
                hh = numpy.where(hh > 0, hh, 0)

            density_ani_next = renormailize_density_ani_2(
                hh,
                point_multiplicity,
                mag_atom_multiplicity,
                volume_unit_cell,
                number_unit_cell,
            )

        if channel_nucl and flag_next:
            coeff = (
                (
                    parameter_lambda
                    * number_unit_cell
                    / (c_desired * volume_unit_cell)
                )
                * numpy.expand_dims(atom_multiplicity, axis=0)
                / numpy.expand_dims(point_multiplicity, axis=1)
            )
            hh = (density_nucl + delta_density) * calc_mem_step_factor(-coeff * der_c_den_nucl) - delta_density
            hh = numpy.where(hh > 0, hh, 0)
            density_nucl_next = renormailize_density_ani_2(
                hh,
                point_multiplicity,
                atom_multiplicity,
                volume_unit_cell,
                number_unit_cell,
            )

        if parameter_lambda < parameter_lambda_min:
            flag_next = False
            logger.info(
                f"Minimal value of parameter lambda {parameter_lambda * 1e6:.3f}*10^-6 is reached at iteration "
                f"{iteration:}."
            )
        if c <= c_desired:
            flag_next = False
            logger.info(f"Desired value is reached at iteration {iteration:}.")

    c_best = c_previous
    logger.info(f"Chi_sq best is {c_best:.2f}")
    if channel_col:
        density_col_best = numpy.copy(density_col_previous)
        dict_in_out["density_channel_col"] = density_col_best
    if channel_ani:
        density_ani_best = numpy.copy(density_ani_previous)
        dict_in_out["density_channel_ani"] = density_ani_best
    if channel_nucl:
        density_nucl_best = numpy.copy(density_nucl_previous)
        dict_in_out["density_channel_nucl"] = density_nucl_best

    # **Save to .den file**
    save_density_to_den_file(
        dict_in_out, dict_mem_parameters, dict_crystal, l_dict_diffrn
    )
    res = {"chi_sq": c_best, "iteration": iteration + 1}
    return res


def mempy_parameters_refinement(  # noqa: PLR0915
    dict_channel_ani,
    dict_crystal,
    dict_mem_parameters,
    l_dict_diffrn,
    dict_in_out,
):
    logger.info("****************************************")
    logger.info("Parameters refinement (module MEMPy)")
    logger.info("****************************************")

    number_points = numpy.prod(dict_mem_parameters["points_abc"])

    flag_asymmetry = dict_mem_parameters["flag_asymmetry"]
    channel_col = dict_mem_parameters["channel_col"]
    channel_ani = dict_mem_parameters["channel_ani"]
    logger.info(f"Channel plus/minus is {channel_col:}")
    warnings.warn("Channel plus/minus is not taken into account in the susceptibility refinement.", stacklevel=2)
    logger.info(f"Channel chi is {channel_ani:}")

    logger.info(f"Flag asymmetry is {flag_asymmetry:}")

    symm_elem_channel_ani = dict_channel_ani["symm_elem_channel_ani"]
    density_channel_ani = dict_channel_ani["density_channel_ani"]
    point_multiplicity_channel_ani = dict_channel_ani[
        "point_multiplicity_channel_ani"
    ]

    unit_cell_parameters = dict_crystal["unit_cell_parameters"]
    full_symm_elems = dict_crystal["full_symm_elems"]
    atom_fract_xyz = dict_crystal["atom_fract_xyz"]
    atom_para_sc_chi = dict_crystal["atom_para_sc_chi"]
    atom_para_index = dict_crystal["atom_para_index"]
    atom_para_label = dict_crystal["atom_para_label"]
    atom_para_susceptibility = dict_crystal["atom_para_susceptibility"]
    flags_atom_para_susceptibility = dict_crystal[
        "flags_atom_para_susceptibility"
    ]
    logger.info(f"Number of refined parameters is {flags_atom_para_susceptibility.sum():}.")
    if flags_atom_para_susceptibility.sum() == 0:
        logger.warning("There is no refined susceptibility parameters.")
        return

    atom_para_fract_xyz = atom_fract_xyz[:, atom_para_index]


    logger.info("Preliminary calculations of chi atoms ...")

    l_exp_value_sigma, l_included = [], []
    for dict_diffrn in l_dict_diffrn:
        flag_use_precalculated_data = False
        l_included.append(take_included_reflections(dict_diffrn))
        index_hkl = dict_diffrn["index_hkl"]
        diffrn_dict_in_out = {"index_hkl": index_hkl}

        chi_atoms = calc_chi_atoms(
            unit_cell_parameters,
            number_points,
            full_symm_elems,
            index_hkl,
            atom_para_fract_xyz,
            atom_para_sc_chi,
            symm_elem_channel_ani,
            point_multiplicity_channel_ani,
            density_channel_ani,
        )

        diffrn_dict_in_out["chi_atoms"] = chi_atoms

        eq_ccs, dder = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters
        )
        vp, dder = calc_vv_as_v1_v2_v1(eq_ccs)
        diffrn_dict_in_out["vp"] = vp

        f_nucl, dder = calc_f_nucl_by_dictionary(
            dict_crystal,
            diffrn_dict_in_out,
            flag_use_precalculated_data=flag_use_precalculated_data,
        )
        # satellites (fractional H) have no nuclear part
        flag_integer_hkl = numpy.all(
            numpy.abs(index_hkl - numpy.round(index_hkl)) < 1e-4, axis=0)
        f_nucl = f_nucl * flag_integer_hkl
        diffrn_dict_in_out["f_nucl"] = f_nucl

        dict_in_out["dict_in_out_" + dict_diffrn["type_name"]] = (
            diffrn_dict_in_out
        )

        flip_ratio_es = dict_diffrn["flip_ratio_es"]

        if flag_asymmetry:
            asymmetry_e = (flip_ratio_es[0] - 1.0) / (flip_ratio_es[0] + 1.0)
            # the convention of MEMPy, kept on purpose: the geometric sum of
            # the derivatives of the asymmetry over R, not 2 sigma_R / (R + 1)^2
            asymmetry_s = (
                numpy.sqrt(2.0)
                * flip_ratio_es[1]
                * numpy.sqrt(numpy.square(flip_ratio_es[0]) + 1.0)
                / numpy.square(flip_ratio_es[0] + 1.0)
            )
            asymmetry_es = numpy.stack([asymmetry_e, asymmetry_s], axis=0)
            l_exp_value_sigma.append(asymmetry_es)
        else:
            l_exp_value_sigma.append(flip_ratio_es)
    exp_value_sigma, flag_included = form_exp_value_sigma(l_exp_value_sigma, l_included)

    def calc_chi_sq(param):
        atom_para_susceptibility[flags_atom_para_susceptibility] = param
        model_value = calc_model_value_by_precalculated_data(
            atom_para_susceptibility,
            unit_cell_parameters,
            flag_asymmetry,
            dict_in_out,
            l_dict_diffrn,
        )

        return calc_chi_sq_by_signal(exp_value_sigma[0], exp_value_sigma[1], model_value,
                                     included_points=flag_included)[0]

    param_0 = atom_para_susceptibility[flags_atom_para_susceptibility]
    chi_sq_per_n = calc_chi_sq(param_0) / max(int(flag_included.sum()), 1)
    logger.info("Before susceptibility refinement")
    logger.info("Susceptibility tensor:")
    for ind_at, label in enumerate(atom_para_label):
        logger.info(
            f"{label:5}  {atom_para_susceptibility[0, ind_at]:.5f} {atom_para_susceptibility[1, ind_at]:.5f} "
            f"{atom_para_susceptibility[2, ind_at]:.5f} "
            f"{atom_para_susceptibility[3, ind_at]:.5f} {atom_para_susceptibility[4, ind_at]:.5f} "
            f"{atom_para_susceptibility[5, ind_at]:.5f}"
        )

    logger.info(f"chi_sq_per_n is {chi_sq_per_n:.2f}.")
    logger.info("Minimization procedure ...")
    res = scipy.optimize.minimize(calc_chi_sq, param_0, method="Nelder-Mead")
    apss = None
    if "hess_inv" in res.keys():
        hess_inv = res["hess_inv"]
        dict_in_out["hess_inv"] = hess_inv
        sigma_p = numpy.sqrt(numpy.abs(numpy.diag(hess_inv)))
        atom_para_susceptibility_sigma = numpy.zeros_like(
            atom_para_susceptibility
        )
        atom_para_susceptibility_sigma[flags_atom_para_susceptibility] = (
            sigma_p
        )
        apss = (
            atom_para_sc_chi
            * numpy.expand_dims(atom_para_susceptibility_sigma, axis=0)
        ).sum(axis=1)
        dict_in_out["atom_para_susceptibility_sigma"] = apss
    elif "final_simplex" in res.keys():
        n = max(int(flag_included.sum()), 1)
        m_error, dist_hh = error_estimation_simplex(
            res["final_simplex"][0], res["final_simplex"][1], calc_chi_sq
        )
        l_sigma = []
        for i, val_2 in zip(range(m_error.shape[0]), dist_hh):
            # slightly change definition, instead of (n-k) here is n
            error = (abs(m_error[i, i]) * 1.0 / n) ** 0.5
            if m_error[i, i] < 0.0:
                pass
            if val_2 > error:
                pass
            l_sigma.append(max(error, val_2))
        sigma_p = numpy.array(l_sigma)
        atom_para_susceptibility_sigma = numpy.zeros_like(
            atom_para_susceptibility
        )
        atom_para_susceptibility_sigma[flags_atom_para_susceptibility] = (
            sigma_p
        )
        apss = (
            atom_para_sc_chi
            * numpy.expand_dims(atom_para_susceptibility_sigma, axis=0)
        ).sum(axis=1)
        dict_in_out["atom_para_susceptibility_sigma"] = apss
        logger.debug(sigma_p)
    chi_sq_per_n = calc_chi_sq(res.x) / max(int(flag_included.sum()), 1)

    atom_para_susceptibility[flags_atom_para_susceptibility] = res.x
    atom_para_susceptibility = (
        atom_para_sc_chi * numpy.expand_dims(atom_para_susceptibility, axis=0)
    ).sum(axis=1)
    dict_crystal["atom_para_susceptibility"] = atom_para_susceptibility
    logger.info("After susceptibility refinement")
    logger.info("Susceptibility tensor:")
    for ind_at, label in enumerate(atom_para_label):
        logger.info(
            f"{label:5}  {atom_para_susceptibility[0, ind_at]:8.5f} {atom_para_susceptibility[1, ind_at]:8.5f} "
            f"{atom_para_susceptibility[2, ind_at]:8.5f} "
            f"{atom_para_susceptibility[3, ind_at]:8.5f} {atom_para_susceptibility[4, ind_at]:8.5f} "
            f"{atom_para_susceptibility[5, ind_at]:8.5f}"
        )
        if apss is not None:
            logger.info(
                f"sigma  {apss[0, ind_at]:8.5f} {apss[1, ind_at]:8.5f} {apss[2, ind_at]:8.5f} {apss[3, ind_at]:8.5f} "
                f"{apss[4, ind_at]:8.5f} {apss[5, ind_at]:8.5f}"
            )

    logger.info(f"chi_sq_per_n is {chi_sq_per_n:.2f}.")

    logger.info(70 * "*")
    logger.info("End of MEMPy procedure for susceptibility refinement")
    logger.info(70 * "*")
    return


def mempy_cycle_density_parameters(
    dict_crystal,
    dict_mem_parameters,
    l_dict_diffrn,
    dict_in_out,
    parameter_lambda: float = 1.0e-5,
    iteration_max: int = 1000,
    parameter_lambda_min: float = 1.0e-9,
    delta_density: float = 1.0e-5,
    n_cycle: int = 10,
):
    logger.info(70 * "*")
    logger.info("MEMPy: cycle iteration")
    logger.info(70 * "*")
    logger.info(f"Number of cycles is {n_cycle:}")
    for i_cycle in range(n_cycle):
        logger.info(f"Cycle {i_cycle+1:}")
        logger.info(len(f"Cycle {i_cycle+1:}") * "-")

        dict_in_out_den = {}
        mempy_reconstruction_by_dictionary(
            dict_crystal,
            dict_mem_parameters,
            l_dict_diffrn,
            dict_in_out_den,
            parameter_lambda=parameter_lambda,
            iteration_max=iteration_max,
            parameter_lambda_min=parameter_lambda_min,
            delta_density=delta_density,
        )

        dict_channel_ani = {
            "atom_multiplicity_channel_ani": dict_in_out_den[
                "atom_multiplicity_channel_ani"
            ],
            "point_multiplicity_channel_ani": dict_in_out_den[
                "point_multiplicity_channel_ani"
            ],
            "symm_elem_channel_ani": dict_in_out_den["symm_elem_channel_ani"],
            "susceptibility_channel_ani": dict_in_out_den[
                "susceptibility_channel_ani"
            ],
            "moment_channel_ani": dict_in_out_den.get(
                "moment_channel_ani", None
            ),
            "density_channel_ani": dict_in_out_den["density_channel_ani"],
        }

        dict_in_out_susc = {}
        mempy_parameters_refinement(
            dict_channel_ani,
            dict_crystal,
            dict_mem_parameters,
            l_dict_diffrn,
            dict_in_out_susc,
        )

    dict_in_out["dict_in_out_den"] = dict_in_out_den
    dict_in_out["dict_in_out_susc"] = dict_in_out_susc
    return
