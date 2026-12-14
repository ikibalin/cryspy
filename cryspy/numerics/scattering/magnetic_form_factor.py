"""Functions for magnetic section.

Functions
---------
    - get_j0_j2_by_symbol
"""
import numpy

from cryspy.numerics.crystallography.unit_cell import (
    calc_m_m_by_unit_cell_parameters,
    calc_q_ccs_by_unit_cell_parameters,
)
from cryspy.numerics.matrix_operations import (
    calc_inv_m,
    calc_m1_m2_inv_m1,
    calc_m_v,
)
from cryspy.numerics.scattering.charge_form_factor import (
    get_atomic_symbol_ion_charge_isotope_number_by_ion_symbol,
)
from cryspy.numerics.scattering.database import DATABASE
from cryspy.numerics.scattering.multipoles import cartesian_to_spherical, realsphharm2df
from cryspy.numerics.scattering.orbital_functions import calc_jl

na = numpy.newaxis

# step of the complex-step derivatives of <j_l>: exact to the rounding for any step this small
COMPLEX_STEP = 1e-20


def get_j0_j2_parameters(symbols):
    """Get <j0>, <j2> parameters by symbols."""
    j0_parameters = numpy.zeros((7, symbols.shape[0]), dtype=float)
    j2_parameters = numpy.zeros((7, symbols.shape[0]), dtype=float)
    d_mff = DATABASE["Magnetic Form Factor, tabulated"]
    for i_symbol, symbol in enumerate(symbols):
        atom_name, ion_charge, isotope_number = get_atomic_symbol_ion_charge_isotope_number_by_ion_symbol(symbol)
        try:
            j0_parameters[:, i_symbol] = d_mff[("j0_AaBbCcD", atom_name, ion_charge)]
        except KeyError:
            pass
        try:
            j2_parameters[:, i_symbol] = d_mff[("j2_AaBbCcD", atom_name, ion_charge)]
        except KeyError:
            pass
    return j0_parameters, j2_parameters

def calc_j0(sthovl, kappa, j0_parameters,
        flag_sthovl: bool=False, flag_kappa: bool=False):
    """Calculate j0."""
    j0_A = j0_parameters[0]
    j0_a = j0_parameters[1]
    j0_B = j0_parameters[2]
    j0_b = j0_parameters[3]
    j0_C = j0_parameters[4]
    j0_c = j0_parameters[5]
    j0_D = j0_parameters[6]
    _h = numpy.square(sthovl/kappa)
    j0_av = (j0_A*numpy.exp(-j0_a*_h) +
             j0_B*numpy.exp(-j0_b*_h) +
             j0_C*numpy.exp(-j0_c*_h)+j0_D)
    dder = {}
    if flag_sthovl:
        s_k = sthovl/kappa
        dder["sthovl"] = -2.*s_k*(j0_A*numpy.exp(-j0_a*_h)*j0_a +
             j0_B*numpy.exp(-j0_b*_h)*j0_b +
             j0_C*numpy.exp(-j0_c*_h)*j0_c)/kappa
    if flag_kappa:
        s_k = sthovl/kappa
        dder["kappa"] = 2.*_h*(j0_A*numpy.exp(-j0_a*_h)*j0_a +
             j0_B*numpy.exp(-j0_b*_h)*j0_b +
             j0_C*numpy.exp(-j0_c*_h)*j0_c)/kappa
    return j0_av, dder

def calc_j2(sthovl, kappa, j2_parameters,
        flag_sthovl: bool=False, flag_kappa: bool=False):
    """Calculate j2."""
    j2_A = j2_parameters[0]
    j2_a = j2_parameters[1]
    j2_B = j2_parameters[2]
    j2_b = j2_parameters[3]
    j2_C = j2_parameters[4]
    j2_c = j2_parameters[5]
    j2_D = j2_parameters[6]
    _h = numpy.square(sthovl/kappa)
    j2_av = (j2_A*numpy.exp(-j2_a*_h) +
             j2_B*numpy.exp(-j2_b*_h) +
             j2_C*numpy.exp(-j2_c*_h) + j2_D)*_h
    dder = {}
    if flag_sthovl:
        s_k = sthovl/kappa
        dder["sthovl"] = -2.*s_k*_h*(j2_A*numpy.exp(-j2_a*_h)*j2_a +
             j2_B*numpy.exp(-j2_b*_h)*j2_b +
             j2_C*numpy.exp(-j2_c*_h)*j2_c)/kappa + (j2_A*numpy.exp(-j2_a*_h) +
             j2_B*numpy.exp(-j2_b*_h) +
             j2_C*numpy.exp(-j2_c*_h) + j2_D)/kappa
    if flag_kappa:
        s_k = sthovl/kappa
        dder["kappa"] = 2.*_h*_h*(j2_A*numpy.exp(-j2_a*_h)*j2_a +
             j2_B*numpy.exp(-j2_b*_h)*j2_b +
             j2_C*numpy.exp(-j2_c*_h)*j2_c)/kappa - s_k*(j2_A*numpy.exp(-j2_a*_h) +
             j2_B*numpy.exp(-j2_b*_h) +
             j2_C*numpy.exp(-j2_c*_h) + j2_D)/kappa
    return j2_av, dder


def take_radial_slater(dict_crystal: dict, mag_atom_index):
    """Slater functions of the magnetic orbitals of the magnetic atoms
    mag_atom_index (mag_atom_radial_slater), shape (3, n_function, n_atom);
    None when the crystal uses only the tabulated <j0>, <j2>."""
    radial_slater = dict_crystal.get("mag_atom_radial_slater")
    if radial_slater is None:
        return None
    return radial_slater[:, :, mag_atom_index]


def calc_j0_j2_by_radial_slater(
        sthovl, kappa, radial_slater, flag_sthovl: bool = False, flag_kappa: bool = False):
    r"""<j0> and <j2> of the magnetic orbitals given by radial Slater functions.

    The radial function of the magnetic orbital of an atom is
    R(r) = sum_i c_i N_i r^(n_i - 1) exp(-zeta_i r) with normalized Slater
    functions (Clementi & Roetti, At. Data Nucl. Data Tables 14, 177 (1974)),
    and <j_l>(s) = int R^2(r) j_l(4 pi s r) r^2 dr (International Tables C,
    4.4.5). kappa expands the orbital as in calc_j0: <j_l>(s / kappa). The
    integrals are analytical (orbital_functions.calc_jl); their derivatives
    over sthovl and kappa are taken by the complex step.

    Parameters
    ----------
    sthovl : numpy.ndarray
        sin(theta)/lambda in Å⁻¹, broadcast with kappa to the shape
        (n_s, n_atom).
    kappa : numpy.ndarray
        Expansion coefficients of the atoms, broadcast with sthovl.
    radial_slater : numpy.ndarray, shape (3, n_basis, n_atom)
        Principal numbers n, exponents zeta (Bohr⁻¹) and coefficients c of
        the Slater functions of the orbital of every atom. Unused basis
        functions have c = 0; an atom with all c = 0 has no Slater orbital
        and gets NaN.
    flag_sthovl, flag_kappa : bool
        Give the derivatives over sthovl and kappa.

    Returns
    -------
    j0_j2 : numpy.ndarray, shape (2, n_s, n_atom)
        <j0> and <j2>.
    dder : dict
        "sthovl" and "kappa": derivatives of j0_j2, of the same shape.
    """
    sthovl, kappa = numpy.broadcast_arrays(sthovl, kappa)
    s_over_kappa = sthovl / kappa
    n_slater = numpy.rint(radial_slater[0]).astype(int)
    zeta, coeff = radial_slater[1], radial_slater[2]
    j0_j2 = numpy.full((2,) + s_over_kappa.shape, numpy.nan, dtype=float)
    flag_derivative = flag_sthovl or flag_kappa
    der_j0_j2 = numpy.full_like(j0_j2, numpy.nan)
    for i_atom in numpy.flatnonzero(numpy.any(coeff != 0., axis=0)):
        argument = s_over_kappa[:, i_atom]
        if flag_derivative:
            argument = argument + 1j * COMPLEX_STEP
        j_l = calc_jl(argument, coeff[:, i_atom], n_slater[:, i_atom], zeta[:, i_atom], l_max=2)
        j0_j2[:, :, i_atom] = j_l[:, (0, 2)].real.transpose()
        if flag_derivative:
            der_j0_j2[:, :, i_atom] = j_l[:, (0, 2)].imag.transpose() / COMPLEX_STEP
    dder = {}
    if flag_sthovl:
        dder["sthovl"] = der_j0_j2 / kappa[na]
    if flag_kappa:
        dder["kappa"] = -der_j0_j2 * s_over_kappa[na] / kappa[na]
    return j0_j2, dder


def calc_form_factor(  # noqa: C901, PLR0912
        sthovl, lande_factor, kappa, j0_parameters, j2_parameters,
        flag_only_orbital=False,
        flag_sthovl: bool=False, flag_kappa: bool=False,
        flag_lande_factor: bool=False, radial_slater=None):
    r"""Calculate magnetic form factor in frame of Spherical model.
    (Int.Tabl.C.p.592)

    F = <j0> + (2/g - 1) <j2>, only the orbital part (2/g - 1) <j2> with
    flag_only_orbital. <j0> and <j2> are taken from the tabulated
    coefficients j0_parameters, j2_parameters or, for the atoms with a
    Slater orbital in radial_slater (shape (3, n_basis, n_atom), see
    calc_j0_j2_by_radial_slater; the last axis of the other arguments is
    the atom), from their radial functions.

    Calculation of magnetic form factor
    `<https://journals.aps.org/prb/pdf/10.1103/PhysRevB.79.140405>`
    mismatch with international tables where (1.0-2.0/np_factor_lande)
    """
    # not sure about kappa, it is here just for test, by default it is 1.0
    j2_av, dder_j2 = calc_j2(
        sthovl, kappa, j2_parameters, flag_sthovl=flag_sthovl,
        flag_kappa=flag_kappa)
    if not flag_only_orbital:
        j0_av, dder_j0 = calc_j0(
            sthovl, kappa, j0_parameters, flag_sthovl=flag_sthovl,
            flag_kappa=flag_kappa)
    if (radial_slater is not None) and numpy.any(radial_slater[2] != 0.):
        flag_slater = numpy.any(radial_slater[2] != 0., axis=0)
        j0_j2, dder_j0_j2 = calc_j0_j2_by_radial_slater(
            sthovl, kappa, radial_slater, flag_sthovl=flag_sthovl, flag_kappa=flag_kappa)
        j2_av = numpy.where(flag_slater, j0_j2[1], j2_av)
        dder_j2 = {key: numpy.where(flag_slater, value[1], dder_j2[key])
                   for key, value in dder_j0_j2.items()}
        if not flag_only_orbital:
            j0_av = numpy.where(flag_slater, j0_j2[0], j0_av)
            dder_j0 = {key: numpy.where(flag_slater, value[0], dder_j0[key])
                       for key, value in dder_j0_j2.items()}
    form_factor_orbital = (2.0/lande_factor-1.0)*j2_av

    if flag_only_orbital:
        form_factor = form_factor_orbital
    else:
        form_factor = j0_av + form_factor_orbital
    dder = {}
    if flag_sthovl:
        if flag_only_orbital:
            dder["sthovl"] = dder_j2["sthovl"]*(2.0/lande_factor-1.0)
        else:
            dder["sthovl"] = dder_j0["sthovl"] + dder_j2["sthovl"]*(2.0/lande_factor-1.0)
    if flag_kappa:
        if flag_only_orbital:
            dder["kappa"] = dder_j2["kappa"]*(2.0/lande_factor-1.0)
        else:
            dder["kappa"] = dder_j0["kappa"] + dder_j2["kappa"]*(2.0/lande_factor-1.0)
    if flag_lande_factor:
        dder["lande_factor"]=-2.0*j2_av/numpy.square(lande_factor)
    return form_factor, dder


def calc_magnetic_form_factor_by_multipole_model(index_hkl, r_d,
        atom_rho_multipole_transformation_matrix, atom_rho_multipole_plm, atom_rho_multipole_lm,
        l_kappa, l_n, l_zeta, l_coeff, unit_cell_parameters):

    q_ccs = calc_q_ccs_by_unit_cell_parameters(unit_cell_parameters=unit_cell_parameters, index_hkl=index_hkl)[0]
    sthovl = 0.5*numpy.sqrt(numpy.sum(numpy.square(q_ccs), axis=0))
    eq_ccs = q_ccs/numpy.expand_dims(2.*sthovl, axis=0)
    m_m = calc_m_m_by_unit_cell_parameters(unit_cell_parameters=unit_cell_parameters, flag_unit_cell_parameters=False)[
        0
    ]
    r_xyz = calc_m1_m2_inv_m1(m_m, r_d)[0]

    l_ff = []
    l_max = 4
    for kappa, n, zeta, coeff, transformation_matrix, np_plm in zip(
        l_kappa, l_n, l_zeta, l_coeff, atom_rho_multipole_transformation_matrix.T, atom_rho_multipole_plm.T
    ):
        inv_r_g_to_l = calc_inv_m(transformation_matrix)[0]
        # for coordinate the inversed one is used
        eq_ccs_local = calc_m_v(inv_r_g_to_l, eq_ccs, flag_m=False, flag_v=False)[0]

        # FIXME: it should be checked
        trt_xyz = calc_m1_m2_inv_m1(transformation_matrix, r_xyz)[0]

        # [3, N_hkl, N_symm]
        eq_ccs_local_s = calc_m_v(
            numpy.expand_dims(trt_xyz, axis=1),
            numpy.expand_dims(eq_ccs_local, axis=2),
            flag_m=False, flag_v=False)[0]

        r_sph, theta_sph, phi_sph = cartesian_to_spherical(eq_ccs_local_s[0], eq_ccs_local_s[1], eq_ccs_local_s[2])
        np_ff = numpy.zeros(shape=r_sph.shape, dtype=float)
        jl = calc_jl(sthovl, coeff, n, zeta, kappa=kappa, l_max = l_max).transpose()
        for lm, plm in zip(atom_rho_multipole_lm, np_plm):
            if numpy.any(numpy.logical_not(numpy.isclose(plm,0)),axis=0):
                np_orient = plm * realsphharm2df(int(lm[0]), int(lm[1]), theta_sph, phi_sph)
                # FIXME: .real is not correct but for 0,2,4,6 should be ok
                np_ff += (
                    numpy.power(1j, lm[0]).real * np_orient * numpy.expand_dims(jl[int(lm[0])], axis=1) * 4 * numpy.pi
                )
        l_ff.append(np_ff)
    # [N_hkl, N_symm, N_atom_rho_multipole]
    magnetic_form_factor = numpy.stack(l_ff, axis=2)
    dder = {}
    return magnetic_form_factor, dder


def calc_magnetic_form_factor_with_multipoles_by_dictionary(
        dict_crystal, index_hkl, rotation, atom_label, form_factor):
    """Magnetic form factor of atoms, with multipoles where they are given.

    The same function serves the magnetic space groups (``full_mcif_elems``)
    and the magnetic superspace groups (``magnetic_k_op_rotation``): the
    multipole density of an atom is anisotropic, so its form factor depends
    on the rotation of the symmetry operation which generates the atom; the
    centring translations and the superspace phases do not change it.

    Parameters
    ----------
    dict_crystal : dict
        Crystal dictionary. The multipole model is taken from the keys
        ``atom_rho_multipole_*`` and ``atom_local_axes_*`` (loops
        atom_rho_multipole and atom_local_axes); an atom is described by
        multipoles when both loops have a row with its label.
    index_hkl : numpy.ndarray
        (3, n_hkl) Miller indices (integer or fractional) in the reciprocal
        basis of the cell.
    rotation : numpy.ndarray
        (9, n_s) rotation parts of the symmetry operations acting on
        fractional coordinates.
    atom_label : numpy.ndarray
        (n_atom,) labels of the magnetic atoms.
    form_factor : numpy.ndarray
        (n_hkl, n_atom) spherical (dipole) form factor of the atoms, kept
        for the atoms without multipoles.

    Returns
    -------
    numpy.ndarray
        (n_hkl, n_s, n_atom) form factor when at least one atom has
        multipoles, otherwise ``form_factor`` with a symmetry axis of
        length 1, (n_hkl, 1, n_atom).
    """
    form_factor = numpy.expand_dims(form_factor, axis=1)
    keys = ("atom_rho_multipole_label", "atom_local_axes_label",
            "atom_local_axes_matrix")
    if not all(key in dict_crystal for key in keys):
        return form_factor
    multipole_label = list(dict_crystal["atom_rho_multipole_label"])
    axes_label = list(dict_crystal["atom_local_axes_label"])
    l_atom, l_multipole, l_axes = [], [], []
    for i_atom, label in enumerate(atom_label):
        if label in multipole_label and label in axes_label:
            l_atom.append(i_atom)
            l_multipole.append(multipole_label.index(label))
            l_axes.append(axes_label.index(label))
    if len(l_atom) == 0:
        return form_factor

    l_n, l_zeta, l_coeff = dict_crystal["atom_rho_multipole_n_zeta_coeff"]
    multipole_form_factor = calc_magnetic_form_factor_by_multipole_model(
        index_hkl, rotation,
        dict_crystal["atom_local_axes_matrix"][:, l_axes],
        dict_crystal["atom_rho_multipole_plm"][:, l_multipole],
        dict_crystal["atom_rho_multipole_lm"],
        dict_crystal["atom_rho_multipole_kappa"][l_multipole],
        [l_n[i] for i in l_multipole], [l_zeta[i] for i in l_multipole],
        [l_coeff[i] for i in l_multipole],
        dict_crystal["unit_cell_parameters"])[0]
    form_factor = numpy.repeat(form_factor, rotation.shape[1], axis=1)
    form_factor[:, :, l_atom] = multipole_form_factor
    return form_factor
