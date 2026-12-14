"""Calculation of flip ratio."""
import numpy

from cryspy.numerics.algebra import (
    calc_modulus_sq_by_complex_vector,
    calc_scalar_product_by_complex_vectors,
)
from cryspy.numerics.deprecation import deprecated
from cryspy.numerics.scattering.extinction_isotropic import calc_extinction_2


@deprecated
def calc_f_plus_sq(
        f_nucl: complex, f_mag_perp_vert: complex, flag_f_nucl: bool = False,
        flag_f_mag_perp_vert: bool = False):
    """Squared structure factor for the neutron spin up: F_+^2 = |F_N + F_M,perp,z|^2.

    Deprecated: use
    numerics.scattering.flip_ratio.calc_intensities_by_structure_factors; it
    will be removed in CrysPy 0.23.

    Parameters
    ----------
    f_nucl : complex or numpy.ndarray
        Nuclear structure factor F_N, in 10^-12 cm.
    f_mag_perp_vert : complex or numpy.ndarray
        Component of the magnetic interaction vector along the polarization
        (vertical axis), F_M,perp,z, in 10^-12 cm.
    flag_f_nucl : bool
        Calculate the derivatives over the real and imaginary parts of f_nucl.
    flag_f_mag_perp_vert : bool
        Calculate the derivatives over the real and imaginary parts of
        f_mag_perp_vert.

    Returns
    -------
    f_sq : float or numpy.ndarray
        The squared modulus, in (10^-12 cm)^2.
    dder : dict
        "der__f_nucl_re", "der__f_nucl_im", "der__f_mag_perp_vert_re",
        "der__f_mag_perp_vert_im" for the flags set.
    """
    flag_derivatives = any([flag_f_nucl, flag_f_mag_perp_vert])
    f_plus = f_nucl + f_mag_perp_vert
    f_plus_sq = (f_plus*f_plus.conjugate()).real
    dder = {}
    if flag_derivatives:
        if flag_f_nucl:
            der_f_plus_sq__f_nucl = 2.*f_plus*(1.+0.*f_nucl)
            dder["der__f_nucl_re"] = der_f_plus_sq__f_nucl.real
            dder["der__f_nucl_im"] = der_f_plus_sq__f_nucl.imag
        if flag_f_mag_perp_vert:
            der_f_plus_sq__f_mag_perp_vert = 2.*f_plus*(1.+0.*f_mag_perp_vert)
            dder["der__f_mag_perp_vert_re"] = \
                der_f_plus_sq__f_mag_perp_vert.real
            dder["der__f_mag_perp_vert_im"] = \
                der_f_plus_sq__f_mag_perp_vert.imag
    return f_plus_sq, dder


@deprecated
def calc_f_minus_sq(
        f_nucl: complex, f_mag_perp_vert: complex, flag_f_nucl: bool = False,
        flag_f_mag_perp_vert: bool = False):
    """Squared structure factor for the neutron spin down: F_-^2 = |F_N - F_M,perp,z|^2.

    Deprecated: use
    numerics.scattering.flip_ratio.calc_intensities_by_structure_factors; it
    will be removed in CrysPy 0.23.

    Parameters
    ----------
    f_nucl : complex or numpy.ndarray
        Nuclear structure factor F_N, in 10^-12 cm.
    f_mag_perp_vert : complex or numpy.ndarray
        Component of the magnetic interaction vector along the polarization
        (vertical axis), F_M,perp,z, in 10^-12 cm.
    flag_f_nucl : bool
        Calculate the derivatives over the real and imaginary parts of f_nucl.
    flag_f_mag_perp_vert : bool
        Calculate the derivatives over the real and imaginary parts of
        f_mag_perp_vert.

    Returns
    -------
    f_sq : float or numpy.ndarray
        The squared modulus, in (10^-12 cm)^2.
    dder : dict
        "der__f_nucl_re", "der__f_nucl_im", "der__f_mag_perp_vert_re",
        "der__f_mag_perp_vert_im" for the flags set.
    """
    flag_derivatives = any([flag_f_nucl, flag_f_mag_perp_vert])
    f_minus = f_nucl - f_mag_perp_vert
    f_minus_sq = (f_minus*f_minus.conjugate()).real
    dder = {}
    if flag_derivatives:
        if flag_f_nucl:
            der_f_minus_sq__f_nucl = 2.*f_minus*(1.+0.*f_nucl)
            dder["der__f_nucl_re"] = der_f_minus_sq__f_nucl.real
            dder["der__f_nucl_im"] = der_f_minus_sq__f_nucl.imag
        if flag_f_mag_perp_vert:
            der_f_minus_sq__f_mag_perp_vert = 2.*f_minus*(
                1.+0.*f_mag_perp_vert)
            dder["der__f_mag_perp_vert_re"] = \
                der_f_minus_sq__f_mag_perp_vert.real
            dder["der__f_mag_perp_vert_im"] = \
                der_f_minus_sq__f_mag_perp_vert.imag
    return f_minus_sq, dder


@deprecated
def calc_flip_ratio(  # noqa: PLR0913, PLR0915
        f_nucl: float, f_mag_perp: tuple, e_up: tuple,
        beam_polarization: float, flipper_efficiency: float, radius: float,
        mosaicity: float, model_extinction: str, volume_unit_cell: float,
        sthovl: float, wavelength: float,
        flag_f_nucl: bool = False,
        flag_f_mag_perp: bool = False, flag_e_up: bool = False,
        flag_beam_polarization: bool = False,
        flag_flipper_efficiency: bool = False, flag_radius: bool = False,
        flag_mosaicity: bool = False, flag_volume_unit_cell: bool = False,
        flag_sthovl: bool = False, flag_volume_wavelength: bool = False):
    """Flip ratio of reflections from the nuclear and magnetic structure factors, with extinction.

    Deprecated: use
    numerics.scattering.flip_ratio.calc_flip_ratio_by_structure_factors, which
    also takes the chiral term i(F_M_perp* x F_M_perp).P left out here; it will
    be removed in CrysPy 0.23.

    The intensities for the polarization up and down mix |F_N + F_M,perp,z|^2,
    |F_N - F_M,perp,z|^2 and |F_M,perp|^2 - |F_M,perp,z|^2 with the weights
    given by the beam polarization and the flipper efficiency; every term is
    corrected for extinction (calc_extinction_2).

    Parameters
    ----------
    f_nucl : numpy.ndarray
        Nuclear structure factors, complex, in 10^-12 cm, shape (n_hkl,).
    f_mag_perp : tuple
        Cartesian components of the magnetic interaction vector, complex, in
        10^-12 cm, each of shape (n_hkl,).
    e_up : tuple
        Cartesian components of the unit vector of the polarization (up).
    beam_polarization : float
        Polarization of the beam, 0 to 1.
    flipper_efficiency : float
        Efficiency of the flipper, 0 to 1.
    radius : float
        Radius of the mosaic blocks (primary extinction), in micrometers.
    mosaicity : float
        Width of the distribution of the mosaic blocks (secondary extinction),
        in arc minutes.
    model_extinction : str
        "gauss" or "lorentz"; any other value gives no secondary extinction.
    volume_unit_cell : float
        Volume of the unit cell, in Å^3.
    sthovl : numpy.ndarray
        sin(theta)/lambda of the reflections, in Å^-1, shape (n_hkl,).
    wavelength : float
        Neutron wavelength, in Å.
    flag_f_nucl : bool
        Calculate the derivatives over the real and imaginary parts of f_nucl.
    flag_f_mag_perp : bool
        Calculate the derivatives over the real and imaginary parts of
        f_mag_perp.
    flag_e_up : bool
        Calculate the derivatives over e_up.
    flag_beam_polarization : bool
        Calculate the derivative over beam_polarization.
    flag_flipper_efficiency : bool
        Calculate the derivative over flipper_efficiency.
    flag_radius : bool
        Not used: no derivative over radius is calculated.
    flag_mosaicity : bool
        Not used: no derivative over mosaicity is calculated.
    flag_volume_unit_cell : bool
        Not used: no derivative over volume_unit_cell is calculated.
    flag_sthovl : bool
        Not used: no derivative over sthovl is calculated.
    flag_volume_wavelength : bool
        Not used: no derivative over wavelength is calculated.

    Returns
    -------
    flip_ratio : numpy.ndarray
        Flip ratio I_up/I_down of every reflection.
    dder : dict
        Derivatives "der_flip_ratio__<parameter>" for the flags set (with
        "_re" and "_im" for complex parameters, tuples for vectors).
    """
    flag_derivatives = any([
        flag_f_nucl, flag_f_mag_perp, flag_e_up, flag_beam_polarization,
        flag_flipper_efficiency, flag_radius, flag_mosaicity,
        flag_volume_unit_cell, flag_sthovl, flag_volume_wavelength])

    np_b_p = numpy.array(beam_polarization, dtype=float)
    np_f_e = numpy.array(flipper_efficiency, dtype=float)
    p_u = np_b_p
    p_d = (2. * np_f_e - 1.) * p_u

    part_u_u, part_u_d = 0.5*(1. + p_u), 0.5*(1. - p_u)
    part_d_u, part_d_d = 0.5*(1. - p_d), 0.5*(1. + p_d)

    # f_mag_perp_vert = (f_mag_perp, e_up), e_up is a real unit vector
    f_mag_perp_vert = calc_scalar_product_by_complex_vectors(
        f_mag_perp, e_up)[0]
    flag_f_mag_perp_vert = any([flag_f_mag_perp, flag_e_up])

    f_plus_sq, dder_f_plus_sq = calc_f_plus_sq.__wrapped__(
        f_nucl, f_mag_perp_vert, flag_f_nucl, flag_f_mag_perp_vert)
    f_minus_sq, dder_f_minus_sq = calc_f_minus_sq.__wrapped__(
        f_nucl, f_mag_perp_vert, flag_f_nucl, flag_f_mag_perp_vert)
    f_mag_perp_sq, dder_f_mag_perp_sq = calc_modulus_sq_by_complex_vector(
        f_mag_perp, flag_f_mag_perp)
    f_mag_perp_vert_sq = (f_mag_perp_vert*f_mag_perp_vert.conjugate()).real
    f_mag_sq = f_mag_perp_sq - f_mag_perp_vert_sq

    # extinction correction
    y_plus, dder_y_plus = calc_extinction_2.__wrapped__(
        radius, mosaicity, model_extinction, f_plus_sq, volume_unit_cell,
        sthovl, wavelength)
    y_minus, dder_y_minus = calc_extinction_2.__wrapped__(
        radius, mosaicity, model_extinction, f_minus_sq, volume_unit_cell,
        sthovl, wavelength)
    y_mag, dder_y_mag = calc_extinction_2.__wrapped__(
        radius, mosaicity, model_extinction, f_mag_sq, volume_unit_cell,
        sthovl, wavelength)

    int_up = part_u_u*y_plus*f_plus_sq + part_u_d*y_minus*f_minus_sq + \
        y_mag*f_mag_sq
    int_down = part_d_u*y_plus*f_plus_sq + part_d_d*y_minus*f_minus_sq + \
        y_mag*f_mag_sq

    flip_ratio = int_up / int_down

    dder: dict = {}
    if not flag_derivatives:
        return flip_ratio, dder

    # d(flip_ratio) = (d(int_up) - flip_ratio d(int_down)) / int_down
    def der_flip_ratio(der_int_up, der_int_down):
        return (der_int_up - flip_ratio * der_int_down) / int_down

    # derivatives of y*F^2 over F^2 (extinction depends on F^2)
    der_yf_plus = y_plus + f_plus_sq*dder_y_plus["der_yext__f_sq"]
    der_yf_minus = y_minus + f_minus_sq*dder_y_minus["der_yext__f_sq"]
    der_yf_mag = y_mag + f_mag_sq*dder_y_mag["der_yext__f_sq"]

    def der_flip_ratio_by_f_sq(der_f_plus_sq, der_f_minus_sq, der_f_mag_sq):
        der_int_up = part_u_u*der_yf_plus*der_f_plus_sq + \
            part_u_d*der_yf_minus*der_f_minus_sq + der_yf_mag*der_f_mag_sq
        der_int_down = part_d_u*der_yf_plus*der_f_plus_sq + \
            part_d_d*der_yf_minus*der_f_minus_sq + der_yf_mag*der_f_mag_sq
        return der_flip_ratio(der_int_up, der_int_down)

    if flag_beam_polarization:
        tt = y_plus*f_plus_sq - y_minus*f_minus_sq
        dder["der_flip_ratio__beam_polarization"] = der_flip_ratio(
            0.5*tt, -0.5*(2.*np_f_e - 1.)*tt)

    if flag_flipper_efficiency:
        tt = y_plus*f_plus_sq - y_minus*f_minus_sq
        dder["der_flip_ratio__flipper_efficiency"] = der_flip_ratio(
            0.*tt, -np_b_p*tt)

    if flag_f_nucl:
        # F_M,perp,vert does not depend on F_N
        zeros = numpy.zeros_like(f_plus_sq)
        dder["der_flip_ratio__f_nucl_re"] = der_flip_ratio_by_f_sq(
            dder_f_plus_sq["der__f_nucl_re"], dder_f_minus_sq["der__f_nucl_re"],
            zeros)
        dder["der_flip_ratio__f_nucl_im"] = der_flip_ratio_by_f_sq(
            dder_f_plus_sq["der__f_nucl_im"], dder_f_minus_sq["der__f_nucl_im"],
            zeros)

    f_plus = f_nucl + f_mag_perp_vert
    f_minus = f_nucl - f_mag_perp_vert

    if flag_f_mag_perp:
        # d(F_M,perp,vert)/d(Re F_M,perp,j) = e_j, d/d(Im ...) = i e_j
        l_der_re, l_der_im = [], []
        for e_j, der_re_j, der_im_j in zip(
                e_up, dder_f_mag_perp_sq["der__vector_1_re"],
                dder_f_mag_perp_sq["der__vector_1_im"]):
            l_der_re.append(der_flip_ratio_by_f_sq(
                2.*e_j*f_plus.real, -2.*e_j*f_minus.real,
                der_re_j - 2.*e_j*f_mag_perp_vert.real))
            l_der_im.append(der_flip_ratio_by_f_sq(
                2.*e_j*f_plus.imag, -2.*e_j*f_minus.imag,
                der_im_j - 2.*e_j*f_mag_perp_vert.imag))
        dder["der_flip_ratio__f_mag_perp_re"] = tuple(l_der_re)
        dder["der_flip_ratio__f_mag_perp_im"] = tuple(l_der_im)

    if flag_e_up:
        # d(F_M,perp,vert)/d(e_j) = F_M,perp,j
        l_der = []
        for f_mag_perp_j in f_mag_perp:
            l_der.append(der_flip_ratio_by_f_sq(
                2.*(f_plus.conjugate()*f_mag_perp_j).real,
                -2.*(f_minus.conjugate()*f_mag_perp_j).real,
                -2.*(f_mag_perp_vert.conjugate()*f_mag_perp_j).real))
        dder["der_flip_ratio__e_up"] = tuple(l_der)

    return flip_ratio, dder
