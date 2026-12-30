
import numpy

from cryspy.numerics.profiles.powder_diffraction_axial_divergence import (
    calc_profile_with_axial_divergence,
)
from cryspy.numerics.profiles.powder_diffraction_cutoff import cutoff_place, cutoff_select

na = numpy.newaxis


def calc_sthovl_by_ttheta(ttheta, wavelength):
    """sin(theta)/lambda of the scattering angle (Bragg's law).

    Parameters
    ----------
    ttheta : float or numpy.ndarray
        Scattering angle 2theta, radians.
    wavelength : float or numpy.ndarray
        Wavelength, Å.

    Returns
    -------
    numpy.ndarray
        sin(theta)/lambda, Å^-1.
    """
    return numpy.sin(0.5 * numpy.asarray(ttheta, dtype=float)) / wavelength


def calc_ttheta_by_sthovl(sthovl, wavelength):
    """Scattering angle of sin(theta)/lambda (Bragg's law), the inverse of
    calc_sthovl_by_ttheta.

    Parameters
    ----------
    sthovl : float or numpy.ndarray
        sin(theta)/lambda, Å^-1.
    wavelength : float or numpy.ndarray
        Wavelength, Å.

    Returns
    -------
    numpy.ndarray
        2theta, radians; pi for a reflection beyond the limit of the
        wavelength (wavelength sin(theta)/lambda > 1).
    """
    return 2. * numpy.arcsin(numpy.clip(numpy.asarray(sthovl, dtype=float) * wavelength, 0., 1.))


def calc_lorentz_factor(ttheta, k:float=0.0, cthm:float = 0.91, flag_ttheta: bool=False):
    """Lorentz factor for 1D powder diffraction profile.

    k is 0 for neutrons
    k is 0.5 for characteristic x-ray radiation
    k is 0.1 for synchrotron radiation
    cthm = cos**2 (2 theta_M )
    """
    hh = 1. - k  + k * cthm * numpy.square(numpy.cos(ttheta))
    res = hh/(numpy.sin(0.5*ttheta)*numpy.sin(ttheta))
    dder = {}
    if flag_ttheta:
        dder["ttheta"] = - numpy.square(res) * \
            (0.5*numpy.cos(0.5*ttheta)*numpy.sin(ttheta) +
             numpy.sin(0.5*ttheta)*numpy.cos(ttheta))
    return res, dder


def func_asymmetry_f_a(z, flag_z: bool = False):
    """Function F_a(z) for asymmetry factor.
    """
    res = 2. * z * numpy.exp(-numpy.square(z))
    dder = {}
    if flag_z:
        dder["z"] = 2.*(1.-2.*numpy.square(z)) * numpy.exp(-numpy.square(z))
    return res, dder


def calc_asymmetry_factor(z, ttheta, p_1, p_2, p_3, p_4,  # noqa: PLR0913
        flag_z: bool = False, flag_p_1: bool = False, flag_p_2: bool = False,
        flag_p_3: bool = False, flag_p_4: bool = False):
    """Asymmetry factor for 1D powder diffraction profile.
    """
    flag_any = flag_z or flag_p_1 or flag_p_2 or flag_p_3 or flag_p_4
    if not flag_any and p_1 == 0. and p_2 == 0. and p_3 == 0. and p_4 == 0.:
        # no asymmetry: skip the exponent over the whole profile matrix
        return numpy.ones(numpy.shape(z), dtype=float), {}
    # F_a and F_b share exp(-z^2): calculate it once
    z_sq = numpy.square(z)
    exp_z = numpy.exp(-z_sq)
    f_a = 2. * z * exp_z
    f_b = 2. * (2. * z_sq - 3.) * f_a
    dder_f_a, dder_f_b = {}, {}
    if flag_z:
        dder_f_a["z"] = 2. * (1. - 2. * z_sq) * exp_z
        dder_f_b["z"] = 8. * z * f_a + 2. * (2. * z_sq - 3.) * dder_f_a["z"]

    inv_tan_th = numpy.expand_dims(1./numpy.tan(0.5*ttheta), axis=-1)
    inv_tan_tth = numpy.expand_dims(1./numpy.tan(ttheta), axis=-1)

    res = 1. + (p_1 * f_a + p_2 * f_b)*inv_tan_th \
         + (p_3 * f_a + p_4 * f_b)*inv_tan_tth
    dder = {}
    if flag_z:
        dder["z"] = (p_1 * dder_f_a["z"] + p_2 * dder_f_b["z"])*inv_tan_th + \
            (p_3 * dder_f_a["z"] + p_4 * dder_f_b["z"])*inv_tan_tth
    if flag_p_1:
        dder["p_1"] = f_a * inv_tan_th
    if flag_p_2:
        dder["p_2"] = f_b * inv_tan_th
    if flag_p_3:
        dder["p_3"] = f_a * inv_tan_tth
    if flag_p_4:
        dder["p_4"] = f_b * inv_tan_tth

    return res, dder


def func_gauss_by_h_pv(z, h_pv, flag_z: bool = False, flag_h_pv: bool = False):
    """Gauss function as function of h_pv
    """
    inv_h_pv = 1./h_pv
    inv_h_pv_sq = numpy.square(inv_h_pv)
    z_deg = z * 180./numpy.pi
    z_deg_sq = numpy.square(z_deg)
    a_g = 2.*inv_h_pv*numpy.sqrt(numpy.log(2)/numpy.pi)
    b_g = 4.*numpy.log(2)*inv_h_pv_sq
    res = numpy.expand_dims(a_g, axis=-1) * numpy.exp(
        -numpy.expand_dims(b_g, axis=-1) * z_deg_sq
    )  # numpy.where(val_1 < 5., numpy.exp(-val_1), 0.)
    dder = {}
    if  flag_z:
        dder["z"] = -2.*z_deg*res * 180./numpy.pi
    if flag_h_pv:
        dder["h_pv"] = (-1. + 2.* numpy.expand_dims(b_g, axis=-1)*z_deg_sq)*res*numpy.expand_dims(inv_h_pv, axis=-1)
    return res, dder


def func_lorentz_by_h_pv(z, h_pv, flag_z: bool = False, flag_h_pv: bool = False):
    """Gauss function as function of h_pv
    """
    inv_h_pv = 1./h_pv
    inv_h_pv_sq = numpy.square(inv_h_pv)
    z_deg = z * 180./numpy.pi
    c_a = 2./numpy.pi
    a_l = c_a * inv_h_pv
    b_l = 4.*inv_h_pv_sq
    z_deg_sq = numpy.square(z_deg)
    res = numpy.expand_dims(a_l, axis=-1) /(1+ numpy.expand_dims(b_l, axis=-1) * z_deg_sq)
    dder = {}
    if  flag_z:
        dder["z"] = (
            -2.0
            * z_deg
            * numpy.expand_dims(b_l, axis=-1)
            * res
            / (1.0 + numpy.expand_dims(b_l, axis=-1) * z_deg_sq)
            * 180.0
            / numpy.pi
        )
    if flag_h_pv:
        dder["h_pv"] = (c_a * (numpy.expand_dims(h_pv, axis=-1) + 4*z_deg_sq) - \
            c_a * numpy.expand_dims(h_pv, axis=-1))/numpy.square(numpy.expand_dims(h_pv, axis=-1) + 4*z_deg_sq)
    return res, dder


def calc_h_g(u, v, w, i_g, ttheta,
        flag_u: bool = False, flag_v: bool = False, flag_w: bool = False, flag_i_g: bool = False):
    """Calculate H_G.
    For more documentation see documentation module "Powder diffraction at constant wavelenght".
    """
    tan_th  = numpy.tan(0.5*ttheta)
    tan_th_sq = numpy.square(tan_th)
    inv_c_th_sq = 1./numpy.square(numpy.cos(0.5*ttheta))
    hh = u*tan_th_sq + v*tan_th + w + i_g * inv_c_th_sq
    hh = numpy.maximum(hh, numpy.finfo(float).eps)  # protection against negative variables
    res = numpy.sqrt(hh)
    dder = {}
    if flag_u:
        dder["u"] = 0.5*tan_th_sq/res
    if flag_v:
        dder["v"] = 0.5*tan_th/res
    if flag_w:
        dder["w"] = 0.5/res
    if flag_i_g:
        dder["i_g"] = 0.5*inv_c_th_sq/res
    return res, dder


def calc_h_l(x, y, ttheta, flag_x: bool = False, flag_y: bool = False):
    """Lorentzian FWHM of the powder peaks, H_L = X tan(theta) + Y / cos(theta).

    A negative H_L (a negative Y) is taken as zero, as calc_h_g takes a
    negative H_G^2: the pseudo-Voigt of Thompson, Cox and Hastings would
    take a fifth root of a negative sum (NaN) or get a negative mixing
    (peaks with negative tails). Where it is clipped, H_L does not depend
    on X and Y.

    Parameters
    ----------
    x, y : float
        Lorentzian parameters, degrees.
    ttheta : float or numpy.ndarray
        Scattering angle 2theta, radians.
    flag_x, flag_y : bool
        Give the derivatives over x and y.

    Returns
    -------
    h_l : float or numpy.ndarray
        Lorentzian FWHM, degrees of 2theta, of the shape of ttheta.
    dder : dict
        Derivatives "x" and "y" of h_l, of the shape of ttheta.
    """
    tan_th  = numpy.tan(0.5*ttheta)
    inv_c_th = 1./numpy.cos(0.5*ttheta)
    h_l_formula = x * tan_th + y*inv_c_th
    res = numpy.maximum(h_l_formula, 0.)
    dder = {}
    if flag_x:
        dder["x"] = numpy.where(h_l_formula > 0., tan_th, 0.)
    if flag_y:
        dder["y"] = numpy.where(h_l_formula > 0., inv_c_th, 0.)
    return res, dder


def calc_h_pv(h_g, h_l, flag_h_g: bool = False, flag_h_l: bool = False):
    """Calculate H_pV.
    For more documentation see documentation module "Powder diffraction at constant wavelenght".
    """
    h_g_2, h_l_2 = numpy.square(h_g), numpy.square(h_l)
    h_g_3, h_l_3 = h_g_2*h_g, h_l_2*h_l
    h_g_4, h_l_4 = numpy.square(h_g_2), numpy.square(h_l_2)
    h_g_5, h_l_5 = h_g_4*h_g, h_l_4*h_l

    c_2, c_3, c_4, c_5 = 2.69269, 2.42843, 4.47163, 0.07842
    hh = h_g_5 + c_2*h_g_4*h_l + c_3*h_g_3*h_l_2 + c_4*h_g_2*h_l_3 + c_5*h_g*h_l_4 + h_l_5
    res = numpy.power(hh, 0.2)

    dder = {}
    if flag_h_g or flag_h_l:
        c_help = 0.2*numpy.power(hh, -0.8)  # d(hh^0.2) = 0.2 hh^-0.8 d(hh)
    if flag_h_g:
        dder["h_g"] = c_help * (5*h_g_4 + 4*c_2*h_g_3*h_l + 3*c_3*h_g_2*h_l_2 + 2*c_4*h_g*h_l_3 + c_5*h_l_4)
    if flag_h_l:
        dder["h_l"] = c_help * (c_2*h_g_4 + 2*c_3*h_g_3*h_l + 3*c_4*h_g_2*h_l_2 + 4*c_5*h_g*h_l_3 + 5*h_l_4)
    return res, dder


def calc_eta(h_l, h_pv, flag_h_l: bool = False, flag_h_pv: bool = False):
    """Calculate H_pV.
    For more documentation see documentation module "Powder diffraction at constant wavelenght".
    """
    c_1 = 1.36603
    c_2 = -0.47719
    c_3 = 0.11116

    rel = h_l/h_pv
    rel_sq = numpy.square(rel)
    res = c_1*rel + c_2*rel_sq  + c_3*rel_sq*rel

    dder = {}
    if flag_h_pv or flag_h_l:
        c_help = c_1 + 2*c_2*rel  + 3*c_3*rel_sq
    if flag_h_pv:
        dder["h_pv"] = -1.*c_help * rel / h_pv
    if flag_h_l:
        dder["h_l"] = c_help/h_pv
    return res, dder


def calc_resolution_by_ttheta(ttheta, u, v, w, i_g, x, y) -> tuple:  # noqa: PLR0913
    """Widths of the pseudo-Voigt peaks of a constant-wavelength powder at 2θ.

    H_G^2 = U tan^2θ + V tanθ + W + I_G/cos^2θ (Caglioti), H_L = X tanθ +
    Y/cosθ, and the pseudo-Voigt width H and mixing η of Thompson, Cox and
    Hastings, J. Appl. Cryst. 20, 79 (1987).

    Parameters
    ----------
    ttheta : float or numpy.ndarray
        Scattering angle 2θ, radians.
    u, v, w, i_g : float
        Gaussian parameters, degrees^2.
    x, y : float
        Lorentzian parameters, degrees.

    Returns
    -------
    tuple
        h_pv, eta, h_g, h_l (degrees, eta without unit) and the factors of
        the normalized Gauss a_g, b_g and Lorentz a_l, b_l functions:
        G = a_g exp(-b_g z^2), L = a_l / (1 + b_l z^2), z in degrees.
    """
    ttheta = numpy.asarray(ttheta, dtype=float)
    h_g = calc_h_g(u, v, w, i_g, ttheta)[0]
    h_l = calc_h_l(x, y, ttheta)[0]
    h_pv = calc_h_pv(h_g, h_l)[0]
    eta = calc_eta(h_l, h_pv)[0]
    a_g = (2. / h_pv) * numpy.sqrt(numpy.log(2.) / numpy.pi)
    b_g = 4. * numpy.log(2.) / numpy.square(h_pv)
    a_l = 2. / (numpy.pi * h_pv)
    b_l = 4. / numpy.square(h_pv)
    return h_pv, eta, h_g, h_l, a_g, b_g, a_l, b_l


def calc_profile_pseudo_voigt(ttheta, ttheta_hkl, u, v, w, i_g, x, y,  # noqa: PLR0913
        p_1, p_2, p_3, p_4,
        flag_ttheta: bool=False,
        flag_ttheta_hkl: bool=False, flag_u: bool=False,
        flag_v: bool=False, flag_w: bool=False, flag_i_g: bool=False, flag_x: bool=False,
        flag_y: bool=False, flag_p_1: bool = False, flag_p_2: bool = False,
        flag_p_3: bool = False, flag_p_4: bool = False, cutoff_fwhm: float = 0.,
        axial_divergence=None):
    """Calculate profile as pseudo-Voigt function defined by parameters.
    For more documentation see documentation module "Powder diffraction at constant wavelenght".

    axial_divergence: (S/L, H/L, 2theta_max in radians) of the
    Finger-Cox-Jephcoat asymmetry (powder_diffraction_axial_divergence.py)
    or None.
    """
    if axial_divergence is not None:
        s_l, d_l, ttheta_max = axial_divergence

        def profile_function(ttheta_shifted, flags_hkl):
            return calc_profile_pseudo_voigt(
                ttheta, ttheta_shifted, u, v, w, i_g, x, y, p_1, p_2, p_3, p_4,
                cutoff_fwhm=cutoff_fwhm)[0]
        return calc_profile_with_axial_divergence(
            profile_function, ttheta_hkl, s_l, d_l, ttheta_max=ttheta_max), {}
    cutoff_fwhm = numpy.inf if cutoff_fwhm <= 0. else cutoff_fwhm
    delta_angle = (ttheta[:, na] - ttheta_hkl[na, :])

    flag_h_g = flag_u or flag_v or flag_w or flag_i_g
    h_g, dder_h_g = calc_h_g(
        u,v, w, i_g, ttheta,
        flag_u=flag_u, flag_v=flag_v, flag_w=flag_w, flag_i_g=flag_i_g)

    flag_h_l = flag_x or flag_y
    h_l, dder_h_l = calc_h_l(
        x, y, ttheta, flag_x=flag_x, flag_y=flag_y)

    flag_h_pv = flag_h_g or flag_h_l
    h_pv, dder_h_pv = calc_h_pv(h_g, h_l, flag_h_g=flag_h_g, flag_h_l=flag_h_l)

    eta, dder_eta = calc_eta(h_l, h_pv, flag_h_l=flag_h_l, flag_h_pv=flag_h_pv)

    half_width = cutoff_fwhm * h_pv * numpy.pi/180.
    keep, (h_pv, eta, ttheta), delta_angle = cutoff_select(
        delta_angle, cutoff_fwhm, half_width, (h_pv, eta, ttheta))

    z = (delta_angle*180./numpy.pi)/numpy.expand_dims(h_pv, axis=1)
    # The derivatives of the profile are not assembled (dder is empty), so
    # the kernels are called without flags: their dder arrays have the size
    # of the whole points x reflections matrix and were thrown away.
    af = calc_asymmetry_factor(z, ttheta, p_1, p_2, p_3, p_4)[0]
    profile_l = func_lorentz_by_h_pv(delta_angle, h_pv)[0]
    profile_g = func_gauss_by_h_pv(delta_angle, h_pv)[0]

    res = (numpy.expand_dims(eta, axis=1) * profile_l + numpy.expand_dims((1.-eta), axis=1)*profile_g)*af
    res = cutoff_place(keep, res)
    dder: dict = {}
    return res, dder


def calc_profile_pseudo_voigt_extra_lorentz(  # noqa: PLR0913
        ttheta, ttheta_hkl, u, v, w, i_g, x, y, y_hkl, p_1, p_2, p_3, p_4,
        cutoff_fwhm: float = 0., axial_divergence=None):
    """Pseudo-Voigt profile with an extra Lorentzian width for every reflection.

    The profile is the one of :func:`calc_profile_pseudo_voigt` convolved
    with a Lorentzian of the full width y_hkl / cos(theta) (degrees). The
    convolution of a Voigt function with a Lorentzian is a Voigt function
    whose Lorentzian width is the sum of the two, so the extra width is
    added to H_L = X tan(theta) + Y / cos(theta) of the Thompson-Cox-
    Hastings pseudo-Voigt (J. Appl. Cryst. 20 (1987) 79), as the size term
    of a separate phase in FullProf. Used for the magnetic reflections with
    their own broadening (magnetic_broadening.py). A negative y_hkl makes
    the peaks narrower; H_L is kept non-negative.

    Parameters
    ----------
    ttheta : array (n_point,)
        Points of the pattern, radians.
    ttheta_hkl : array (n_hkl,)
        Positions of the reflections, radians.
    u, v, w, i_g, x, y : float
        Parameters of the resolution (degrees^2 for u, v, w, i_g; degrees
        for x, y).
    y_hkl : array (n_hkl,)
        Extra Lorentzian size term of every reflection, degrees (may be
        negative).
    p_1, p_2, p_3, p_4 : float
        Asymmetry parameters.
    cutoff_fwhm : float
        Cutoff of every peak in units of its FWHM (0: no cutoff).
    axial_divergence : tuple or None
        (S/L, H/L, 2theta_max in radians) of the Finger-Cox-Jephcoat
        asymmetry (powder_diffraction_axial_divergence.py).

    Returns
    -------
    profile : array (n_point, n_hkl)
        Normalized profiles, 1/degrees.
    dder : dict
        Empty (the derivatives are numerical).
    """
    if axial_divergence is not None:
        s_l, d_l, ttheta_max = axial_divergence
        y_hkl = numpy.broadcast_to(numpy.asarray(y_hkl, dtype=float), numpy.shape(ttheta_hkl))

        def profile_function(ttheta_shifted, flags_hkl):
            return calc_profile_pseudo_voigt_extra_lorentz(
                ttheta, ttheta_shifted, u, v, w, i_g, x, y, y_hkl[flags_hkl],
                p_1, p_2, p_3, p_4, cutoff_fwhm=cutoff_fwhm)[0]
        return calc_profile_with_axial_divergence(
            profile_function, ttheta_hkl, s_l, d_l, ttheta_max=ttheta_max), {}
    cutoff_fwhm = numpy.inf if cutoff_fwhm <= 0. else cutoff_fwhm
    n_point, n_hkl = ttheta.size, ttheta_hkl.size
    delta_angle = (ttheta[:, na] - ttheta_hkl[na, :])

    h_g = calc_h_g(u, v, w, i_g, ttheta)[0]
    h_l = calc_h_l(x, y, ttheta)[0][:, na] + \
        numpy.asarray(y_hkl, dtype=float)[na, :] / numpy.cos(0.5 * ttheta)[:, na]
    # a negative extra width (magnetic peaks narrower than the nuclear ones)
    # can take away at most the Lorentzian part of the width
    h_l = numpy.maximum(h_l, 0.)
    h_g = numpy.broadcast_to(h_g[:, na], (n_point, n_hkl))
    h_pv = calc_h_pv(h_g, h_l)[0]
    eta = calc_eta(h_l, h_pv)[0]
    ttheta_2d = numpy.broadcast_to(ttheta[:, na], (n_point, n_hkl))

    # every (point, reflection) pair has its own width: the kernels take
    # them as a column of independent points
    if numpy.isinf(cutoff_fwhm):
        keep = numpy.ones((n_point, n_hkl), dtype=bool)
    else:
        keep = numpy.abs(delta_angle) <= cutoff_fwhm * h_pv * numpy.pi / 180.
    delta_col = delta_angle[keep][:, na]
    h_pv_col, eta_col, ttheta_col = h_pv[keep], eta[keep], ttheta_2d[keep]
    z = (delta_col * 180. / numpy.pi) / h_pv_col[:, na]
    af = calc_asymmetry_factor(z, ttheta_col, p_1, p_2, p_3, p_4)[0]
    profile_l = func_lorentz_by_h_pv(delta_col, h_pv_col)[0]
    profile_g = func_gauss_by_h_pv(delta_col, h_pv_col)[0]
    res_col = (eta_col[:, na] * profile_l + (1. - eta_col[:, na]) * profile_g) * af
    res = numpy.zeros((n_point, n_hkl), dtype=float)
    res[keep] = res_col[:, 0]
    return res, {}


def calc_gamma_nu_by_ttheta_phi(ttheta, phi, flag_ttheta: bool = False, flag_phi: bool = False):
    """See the documentation module "Powder diffraction at constant wavelength".
    """
    s_tth, c_tth = numpy.sin(ttheta), numpy.cos(ttheta)
    s_phi, c_phi = numpy.sin(phi), numpy.cos(phi)

    gamma = numpy.arctan2(s_tth*c_phi, c_tth)
    nu = numpy.arcsin(s_tth*s_phi)

    dder_gamma: dict = {}
    dder_nu: dict = {}
    return gamma, nu, dder_gamma, dder_nu


def calc_ttheta_phi_by_gamma_nu(gamma, nu, flag_gamma: bool = False, flag_nu: bool = False):
    """See the documentation module "Powder diffraction at constant wavelength".
    """
    s_ga, c_ga = numpy.sin(gamma), numpy.cos(gamma)
    s_nu, c_nu = numpy.sin(nu), numpy.cos(nu)

    ttheta = numpy.arccos(c_nu*c_ga)
    phi = numpy.arctan2(s_nu, s_ga*c_nu)

    dder_ttheta: dict = {}
    dder_phi: dict = {}
    return ttheta, phi, dder_ttheta, dder_phi


def calc_profile_pseudo_voigt_2d(ttheta, phi,  # noqa: PLR0913
        ttheta_hkl, u, v, w, i_g, x, y,
        p_1, p_2, p_3, p_4, p_phi,
        flag_ttheta: bool=False,
        flag_ttheta_hkl: bool=False, flag_u: bool=False,
        flag_v: bool=False, flag_w: bool=False, flag_i_g: bool=False, flag_x: bool=False,
        flag_y: bool=False, flag_p_1: bool = False, flag_p_2: bool = False,
        flag_p_3: bool = False, flag_p_4: bool = False, flag_p_phi: bool = False):
    """Calculate profile as pseudo-Voigt function defined by parameters.
    For more documentation see documentation module "Powder diffraction at constant wavelenght".
    """

    delta_ttheta = ttheta[:, :, na] - ttheta_hkl[na, na, :]

    flag_h_g = flag_u or flag_v or flag_w or flag_i_g
    h_g, dder_h_g = calc_h_g(u,v, w, i_g, ttheta, flag_u=flag_u, flag_v=flag_v, flag_w=flag_w, flag_i_g=flag_i_g)

    flag_h_l = flag_x or flag_y
    h_l, dder_h_l = calc_h_l(x, y, ttheta, flag_x=flag_x, flag_y=flag_y)

    flag_h_pv = flag_h_g or flag_h_l
    h_pv, dder_h_pv = calc_h_pv(h_g, h_l, flag_h_g=flag_h_g, flag_h_l=flag_h_l)

    eta, dder_eta = calc_eta(h_l, h_pv, flag_h_l=flag_h_l, flag_h_pv=flag_h_pv)


    coeff_phi = calc_coeff_phi(phi, p_phi, flag_p_phi=flag_p_phi)[0]
    h_pv_phi = h_pv*coeff_phi

    z = (delta_ttheta*180./numpy.pi)/numpy.expand_dims(h_pv_phi, axis=-1)
    # dder is not assembled: the kernels run without derivative flags
    af = calc_asymmetry_factor(z, ttheta, p_1, p_2, p_3, p_4)[0]
    profile_l = func_lorentz_by_h_pv(delta_ttheta, h_pv_phi)[0]
    profile_g = func_gauss_by_h_pv(delta_ttheta, h_pv_phi)[0]

    res = (numpy.expand_dims(eta, axis=-1) * profile_l + numpy.expand_dims((1.-eta), axis=-1)*profile_g)*af
    dder: dict = {}
    return res, dder


def calc_coeff_phi(phi, p_phi, flag_p_phi: bool=False):
    res= 0.5*(p_phi+1.)-numpy.cos(phi)*(p_phi-1.)*0.5
    dder = {}
    if flag_p_phi:
        dder["p_phi"] = 0.5-0.5*numpy.cos(phi)
    return res, dder

