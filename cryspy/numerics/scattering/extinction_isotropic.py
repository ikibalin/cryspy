"""
Module gives correction on extinction in case of isotropical case.
"""

import numpy

from cryspy.numerics.crystallography.unit_cell import (
    calc_sthovl_by_unit_cell_parameters,
    calc_volume_uc_by_unit_cell_parameters,
)
from cryspy.numerics.deprecation import deprecated


@deprecated
def calc_extinction(radius:float, mosaicity:float, model:str,  # noqa: PLR0913
                    a:float, b:float, c:float, alpha:float, beta:float, gamma:float,
                    h:float, k:float, l:float,
                    f_sq:float, wavelength:float, flag_derivative_f_sq=False):
    """Isotropic extinction correction y, |F|^2 corrected = y |F|^2, from the cell and Miller indices.

    Deprecated: use numerics.scattering.extinction.calc_extinction_sphere with
    the volume of the cell and cos 2theta (the same values); it will be removed
    in CrysPy 0.23.

    Becker-Coppens model (Acta Cryst. A30, 129 (1974)); see calc_extinction_2,
    which takes the volume of the cell and sin(theta)/lambda instead.

    Parameters
    ----------
    radius : float
        Radius of the mosaic blocks (primary extinction), in micrometers.
    mosaicity : float
        Width of the distribution of the mosaic blocks (secondary extinction),
        in arc minutes.
    model : str
        Distribution of the mosaic blocks: "gauss" or "lorentz"; any other
        value gives no secondary extinction.
    a : float
        Unit cell length a, in Å.
    b : float
        Unit cell length b, in Å.
    c : float
        Unit cell length c, in Å.
    alpha : float
        Cell angle alpha, in radians.
    beta : float
        Cell angle beta, in radians.
    gamma : float
        Cell angle gamma, in radians.
    h : numpy.ndarray
        Miller index h of the reflections, shape (n_hkl,).
    k : numpy.ndarray
        Miller index k.
    l : numpy.ndarray
        Miller index l.
    f_sq : numpy.ndarray
        Squared structure factor |F|^2 of the reflections, in (10^-12 cm)^2.
    wavelength : float
        Neutron wavelength, in Å.
    flag_derivative_f_sq : bool
        Not used: the derivative over f_sq is always returned.

    Returns
    -------
    yext : numpy.ndarray
        The correction y of every reflection.
    dder : dict
        "der_yext__f_sq": the derivative of y over f_sq.
    """

    unit_cell_parameters = (a, b, c, alpha, beta, gamma)
    volume_unit_cell = calc_volume_uc_by_unit_cell_parameters(unit_cell_parameters)[0]
    sthovl = calc_sthovl_by_unit_cell_parameters((h, k, l), unit_cell_parameters)[0]

    yext, dder  = calc_extinction_2.__wrapped__(radius, mosaicity, model,
                                f_sq, volume_unit_cell, sthovl, wavelength)
    return yext, dder


@deprecated
def calc_extinction_2(radius:float, mosaicity:float, model:str,  # noqa: PLR0915
                    f_sq:float, volume_unit_cell:float, sthovl,
                    wavelength:float):
    """Isotropic extinction correction y, |F|^2 corrected = y |F|^2.

    Deprecated: use numerics.scattering.extinction.calc_extinction_sphere with
    cos 2theta = 1 - 2 (sthovl wavelength)^2 (the same values); it will be
    removed in CrysPy 0.23.

    Becker-Coppens model (Acta Cryst. A30, 129 (1974)) of a mosaic crystal of
    type I: y = y_p y_s, the primary extinction y_p by the radius of the
    blocks and the secondary extinction y_s by the mosaicity.

    Parameters
    ----------
    radius : float
        Radius of the mosaic blocks (primary extinction), in micrometers.
    mosaicity : float
        Width of the distribution of the mosaic blocks (secondary extinction),
        in arc minutes.
    model : str
        Distribution of the mosaic blocks: "gauss" or "lorentz"; any other
        value gives no secondary extinction.
    f_sq : numpy.ndarray
        Squared structure factor |F|^2 of the reflections, in (10^-12 cm)^2.
    volume_unit_cell : float
        Volume of the unit cell, in Å^3.
    sthovl : numpy.ndarray
        sin(theta)/lambda of the reflections, in Å^-1, the shape of f_sq.
    wavelength : float
        Neutron wavelength, in Å.

    Returns
    -------
    yext : numpy.ndarray
        The correction y of every reflection.
    dder : dict
        "der_yext__f_sq": the derivative of y over f_sq.
    """
    r = radius
    g = mosaicity*numpy.pi/(180*60) #transfer minutes to radians
    g_sq = numpy.square(g)
    kk = 1.
    volume_sq = numpy.square(volume_unit_cell)
    stheta = sthovl * wavelength

    s2theta = 2.*stheta*numpy.sqrt(1.-numpy.square(stheta))
    c2theta = 1.-2.*numpy.square(stheta)
    c2theta_sq = numpy.square(c2theta)

    wavelength_cube = wavelength**3

    q = (f_sq*kk/volume_sq)*(wavelength_cube)*1./s2theta
    delta_f_sq_q = (kk/volume_sq)*(wavelength_cube)*1./s2theta

    t = 1.5*r
    alpha = 1.5*r*s2theta*1./wavelength
    x = 2./3*q*alpha*t

    x_sq = numpy.square(x)
    delta_f_sq_x = 2./3*delta_f_sq_q*alpha*t

    A = 0.20 + 0.45 * c2theta
    B = 0.22 - 0.12 * numpy.square(0.5-c2theta)
    yp = 1./(numpy.sqrt(1.+2.*x+(A*x_sq)*1./(1.+B*x)))
    yp_cube = yp**3
    delta_f_sq_yp = -0.5*(yp_cube)*(2.*delta_f_sq_x+
                      2.*A*delta_f_sq_x*x*1./(1.+B*x)-
                      B*delta_f_sq_x*(A*x_sq)*1./(numpy.square(1.+B*x)))

    ag = 0.*sthovl
    al = 0.*sthovl

    flag = alpha != 0.
    ag[flag] = alpha[flag]*g*(g_sq+0.5*alpha[flag]**2)**(-0.5)
    al[flag] = alpha[flag]*g*1./(g+alpha[flag]*2./3.)

    if model == "gauss":
        xs = 2./3.*q*ag*t
        xs_sq = numpy.square(xs)
        delta_f_sq_xs = 2./3.*delta_f_sq_q*ag*t
        A = 0.58 + 0.48 * c2theta + 0.24 * c2theta_sq
        B = 0.02 - 0.025 * c2theta
        ys = 1./numpy.sqrt(1+2.12*xs+(A*xs_sq)*1./(1+B*xs))
        ys_cube = ys**3
        delta_f_sq_ys = -0.5*ys_cube*\
                        (2.12*delta_f_sq_xs+\
                        2.*(A*xs*delta_f_sq_xs)*1./(1+B*xs)-\
                        B*delta_f_sq_xs*(A*xs_sq)*1./(numpy.square(1+B*xs)))
    elif model == "lorentz":
        xs = 2./3.*q*al*t
        xs_sq = numpy.square(xs)
        delta_f_sq_xs = 2./3.*delta_f_sq_q*al*t

        A = 0.025 + 0.285 * c2theta
        B = -0.45 * c2theta
        flag = c2theta>0
        B[flag] = 0.15 - 0.2 * numpy.square(0.75-c2theta[flag])
        ys = 1./numpy.sqrt(1.+2.*xs+(A*xs_sq)*1./(1+B*xs))
        ys_cube = ys**3
        delta_f_sq_ys = -0.5*ys_cube*\
                        (2.*delta_f_sq_xs+\
                        2.*(A*xs*delta_f_sq_xs)*1./(1+B*xs)-\
                        B*delta_f_sq_xs*(A*xs_sq)*1./(numpy.square(1.+B*xs)))
    else:
        ys = 1.
        delta_f_sq_ys = 0.
    yext = yp * ys
    delta_f_sq_yext = delta_f_sq_yp * ys + yp * delta_f_sq_ys

    dder = {"der_yext__f_sq": delta_f_sq_yext}

    return yext, dder
