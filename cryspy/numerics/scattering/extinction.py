import numpy


def calc_becker_coppens_y(x, coeff_x, coeff_a, coeff_b):
    """Extinction factor of the fits of Becker and Coppens and its derivative by x.

    y = (1 + c x + A x^2 / (1 + B x))^(-1/2) (Acta Cryst. (1974), A30, 129).
    The fits hold while 1 + B x > 0 and y <= 1; for stronger extinction
    (large x at back scattering, where A < 0) they give y > 1 or NaN, and
    the leading term (1 + c x)^(-1/2) of Zachariasen is taken there.

    Parameters
    ----------
    x : numpy.ndarray
        Extinction argument (dimensionless), any shape.
    coeff_x : float
        Coefficient c of the linear term (2 or 2.12).
    coeff_a : numpy.ndarray or float
        Coefficient A(2theta), broadcast with x.
    coeff_b : numpy.ndarray or float
        Coefficient B(2theta), broadcast with x.

    Returns
    -------
    y : numpy.ndarray
        Extinction factor, 0 < y <= 1.
    der_y_x : numpy.ndarray
        Derivative of y by x.
    """
    x_sq = numpy.square(x)
    one_bx = 1. + coeff_b * x
    safe_one_bx = numpy.where(one_bx > 0., one_bx, 1.)
    bracket = 1. + coeff_x * x + coeff_a * x_sq / safe_one_bx
    flag_fit = (one_bx > 0.) & (bracket >= 1.)
    bracket = numpy.where(flag_fit, bracket, 1. + coeff_x * x)
    y = 1. / numpy.sqrt(bracket)
    der_bracket_x = numpy.where(
        flag_fit,
        coeff_x + 2. * coeff_a * x / safe_one_bx - coeff_a * coeff_b * x_sq / numpy.square(safe_one_bx),
        coeff_x)
    der_y_x = -0.5 * numpy.power(y, 3) * der_bracket_x
    return y, der_y_x


def calc_extinction_sphere_primary(
        f_sq, radius, volume_unit_cell, cos_2theta, wavelength,
        flag_f_sq: bool = False, flag_radius: bool = False,
        flag_volume_unit_cell: bool = False, flag_cos_2theta: bool = False,
        flag_wavelength: bool = False):
    """Primary extinction for the sphere (Acta.Cryst.(1974), A30, 129)

    """
    x = 1.5 * f_sq * numpy.square(wavelength*radius/volume_unit_cell)
    A = 0.20 + 0.45 * cos_2theta
    B = 0.22 - 0.12 * (0.5-cos_2theta)**2
    x_sq = numpy.square(x)
    y_p, der_yp_x = calc_becker_coppens_y(x, 2., A, B)
    dder = {}
    if flag_f_sq:
        ones_f_sq = numpy.ones_like(f_sq)
        dder["f_sq"] = der_yp_x * 1.5 * numpy.square(
            wavelength*radius/volume_unit_cell)*ones_f_sq
    if flag_radius:
        dder["radius"] = der_yp_x * 3.0 * f_sq * radius*numpy.square(
            wavelength/volume_unit_cell)

    if flag_volume_unit_cell:
        ones_volume_unit_cell = numpy.ones_like(volume_unit_cell)
        dder["volume_unit_cell"] = -3.0 * der_yp_x *  f_sq * numpy.square(
            wavelength*radius/volume_unit_cell) * \
            ones_volume_unit_cell / volume_unit_cell
        pass
    if flag_cos_2theta:
        ones_cos_2theta = numpy.ones_like(cos_2theta)
        der_A_cos_2theta = 0.45
        der_B_cos_2theta = 0.24 * (0.5-cos_2theta)
        der_yp_A = -0.5*numpy.power(y_p, 3)*x_sq / (1.+ B*x)
        der_yp_B = 0.5*numpy.power(y_p, 3)*A * x_sq*x / numpy.square(1.+ B*x)
        dder["cos_2theta"] = (der_yp_A*der_A_cos_2theta +
                              der_yp_B*der_B_cos_2theta) * ones_cos_2theta
    if flag_wavelength:
        ones_wavelength = numpy.ones_like(wavelength)
        dder["wavelength"] = der_yp_x * 3.0 * f_sq * wavelength*numpy.square(
            radius/volume_unit_cell) * ones_wavelength
    return y_p, dder


def calc_extinction_sphere_secondary_gauss(  # noqa: PLR0913
        f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
        flag_f_sq: bool = False, flag_radius: bool = False,
        flag_mosaicity: bool = False,
        flag_volume_unit_cell: bool = False, flag_cos_2theta: bool = False,
        flag_wavelength: bool = False):
    """Secondary Gauss extinction for the sphere (Acta.Cryst.(1974), A30, 129)
    mosaicity are given in minutes
    """
    f_sq, cos_2theta = numpy.atleast_1d(f_sq), numpy.atleast_1d(cos_2theta)
    mosaicity_rad = mosaicity*numpy.pi/(180*60) #transfer minutes to radians
    # no secondary extinction unless both are positive (as for the derivatives): a negative
    # radius and a negative mosaicity would give x < 0 and the square root of a negative number
    if not (numpy.all(radius > 0.) and numpy.all(mosaicity_rad > 0.)):
        term_1 = numpy.zeros_like(cos_2theta)
        x = numpy.zeros_like(term_1)
    else:
        term_1 = mosaicity_rad / numpy.sqrt(numpy.square(mosaicity_rad * wavelength) +
                                            9./8. * numpy.square(radius) *
                                            (1.- numpy.square(cos_2theta)))
        x = 1.5 * f_sq * wavelength * \
            numpy.square(wavelength*radius/volume_unit_cell) * term_1
    A = 0.58 + 0.48 * cos_2theta + 0.24 * numpy.square(cos_2theta)
    B = 0.02 - 0.025 * cos_2theta
    y_s, der_ys_x = calc_becker_coppens_y(x, 2.12, A, B)
    dder = {}
    if flag_f_sq:
        ones_f_sq = numpy.ones_like(f_sq)
        dder["f_sq"] = der_ys_x * 1.5 * wavelength*numpy.square(
            wavelength*radius/volume_unit_cell)*term_1*ones_f_sq
    # x = c r^2 m / D, D = sqrt(m^2 lambda^2 + 9/8 r^2 sin^2(2theta)), m in radians
    coeff = 1.5 * f_sq * wavelength * numpy.square(wavelength/volume_unit_cell)
    sin_sq = 1. - numpy.square(cos_2theta)
    denominator = numpy.sqrt(numpy.square(mosaicity_rad * wavelength) + 9./8. * numpy.square(radius) * sin_sq)
    flag_d = denominator > 0.
    safe_d = numpy.where(flag_d, denominator, 1.)
    if flag_radius:
        der_x_radius = coeff * (2. * radius * term_1 - numpy.square(radius) * mosaicity_rad
                                * 9./8. * radius * sin_sq / numpy.power(safe_d, 3))
        dder["radius"] = numpy.where(flag_d & (mosaicity_rad > 0.) & (radius > 0.), der_ys_x * der_x_radius, 0.)
    if flag_mosaicity:
        # the derivative from the right at m = 0: x grows linearly with m
        der_term_m = 1. / safe_d - numpy.square(mosaicity_rad * wavelength) / numpy.power(safe_d, 3)
        der_x_m = coeff * numpy.square(radius) * der_term_m * numpy.pi/(180*60)
        dder["mosaicity"] = numpy.where(flag_d & (radius > 0.) & (mosaicity_rad >= 0.), der_ys_x * der_x_m, 0.)
    if flag_volume_unit_cell:
        ones_volume_unit_cell = numpy.ones_like(volume_unit_cell)
        dder["volume_unit_cell"] = 0*ones_volume_unit_cell
    if flag_cos_2theta:
        ones_cos_2theta = numpy.ones_like(cos_2theta)
        dder["cos_2theta"] = 0*ones_cos_2theta
    if flag_wavelength:
        ones_wavelength = numpy.ones_like(wavelength)
        dder["wavelength"] = 0*ones_wavelength
    return y_s, dder


def calc_extinction_sphere_secondary_lorentz(  # noqa: PLR0913
        f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
        flag_f_sq: bool = False, flag_radius: bool = False,
        flag_mosaicity: bool = False,
        flag_volume_unit_cell: bool = False, flag_cos_2theta: bool = False,
        flag_wavelength: bool = False):
    """Secondary Gauss extinction for the sphere (Acta.Cryst.(1974), A30, 129)
    mosaicity are given in minutes
    """
    mosaicity_rad = mosaicity*numpy.pi/(180*60) #transfer minutes to radians
    # no secondary extinction unless both are positive (as for the derivatives): a negative
    # radius and a negative mosaicity would give x < 0 and the square root of a negative number
    if not (numpy.all(radius > 0.) and numpy.all(mosaicity_rad > 0.)):
        term_1 = numpy.zeros_like(cos_2theta)
        x = numpy.zeros_like(term_1)
    else:
        term_1 = mosaicity_rad / (mosaicity_rad * wavelength + radius * numpy.sqrt(
            1.- numpy.square(cos_2theta)))
        x = 1.5 * f_sq * wavelength * \
            numpy.square(wavelength*radius/volume_unit_cell) * term_1
    A = 0.025 + 0.285 * cos_2theta
    B_1 = -0.45 * cos_2theta # cos_2theta <= 0.
    B_2 = 0.15 - 0.2 * numpy.square(0.75 - cos_2theta) # cos_2theta > 0.
    B = numpy.where(cos_2theta> 0., B_2, B_1)
    y_s, der_ys_x = calc_becker_coppens_y(x, 2., A, B)
    dder = {}
    if flag_f_sq:
        ones_f_sq = numpy.ones_like(f_sq)
        dder["f_sq"] = der_ys_x * 1.5 * wavelength*numpy.square(
            wavelength*radius/volume_unit_cell)*term_1*ones_f_sq
    # x = c r^2 m / (m lambda + r |sin(2theta)|), m in radians
    coeff = 1.5 * f_sq * wavelength * numpy.square(wavelength/volume_unit_cell)
    sin_abs = numpy.sqrt(1. - numpy.square(cos_2theta))
    denominator = mosaicity_rad * wavelength + radius * sin_abs
    flag_d = denominator > 0.
    safe_d = numpy.where(flag_d, denominator, 1.)
    if flag_radius:
        der_x_radius = coeff * (2. * radius * term_1 - numpy.square(radius) * mosaicity_rad * sin_abs
                                / numpy.square(safe_d))
        dder["radius"] = numpy.where(flag_d & (mosaicity_rad > 0.) & (radius > 0.), der_ys_x * der_x_radius, 0.)
    if flag_mosaicity:
        # the derivative from the right at m = 0: x grows linearly with m
        der_x_m = coeff * numpy.square(radius) * radius * sin_abs / numpy.square(safe_d) * numpy.pi/(180*60)
        dder["mosaicity"] = numpy.where(flag_d & (radius > 0.) & (mosaicity_rad >= 0.), der_ys_x * der_x_m, 0.)
    if flag_volume_unit_cell:
        ones_volume_unit_cell = numpy.ones_like(volume_unit_cell)
        dder["volume_unit_cell"] = 0*ones_volume_unit_cell
    if flag_cos_2theta:
        ones_cos_2theta = numpy.ones_like(cos_2theta)
        dder["cos_2theta"] = 0*ones_cos_2theta
    if flag_wavelength:
        ones_wavelength = numpy.ones_like(wavelength)
        dder["wavelength"] = 0*ones_wavelength
    return y_s, dder


def calc_extinction_sphere(  # noqa: PLR0913
        f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
        model: str, flag_f_sq: bool = False, flag_radius: bool = False,
        flag_mosaicity: bool = False,
        flag_volume_unit_cell: bool = False, flag_cos_2theta: bool = False,
        flag_wavelength: bool = False):

    """Extinction correction for the sphere (Acta.Cryst.(1974), A30, 129)

    model: "gauss" or "lorentz"
    mosaicity are given in minutes
    """
    y_p, dder_y_p = calc_extinction_sphere_primary(
        f_sq, radius, volume_unit_cell, cos_2theta, wavelength,
        flag_f_sq=flag_f_sq, flag_radius=flag_radius,
        flag_volume_unit_cell=flag_volume_unit_cell,
        flag_cos_2theta=flag_cos_2theta, flag_wavelength=flag_wavelength)
    if model.lower().startswith("gauss"):
        y_s, dder_y_s = calc_extinction_sphere_secondary_gauss(
            f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
            flag_f_sq=flag_f_sq, flag_radius=flag_radius,
            flag_mosaicity=flag_mosaicity,
            flag_volume_unit_cell=flag_volume_unit_cell,
            flag_cos_2theta=flag_cos_2theta, flag_wavelength=flag_wavelength)
    elif model.lower().startswith("lorentz"):
        y_s, dder_y_s = calc_extinction_sphere_secondary_lorentz(
            f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength,
            flag_f_sq=flag_f_sq, flag_radius=flag_radius,
            flag_mosaicity=flag_mosaicity,
            flag_volume_unit_cell=flag_volume_unit_cell,
            flag_cos_2theta=flag_cos_2theta, flag_wavelength=flag_wavelength)
    else:
        y_s = numpy.ones(y_p.shape, dtype=float)
        dder_y_s = {
            "f_sq": numpy.zeros_like(f_sq),
            "radius": numpy.zeros_like(radius),
            "mosaicity": numpy.zeros_like(mosaicity),
            "volume_unit_cell": numpy.zeros_like(volume_unit_cell),
            "cos_2theta": numpy.zeros_like(cos_2theta),
            "wavelength": numpy.zeros_like(wavelength)}
    y = y_p * y_s
    dder = {}
    if flag_f_sq:
        dder["f_sq"] = y_p * dder_y_s["f_sq"] + dder_y_p["f_sq"] * y_s
    if flag_radius:
        dder["radius"] = y_p * dder_y_s["radius"] + dder_y_p["radius"] * y_s
    if flag_mosaicity:
        dder["mosaicity"] = y_p * dder_y_s["mosaicity"]
    if flag_volume_unit_cell:
        dder["volume_unit_cell"] = y_p * dder_y_s["volume_unit_cell"] + \
            dder_y_p["volume_unit_cell"] * y_s
    if flag_cos_2theta:
        dder["cos_2theta"] = y_p * dder_y_s["cos_2theta"] + \
            dder_y_p["cos_2theta"] * y_s
    if flag_wavelength:
        dder["wavelength"] = y_p * dder_y_s["wavelength"] + \
            dder_y_p["wavelength"] * y_s
    return y, dder


def calc_extinction_qani(np_hkl,  # noqa: PLR0913
        f_sq, q_hh, q_kk, q_ll, q_hk, q_hl, q_kl, cos_2theta, wavelength,
        flag_f_sq: bool = False, flag_q_hh: bool = False,
        flag_q_kk: bool = False, flag_q_ll: bool = False,
        flag_q_hk: bool = False, flag_q_hl: bool = False, flag_q_kl: bool = False,
        flag_cos_2theta: bool = False,
        flag_wavelength: bool = False):
    """ Anisotropic extinction"""
    hh = numpy.square(np_hkl[0])
    kk = numpy.square(np_hkl[1])
    ll = numpy.square(np_hkl[2])
    hk = np_hkl[0]*np_hkl[1]
    hl = np_hkl[0]*np_hkl[2]
    kl = np_hkl[1]*np_hkl[2]
    q_hkl = numpy.abs(q_hh*hh + q_kk*kk + q_ll*ll + q_hk*hk + q_hl*hl + q_kl*kl)
    coeff = 0.001/4.
    sin_theta = numpy.sqrt(0.5*(1.-cos_2theta))
    cos_theta = numpy.sqrt(0.5*(1.+cos_2theta))
    x = f_sq * numpy.power(wavelength, 5) / (numpy.power(sin_theta,3) * cos_theta)
    y =  1./numpy.sqrt(1. + coeff * x * q_hkl )
    dder = {}
    if flag_f_sq:
        dder["f_sq"] = numpy.ones_like(f_sq) * (
            -0.5 * y**3 * coeff * q_hkl * numpy.power(wavelength, 5) / (numpy.power(sin_theta, 3) * cos_theta)
        )
    if flag_q_hh:
        dder["q_hh"] = numpy.ones_like(q_hh)*(-0.5*y**3*coeff*x*hh)
    if flag_q_kk:
        dder["q_kk"] = numpy.ones_like(q_kk)*(-0.5*y**3*coeff*x*kk)
    if flag_q_ll:
        dder["q_ll"] = numpy.ones_like(q_ll)*(-0.5*y**3*coeff*x*ll)
    if flag_q_hk:
        dder["q_hk"] = numpy.ones_like(q_hk)*(-0.5*y**3*coeff*x*hk)
    if flag_q_hl:
        dder["q_hl"] = numpy.ones_like(q_hl)*(-0.5*y**3*coeff*x*hl)
    if flag_q_kl:
        dder["q_kl"] = numpy.ones_like(q_kl)*(-0.5*y**3*coeff*x*kl)
    if flag_cos_2theta:
        # x is proportional to 1/(sin^3 theta cos theta), sin^2 theta = (1 - cos 2theta)/2
        der_x_cos_2theta = x * (0.75/numpy.square(sin_theta) - 0.25/numpy.square(cos_theta))
        dder["cos_2theta"] = -0.5*y**3*coeff*q_hkl*der_x_cos_2theta
    if flag_wavelength:
        dder["wavelength"] = numpy.ones_like(wavelength) * (
            -0.5
            * y**3
            * coeff
            * q_hkl
            * f_sq
            * 5
            * numpy.power(wavelength, 4)
            / (numpy.power(sin_theta, 3) * cos_theta)
        )

    return y, dder


R_ELECTRON = 0.28179403  # classical radius of the electron, 10^-12 cm (units of the neutron scattering lengths)


def calc_extinction_of_powder(  # noqa: PLR0913
        model: str, f_sq, cos_2theta, wavelength, volume_unit_cell, radius: float = 0.,
        mosaicity: float = 0., q_ij=None, index_hkl_equivalent=None):
    """Extinction factor of the reflections of a powder.

    Every crystallite of the powder is a small crystal: the extinction of
    a reflection is the one of a single crystal of the size of the
    crystallites, for the squared structure factor of the reflection in
    each polarization of the beam (averaged over the directions of the
    field). The models are the ones of the single crystals:

    - "gauss", "lorentz": a sphere of radius `radius` with the mosaicity
      `mosaicity` (Becker & Coppens, Acta Cryst. A30, 129 (1974),
      calc_extinction_sphere);
    - "qani": the anisotropic extinction by the tensor q_ij
      (calc_extinction_qani), averaged over the reflections equivalent by
      symmetry, which have one intensity in a powder.

    Parameters
    ----------
    model : str
        "gauss", "lorentz" or "qani"; any other value gives no extinction.
    f_sq : numpy.ndarray
        Squared structure factor, 10^-12 cm units squared, shape (..., n_hkl).
    cos_2theta : numpy.ndarray
        cos(2θ) of the reflections, shape (n_hkl,) or broadcast with f_sq.
    wavelength : float or numpy.ndarray
        Wavelength, Å; shape (n_hkl,) for time-of-flight.
    volume_unit_cell : float
        Volume of the unit cell, Å^3.
    radius : float
        Radius of the crystallites, μm (models gauss, lorentz).
    mosaicity : float
        Mosaicity, minutes of arc (models gauss, lorentz).
    q_ij : tuple
        q_hh, q_kk, q_ll, q_hk, q_hl, q_kl (model qani).
    index_hkl_equivalent : numpy.ndarray
        Reflections equivalent by symmetry, shape (3, n_hkl, n_equivalent)
        (model qani).

    Returns
    -------
    numpy.ndarray
        Extinction factor y (1 without extinction), the shape of f_sq.
    """
    model = str(model).lower()
    f_sq = numpy.asarray(f_sq, dtype=float)
    if model.startswith(("gauss", "lorentz")):
        return calc_extinction_sphere(
            f_sq, radius, mosaicity, volume_unit_cell, cos_2theta, wavelength, model)[0]
    if model == "qani":
        q_hh, q_kk, q_ll, q_hk, q_hl, q_kl = q_ij
        l_y = [calc_extinction_qani(index_hkl_equivalent[:, :, i_eq], f_sq, q_hh, q_kk, q_ll, q_hk, q_hl, q_kl,
                                    cos_2theta, wavelength)[0]
               for i_eq in range(index_hkl_equivalent.shape[2])]
        return numpy.mean(l_y, axis=0)
    return numpy.ones_like(f_sq)
