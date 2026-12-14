"""Moment of one magnetic ion in a magnetic field by a model of the ion.

The field and the moment are vectors in one Cartesian coordinate system
(the one of the site, x || a*, z || c), field in T, moment in μB.

- g-tensor of an effective spin 1/2 (a Kramers doublet): the moment is not
  linear in the field and saturates at |g e|/2 (calc_moment_by_g_tensor),
  with the molecular field of the exchange with the neighbours
  (calc_moment_by_g_tensor_exchange);
- a table of moments by the direction of the field (calc_moment_by_table),
  for moments found outside CrysPy (a model of exchange-coupled ions, a
  calculation of the crystal field).

The linear model, the susceptibility tensor, is m = chi H (calc_m_v with
calc_m_by_q).
"""
import warnings

import numpy
import scipy.spatial
from scipy import constants

from cryspy.numerics.matrix_operations import calc_m_by_q, calc_m_v

na = numpy.newaxis

# μB / kB in K/T: the Zeeman energy of one Bohr magneton in 1 T in kelvin
MU_B_PER_K_B = constants.physical_constants["Bohr magneton in K/T"][0]

# limits of the step of the mean-field iterations (calc_spin_by_mean_field)
MIN_STEP, MAX_STEP = 1e-3, 10.

# the symmetric unit matrices of the components 11, 22, 33, 12, 13, 23 of a
# quadratic form (9 components of the full matrix each)
UNIT_MATRICES_OF_Q = calc_m_by_q(numpy.eye(6, dtype=float))


def calc_moment_by_g_tensor(field, g_tensor, temperature, flag_g_tensor: bool = False):
    """Thermal average of the moment of an effective spin 1/2 with g-tensor g.

    The Zeeman energy of the doublet ``mu_B S g B`` gives the levels
    ``±mu_B |g B| / 2``; their thermal average is

        m = 1/2 tanh(x) g (g B) / |g B|,   x = mu_B |g B| / (2 k_B T),

    in μB. In a weak field m = g g B mu_B / (4 k_B T): the Curie law with
    the susceptibility g g mu_B / (4 k_B T) (μB/T); in a strong field
    |m| = |g e| / 2 with e the direction of g B. Abragam, Bleaney, Electron
    paramagnetic resonance of transition ions (1970), chapter 1.

    Parameters
    ----------
    field : numpy.ndarray
        Magnetic field B, shape (3, ...), in T, Cartesian.
    g_tensor : numpy.ndarray
        Symmetric g-tensor as a quadratic form (11, 22, 33, 12, 13, 23),
        shape (6, ...) broadcast with the field, in the same system.
    temperature : float or numpy.ndarray
        Temperature in K (> 0), broadcast with field[0].
    flag_g_tensor : bool
        Calculate the derivatives over the components of the g-tensor.

    Returns
    -------
    moment : numpy.ndarray
        Shape (3, ...), in μB.
    dder : dict
        With flag_g_tensor, "g_tensor" of shape (3, 6, ...): derivatives of
        the moment components over the six components of the g-tensor.
    """
    matrix_g = calc_m_by_q(g_tensor)
    vector_v = calc_m_v(matrix_g, field)[0]
    norm_v = numpy.sqrt(numpy.square(vector_v).sum(axis=0))
    coeff = 0.5 * MU_B_PER_K_B / temperature
    x = coeff * norm_v
    # |g B| = 0 (no field): the direction does not matter, the moment is zero
    norm_safe = numpy.where(norm_v > 0., norm_v, 1.)
    unit_v = vector_v / norm_safe[na]
    tanh_x = numpy.tanh(x)
    g_unit_v = calc_m_v(matrix_g, unit_v)[0]
    moment = 0.5 * tanh_x[na] * g_unit_v
    dder = {}
    if flag_g_tensor:
        # dv = dG B, d|v| = u.dv, du = (dv - u (u.dv)) / |v|, dx = c d|v|
        sech_sq = 1. - numpy.square(tanh_x)
        l_der = []
        for unit_matrix in UNIT_MATRICES_OF_Q.transpose():
            d_matrix = numpy.expand_dims(unit_matrix, axis=tuple(range(1, field.ndim)))
            d_v = calc_m_v(d_matrix, field)[0]
            d_norm = (unit_v * d_v).sum(axis=0)
            d_unit = (d_v - unit_v * d_norm[na]) / norm_safe[na]
            d_moment = 0.5 * (
                (sech_sq * coeff * d_norm)[na] * g_unit_v
                + tanh_x[na] * calc_m_v(d_matrix, unit_v)[0]
                + tanh_x[na] * calc_m_v(matrix_g, d_unit)[0])
            l_der.append(d_moment)
        dder["g_tensor"] = numpy.stack(l_der, axis=1)
    return moment, dder


def calc_spin_by_zeeman_field(zeeman_field, temperature):
    """Thermal average <S> of a spin 1/2 with the energy h.S in the field h
    (in K): <S> = -1/2 tanh(|h| / (2 T)) h / |h|.

    zeeman_field (3, ...) in K, temperature in K broadcast with it; zero
    field gives zero spin."""
    norm_h = numpy.sqrt(numpy.square(zeeman_field).sum(axis=0))
    norm_safe = numpy.where(norm_h > 0., norm_h, 1.)
    return -0.5 * (numpy.tanh(0.5 * norm_h / temperature) / norm_safe)[na] * zeeman_field


def calc_spin_by_mean_field(
        calc_spin, zeeman_field, exchange_tensor, temperature, spin_size: float,
        tolerance: float = 1e-10, max_iterations: int = 10000):
    """Thermal average <S> of the operator S of an ion in the Zeeman field
    and the molecular field of its neighbours (mean field).

    The neighbours are taken with the same averaged <S> as the ion (a
    uniform induced polarization), and their exchange J_ij S_i.S_j adds the
    field J <S> to the Zeeman field h_Z:

        <S> = calc_spin(h_Z + J <S>, T),

    solved by iterations. J is the sum of the exchange tensors with the
    neighbours, in K; positive J (antiferromagnetic) lowers <S>. The
    operator S is the one of the model: the effective spin 1/2 of the
    g-tensor, the angular momentum J of the crystal field. Smart, Effective
    field theories of magnetism (1966).

    Parameters
    ----------
    calc_spin : callable
        calc_spin(h, T) gives <S> (3, ...) of the ion with the energy h.S
        (and its own crystal field) in the field h (3, ...) in K.
    zeeman_field : numpy.ndarray
        Zeeman field h_Z = mu_B g B / k_B, shape (3, ...), in K.
    exchange_tensor : numpy.ndarray
        Symmetric tensor J of the molecular field (11, 22, 33, 12, 13, 23)
        in K, shape (6, ...) broadcast with the field.
    temperature : float or numpy.ndarray
        Temperature in K (> 0), broadcast with zeeman_field[0].
    spin_size : float
        Largest |<S>| (1/2 of the effective spin, J of the multiplet): the
        susceptibility of <S> is at most spin_size^2 / T, which gives the
        first step of the iterations.
    tolerance : float
        Largest component of the residual calc_spin(h_Z + J <S>) - <S> at
        the end of the iterations.
    max_iterations : int
        Maximal number of iterations; a warning is given when they do not
        converge.

    Returns
    -------
    numpy.ndarray
        <S>, shape (3, ...).
    """
    shape = zeeman_field.shape[1:]
    zeeman_flat = numpy.asarray(zeeman_field, dtype=float).reshape((3, -1))
    n_field = zeeman_flat[0].size
    matrix_j = calc_m_by_q(numpy.asarray(exchange_tensor, dtype=float))
    matrix_j = numpy.broadcast_to(matrix_j, (9,) + numpy.broadcast_shapes(matrix_j.shape[1:], shape)).reshape((9, -1))
    matrix_j = numpy.broadcast_to(matrix_j, (9, n_field))
    temperature_flat = numpy.broadcast_to(numpy.asarray(temperature, dtype=float), shape).reshape((-1,))
    spin = calc_spin(zeeman_flat, temperature_flat)
    # the first step goes to the solution at once in a weak field for an
    # antiferromagnetic J of a spin 1/2 (the largest susceptibility of <S>
    # is spin_size^2 / T); then every field takes the step that would have
    # removed its last residual, c = r_new.r / r.r being the contraction of
    # the residual along itself (a ferromagnetic J near the Curie-Weiss
    # temperature needs steps above 1). A residual growing along itself
    # (c >= 1) leaves an unstable solution, as <S> = 0 of an ordered mean
    # field: the plain step 1 then goes on to the stable one.
    norm_j = numpy.sqrt(numpy.square(matrix_j).sum(axis=0))
    step = 1. / (1. + spin_size**2 * norm_j / temperature_flat)
    residual = calc_spin(zeeman_flat + calc_m_v(matrix_j, spin)[0], temperature_flat) - spin
    # only the fields not yet converged are calculated again
    active = numpy.flatnonzero(numpy.any(numpy.abs(residual) >= tolerance, axis=0))
    step, residual = step[active], residual[:, active]
    for _ in range(max_iterations):
        if active.size == 0:
            break
        spin[:, active] += step[na] * residual
        residual_new = calc_spin(
            zeeman_flat[:, active] + calc_m_v(matrix_j[:, active], spin[:, active])[0],
            temperature_flat[active]) - spin[:, active]
        norm_2 = numpy.square(residual).sum(axis=0)
        contraction = (residual_new * residual).sum(axis=0) / numpy.where(norm_2 > 0., norm_2, 1.)
        step = numpy.where(contraction < 1., step / numpy.maximum(1. - contraction, MIN_STEP), 1.)
        step = numpy.clip(step, MIN_STEP, MAX_STEP)
        flag_left = numpy.any(numpy.abs(residual_new) >= tolerance, axis=0)
        active, step, residual = active[flag_left], step[flag_left], residual_new[:, flag_left]
    else:
        warnings.warn(
            "The mean field of the exchange did not converge: check the exchange tensors "
            "(atom_site_exchange) and the temperature.", stacklevel=2)
    return spin.reshape(zeeman_field.shape)


def calc_moment_by_g_tensor_exchange(
        field, g_tensor, exchange_tensor, temperature, tolerance: float = 1e-10,
        max_iterations: int = 10000):
    """Moment of an effective spin 1/2 with g-tensor g in the magnetic field
    and the molecular field of its neighbours (mean field).

    The Zeeman field mu_B g B / k_B and the molecular field J <S> act on the
    spin (calc_spin_by_mean_field), m = -g <S>. In a weak field
    m = g g mu_B B / (4 (T + J/4)), the Curie-Weiss law with theta = -J/4
    for an isotropic J. With J = 0 it is calc_moment_by_g_tensor.

    Parameters
    ----------
    field : numpy.ndarray
        Magnetic field B, shape (3, ...), in T, Cartesian.
    g_tensor : numpy.ndarray
        Symmetric g-tensor (11, 22, 33, 12, 13, 23), shape (6, ...)
        broadcast with the field, in the same system.
    exchange_tensor : numpy.ndarray
        Symmetric tensor J of the molecular field (11, 22, 33, 12, 13, 23)
        in K, shape (6, ...) broadcast with the field.
    temperature : float or numpy.ndarray
        Temperature in K (> 0), broadcast with field[0].
    tolerance : float
        Largest change of a component of <S> at the end of the iterations.
    max_iterations : int
        Maximal number of iterations; a warning is given when they do not
        converge.

    Returns
    -------
    numpy.ndarray
        Moment, shape (3, ...), in μB.
    """
    matrix_g = calc_m_by_q(g_tensor)
    zeeman_field = MU_B_PER_K_B * calc_m_v(matrix_g, field)[0]
    spin = calc_spin_by_mean_field(calc_spin_by_zeeman_field, zeeman_field, exchange_tensor, temperature, 0.5,
                                   tolerance=tolerance, max_iterations=max_iterations)
    return -calc_m_v(matrix_g, spin)[0]


def calc_unit_vectors_by_angles(theta, phi):
    """Unit vectors (3, ...) of the polar angle theta from z and the
    azimuthal angle phi from x, both in radians."""
    return numpy.stack([numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi),
                        numpy.cos(theta) * numpy.ones_like(phi)], axis=0)


def calc_moment_by_table(field, table_field_direction, table_moment):
    """Moment of the row of a table whose field direction is the nearest
    to the direction of the field.

    The table gives the moment of the ion for a set of directions of the
    field (any set, not only a grid); the size of the field is not used,
    as in a table calculated for one size. A zero field gives a zero moment.

    Parameters
    ----------
    field : numpy.ndarray
        Magnetic field, shape (3, n), Cartesian (the system of the table).
    table_field_direction : numpy.ndarray
        Unit vectors of the field directions of the table, shape (3, n_row).
    table_moment : numpy.ndarray
        Moments of the rows, shape (3, n_row).

    Returns
    -------
    numpy.ndarray
        Moments, shape (3, n).
    """
    norm_field = numpy.sqrt(numpy.square(field).sum(axis=0))
    flag_field = norm_field > 0.
    direction = field / numpy.where(flag_field, norm_field, 1.)[na]
    # on the unit sphere the Euclidean nearest is the direction with the
    # largest cosine
    index_row = scipy.spatial.cKDTree(table_field_direction.transpose()).query(direction.transpose())[1]
    return table_moment[:, index_row] * flag_field[na]
