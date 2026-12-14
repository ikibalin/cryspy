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
    """Thermal average <S> of a spin 1/2 in the field h (in K) of the
    Zeeman energy h.S: <S> = -1/2 tanh(|h| / (2 T)) h / |h|.

    zeeman_field (3, ...) in K, temperature in K broadcast with it; zero
    field gives zero spin."""
    norm_h = numpy.sqrt(numpy.square(zeeman_field).sum(axis=0))
    norm_safe = numpy.where(norm_h > 0., norm_h, 1.)
    return -0.5 * (numpy.tanh(0.5 * norm_h / temperature) / norm_safe)[na] * zeeman_field


def calc_moment_by_g_tensor_exchange(
        field, g_tensor, exchange_tensor, temperature, tolerance: float = 1e-10,
        max_iterations: int = 10000):
    """Moment of an effective spin 1/2 with g-tensor g in the magnetic field
    and the molecular field of its neighbours (mean field).

    The neighbours are taken with the same averaged spin <S> as the ion
    (a uniform induced polarization), and their exchange J_ij S_i S_j adds
    to the Zeeman energy the field J <S>:

        h = J <S> - mu_B g B / k_B,   <S> = -1/2 tanh(|h| / (2 T)) h / |h|,
        m = g <S>,

    solved for <S> by iterations. J is the sum of the exchange tensors with
    the neighbours, in K; positive J (antiferromagnetic) lowers the moment:
    in a weak field m = g g mu_B B / (4 (T + J/4)), the Curie-Weiss law with
    theta = -J/4 for an isotropic J. With J = 0 it is
    calc_moment_by_g_tensor. Smart, Effective field theories of magnetism
    (1966).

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
    matrix_j = calc_m_by_q(exchange_tensor)
    zeeman_field = -MU_B_PER_K_B * calc_m_v(matrix_g, field)[0]
    spin = calc_spin_by_zeeman_field(zeeman_field, temperature)
    # the step of the iterations: in a weak field it goes to the solution
    # at once for an antiferromagnetic J and converges for a ferromagnetic one
    norm_j = numpy.sqrt(numpy.square(matrix_j).sum(axis=0))
    step = 1. / (1. + 0.25 * norm_j / temperature)
    for _ in range(max_iterations):
        spin_new = calc_spin_by_zeeman_field(zeeman_field + calc_m_v(matrix_j, spin)[0], temperature)
        change = spin_new - spin
        spin = spin + step[na] * change
        if numpy.all(numpy.abs(change) < tolerance):
            break
    else:
        warnings.warn(
            "The mean field of the exchange did not converge: check the exchange tensors "
            "(atom_site_exchange) and the temperature.", stacklevel=2)
    return calc_m_v(matrix_g, spin)[0]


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
