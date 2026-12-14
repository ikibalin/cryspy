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

UNIT_MATRIX = numpy.eye(3)
# times an unstable solution of the mean field is left (calc_spin_by_mean_field)
MAX_RESTARTS = 3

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


def calc_spin_by_zeeman_field(zeeman_field, temperature, flag_jacobian: bool = False):
    """Thermal average <S> of a spin 1/2 with the energy h.S in the field h
    (in K): <S> = -1/2 tanh(|h| / (2 T)) h / |h|.

    zeeman_field (3, ...) in K, temperature in K broadcast with it; zero
    field gives zero spin. With flag_jacobian, also d<S_a>/dh_b (3, 3, ...)
    in 1/K: -1/2 (tanh(x) / |h| (1 - u u) + sech^2(x) / (2 T) u u), x =
    |h| / (2 T), u = h / |h|; -1 / (4 T) at zero field."""
    norm_h = numpy.sqrt(numpy.square(zeeman_field).sum(axis=0))
    norm_safe = numpy.where(norm_h > 0., norm_h, 1.)
    tanh_x = numpy.tanh(0.5 * norm_h / temperature)
    # tanh(x) / |h| -> 1 / (2 T) at zero field
    tanh_by_h = numpy.where(norm_h > 0., tanh_x / norm_safe, 0.5 / temperature)
    spin = -0.5 * tanh_by_h[na] * zeeman_field
    if not flag_jacobian:
        return spin
    direction = zeeman_field / norm_safe[na]
    projector = direction[:, na] * direction[na, :]
    unit = numpy.eye(3).reshape((3, 3) + (1,) * (zeeman_field.ndim - 1))
    sech_2 = 1. - numpy.square(tanh_x)
    jacobian = -0.5 * (tanh_by_h[na, na] * (unit - projector) + (0.5 * sech_2 / temperature)[na, na] * projector)
    return spin, jacobian


def calc_spin_by_mean_field(  # noqa: PLR0915
        calc_spin, zeeman_field, exchange_tensor, temperature, spin_size: float,
        tolerance: float = 1e-10, max_iterations: int = 200):
    """Thermal average <S> of the operator S of an ion in the Zeeman field
    and the molecular field of its neighbours (mean field).

    The neighbours are taken with the same averaged <S> as the ion (a
    uniform induced polarization), and their exchange J_ij S_i.S_j adds the
    field J <S> to the Zeeman field h_Z:

        <S> = calc_spin(h_Z + J <S>, T),

    solved by Newton iterations on the residual G(<S>) = calc_spin(h_Z +
    J <S>) - <S> with the Jacobian (d<S>/dh) J - 1 (d<S>/dh from the model)
    and a line search on |G|. J is the sum of the exchange tensors with the
    neighbours, in K; positive J (antiferromagnetic) lowers <S>. The
    operator S is the one of the model: the effective spin 1/2 of the
    g-tensor, the angular momentum J of the crystal field. Smart, Effective
    field theories of magnetism (1966).

    A ferromagnetic J below the ordering temperature of the mean field has
    unstable solutions too (<S> = 0 in a weak field): a solution where
    (d<S>/dh) J has an eigenvalue above 1 is left along its unstable modes,
    on the side of the lower Zeeman energy, and solved again (at most 3
    times).

    Parameters
    ----------
    calc_spin : callable
        calc_spin(h, T) gives <S> (3, n) of the ion with the energy h.S
        (and its own crystal field) in the field h (3, n) in K, T (n,) in K;
        calc_spin(h, T, flag_jacobian=True) gives also d<S_a>/dh_b
        (3, 3, n) in 1/K.
    zeeman_field : numpy.ndarray
        Zeeman field h_Z = mu_B g B / k_B, shape (3, ...), in K.
    exchange_tensor : numpy.ndarray
        Symmetric tensor J of the molecular field (11, 22, 33, 12, 13, 23)
        in K, shape (6, ...) broadcast with the field.
    temperature : float or numpy.ndarray
        Temperature in K (> 0), broadcast with zeeman_field[0].
    spin_size : float
        Largest |<S>| (1/2 of the effective spin, J of the multiplet): the
        size of the displacement from an unstable solution.
    tolerance : float
        Largest component of the residual G at the end of the iterations.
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
    matrix_j = numpy.broadcast_to(matrix_j, (9,) + numpy.broadcast_shapes(matrix_j.shape[1:], shape))
    matrix_j = numpy.broadcast_to(matrix_j.reshape((9, -1)), (9, n_field)).reshape((3, 3, n_field))
    temperature_flat = numpy.broadcast_to(numpy.asarray(temperature, dtype=float), shape).reshape((-1,))

    def calc_residual(spin, index):
        field = zeeman_flat[:, index] + numpy.einsum("abn,bn->an", matrix_j[:, :, index], spin)
        spin_new, jacobian = calc_spin(field, temperature_flat[index], flag_jacobian=True)
        return spin_new - spin, numpy.einsum("abn,bcn->nac", jacobian, matrix_j[:, :, index])

    def calc_newton_step(residual, jacobian_j):
        return numpy.linalg.solve(jacobian_j - UNIT_MATRIX[na], -residual.transpose()[:, :, na])[:, :, 0].transpose()

    index_all = numpy.arange(n_field)
    spin = calc_spin(zeeman_flat, temperature_flat)
    residual, jacobian_j = calc_residual(spin, index_all)
    step = calc_newton_step(residual, jacobian_j)
    norm_2 = numpy.square(residual).sum(axis=0)
    damping = numpy.ones(n_field)
    n_restart = numpy.zeros(n_field, dtype=int)
    active = index_all[numpy.abs(residual).max(axis=0) >= tolerance]
    for _ in range(max_iterations):
        index_unstable = take_unstable_solutions(index_all, active, n_restart, jacobian_j)
        if index_unstable.size > 0:
            spin[:, index_unstable] += spin_size * take_direction_from_unstable_solution(
                jacobian_j[index_unstable], zeeman_flat[:, index_unstable])
            n_restart[index_unstable] += 1
            residual[:, index_unstable], jacobian_j[index_unstable] = calc_residual(
                spin[:, index_unstable], index_unstable)
            step[:, index_unstable] = calc_newton_step(residual[:, index_unstable], jacobian_j[index_unstable])
            norm_2[index_unstable] = numpy.square(residual[:, index_unstable]).sum(axis=0)
            damping[index_unstable] = 1.
            active = numpy.union1d(active, index_unstable)
        if active.size == 0:
            break
        spin_trial = spin[:, active] + damping[active] * step[:, active]
        residual_trial, jacobian_j_trial = calc_residual(spin_trial, active)
        norm_2_trial = numpy.square(residual_trial).sum(axis=0)
        # line search: half the step while |G| grows (at most 6 times)
        flag_accept = (norm_2_trial < norm_2[active]) | (damping[active] < 1. / 32.)
        accepted = active[flag_accept]
        spin[:, accepted] = spin_trial[:, flag_accept]
        residual[:, accepted] = residual_trial[:, flag_accept]
        jacobian_j[accepted] = jacobian_j_trial[flag_accept]
        norm_2[accepted] = norm_2_trial[flag_accept]
        step[:, accepted] = calc_newton_step(residual[:, accepted], jacobian_j[accepted])
        damping[accepted] = 1.
        damping[active[~flag_accept]] *= 0.5
        active = active[numpy.abs(residual[:, active]).max(axis=0) >= tolerance]
    else:
        warnings.warn(
            "The mean field of the exchange did not converge: check the exchange tensors "
            "(atom_site_exchange) and the temperature.", stacklevel=2)
    return spin.reshape(zeeman_field.shape)


def take_unstable_solutions(index_all, active, n_restart, jacobian_j):
    """Indices of the converged fields, not restarted 3 times, whose
    solution is unstable: (d<S>/dh) J (n, 3, 3) has an eigenvalue above 1.
    The stable ones are not checked again (n_restart set to 3)."""
    index_done = numpy.setdiff1d(index_all, active)
    index_done = index_done[n_restart[index_done] < MAX_RESTARTS]
    if index_done.size == 0:
        return index_done
    flag_unstable = (numpy.linalg.eigvals(jacobian_j[index_done]).real > 1. + 1e-6).any(axis=1)
    n_restart[index_done[~flag_unstable]] = MAX_RESTARTS
    return index_done[flag_unstable]


def take_direction_from_unstable_solution(jacobian_j, zeeman_field):
    """Unit vectors (3, n) to leave unstable solutions: -h_Z projected on
    the unstable modes of (d<S>/dh) J (n, 3, 3) (all directions for an
    isotropic ferromagnet, the axis of an Ising ion), or the strongest mode
    when the field has no component on them."""
    eig_value, eig_vector = numpy.linalg.eig(jacobian_j)
    eig_value, eig_vector = eig_value.real, eig_vector.real
    eig_vector = eig_vector / numpy.sqrt(numpy.square(eig_vector).sum(axis=1, keepdims=True))
    field_norm = numpy.sqrt(numpy.square(zeeman_field).sum(axis=0))
    direction_field = -zeeman_field.transpose() / numpy.where(field_norm > 0., field_norm, 1.)[:, na]
    weight = numpy.einsum("nam,na->nm", eig_vector, direction_field) * (eig_value > 1. + 1e-6)
    direction = numpy.einsum("nam,nm->na", eig_vector, weight)
    norm = numpy.sqrt(numpy.square(direction).sum(axis=1))
    strongest = eig_vector[numpy.arange(eig_value.shape[0]), :, eig_value.argmax(axis=1)]
    direction = numpy.where(
        (norm > 1e-3)[:, na], direction / numpy.where(norm > 1e-3, norm, 1.)[:, na], strongest)
    return direction.transpose()


def calc_moment_by_g_tensor_exchange(
        field, g_tensor, exchange_tensor, temperature, tolerance: float = 1e-10,
        max_iterations: int = 200):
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
