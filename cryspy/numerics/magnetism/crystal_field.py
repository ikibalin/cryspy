"""Moment of a magnetic ion in a magnetic field by its spin Hamiltonian.

The ion is a multiplet of the angular momentum J (the ground multiplet of
a rare-earth ion, or the spin S of a 3d ion), split by the crystal field
given by the Stevens parameters B_n^m (meV) of the Stevens operators
O_n^m, n = 2, 4, 6 and m = -n..n (STEVENS_INDICES), and by the Zeeman term:

    H = sum_nm B_n^m O_n^m + g mu_B J.B

The moment is the thermal average m = -g <J> over all the levels of the
multiplet, so that it holds the excited levels of the crystal field,
unlike the effective spin 1/2 of the g-tensor.

The Stevens operators (calc_stevens_operators) are the polynomials of
Stevens (Proc. Phys. Soc. A 65 (1952) 209) as tabulated by Hutchings
(Solid State Phys. 16 (1964) 227) and Rudowicz and Chung (J. Phys.:
Condens. Matter 16 (2004) 5825): for m > 0
O_n^{±m} = c {P_nm(Jz), J+^m ± J-^m} / 4 with c = 1 for + and -i for -,
O_n^0 = P_n0(Jz).

The model is inspired by PyCrystalField (A. Scheie, J. Appl. Cryst. 54
(2021) 356, https://github.com/asche1/PyCrystalField) and keeps its
operators, units (B_n^m in meV, field in T) and conventions: the
parameters of one program are those of the other (the tests compare the
moments with it). It is written into CrysPy for the speed of a
refinement: the Hamiltonians of all the fields of an experiment (a field
for every reflection, direction of the field in a powder and copy of the
atom) are diagonalized together, 12 (Ho3+) to 28 (Yb3+) times faster than
CFLevels.magnetization field by field for 2000 fields, and no other
package is needed.

The field and the moment are vectors in the axes in which the parameters
are given (local axes of the ion), field in T, moment in μB.
"""
import functools

import numpy
from scipy import constants

from cryspy.numerics.magnetism.moment_models import calc_spin_by_mean_field

na = numpy.newaxis

# (n, m) of the Stevens parameters B_n^m in the order of their arrays (27,)
STEVENS_INDICES = tuple((n, m) for n in (2, 4, 6) for m in range(-n, n + 1))

MU_B_MEV_PER_T = constants.physical_constants["Bohr magneton in eV/T"][0] * 1e3
K_B_MEV_PER_K = constants.physical_constants["Boltzmann constant in eV/K"][0] * 1e3

# fields diagonalized at once: the Hamiltonians of a block take
# N_FIELD_BLOCK (2J+1)^2 complex numbers (90 MB for J = 8)
N_FIELD_BLOCK = 20000


def take_stevens_name(n: int, m: int) -> str:
    """Name of the Stevens parameter B_n^m in CIF and in CrysPy: b_2_0,
    b_2_m2 (m = -2), b_4_3."""
    return f"b_{n:}_{'m' if m < 0 else '':}{abs(m):}"


def take_stevens_polynomial(n: int, m: int, x: float) -> list:
    """Coefficients of the polynomial P_n|m|(Jz) of the Stevens operator
    O_n^m in the ascending powers of Jz, X = J(J+1) given as x (Hutchings
    1964, table VI; Rudowicz and Chung 2004)."""
    m = abs(m)
    d_polynomial = {
        (2, 0): [-x, 0., 3.],
        (2, 1): [0., 1.],
        (2, 2): [1.],
        (4, 0): [3. * x**2 - 6. * x, 0., -30. * x + 25., 0., 35.],
        (4, 1): [0., -3. * x - 1., 0., 7.],
        (4, 2): [-x - 5., 0., 7.],
        (4, 3): [0., 1.],
        (4, 4): [1.],
        (6, 0): [-5. * x**3 + 40. * x**2 - 60. * x, 0., 105. * x**2 - 525. * x + 294., 0.,
                 -315. * x + 735., 0., 231.],
        (6, 1): [0., 5. * x**2 - 10. * x + 12., 0., -30. * x + 15., 0., 33.],
        (6, 2): [x**2 + 10. * x + 102., 0., -18. * x - 123., 0., 33.],
        (6, 3): [0., -3. * x - 59., 0., 11.],
        (6, 4): [-x - 38., 0., 11.],
        (6, 5): [0., 1.],
        (6, 6): [1.],
    }
    return d_polynomial[(n, m)]


def calc_angular_momentum_operators(j_total: float):
    """Operators Jx, Jy, Jz (3, 2J+1, 2J+1), complex, in the basis
    m_J = -J..J, and J+ (2J+1, 2J+1)."""
    n_state = int(round(2. * j_total)) + 1
    m_j = numpy.linspace(-j_total, j_total, n_state)
    j_plus = numpy.diag(numpy.sqrt(j_total * (j_total + 1.) - m_j[:-1] * (m_j[:-1] + 1.)), k=-1).astype(complex)
    j_minus = j_plus.conj().transpose()
    j_operators = numpy.stack([0.5 * (j_plus + j_minus), -0.5j * (j_plus - j_minus),
                               numpy.diag(m_j).astype(complex)], axis=0)
    return j_operators, j_plus


@functools.cache
def calc_stevens_operators(j_total: float):
    """Stevens operators O_n^m of STEVENS_INDICES (27, 2J+1, 2J+1),
    complex Hermitian, in the basis m_J = -J..J, and the operators Jx, Jy,
    Jz (3, 2J+1, 2J+1).

    Parameters
    ----------
    j_total : float
        Angular momentum J of the multiplet (integer or half-integer).
    """
    j_operators, j_plus = calc_angular_momentum_operators(j_total)
    j_minus = j_plus.conj().transpose()
    j_z = j_operators[2]
    x = j_total * (j_total + 1.)
    l_operator = []
    for n, m in STEVENS_INDICES:
        polynomial = sum(coeff * numpy.linalg.matrix_power(j_z, power)
                         for power, coeff in enumerate(take_stevens_polynomial(n, m, x)))
        if m == 0:
            l_operator.append(polynomial)
            continue
        j_plus_m = numpy.linalg.matrix_power(j_plus, abs(m))
        j_minus_m = numpy.linalg.matrix_power(j_minus, abs(m))
        factor: complex
        if m > 0:
            ladder, factor = j_plus_m + j_minus_m, 0.25
        else:
            ladder, factor = j_plus_m - j_minus_m, -0.25j
        l_operator.append(factor * (polynomial @ ladder + ladder @ polynomial))
    return numpy.stack(l_operator, axis=0), j_operators


def calc_angular_momentum_by_crystal_field(zeeman_field, j_total: float, stevens_parameters, temperature,  # noqa: PLR0913
                                           flag_jacobian: bool = False):
    """Thermal average <J> of the multiplet J in its crystal field and the
    field h of the energy k_B h.J.

    Parameters
    ----------
    zeeman_field : numpy.ndarray
        Field h in K, shape (3, ...), in the axes of the parameters
        (g mu_B B / k_B for the magnetic field B).
    j_total : float
        Angular momentum J of the multiplet (J of a rare-earth ion, S of a
        3d ion).
    stevens_parameters : numpy.ndarray
        Stevens parameters B_n^m in meV, shape (27,), in the order of
        STEVENS_INDICES.
    temperature : float or numpy.ndarray
        Temperature in K (> 0), broadcastable to zeeman_field.shape[1:].
    flag_jacobian : bool
        Give also the Jacobian d<J_a>/dh_b.

    Returns
    -------
    numpy.ndarray or tuple
        <J>, shape of zeeman_field; with flag_jacobian, also d<J_a>/dh_b in
        1/K, shape (3, 3) + zeeman_field.shape[1:].

    Notes
    -----
    The thermal average counts the levels from the lowest one, so that a
    temperature much below the splitting gives the ground state. The
    Jacobian is the linear response in the levels E_k and states |k> of the
    same diagonalization (van Vleck):

        d<A>/dh_b = k_B (sum_kl A_kl B_lk F_kl + <A><B> / (k_B T)),

    B = J_b, F_kl = (w_k - w_l) / (E_k - E_l), and -w_k / (k_B T) for
    degenerate levels.
    """
    stevens_operators, j_operators = calc_stevens_operators(float(j_total))
    hamiltonian_cef = numpy.tensordot(numpy.asarray(stevens_parameters, dtype=float), stevens_operators, axes=(0, 0))
    shape = zeeman_field.shape[1:]
    field_flat = K_B_MEV_PER_K * numpy.asarray(zeeman_field, dtype=float).reshape((3, -1))
    temperature_flat = numpy.broadcast_to(numpy.asarray(temperature, dtype=float), shape).reshape((-1,))
    j_mean = numpy.zeros(field_flat.shape, dtype=float)
    jacobian = numpy.zeros((3, 3, field_flat.shape[1]), dtype=float) if flag_jacobian else None
    # J_a^T as columns: sum_ij rho_ij J_a,ji
    j_operators_t = j_operators.transpose(0, 2, 1).reshape((3, -1)).transpose()
    for i_start in range(0, field_flat[0].size, N_FIELD_BLOCK):
        block = slice(i_start, i_start + N_FIELD_BLOCK)
        hamiltonian = hamiltonian_cef[na] + numpy.tensordot(field_flat[:, block].transpose(), j_operators,
                                                             axes=(1, 0))
        energy, vectors = numpy.linalg.eigh(hamiltonian)
        beta = 1. / (K_B_MEV_PER_K * temperature_flat[block])
        weight = numpy.exp(-(energy - energy[:, :1]) * beta[:, na])
        weight = weight / weight.sum(axis=1)[:, na]
        if jacobian is None:
            # <J_a> = Tr(rho J_a) with the density matrix rho = V w V^+: two
            # matrix products, 4 times faster than <k|J_a|k> of every level k
            density = (vectors * weight[:, na, :]) @ vectors.conj().transpose(0, 2, 1)
            j_mean[:, block] = (density.reshape((density.shape[0], -1)) @ j_operators_t).real.transpose()
        else:
            j_mean[:, block], jacobian[:, :, block] = calc_linear_response(
                vectors, energy, weight, beta, j_operators)
    if jacobian is not None:
        return j_mean.reshape(zeeman_field.shape), jacobian.reshape((3, 3) + shape)
    return j_mean.reshape(zeeman_field.shape)


def calc_linear_response(vectors, energy, weight, beta, j_operators):
    """<J_a> (3, n) and d<J_a>/dh_b (3, 3, n) in 1/K of the levels (n, d)
    and states (n, d, d) of H = H_CEF + k_B h.J with the Boltzmann weights
    w (n, d) at 1 / (k_B T) = beta (n,) in 1/meV."""
    # J_a in the basis of the states: <k|J_a|l>, (3, n, d, d)
    j_states = vectors.conj().transpose(0, 2, 1)[na] @ j_operators[:, na] @ vectors[na]
    j_mean = numpy.einsum("ank,nk->an", j_states.diagonal(axis1=2, axis2=3).real, weight)
    energy_difference = energy[:, :, na] - energy[:, na, :]
    # levels closer than 1e-9 k_B T are degenerate: the limit -beta w
    flag_degenerate = numpy.abs(energy_difference) * beta[:, na, na] < 1e-9
    factor = numpy.where(
        flag_degenerate, -0.5 * beta[:, na, na] * (weight[:, :, na] + weight[:, na, :]),
        (weight[:, :, na] - weight[:, na, :]) / numpy.where(flag_degenerate, 1., energy_difference))
    # sum_kl A_kl B_lk F_kl, B_lk = conj(B_kl) for Hermitian B
    response = numpy.einsum("ankl,bnkl,nkl->abn", j_states, j_states.conj(), factor).real
    jacobian = K_B_MEV_PER_K * (response + beta[na, na] * j_mean[:, na] * j_mean[na, :])
    return j_mean, jacobian


def calc_moment_by_crystal_field(field, j_total: float, g_factor: float, stevens_parameters, temperature,
                                 exchange_tensor=None):
    """Thermal average of the moment of an ion with a spin Hamiltonian.

    The crystal field, the Zeeman term g mu_B J.B and, with exchange_tensor,
    the molecular field J_ex <J>.J of the neighbours (mean field,
    moment_models.calc_spin_by_mean_field) act on the multiplet J;
    m = -g <J>. In a weak field and without the crystal field the
    exchange gives the Curie-Weiss law with theta = -J_ex J(J+1)/3.

    Parameters
    ----------
    field : numpy.ndarray
        Magnetic field in T, shape (3, ...), in the axes of the parameters.
    j_total : float
        Angular momentum J of the multiplet (J of a rare-earth ion, S of a
        3d ion).
    g_factor : float
        Lande factor g_J (g of a 3d ion).
    stevens_parameters : numpy.ndarray
        Stevens parameters B_n^m in meV, shape (27,), in the order of
        STEVENS_INDICES.
    temperature : float or numpy.ndarray
        Temperature in K (> 0), broadcastable to field.shape[1:].
    exchange_tensor : numpy.ndarray, optional
        Symmetric tensor J_ex of the molecular field (11, 22, 33, 12, 13,
        23) in K, shape (6,), in the axes of the parameters; None without
        exchange.

    Returns
    -------
    numpy.ndarray
        Moment -g <J> in μB, shape of field.

    Notes
    -----
    The derivatives are not given: the parameters are refined by numerical
    derivatives of chi_sq.
    """
    zeeman_field = g_factor * MU_B_MEV_PER_T / K_B_MEV_PER_K * numpy.asarray(field, dtype=float)

    def calc_angular_momentum(zeeman_field_total, temperature_field, flag_jacobian: bool = False):
        return calc_angular_momentum_by_crystal_field(
            zeeman_field_total, j_total, stevens_parameters, temperature_field, flag_jacobian=flag_jacobian)

    if exchange_tensor is None:
        j_mean = calc_angular_momentum(zeeman_field, temperature)
    else:
        temperature_field = numpy.broadcast_to(numpy.asarray(temperature, dtype=float), field.shape[1:])
        exchange_field = numpy.asarray(exchange_tensor, dtype=float).reshape((6,) + (1,) * (field.ndim - 1))
        j_mean = calc_spin_by_mean_field(calc_angular_momentum, zeeman_field, exchange_field, temperature_field,
                                         float(j_total))
    return -g_factor * j_mean
