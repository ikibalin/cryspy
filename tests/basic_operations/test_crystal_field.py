"""Spin Hamiltonian of an ion: Stevens operators, crystal field and Zeeman
term, and the moments it gives to the atoms of a crystal.

The references are independent of the code: the closed forms of the
Stevens operators, the Brillouin function of the free ion, the free-ion
moments of the tables, and moments calculated with PyCrystalField 2.4.1
(CFLevels.magnetization) for invented parameters.
"""
import warnings

import numpy
import pytest

import cryspy
from cryspy.numerics.knowledge_tables import take_magnetic_ions, take_multiplet_of_ion
from cryspy.numerics.magnetism.crystal_field import (
    K_B_MEV_PER_K,
    MU_B_MEV_PER_T,
    STEVENS_INDICES,
    calc_angular_momentum_operators,
    calc_moment_by_crystal_field,
    calc_stevens_operators,
)
from cryspy.numerics.magnetism.induced_moments import calc_moments_by_crystal_field_by_dictionary
from cryspy.numerics.magnetism.magnetization import (
    EMU_PER_MOL_MU_B,
    calc_magnetization_by_dictionary,
    calc_unit_cell_mass,
)

# invented Stevens parameters (meV) of the PyCrystalField references
INVENTED_PARAMETERS = {(2, 0): -0.3, (2, 1): 0.04, (2, -2): 0.02, (4, 0): 0.002, (4, 3): 0.05,
                       (4, -4): 0.004, (6, 0): 1e-5, (6, 3): -2e-4, (6, 6): 3e-4, (6, -5): 5e-5}
FIELDS = numpy.array([[1., 0., 0.], [0., 2., 0.], [0., 0., 3.], [1., -1., 2.]]).transpose()
# -CFLevels.magnetization(ion, T, field) of PyCrystalField 2.4.1, μB, rows = FIELDS
REFERENCE_MOMENTS = {
    ("Yb3+", 2.): [[0.18876987, -0.01245588, -0.19659735], [-0.02452157, 0.33965374, 0.06789067],
                   [-0.1522643, 0.02577999, 3.8164454], [-0.02420144, -0.09806088, 3.72213965]],
    ("Yb3+", 20.): [[0.08181773, -0.0036826, -0.014159], [-0.00733784, 0.15702429, 0.00376583],
                    [-0.0404555, 0.00536937, 1.33423327], [0.05716694, -0.07815463, 0.89537213]],
    ("Ho3+", 2.): [[0.48493593, -0.20551754, -0.06901494], [-0.40734624, 0.73150874, 0.1903249],
                   [-0.2048005, 0.28473873, 0.90920521], [0.55091511, -0.38113097, 0.4455231]],
    ("Ho3+", 20.): [[0.47622524, -0.19911729, -0.0669168], [-0.39495918, 0.71858805, 0.18557367],
                    [-0.19864157, 0.27751448, 0.90461702], [0.54013782, -0.37305779, 0.44686871]],
}

CRYSTAL = """
data_syn
_cell_length_a 4.60
_cell_length_b 4.60
_cell_length_c 3.10
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_space_group_name_H-M_ref "P 42/m n m"
_space_group_IT_coordinate_system_code 1
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_adp_type
_atom_site_B_iso_or_equiv
Yb1 Yb3+ 0.0 0.0 0.0 1.0 Biso 0.3
O1 O2- 0.3 0.3 0.0 1.0 Biso 0.5
loop_
_atom_site_scat_label
_atom_site_scat_Lande
_atom_site_scat_kappa
Yb1 1.14 1.0
"""

CEF_LOOP = """
loop_
_atom_site_crystal_field_label
_atom_site_crystal_field_ion
_atom_site_crystal_field_b_2_0
_atom_site_crystal_field_b_4_0
Yb1 Yb3+ {b_2_0} {b_4_0}
"""


def take_parameters(d_parameter: dict):
    parameters = numpy.zeros(len(STEVENS_INDICES))
    for key, value in d_parameter.items():
        parameters[STEVENS_INDICES.index(key)] = value
    return parameters


def calc_brillouin(j_total, x):
    a, b = (2. * j_total + 1.) / (2. * j_total), 1. / (2. * j_total)
    return a / numpy.tanh(a * x) - b / numpy.tanh(b * x)


@pytest.mark.parametrize("j_total", [0.5, 1., 2.5, 3.5, 6., 8.])
def test_stevens_operators_closed_forms(j_total):
    operators, j_operators = calc_stevens_operators(j_total)
    j_z = j_operators[2]
    j_plus = calc_angular_momentum_operators(j_total)[1]
    j_minus = j_plus.conj().transpose()
    x = j_total * (j_total + 1.)
    identity = numpy.eye(j_z.shape[0])
    o_2_0 = operators[STEVENS_INDICES.index((2, 0))]
    assert numpy.allclose(o_2_0, 3. * j_z @ j_z - x * identity)
    for n in (2, 4, 6):
        o_n_n = operators[STEVENS_INDICES.index((n, n))]
        assert numpy.allclose(o_n_n, 0.5 * (numpy.linalg.matrix_power(j_plus, n)
                                            + numpy.linalg.matrix_power(j_minus, n)))
    # Hermitian and traceless
    assert numpy.allclose(operators, operators.conj().transpose(0, 2, 1))
    assert numpy.allclose(numpy.trace(operators, axis1=1, axis2=2), 0.)
    # [Jx, Jy] = i Jz
    commutator = j_operators[0] @ j_operators[1] - j_operators[1] @ j_operators[0]
    assert numpy.allclose(commutator, 1j * j_z)


@pytest.mark.parametrize("ion, temperature", list(REFERENCE_MOMENTS))
def test_moment_is_the_one_of_pycrystalfield(ion, temperature):
    j_total, g_factor = take_multiplet_of_ion(ion)
    moment = calc_moment_by_crystal_field(FIELDS, j_total, g_factor, take_parameters(INVENTED_PARAMETERS),
                                          temperature)[0]
    # PyCrystalField takes older values of mu_B and k_B (relative 1e-7)
    assert numpy.allclose(moment.transpose(), REFERENCE_MOMENTS[(ion, temperature)], atol=1e-5)


@pytest.mark.parametrize("j_total, g_factor", [(3.5, 8. / 7.), (8., 1.25), (1., 2.)])
def test_free_ion_gives_brillouin_function(j_total, g_factor):
    temperature = 3.
    field_value = numpy.array([0.2, 1., 5., 20.])
    direction = numpy.array([0.3, -0.5, 0.8]) / numpy.sqrt(0.98)
    field = direction[:, numpy.newaxis] * field_value
    moment = calc_moment_by_crystal_field(field, j_total, g_factor, numpy.zeros(27), temperature)[0]
    x = g_factor * MU_B_MEV_PER_T * j_total * field_value / (K_B_MEV_PER_K * temperature)
    assert numpy.allclose(moment, direction[:, numpy.newaxis] * g_factor * j_total * calc_brillouin(j_total, x))


def test_multiplets_of_the_tables_of_ions():
    for ion, d_ion in take_magnetic_ions().items():
        if d_ion["file"] == "magnetic_ions_4f.md" and d_ion["moment"] > 0.:
            j_total, g_factor = take_multiplet_of_ion(ion)
            assert g_factor * j_total == pytest.approx(d_ion["moment"], abs=0.01), ion
    assert take_multiplet_of_ion("Ho3+") == (8., 1.25)
    assert take_multiplet_of_ion("Ni2+") == (1., 2.)
    with pytest.raises(ValueError, match="not known"):
        take_multiplet_of_ion("U4+")
    with pytest.raises(ValueError, match="no moment"):
        take_multiplet_of_ion("Ce4+")


def test_local_axes_turn_the_field_and_the_moment():
    """Parameters given in axes turned by R act on the field R H and give
    the moment R^T m(R H)."""
    parameters = take_parameters(INVENTED_PARAMETERS)
    angle = 0.7
    rotation = numpy.array([[numpy.cos(angle), numpy.sin(angle), 0.], [-numpy.sin(angle), numpy.cos(angle), 0.],
                            [0., 0., 1.]]) @ numpy.array([[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]])
    dict_crystal = {"atom_cef_index": numpy.array([0]), "atom_cef_j": numpy.array([3.5]),
                    "atom_cef_g": numpy.array([8. / 7.]), "atom_cef_parameters": parameters[:, numpy.newaxis],
                    "atom_cef_axes": rotation.reshape((9, 1))}
    field_local = FIELDS[:, :, numpy.newaxis]
    moment = calc_moments_by_crystal_field_by_dictionary(dict_crystal, field_local, 2.)[0][:, :, 0, 0]
    moment_axes = calc_moment_by_crystal_field(rotation @ FIELDS, 3.5, 8. / 7., parameters, 2.)[0]
    assert numpy.allclose(moment, rotation.transpose() @ moment_axes)


def test_magnetization_of_free_ions_in_the_crystal():
    dict_crystal = cryspy.str_to_globaln(
        "global_syn\n" + CRYSTAL + CEF_LOOP.format(b_2_0=0., b_4_0=0.)).items[0].get_dictionary()
    temperature = numpy.array([2., 10.])
    field = numpy.array([[0., 0., 3.], [2., 1., 0.]]).transpose()
    magnetization = calc_magnetization_by_dictionary(dict_crystal, field, temperature)[0]
    mass = calc_unit_cell_mass(dict_crystal["atom_type_symbol"], dict_crystal["atom_multiplicity"],
                               dict_crystal["atom_occupancy"])
    field_value = numpy.linalg.norm(field, axis=0)
    x = 8. / 7. * MU_B_MEV_PER_T * 3.5 * field_value / (K_B_MEV_PER_K * temperature)
    # two Yb per cell
    expected = 2. * 4. * calc_brillouin(3.5, x) * field / field_value * EMU_PER_MOL_MU_B / mass
    assert numpy.allclose(magnetization, expected)


def test_crystal_field_needs_the_temperature():
    dict_crystal = cryspy.str_to_globaln(
        "global_syn\n" + CRYSTAL + CEF_LOOP.format(b_2_0=-0.3, b_4_0=0.002)).items[0].get_dictionary()
    with pytest.raises(ValueError, match="crystal field need the temperature"):
        calc_magnetization_by_dictionary(dict_crystal, numpy.array([[0., 0., 1.]]).transpose(), None)


@pytest.mark.parametrize("exchange", [-1.5, 2.])
def test_exchange_of_free_multiplet_gives_curie_weiss_law(exchange):
    """Mean field of a free multiplet in a weak field: m = C B / (T - theta)
    with theta = -J_ex J(J+1)/3 (ferromagnetic J_ex < 0 raises it)."""
    j_total, g_factor, temperature = 3.5, 8. / 7., 30.
    field = numpy.array([[0., 0., 1e-3]]).transpose()
    moment = calc_moment_by_crystal_field(field, j_total, g_factor, numpy.zeros(27), temperature,
                                          exchange_tensor=numpy.array([exchange, exchange, exchange, 0., 0., 0.]))[0]
    curie = g_factor**2 * MU_B_MEV_PER_T * j_total * (j_total + 1.) / (3. * K_B_MEV_PER_K)
    theta = -exchange * j_total * (j_total + 1.) / 3.
    assert moment[2, 0] == pytest.approx(curie * 1e-3 / (temperature - theta), rel=1e-5)


def test_exchange_is_self_consistent_in_the_crystal_field():
    """<J> = <J>(h_Z + J_ex <J>) at the solution, with the crystal field."""
    from cryspy.numerics.magnetism.crystal_field import calc_angular_momentum_by_crystal_field
    j_total, g_factor, temperature = 3.5, 8. / 7., 4.
    parameters = take_parameters(INVENTED_PARAMETERS)
    exchange = numpy.array([1.2, 0.8, 1.0, 0.1, 0., -0.2])
    moment = calc_moment_by_crystal_field(FIELDS, j_total, g_factor, parameters, temperature,
                                          exchange_tensor=exchange)[0]
    j_mean = -moment / g_factor
    matrix_j = numpy.array([[1.2, 0.1, 0.], [0.1, 0.8, -0.2], [0., -0.2, 1.0]])
    zeeman_field = g_factor * MU_B_MEV_PER_T / K_B_MEV_PER_K * FIELDS
    j_again = calc_angular_momentum_by_crystal_field(zeeman_field + matrix_j @ j_mean, j_total, parameters,
                                                     temperature)[0]
    assert numpy.allclose(j_again, j_mean, atol=1e-8)
    without = calc_moment_by_crystal_field(FIELDS, j_total, g_factor, parameters, temperature)[0]
    # the antiferromagnetic exchange lowers the moments
    assert numpy.all(numpy.linalg.norm(moment, axis=0) < numpy.linalg.norm(without, axis=0))


def calc_jacobian_by_finite_differences(calc_spin, field, temperature, step=1e-5):
    """Central differences d<S_a>/dh_b (3, 3, n)."""
    columns = []
    for i_b in range(3):
        shift = numpy.zeros((3, 1))
        shift[i_b] = step
        columns.append((calc_spin(field + shift, temperature) - calc_spin(field - shift, temperature)) / (2. * step))
    return numpy.stack(columns, axis=1)


@pytest.mark.parametrize(("j_total", "d_parameter", "temperature"), [
    (8., None, 2.),  # the Ising Ho3+ (set below)
    (3.5, INVENTED_PARAMETERS, 4.),
    (3.5, {}, 3.),  # free ion: degenerate levels at zero field
])
def test_jacobian_of_crystal_field_is_its_derivative(j_total, d_parameter, temperature):
    from cryspy.numerics.magnetism.crystal_field import calc_angular_momentum_by_crystal_field
    parameters = take_parameters(ISING_PARAMETERS if d_parameter is None else d_parameter)
    field = numpy.array([[0.3, 0.2, 1.], [1., 0., 0.05], [-2., 1., 0.3], [0., 0., 0.]]).transpose()
    j_mean, dder = calc_angular_momentum_by_crystal_field(field, j_total, parameters, temperature,
                                                          flag_zeeman_field=True)
    jacobian = dder["zeeman_field"]
    assert numpy.allclose(j_mean, calc_angular_momentum_by_crystal_field(field, j_total, parameters, temperature)[0],
                          atol=1e-12)
    expected = calc_jacobian_by_finite_differences(
        lambda h, t: calc_angular_momentum_by_crystal_field(h, j_total, parameters, t)[0], field, temperature)
    assert numpy.allclose(jacobian, expected, rtol=1e-5, atol=1e-7)
    if not d_parameter and d_parameter is not None:
        # Curie law of the free ion at zero field: <J> = -J(J+1) h / (3 T)
        assert numpy.allclose(jacobian[:, :, 3], -j_total * (j_total + 1.) / (3. * temperature) * numpy.eye(3))


# an Ising doublet of Ho3+ (J = 8, <J_z> close to 8 along z): the
# susceptibility along z is about 64/T, across z almost nothing
ISING_PARAMETERS = {(2, 0): -0.076, (4, 0): -1.1e-3, (4, 3): 8.0e-3, (6, 0): -6.0e-6, (6, 3): -9.0e-5,
                    (6, 6): -1.0e-4}
ISING_FIELDS = numpy.array([[0.3, 0.2, 1.], [1., 0., 0.05], [-0.5, 1., 0.3], [0.1, -0.2, -0.4],
                            [2., 1., -1.]]).transpose()


def calc_ising_residual(exchange: float, temperature: float):
    """<J> of the Ising Ho3+ with an isotropic exchange, its residual of
    the mean field and the largest eigenvalue of (d<J>/dh) J_ex."""
    from cryspy.numerics.magnetism.crystal_field import calc_angular_momentum_by_crystal_field
    parameters = take_parameters(ISING_PARAMETERS)
    g_factor = 1.25
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        moment = calc_moment_by_crystal_field(ISING_FIELDS, 8., g_factor, parameters, temperature,
                                              exchange_tensor=numpy.array([exchange] * 3 + [0.] * 3))[0]
    j_mean = -moment / g_factor
    field = g_factor * MU_B_MEV_PER_T / K_B_MEV_PER_K * ISING_FIELDS + exchange * j_mean
    j_again, dder = calc_angular_momentum_by_crystal_field(field, 8., parameters, temperature,
                                                           flag_zeeman_field=True)
    jacobian = dder["zeeman_field"]
    eigenvalues = numpy.linalg.eigvals(exchange * jacobian.transpose(2, 0, 1)).real
    return j_mean, j_again - j_mean, eigenvalues.max()


@pytest.mark.parametrize(("exchange", "temperature"), [(0.3, 2.), (1., 2.), (2., 5.)])
def test_exchange_of_ising_ion_converges_for_antiferromagnet(exchange, temperature):
    """An antiferromagnetic J_ex chi of 10 to 30 along the Ising axis and
    almost 0 across it: a scalar step per field did not converge."""
    j_mean, residual, _ = calc_ising_residual(exchange, temperature)
    assert numpy.abs(residual).max() < 1e-9
    # the exchange lowers the moments below the ones without it
    j_free, _, _ = calc_ising_residual(0., temperature)
    assert numpy.all(numpy.linalg.norm(j_mean, axis=0) < numpy.linalg.norm(j_free, axis=0))


def test_exchange_of_ising_ion_takes_stable_ordered_solution():
    """Below the ordering temperature of a ferromagnetic J_ex every field
    gives the ordered (stable) solution along the Ising axis, not the
    unstable small <J>."""
    j_mean, residual, eigenvalue_max = calc_ising_residual(-0.13, 5.)
    assert numpy.abs(residual).max() < 1e-9
    assert eigenvalue_max < 1.
    assert numpy.all(numpy.linalg.norm(j_mean, axis=0) > 5.)


EXCHANGE_LOOP = """
loop_
_atom_site_exchange_label
_atom_site_exchange_J_type
_atom_site_exchange_J_11
{label} Jiso {exchange}
"""


def test_exchange_of_crystal_field_in_the_crystal():
    """Free ions with an isotropic exchange: the magnetization in a weak field
    follows the Curie-Weiss law of the multiplet J = 7/2 of Yb3+."""
    exchange, temperature = 2., 20.
    dict_crystal = cryspy.str_to_globaln(
        "global_syn\n" + CRYSTAL + CEF_LOOP.format(b_2_0=0., b_4_0=0.)
        + EXCHANGE_LOOP.format(label="Yb1", exchange=exchange)).items[0].get_dictionary()
    field = numpy.array([[0., 0., 1e-3]]).transpose()
    magnetization = calc_magnetization_by_dictionary(dict_crystal, field, temperature)[0]
    mass = calc_unit_cell_mass(dict_crystal["atom_type_symbol"], dict_crystal["atom_multiplicity"],
                               dict_crystal["atom_occupancy"])
    curie = (8. / 7.)**2 * MU_B_MEV_PER_T * 3.5 * 4.5 / (3. * K_B_MEV_PER_K)
    theta = -exchange * 3.5 * 4.5 / 3.
    expected = 2. * curie * 1e-3 / (temperature - theta) * EMU_PER_MOL_MU_B / mass
    assert magnetization[2, 0] == pytest.approx(expected, rel=1e-5)


def test_exchange_needs_a_model_of_the_atom():
    text = "global_syn\n" + CRYSTAL + EXCHANGE_LOOP.format(label="Yb1", exchange=1.) + """
loop_
_atom_site_susceptibility_label
_atom_site_susceptibility_chi_type
_atom_site_susceptibility_chi_11
Yb1 Ciso 0.1
"""
    dict_crystal = cryspy.str_to_globaln(text).items[0].get_dictionary()
    dict_crystal["atom_cef_index"] = numpy.zeros((0,), dtype=int)
    with pytest.raises(ValueError, match="g-tensor or the crystal field"):
        calc_moments_by_crystal_field_by_dictionary(dict_crystal, FIELDS[:, :, numpy.newaxis], 2.)


def calc_stevens_derivatives_by_finite_differences(calc_moment, parameters, index_parameter, relative_step=1e-4):
    """Central differences dm/dB_n^m (3, n_parameter, n) of the parameters
    index_parameter.

    The step is relative to the parameter, and B_6^6 of the Ising Ho3+ is
    6e-6 meV: with a relative step 1e-6 (6e-12 meV) the rounding of the
    moment made half of the tolerance 1e-5 of the derivatives, and more
    with another BLAS (CI). With 1e-4 the rounding and the truncation
    error (the step squared) are both below 1 % of it."""
    l_derivative = []
    for i_parameter in index_parameter:
        step = relative_step * abs(parameters[i_parameter])
        shift = numpy.zeros_like(parameters)
        shift[i_parameter] = step
        l_derivative.append((calc_moment(parameters + shift) - calc_moment(parameters - shift)) / (2. * step))
    return numpy.stack(l_derivative, axis=1)


@pytest.mark.parametrize(("exchange", "temperature"), [
    (None, 2.),
    (None, 20.),
    # antiferromagnetic and anisotropic
    (numpy.array([0.3, 0.1, 0.5, 0.05, 0., -0.02]), 2.),
    # ferromagnetic below the ordering temperature: the ordered solution
    (numpy.array([-0.13, -0.13, -0.13, 0., 0., 0.]), 5.),
])
def test_stevens_derivatives_of_moment_are_its_derivatives(exchange, temperature):
    """dm/dB_n^m by the linear response of the levels (and of the mean
    field) against central differences, for the Ising Ho3+; the parameters
    not asked have zero derivatives."""
    parameters = take_parameters(ISING_PARAMETERS)
    flags = parameters != 0.
    index_parameter = numpy.flatnonzero(flags)

    def calc_moment(stevens_parameters):
        return calc_moment_by_crystal_field(ISING_FIELDS, 8., 1.25, stevens_parameters, temperature,
                                            exchange_tensor=exchange)[0]

    moment, dder = calc_moment_by_crystal_field(ISING_FIELDS, 8., 1.25, parameters, temperature,
                                                exchange_tensor=exchange, flag_stevens_parameters=flags)
    assert numpy.allclose(moment, calc_moment(parameters), atol=1e-9)
    expected = calc_stevens_derivatives_by_finite_differences(calc_moment, parameters, index_parameter)
    derivative = dder["stevens_parameters"]
    assert derivative.shape == (3, 27, ISING_FIELDS.shape[1])
    # central differences of a relative step 1e-4: errors below 1e-7 relative
    assert numpy.allclose(derivative[:, index_parameter], expected, rtol=1e-5, atol=1e-5 * numpy.abs(expected).max())
    assert numpy.all(derivative[:, ~flags] == 0.)


def test_stevens_derivatives_of_magnetization_of_the_crystal():
    """d magnetization / dB_n^m of the crystal (the copies of Yb1 turned by
    the symmetry, two per cell) against central differences."""
    dict_crystal = cryspy.str_to_globaln(
        "global_syn\n" + CRYSTAL + CEF_LOOP.format(b_2_0=-0.3, b_4_0=0.002)).items[0].get_dictionary()
    dict_crystal["flags_atom_cef_parameters"] = dict_crystal["atom_cef_parameters"] != 0.
    field = numpy.array([[0.3, 0.2, 1.], [2., 1., -0.5]]).transpose()
    temperature = numpy.array([2., 10.])
    magnetization, dder = calc_magnetization_by_dictionary(dict_crystal, field, temperature,
                                                           flag_atom_cef_parameters=True)
    parameters = dict_crystal["atom_cef_parameters"][:, 0].copy()

    def calc_magnetization(stevens_parameters):
        dict_crystal["atom_cef_parameters"] = stevens_parameters[:, numpy.newaxis]
        return calc_magnetization_by_dictionary(dict_crystal, field, temperature)[0]

    index_parameter = numpy.flatnonzero(parameters)
    expected = calc_stevens_derivatives_by_finite_differences(calc_magnetization, parameters, index_parameter)
    derivative = dder["atom_cef_parameters"]
    assert derivative.shape == (3, 2, 27, 1)
    assert numpy.allclose(derivative[:, :, index_parameter, 0], expected.transpose(0, 2, 1), rtol=1e-5,
                          atol=1e-5 * numpy.abs(expected).max())
    assert numpy.allclose(magnetization, calc_magnetization(parameters))


def test_equal_fields_are_calculated_once_with_the_same_moments():
    """calc_induced_moments_by_dictionary merges bitwise equal fields (the
    field of a single crystal at every reflection) but not equal fields at
    different temperatures; the moments are those of one field at a time."""
    from cryspy.numerics.magnetism import crystal_field
    from cryspy.numerics.magnetism.induced_moments import (
        calc_induced_moments_by_dictionary,
        take_distinct_fields,
    )
    parameters = take_parameters(INVENTED_PARAMETERS)
    dict_crystal = {"atom_cef_index": numpy.array([0]), "atom_cef_j": numpy.array([3.5]),
                    "atom_cef_g": numpy.array([8. / 7.]), "atom_cef_parameters": parameters[:, numpy.newaxis],
                    "atom_cef_axes": numpy.eye(3).reshape((9, 1)),
                    "flags_atom_cef_parameters": (parameters != 0.)[:, numpy.newaxis]}
    rotations = numpy.stack([numpy.eye(3).reshape(9), numpy.diag([-1., -1., 1.]).reshape(9)], axis=1)
    field = FIELDS[:, [0, 1, 0, 0, 2, 1]]
    temperature = numpy.array([2., 2., 2., 5., 2., 2.])
    index_inverse, field_distinct, temperature_distinct = take_distinct_fields(field, temperature)
    assert field_distinct.shape[1] == 4 and numpy.array_equal(field_distinct[:, index_inverse], field)
    assert numpy.array_equal(temperature_distinct[index_inverse], temperature)
    n_call = []
    calc = crystal_field.calc_angular_momentum_by_crystal_field

    def counted(zeeman_field, *args, **kwargs):
        n_call.append(zeeman_field[0].size)
        return calc(zeeman_field, *args, **kwargs)

    crystal_field.calc_angular_momentum_by_crystal_field = counted
    try:
        moment, dder = calc_induced_moments_by_dictionary(dict_crystal, field, temperature, rotations,
                                                          flag_atom_cef_parameters=True)
    finally:
        crystal_field.calc_angular_momentum_by_crystal_field = calc
    # 4 distinct fields x 2 symmetry elements
    assert n_call == [8]
    for i_field in range(field.shape[1]):
        moment_one, dder_one = calc_induced_moments_by_dictionary(
            dict_crystal, field[:, i_field:i_field + 1], temperature[i_field:i_field + 1], rotations,
            flag_atom_cef_parameters=True)
        assert numpy.array_equal(moment[:, i_field], moment_one[:, 0])
        assert numpy.array_equal(dder["atom_cef_parameters"][:, i_field], dder_one["atom_cef_parameters"][:, 0])
