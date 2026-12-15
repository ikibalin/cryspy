"""Moments of the ions induced by the field: g-tensor (with the exchange),
table of moments, the copies of the atoms and their structure factor.

The references are independent of the code: the Curie and Curie-Weiss laws
and the saturation of a spin 1/2, finite differences, and the susceptibility
tensor of the structure factor (calc_sft_ccs) for the linear model.
"""
import numpy
import pytest

import cryspy
from cryspy.numerics.magnetism.induced_moments import calc_axial_rotations, rotate_local_moments
from cryspy.numerics.magnetism.magnetization import (
    EMU_PER_MOL_MU_B,
    calc_magnetization_by_dictionary,
    calc_unit_cell_mass,
)
from cryspy.numerics.magnetism.moment_models import (
    MU_B_PER_K_B,
    calc_moment_by_g_tensor,
    calc_moment_by_g_tensor_exchange,
    calc_moment_by_table,
    calc_spin_by_mean_field,
    calc_spin_by_zeeman_field,
)
from cryspy.numerics.matrix_operations import calc_m_by_q
from cryspy.numerics.scattering.structure_factor_magnetic import (
    calc_bulk_susceptibility_by_dictionary,
    calc_f_m_by_induced_moments_by_dictionary,
    calc_sft_ccs_by_dictionary,
)

G_TENSOR = numpy.array([3.0, 3.0, 6.0, 0.4, 0.1, -0.2])
MATRIX_G = calc_m_by_q(G_TENSOR).reshape(3, 3)

# an invented compound: one magnetic site 2a of P 42/m n m (site symmetry
# m.mm), two copies turned by the 4_2 axis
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

G_LOOP = """
loop_
_atom_site_g_tensor_label
_atom_site_g_tensor_g_type
_atom_site_g_tensor_g_11
_atom_site_g_tensor_g_22
_atom_site_g_tensor_g_33
_atom_site_g_tensor_g_12
_atom_site_g_tensor_g_13
_atom_site_g_tensor_g_23
Yb1 Gani {g_11} {g_22} {g_33} {g_12} 0.3 0.0
"""

CHI_LOOP = """
loop_
_atom_site_susceptibility_label
_atom_site_susceptibility_chi_type
_atom_site_susceptibility_chi_11
_atom_site_susceptibility_chi_22
_atom_site_susceptibility_chi_33
_atom_site_susceptibility_chi_12
_atom_site_susceptibility_chi_13
_atom_site_susceptibility_chi_23
Yb1 Cani {chi_11} {chi_22} {chi_33} {chi_12} 0.0 0.0
"""

INDEX_HKL = numpy.array([[1, 0, 0], [1, 1, 1], [2, 0, 1], [0, 0, 2], [3, 1, 2], [-1, 2, 1]]).transpose()


def take_crystal_dictionary(text: str) -> dict:
    return cryspy.str_to_globaln("global_syn\n" + text).items[0].get_dictionary()


def test_g_tensor_curie_law_in_weak_field():
    field = numpy.array([0.01, 0.02, -0.015])
    temperature = 50.
    moment = calc_moment_by_g_tensor(field[:, numpy.newaxis], G_TENSOR[:, numpy.newaxis], temperature)[0][:, 0]
    # chi = g g mu_B / (4 k_B T); tanh x = x (1 - x^2/3): relative error ~1e-6
    expected = MATRIX_G @ MATRIX_G @ field * MU_B_PER_K_B / (4. * temperature)
    assert numpy.allclose(moment, expected, rtol=1e-5)


def test_g_tensor_saturation_in_strong_field():
    field = numpy.array([0.3, -0.2, 1.])[:, numpy.newaxis] * 1e4
    moment = calc_moment_by_g_tensor(field, G_TENSOR[:, numpy.newaxis], 1.)[0][:, 0]
    direction = MATRIX_G @ field[:, 0]
    assert numpy.allclose(moment, 0.5 * MATRIX_G @ direction / numpy.linalg.norm(direction), rtol=1e-10)


def test_g_tensor_zero_field_gives_zero_moment():
    moment = calc_moment_by_g_tensor(numpy.zeros((3, 1)), G_TENSOR[:, numpy.newaxis], 2., flag_g_tensor=True)
    assert numpy.allclose(moment[0], 0.) and numpy.all(numpy.isfinite(moment[1]["g_tensor"]))


def test_g_tensor_derivative_against_finite_difference():
    field = numpy.array([0.3, 2.0, 1.0])[:, numpy.newaxis]
    temperature = 3.
    derivative = calc_moment_by_g_tensor(field, G_TENSOR[:, numpy.newaxis], temperature, flag_g_tensor=True)[1]
    step = 1e-6
    l_numerical = []
    for i_comp in range(6):
        delta = numpy.zeros(6)
        delta[i_comp] = step
        plus = calc_moment_by_g_tensor(field, (G_TENSOR + delta)[:, numpy.newaxis], temperature)[0]
        minus = calc_moment_by_g_tensor(field, (G_TENSOR - delta)[:, numpy.newaxis], temperature)[0]
        l_numerical.append((plus - minus) / (2. * step))
    # central differences of a smooth function: error ~ step^2
    assert numpy.allclose(numpy.stack(l_numerical, axis=1), derivative["g_tensor"], atol=1e-7)


def test_g_tensor_exchange_without_exchange_is_g_tensor():
    field = numpy.array([[0.01, 0.02, -0.015], [0.3, 2.0, 1.0]]).transpose()
    moment = calc_moment_by_g_tensor(field, G_TENSOR[:, numpy.newaxis], 2.)[0]
    moment_exchange = calc_moment_by_g_tensor_exchange(field, G_TENSOR[:, numpy.newaxis], numpy.zeros((6, 1)), 2.)
    assert numpy.allclose(moment_exchange, moment, rtol=1e-8, atol=1e-14)


@pytest.mark.parametrize("exchange", [8., -8.])
def test_g_tensor_exchange_curie_weiss_law(exchange):
    field = numpy.array([0.01, 0.02, -0.015])
    temperature = 50.
    exchange_tensor = numpy.array([exchange, exchange, exchange, 0., 0., 0.])[:, numpy.newaxis]
    moment = calc_moment_by_g_tensor_exchange(
        field[:, numpy.newaxis], G_TENSOR[:, numpy.newaxis], exchange_tensor, temperature)[:, 0]
    # m = g g mu_B B / (4 (T + J/4)): theta = -J/4
    expected = MATRIX_G @ MATRIX_G @ field * MU_B_PER_K_B / (4. * temperature + exchange)
    assert numpy.allclose(moment, expected, rtol=1e-4)


def test_g_tensor_exchange_is_self_consistent():
    field = numpy.array([0.3, 2.0, 1.0])[:, numpy.newaxis]
    exchange_tensor = numpy.array([20., 15., 30., 2., 1., 0.])
    moment = calc_moment_by_g_tensor_exchange(
        field, G_TENSOR[:, numpy.newaxis], exchange_tensor[:, numpy.newaxis], 2.)[:, 0]
    spin = numpy.linalg.solve(MATRIX_G, moment)
    zeeman_field = calc_m_by_q(exchange_tensor).reshape(3, 3) @ spin - MU_B_PER_K_B * MATRIX_G @ field[:, 0]
    assert numpy.allclose(spin, calc_spin_by_zeeman_field(zeeman_field[:, numpy.newaxis], 2.)[:, 0], atol=1e-9)


def test_jacobian_of_spin_one_half_is_its_derivative():
    zeeman_field = numpy.array([[0.3, 0.2, 1.], [1., 0., 0.05], [-2., 1., 0.3], [0., 0., 0.]]).transpose()
    temperature = numpy.array([2., 0.5, 3., 1.5])
    spin, jacobian = calc_spin_by_zeeman_field(zeeman_field, temperature, flag_jacobian=True)
    assert numpy.allclose(spin, calc_spin_by_zeeman_field(zeeman_field, temperature))
    step = 1e-6
    for i_b in range(3):
        shift = numpy.zeros((3, 1))
        shift[i_b] = step
        column = (calc_spin_by_zeeman_field(zeeman_field + shift, temperature) -
                  calc_spin_by_zeeman_field(zeeman_field - shift, temperature)) / (2. * step)
        assert numpy.allclose(jacobian[:, i_b], column, atol=1e-7)
    # Curie law at zero field: <S> = -h / (4 T)
    assert numpy.allclose(jacobian[:, :, 3], -numpy.eye(3) / (4. * 1.5))


def test_mean_field_below_curie_temperature_takes_the_ordered_solution():
    # a ferromagnetic J = -12 K of a spin 1/2 orders at T_C = |J|/4 = 3 K: at
    # 2 K a weak field h gives |<S>| = 1/2 tanh((12 |<S>| + |h|) / 4) = 0.429,
    # not the unstable <S> = 0 that a secant step would also find
    zeeman_field = 1e-3 * numpy.array([[1., 0., 0.], [0., 1., 1.], [-1., 2., 0.5]]).transpose()
    exchange_tensor = numpy.array([-12., -12., -12., 0., 0., 0.])[:, numpy.newaxis]
    spin = calc_spin_by_mean_field(calc_spin_by_zeeman_field, zeeman_field, exchange_tensor, 2., 0.5)
    size = numpy.sqrt(numpy.square(spin).sum(axis=0))
    size_field = numpy.sqrt(numpy.square(zeeman_field).sum(axis=0))
    assert numpy.allclose(size, 0.5 * numpy.tanh((12. * size + size_field) / 4.), atol=1e-9)
    assert numpy.all(size > 0.42)
    # antiparallel to the Zeeman field, as <S> of the field alone
    cosine = (spin * zeeman_field).sum(axis=0) / size / size_field
    assert numpy.allclose(cosine, -1.)


def test_table_takes_the_nearest_direction():
    table_direction = numpy.array([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]]).transpose()
    table_moment = numpy.array([[0., 0., 2.], [1., 0., 0.], [0., 3., 0.]]).transpose()
    field = numpy.array([[0.1, 0., 2.], [0., 0., 0.], [0., -0.1, 0.05], [5., 1., 0.]]).transpose()
    moment = calc_moment_by_table(field, table_direction, table_moment)
    assert numpy.allclose(moment.transpose(), [[0., 0., 2.], [0., 0., 0.], [0., 0., 2.], [1., 0., 0.]])


def test_axial_rotation_keeps_moments_under_inversion_and_mirror():
    inversion = -numpy.eye(3).reshape(9, 1)
    mirror_z = numpy.diag([1., 1., -1.]).reshape(9, 1)
    axial = calc_axial_rotations(numpy.concatenate([inversion, mirror_z], axis=1))
    moment = numpy.array([0.3, -0.5, 1.2])
    moment_local = numpy.broadcast_to(moment[:, numpy.newaxis, numpy.newaxis, numpy.newaxis], (3, 1, 2, 1))
    rotated = rotate_local_moments(moment_local, axial)[:, 0, :, 0]
    # an axial vector: kept by the inversion, its in-plane part reversed by the mirror
    assert numpy.allclose(rotated[:, 0], moment)
    assert numpy.allclose(rotated[:, 1], [-0.3, 0.5, 1.2])


def test_g_tensor_constraint_of_site_symmetry():
    dict_crystal = take_crystal_dictionary(CRYSTAL + G_LOOP.format(g_11=3.0, g_22=2.0, g_33=1.5, g_12=0.8))
    g_tensor = (dict_crystal["atom_sc_g_tensor"] * dict_crystal["atom_g_tensor"][numpy.newaxis]).sum(axis=1)
    # site m.mm along [110]: g_22 = g_11 (the independent one), g_13 = g_23 = 0
    assert numpy.allclose(g_tensor[:, 0], [3., 3., 1.5, 0.8, 0., 0.])


def test_induced_moments_of_susceptibility_give_tensor_structure_factor():
    dict_crystal = take_crystal_dictionary(CRYSTAL + CHI_LOOP.format(chi_11=0.4, chi_22=0.4, chi_33=0.1, chi_12=0.2))
    field = numpy.array([0.3, -0.5, 1.1])
    sft_ccs = calc_sft_ccs_by_dictionary(dict_crystal, {"index_hkl": INDEX_HKL})[0]
    f_m_tensor = numpy.einsum("ijh,j->ih", sft_ccs.reshape(3, 3, -1), field)
    f_m_moments = calc_f_m_by_induced_moments_by_dictionary(dict_crystal, {}, INDEX_HKL, field, None)[0]
    assert numpy.abs(f_m_tensor).max() > 0.01
    assert numpy.allclose(f_m_moments, f_m_tensor, rtol=1e-12, atol=1e-12)


def test_g_tensor_in_weak_field_is_its_curie_susceptibility():
    g_11, g_33, g_12 = 3.0, 1.5, 0.8
    temperature = 20.
    matrix_g = numpy.array([[g_11, g_12, 0.], [g_12, g_11, 0.], [0., 0., g_33]])
    chi = matrix_g @ matrix_g * MU_B_PER_K_B / (4. * temperature)
    dict_g = take_crystal_dictionary(CRYSTAL + G_LOOP.format(g_11=g_11, g_22=g_11, g_33=g_33, g_12=g_12))
    dict_chi = take_crystal_dictionary(CRYSTAL + CHI_LOOP.format(
        chi_11=chi[0, 0], chi_22=chi[1, 1], chi_33=chi[2, 2], chi_12=chi[0, 1]))
    field = numpy.array([0.003, -0.005, 0.011])
    f_m_g = calc_f_m_by_induced_moments_by_dictionary(dict_g, {}, INDEX_HKL, field, temperature)[0]
    f_m_chi = calc_f_m_by_induced_moments_by_dictionary(dict_chi, {}, INDEX_HKL, field, None)[0]
    # x = mu_B |g B| / (2 k_B T) ~ 1e-3: tanh x / x - 1 ~ 1e-6 of F ~ 1e-4
    assert numpy.allclose(f_m_g, f_m_chi, rtol=1e-5, atol=1e-9)


def test_g_tensor_needs_the_temperature():
    dict_crystal = take_crystal_dictionary(CRYSTAL + G_LOOP.format(g_11=3.0, g_22=3.0, g_33=1.5, g_12=0.8))
    with pytest.raises(ValueError, match="temperature"):
        calc_magnetization_by_dictionary(dict_crystal, numpy.array([[0., 0., 1.]]).transpose(), numpy.nan)


def test_magnetization_of_susceptibility_is_bulk_susceptibility():
    dict_crystal = take_crystal_dictionary(CRYSTAL + CHI_LOOP.format(chi_11=0.4, chi_22=0.4, chi_33=0.1, chi_12=0.2))
    field = numpy.array([[0.3, -0.5, 1.1], [1., 0., 0.]]).transpose()
    magnetization = calc_magnetization_by_dictionary(dict_crystal, field, None)[0]
    chi_bulk = calc_bulk_susceptibility_by_dictionary(dict_crystal, {})[0].reshape(3, 3)
    mass = calc_unit_cell_mass(dict_crystal["atom_type_symbol"], dict_crystal["atom_multiplicity"],
                               dict_crystal["atom_occupancy"])
    # Yb2O4 per cell: 2 x 173.045 + 4 x 15.999
    assert mass == pytest.approx(410.086, abs=0.01)
    assert numpy.allclose(magnetization, EMU_PER_MOL_MU_B / mass * chi_bulk @ field)


def test_g_tensor_magnetization_saturates():
    dict_crystal = take_crystal_dictionary(CRYSTAL + G_LOOP.format(g_11=3.0, g_22=3.0, g_33=1.5, g_12=0.8))
    magnetization = calc_magnetization_by_dictionary(dict_crystal, numpy.array([[0., 0., 1e4]]).transpose(), 1.)[0]
    # two Yb of |g_33|/2 = 0.75 μB along c per cell
    mass = calc_unit_cell_mass(dict_crystal["atom_type_symbol"], dict_crystal["atom_multiplicity"],
                               dict_crystal["atom_occupancy"])
    assert numpy.allclose(magnetization[:, 0], [0., 0., 1.5 * EMU_PER_MOL_MU_B / mass])
