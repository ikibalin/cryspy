"""Refinement of the models of the moments induced by the field (g-tensor
with the exchange, table of moments) against synthetic data of an invented
compound.

The synthetic data are calculated from known parameters with a fixed random
seed (the true values are in the comments of the files); a refinement
starting from other values has to find them within three sigmas.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.numerics.magnetism.magnetization import EMU_PER_MOL_MU_B, calc_unit_cell_mass

DIR = os.path.dirname(__file__)
G_TRUE = (3.0, 1.5, 0.8)  # g_11, g_33, g_12
J_TRUE = 1.5


def take_value_sigma(item, name: str) -> tuple:
    return getattr(item, name), getattr(item, f"{name}_sigma")


def assert_found(item, name: str, value_true: float):
    value, sigma = take_value_sigma(item, name)
    assert 0. < sigma < 0.1 * abs(value_true)
    assert abs(value - value_true) < 3. * sigma


def test_g_tensor_and_exchange_from_magnetization_and_flip_ratios():
    rcif = cryspy.load_file(os.path.join(DIR, "magnetization_and_flip_ratios.rcif"))
    result = cryspy.rhochi_rietveld_refinement(rcif)
    n_point = 63 + 40
    assert result["chi_sq"] < 1.5 * n_point
    item_g = rcif.crystal_syn.atom_site_g_tensor["Yb1"]
    for name, value_true in zip(("g_11", "g_33", "g_12"), G_TRUE):
        assert_found(item_g, name, value_true)
    assert_found(rcif.crystal_syn.atom_site_exchange["Yb1"], "j_11", J_TRUE)
    # the calculated magnetization is written back into the points
    meas = rcif.magnetization_magn.magnetization_meas
    assert numpy.allclose(meas.m_parallel_calc, meas.m_parallel, atol=4. * max(meas.m_parallel_sigma))


TABLE_CRYSTAL = """
global_table

data_tab
_cell_length_a 5.0
_cell_length_b 5.0
_cell_length_c 5.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_space_group_name_H-M_ref "P 1"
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
loop_
_atom_site_scat_label
_atom_site_scat_Lande
_atom_site_scat_kappa
Yb1 1.14 1.0
loop_
_atom_site_moment_table_label
_atom_site_moment_table_field_theta
_atom_site_moment_table_field_phi
_atom_site_moment_table_moment_x
_atom_site_moment_table_moment_y
_atom_site_moment_table_moment_z
Yb1 0.0 0.0 0.1 0.0 1.0
Yb1 90.0 0.0 0.5 0.0 0.0
Yb1 90.0 90.0 0.0 0.25 0.0
loop_
_atom_site_moment_table_scale_label
_atom_site_moment_table_scale_scale
Yb1 1.0()

data_magn
_setup_temperature 2.0
loop_
_phase_label
_phase_scale
tab 1.0
loop_
_magnetization_meas_field
_magnetization_meas_field_theta
_magnetization_meas_field_phi
_magnetization_meas_m_parallel
_magnetization_meas_m_parallel_sigma
1.0 0.0 0.0 {m_z} 0.1
5.0 10.0 0.0 {m_z_10} 0.1
2.0 90.0 0.0 {m_x} 0.1
2.0 90.0 90.0 {m_y} 0.1
"""


def test_scale_of_table_of_moments_from_magnetization():
    """The moment of the row of the nearest field direction, times the
    scale; the size of the field is not used."""
    scale_true = 2.0
    mass_yb = calc_unit_cell_mass(["Yb3+"], numpy.array([1]), numpy.array([1.]))
    coeff = EMU_PER_MOL_MU_B / mass_yb * scale_true
    m_z_10 = coeff * (0.1 * numpy.sin(numpy.radians(10.)) + numpy.cos(numpy.radians(10.)))
    rcif = cryspy.str_to_globaln(TABLE_CRYSTAL.format(
        m_z=coeff * 1.0, m_z_10=m_z_10, m_x=coeff * 0.5, m_y=coeff * 0.25))
    result = cryspy.rhochi_rietveld_refinement(rcif)
    assert result["chi_sq"] < 1e-6
    assert rcif.crystal_tab.atom_site_moment_table_scale["Yb1"].scale == pytest.approx(scale_true, rel=1e-5)
