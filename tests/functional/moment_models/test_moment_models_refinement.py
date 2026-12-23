"""Refinement of the models of the moments induced by the field (g-tensor
with the exchange, table of moments) against synthetic data of an invented
compound, and the switch of the averaging over the field in a powder.

The synthetic data are calculated from known parameters with a fixed random
seed (the true values are in the comments of the files); a refinement
starting from other values has to find them within three sigmas.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.exceptions import RefinementError
from cryspy.numerics.magnetism.magnetization import EMU_PER_MOL_MU_B, calc_unit_cell_mass
from cryspy.refinement.by_dictionary import rhochi_calc_chi_sq_by_dictionary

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


def test_g_tensor_from_polarized_powder_by_numerical_averaging():
    rcif = cryspy.load_file(os.path.join(DIR, "powder_g_tensor.rcif"))
    result = cryspy.rhochi_rietveld_refinement(rcif)
    n_point = 2 * 311
    assert result["chi_sq"] < 1.5 * n_point
    item_g = rcif.crystal_syn.atom_site_g_tensor["Yb1"]
    value, sigma = take_value_sigma(item_g, "g_11")
    assert abs(value - G_TRUE[0]) < 3. * sigma


def test_g_tensor_refuses_analytical_averaging():
    rcif = cryspy.load_file(os.path.join(DIR, "powder_g_tensor.rcif"))
    rcif.pd_pnd.field_averaging.method = "analytical"
    with pytest.raises(RefinementError, match="numerical"):
        rhochi_calc_chi_sq_by_dictionary(rcif.get_dictionary(), dict_in_out={})


@pytest.mark.parametrize("n_directions", [3, 36])
def test_numerical_averaging_of_susceptibility_is_analytical(n_directions):
    """For the moments linear in the field the average over n >= 3
    directions of the field is exact (a quadratic form of the direction)."""
    f_name = os.path.join(DIR, "..", "Ho2Ti2O7_5K_1T_powder_1d_test", "main.rcif")
    l_iint = []
    for text in ("", f"_field_averaging_method numerical\n_field_averaging_n_directions {n_directions}\n"):
        rcif = cryspy.load_file(f_name)
        if text != "":
            rcif.pd_powder1.add_items(cryspy.str_to_items(text))
        dict_in_out: dict = {}
        rhochi_calc_chi_sq_by_dictionary(rcif.get_dictionary(), dict_in_out=dict_in_out)
        l_iint.append([phase["iint_plus"] - phase["iint_minus"]
                       for phase in dict_in_out["pd_powder1"]["phases"].values()])
    assert numpy.abs(l_iint[0][0]).max() > 1.
    for iint_analytical, iint_numerical in zip(*l_iint):
        assert numpy.allclose(iint_numerical, iint_analytical, rtol=1e-10, atol=1e-10)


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


def test_stevens_parameters_from_magnetization():
    """The crystal field of Yb3+ (spin Hamiltonian with the excited levels)
    from magnetization at 2-20 K and up to 9 T in the directions a, [110]
    and c. B_4^4 is fixed: the magnetization of the two sites of Yb
    hardly depends on it (its sigma would be larger than its value)."""
    rcif = cryspy.load_file(os.path.join(DIR, "crystal_field_magnetization.rcif"))
    result = cryspy.rhochi_rietveld_refinement(rcif)
    n_point = len(rcif.magnetization_magn.magnetization_meas.m_parallel)
    assert result["chi_sq"] < 1.5 * n_point
    item = rcif.crystal_syn.atom_site_crystal_field["Yb1"]
    for name, value_true in (("b_2_0", -0.3), ("b_4_0", 0.002)):
        value, sigma = take_value_sigma(item, name)
        # B_4^0 is known to 20-25 % (0.0005 from the Jacobian of the
        # residuals); the limit of 20 % held only with sigmas sqrt(2) too small
        assert 0. < sigma < 0.3 * abs(value_true)
        assert abs(value - value_true) < 3. * sigma
