"""Main axes of the magnetization ellipsoids of atoms with a susceptibility."""
import numpy

import cryspy

CRYSTAL = """global_
data_ho2ti2o7
_cell_length_a 10.2686
_cell_length_b 10.2686
_cell_length_c 10.2686
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_space_group_name_H-M_alt "F d -3 m"
_space_group_IT_coordinate_system_code 2

loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_adp_type
_atom_site_U_iso_or_equiv
Ho1 Ho3+ 0.5 0.5 0.5 1.0 Uiso 0.0
Ti1 Ti4+ 0.0 0.0 0.0 1.0 Uiso 0.0
O1 O2- 0.3296 0.125 0.125 1.0 Uiso 0.0
O2 O2- 0.375 0.375 0.375 1.0 Uiso 0.0

loop_
_atom_site_susceptibility_label
_atom_site_susceptibility_chi_type
_atom_site_susceptibility_chi_11
_atom_site_susceptibility_chi_22
_atom_site_susceptibility_chi_33
_atom_site_susceptibility_chi_12
_atom_site_susceptibility_chi_13
_atom_site_susceptibility_chi_23
Ho1 Cani 3.638 3.638 3.638 3.559 3.559 3.559

loop_
_atom_site_scat_label
_atom_site_scat_type_symbol
_atom_site_scat_Lande
_atom_site_scat_kappa
Ho1 Ho3+ 1.207 1.0
"""
CHI_DIAGONAL, CHI_OFF = 3.638, 3.559


def test_main_axes_of_a_trigonal_susceptibility():
    """chi of Ho in Ho2Ti2O7 (site -3m along [111]: chi_ii = a, chi_ij = b,
    Cartesian axes along the cubic ones) has the main axis [111] with the
    value a + 2b and the plane normal to it with a - b; the induced moment
    along [111] is parallel to the field. The method of the crystal took
    three of the four lists of atom_site_susceptibility and failed
    (ValueError: too many values to unpack)."""
    crystal = cryspy.str_to_globaln(CRYSTAL).crystal_ho2ti2o7
    l_moment, l_sigma, l_field, l_moment_vector = crystal.calc_main_axes_of_magnetization_ellipsoids()
    assert len(l_moment) == len(l_sigma) == len(l_field) == len(l_moment_vector) == 1
    moment_111, moment_normal = CHI_DIAGONAL + 2. * CHI_OFF, CHI_DIAGONAL - CHI_OFF
    assert numpy.allclose(numpy.sort(l_moment[0]), [moment_normal, moment_normal, moment_111], rtol=1e-10)
    i_111 = int(numpy.argmax(l_moment[0]))
    field_111 = l_field[0][:, i_111]
    assert numpy.allclose(numpy.abs(field_111), numpy.ones(3) / numpy.sqrt(3.), rtol=1e-10)
    assert numpy.allclose(l_moment_vector[0][:, i_111], moment_111 * field_111, rtol=1e-10)


def test_main_axes_without_a_susceptibility_are_empty():
    text = CRYSTAL.split("loop_\n_atom_site_susceptibility_label")[0]
    crystal = cryspy.str_to_globaln(text).crystal_ho2ti2o7
    assert crystal.calc_main_axes_of_magnetization_ellipsoids() == ([], [], [], [])


def test_assistant_shows_the_ellipsoids_given_as_arrays():
    """calc_magnetization_ellipsoid gives the U_ij of the ellipsoid of every
    atom as arrays; call_method took every list for CIF items and failed
    (AttributeError: 'numpy.ndarray' object has no attribute 'to_cif')."""
    from cryspy.assistant.tools import tool_call_method
    text = tool_call_method(cryspy.str_to_globaln(CRYSTAL), "calc_magnetization_ellipsoid")
    assert text.startswith("crystal_ho2ti2o7.calc_magnetization_ellipsoid finished.\n[array([")
