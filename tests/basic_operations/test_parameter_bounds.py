"""Bounds of the refined parameters in the units of the dictionary
(cif/base/parameter_paths.py, take_dict_paths_and_bounds): the limits
D_MIN and D_MAX of the items, which the least squares respect."""
import math

import pytest

import cryspy
from cryspy.cif.base.parameter_paths import take_dict_paths, take_dict_paths_and_bounds

RCIF = """global_
data_x
_cell_length_a 5.0()
_cell_length_b 6.0
_cell_length_c 7.0
_cell_angle_alpha 90.0
_cell_angle_beta 95.0()
_cell_angle_gamma 90.0
_space_group_name_H-M_alt 'P 1 2/m 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_adp_type
_atom_site_b_iso_or_equiv
Fe1 Fe 0.1() 0 0 1 Biso 0.5
data_y
_setup_wavelength 0.84
_setup_field 0.0
_extinction_model gauss
_extinction_radius 10.0()
_extinction_mosaicity 60.0()
_diffrn_radiation_polarization 0.0
_diffrn_radiation_efficiency 1.0
loop_
_diffrn_orient_matrix_ub_11
_diffrn_orient_matrix_ub_12
_diffrn_orient_matrix_ub_13
_diffrn_orient_matrix_ub_21
_diffrn_orient_matrix_ub_22
_diffrn_orient_matrix_ub_23
_diffrn_orient_matrix_ub_31
_diffrn_orient_matrix_ub_32
_diffrn_orient_matrix_ub_33
0.2 0 0 0 0.2 0 0 0 0.2
loop_
_diffrn_refln_index_h
_diffrn_refln_index_k
_diffrn_refln_index_l
_diffrn_refln_fr
_diffrn_refln_fr_sigma
1 0 0 1.1 0.1
"""


def test_limits_of_the_items_are_bounds_in_the_units_of_the_dictionary():
    obj = cryspy.str_to_globaln(RCIF)
    global_dict = obj.get_dictionary()
    d_path, d_bound = take_dict_paths_and_bounds(obj, global_dict)
    assert d_path == take_dict_paths(obj, global_dict)
    d_bound_by_path = {d_path[way]: bound for way, bound in d_bound.items()}
    assert d_bound_by_path["diffrn_y.extinction.radius"] == (0., math.inf)
    assert d_bound_by_path["diffrn_y.extinction.mosaicity"] == (0., math.inf)
    # the angles are in radians in the dictionary: D_MAX of 180 degrees is pi
    assert d_bound_by_path["crystal_x.cell.angle_beta"] == pytest.approx((0., math.pi))
    assert d_bound_by_path["crystal_x.cell.length_a"] == (0., math.inf)
    # a parameter without limits has no bounds
    assert "crystal_x.atom_site[Fe1].fract_x" not in d_bound_by_path
