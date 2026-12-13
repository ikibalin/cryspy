"""Paths of the refinable parameters and their places in the dictionary
(B_parent_classes/parameter_paths.py)."""
import pytest

import cryspy
from cryspy.B_parent_classes.parameter_paths import take_parameter_entries


def test_coordinate_near_the_cell_edge_keeps_its_linear_map():
    """A step of a coordinate near 1 (or 0) goes out of the cell, and the
    dictionary keeps it inside: the map to the dictionary must still be
    value_dict = value (slope 1, offset 0)."""
    obj = cryspy.str_to_globaln("\n".join([
        "global_", "data_fe", "_cell_length_a 4.0", "_cell_length_b 5.0", "_cell_length_c 6.0",
        "_cell_angle_alpha 90.0", "_cell_angle_beta 90.0", "_cell_angle_gamma 90.0",
        "_space_group_name_H-M_alt 'P 1'",
        "loop_", "_atom_site_label", "_atom_site_type_symbol",
        "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
        "Fe1 Fe 0.9886() 0.0041() 0.5()"]))
    d_entry = take_parameter_entries(obj, obj.get_dictionary())
    assert sorted(path.split(".")[-1] for path in d_entry) == ["fract_x", "fract_y", "fract_z"]
    assert all(entry.slope == 1. and entry.offset == 0. for entry in d_entry.values())


def test_repeated_key_of_a_loop_is_reported():
    """The rows of a loop are found by their key (ATTR_INDEX, here the label):
    a key given to several rows is an error of the input, reported on
    reading, since only the first of these rows can be reached by its path."""
    text = "\n".join([
        "global_", "data_fe", "_cell_length_a 4.0", "_cell_angle_alpha 90.0",
        "_space_group_name_H-M_alt 'P 1'",
        "loop_", "_atom_site_label", "_atom_site_type_symbol",
        "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
        "Fe1 Fe 0.1 0.2 0.3", "Fe1 Fe 0.4 0.5 0.6", "Fe2 Fe 0.7 0.8 0.9"])
    with pytest.warns(cryspy.CrysPyWarning, match=r"atom_site.*label.*Fe1"):
        cryspy.str_to_globaln(text)
