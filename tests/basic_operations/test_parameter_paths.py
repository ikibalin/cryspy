"""Paths of the refinable parameters and their places in the dictionary
(B_parent_classes/parameter_paths.py)."""
import os

import pytest

import cryspy
from cryspy.B_parent_classes.cl_2_loop import LoopN
from cryspy.B_parent_classes.parameter_paths import (
    form_block_records,
    take_parameter_entries,
    take_parameter_records,
)
from cryspy.C_item_loop_classes.cl_1_atom_site_moment_fourier import AtomSiteMomentFourierL
from cryspy.C_item_loop_classes.cl_1_tof_background_by_points import TOFBackgroundPointL

DIR = os.path.dirname(os.path.dirname(__file__))
F_PBSO4 = os.path.join(DIR, "functional", "PbSO4_unpol_powder_test", "main.rcif")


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


FOURIER_ROWS = "\n".join([
    "loop_", "_atom_site_moment_Fourier.atom_site_label", "_atom_site_moment_Fourier.axis",
    "_atom_site_moment_Fourier_param.cos", "_atom_site_moment_Fourier_param.sin",
    "Mn x 1.0() 0.0", "Mn y 0.0 2.0()", "Mn z 0.5 0.0"])


def test_fourier_rows_are_named_by_their_id():
    """An atom has a row of atom_site_moment_Fourier per axis: the label of
    the atom is not unique, the id is the key of the rows and of the paths.
    Rows read without an id get 1, 2, ..."""
    loop = AtomSiteMomentFourierL.from_cif(FOURIER_ROWS)
    assert [item.id for item in loop.items] == ["1", "2", "3"]
    # the ids are written with the loop
    assert "_atom_site_moment_fourier_id" in loop.to_cif()
    l_path = [record.path for record in form_block_records(loop, "crystal_mn")]
    assert l_path == ["crystal_mn.atom_site_moment_fourier[1].cos",
                      "crystal_mn.atom_site_moment_fourier[1].sin",
                      "crystal_mn.atom_site_moment_fourier[2].cos",
                      "crystal_mn.atom_site_moment_fourier[2].sin",
                      "crystal_mn.atom_site_moment_fourier[3].cos",
                      "crystal_mn.atom_site_moment_fourier[3].sin"]


def test_background_points_are_named_by_their_id():
    """The key of the background points is their id, not their position
    (2theta, time): points read without an id get 1, 2, ... and are named
    by them in the paths; the background is interpolated by the position."""
    obj = cryspy.load_file(F_PBSO4)
    pd_background = obj.pd_pd.pd_background
    assert [item.id for item in pd_background.items[:3]] == ["1", "2", "3"]
    l_path = [record.path for record in take_parameter_records(obj)
              if ".pd_background[" in record.path]
    assert l_path[:3] == ["pd_pd.pd_background[1].intensity",
                          "pd_pd.pd_background[2].intensity",
                          "pd_pd.pd_background[3].intensity"]
    assert "_pd_background_id" in pd_background.to_cif()
    item = pd_background.items[0]
    assert float(pd_background.interpolate_by_points(item.ttheta)) == pytest.approx(item.intensity)
    loop = TOFBackgroundPointL.from_cif("\n".join([
        "loop_", "_tof_backgroundpoint_time", "_tof_backgroundpoint_intensity",
        "1000.0 5.0()", "3000.0 7.0()"]))
    assert [item.id for item in loop.items] == ["1", "2"]
    assert float(loop.interpolate_by_points(2000.)) == pytest.approx(6.)


def test_unknown_loop_takes_its_key_with_its_class():
    """A loop of a category unknown to CrysPy gets its key when its class is
    made: the column label (or id), else none (rows found by position)."""
    loop = LoopN.from_cif("\n".join([
        "loop_", "_my_category_label", "_my_category_value", "a 1.0", "b 2.0"]))
    assert loop.ATTR_INDEX == "label"
    loop = LoopN.from_cif("\n".join([
        "loop_", "_my_points_x", "_my_points_y", "1.0 1.0", "2.0 2.0"]))
    assert loop.ATTR_INDEX is None
