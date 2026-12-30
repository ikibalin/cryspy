"""cryspy.apply_constraint_on_cell_by_type_cell: the lengths and angles of a
cell fixed by its Bravais lattice."""
import pytest

import cryspy


def form_cell():
    return cryspy.Cell(length_a=5., length_b=6., length_c=7., angle_alpha=80., angle_beta=85., angle_gamma=95.)


@pytest.mark.parametrize("type_cell", ["cP", "cF", "cI"])
def test_cubic_cell(type_cell):
    cell = form_cell()
    cryspy.apply_constraint_on_cell_by_type_cell(cell, type_cell, "1")
    assert (cell.length_b, cell.length_c) == (5., 5.)
    assert (cell.angle_alpha, cell.angle_beta, cell.angle_gamma) == (90., 90., 90.)
    assert cell.length_b_constraint and cell.length_c_constraint
    assert not cell.length_b_refinement


def test_rhombohedral_cell_in_rhombohedral_axes():
    cell = form_cell()
    cryspy.apply_constraint_on_cell_by_type_cell(cell, "hR", "r")
    assert (cell.length_b, cell.length_c) == (5., 5.)
    assert (cell.angle_beta, cell.angle_gamma) == (80., 80.)
    assert cell.angle_beta_constraint and cell.angle_gamma_constraint


def test_hexagonal_axes_of_rhombohedral_cell():
    cell = form_cell()
    cryspy.apply_constraint_on_cell_by_type_cell(cell, "hR", "h")
    assert cell.length_b == 5.
    assert (cell.angle_alpha, cell.angle_beta, cell.angle_gamma) == (90., 90., 120.)


def test_negative_cell_length_is_clipped_as_an_angle():
    """D_MIN of the cell lengths was keyed by 'legnth_a', ...: a negative
    length was kept while a negative angle is clipped to 0."""
    cell = cryspy.Cell(length_a=5.)
    cell.length_a, cell.angle_beta = -2., -3.
    assert cell.length_a == 0. and cell.angle_beta == 0.
