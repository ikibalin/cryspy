"""cryspy.apply_constraint_on_cell_by_type_cell (on a Cell) follows the
rules of the class Cell (the same function on tuples), hexagonal cells
included; the functions of cryspy are listed once."""
import pytest

import cryspy
from cryspy.numerics.crystallography.atomic_vibrations import (
    apply_constraint_on_cell_by_type_cell as apply_constraint_on_cell_parameters_by_type_cell,
)

CELL_ATTRIBUTES = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")


def take_cell_parameters(cell) -> tuple:
    return tuple(getattr(cell, name) for name in CELL_ATTRIBUTES)


def test_hexagonal_cell_gets_gamma_120():
    """gamma of a hexagonal cell (hP) was set to 90 degrees."""
    cell = cryspy.Cell(length_a=3., length_c=5.)
    cryspy.apply_constraint_on_cell_by_type_cell(cell, "hP", "h")
    assert take_cell_parameters(cell) == pytest.approx((3., 3., 5., 90., 90., 120.))
    assert cell.angle_gamma_constraint and not cell.angle_gamma_refinement
    assert cell.length_b_constraint and not cell.length_b_refinement


@pytest.mark.parametrize("type_cell, code", [
    ("aP", "abc"), ("mP", "b1"), ("oP", "abc"), ("tP", "1"), ("hP", "h"), ("hR", "h"), ("hR", "r"), ("cP", "1")])
def test_cell_and_its_class_are_constrained_alike(type_cell, code):
    values = (3.1, 4.2, 5.3, 80., 85., 95.)
    cell = cryspy.Cell(**dict(zip(CELL_ATTRIBUTES, values)))
    cryspy.apply_constraint_on_cell_by_type_cell(cell, type_cell, code)
    expected = apply_constraint_on_cell_parameters_by_type_cell(
        values, (0.,) * 6, (False,) * 6, type_cell, code)[0]
    assert take_cell_parameters(cell) == pytest.approx(expected)


def test_undefined_lengths_and_angles_get_1_angstrom_and_90_degrees():
    cell = cryspy.Cell()
    cryspy.apply_constraint_on_cell_by_type_cell(cell, "aP", "abc")
    assert take_cell_parameters(cell) == pytest.approx((1., 1., 1., 90., 90., 90.))


def test_functions_are_listed_once():
    """L_FUNCTION listed seven functions twice: the menus and the
    descriptions of the functions showed them twice."""
    assert len(cryspy.L_FUNCTION) == len({id(function) for function in cryspy.L_FUNCTION})
