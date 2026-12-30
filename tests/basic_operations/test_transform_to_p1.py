"""transform_to_p1: points of a grid and their densities spread over the
unit cell by the symmetry elements (P1)."""
import numpy
import pytest

from cryspy import transform_to_p1


def test_points_spread_by_a_screw_axis_and_inversion():
    points_abc = numpy.array([4, 4, 4], dtype=int)
    # x,y,z and x+1/2,-y,-z: rows b_1, b_2, b_3, b_denom, r_11 ... r_33
    sym_elems = numpy.array([
        [0, 1], [0, 0], [0, 0], [2, 2],
        [1, 1], [0, 0], [0, 0],
        [0, 0], [1, -1], [0, 0],
        [0, 0], [0, 0], [1, -1]], dtype=int)
    shift = numpy.array([[0], [0], [0], [1]], dtype=int)
    indexes_xyz = numpy.array([[1], [1], [0]], dtype=int)
    densities = numpy.array([[1.], [2.], [3.]])

    indexes_p1, densities_p1 = transform_to_p1(
        points_abc, sym_elems, shift, True, indexes_xyz, densities)

    # (1, 1, 0) -> (1 + 2, -1, 0) = (3, 3, 0); the inversion gives the same two
    numpy.testing.assert_array_equal(indexes_p1, [[1, 3], [1, 3], [0, 0]])
    numpy.testing.assert_allclose(densities_p1, [[1., 1.], [2., 2.], [3., 3.]])


def test_grid_incompatible_with_the_translations_is_refused():
    sym_elems = numpy.array([[1], [0], [0], [2], [1], [0], [0], [0], [1], [0], [0], [0], [1]])
    shift = numpy.array([[0], [0], [0], [1]], dtype=int)
    with pytest.raises(ValueError, match="along a"):  # 3 points cannot hold the translation 1/2
        transform_to_p1(numpy.array([3, 4, 4]), sym_elems, shift, False,
                        numpy.array([[0], [0], [0]]), numpy.ones((3, 1)))
