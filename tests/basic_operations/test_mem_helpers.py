"""Measured values and nuclear prior density of the MEM (mempy_by_dictionary)."""
import numpy

from cryspy.A_functions_base.mempy import get_uniform_density_ani_2
from cryspy.procedure_mempy.mempy_by_dictionary import (
    calc_prior_density_nucl,
    take_measured_value_sigma,
)


def test_measured_flip_ratios_and_asymmetries():
    flip_ratio_es = numpy.array([[3.0, 1.0], [0.1, 0.2]])
    dict_diffrn = {"flip_ratio_es": flip_ratio_es}
    assert take_measured_value_sigma(dict_diffrn, False) is flip_ratio_es
    asymmetry_es = take_measured_value_sigma(dict_diffrn, True)
    # A = (R - 1) / (R + 1)
    assert numpy.allclose(asymmetry_es[0], [0.5, 0.0], rtol=0, atol=1e-14)
    assert asymmetry_es.shape == (2, 2)


def test_measured_square_roots_of_intensities():
    intensity_es = numpy.array([[4.0, 100.0], [0.4, 2.0]])
    dict_diffrn = {"intensity_es": intensity_es}
    assert take_measured_value_sigma(dict_diffrn, False) is intensity_es
    sqrt_es = take_measured_value_sigma(dict_diffrn, True)
    # sqrt(I) with sigma / (2 sqrt(I)) by first-order propagation
    assert numpy.allclose(sqrt_es, [[2.0, 10.0], [0.1, 0.1]], rtol=0, atol=1e-14)


def test_nuclear_prior_on_the_nearest_point():
    point_atom_distance = numpy.array([[0.5, 2.0], [0.1, 1.5], [1.0, 0.3]])
    point_multiplicity = numpy.array([1.0, 2.0, 4.0])
    atom_multiplicity = numpy.array([2.0, 4.0])
    volume_unit_cell, number_unit_cell = 100.0, 50
    density = calc_prior_density_nucl(
        point_atom_distance, False, point_multiplicity, atom_multiplicity,
        volume_unit_cell, number_unit_cell)
    # every atom on its nearest point; the density of an atom summed over the
    # cell (point multiplicity / atom multiplicity) times the point volume is 1
    coeff = number_unit_cell / volume_unit_cell
    expected = numpy.zeros((3, 2))
    expected[1, 0] = coeff * atom_multiplicity[0] / point_multiplicity[1]
    expected[2, 1] = coeff * atom_multiplicity[1] / point_multiplicity[2]
    assert numpy.allclose(density, expected, rtol=1e-14, atol=0)
    norm = (density * point_multiplicity[:, None] / atom_multiplicity[None, :]).sum(axis=0) / coeff
    assert numpy.allclose(norm, 1.0, rtol=1e-14, atol=0)


def test_nuclear_prior_uniform():
    point_atom_distance = numpy.array([[0.5, 2.0], [0.1, 1.5], [1.0, 0.3]])
    point_multiplicity = numpy.array([1.0, 2.0, 4.0])
    atom_multiplicity = numpy.array([2.0, 4.0])
    density = calc_prior_density_nucl(
        point_atom_distance, True, point_multiplicity, atom_multiplicity, 100.0, 50)
    expected = get_uniform_density_ani_2(point_multiplicity, atom_multiplicity, 100.0, 50)
    assert numpy.allclose(density, expected, rtol=1e-14, atol=0)
