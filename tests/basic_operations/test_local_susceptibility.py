"""Magnetization ellipsoid of an atomic susceptibility tensor given in the
Cartesian system (x || a*, z || c), against independent numpy calculations.

These checks replace redo_test_local_susceptibility.py: its values of 2022
assumed the tensor in another coordinate system."""
import numpy
import pytest

from cryspy.numerics.crystallography.local_susceptibility import (
    calc_chi_direct_norm_with_symmetry,
    calc_ellipsoid_factor,
    calc_magnetization_ellipsoid_as_u,
    calc_magnetization_ellipsoid_axes,
)
from cryspy.numerics.crystallography.unit_cell import (
    calc_m_m_by_unit_cell_parameters,
    calc_reciprocal_by_unit_cell_parameters,
)

UNIT_CELL_PARAMETERS = numpy.array([3.4, 7.5, 12., *numpy.radians([87., 102., 124.])])
# chi_11, chi_22, chi_33, chi_12, chi_13, chi_23 (μB/T); one eigenvalue is negative
CHI = numpy.array([3.1, 2.9, 5.7, 0.4, -0.7, 5.2])
CHI_POSITIVE = numpy.array([3.1, 2.9, 5.7, 0.4, -0.7, 1.2])


def take_matrix(chi):
    return numpy.array([[chi[0], chi[3], chi[4]], [chi[3], chi[1], chi[5]], [chi[4], chi[5], chi[2]]])


@pytest.mark.parametrize("chi", [CHI, CHI_POSITIVE])
def test_main_axes_are_the_eigenvectors_of_chi(chi):
    moments, eig_fields, eig_moments = calc_magnetization_ellipsoid_axes(chi, UNIT_CELL_PARAMETERS)
    matrix = take_matrix(chi)
    numpy.testing.assert_allclose(numpy.sort(moments), numpy.linalg.eigvalsh(matrix), atol=1e-10)
    numpy.testing.assert_allclose(eig_fields.transpose() @ eig_fields, numpy.eye(3), atol=1e-12)
    numpy.testing.assert_allclose(eig_moments, matrix @ eig_fields, atol=1e-12)
    # the moment along every main axis is the eigenvalue times the field
    numpy.testing.assert_allclose(eig_moments, eig_fields * moments[numpy.newaxis, :], atol=1e-10)


@pytest.mark.parametrize("unit_cell_parameters", [
    UNIT_CELL_PARAMETERS, numpy.array([4., 5., 6., numpy.pi / 2, numpy.pi / 2, numpy.pi / 2])])
def test_ellipsoid_as_u_is_chi_squared_in_cif_convention(unit_cell_parameters):
    # U_cart = chi chi^T has the semi-axes |eigenvalues of chi|; U of CIF is
    # U_cart = A N U N^T A^T (R. W. Grosse-Kunstleve, P. D. Adams,
    # J. Appl. Cryst. 35, 477 (2002)), A: columns a, b, c; N = diag(a*, b*, c*)
    matrix = take_matrix(CHI)
    m_a = calc_m_m_by_unit_cell_parameters(unit_cell_parameters)[0].reshape(3, 3)
    m_n_inv = numpy.diag(1. / calc_reciprocal_by_unit_cell_parameters(unit_cell_parameters)[0][:3])
    m_a_inv = numpy.linalg.inv(m_a)
    u_cif = m_n_inv @ m_a_inv @ matrix @ matrix.transpose() @ m_a_inv.transpose() @ m_n_inv
    expected = u_cif[[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]]
    u_ij = calc_magnetization_ellipsoid_as_u(CHI, unit_cell_parameters)[0]
    numpy.testing.assert_allclose(u_ij, expected, rtol=1e-10)


def test_ellipsoid_factor():
    # a/b - b/c with a <= b <= c the semi-axes (doi: 10.3389/fendo.2015.00015)
    axis_a, axis_b, axis_c = numpy.linalg.eigvalsh(take_matrix(CHI_POSITIVE))
    expected = axis_a / axis_b - axis_b / axis_c
    assert calc_ellipsoid_factor(CHI_POSITIVE, UNIT_CELL_PARAMETERS) == pytest.approx(expected, rel=1e-12)


def test_ellipsoid_factor_of_a_sphere_and_a_disk():
    assert calc_ellipsoid_factor(numpy.array([2., 2., 2., 0., 0., 0.]), UNIT_CELL_PARAMETERS) == pytest.approx(0.)
    assert calc_ellipsoid_factor(numpy.array([0., 1., 1., 0., 0., 0.]), UNIT_CELL_PARAMETERS) == pytest.approx(-1.)


def test_chi_after_symmetry_operation():
    # R chi R^-1 for the 9 components of chi and of R (rows of the matrices)
    rng = numpy.random.default_rng(3)
    chi = rng.normal(size=(9, 2))
    angle = 0.7
    rotation_z = numpy.array([[numpy.cos(angle), -numpy.sin(angle), 0.], [numpy.sin(angle), numpy.cos(angle), 0.],
                              [0., 0., 1.]])
    l_rotation = [numpy.eye(3), -numpy.eye(3), numpy.diag([1., -1., -1.]), rotation_z]
    r_ij = numpy.stack([rotation.ravel() for rotation in l_rotation], axis=1)
    result = calc_chi_direct_norm_with_symmetry(chi[:, :, numpy.newaxis], r_ij[:, numpy.newaxis, :])[0]
    for i_atom in range(2):
        for i_rotation, rotation in enumerate(l_rotation):
            expected = rotation @ chi[:, i_atom].reshape(3, 3) @ numpy.linalg.inv(rotation)
            numpy.testing.assert_allclose(result[:, i_atom, i_rotation], expected.ravel(), atol=1e-12)
