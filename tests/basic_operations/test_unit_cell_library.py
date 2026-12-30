"""sin(theta)/lambda and the volume of the unit cell come from one library,
unit_cell.py."""
import numpy

import cryspy

# triclinic cell: a, b, c in Å, angles in degrees
CELL = (5.1, 6.3, 7.7, 81.0, 97.5, 104.0)
INDEX_HKL = numpy.array([[1, 0, 0, 2, -1], [0, 1, 0, 1, 3], [0, 0, 1, -2, 2]])


def reference_sthovl_and_volume():
    """From the metric tensor G: 1/d^2 = h^T G^-1 h, V = sqrt(det G)."""
    a, b, c = CELL[:3]
    alpha, beta, gamma = numpy.radians(CELL[3:])
    m_g = numpy.array([
        [a*a, a*b*numpy.cos(gamma), a*c*numpy.cos(beta)],
        [a*b*numpy.cos(gamma), b*b, b*c*numpy.cos(alpha)],
        [a*c*numpy.cos(beta), b*c*numpy.cos(alpha), c*c]])
    inv_d_sq = numpy.einsum("in,ij,jn->n", INDEX_HKL, numpy.linalg.inv(m_g), INDEX_HKL)
    return 0.5*numpy.sqrt(inv_d_sq), numpy.sqrt(numpy.linalg.det(m_g))


def test_cell_calc_sthovl_against_metric_tensor():
    cell = cryspy.Cell(length_a=CELL[0], length_b=CELL[1], length_c=CELL[2],
                       angle_alpha=CELL[3], angle_beta=CELL[4], angle_gamma=CELL[5])
    sthovl_ref, volume_ref = reference_sthovl_and_volume()
    assert numpy.allclose(cell.calc_sthovl(*INDEX_HKL), sthovl_ref, rtol=1e-12)
    assert numpy.isclose(cell.calc_sthovl(1, 0, 0), sthovl_ref[0], rtol=1e-12)
    assert numpy.isclose(cell.volume, volume_ref, rtol=1e-10)

