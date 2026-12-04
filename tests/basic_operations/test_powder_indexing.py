"""Indexing of the lines of a powder pattern (A_functions_base.powder_indexing):
the cells of every lattice system are found from their lines."""
import numpy
import pytest

from cryspy.A_functions_base.powder_indexing import calc_lattice_q, index_powder_lines

WAVELENGTH = 1.54


def take_reciprocal_metric(cell) -> numpy.ndarray:
    a, b, c = cell[:3]
    alpha, beta, gamma = numpy.radians(cell[3:])
    g_direct = numpy.array([[a * a, a * b * numpy.cos(gamma), a * c * numpy.cos(beta)],
                            [a * b * numpy.cos(gamma), b * b, b * c * numpy.cos(alpha)],
                            [a * c * numpy.cos(beta), b * c * numpy.cos(alpha), c * c]])
    return numpy.linalg.inv(g_direct)


@pytest.mark.parametrize("system, cell", [
    ("cubic", (5.43, 5.43, 5.43, 90., 90., 90.)),
    ("tetragonal", (4.0, 4.0, 6.5, 90., 90., 90.)),
    ("hexagonal", (3.2, 3.2, 5.2, 90., 90., 120.)),
    ("orthorhombic", (8.48, 5.40, 6.96, 90., 90., 90.)),
    ("monoclinic", (7.1, 4.9, 8.3, 90., 104.5, 90.))])
def test_cell_of_every_system_is_found(system, cell):
    """The first 20 lines of the primitive lattice with errors of 0.005
    degree give the cell (the axes of the orthorhombic one in any order;
    the monoclinic one reduced: shortest a, c and beta >= 90)."""
    rng = numpy.random.default_rng(1)
    q_value = calc_lattice_q(take_reciprocal_metric(cell), (2. * numpy.sin(numpy.radians(80.)) / WAVELENGTH) ** 2)
    ttheta = numpy.degrees(2. * numpy.arcsin(WAVELENGTH * numpy.sqrt(q_value[:20]) / 2.))
    ttheta += rng.normal(0., 0.005, ttheta.size)
    best = index_powder_lines(ttheta, WAVELENGTH, 0.02)[0]
    assert best["system"] == system and best["n_indexed"] == 20 and best["m20"] > 50.
    assert numpy.allclose(sorted(best["cell"][:3]), sorted(cell[:3]), rtol=2e-3)
    assert numpy.allclose(sorted(best["cell"][3:]), sorted(cell[3:]), atol=0.05)


def test_too_few_lines():
    assert index_powder_lines([20., 30., 40.], WAVELENGTH) == []
