"""The crystallography of powder lines shared by the refinement, the
indexing and the search of propagation vectors: Bragg's law, the box of
indices of a sin(theta)/lambda limit, the cell of a reciprocal metric and
the reflection conditions of the lattice centrings."""
import numpy

from cryspy.numerics.crystallography.unit_cell import (
    calc_index_hkl_in_box,
    calc_m_reciprocal_g_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
    calc_unit_cell_parameters_by_m_reciprocal_g,
)
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_sthovl_by_ttheta, calc_ttheta_by_sthovl
from cryspy.numerics.profiles.powder_indexing import calc_centring_flags


def test_bragg_law_of_a_known_reflection():
    # Si (111), a = 5.431 Å, Cu K-alpha1 1.5406 Å: 2theta = 28.44 degrees
    sthovl = numpy.sqrt(3.) / (2. * 5.431)
    ttheta = calc_ttheta_by_sthovl(sthovl, 1.5406)
    assert numpy.isclose(numpy.degrees(ttheta), 28.442, atol=1e-3)
    assert numpy.isclose(calc_sthovl_by_ttheta(ttheta, 1.5406), sthovl, rtol=1e-12)


def test_reflection_beyond_the_wavelength_limit_is_at_180_degrees():
    assert numpy.allclose(calc_ttheta_by_sthovl(numpy.array([0., 0.4, 1.]), 2.), [0., 2. * numpy.arcsin(0.8), numpy.pi])


def test_cell_of_its_reciprocal_metric():
    cell = numpy.array([5.1, 6.3, 7.7, numpy.radians(81.), numpy.radians(97.), numpy.radians(112.)])
    m_reciprocal_g = calc_m_reciprocal_g_by_unit_cell_parameters(cell)[0]
    assert numpy.allclose(calc_unit_cell_parameters_by_m_reciprocal_g(m_reciprocal_g), cell, rtol=1e-12)


def test_box_holds_every_reflection_of_the_limit():
    """The box against a brute force search in a large box, for an oblique
    cell (the corners of the box are left for the caller)."""
    cell = numpy.array([4.2, 5.9, 3.7, numpy.radians(70.), numpy.radians(105.), numpy.radians(118.)])
    sthovl_max = 0.6
    index_box = calc_index_hkl_in_box(cell[:3], sthovl_max)
    grid = numpy.array(numpy.meshgrid(*[numpy.arange(-12, 13)] * 3, indexing="ij")).reshape(3, -1)
    sthovl = calc_sthovl_by_unit_cell_parameters(grid.astype(float), cell)[0]
    inside = {tuple(hkl) for hkl in grid[:, sthovl <= sthovl_max].transpose()}
    assert inside <= {tuple(hkl) for hkl in index_box.transpose()}
    assert index_box.dtype.kind == "i" and (0, 0, 0) in inside


def test_centring_conditions_by_their_translations():
    """The integral reflection conditions of International Tables A,
    Table 2.2.13.1 (R obverse on hexagonal axes)."""
    index_hkl = numpy.array(numpy.meshgrid(*[numpy.arange(-3, 4)] * 3, indexing="ij")).reshape(3, -1)
    h, k, l = index_hkl
    d_condition = {"P": numpy.ones(h.shape, dtype=bool), "I": (h + k + l) % 2 == 0,
                   "F": ((h + k) % 2 == 0) & ((h + l) % 2 == 0), "C": (h + k) % 2 == 0,
                   "A": (k + l) % 2 == 0, "B": (h + l) % 2 == 0, "R": (-h + k + l) % 3 == 0}
    for centring, flag in d_condition.items():
        assert numpy.array_equal(calc_centring_flags(centring, index_hkl), flag), centring
