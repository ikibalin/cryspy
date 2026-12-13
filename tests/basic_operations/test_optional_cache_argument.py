"""Functions with the optional cache argument dict_in_out give the same
result without it as with an empty dictionary."""
import os

import numpy

import cryspy
from cryspy.A_functions_base.mempy import calc_mem_chi
from cryspy.A_functions_base.structure_factor_magnetic import calc_bulk_susceptibility_by_dictionary

DIR = os.path.dirname(__file__)


def test_bulk_susceptibility_without_cache():
    rcif = cryspy.load_file(os.path.join(DIR, "single_crystal.rcif"))
    crystal = [block for block in rcif.items if isinstance(block, cryspy.Crystal)][0]
    dict_crystal = crystal.get_dictionary()
    with_cache = calc_bulk_susceptibility_by_dictionary(dict_crystal, {})[0]
    without_cache = calc_bulk_susceptibility_by_dictionary(dict_crystal, None)[0]
    assert numpy.allclose(with_cache, without_cache, rtol=0., atol=0.)


def test_mem_chi_without_cache():
    rng = numpy.random.default_rng(3)
    l_r = [numpy.linalg.matrix_power(numpy.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]), i) for i in range(4)]
    elems = numpy.array([[0, 0, 0, 1] + list(r.flatten()) for r in l_r], dtype=int).transpose()
    ucp = numpy.array([4.1, 4.1, 5.3, 0.5 * numpy.pi, 0.5 * numpy.pi, 0.5 * numpy.pi])
    index_hkl = numpy.array([[1, 0, 0], [1, 1, 0], [0, 1, 2]], dtype=int).transpose()
    symm_elem_points = numpy.array([[1, 3, 0, 8], [2, 1, 3, 8]]).transpose()
    point_susceptibility = rng.normal(size=(9, 2, 1))
    h_ccs = numpy.array([0.3, -0.2, 0.9])
    l_argument = (index_hkl, ucp, h_ccs, elems, symm_elem_points, point_susceptibility, 70., 1)
    with_cache = calc_mem_chi(*l_argument, point_multiplicity=numpy.array([4, 4]), dict_in_out={})
    without_cache = calc_mem_chi(*l_argument, point_multiplicity=numpy.array([4, 4]))
    assert numpy.allclose(with_cache, without_cache, rtol=0., atol=0.)
