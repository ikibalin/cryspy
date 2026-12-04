"""Asymmetry of the Bragg reflections shared by pd_instr_reflex_asymmetry
and pd2d_instr_reflex_asymmetry."""
import math

import numpy
import pytest

from cryspy.C_item_loop_classes.cl_1_pd2d_instr_reflex_asymmetry import Pd2dInstrReflexAsymmetry
from cryspy.C_item_loop_classes.cl_1_pd_instr_reflex_asymmetry import PdInstrReflexAsymmetry


@pytest.mark.parametrize("item_class", [PdInstrReflexAsymmetry, Pd2dInstrReflexAsymmetry])
def test_asymmetry_by_the_formula(item_class):
    asymmetry = item_class(p1=0.1, p2=0., p3=0.2, p4=0.)
    factor = asymmetry.calc_asymmetry(numpy.array([60.5, 61.]), numpy.array([60.]), numpy.array([1.]))
    # 1 + (p1 / tan(theta) + p3 / tan(2 theta)) F_a(z), F_a(z) = 2 z exp(-z^2)
    expected = [1. + (0.1 / math.tan(math.radians(30.)) + 0.2 / math.tan(math.radians(60.))) *
                2. * z * math.exp(-z * z) for z in (0.5, 1.)]
    assert factor.shape == (2, 1)
    assert numpy.allclose(factor[:, 0], expected)


@pytest.mark.parametrize("item_class", [PdInstrReflexAsymmetry, Pd2dInstrReflexAsymmetry])
def test_dictionary_of_asymmetry(item_class):
    asymmetry = item_class(p1=0.1, p2=0.2, p3=0.3, p4=0.4)
    asymmetry.p2_refinement = True
    d_asymmetry = asymmetry.get_dictionary()
    assert numpy.allclose(d_asymmetry["asymmetry_parameters"], [0.1, 0.2, 0.3, 0.4])
    assert list(d_asymmetry["flags_asymmetry_parameters"]) == [False, True, False, False]
    assert asymmetry.PREFIX in asymmetry.to_cif()
