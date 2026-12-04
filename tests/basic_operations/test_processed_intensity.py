"""Processed intensities of 1D powder patterns shared by pd_proc and
tof_proc."""
import numpy
import pytest

from cryspy.C_item_loop_classes.cl_1_pd_proc import PdProc, PdProcL
from cryspy.C_item_loop_classes.cl_1_tof_proc import TOFProc, TOFProcL


@pytest.mark.parametrize("item_class, loop_class, index", [(PdProc, PdProcL, "ttheta"), (TOFProc, TOFProcL, "time")])
def test_upper_curve_is_the_envelope_of_model_and_experiment(item_class, loop_class, index):
    loop = loop_class()
    loop.items = [
        item_class(**{index: 1.}, intensity_plus=4., intensity_plus_sigma=3., intensity_minus=1.,
                   intensity_minus_sigma=4., intensity_plus_net=1., intensity_minus_net=1., intensity_bkg_calc=1.),
        item_class(**{index: 2.}, intensity_plus=1., intensity_plus_sigma=0., intensity_minus=1.,
                   intensity_minus_sigma=0., intensity_plus_net=5., intensity_minus_net=2., intensity_bkg_calc=1.)]
    np_x, np_y = loop.calc_upper_curve()
    # experiment I+ + I- + sigma: 4 + 1 + 5 = 10 and 2; model: 3 and 8
    assert numpy.allclose(np_x, [1., 2.])
    assert numpy.allclose(np_y, [10., 8.])


def test_upper_curve_without_model():
    loop = PdProcL()
    loop.items = [PdProc(ttheta=1., intensity=4., intensity_sigma=2.)]
    assert loop.calc_upper_curve() == (None, None)
