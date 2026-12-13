"""The unpolarized intensity of the points of a 1D powder pattern, shared by
the measured and processed loops (C_item_loop_classes.intensity_points)."""
import numpy

from cryspy.C_item_loop_classes.cl_1_pd_meas import PdMeas, PdMeasL
from cryspy.C_item_loop_classes.cl_1_tof_proc import TOFProc, TOFProcL


def test_sum_of_the_polarizations_and_its_sigma():
    loop = PdMeasL()
    loop.items = [PdMeas(ttheta=10., intensity_plus=3., intensity_plus_sigma=3.,
                         intensity_minus=1., intensity_minus_sigma=4.),
                  PdMeas(ttheta=10.1, intensity_plus=2., intensity_plus_sigma=0.,
                         intensity_minus=2., intensity_minus_sigma=1.)]
    intensity, sigma = loop.take_intensity_sum()
    assert numpy.allclose(intensity, [4., 4.]) and numpy.allclose(sigma, [5., 1.])


def test_unpolarized_intensity():
    loop = TOFProcL()
    loop.items = [TOFProc(time=1000., intensity=7., intensity_sigma=2.)]
    intensity, sigma = loop.take_intensity_sum()
    assert numpy.allclose(intensity, [7.]) and numpy.allclose(sigma, [2.])
