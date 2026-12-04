"""Measured intensities of 1D powder patterns shared by pd_meas and
tof_meas."""
import pytest

from cryspy.C_item_loop_classes.cl_1_pd_meas import PdMeas, PdMeasL
from cryspy.C_item_loop_classes.cl_1_tof_meas import TOFMeas, TOFMeasL


@pytest.mark.parametrize("item_class, loop_class, index", [(PdMeas, PdMeasL, "ttheta"), (TOFMeas, TOFMeasL, "time")])
def test_sigma_of_counts_and_polarization(item_class, loop_class, index):
    loop_polarized = loop_class()
    loop_polarized.items = [item_class(**{index: 1.}, intensity_plus=4., intensity_minus=9.)]
    loop_polarized.apply_constraints()
    assert loop_polarized.is_polarized()
    assert loop_polarized.items[0].intensity_plus_sigma == pytest.approx(2.)
    assert loop_polarized.items[0].intensity_minus_sigma == pytest.approx(3.)

    loop_unpolarized = loop_class()
    loop_unpolarized.items = [item_class(**{index: 1.}, intensity=16., intensity_sigma=1.)]
    loop_unpolarized.apply_constraints()
    assert not loop_unpolarized.is_polarized()
    assert loop_unpolarized.items[0].intensity_sigma == pytest.approx(1.)
