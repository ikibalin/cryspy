"""Background given by points, shared by pd_background and
tof_backgroundpoint."""
import numpy
import pytest

from cryspy.C_item_loop_classes.cl_1_pd_background import PdBackground, PdBackgroundL
from cryspy.C_item_loop_classes.cl_1_tof_background_by_points import TOFBackgroundPoint, TOFBackgroundPointL


@pytest.mark.parametrize("item_class, loop_class, index",
                         [(PdBackground, PdBackgroundL, "ttheta"), (TOFBackgroundPoint, TOFBackgroundPointL, "time")])
def test_interpolation_between_points(item_class, loop_class, index):
    loop = loop_class()
    assert numpy.allclose(loop.interpolate_by_points(numpy.array([1., 2.])), [0., 0.])
    loop.items = [item_class(**{index: 10.}, intensity=1.), item_class(**{index: 20.}, intensity=3.)]
    # linear inside, the value of the edge point outside
    assert numpy.allclose(loop.interpolate_by_points(numpy.array([5., 15., 25.])), [1., 2., 3.])
