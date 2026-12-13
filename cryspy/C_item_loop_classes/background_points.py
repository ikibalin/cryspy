"""Background of a 1D powder pattern given by points (2theta in degrees or
time in microseconds, intensity), shared by pd_background and
tof_backgroundpoint. The class here is a mixin: the loop categories
(LoopN) take it as the first base class.
"""
import numpy

from cryspy.A_functions_base.function_1_objects import form_items_by_dictionary


class BackgroundPointsLoop:
    """Points of the background; ATTR_POSITION is their position (2theta,
    time), ATTR_INDEX their id."""

    ATTR_POSITION: str

    def __init__(self, loop_name: str = None, **kwargs):
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def interpolate_by_points(self, position):
        """Background at the positions (n_point,) of the pattern, in the
        units of the points: linear between the points, constant outside,
        zero without points."""
        l_position = getattr(self, self.ATTR_POSITION)
        if len(l_position) == 0:
            return numpy.zeros(numpy.size(position), dtype=float)
        return numpy.interp(position, numpy.array(l_position, dtype=float),
                            numpy.array(self.intensity, dtype=float))
