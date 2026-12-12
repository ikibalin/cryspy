"""Points of a 1D powder pattern (constant wavelength or time of flight)
with measured intensities, shared by the measured (pd_meas, tof_meas) and
the processed (pd_proc, tof_proc) loops.

A point has the position of the pattern (ATTR_INDEX of the loop: 2theta in
degrees or time in microseconds) and either the intensities for the two
polarizations of the beam (intensity_plus, intensity_minus) or the
unpolarized intensity, each with its sigma. The class here is a mixin of
measured_intensity.MeasuredIntensityLoop and
processed_intensity.ProcessedIntensityLoop.
"""
import numpy

from cryspy.A_functions_base.function_1_objects import form_items_by_dictionary

L_POLARIZED = ("intensity_plus", "intensity_plus_sigma", "intensity_minus", "intensity_minus_sigma")
L_UNPOLARIZED = ("intensity", "intensity_sigma")


class IntensityPointsLoop:
    """The points of a pattern with measured intensities; AXIS_LABEL is the
    label of the position of the points in the plots."""

    AXIS_LABEL = ""

    def __init__(self, loop_name: str = None, **kwargs):
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def _has_attributes(self, l_name) -> bool:
        return all(self.is_attribute(name) for name in (self.ATTR_INDEX, ) + tuple(l_name))

    def _take_arrays(self, l_name) -> list:
        """The positions of the points and the columns l_name as arrays."""
        return [numpy.array(getattr(self, name), dtype=float) for name in (self.ATTR_INDEX, ) + tuple(l_name)]

    def take_intensity_sum(self) -> tuple:
        """(intensity, sigma) of the points, arrays: the sum of the two
        polarizations with the sigmas added in quadrature for polarized data
        (the unpolarized pattern), else the unpolarized intensity."""
        if self.is_attribute("intensity_plus") and self.is_attribute("intensity_minus"):
            _, np_up, np_sup, np_down, np_sdown = self._take_arrays(L_POLARIZED)
            return np_up + np_down, numpy.sqrt(numpy.square(np_sup) + numpy.square(np_sdown))
        _, np_intensity, np_sigma = self._take_arrays(L_UNPOLARIZED)
        return np_intensity, np_sigma
