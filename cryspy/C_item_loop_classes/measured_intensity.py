"""Measured intensities of a 1D powder pattern (constant wavelength or time
of flight), shared by pd_meas and tof_meas.

A point has the position of the pattern (ATTR_INDEX of the loop: 2theta in
degrees or time in microseconds) and either the intensities for the two
polarizations of the beam (intensity_plus, intensity_minus) or the
unpolarized intensity, each with its sigma. The classes here are mixins:
the categories (ItemN, LoopN) take them as first base classes.
"""
import numpy

from cryspy.A_functions_base.function_1_objects import form_items_by_dictionary
from cryspy.A_functions_base.optional_import import optional_module

plt = optional_module("matplotlib.pyplot")

L_POLARIZED = ("intensity_plus", "intensity_plus_sigma", "intensity_minus", "intensity_minus_sigma")
L_UNPOLARIZED = ("intensity", "intensity_sigma")


class MeasuredIntensityItem:
    """A measured point: the sigma of a count not given is its square
    root."""

    def apply_constraints(self):
        """Apply constraints."""
        keys = self.__dict__.keys()
        if (("intensity_plus" in keys) & ("intensity_plus_sigma" not in keys)):
            self.intensity_plus_sigma = (self.intensity_plus)**0.5
        if (("intensity_minus" in keys) & ("intensity_minus_sigma" not in keys)):
            self.intensity_minus_sigma = (self.intensity_minus)**0.5
        if (("intensity" in keys) & ("intensity_sigma" not in keys)):
            self.intensity_sigma = (self.intensity)**0.5


class MeasuredIntensityLoop:
    """The measured points of a pattern; AXIS_LABEL is the label of the
    position of the points in the plots."""

    AXIS_LABEL = ""

    def __init__(self, loop_name: str = None, **kwargs):
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def is_polarized(self):
        """Give True if polaraized data are defined."""
        flag = False
        if len(self.items) != 0:
            items_0 = self.items[0]
            flag_up = items_0.is_attribute("intensity_plus")
            flag_down = items_0.is_attribute("intensity_minus")
            flag = flag_up & flag_down
        return flag

    def apply_constraints(self):
        """Redefined applyied constraints."""
        for item in self.items:
            item.apply_constraints()

    def _has_attributes(self, l_name) -> bool:
        return all(self.is_attribute(name) for name in (self.ATTR_INDEX, ) + tuple(l_name))

    def _take_arrays(self, l_name) -> list:
        """The positions of the points and the columns l_name as arrays."""
        return [numpy.array(getattr(self, name), dtype=float) for name in (self.ATTR_INDEX, ) + tuple(l_name)]

    def _take_sum_and_difference(self) -> tuple:
        """Positions, I+ + I-, I+ - I- and their common sigma."""
        np_x, np_up, np_sup, np_down, np_sdown = self._take_arrays(L_POLARIZED)
        np_sigma = numpy.sqrt(numpy.square(np_sup)+numpy.square(np_sdown))
        return np_x, np_up + np_down, np_up - np_down, np_sigma

    def _start_plot(self, ax, title: str):
        ax.set_title(title)
        ax.set_xlabel(self.AXIS_LABEL)
        ax.set_ylabel('Intensity (arb.u.)')

    def plots(self):
        return [self.plot_plus_minus(), self.plot_sum_diff()]

    def plot_plus_minus(self):
        """Plot the measured intensities for the two polarizations."""
        if not self._has_attributes(L_POLARIZED):
            return None
        fig, ax = plt.subplots()
        self._start_plot(ax, r"$I_{plus}$ and $I_{minus}$")
        np_x, np_up, np_sup, np_down, np_sdown = self._take_arrays(L_POLARIZED)
        ax.fill_between(np_x, (np_up-np_sup), (np_up+np_sup), color="r", alpha=0.4, label="plus")
        ax.fill_between(np_x, (np_down-np_sdown), (np_down+np_sdown), color="b", alpha=0.4, label="minus")
        ax.legend(loc='upper right')
        fig.tight_layout()
        return (fig, ax)

    def plot_sum_diff(self):
        """Plot the measured sum and difference of the intensities for the
        two polarizations (the unpolarized signal without polarization)."""
        if not self._has_attributes(L_POLARIZED):
            return self.plot_sum()
        fig, (ax_1, ax_2) = plt.subplots(2)
        self._start_plot(ax_1, r"Unpolarized signal: $I_{plus}$ + $I_{minus}$")
        self._start_plot(ax_2, r"Polarized signal: $I_{plus}$ - $I_{minus}$")
        np_x, np_sum, np_diff, np_sigma = self._take_sum_and_difference()
        ax_1.fill_between(np_x, (np_sum-np_sigma), (np_sum+np_sigma), color="k", alpha=0.4, label="experiment")
        ax_1.legend(loc='upper right')
        ax_2.plot([np_x.min(), np_x.max()], [0., 0.], "k:")
        ax_2.fill_between(np_x, (np_diff-np_sigma), (np_diff+np_sigma), color="k", alpha=0.4, label="experiment")
        ax_2.legend(loc='upper right')
        fig.tight_layout()
        return (fig, ax_1)

    def plot_sum(self):
        """Plot the measured unpolarized signal."""
        fig, ax = plt.subplots()
        self._start_plot(ax, "Unpolarized signal")
        if self._has_attributes(L_POLARIZED):
            np_x, np_sum, _, np_sigma = self._take_sum_and_difference()
            ax.fill_between(np_x, (np_sum-np_sigma), (np_sum+np_sigma), color="k", alpha=0.4, label="experiment")
        elif self._has_attributes(L_UNPOLARIZED):
            np_x, np_sum, np_sigma = self._take_arrays(L_UNPOLARIZED)
            ax.fill_between(np_x, (np_sum-np_sigma), (np_sum+np_sigma), color="k", alpha=0.4, label="experiment")
        ax.legend(loc='upper right')
        fig.tight_layout()
        return (fig, ax)

    def plot_diff(self):
        """Plot the measured polarized signal (difference of the
        intensities for the two polarizations)."""
        if not self._has_attributes(L_POLARIZED):
            return None
        fig, ax = plt.subplots()
        self._start_plot(ax, r"Polarized signal: $I_{plus}$ - $I_{minus}$")
        np_x, _, np_diff, np_sigma = self._take_sum_and_difference()
        ax.plot([np_x.min(), np_x.max()], [0., 0.], "k:")
        ax.fill_between(np_x, (np_diff-np_sigma), (np_diff+np_sigma), color="k", alpha=0.4, label="experiment")
        ax.legend(loc='upper right')
        fig.tight_layout()
        return (fig, ax)
