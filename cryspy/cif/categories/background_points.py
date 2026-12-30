"""Background of a 1D powder pattern given by points (2theta in degrees or
time in microseconds, intensity), shared by pd_background and
tof_backgroundpoint. The class here is a mixin: the loop categories
(LoopN) take it as the first base class.
"""
import numpy
import scipy.optimize

from cryspy.numerics.objects import form_items_by_dictionary
from cryspy.numerics.profiles.background_points import (
    calc_background_by_points,
    calc_background_by_smoothing,
    calc_chi_sq_of_shifted_background,
    calc_width_of_strongest_peak,
    fit_background_points,
)
from cryspy.numerics.profiles.powder_peaks import calc_background_point_indices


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

    def form_points_by_profile(self, position, intensity, intensity_sigma, step: float) -> None:
        """Points of the background found from a measured profile (positions in increasing order).

        The peaks of the measured intensity are cut off by smoothing in a
        window of the width step (the units of the positions), at least
        three widths of the strongest peak, and the result, kept under the
        pattern within two sigmas and shifted to fit the profile best, is
        the background. It is described by the fewest points whose linear
        interpolation stays within the sigma of the data (at least 2 % of
        the range of the background). The old points are replaced.
        """
        position = numpy.asarray(position, dtype=float)
        intensity = numpy.asarray(intensity, dtype=float)
        intensity_sigma = numpy.asarray(intensity_sigma, dtype=float)
        step_position = float(numpy.median(numpy.diff(position))) if position.size > 1 else 1.
        # a window narrower than the peaks keeps them in the background
        step = max(float(step), 3. * calc_width_of_strongest_peak(position, intensity))
        step_n = max(int(step / step_position), 1)
        intensity_bkg = calc_background_by_smoothing(intensity, step_n=step_n)
        # where overlapping peaks keep the smoothed curve up it is put under
        # the pattern (within the noise), else the shift fitted below drags the
        # whole background far under the pattern when the sigmas are small
        intensity_bkg = numpy.minimum(intensity_bkg, intensity + 2. * intensity_sigma)
        res = scipy.optimize.minimize(
            lambda p: calc_chi_sq_of_shifted_background(intensity_bkg, intensity, intensity_sigma, p), 0.)
        intensity_bkg += res["x"]
        tolerance = max(float(numpy.median(intensity_sigma)), 0.02 * float(numpy.ptp(intensity_bkg)))
        index = calc_background_point_indices(position, intensity_bkg, tolerance)
        setattr(self, f"numpy_{self.ATTR_POSITION}", position[index])
        self.numpy_intensity = intensity_bkg[index]
        self.items = []
        self.numpy_to_items()
        self.form_missing_ids()

    def form_intensities_by_fit(self, position, target, sigma, flag_in) -> float:
        """Intensities of the points fitting target by weighted linear least squares.

        The background is linear between the points and extended linearly
        beyond the end points, as in the calculation of the pattern, so the
        intensities minimizing chi_sq are found exactly
        (fit_background_points). The positions of the points and the flags
        of refinement are kept.

        Parameters
        ----------
        position : numpy.ndarray
            Positions of the points of the pattern (n,), the units of the points.
        target : numpy.ndarray
            Measured intensity minus the calculated peaks (n,).
        sigma : numpy.ndarray
            Sigma of the measured intensity (n,).
        flag_in : numpy.ndarray
            Points taken into account (n,), bool.

        Returns
        -------
        float
            chi_sq of the background.
        """
        position, target, sigma = (numpy.asarray(value, dtype=float) for value in (position, target, sigma))
        flag = numpy.asarray(flag_in, dtype=bool) & numpy.isfinite(target) & (sigma > 0.)
        weight = numpy.where(flag, 1. / numpy.square(numpy.where(flag, sigma, 1.)), 0.)
        x_point = numpy.array(getattr(self, self.ATTR_POSITION), dtype=float)
        order = numpy.argsort(x_point)
        y_point, chi_sq = fit_background_points(position[flag], target[flag], weight[flag], x_point[order])
        intensity = numpy.zeros(x_point.size, dtype=float)
        intensity[order] = y_point
        self.numpy_intensity = intensity
        self.numpy_to_items()
        return chi_sq

    def take_background_at(self, position) -> numpy.ndarray:
        """Background at the positions (n,) as in the calculation of the
        pattern: linear between the points, extended linearly beyond them."""
        x_point = numpy.array(getattr(self, self.ATTR_POSITION), dtype=float)
        order = numpy.argsort(x_point)
        return calc_background_by_points(position, x_point[order],
                                         numpy.array(self.intensity, dtype=float)[order])
