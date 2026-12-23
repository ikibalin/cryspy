"""Processed (measured and calculated) intensities of a 1D powder pattern
(constant wavelength or time of flight), shared by pd_proc and tof_proc.

A point has the position of the pattern (ATTR_INDEX of the loop: 2theta in
degrees or time in microseconds), the measured intensities (for the two
polarizations of the beam or unpolarized, with sigma), the calculated net
intensities intensity_plus_net, intensity_minus_net, the calculated
background intensity_bkg_calc and the flag excluded. The class here is a
mixin: the loop categories (LoopN) take it as the first base class.
"""
import numpy
import scipy.optimize

from cryspy.cif.categories.intensity_points import L_POLARIZED, L_UNPOLARIZED, IntensityPointsLoop
from cryspy.numerics.agreement_factors import calc_agreement_factors
from cryspy.numerics.optional_import import optional_module

plt = optional_module("matplotlib.pyplot")

L_MODEL = ("intensity_plus_net", "intensity_minus_net")


class ProcessedIntensityLoop(IntensityPointsLoop):
    """The processed points of a pattern; AXIS_LABEL is the label of the
    position of the points in the plots."""

    def _take_polarized(self) -> tuple:
        """Positions, measured I+ + I-, I+ - I-, their common sigma and the
        calculated I+ - I- (net)."""
        np_x, np_up, np_sup, np_down, np_sdown, np_up_mod, np_down_mod = self._take_arrays(L_POLARIZED + L_MODEL)
        np_sigma = numpy.sqrt(numpy.square(np_sup)+numpy.square(np_sdown))
        return np_x, np_up + np_down, np_up - np_down, np_sigma, np_up_mod - np_down_mod

    def _take_excluded(self):
        return numpy.array(self.excluded, dtype=bool)

    def take_background_target(self) -> tuple:
        """Measured intensity (up + down) minus the calculated peaks, its
        sigma and the points taken into account (not excluded, finite):
        the target of a fit of the background, shapes (n,)."""
        y_obs, sigma = (numpy.asarray(value, dtype=float) for value in self.take_intensity_sum())
        net = numpy.array(self.intensity_plus_net, dtype=float) + numpy.array(self.intensity_minus_net, dtype=float)
        target = y_obs - net
        flag_in = numpy.isfinite(target) & (sigma > 0.)
        if self.is_attribute("excluded"):
            flag_in &= ~self._take_excluded()
        return target, sigma, flag_in

    def form_background_estimate(self, background, position) -> "scipy.optimize.OptimizeResult":
        """Intensities of the background (points or coefficients) fitted to
        the measured minus the calculated pattern by linear least squares at
        the positions (n,) of the points of the pattern; intensity_bkg_calc
        is set. The flags of refinement are kept."""
        target, sigma, flag_in = self.take_background_target()
        chi_sq = background.form_intensities_by_fit(position, target, sigma, flag_in)
        self.numpy_intensity_bkg_calc = background.take_background_at(position)
        self.numpy_to_items()
        return scipy.optimize.OptimizeResult(
            fun=chi_sq, success=True, nfev=1,
            message=f"Linear least squares of the background: chi_sq {chi_sq:.6g} at {int(flag_in.sum())} points.")

    def calc_upper_curve(self):
        """Upper envelope of the unpolarized model and experiment.

        The model is I_plus_net + I_minus_net + background, the experiment
        is I_plus + I_minus (or I) plus its sigma. Labels of peaks are put
        above this curve in the plots.

        Returns
        -------
        tuple
            (position of the points: 2theta in degrees or time in
            microseconds, intensity) as numpy arrays of float, shape
            (n_point,), or (None, None) when the calculated intensities
            are not given.
        """
        if not self._has_attributes(L_MODEL + ("intensity_bkg_calc", )):
            return None, None
        np_x, np_up_mod, np_down_mod, np_bkg = self._take_arrays(L_MODEL + ("intensity_bkg_calc", ))
        np_y = np_up_mod + np_down_mod + np_bkg
        if self._has_attributes(L_POLARIZED):
            np_x, np_up, np_sup, np_down, np_sdown = self._take_arrays(L_POLARIZED)
            np_y = numpy.fmax(np_y, np_up + np_down + numpy.sqrt(numpy.square(np_sup) + numpy.square(np_sdown)))
        elif self._has_attributes(L_UNPOLARIZED):
            np_x, np_sum, np_sigma = self._take_arrays(L_UNPOLARIZED)
            np_y = numpy.fmax(np_y, np_sum + np_sigma)
        return np_x, np_y

    def plots(self):
        return [self.plot_sum_diff()]

    def plot_sum_diff(self):
        """Plot the measured and calculated unpolarized signal and, for
        polarized data, the polarized one (difference of the intensities
        for the two polarizations)."""
        flag_polarized = self._has_attributes(L_POLARIZED + L_MODEL + ("intensity_bkg_calc", ))
        if not (flag_polarized or self._has_attributes(("intensity", ) + L_MODEL + ("intensity_bkg_calc", ))):
            return None
        fig = plt.figure(constrained_layout=False)
        if flag_polarized:
            gs = fig.add_gridspec(nrows=3, ncols=1, hspace=0, height_ratios=[7, 1, 7])
        else:
            gs = fig.add_gridspec(nrows=2, ncols=1, hspace=0, height_ratios=[14, 1])
        ax_1 = fig.add_subplot(gs[0, 0])
        ax_3 = fig.add_subplot(gs[1, 0], sharex=ax_1)
        ax_3.set_yticks([])
        ax_1.set_ylabel('Intensity (arb.u.)')

        np_x, np_up_mod, np_down_mod, np_bkg = self._take_arrays(L_MODEL + ("intensity_bkg_calc", ))
        np_sum_mod = np_up_mod + np_down_mod + np_bkg
        if flag_polarized:
            _, np_sum, np_diff, np_sigma, np_diff_mod = self._take_polarized()
        else:
            _, np_sum, np_sigma = self._take_arrays(L_UNPOLARIZED)
        chi_sq_per_n = self._plot_unpolarized(ax_1, np_x, np_sum, np_sigma, np_sum_mod, np_bkg)
        if flag_polarized:
            ax_2 = fig.add_subplot(gs[2, 0], sharex=ax_1)
            ax_2.set_xlabel(self.AXIS_LABEL)
            ax_2.set_ylabel('Intensity (arb.u.)')
            chi_sq_diff_per_n = self._plot_polarized(ax_2, np_x, np_diff, np_sigma, np_diff_mod)
            ax_1.set_title(f"Unpolarized ($\\chi^2/n = ${chi_sq_per_n:.2f}) and polarized "
                           f"($\\chi^2/n = ${chi_sq_diff_per_n:.2f}) signals")
        else:
            ax_1.set_xlabel(self.AXIS_LABEL)
            ax_1.set_title(f"Unpolarized signal $\\chi^2/n = ${chi_sq_per_n:.2f}")
        fig.tight_layout()
        return (fig, ax_1)

    def _plot_unpolarized(self, ax, np_x, np_sum, np_sigma, np_sum_mod, np_bkg) -> float:
        """Draw the measured unpolarized signal (the excluded points in
        red), the model, the background and the difference below; give
        chi_sq/n of the included points."""
        np_excl = self._take_excluded()
        np_notexcl = numpy.logical_not(np_excl)
        chi_sq_per_n = calc_agreement_factors(np_sum, np_sigma, np_sum_mod, flag_in=np_notexcl)["chi_sq_per_n"]
        ax.fill_between(np_x, np_sum - np_sigma, np_sum + np_sigma, where=np_notexcl, color="k", alpha=0.4,
                        label="experiment")
        if numpy.any(np_excl):
            ax.fill_between(np_x, np_sum - np_sigma, np_sum + np_sigma, where=np_excl, color="r", alpha=0.5,
                            label="excluded")
        y_min = ax.get_ylim()[0]
        shift = y_min - ((np_sum - np_sum_mod)[np_notexcl]).max()
        ax.plot(np_x, np_notexcl.astype(int) * (np_sum - np_sum_mod) + shift, "r-", alpha=0.5, label="difference")
        ax.plot(np_x, np_sum_mod, "-", color="blue", label="model", linewidth=1)
        ax.plot([np_x.min(), np_x.max()], [shift, shift], "k:")
        ax.plot(np_x, np_bkg, "b:", label="background")
        ax.legend(loc='upper right')
        return chi_sq_per_n

    @staticmethod
    def _plot_polarized(ax, np_x, np_diff, np_sigma, np_diff_mod) -> float:
        """Draw the measured and calculated polarized signal and the
        difference below; give chi_sq/n."""
        chi_sq_per_n = calc_agreement_factors(np_diff, np_sigma, np_diff_mod)["chi_sq_per_n"]
        ax.plot([np_x.min(), np_x.max()], [0., 0.], "b:")
        ax.fill_between(np_x, np_diff - np_sigma, np_diff + np_sigma, color="k", alpha=0.4, label="experiment")
        y_min = ax.get_ylim()[0]
        shift = y_min - (np_diff - np_diff_mod).max()
        ax.plot([np_x.min(), np_x.max()], [shift, shift], "k:")
        ax.plot(np_x, np_diff - np_diff_mod + shift, "r-", alpha=0.5, label="difference")
        ax.plot(np_x, np_diff_mod, "b-", label="model", linewidth=1)
        ax.legend(loc='upper right')
        return chi_sq_per_n

    def plot_diff(self):
        """Plot the measured and calculated polarized signal (difference of
        the intensities for the two polarizations)."""
        if not self._has_attributes(L_POLARIZED + L_MODEL):
            return None
        fig, ax = plt.subplots()
        ax.set_xlabel(self.AXIS_LABEL)
        ax.set_ylabel('Intensity (arb.u.)')
        np_x, _, np_diff, np_sigma, np_diff_mod = self._take_polarized()
        chi_sq_per_n = self._plot_polarized(ax, np_x, np_diff, np_sigma, np_diff_mod)
        ax.set_title(f"Polarized signal $\\chi^2/n = ${chi_sq_per_n:.2f}")
        fig.tight_layout()
        return (fig, ax)
