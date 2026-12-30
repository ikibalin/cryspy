"""Description of Pd class."""
__author__ = 'ikibalin'
__version__ = "2020_08_19"


import numpy

from cryspy.cif.base.datan import DataN, take_items_by_class
from cryspy.cif.categories.chi2 import Chi2
from cryspy.cif.categories.diffrn_radiation import DiffrnRadiation
from cryspy.cif.categories.exclude import ExcludeL
from cryspy.cif.categories.extinction import Extinction
from cryspy.cif.categories.field_averaging import FieldAveraging
from cryspy.cif.categories.phase import PhaseL
from cryspy.cif.categories.range import Range
from cryspy.cif.categories.refine_ls import RefineLs
from cryspy.cif.categories.refln import ReflnL
from cryspy.cif.categories.refln_susceptibility import ReflnSusceptibilityL
from cryspy.cif.categories.setup import Setup
from cryspy.cif.categories.stacking_fault import StackingFaultL
from cryspy.cif.categories.texture import TextureL
from cryspy.cif.categories.texture_sh import (
    SampleGoniometer,
    TextureShCoefficientL,
    TextureShL,
)
from cryspy.cif.categories.tof_background import TOFBackground
from cryspy.cif.categories.tof_background_by_points import TOFBackgroundPointL
from cryspy.cif.categories.tof_intensity_incident import TOFIntensityIncident
from cryspy.cif.categories.tof_meas import TOFMeasL
from cryspy.cif.categories.tof_parameters import TOFParameters
from cryspy.cif.categories.tof_peak import TOFPeakL
from cryspy.cif.categories.tof_proc import TOFProcL
from cryspy.cif.categories.tof_profile import TOFProfile
from cryspy.cif.functions.report_powder import (
    report_powder_experiment,
)
from cryspy.numerics.plot_peak_labels import (
    add_interactive_peak_labels,
    form_hkl_labels,
)


class TOF(DataN):
    """
    Time-of-flight powder diffraction (polarized or unpolarized neutrons, 1d).

    Data items in the TOF category record details about
    powder diffraction measurements by Time of FLight.

    Methods
    -------
        - calc_profile

    Attributes
    ----------
        - setup, tof_profile, phase, tof_background, tof_meas (mandatory)
        - diffrn_radiation, chi2, range, extinction,
          texture, stacking_fault, exclude, tof_proc, tof_peak, refine_ls, refln_#phase_name
          refln_susceptibility_#phase_name (optional)
    """

    CLASSES_MANDATORY = (TOFParameters, TOFProfile, PhaseL, TOFMeasL)
    CLASSES_OPTIONAL = (
        FieldAveraging,
        TOFBackground,
        TOFBackgroundPointL,
        DiffrnRadiation,
        Chi2,
        Range,
        Extinction,
        TextureL,
        TextureShL,
        TextureShCoefficientL,
        StackingFaultL,
        SampleGoniometer,
        TOFIntensityIncident,
        ExcludeL,
        TOFProcL,
        TOFPeakL,
        RefineLs,
        ReflnL,
        ReflnSusceptibilityL,
        Setup,
    )

    CLASSES = CLASSES_MANDATORY + CLASSES_OPTIONAL

    PREFIX = "tof"

    # default values for the parameters
    D_DEFAULT = {}

    def __init__(self, data_name=None, **kwargs) -> None:
        super().__init__()

        self.__dict__["items"] = []
        self.__dict__["data_name"] = data_name

        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def apply_constraints(self):
        """Apply constraints."""
        pass

    def report(self):
        """Agreement with the model, phases and refinement summary."""
        return report_powder_experiment(self)

    def plots(self):
        if self.is_attribute("tof_proc"):
            tof_proc = self.tof_proc
            fig_s, ax_s = tof_proc.plot_sum_diff()
            ax_s = fig_s.axes[0]
            ax_hkl = fig_s.axes[1]
            ax_s.set_title(self.data_name + " - "+ax_s.title.get_text())
            y_min_s, y_max_s = ax_hkl.get_ylim()
            y_dist_s = y_max_s-y_min_s
            y_step_s = 0.
            l_peaks = []
            for item in self.items:
                if isinstance(item, TOFPeakL):
                    np_time = item.numpy_time
                    lines = ax_hkl.plot(np_time, 0.*np_time+y_min_s -
                                        y_step_s, "|", label=item.loop_name)
                    y_step_s += 0.05*y_dist_s
                    l_peaks.append((
                        np_time,
                        form_hkl_labels(item.index_h, item.index_k, item.index_l),
                        lines[0].get_color()))
            res = []
            ax_s.legend(loc='upper right')
            np_time_curve, np_curve = tof_proc.calc_upper_curve()
            add_interactive_peak_labels(
                ax_s, l_peaks, x_curve=np_time_curve, y_curve=np_curve,
                n_visible=5)
            res.append((fig_s, ax_s))
            return res
        elif self.is_attribute("tof_meas"):
            return self.tof_meas.plots()

    def get_dictionary(self):
        dict_tof = super().get_dictionary()

        tof_meas, range_, exclude = None, None, None

        l_obj = take_items_by_class(self, (Range, ))
        if len(l_obj) > 0:
            range_ = l_obj[0]

        l_obj = take_items_by_class(self, (ExcludeL, ))
        if len(l_obj) > 0:
            exclude = l_obj[0]

        l_obj = take_items_by_class(self, (TOFMeasL, ))
        if len(l_obj) > 0:
            tof_meas = l_obj[0]

        if tof_meas is not None:
            time = numpy.array(tof_meas.time, dtype=float)

            time_min = range_.time_min
            time_max = range_.time_max
            dict_tof["time_min"] = time_min
            dict_tof["time_max"] = time_max

            flag_in = numpy.logical_and(
                time >= time_min,
                time <= time_max)

            dict_tof["time"] = time[flag_in]
            if tof_meas.is_attribute("intensity_plus"):
                int_plus = numpy.array(
                    tof_meas.intensity_plus, dtype=float)[flag_in]
                s_int_plus = numpy.array(
                    tof_meas.intensity_plus_sigma, dtype=float)[flag_in]
                int_minus = numpy.array(
                    tof_meas.intensity_minus, dtype=float)[flag_in]
                s_int_minus = numpy.array(
                    tof_meas.intensity_minus_sigma, dtype=float)[flag_in]
                dict_tof["signal_exp_plus"] = numpy.stack(
                    [int_plus, s_int_plus], axis=0)
                dict_tof["signal_exp_minus"] = numpy.stack(
                    [int_minus, s_int_minus], axis=0)
            else:
                int_sum = numpy.array(tof_meas.intensity, dtype=float)[flag_in]
                s_int_sum = numpy.array(
                    tof_meas.intensity_sigma, dtype=float)[flag_in]
                dict_tof["signal_exp"] = numpy.stack(
                    [int_sum, s_int_sum], axis=0)

            time_in_range = time[flag_in]
            flag_exclude = numpy.zeros(time_in_range.shape, dtype=bool)
            if exclude is not None:
                for item_e in exclude.items:
                    flag_in_1 = numpy.logical_and(
                        time_in_range >= item_e.time_min,
                        time_in_range <= item_e.time_max)
                    flag_exclude = numpy.logical_or(flag_exclude, flag_in_1)
            dict_tof["excluded_points"] = flag_exclude

        return dict_tof

    def get_matching_peaks(self) -> dict:
        """Reflections and integrated intensities of the loops tof_peak (one
        per phase, keys are the phase labels in lower case) for the profile
        matching with fixed intensities (rhochi_profile_matching)."""
        from cryspy.model.pd import take_matching_peaks
        return take_matching_peaks(self, TOFPeakL)

    def take_values_not_by_paths(self, ddict_diffrn, l_parameter_name: list = None, l_sigma: list = None):  # noqa: PLR0912, PLR0915
        keys = ddict_diffrn.keys()
        for name in ("texture_sh", "texture_sh_coefficient", "stacking_fault"):
            if self.is_attribute(name):
                getattr(self, name).take_parameters_from_dictionary(
                    ddict_diffrn, l_parameter_name=list(l_parameter_name or []),
                    l_sigma=list(l_sigma) if l_sigma is not None else [])
        if (("signal_plus" in keys) and ("signal_minus" in keys)):
            tof_proc = TOFProcL()
            tof_proc.numpy_time = numpy.round(ddict_diffrn["time"], decimals=5)
            tof_proc.numpy_intensity_plus_net = numpy.round(
                ddict_diffrn["signal_plus"], decimals=5)
            tof_proc.numpy_intensity_minus_net = numpy.round(
                ddict_diffrn["signal_minus"], decimals=5)
            if "signal_exp_plus" in keys:
                tof_proc.numpy_intensity_plus = numpy.round(
                    ddict_diffrn["signal_exp_plus"][0], decimals=5)
                tof_proc.numpy_intensity_plus_sigma = numpy.round(
                    ddict_diffrn["signal_exp_plus"][1], decimals=5)
                tof_proc.numpy_intensity_minus = numpy.round(
                    ddict_diffrn["signal_exp_minus"][0], decimals=5)
                tof_proc.numpy_intensity_minus_sigma = numpy.round(
                    ddict_diffrn["signal_exp_minus"][1], decimals=5)
            else:
                tof_proc.numpy_intensity = numpy.round(
                    ddict_diffrn["signal_exp"][0], decimals=5)
                tof_proc.numpy_intensity_sigma = numpy.round(
                    ddict_diffrn["signal_exp"][1], decimals=5)
            tof_proc.numpy_intensity_bkg_calc = numpy.round(
                ddict_diffrn["signal_background"], decimals=5)
            tof_proc.numpy_excluded = ddict_diffrn["excluded_points"]
            tof_proc.numpy_to_items()
            self.tof_proc = tof_proc

        l_tof_peak = []
        l_refln = []
        for item_phase in self.phase.items:
            dict_crystal = ddict_diffrn.get("phases", {}).get(item_phase.label.lower())
            if dict_crystal is not None:
                dict_crystal_keys = dict_crystal.keys()
                if (("index_hkl" in dict_crystal_keys) and ("time_hkl" in dict_crystal_keys)):
                    index_hkl = dict_crystal["index_hkl"]
                    time_hkl = dict_crystal["time_hkl"]

                    tof_peak = TOFPeakL(loop_name=item_phase.label)
                    # the integrated intensities with all the factors (as pd_peak): a
                    # pattern calculated from tof_peak is the calculated one
                    int_plus_max, int_minus_max = None, None
                    if "iint_plus_with_factors" in dict_crystal_keys:
                        int_plus_max = dict_crystal["iint_plus_with_factors"]

                    if "iint_minus_with_factors" in dict_crystal_keys:
                        int_minus_max = dict_crystal["iint_minus_with_factors"]

                    if "f_nucl" in dict_crystal_keys:
                        refln = ReflnL(loop_name=item_phase.label)
                        refln.numpy_index_h = index_hkl[0]
                        refln.numpy_index_k = index_hkl[1]
                        refln.numpy_index_l = index_hkl[2]
                        refln.numpy_a_calc = dict_crystal["f_nucl"].real
                        refln.numpy_b_calc = dict_crystal["f_nucl"].imag
                        refln.numpy_to_items()
                        l_refln.append(refln)

                    if not((int_plus_max is None) and (int_minus_max is None)):
                        tof_peak.numpy_index_h = index_hkl[0]
                        tof_peak.numpy_index_k = index_hkl[1]
                        tof_peak.numpy_index_l = index_hkl[2]
                        tof_peak.numpy_index_mult = dict_crystal["multiplicity_hkl"]
                        tof_peak.numpy_time = numpy.round(time_hkl, decimals=3)
                        tof_peak.numpy_intensity_plus = int_plus_max
                        tof_peak.numpy_intensity_minus = int_minus_max
                        tof_peak.numpy_to_items()
                        l_tof_peak.append(tof_peak)

        if len(l_tof_peak) > 0:
            self.add_items(l_tof_peak)
        if len(l_refln) > 0:
            self.add_items(l_refln)

    def define_background_points(self, step_time: float = 200.) -> None:
        """Define the background points of a time-of-flight pattern from the measured profile.

        The peaks of the measured intensity (tof_meas; for polarized data
        the sum of up and down) are cut off by smoothing in a window of
        step_time, and the result, shifted to fit the profile best, is the
        background, described by the fewest points
        (TOFBackgroundPointL.define_points). It is written to
        tof_backgroundpoint, which is created when the experiment has none;
        the old points are replaced and a background by cosines
        (tof_background) is removed, the points take its place. The
        intensities of the points are marked for refinement.

        Parameters
        ----------
        step_time : float, optional
            Width of the smoothing window in time, microseconds: wider than
            the peaks, narrower than the changes of the background.
        """
        background = self.take_background_points()
        background.define_points(self.tof_meas, step_time)
        background.numpy_intensity_refinement = numpy.ones(len(background.items), dtype=bool)
        background.numpy_to_items()

    def adapt_background_points(self, least_distance: float = 0.03) -> str:
        """Place the background points of a time-of-flight pattern between the peaks and fit their intensities.

        Define the background before the indexing and adapt it again during
        a Rietveld refinement. Without calculated peaks (no crystal yet, or a
        crystal without atoms) the peaks of the measured pattern are found
        and cut out; with the calculated pattern of the last calculation
        (tof_proc) the calculated peaks are subtracted, the points under
        strong peaks get lower weights, and only the peaks the model does not
        explain (an impurity, satellites) are cut out. The peaks of a
        time-of-flight pattern get wider with time, so the points are placed
        on the logarithm of time: least_distance is relative (0.03 is 3 % of
        the time) and never less than three peak widths. The present points
        are kept or moved off the peaks, gaps are filled, and the points the
        fit does not need are removed. A background by cosines (tof_background)
        is removed, the points take its place. All the points are marked for
        refinement (numerics/profiles/background_points.py).

        Parameters
        ----------
        least_distance : float
            Least distance between the background points relative to the time (0.03 is 3 %).

        Returns
        -------
        str
            The points, how they were found, and the weighted chi_sq of the
            present and of the adapted background.

        Adds
        ----
        tof_backgroundpoint
            The adapted points (the old ones are replaced).
        """
        from cryspy.numerics.profiles.background_points import adapt_background_points
        n_before = len(self.tof_backgroundpoint.items) if self.is_attribute("tof_backgroundpoint") else 0
        y_peaks = None
        if self.is_attribute("tof_proc"):
            proc = self.tof_proc
            y_peaks = (numpy.array(proc.intensity_plus_net, dtype=float)
                       + numpy.array(proc.intensity_minus_net, dtype=float))
        flag_peaks = y_peaks is not None and bool(numpy.any(numpy.abs(y_peaks) > 0.))
        if flag_peaks:
            time = numpy.array(proc.time, dtype=float)
            y_obs, sigma = proc.take_intensity_sum()
            flag_in = numpy.isfinite(y_peaks) & self.take_included_flags(time)
        else:
            time = numpy.array(self.tof_meas.time, dtype=float)
            y_obs, sigma = self.tof_meas.take_intensity_sum()
            y_peaks = numpy.zeros(time.shape, dtype=float)
            flag_in = self.take_included_flags(time)
        y_obs, sigma = numpy.asarray(y_obs, dtype=float), numpy.asarray(sigma, dtype=float)
        x_point, y_point = numpy.zeros(0, dtype=float), numpy.zeros(0, dtype=float)
        if self.is_attribute("tof_backgroundpoint") and len(self.tof_backgroundpoint.items) > 0:
            x_point = numpy.log(numpy.array(self.tof_backgroundpoint.time, dtype=float))
            y_point = numpy.array(self.tof_backgroundpoint.intensity, dtype=float)
        order = numpy.argsort(time)
        time, y_obs, sigma, y_peaks, flag_in = (array[order] for array in (time, y_obs, sigma, y_peaks, flag_in))
        d_result = adapt_background_points(
            numpy.log(time), y_obs, sigma, y_peaks, flag_in, self.take_peak_width(time) / time,
            x_point, y_point, least_distance=least_distance)
        background = self.take_background_points()
        background.items = []
        background.numpy_time = numpy.round(numpy.exp(d_result["x_point"]), 3)
        background.numpy_intensity = d_result["y_point"]
        background.numpy_intensity_refinement = numpy.ones(d_result["x_point"].size, dtype=bool)
        background.numpy_to_items()
        background.form_missing_ids()
        # the pattern interpolates linearly in time: the intensities fitted
        # again with the weights of the adaptation (zero on the peaks)
        weight = d_result["weight"]
        flag_fit = weight > 0.
        sigma_fit = numpy.where(flag_fit, 1. / numpy.sqrt(numpy.where(flag_fit, weight, 1.)), 0.)
        background.form_intensities_by_fit(time, y_obs - y_peaks, sigma_fit, flag_fit)
        n_point = max(d_result["n_point"], 1)
        s_points = ", ".join(f"{value:.1f}" for value in background.numpy_time)
        text = (f"{self.get_name()}: {background.numpy_time.size} background points (were {n_before}) at time "
                f"{s_points} microseconds, at least {100. * least_distance:g} % of the time apart, all marked for "
                "refinement. ")
        if flag_peaks:
            text += "Found from the measured pattern minus the calculated peaks of the last calculation"
        else:
            text += "Found from the measured pattern alone, its peaks cut out (no calculated peaks)"
        text += f"; {d_result['n_peak_point']} points of peaks left out. Weighted chi_sq/n of the background: "
        if d_result["chi_sq_present"] is not None:
            text += f"{d_result['chi_sq_present'] / n_point:.4g} with the present points, "
        text += f"{d_result['chi_sq'] / n_point:.4g} now."
        return text

    def estimate_background(self):
        """Estimate the background of a time-of-flight pattern from the calculated one.

        The intensities of the background points (tof_backgroundpoint) or the
        coefficients of the cosines (tof_background) are fitted by linear
        least squares to the difference of the measured and the calculated
        patterns (tof_proc, so the model must be calculated first). The
        positions of the points and the flags of refinement are kept.

        Returns
        -------
        scipy.optimize.OptimizeResult
            fun is chi_sq of the background (TOFProcL.estimate_background).
        """
        if self.is_attribute("tof_backgroundpoint"):
            background = self.tof_backgroundpoint
        elif self.is_attribute("tof_background"):
            background = self.tof_background
        else:
            raise ValueError(f"{self.get_name()}: no background to estimate: define the background points "
                             "first (define_background_points).")
        return self.tof_proc.estimate_background(background)

    def take_background_points(self) -> TOFBackgroundPointL:
        """The loop tof_backgroundpoint, created when missing; a background by
        cosines (tof_background) is removed, the points take its place."""
        if self.is_attribute("tof_background"):
            self.items.remove(self.tof_background)
        if not self.is_attribute("tof_backgroundpoint"):
            self.add_items([TOFBackgroundPointL()])
        return self.tof_backgroundpoint

    def take_range_flags(self, time) -> numpy.ndarray:
        """(n,) bool, time (microseconds) within the range of the experiment."""
        time = numpy.asarray(time, dtype=float)
        flag = numpy.ones(time.shape, dtype=bool)
        if self.is_attribute("range"):
            range_ = self.range
            if range_.is_attribute("time_min"):
                flag &= time >= float(range_.time_min)
            if range_.is_attribute("time_max"):
                flag &= time <= float(range_.time_max)
        return flag

    def take_included_flags(self, time) -> numpy.ndarray:
        """(n,) bool, time (microseconds) within the range and outside the excluded regions."""
        time = numpy.asarray(time, dtype=float)
        flag = self.take_range_flags(time)
        if self.is_attribute("exclude"):
            for item_e in self.exclude.items:
                flag &= ~((time >= float(item_e.time_min)) & (time <= float(item_e.time_max)))
        return flag

    def take_peak_width(self, time) -> numpy.ndarray:
        """FWHM (microseconds) of the peaks at the times (n,) by the Gauss and
        Lorentz widths of tof_profile (the exponential tails left out)."""
        from cryspy.numerics.profiles.powder_diffraction_tof import (
            calc_d_by_time_for_thermal_neutrons,
            calc_hpv_eta,
            calc_sigma_gamma,
        )
        parameters, profile = self.tof_parameters, self.tof_profile

        def take(item, name: str) -> float:
            if item.is_attribute(name):
                value = getattr(item, name)
                return float(value) if value is not None else 0.
            return 0.
        d = numpy.atleast_1d(calc_d_by_time_for_thermal_neutrons(
            numpy.asarray(time, dtype=float), take(parameters, "zero"), take(parameters, "dtt1"),
            take(parameters, "dtt2")))
        sigma, gamma = calc_sigma_gamma(
            d, *(take(profile, name) for name in ("sigma0", "sigma1", "sigma2", "gamma0", "gamma1", "gamma2")),
            size_g=take(profile, "size_g"), size_l=take(profile, "size_l"), strain_g=take(profile, "strain_g"),
            strain_l=take(profile, "strain_l"))
        return calc_hpv_eta(2. * numpy.sqrt(2. * numpy.log(2.)) * sigma, numpy.abs(gamma))[0]
