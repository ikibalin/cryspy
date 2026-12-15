"""Description of Pd class."""

__author__ = "ikibalin"
__version__ = "2020_08_19"


import numpy

from cryspy.cif.base.datan import DataN, take_items_by_class
from cryspy.cif.categories.chi2 import Chi2
from cryspy.cif.categories.diffrn_radiation import DiffrnRadiation
from cryspy.cif.categories.exclude import Exclude, ExcludeL
from cryspy.cif.categories.extinction import Extinction
from cryspy.cif.categories.field_averaging import FieldAveraging
from cryspy.cif.categories.magnetic_broadening import MagneticBroadeningL
from cryspy.cif.categories.pd_background import PdBackgroundL
from cryspy.cif.categories.pd_instr_axial_divergence import (
    PdInstrAxialDivergence,
)
from cryspy.cif.categories.pd_instr_reflex_asymmetry import (
    PdInstrReflexAsymmetry,
)
from cryspy.cif.categories.pd_instr_resolution import (
    PdInstrResolution,
)
from cryspy.cif.categories.pd_meas import PdMeasL
from cryspy.cif.categories.pd_peak import PdPeakL
from cryspy.cif.categories.pd_peak_magnetic_k import PdPeakMagneticKL
from cryspy.cif.categories.pd_proc import PdProcL
from cryspy.cif.categories.phase import PhaseL
from cryspy.cif.categories.range import Range
from cryspy.cif.categories.refine_ls import RefineLs
from cryspy.cif.categories.refln import ReflnL
from cryspy.cif.categories.refln_susceptibility import (
    ReflnSusceptibilityL,
)
from cryspy.cif.categories.setup import Setup
from cryspy.cif.categories.stacking_fault import StackingFaultL
from cryspy.cif.categories.texture import TextureL
from cryspy.cif.categories.texture_sh import (
    SampleGoniometer,
    TextureShCoefficientL,
    TextureShL,
)
from cryspy.cif.functions.report_powder import (
    report_powder_experiment,
)
from cryspy.exceptions import CrysPyError
from cryspy.numerics.fit_diagnostics import find_unexplained_peaks
from cryspy.numerics.plot_peak_labels import (
    add_interactive_peak_labels,
    form_fractional_hkl_labels,
    form_hkl_labels,
)
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_h_g, calc_h_l, calc_h_pv
from cryspy.numerics.scattering.structure_factor_magnetic_k import (
    merge_equivalent_satellites,
)


def form_satellite_peaks(dict_in_out_phase: dict, phase_label: str):
    """Loop pd_peak_magnetic_k of a phase from its calculated satellites.

    Equivalent satellites are merged (merge_equivalent_satellites); the
    intensities include the scale and Lorentz factors. Satellites with zero
    intensity are left out unless all of them are zero. Returns None when
    the phase has no satellites in the range.
    """
    ttheta_hkl = dict_in_out_phase["ttheta_hkl_magnetic_k"]
    if ttheta_hkl.size == 0:
        return None
    iint = dict_in_out_phase.get(
        "iint_magnetic_k_with_factors", dict_in_out_phase["iint_magnetic_k"])
    index_hkl, ttheta_hkl, iint, k_index, multiplicity = \
        merge_equivalent_satellites(
            dict_in_out_phase["index_hkl_magnetic_k"], ttheta_hkl, iint,
            dict_in_out_phase["k_index_magnetic_k"])
    # satellites forbidden by the magnetic structure (moment parallel to
    # the scattering vector, magnetic centring) get no tick nor label;
    # all of them are kept while every intensity is zero (no moments yet)
    flag_seen = numpy.abs(iint) > 1e-8 * numpy.abs(iint).max()
    if numpy.any(flag_seen):
        index_hkl, ttheta_hkl, iint = (
            index_hkl[:, flag_seen], ttheta_hkl[flag_seen], iint[flag_seen])
        k_index, multiplicity = k_index[flag_seen], multiplicity[flag_seen]
    order = numpy.argsort(ttheta_hkl, kind="stable")
    satellite = PdPeakMagneticKL(loop_name=phase_label)
    satellite.numpy_index_h = numpy.round(index_hkl[0, order], 4) + 0.
    satellite.numpy_index_k = numpy.round(index_hkl[1, order], 4) + 0.
    satellite.numpy_index_l = numpy.round(index_hkl[2, order], 4) + 0.
    satellite.numpy_wave_vector_seq_id = k_index[order] + 1
    satellite.numpy_index_mult = multiplicity[order]
    satellite.numpy_ttheta = numpy.round(
        numpy.degrees(ttheta_hkl[order]), decimals=3)
    satellite.numpy_intensity = numpy.round(iint[order], decimals=5)
    satellite.numpy_to_items()
    return satellite


class Pd(DataN):
    """
    Powder diffraction experiment with polarized or unpolarized neutrons (1d).

    Data items in the DIFFRN category record details about
    powder diffraction measurements.

    Methods
    -------
        - define_background_points
        - estimate_background
        - plots
        - report

    Attributes
    ----------
        - setup, pd_instr_resolution, phase, pd_background, pd_meas (mandatory)
        - diffrn_radiation, chi2, range, extinction, pd_instr_reflex_asymmetry,
          pd_instr_axial_divergence,
          texture, texture_sh, texture_sh_coefficient, sample_goniometer,
          magnetic_broadening, stacking_fault, exclude, pd_proc, pd_peak, refine_ls,
          refln_#phase_name
          refln_susceptibility_#phase_name (optional)
    """

    CLASSES_MANDATORY = (
        Setup,
        PdInstrResolution,
        PhaseL,
        PdBackgroundL,
        PdMeasL,
    )
    CLASSES_OPTIONAL = (
        FieldAveraging,
        DiffrnRadiation,
        Chi2,
        Range,
        Extinction,
        PdInstrReflexAsymmetry,
        PdInstrAxialDivergence,
        TextureL,
        TextureShL,
        TextureShCoefficientL,
        SampleGoniometer,
        MagneticBroadeningL,
        StackingFaultL,
        ExcludeL,
        PdProcL,
        PdPeakL,
        PdPeakMagneticKL,
        RefineLs,
        ReflnL,
        ReflnSusceptibilityL,
    )

    CLASSES = CLASSES_MANDATORY + CLASSES_OPTIONAL

    PREFIX = "pd"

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
        if self.pd_meas is not None:
            self.pd_meas.apply_constraints()

    def report(self):
        """Agreement with the model, phases and refinement summary."""
        return report_powder_experiment(self)

    def plots(self):
        if self.is_attribute("pd_proc"):
            pd_proc = self.pd_proc
            fig_s, ax_s = pd_proc.plot_sum_diff()
            ax_s = fig_s.axes[0]
            ax_hkl = fig_s.axes[1]
            ax_s.set_title(self.data_name + " - " + ax_s.title.get_text())
            y_min_s, y_max_s = ax_hkl.get_ylim()
            y_dist_s = y_max_s - y_min_s
            y_step_s = 0.0

            l_peaks = []
            for item in self.items:
                if isinstance(item, PdPeakL):
                    np_tth = item.numpy_ttheta
                    lines = ax_hkl.plot(
                        np_tth,
                        0.0 * np_tth + y_min_s - y_step_s,
                        "|",
                        label=item.loop_name,
                    )
                    y_step_s += 0.05 * y_dist_s
                    l_peaks.append((
                        np_tth,
                        form_hkl_labels(item.index_h, item.index_k, item.index_l),
                        lines[0].get_color()))
                elif isinstance(item, PdPeakMagneticKL):
                    np_tth = item.numpy_ttheta
                    lines = ax_hkl.plot(
                        np_tth,
                        0.0 * np_tth + y_min_s - y_step_s,
                        "|",
                        label=f"{item.loop_name} (k)",
                    )
                    y_step_s += 0.05 * y_dist_s
                    l_peaks.append((
                        np_tth,
                        form_fractional_hkl_labels(
                            item.index_h, item.index_k, item.index_l),
                        lines[0].get_color()))
            res = []
            ax_s.legend(loc="upper right")
            np_tth_curve, np_curve = pd_proc.calc_upper_curve()
            add_interactive_peak_labels(
                ax_s, l_peaks, x_curve=np_tth_curve, y_curve=np_curve,
                n_visible=5)
            res.append((fig_s, ax_s))
            return res
        elif self.is_attribute("pd_meas"):
            return self.pd_meas.plots()

    def get_dictionary(self):
        """Form dictionary. See documentation module CrysPy using Jupyter notebook."""
        ddict = super().get_dictionary()
        pd_meas, range_, exclude = None, None, None

        l_obj = take_items_by_class(self, (PdMeasL,))
        if len(l_obj) > 0:
            pd_meas = l_obj[0]

        l_obj = take_items_by_class(self, (Range,))
        if len(l_obj) > 0:
            range_ = l_obj[0]

        l_obj = take_items_by_class(self, (ExcludeL,))
        if len(l_obj) > 0:
            exclude = l_obj[0]

        if pd_meas is not None:
            ttheta_deg = numpy.array(pd_meas.ttheta, dtype=float)

            # range is optional: without it the whole measured pattern
            if range_ is None:
                flag_in = numpy.ones(ttheta_deg.shape, dtype=bool)
            else:
                flag_in = numpy.logical_and(
                    ttheta_deg >= range_.ttheta_min, ttheta_deg <= range_.ttheta_max
                )

            ddict["ttheta"] = ttheta_deg[flag_in] * numpy.pi / 180.0
            if pd_meas.is_attribute("intensity_plus"):
                int_plus = numpy.array(pd_meas.intensity_plus, dtype=float)[
                    flag_in
                ]
                s_int_plus = numpy.array(
                    pd_meas.intensity_plus_sigma, dtype=float
                )[flag_in]
                int_minus = numpy.array(pd_meas.intensity_minus, dtype=float)[
                    flag_in
                ]
                s_int_minus = numpy.array(
                    pd_meas.intensity_minus_sigma, dtype=float
                )[flag_in]
                ddict["signal_exp_plus"] = numpy.stack(
                    [int_plus, s_int_plus], axis=0
                )
                ddict["signal_exp_minus"] = numpy.stack(
                    [int_minus, s_int_minus], axis=0
                )
            else:
                int_sum = numpy.array(pd_meas.intensity, dtype=float)[flag_in]
                s_int_sum = numpy.array(pd_meas.intensity_sigma, dtype=float)[
                    flag_in
                ]
                ddict["signal_exp"] = numpy.stack([int_sum, s_int_sum], axis=0)

            ttheta_in_range = ttheta_deg[flag_in]
            flag_exclude = numpy.zeros(ttheta_in_range.shape, dtype=bool)
            if exclude is not None:
                for item_e in exclude.items:
                    flag_in_1 = numpy.logical_and(
                        ttheta_in_range >= item_e.ttheta_min,
                        ttheta_in_range <= item_e.ttheta_max,
                    )
                    flag_exclude = numpy.logical_or(flag_exclude, flag_in_1)
            ddict["excluded_points"] = flag_exclude

        return ddict

    def get_matching_peaks(self) -> dict:
        """Reflections and integrated intensities of the loops pd_peak (one
        per phase, keys are the phase labels in lower case) for the profile
        matching with fixed intensities (rhochi_profile_matching)."""
        d_peaks = {}
        l_phase_label = [item.label.lower() for item in self.phase.items]
        for item in self.items:
            if not (isinstance(item, PdPeakL) and item.loop_name is not None
                    and item.loop_name.lower() in l_phase_label):
                continue
            if not (item.is_attribute("intensity_plus") and item.is_attribute("intensity_minus")):
                raise ValueError(
                    f"Profile matching with fixed intensities: the loop pd_peak of the phase "
                    f"'{item.loop_name:}' needs the columns intensity_plus and intensity_minus.")
            index_hkl = numpy.array(
                [item.index_h, item.index_k, item.index_l], dtype=int).reshape(3, -1)
            if item.is_attribute("index_mult"):
                multiplicity = numpy.array(item.index_mult, dtype=int)
            else:
                multiplicity = numpy.ones(index_hkl.shape[1], dtype=int)
            d_peaks[item.loop_name.lower()] = {
                "index_hkl": index_hkl,
                "multiplicity": multiplicity,
                "intensity_plus": numpy.array(item.intensity_plus, dtype=float),
                "intensity_minus": numpy.array(item.intensity_minus, dtype=float)}
        return d_peaks

    def take_values_not_by_paths(  # noqa: C901, PLR0912, PLR0915
        self, ddict_diffrn, l_parameter_name: list = None, l_sigma: list = None
    ):
        keys = ddict_diffrn.keys()
        for name in ("texture_sh", "texture_sh_coefficient", "magnetic_broadening",
                     "stacking_fault", "pd_instr_axial_divergence"):
            if self.is_attribute(name):
                getattr(self, name).take_parameters_from_dictionary(
                    ddict_diffrn, l_parameter_name=list(l_parameter_name or []),
                    l_sigma=list(l_sigma) if l_sigma is not None else [])
        if ("signal_plus" in keys) and ("signal_minus" in keys):
            pd_proc = PdProcL()
            pd_proc.numpy_ttheta = numpy.round(
                ddict_diffrn["ttheta"] * 180.0 / numpy.pi, decimals=5
            )
            pd_proc.numpy_ttheta_corrected = numpy.round(
                ddict_diffrn["ttheta_corrected"] * 180.0 / numpy.pi, decimals=5
            )
            pd_proc.numpy_intensity_plus_net = numpy.round(
                ddict_diffrn["signal_plus"], decimals=5
            )
            pd_proc.numpy_intensity_minus_net = numpy.round(
                ddict_diffrn["signal_minus"], decimals=5
            )
            if "signal_exp_plus" in keys:
                pd_proc.numpy_intensity_plus = numpy.round(
                    ddict_diffrn["signal_exp_plus"][0], decimals=5
                )
                pd_proc.numpy_intensity_plus_sigma = numpy.round(
                    ddict_diffrn["signal_exp_plus"][1], decimals=5
                )
                pd_proc.numpy_intensity_minus = numpy.round(
                    ddict_diffrn["signal_exp_minus"][0], decimals=5
                )
                pd_proc.numpy_intensity_minus_sigma = numpy.round(
                    ddict_diffrn["signal_exp_minus"][1], decimals=5
                )
            else:
                pd_proc.numpy_intensity = numpy.round(
                    ddict_diffrn["signal_exp"][0], decimals=5
                )
                pd_proc.numpy_intensity_sigma = numpy.round(
                    ddict_diffrn["signal_exp"][1], decimals=5
                )
            pd_proc.numpy_intensity_bkg_calc = numpy.round(
                ddict_diffrn["signal_background"], decimals=5
            )
            pd_proc.numpy_excluded = ddict_diffrn["excluded_points"]
            pd_proc.numpy_to_items()
            self.pd_proc = pd_proc

        l_pd_peak = []
        l_refln = []
        l_satellite = []
        for item_phase in self.phase.items:
            dict_crystal = ddict_diffrn.get("phases", {}).get(item_phase.label.lower())
            if dict_crystal is not None:
                dict_crystal_keys = dict_crystal.keys()
                if "index_hkl" in dict_crystal_keys:
                    index_hkl = dict_crystal["index_hkl"]
                    pd_peak = PdPeakL(loop_name=item_phase.label)
                    pd_peak.numpy_index_h = index_hkl[0]
                    pd_peak.numpy_index_k = index_hkl[1]
                    pd_peak.numpy_index_l = index_hkl[2]

                    if "iint_plus_with_factors" in dict_crystal_keys:
                        pd_peak.numpy_intensity_plus = dict_crystal[
                            "iint_plus_with_factors"
                        ]
                    if "iint_minus_with_factors" in dict_crystal_keys:
                        pd_peak.numpy_intensity_minus = dict_crystal[
                            "iint_minus_with_factors"
                        ]
                    if "multiplicity_hkl" in dict_crystal_keys:
                        pd_peak.numpy_index_mult = dict_crystal[
                            "multiplicity_hkl"
                        ]
                    if "ttheta_hkl" in dict_crystal_keys:
                        pd_peak.numpy_ttheta = numpy.round(
                            dict_crystal["ttheta_hkl"] * 180.0 / numpy.pi,
                            decimals=3,
                        )
                    pd_peak.numpy_to_items()
                    l_pd_peak.append(pd_peak)
                    if "ttheta_hkl_magnetic_k" in dict_crystal_keys:
                        satellite = form_satellite_peaks(
                            dict_crystal, item_phase.label)
                        if satellite is not None:
                            l_satellite.append(satellite)

                    flag_f_squared = False
                    if ("iint_plus" in dict_crystal_keys) and (
                        "iint_minus" in dict_crystal_keys
                    ):
                        f_squared_calc = (
                            dict_crystal["iint_plus"]
                            + dict_crystal["iint_minus"]
                        )
                        f_polarized_squared_calc = (
                            dict_crystal["iint_plus"]
                            - dict_crystal["iint_minus"]
                        )
                        flag_f_squared = True

                    if (
                        ("f_nucl" in dict_crystal_keys)
                        or ("f_charge" in dict_crystal_keys)
                    ) or flag_f_squared:
                        refln = ReflnL(loop_name=item_phase.label)
                        refln.numpy_index_h = index_hkl[0]
                        refln.numpy_index_k = index_hkl[1]
                        refln.numpy_index_l = index_hkl[2]

                        if "f_charge" in dict_crystal_keys:
                            refln.numpy_a_calc = dict_crystal["f_charge"].real
                            refln.numpy_b_calc = dict_crystal["f_charge"].imag
                        elif "f_nucl" in dict_crystal_keys:
                            refln.numpy_a_calc = dict_crystal["f_nucl"].real
                            refln.numpy_b_calc = dict_crystal["f_nucl"].imag

                        if flag_f_squared:
                            refln.numpy_f_squared_calc = f_squared_calc
                            refln.numpy_f_polarized_squared_calc = (
                                f_polarized_squared_calc
                            )

                        refln.numpy_to_items()
                        l_refln.append(refln)

        if len(l_pd_peak) > 0:
            self.add_items(l_pd_peak)
        if len(l_satellite) > 0:
            self.add_items(l_satellite)
        if len(l_refln) > 0:
            self.add_items(l_refln)

    def define_background_points(self, step_ttheta: float = 1.0) -> None:
        """Define the background points from the measured profile.

        The peaks of the measured intensity (pd_meas; for polarized data
        the sum of up and down) are cut off by smoothing in a window of
        step_ttheta, and the result, shifted to fit the profile best, is
        the background, described by the fewest points (about 5 degrees
        apart where it allows it; PdBackgroundL.define_points). It is
        written to pd_background, which is created when the experiment has
        none; the old points are replaced. The intensities of the points
        are then refined as usual ('pd_background.intensity').

        Parameters
        ----------
        step_ttheta : float, optional
            Width of the smoothing window in 2theta, degrees: wider than
            the peaks, narrower than the changes of the background.
        """
        if self.is_attribute("pd_background"):
            pd_background = self.pd_background
        else:
            pd_background = PdBackgroundL()
            self.add_items([pd_background])
        pd_meas = self.pd_meas
        pd_background.define_points(pd_meas, step_ttheta)
        return

    def adapt_background_points(self) -> str:
        """Adapt the background points to the calculated pattern: fit their intensities, add and remove points.

        The background points of a Rietveld refinement or a profile
        matching, made for their refinement: with the calculated peaks of
        the last calculation (pd_proc; calculate the model or the profile
        matching first) the intensities of the points are fitted to the
        measured pattern minus the peaks, the points under strong peaks with
        lower weights. A point is added where the background bends and the
        fit gets significantly better; a point is removed when the fit does
        not need it or when it is closer to its neighbour than three peak
        widths (such points correlate and cannot be refined). The first and
        the last points are at the ends of the range. Narrow peaks the model
        does not explain (an impurity, satellites) are left out of the fit.
        The present points are the start, whatever their intensities (also
        a background taken from another pattern); without points the
        background is found from the pattern. All the points are marked for
        refinement: refine them next with the other parameters of the
        profile (numerics/profiles/background_points.py).

        Returns
        -------
        str
            The points added and removed and the weighted chi_sq of the
            background before and after.

        Adds
        ----
        pd_background
            The adapted points (the old ones are replaced).
        """
        from cryspy.numerics.profiles.background_points import adapt_background_points
        if not self.is_attribute("pd_proc"):
            raise CrysPyError(f"{self.get_name()} has no calculated pattern (pd_proc): calculate the model or the "
                              "profile matching first.")
        proc = self.pd_proc
        ttheta = numpy.array(proc.ttheta, dtype=float)
        y_obs, sigma = proc.take_intensity_sum()
        y_peaks = numpy.array(proc.intensity_plus_net, dtype=float) + numpy.array(proc.intensity_minus_net, dtype=float)
        flag_in = numpy.isfinite(y_obs) & numpy.isfinite(y_peaks)
        if proc.is_attribute("excluded"):
            flag_in &= ~numpy.array([bool(value) for value in proc.excluded], dtype=bool)
        flag_in &= self.take_range_flags(ttheta)
        if self.is_attribute("pd_background"):
            pd_background = self.pd_background
            x_point = numpy.array(pd_background.ttheta, dtype=float)
        else:
            pd_background = PdBackgroundL()
            self.add_items([pd_background])
            x_point = numpy.zeros(0, dtype=float)
        n_before = x_point.size
        order = numpy.argsort(ttheta)
        d_result = adapt_background_points(
            ttheta[order], numpy.asarray(y_obs, dtype=float)[order], numpy.asarray(sigma, dtype=float)[order],
            y_peaks[order], flag_in[order], self.take_peak_width(ttheta[order]), x_point)
        pd_background.items = []
        pd_background.numpy_ttheta = numpy.round(d_result["x_point"], 4)
        pd_background.numpy_intensity = d_result["y_point"]
        pd_background.numpy_intensity_refinement = numpy.ones(d_result["x_point"].size, dtype=bool)
        pd_background.numpy_to_items()
        pd_background.form_missing_ids()
        s_added = ", ".join(f"{value:.2f}" for value in d_result["added"]) or "none"
        s_removed = ", ".join(f"{value:.2f}" for value in d_result["removed"]) or "none"
        n_point = max(d_result["n_point"], 1)
        text = (f"{self.get_name()}: {d_result['x_point'].size} background points (were {n_before}), from "
                f"{d_result['x_point'][0]:.2f} to {d_result['x_point'][-1]:.2f}°, all marked for refinement. "
                f"Added at 2theta {s_added}; removed at {s_removed}. Weighted chi_sq/n of the background "
                f"(measured minus calculated peaks): {d_result['chi_sq_before'] / n_point:.4g} with the old points "
                f"and fitted intensities, {d_result['chi_sq'] / n_point:.4g} now.")
        if d_result["n_peak_point"] > 0:
            text += (f" {d_result['n_peak_point']} points of narrow peaks above the calculated pattern (peaks the "
                     "model does not explain, or misfits of its peaks) are left out of the background.")
        return text

    def take_range_flags(self, ttheta) -> numpy.ndarray:
        """(n,) bool, 2theta (degrees) within the range of the experiment
        (all without range)."""
        ttheta = numpy.asarray(ttheta, dtype=float)
        flag = numpy.ones(ttheta.shape, dtype=bool)
        if self.is_attribute("range"):
            range_ = self.range
            if range_.is_attribute("ttheta_min"):
                flag &= ttheta >= float(range_.ttheta_min)
            if range_.is_attribute("ttheta_max"):
                flag &= ttheta <= float(range_.ttheta_max)
        return flag

    def take_peak_width(self, ttheta) -> numpy.ndarray:
        """FWHM (degrees) of the peaks at 2theta (degrees) by the resolution
        of the instrument and the broadening of the first phase (none
        without a phase)."""
        resolution = self.pd_instr_resolution
        l_phase = self.phase.items if self.is_attribute("phase") else []
        i_g = float(l_phase[0].igsize) if l_phase and l_phase[0].is_attribute("igsize") else 0.
        ttheta_rad = numpy.radians(numpy.atleast_1d(numpy.asarray(ttheta, dtype=float)))
        h_g = calc_h_g(float(resolution.u), float(resolution.v), float(resolution.w), i_g, ttheta_rad)[0]
        h_l = calc_h_l(float(resolution.x), float(resolution.y), ttheta_rad)[0]
        return calc_h_pv(h_g, h_l)[0]

    def take_unexplained_peaks(self) -> list:
        """Peaks of the measured pattern the calculated one (pd_proc of the
        last calculation) does not explain: above the calculated pattern by
        more than 5 sigma where the model has no peak (its net intensity
        below 3 sigma), excluded regions left out.

        Returns
        -------
        list of (float, float, float)
            (2theta corrected for the zero shift in degrees, height in sigma,
            FWHM of the peaks there in degrees), sorted by 2theta.
        """
        proc = self.pd_proc
        ttheta = numpy.array(proc.ttheta_corrected if proc.is_attribute("ttheta_corrected") else proc.ttheta,
                             dtype=float)
        y_obs, sigma = proc.take_intensity_sum()
        net = numpy.array(proc.intensity_plus_net, dtype=float) + numpy.array(proc.intensity_minus_net, dtype=float)
        y_calc = net + numpy.array(proc.intensity_bkg_calc, dtype=float)
        flag = numpy.isfinite(y_obs) & numpy.isfinite(y_calc)
        if proc.is_attribute("excluded"):
            flag &= ~numpy.array([bool(value) for value in proc.excluded], dtype=bool)
        ttheta, y_obs, sigma, y_calc, net = (array[flag] for array in (ttheta, y_obs, sigma, y_calc, net))
        return [(position, height, float(self.take_peak_width(position)[0])) for position, height in
                sorted(find_unexplained_peaks(ttheta, y_obs, sigma, y_calc, net, max_peaks=None))]

    def exclude_unexplained_peaks(self, width_fwhm: float = 3.) -> str:
        """Exclude the peaks the model does not explain from chi_sq.

        The peaks of the measured pattern above the calculated one where the
        model has no peak (calculate the model first) are excluded in
        windows of width_fwhm peak widths (FWHM by the resolution), added to
        the excluded regions of the experiment. Do it only when nothing
        explains them (an impurity phase, the satellites of a propagation
        vector, a lower symmetry: find_propagation_vectors) and the person
        does not propose a change of the model.

        Parameters
        ----------
        width_fwhm : float
            Width of each excluded region in peak widths (FWHM).

        Returns
        -------
        str
            The regions excluded.

        Adds
        ----
        exclude
            One region for every unexplained peak.
        """
        l_peak = self.take_unexplained_peaks()
        if not l_peak:
            return "No unexplained peak: nothing is excluded."
        if self.is_attribute("exclude"):
            exclude = self.exclude
        else:
            exclude = ExcludeL()
            self.add_items([exclude])
        offset = float(self.setup.offset_ttheta) if self.setup.is_attribute("offset_ttheta") else 0.
        ls_out = []
        for position, height, fwhm in l_peak:
            half = 0.5 * width_fwhm * fwhm
            # the measured 2theta: the zero shift is added back
            low, high = position + offset - half, position + offset + half
            exclude.items.append(Exclude(ttheta_min=round(low, 4), ttheta_max=round(high, 4)))
            ls_out.append(f"{low:.3f}-{high:.3f} (peak at {position:.3f}, {height:.0f} sigma)")
        return f"{len(ls_out)} regions excluded from chi_sq: " + "; ".join(ls_out) + "."

    def estimate_background(self):
        """Estimate the intensities of the background points.

        The 2theta of the points of pd_background are kept; their
        intensities are found from the difference of the measured and the
        calculated profiles (pd_proc, so the model must be calculated
        first). The flags of refinement of the intensities are kept.

        Returns
        -------
        The result of the minimization of PdProcL.estimate_background.
        """
        pd_background = self.pd_background
        intensity_refinement = numpy.copy(
            numpy.array(pd_background.intensity_refinement, dtype=bool)
        )
        pd_background.numpy_intensity_refinement = numpy.ones_like(
            intensity_refinement, dtype=bool
        )
        pd_background.numpy_to_items()
        setup = self.setup
        pd_proc = self.pd_proc
        res = pd_proc.estimate_background(
            pd_background, offset_ttheta=setup.offset_ttheta
        )
        pd_background.numpy_intensity_refinement = intensity_refinement
        pd_background.numpy_to_items()
        return res
