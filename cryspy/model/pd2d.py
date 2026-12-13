"""Description of Pd2d class."""
__author__ = 'ikibalin'
__version__ = "2020_08_19"

import warnings

import numpy

from cryspy.cif.base.datan import DataN, take_items_by_class
from cryspy.cif.categories.chi2 import Chi2
from cryspy.cif.categories.diffrn_radiation import DiffrnRadiation
from cryspy.cif.categories.exclude import ExcludeL
from cryspy.cif.categories.extinction import Extinction
from cryspy.cif.categories.pd2d_background import Pd2dBackground
from cryspy.cif.categories.pd2d_instr_reflex_asymmetry import (
    Pd2dInstrReflexAsymmetry,
)
from cryspy.cif.categories.pd2d_instr_resolution import Pd2dInstrResolution
from cryspy.cif.categories.pd2d_meas import Pd2dMeas
from cryspy.cif.categories.pd2d_peak import Pd2dPeakL
from cryspy.cif.categories.pd2d_proc import Pd2dProc
from cryspy.cif.categories.pd_peak import PdPeakL
from cryspy.cif.categories.phase import PhaseL
from cryspy.cif.categories.range import Range
from cryspy.cif.categories.refine_ls import RefineLs
from cryspy.cif.categories.refln import ReflnL
from cryspy.cif.categories.refln_susceptibility import ReflnSusceptibilityL
from cryspy.cif.categories.setup import Setup
from cryspy.cif.categories.texture import TextureL
from cryspy.cif.categories.texture_sh import (
    SampleGoniometer,
    TextureShCoefficientL,
    TextureShL,
)
from cryspy.cif.functions.report_powder import (
    report_powder_experiment,
)
from cryspy.exceptions import CrysPyWarning, RcifFormatError
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_ttheta_phi_by_gamma_nu,
)

na = numpy.newaxis


def take_range_limits(range_, name: str) -> tuple:
    """Limits of the range on one angle, infinite when they are not given.

    Parameters
    ----------
    range_ : Range or None
        Range of the experiment.
    name : str
        Angle: "gamma", "nu", "ttheta" or "phi".

    Returns
    -------
    tuple
        Minimal and maximal values of the angle in degrees.
    """
    value_min = getattr(range_, f"{name:}_min", None)
    value_max = getattr(range_, f"{name:}_max", None)
    if value_min is None or value_max is None:
        return -numpy.inf, numpy.inf
    return value_min, value_max


def take_offsets_of_grid(ddict: dict, name: str) -> None:
    """Zero offsets of gamma and nu, not refined, when the setup has none.

    Parameters
    ----------
    ddict : dict
        Dictionary of the 2D powder experiment; the missing offsets
        (radians) and their flags are added to it.
    name : str
        Name of the experiment, for the warning.
    """
    if "offset_ttheta" in ddict and "offset_gamma" not in ddict:
        warnings.warn(
            f"_setup_offset_2theta of '{name:}' is not used: a 2D powder pattern is "
            "calculated on a grid of gamma and nu, give _setup_offset_gamma and "
            "_setup_offset_nu (degrees).", CrysPyWarning, stacklevel=3)
    for key in ("offset_gamma", "offset_nu"):
        if key not in ddict:
            ddict[key] = numpy.zeros((1,), dtype=float)
            ddict[f"flags_{key:}"] = numpy.zeros((1,), dtype=bool)


def calc_excluded_points(gamma_deg, nu_deg, offset_gamma, offset_nu, range_, exclude):
    """Points of the gamma-nu grid excluded from the calculation.

    A range in 2theta and phi (files before the gamma-nu grid) cannot cut
    the grid: its points outside the range are excluded. The excluded
    regions are given in gamma and nu or in 2theta and phi.

    Parameters
    ----------
    gamma_deg : numpy.ndarray
        Gamma of the grid in degrees, shape (n_gamma,).
    nu_deg : numpy.ndarray
        Nu of the grid in degrees, shape (n_nu,).
    offset_gamma : numpy.ndarray
        Offset of gamma in radians, shape (1,).
    offset_nu : numpy.ndarray
        Offset of nu in radians, shape (1,).
    range_ : Range or None
        Range of the experiment.
    exclude : ExcludeL or None
        Excluded regions.

    Returns
    -------
    numpy.ndarray
        True for the excluded points, shape (n_gamma, n_nu).
    """
    ttheta_rad, phi_rad = calc_ttheta_phi_by_gamma_nu(
        gamma_deg[:, na]*numpy.pi/180. - offset_gamma,
        nu_deg[na, :]*numpy.pi/180. - offset_nu,
        flag_gamma=False, flag_nu=False)[:2]
    ttheta_deg = ttheta_rad*180./numpy.pi
    phi_deg = phi_rad*180./numpy.pi

    ttheta_min_deg, ttheta_max_deg = take_range_limits(range_, "ttheta")
    phi_min_deg, phi_max_deg = take_range_limits(range_, "phi")
    flag_exclude = numpy.logical_or(
        numpy.logical_or(ttheta_deg < ttheta_min_deg, ttheta_deg > ttheta_max_deg),
        numpy.logical_or(phi_deg < phi_min_deg, phi_deg > phi_max_deg))
    l_item = [] if exclude is None else exclude.items
    for item_e in l_item:
        if getattr(item_e, "gamma_min", None) is not None:
            flag_gamma_in_1 = numpy.logical_and(
                gamma_deg >= item_e.gamma_min, gamma_deg <= item_e.gamma_max)
            flag_nu_in_1 = numpy.logical_and(
                nu_deg >= item_e.nu_min, nu_deg <= item_e.nu_max)
            flag_exclude = numpy.logical_or(
                flag_exclude, flag_gamma_in_1[:, na] * flag_nu_in_1[na, :])
        if getattr(item_e, "ttheta_min", None) is not None:
            flag_in_1 = numpy.logical_and(
                numpy.logical_and(ttheta_deg >= item_e.ttheta_min, ttheta_deg <= item_e.ttheta_max),
                numpy.logical_and(phi_deg >= item_e.phi_min, phi_deg <= item_e.phi_max))
            flag_exclude = numpy.logical_or(flag_exclude, flag_in_1)
    return flag_exclude

class Pd2d(DataN):
    """
    Powder diffraction experiment with polarized or unpolarized neutrons (2d).

    Data items in the DIFFRN category record details about
    2d powder diffraction measurements.

    Methods
    -------
        - estimate_background
        - plots
        - report


    Attributes
    ----------
        - setup (mandatory)
        - pd2d_instr_resolution (mandatory)
        - phase (mandatory)
        - pd2d_background (mandatory)
        - pd_meas (mandatory)
        - diffrn_radiation
        - chi2
        - range
        - extinction
        - pd2d_instr_reflex_asymmetry
        - texture
        - exclude
        - pd2d_proc
        - pd2d_peak
        - refine_ls
        - refln_#phase_name
        - refln_susceptibility_#phase_name
    """

    CLASSES_MANDATORY = (Pd2dInstrResolution, PhaseL, DiffrnRadiation,
                         Setup, Range, Pd2dBackground, Pd2dMeas)
    CLASSES_OPTIONAL = (
        Extinction,
        ExcludeL,
        Chi2,
        Pd2dInstrReflexAsymmetry,
        TextureL,
        TextureShL,
        TextureShCoefficientL,
        SampleGoniometer,
        RefineLs,
        ReflnL,
        ReflnSusceptibilityL,
        Pd2dPeakL,
        Pd2dProc,
        PdPeakL,
    )

    CLASSES = CLASSES_MANDATORY + CLASSES_OPTIONAL

    PREFIX = "pd2d"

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
        if self.is_attribute("pd2d_proc"):
            pd2d_proc = self.pd2d_proc
            fig = pd2d_proc.plot_gamma_nu()[0]
            l_pd_peak = [item for item in self.items if isinstance(item, PdPeakL)]
            [ax1, ax2] = fig.axes[:2]
            gamma_min, gamma_max = ax1.get_xlim()
            nu_min, nu_max = ax1.get_ylim()
            for pd_peak in l_pd_peak:
                if pd_peak.is_attribute("gamma"):
                    index_h = numpy.array(pd_peak.index_h, dtype=int)
                    index_k = numpy.array(pd_peak.index_k, dtype=int)
                    index_l = numpy.array(pd_peak.index_l, dtype=int)
                    gamma = numpy.array(pd_peak.gamma, dtype=float)
                    nu = numpy.array(pd_peak.nu, dtype=float)

                    flag_gn = numpy.logical_and(
                        numpy.logical_and(gamma>=gamma_min, gamma<=gamma_max),
                        numpy.logical_and(nu>=nu_min, nu<=nu_max))

                    if (pd_peak.is_attribute("intensity_plus") and pd_peak.is_attribute("intensity_minus")):
                        i_plus = numpy.array(pd_peak.intensity_plus, dtype=float)
                        i_minus = numpy.array(pd_peak.intensity_minus, dtype=float)
                        i_sum = numpy.abs(i_plus*flag_gn+i_minus*flag_gn)
                        i_difference = numpy.abs(i_plus*flag_gn-i_minus*flag_gn)
                        flag_i_plus = (i_sum-i_sum.min()) > 0.01 * (i_sum.max() - i_sum.min())
                        flag_i_difference = i_difference  > 0.01 * i_difference.max()
                        flag_i = numpy.logical_or(flag_i_plus, flag_i_difference)
                        flag_gn = numpy.logical_and(flag_gn, flag_i)

                    ax1.plot(gamma[flag_gn], 0.5*(nu[flag_gn]+nu_max), "k.", alpha=0.3)
                    ax2.plot(gamma[flag_gn], 0.5*(nu[flag_gn]+nu_max), "k.", alpha=0.3)
                    ax1.plot(gamma[flag_gn], nu_min+0.5*(-nu[flag_gn]+nu_max), "k.", alpha=0.3)
                    ax2.plot(gamma[flag_gn], nu_min+0.5*(-nu[flag_gn]+nu_max), "k.", alpha=0.3)

                    if (pd_peak.is_attribute("intensity_plus") and pd_peak.is_attribute("intensity_minus")):
                        i_plus = numpy.array(pd_peak.intensity_plus, dtype=float)
                        i_minus = numpy.array(pd_peak.intensity_minus, dtype=float)
                        i_sum = numpy.abs(i_plus*flag_gn+i_minus*flag_gn)
                        i_difference = numpy.abs(i_plus*flag_gn-i_minus*flag_gn)
                        flag_i_plus = (i_sum-i_sum.min()) > 0.2 * (i_sum.max() - i_sum.min())
                        flag_i_difference = i_difference  > 0.2 * i_difference.max()
                        flag_i = numpy.logical_or(flag_i_plus, flag_i_difference)
                        flag_gn = numpy.logical_and(flag_gn, flag_i)

                    l_gn = []
                    for i_h, i_k, i_l, i_g, i_n in zip(
                            index_h[flag_gn], index_k[flag_gn], index_l[flag_gn], gamma[flag_gn], nu[flag_gn]):
                        if (i_g, i_n) not in l_gn:
                            s_text = f"({i_h:}{i_k:}{i_l:})"
                            ax1.text(i_g, 0.5*(+i_n+nu_max), s_text, alpha=0.5, color="k")
                            ax2.text(i_g, 0.5*(+i_n+nu_max), s_text, alpha=0.5, color="k")
                            ax1.text(i_g, 0.5*(-i_n+nu_max)+nu_min, s_text, alpha=0.5, color="k")
                            ax2.text(i_g, 0.5*(-i_n+nu_max)+nu_min, s_text, alpha=0.5, color="k")
                            l_gn.append((i_g, i_n))
            return [(fig, ax1), ]
        elif self.is_attribute("pd2d_meas"):
            return self.pd2d_meas.plots()
        return []

    def get_dictionary(self):  # noqa: PLR0915
        """Form dictionary. See documentation moduel CrysPy using Jupyter notebook.
        """
        ddict = super().get_dictionary()
        pd2d_meas, range_, exclude = None, None, None

        l_obj = take_items_by_class(self, (Pd2dMeas, ))
        if len(l_obj) > 0:
            pd2d_meas = l_obj[0]


        l_obj = take_items_by_class(self, (Range, ))
        if len(l_obj) > 0:
            range_ = l_obj[0]

        l_obj = take_items_by_class(self, (ExcludeL, ))
        if len(l_obj) > 0:
            exclude = l_obj[0]


        take_offsets_of_grid(ddict, self.get_name())
        if pd2d_meas is not None:
            if not pd2d_meas.is_attribute("gamma"):
                raise RcifFormatError(
                    f"The 2D powder pattern of '{self.get_name():}' is not given on a grid of "
                    "gamma and nu: CrysPy calculates 2D powder patterns on such a grid only "
                    "(patterns in 2theta and phi are not used). Give it as "
                    "_pd2d_meas_gamma_nu_intensity_plus, _pd2d_meas_gamma_nu_intensity_minus "
                    "and their _sigma, or _pd2d_meas_gamma_nu_intensity and "
                    "_pd2d_meas_gamma_nu_intensity_sigma for unpolarized neutrons.")
            # the range is optional, as for 1D powder: without it the whole grid
            gamma_deg = numpy.array(pd2d_meas.gamma, dtype=float) #
            gamma_min_deg, gamma_max_deg = take_range_limits(range_, "gamma")
            nu_deg = numpy.array(pd2d_meas.nu, dtype=float) #
            nu_min_deg, nu_max_deg = take_range_limits(range_, "nu")

            flag_gamma_in = numpy.logical_and(
                gamma_deg >= gamma_min_deg,
                gamma_deg <= gamma_max_deg)

            flag_nu_in = numpy.logical_and(
                nu_deg >= nu_min_deg,
                nu_deg <= nu_max_deg)


            ddict["gamma"] = gamma_deg[flag_gamma_in] * numpy.pi/180.
            ddict["nu"] = nu_deg[flag_nu_in] * numpy.pi/180.

            if pd2d_meas.is_attribute("gn_intensity_plus"):
                int_plus = numpy.array(pd2d_meas.gn_intensity_plus, dtype=float)[flag_gamma_in][:, flag_nu_in]
                s_int_plus = numpy.array(pd2d_meas.gn_intensity_plus_sigma, dtype=float)[flag_gamma_in][:, flag_nu_in]
                int_minus = numpy.array(pd2d_meas.gn_intensity_minus, dtype=float)[flag_gamma_in][:, flag_nu_in]
                s_int_minus = numpy.array(pd2d_meas.gn_intensity_minus_sigma, dtype=float)[flag_gamma_in][:, flag_nu_in]
                ddict["signal_exp_plus"] = numpy.stack([int_plus, s_int_plus], axis=0)
                ddict["signal_exp_minus"] = numpy.stack([int_minus, s_int_minus], axis=0)
            else:
                int_sum = numpy.array(pd2d_meas.gn_intensity, dtype=float)[flag_gamma_in][:, flag_nu_in]
                s_int_sum = numpy.array(pd2d_meas.gn_intensity_sigma, dtype=float)[flag_gamma_in][:, flag_nu_in]
                ddict["signal_exp"] = numpy.stack([int_sum, s_int_sum], axis=0)

            ddict["excluded_points"] = calc_excluded_points(
                gamma_deg[flag_gamma_in], nu_deg[flag_nu_in],
                ddict["offset_gamma"], ddict["offset_nu"], range_, exclude)


        return ddict

    def take_values_not_by_paths(self, ddict_diffrn, l_parameter_name: list=None, l_sigma: list=None):  # noqa: C901, PLR0912, PLR0915
        keys = ddict_diffrn.keys()
        for name in ("texture_sh", "texture_sh_coefficient"):
            if self.is_attribute(name):
                getattr(self, name).take_parameters_from_dictionary(
                    ddict_diffrn, l_parameter_name=list(l_parameter_name or []),
                    l_sigma=list(l_sigma) if l_sigma is not None else [])
        # the background of a 2d pattern is a grid of gamma and nu, not single parameters
        if "background_intensity" in keys:
            pd2d_background = self.pd2d_background
            pd2d_background.intensity = numpy.round(ddict_diffrn["background_intensity"], decimals=5)
            for name, sigma in zip(l_parameter_name or [], l_sigma if l_sigma is not None else []):
                if name[0] == "background_intensity":
                    pd2d_background.intensity_sigma[name[1]] = float(sigma)
            pd2d_background.form_gamma_nu_intensity()

        if (("signal_plus" in keys) and ("signal_minus" in keys) and ("signal_background" in keys)):
            pd2d_proc = Pd2dProc()
            pd2d_proc.gamma = numpy.round(ddict_diffrn["gamma"] * 180./numpy.pi, decimals=5)
            pd2d_proc.nu = numpy.round(ddict_diffrn["nu"] * 180./numpy.pi, decimals=5)
            pd2d_proc.intensity_plus_net = numpy.round(ddict_diffrn["signal_plus"], decimals=5)
            pd2d_proc.intensity_minus_net = numpy.round(ddict_diffrn["signal_minus"], decimals=5)
            pd2d_proc.intensity_bkg_calc = numpy.round(ddict_diffrn["signal_background"], decimals=5)
            pd2d_proc.excluded_points = ddict_diffrn["excluded_points"][:, :]
            pd2d_proc.form_gamma_nu_intensity_plus_net()
            pd2d_proc.form_gamma_nu_intensity_minus_net()
            pd2d_proc.form_gamma_nu_intensity_bkg_calc()
            pd2d_proc.form_gamma_nu_excluded_points()

            if "signal_exp_plus" in keys:
                pd2d_proc.intensity_plus = numpy.round(ddict_diffrn["signal_exp_plus"][0, :, :], decimals=5)
                pd2d_proc.intensity_plus_sigma = numpy.round(ddict_diffrn["signal_exp_plus"][1, :, :], decimals=5)
                pd2d_proc.intensity_minus = numpy.round(ddict_diffrn["signal_exp_minus"][0, :, :], decimals=5)
                pd2d_proc.intensity_minus_sigma = numpy.round(ddict_diffrn["signal_exp_minus"][1, :, :], decimals=5)
                pd2d_proc.form_gamma_nu_intensity_plus()
                pd2d_proc.form_gamma_nu_intensity_plus_sigma()
                pd2d_proc.form_gamma_nu_intensity_minus()
                pd2d_proc.form_gamma_nu_intensity_minus_sigma()
            elif "signal_exp" in keys:
                pd2d_proc.intensity = numpy.round(ddict_diffrn["signal_exp"][0, :, :], decimals=5)
                pd2d_proc.intensity_sigma = numpy.round(ddict_diffrn["signal_exp"][1, :, :], decimals=5)
                pd2d_proc.form_gamma_nu_intensity()
                pd2d_proc.form_gamma_nu_intensity_sigma()

            self.pd2d_proc = pd2d_proc

        l_pd_peak = []
        for item_phase in self.phase.items:
            s_label = f"dict_in_out_{item_phase.label.lower():}"
            if s_label in keys:
                dict_crystal = ddict_diffrn[s_label]
                dict_crystal_keys = dict_crystal.keys()
                if (
                    ("index_hkl" in dict_crystal_keys)
                    and ("ttheta_hkl" in dict_crystal_keys)
                    and ("f_nucl" in dict_crystal_keys)
                ):
                    pd_peak = PdPeakL(loop_name = item_phase.label)
                    int_max = numpy.square(numpy.abs(dict_crystal["f_nucl"]))

                    if "f_m_perp_o" in dict_crystal_keys:
                        int_max += numpy.sum(numpy.square(numpy.abs(dict_crystal["f_m_perp_o"])), axis=0)
                    if "p_1" in dict_crystal_keys:
                        int_max += dict_crystal["p_1"]

                    if "p_3" in dict_crystal_keys:
                        int_plus_max = int_max+dict_crystal["p_3"]
                        int_minus_max = int_max-dict_crystal["p_3"]
                    else:
                        int_plus_max = int_max
                        int_minus_max = int_max

                    index_hkl = dict_crystal["index_hkl"]
                    ttheta_hkl = dict_crystal["ttheta_hkl"]
                    lf = numpy.sin(ttheta_hkl)*numpy.sin(0.5*ttheta_hkl)
                    lf[lf<0] = 1.
                    pd_peak.numpy_index_h = index_hkl[0]
                    pd_peak.numpy_index_k = index_hkl[1]
                    pd_peak.numpy_index_l = index_hkl[2]
                    pd_peak.numpy_ttheta = numpy.round(ttheta_hkl * 180./numpy.pi, decimals=3)
                    pd_peak.numpy_intensity_plus = int_plus_max/lf
                    pd_peak.numpy_intensity_minus = int_minus_max/lf
                    if "multiplicity_hkl" in dict_crystal_keys:
                        pd_peak.numpy_index_mult = dict_crystal["multiplicity_hkl"]
                    if "ttheta_hkl" in dict_crystal_keys:
                        pd_peak.numpy_ttheta = numpy.round(dict_crystal["ttheta_hkl"] * 180./numpy.pi, decimals=3)
                    if (("gamma_hkl" in dict_crystal_keys) and ("nu_hkl" in dict_crystal_keys)):
                        gamma_hkl = dict_crystal["gamma_hkl"]
                        nu_hkl = dict_crystal["nu_hkl"]
                        pd_peak.numpy_gamma = numpy.round(gamma_hkl * 180./numpy.pi, decimals=3)
                        pd_peak.numpy_nu = numpy.round(nu_hkl * 180./numpy.pi, decimals=3)
                    pd_peak.numpy_to_items()
                    l_pd_peak.append(pd_peak)
        if len(l_pd_peak) > 0:
            self.add_items(l_pd_peak)

    def estimate_background(self):
        pd2d_background = self.pd2d_background
        intensity_refinement = numpy.copy(pd2d_background.intensity_refinement)
        pd2d_background.intensity_refinement = numpy.ones_like(intensity_refinement, dtype=bool)
        setup=self.setup
        pd2d_proc = self.pd2d_proc
        res = pd2d_proc.estimate_background(
            pd2d_background,
            offset_gamma=setup.offset_gamma,
            offset_nu = setup.offset_nu)
        pd2d_background.intensity_refinement = intensity_refinement
        pd2d_background.form_gamma_nu_intensity()
        return res
