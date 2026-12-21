
import numpy
import scipy.optimize

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.categories.pd2d_background import Pd2dBackground
from cryspy.numerics.agreement_factors import (
    calc_agreement_factors,
    calc_chi_sq_by_signal,
)
from cryspy.numerics.matrices import (
    calc_bilinear_interpolation_on_grid,
)
from cryspy.numerics.optional_import import optional_module
from cryspy.numerics.profiles.background_points import fit_background_grid
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_ttheta_phi_by_gamma_nu,
)
from cryspy.numerics.strings import form_grid_text, parse_grid_text

matplotlib = optional_module("matplotlib")
plt = optional_module("matplotlib.pyplot")

na = numpy.newaxis

class Pd2dProc(ItemN):
    """
    Calculated 2D diffraction pattern (polarized neutrons).

    Attributes
    ----------
        - gamma_nu_intensity_plus_net, gamma_nu_intensity_minus_net,
          gamma_nu_intensity_plus_total, gamma_nu_intensity_minus_total,
          gamma_nu_intensity_bkg_calc, gamma_nu_intensity_plus,
          gamma_nu_intensity_plus_sigma, gamma_nu_intensity_minus,
          gamma_nu_intensity_minus_sigma (mandatory)

    Internal
    --------
        - gamma, nu, intensity_plus_net, intensity_minus_net,
          intensity_plus_total, intensity_minus_total, intensity_bkg_calc,
          intensity_plus, intensity_plus_sigma, intensity_minus,
          intensity_minus_sigma

    """
    ATTR_MANDATORY_NAMES = (
        "gamma_nu_intensity_plus_net", "gamma_nu_intensity_minus_net",
        "gamma_nu_intensity_bkg_calc", "gamma_nu_excluded_points", )
    ATTR_MANDATORY_TYPES = (str, str, str, str, )

    ATTR_MANDATORY_CIF = (
        "gamma_nu_intensity_plus_net", "gamma_nu_intensity_minus_net",
        "gamma_nu_intensity_bkg_calc", "gamma_nu_excluded_points", )

    ATTR_OPTIONAL_NAMES = (
        "gamma_nu_intensity_plus", "gamma_nu_intensity_plus_sigma",
        "gamma_nu_intensity_minus", "gamma_nu_intensity_minus_sigma",
        "gamma_nu_intensity", "gamma_nu_intensity_sigma", )
    ATTR_OPTIONAL_TYPES = (str, str, str, str, str, str,  )
    ATTR_OPTIONAL_CIF = (
        "gamma_nu_intensity_plus", "gamma_nu_intensity_plus_sigma",
        "gamma_nu_intensity_minus", "gamma_nu_intensity_minus_sigma",
        "gamma_nu_intensity", "gamma_nu_intensity_sigma", )

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = (
        "gamma", "nu", "intensity_plus_net", "intensity_minus_net",
        "intensity_bkg_calc",
        "intensity_plus", "intensity_plus_sigma",
        "intensity_minus", "intensity_minus_sigma",
        "intensity", "intensity_sigma",
        "excluded_points")
    ATTR_INT_PROTECTED_NAMES = ()

    # parameters considered are refined parameters
    ATTR_REF = ()
    ATTR_SIGMA = tuple([f"{_h:}_sigma" for _h in ATTR_REF])
    ATTR_CONSTR_FLAG = tuple([f"{_h:}_constraint" for _h in ATTR_REF])
    ATTR_REF_FLAG = tuple([f"{_h:}_refinement" for _h in ATTR_REF])
    ATTR_CONSTR_MARK = tuple([f"{_h:}_mark" for _h in ATTR_REF])

    # constraints on the parameters
    D_CONSTRAINTS = {}

    # default values for the parameters
    D_DEFAULT = {}
    for key in ATTR_SIGMA:
        D_DEFAULT[key] = 0.
    for key in (ATTR_CONSTR_FLAG + ATTR_REF_FLAG):
        D_DEFAULT[key] = False
    for key in ATTR_CONSTR_MARK:
        D_DEFAULT[key] = ""

    PREFIX = "pd2d_proc"

    def __init__(self, **kwargs) -> None:
        super().__init__()

        # defined for any integer and float parameters
        D_MIN = {}

        # defined for ani integer and float parameters
        D_MAX = {}

        self.__dict__["D_MIN"] = D_MIN
        self.__dict__["D_MAX"] = D_MAX
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    # text tables of the rcif file: (attribute of the text, array, type of the values)
    GRID_TEXTS = (
        ("gamma_nu_intensity_plus_net", "intensity_plus_net", float),
        ("gamma_nu_intensity_minus_net", "intensity_minus_net", float),
        ("gamma_nu_intensity_bkg_calc", "intensity_bkg_calc", float),
        ("gamma_nu_excluded_points", "excluded_points", bool),
        ("gamma_nu_intensity_plus", "intensity_plus", float),
        ("gamma_nu_intensity_plus_sigma", "intensity_plus_sigma", float),
        ("gamma_nu_intensity_minus", "intensity_minus", float),
        ("gamma_nu_intensity_minus_sigma", "intensity_minus_sigma", float),
        ("gamma_nu_intensity", "intensity", float),
        ("gamma_nu_intensity_sigma", "intensity_sigma", float),
    )

    def form_object(self) -> bool:
        """Take gamma, nu and the intensities from the text tables."""
        if getattr(self, "gamma_nu_intensity_plus_net", None) is None:
            return False
        for text_name, array_name, dtype in self.GRID_TEXTS:
            text = getattr(self, text_name, None)
            if text is not None:
                gamma, nu, values = parse_grid_text(text, dtype=dtype)
                self.__dict__["gamma"] = gamma
                self.__dict__["nu"] = nu
                self.__dict__[array_name] = values
        return True

    def form_grid_texts(self) -> None:
        """Write the text tables of the intensities that are given."""
        gamma, nu = getattr(self, "gamma", None), getattr(self, "nu", None)
        if gamma is None or nu is None:
            return
        for text_name, array_name, _ in self.GRID_TEXTS:
            values = getattr(self, array_name, None)
            if values is not None:
                self.__dict__[text_name] = form_grid_text(gamma, nu, values)


    def plots(self):
        return [self.plot_gamma_nu()]

    def plot_gamma_nu(self):  # noqa: PLR0915
        if not(self.is_attribute("gamma") & self.is_attribute("nu") &
               self.is_attribute("intensity_plus_net") &
               self.is_attribute("intensity_minus_net")):
            return

        gamma = self.gamma
        nu = self.nu
        signal_plus = self.intensity_plus_net
        signal_minus = self.intensity_minus_net
        bkg_calc = self.intensity_bkg_calc
        signal_sum = signal_plus + signal_minus + bkg_calc
        signal_difference = signal_plus - signal_minus

        flag_polarized, flag_unpolarized = False, False
        if self.is_attribute("intensity_plus"):
            flag_polarized = True
        if self.is_attribute("intensity"):
            flag_unpolarized = True

        if flag_polarized:
            signal_exp_plus = self.intensity_plus
            signal_exp_minus = self.intensity_minus
            signal_exp_plus_sigma = self.intensity_plus_sigma
            signal_exp_minus_sigma = self.intensity_minus_sigma
            signal_exp_sum = signal_exp_plus + signal_exp_minus
            signal_exp_difference = signal_exp_plus - signal_exp_minus
            signal_exp_sum_sigma_sq = numpy.square(signal_exp_plus_sigma)+numpy.square(signal_exp_minus_sigma)
            signal_exp_sum_sigma = numpy.sqrt(signal_exp_sum_sigma_sq)
        elif flag_unpolarized:
            signal_exp_sum = self.intensity
            signal_exp_sum_sigma = self.intensity_sigma
            signal_exp_sum_sigma_sq = numpy.square(signal_exp_sum_sigma)

        excluded_points = numpy.logical_or(
            self.excluded_points,
            numpy.isnan(signal_exp_sum))
        included_points = numpy.logical_not(excluded_points)

        signal_em_sum = numpy.concatenate([numpy.flip(signal_sum, axis=1), signal_exp_sum], axis=1)
        if flag_polarized:
            signal_em_difference = numpy.concatenate(
                [numpy.flip(signal_difference, axis=1), signal_exp_difference], axis=1
            )

        max_val = max([numpy.nanmax(signal_exp_sum[included_points]), numpy.nanmax(signal_sum[included_points])])
        min_val = numpy.nanmin(signal_em_sum)
        max_val = max_val - (max_val-min_val)*0.25

        alpha_excl_points = numpy.zeros(signal_exp_sum.shape, dtype=int)
        alpha_excl_points[excluded_points]=200
        alpha_em_sum = numpy.concatenate([numpy.zeros_like(alpha_excl_points), alpha_excl_points], axis=1).transpose()

        zz_sum = numpy.stack([
            numpy.concatenate([numpy.zeros_like(alpha_excl_points), alpha_excl_points], axis=1).transpose(),
            numpy.concatenate([numpy.zeros_like(alpha_excl_points), alpha_excl_points], axis=1).transpose(),
            numpy.concatenate([numpy.zeros_like(alpha_excl_points), alpha_excl_points], axis=1).transpose(),
            alpha_em_sum],axis=2)

        extent = [gamma.min(), gamma.max(), nu.min(), nu.max()]
        cmap_sum = plt.get_cmap("turbo") # BuPu

        if flag_polarized:
            fig, axs = plt.subplots(2,2, sharex=True)
            ax1, ax2, ax3, ax4 = axs[0,0], axs[0,1], axs[1,0], axs[1,1]
        elif flag_unpolarized:
            fig, axs = plt.subplots(2, 1, sharex=True)
            ax1, ax3= axs[0], axs[1]

        norm_1 = matplotlib.colors.Normalize(vmax=max_val, vmin=min_val)
        ax1.imshow(signal_em_sum.transpose(), origin="lower", aspect="auto", cmap=cmap_sum, norm= norm_1, extent=extent)
        ax1.imshow(zz_sum, origin="lower", aspect="auto", alpha=0.8, extent=extent)

        ax1.set_xticks([])
        ax1.set_xlabel(r"$\gamma$ (deg.)")
        ax1.set_yticks([])
        ax1.set_ylabel("  Model       Experiment")

        if flag_polarized:
            cmap_difference = plt.get_cmap("turbo") # BrBG
            max_val = numpy.nanmax(numpy.abs(signal_em_difference))*0.50
            norm_2 = matplotlib.colors.Normalize(vmax=max_val, vmin=-max_val)
            ax2.imshow(signal_em_difference.transpose(), origin="lower", aspect="auto",
                      norm=norm_2,
                      cmap=cmap_difference,
                      extent=extent)

            ax2.set_xticks([])
            ax2.set_xlabel(r"$\gamma$ (deg.)")
            ax2.set_yticks([])

        ax1.set_ylabel("  Model       Experiment")

        chi_sq_per_n_sum = calc_agreement_factors(
            signal_exp_sum, signal_exp_sum_sigma, signal_sum,
            flag_in=included_points)["chi_sq_per_n"]

        ax1.set_title(r"Unpolarized signal $\chi^2/n=$"+f"{chi_sq_per_n_sum:.2f}")


        ttheta, signal_projection_sum, signal_projection_exp_sum, signal_projection_exp_sum_sigma, \
            signal_projection_difference, signal_projection_exp_difference, signal_projection_exp_difference_sigma = \
            self.calc_projections_sum_difference()

        ax3.fill_between(
            ttheta[: gamma.size],
            (signal_projection_exp_sum - signal_projection_exp_sum_sigma)[: gamma.size],
            (signal_projection_exp_sum + signal_projection_exp_sum_sigma)[: gamma.size],
            color="k",
            alpha=0.4,
            label="experiment",
        )

        # ax3.errorbar(
        #     yerr=signal_projection_exp_sum_sigma[:gamma.size], fmt="ko", alpha=0.2, label="experiment")
        ax3.plot(ttheta[:gamma.size], signal_projection_sum[:gamma.size], "b-", label="model", linewidth=1)

        y_min_d, y_max_d = ax3.get_ylim()
        param = y_min_d-numpy.nanmax((signal_projection_exp_sum-signal_projection_sum)[:gamma.size])
        ax3.plot([ttheta[:gamma.size].min(), ttheta[:gamma.size].max()], [param, param], "k:")
        ax3.plot(ttheta[:gamma.size], (signal_projection_exp_sum-signal_projection_sum)[:gamma.size]+param,
            "r-", alpha=0.5) # , label="difference"

        ax3.legend()
        ax3.set_xlabel(r"$2\theta$ (deg.)")

        if flag_polarized:
            chi_sq_per_n_difference = calc_agreement_factors(
                signal_exp_difference, signal_exp_sum_sigma,
                signal_difference)["chi_sq_per_n"]
            ax2.set_title(r"Polarized signal $\chi^2/n=$"+f"{chi_sq_per_n_difference:.2f}")

            ax4.fill_between(
                ttheta[: gamma.size],
                (signal_projection_exp_difference - signal_projection_exp_difference_sigma)[: gamma.size],
                (signal_projection_exp_difference + signal_projection_exp_difference_sigma)[: gamma.size],
                color="k",
                alpha=0.4,
                label="experiment",
            )
            # ax4.errorbar(
            #     yerr=signal_projection_exp_difference_sigma[:gamma.size], fmt="ko", alpha=0.2, label="experiment")
            ax4.plot(ttheta[:gamma.size], signal_projection_difference[:gamma.size], "b-", label="model", linewidth=1)

            y_min_d, y_max_d = ax4.get_ylim()
            param = y_min_d-numpy.nanmax((signal_projection_exp_difference-signal_projection_difference)[:gamma.size])
            ax4.plot([ttheta[:gamma.size].min(), ttheta[:gamma.size].max()], [param, param], "k:")
            ax4.plot(
                ttheta[: gamma.size],
                (signal_projection_exp_difference - signal_projection_difference)[: gamma.size] + param,
                "r-",
                alpha=0.5,
            ) #, label="difference"
            ax4.legend()
            ax4.set_xlabel(r"$2\theta$ (deg.)")

        return (fig, ax1)

    def calc_projections_sum_difference(self):  # noqa: PLR0915
        gamma = self.gamma
        nu = self.nu

        gamma_rad, nu_rad = gamma*numpy.pi/180., nu*numpy.pi/180.
        ttheta_rad, phi_rad = calc_ttheta_phi_by_gamma_nu(
            gamma_rad[:, na], nu_rad[na, :], flag_gamma=False, flag_nu=False)[:2]
        ttheta_2d = ttheta_rad * 180./numpy.pi

        ttheta_step = numpy.round(gamma[1]-gamma[0], decimals=5)
        ttheta_min = gamma.min()
        ttheta_index = numpy.round((ttheta_2d-ttheta_min)/ttheta_step, decimals=0).astype(int)

        ttheta = numpy.linspace(
            ttheta_min,
            ttheta_step*ttheta_index.max()+ttheta_min,
            ttheta_index.max(), endpoint=False)

        signal_plus = self.intensity_plus_net
        signal_minus = self.intensity_minus_net
        bkg_calc = self.intensity_bkg_calc
        signal_sum = signal_plus + signal_minus + bkg_calc
        signal_difference = signal_plus - signal_minus

        flag_polarized, flag_unpolarized = False, False
        if self.is_attribute("intensity_plus"):
            flag_polarized = True
        elif self.is_attribute("intensity"):
            flag_unpolarized = True

        if flag_polarized:
            signal_exp_plus = self.intensity_plus
            signal_exp_minus = self.intensity_minus
            signal_exp_plus_sigma = self.intensity_plus_sigma
            signal_exp_minus_sigma = self.intensity_minus_sigma
            signal_exp_sum = signal_exp_plus + signal_exp_minus
            signal_exp_difference = signal_exp_plus - signal_exp_minus
            signal_exp_sum_sigma_sq = numpy.square(signal_exp_plus_sigma)+numpy.square(signal_exp_minus_sigma)
        elif flag_unpolarized:
            signal_exp_sum = self.intensity
            signal_exp_sum_sigma_sq = numpy.square(self.intensity_sigma)

        excluded_points = numpy.logical_or(
            self.excluded_points,
            numpy.isnan(signal_exp_sum))
        included_points = numpy.logical_not(excluded_points)

        signal_projection_sum = numpy.zeros_like(ttheta)
        signal_projection_exp_sum = numpy.zeros_like(ttheta)
        signal_projection_difference = numpy.zeros_like(ttheta)
        signal_projection_exp_sum_sigma = numpy.zeros_like(ttheta)
        signal_projection_exp_difference = numpy.zeros_like(ttheta)
        signal_projection_exp_difference_sigma = numpy.zeros_like(ttheta)

        if flag_polarized:
            flag_nonan = numpy.logical_not(numpy.isnan(signal_exp_difference))
        elif flag_polarized:
            flag_nonan = numpy.logical_not(numpy.isnan(signal_exp_sum))

        for ind in range(ttheta.size):
            flag_1 = ttheta_index == ind
            flag = numpy.logical_and(flag_1, included_points)
            points = numpy.sum(flag)
            if points != 0:
                signal_projection_sum[ind] += numpy.sum(signal_sum[flag])/points
                signal_projection_exp_sum[ind] += numpy.sum(signal_exp_sum[flag])/points
                signal_projection_exp_sum_sigma[ind] += numpy.sqrt(numpy.sum(signal_exp_sum_sigma_sq[flag]))/points
            else:
                signal_projection_sum[ind] = numpy.nan
                signal_projection_exp_sum[ind] = numpy.nan
                signal_projection_exp_sum_sigma[ind] = numpy.nan
            if flag_polarized:
                flag = numpy.logical_and(flag_1, flag_nonan)
                points = numpy.sum(flag)
                if points != 0:
                    signal_projection_difference[ind] += numpy.sum(signal_difference[flag])/points
                    signal_projection_exp_difference[ind] += numpy.sum(signal_exp_difference[flag])/points
                    signal_projection_exp_difference_sigma[ind] += (
                        numpy.sqrt(numpy.sum(signal_exp_sum_sigma_sq[flag])) / points
                    )
                else:
                    signal_projection_difference[ind] = numpy.nan
                    signal_projection_exp_difference[ind] = numpy.nan
                    signal_projection_exp_difference_sigma[ind] = numpy.nan


        return ttheta, signal_projection_sum, signal_projection_exp_sum, signal_projection_exp_sum_sigma, \
            signal_projection_difference, signal_projection_exp_difference, signal_projection_exp_difference_sigma

    def plot_diff_total(self):
        if not(self.is_attribute("gamma") & self.is_attribute("nu") &
               self.is_attribute("intensity_plus_total") &
               self.is_attribute("intensity_minus_total")):
            return
        fig, ax = plt.subplots()
        ax.set_title("Polarized intensity")
        ax.set_xlabel("2 theta (degrees)")
        ax.set_ylabel('nu (degrees)')

        np_tth = numpy.array(self.gamma, dtype=float)
        np_nu = numpy.array(self.nu, dtype=float)
        np_up = self.intensity_plus_net
        np_down = self.intensity_minus_net
        np_diff = np_up - np_down

        norm = matplotlib.colors.Normalize(vmax=abs(np_diff).max(),
                                           vmin=-abs(np_diff).max())

        extent =(np_tth.min(), np_tth.max(), np_nu.min(), np_nu.max())
        plt.set_cmap('rainbow')
        ax.imshow(np_diff.transpose(), interpolation='bilinear', extent=extent,
                  alpha=0.9, origin="lower", norm=norm)

        return (fig, ax)


    def estimate_gamma_nu_offsets(self):
        """Estimate the offsets of γ and ν (degrees) which minimize χ² of
        the sum (and of the difference for polarized data) of the measured
        and calculated intensities, by the Nelder-Mead method.

        Returns
        -------
        scipy.optimize.OptimizeResult
            res.x is [offset_gamma, offset_nu].
        """
        coeff_difference = 0.5
        gamma = self.gamma
        nu = self.nu
        flag_polarized, flag_unpolarized = False, False
        if self.is_attribute("intensity_plus"):
            flag_polarized = True
        elif self.is_attribute("intensity"):
            flag_unpolarized = True

        signal_sum = self.intensity_plus_net + self.intensity_minus_net + self.intensity_bkg_calc
        signal_difference = self.intensity_plus_net - self.intensity_minus_net

        if flag_polarized:
            signal_exp_sum = self.intensity_plus + self.intensity_minus
            signal_exp_difference = self.intensity_plus - self.intensity_minus
            signal_exp_sum_sigma = numpy.sqrt(
                numpy.square(self.intensity_plus_sigma) +
                numpy.square(self.intensity_minus_sigma))
        elif flag_unpolarized:
            signal_exp_sum = self.intensity
            signal_exp_sum_sigma = self.intensity_sigma

        included_points = numpy.logical_not(self.excluded_points)

        def calc_chi_sq(param):
            offset_gamma = param[0]
            offset_nu = param[1]
            model_sum = calc_bilinear_interpolation_on_grid(
                gamma, nu, signal_sum, gamma-offset_gamma, nu-offset_nu)
            chi_sq_sum = calc_chi_sq_by_signal(
                signal_exp_sum, signal_exp_sum_sigma, model_sum,
                included_points=included_points, flag_skip_nan=True)[0]

            if flag_polarized:
                model_difference = calc_bilinear_interpolation_on_grid(
                    gamma, nu, signal_difference, gamma-offset_gamma, nu-offset_nu)
                chi_sq_difference = calc_chi_sq_by_signal(
                    signal_exp_difference, signal_exp_sum_sigma, model_difference,
                    flag_skip_nan=True)[0]
                chi_sq = (1. - coeff_difference) * chi_sq_sum + coeff_difference* chi_sq_difference
            elif flag_unpolarized:
                chi_sq = chi_sq_sum
            return chi_sq

        param = numpy.array([0., 0.], dtype=float)
        res = scipy.optimize.minimize(calc_chi_sq, param, method="Nelder-Mead")
        return res

    def estimate_background(self,
            pd2d_background: Pd2dBackground, offset_gamma: float = 0, offset_nu: float = 0):
        """Fit the intensities of the background grid to the measured minus the calculated pattern.

        The background is the bilinear interpolation of the intensities at
        the nodes of the grid (gamma, nu): they are found by linear least
        squares (fit_background_grid; the nodes and the flags of refinement
        are kept), intensity_bkg_calc is set.

        Parameters
        ----------
        pd2d_background : Pd2dBackground
            Background grid; its intensities are changed.
        offset_gamma, offset_nu : float
            Zero shifts of gamma and nu, degrees.

        Returns
        -------
        scipy.optimize.OptimizeResult
            fun is chi_sq of the background.
        """
        gamma = numpy.asarray(self.gamma, dtype=float) + offset_gamma
        nu = numpy.asarray(self.nu, dtype=float) + offset_nu
        if self.is_attribute("intensity_plus"):
            signal_exp_sum = self.intensity_plus + self.intensity_minus
            signal_exp_sum_sigma = numpy.sqrt(
                numpy.square(self.intensity_plus_sigma) + numpy.square(self.intensity_minus_sigma))
        else:
            signal_exp_sum = self.intensity
            signal_exp_sum_sigma = self.intensity_sigma
        target = numpy.asarray(signal_exp_sum, dtype=float) - \
            numpy.asarray(self.intensity_plus_net + self.intensity_minus_net, dtype=float)
        sigma = numpy.asarray(signal_exp_sum_sigma, dtype=float)
        flag_in = numpy.logical_not(numpy.asarray(self.excluded_points, dtype=bool)) & \
            numpy.isfinite(target) & numpy.isfinite(sigma) & (sigma > 0.)
        weight = numpy.where(flag_in, 1. / numpy.square(numpy.where(flag_in, sigma, 1.)), 0.)
        gamma_grid = numpy.asarray(pd2d_background.gamma, dtype=float)
        nu_grid = numpy.asarray(pd2d_background.nu, dtype=float)
        order_gamma, order_nu = numpy.argsort(gamma_grid), numpy.argsort(nu_grid)
        intensity_sorted, chi_sq = fit_background_grid(
            gamma, nu, target, weight, gamma_grid[order_gamma], nu_grid[order_nu])
        intensity = numpy.zeros_like(intensity_sorted)
        intensity[numpy.ix_(order_gamma, order_nu)] = intensity_sorted
        pd2d_background.intensity = numpy.round(intensity, decimals=5)
        pd2d_background.form_gamma_nu_intensity()
        self.intensity_bkg_calc = pd2d_background.interpolate_by_points(gamma, nu)
        self.form_grid_texts()
        return scipy.optimize.OptimizeResult(
            fun=chi_sq, success=True, nfev=1,
            message=f"Linear least squares of the background: chi_sq {chi_sq:.6g} at {int(flag_in.sum())} points.")
