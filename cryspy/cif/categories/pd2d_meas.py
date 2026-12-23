
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.numerics.optional_import import optional_module
from cryspy.numerics.profiles.gamma_nu import recal_int_to_gammanu_grid
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import (
    calc_ttheta_phi_by_gamma_nu,
)
from cryspy.numerics.strings import form_grid_text, parse_grid_text

matplotlib = optional_module("matplotlib")
plt = optional_module("matplotlib.pyplot")

na = numpy.newaxis

class Pd2dMeas(ItemN):
    """
    Measured 2D diffraction pattern (polarized neutrons).

    This section contains the measured diffractogram and information
    about the conditions used for the measurement of the diffraction
    data set, prior to processing and application of correction
    terms.

    """
    ATTR_MANDATORY_NAMES = ()
    ATTR_MANDATORY_TYPES = ()
    # ("matrix", "matrix", "matrix", "matrix")
    ATTR_MANDATORY_CIF = ()

    ATTR_OPTIONAL_NAMES = (
        "ttheta_phi_intensity_plus", "ttheta_phi_intensity_plus_sigma",
        "ttheta_phi_intensity_minus", "ttheta_phi_intensity_minus_sigma",
        "gamma_nu_intensity_plus", "gamma_nu_intensity_plus_sigma",
        "gamma_nu_intensity_minus", "gamma_nu_intensity_minus_sigma",
        "gamma_nu_intensity", "gamma_nu_intensity_sigma")
    ATTR_OPTIONAL_TYPES = (
        str, str, str, str, str, str, str, str, str, str)
    ATTR_OPTIONAL_CIF = (
        "2theta_phi_intensity_plus", "2theta_phi_intensity_plus_sigma",
        "2theta_phi_intensity_minus", "2theta_phi_intensity_minus_sigma",
        "gamma_nu_intensity_plus", "gamma_nu_intensity_plus_sigma",
        "gamma_nu_intensity_minus", "gamma_nu_intensity_minus_sigma",
        "gamma_nu_intensity", "gamma_nu_intensity_sigma")

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ("ttheta", "phi", "intensity_plus", "intensity_plus_sigma",
                      "intensity_minus", "intensity_minus_sigma", "gamma", "nu",
                      "gn_intensity_plus", "gn_intensity_plus_sigma",
                      "gn_intensity_minus", "gn_intensity_minus_sigma",
                      "gn_intensity", "gn_intensity_sigma")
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

    PREFIX = "pd2d_meas"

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

    # text tables of the rcif file: (attribute of the text, columns, rows, array)
    GRID_TEXTS = (
        ("ttheta_phi_intensity_plus", "ttheta", "phi", "intensity_plus"),
        ("ttheta_phi_intensity_plus_sigma", "ttheta", "phi", "intensity_plus_sigma"),
        ("ttheta_phi_intensity_minus", "ttheta", "phi", "intensity_minus"),
        ("ttheta_phi_intensity_minus_sigma", "ttheta", "phi", "intensity_minus_sigma"),
        ("gamma_nu_intensity_plus", "gamma", "nu", "gn_intensity_plus"),
        ("gamma_nu_intensity_plus_sigma", "gamma", "nu", "gn_intensity_plus_sigma"),
        ("gamma_nu_intensity_minus", "gamma", "nu", "gn_intensity_minus"),
        ("gamma_nu_intensity_minus_sigma", "gamma", "nu", "gn_intensity_minus_sigma"),
        ("gamma_nu_intensity", "gamma", "nu", "gn_intensity"),
        ("gamma_nu_intensity_sigma", "gamma", "nu", "gn_intensity_sigma"),
    )

    def form_object(self) -> None:
        """Take the angles and the intensities from the text tables."""
        for text_name, column_name, row_name, array_name in self.GRID_TEXTS:
            text = getattr(self, text_name, None)
            if text is not None:
                column_values, row_values, values = parse_grid_text(text)
                self.__dict__[column_name] = column_values
                self.__dict__[row_name] = row_values
                self.__dict__[array_name] = values

    def form_grid_texts(self) -> None:
        """Write the text tables of the intensities that are given."""
        for text_name, column_name, row_name, array_name in self.GRID_TEXTS:
            l_value = [getattr(self, name, None) for name in (column_name, row_name, array_name)]
            if all(value is not None for value in l_value):
                self.__dict__[text_name] = form_grid_text(*l_value)


    def recalc_to_gamma_nu_grid(self):
        """Recalculate the measured intensities from the (2θ, φ) grid to a
        regular grid of the detector angles γ, ν (ν from -10 to 15 degrees).

        Returns
        -------
        gamma : numpy.ndarray
            Grid of γ, degrees.
        nu : numpy.ndarray
            Grid of ν, degrees.
        l_intensity : list of numpy.ndarray
            Intensities up, down, their sum and difference on the grid.
        """
        l_tth_grid = numpy.array(self.ttheta)*numpy.pi/180.
        l_phi_grid = numpy.array(self.phi)*numpy.pi/180.
        int_u = numpy.array(self.intensity_plus, dtype=float).transpose()
        int_d = numpy.array(self.intensity_minus, dtype=float).transpose()
        int_sum = int_u + int_d
        int_diff = int_u - int_d

        min_tth, max_tth = min(l_tth_grid), max(l_tth_grid)

        min_gamma, max_gamma = min_tth, max_tth
        num_gamma = len(l_tth_grid)

        min_nu, max_nu = -10.*numpy.pi/180., 15.*numpy.pi/180.
        num_nu = len(l_phi_grid)

        l_gamma_grid = numpy.linspace(min_gamma, max_gamma, num=num_gamma)
        l_nu_grid = numpy.linspace(min_nu, max_nu, num=num_nu)

        int_u_out = numpy.array(
            recal_int_to_gammanu_grid(l_tth_grid, l_phi_grid, int_u, l_gamma_grid, l_nu_grid), dtype=float
        )
        int_d_out = numpy.array(
            recal_int_to_gammanu_grid(l_tth_grid, l_phi_grid, int_d, l_gamma_grid, l_nu_grid), dtype=float
        )
        int_sum_out = numpy.array(
            recal_int_to_gammanu_grid(l_tth_grid, l_phi_grid, int_sum, l_gamma_grid, l_nu_grid), dtype=float
        )
        int_diff_out = numpy.array(
            recal_int_to_gammanu_grid(l_tth_grid, l_phi_grid, int_diff, l_gamma_grid, l_nu_grid), dtype=float
        )

        return l_gamma_grid*180./numpy.pi, l_nu_grid*180./numpy.pi, [int_u_out, int_d_out, int_sum_out, int_diff_out]

    def plots(self):
        return [self.plot_gamma_nu(), ]

    def plot_gamma_nu(self):  # noqa: PLR0912, PLR0915
        flag_polarized = (self.is_attribute("gamma") & self.is_attribute("nu") &
               self.is_attribute("gn_intensity_plus") &
               self.is_attribute("gn_intensity_minus"))
        flag_unpolarized = (self.is_attribute("gamma") & self.is_attribute("nu") &
               self.is_attribute("gn_intensity"))

        if not(self.is_attribute("gamma") & self.is_attribute("nu")):
            return

        gamma = self.gamma
        nu = self.nu
        if flag_polarized:
            signal_exp_plus = self.gn_intensity_plus
            signal_exp_minus = self.gn_intensity_minus
            signal_exp_plus_sigma = self.gn_intensity_plus_sigma
            signal_exp_minus_sigma = self.gn_intensity_minus_sigma
            signal_exp_sum = signal_exp_plus + signal_exp_minus
            signal_exp_difference = signal_exp_plus - signal_exp_minus
            signal_exp_sum_sigma_sq = numpy.square(signal_exp_plus_sigma)+numpy.square(signal_exp_minus_sigma)
        elif flag_unpolarized:
            signal_exp_sum = self.gn_intensity
            signal_exp_sum_sigma_sq = numpy.square(self.gn_intensity_sigma)
        else:
            return

        max_val = numpy.nanmax(signal_exp_sum)
        min_val = numpy.nanmin(signal_exp_sum)
        max_val = max_val - (max_val-min_val)*0.25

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

        signal_projection_exp_sum = numpy.zeros_like(ttheta)
        signal_projection_exp_difference = numpy.zeros_like(ttheta)
        signal_projection_exp_sum_sigma = numpy.zeros_like(ttheta)
        signal_projection_exp_difference_sigma = numpy.zeros_like(ttheta)

        if flag_polarized:
            flag_nonan = numpy.logical_not(numpy.isnan(signal_exp_difference))
        elif flag_unpolarized:
            flag_nonan = numpy.logical_not(numpy.isnan(signal_exp_sum))
        for ind in range(ttheta.size):
            flag_1 = ttheta_index == ind
            flag = numpy.logical_and(flag_1, flag_nonan)
            points = numpy.sum(flag)
            if points != 0:
                signal_projection_exp_sum[ind] += numpy.sum(signal_exp_sum[flag])/points
                signal_projection_exp_sum_sigma[ind] += numpy.sqrt(numpy.sum(signal_exp_sum_sigma_sq[flag]))/points
            else:
                signal_projection_exp_sum[ind] = numpy.nan
                signal_projection_exp_sum_sigma[ind] = numpy.nan

            if flag_polarized:
                flag = numpy.logical_and(flag_1, flag_nonan)
                points = numpy.sum(flag)
                if points != 0:
                    signal_projection_exp_difference[ind] += numpy.sum(signal_exp_difference[flag])/points
                    signal_projection_exp_difference_sigma[ind] += (
                        numpy.sqrt(numpy.sum(signal_exp_sum_sigma_sq[flag])) / points
                    )
                else:
                    signal_projection_exp_difference[ind] = numpy.nan
                    signal_projection_exp_difference_sigma[ind] = numpy.nan


        extent = [gamma.min(), gamma.max(), nu.min(), nu.max()]

        cmap_sum = plt.get_cmap("turbo") # BuPu
        if flag_polarized:
            fig, axs = plt.subplots(2, 2, sharex=True)
            ax1, ax2, ax3, ax4 = axs[0,0], axs[0,1], axs[1,0], axs[1,1]
        elif flag_unpolarized:
            fig, axs = plt.subplots(2, 1, sharex=True)
            ax1, ax3= axs[0], axs[1]

        norm_1 = matplotlib.colors.Normalize(vmax=max_val, vmin=min_val)
        hh = numpy.copy(signal_exp_sum)
        hh[numpy.isnan(hh)]=0
        ax1.imshow(hh.transpose(), origin="lower", aspect="auto", cmap=cmap_sum, norm= norm_1, extent=extent)

        ax1.set_xticks([])
        ax1.set_xlabel(r"$\gamma$ (deg.)")
        ax1.set_yticks([])
        ax1.set_ylabel(r"$\nu$ (deg.)")

        if flag_polarized:
            cmap_difference = plt.get_cmap("turbo") # BrBG
            max_val = numpy.nanmax(numpy.abs(signal_exp_difference))*0.50
            norm_2 = matplotlib.colors.Normalize(vmax=max_val, vmin=-max_val)
            hh = numpy.copy(signal_exp_difference)
            hh[numpy.isnan(hh)]=0
            ax2.imshow(hh.transpose(), origin="lower", aspect="auto",
                      norm=norm_2,
                      cmap=cmap_difference,
                      extent=extent)

            ax2.set_xticks([])
            ax2.set_xlabel(r"$\gamma$ (deg.)")
            ax2.set_yticks([])
            ax2.set_ylabel(r"$\nu$ (deg.)")

        ax1.set_title(r"Unpolarized signal")


        ax3.fill_between(
            ttheta[:gamma.size],(signal_projection_exp_sum-signal_projection_exp_sum_sigma)[:gamma.size],
            (signal_projection_exp_sum+signal_projection_exp_sum_sigma)[:gamma.size], color="k", alpha=0.4)

        ax3.set_xlabel(r"$2\theta$ (deg.)")

        if flag_polarized:
            ax2.set_title(r"Polarized signal")

            ax4.fill_between(
                ttheta[: gamma.size],
                (signal_projection_exp_difference - signal_projection_exp_difference_sigma)[: gamma.size],
                (signal_projection_exp_difference + signal_projection_exp_difference_sigma)[: gamma.size],
                color="k",
                alpha=0.4,
            )

            # ax4.errorbar(
            #     yerr=signal_projection_exp_difference_sigma[:gamma.size], fmt="ko", alpha=0.2)

            ax4.set_xlabel(r"$2\theta$ (deg.)")

        return (fig, ax1)

