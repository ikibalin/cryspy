"""Pd2dBackground class."""

import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.categories.pd2d_meas import Pd2dMeas
from cryspy.numerics.matrices import (
    calc_bilinear_interpolation_on_grid,
)
from cryspy.numerics.strings import (
    form_grid_text,
    parse_grid_text,
    string_to_value_error_mark,
    value_error_mark_to_string,
)

na = numpy.newaxis

class Pd2dBackground(ItemN):
    """
    Pd2dBackground class.

    PdInstrReflexAsymmetry describes asymmetry of Bragg reflections for
    1d powder diffractometer.

    Attributes
    ----------
        - ttheta_phi_intensity

    Internal Attributes
    -------------------
        - ttheta, phi, intensity, intensity_sigma
        - intensity_refinement, intensity_constraint

    Methods
    -------
        - get_variable_names
        - get_variable_by_name, set_variable_by_name
        - form_gamma_nu_intensity, define_points
        - interpolate_by_points
    """

    ATTR_MANDATORY_NAMES = ()
    ATTR_MANDATORY_TYPES = ()
    # ("matrix", "matrix", "matrix", "matrix")
    ATTR_MANDATORY_CIF = ()

    ATTR_OPTIONAL_NAMES = ("gamma_nu_intensity", )
    ATTR_OPTIONAL_TYPES = (str, )
    ATTR_OPTIONAL_CIF = ("gamma_nu_intensity", )

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ("intensity", "intensity_sigma",
                      "intensity_refinement", "intensity_constraint",
                      "gamma", "nu")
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

    PREFIX = "pd2d_background"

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

    def form_object(self):
        """Take gamma, nu and the background points from the text table."""
        gamma, nu, words = parse_grid_text(self.gamma_nu_intensity, dtype=str)
        np_value_sigma = numpy.array([[string_to_value_error_mark(word)[:2] for word in l_word]
                                      for l_word in words], dtype=float)
        self.__dict__["gamma"] = gamma.tolist()
        self.__dict__["nu"] = nu.tolist()
        self.__dict__["intensity"] = np_value_sigma[:, :, 0]
        self.__dict__["intensity_sigma"] = numpy.where(
            numpy.isnan(np_value_sigma[:, :, 1]), 0., np_value_sigma[:, :, 1])
        self.__dict__["intensity_refinement"] = numpy.where(
            numpy.isnan(np_value_sigma[:, :, 1]), False, True)
        self.__dict__["intensity_constraint"] = numpy.zeros(
            shape=np_value_sigma[:, :, 0].shape, dtype=bool)
        self.__dict__["intensity_mark"] = numpy.array(
            [[string_to_value_error_mark(word)[2] for word in l_word] for l_word in words], dtype=str)

    def form_gamma_nu_intensity(self) -> None:
        """Write the text table gamma_nu_intensity from the background points."""
        if self.nu is None or self.gamma is None or self.intensity is None:
            return
        words = [[value_error_mark_to_string(value, sigma, mark) if flag_refinement else value
                  for value, sigma, flag_refinement, mark in zip(*l_column)]
                 for l_column in zip(self.intensity, self.intensity_sigma, self.intensity_refinement,
                                     self.intensity_mark)]
        self.__dict__["gamma_nu_intensity"] = form_grid_text(self.gamma, self.nu, words)


    def get_variable_names(self) -> list:
        """
        Get names of variable as a list.

        (((#prefix, #NAME), (#attribute, (#index_1, #index_2)))

        Returns
        -------
        list
            List of names of variable.

        """
        prefix = self.PREFIX
        if self.is_attribute("intensity"):
            np_i, np_j = numpy.where(numpy.asarray(self.intensity_refinement, dtype=bool))
            return [((prefix, None), ("intensity", (i, j)))
                    for i, j in zip(np_i, np_j)]
        else:
            return []

    def get_variable_by_name(self, name: tuple) -> float | int | str:
        """
        Get variable given by name.

        Parameters
        ----------
        name : tuple
            (((#prefix, ), (#attribute, (#index_1, #index_2)))

        Returns
        -------
        Union[float, int, str]
            Value.

        """
        prefix_t = name[0]
        if prefix_t[0] != self.PREFIX:
            return None
        if len(name) == 1:
            return self
        attr_t = name[1]
        attr_name, ind_ij = attr_t
        return getattr(self, attr_name)[ind_ij]

    def set_variable_by_name(self, name: tuple, value) -> None:
        """
        Set value to variable given by name.

        Parameters
        ----------
        name : tuple
            (((#prefix, ), (#attribute, ))
        value : TYPE
            DESCRIPTION.

        Returns
        -------
        None

        """
        prefix_t, attr_t = name
        if prefix_t[0] != self.PREFIX:
            return
        attr_name, ind_ij = attr_t
        np_val = getattr(self, attr_name)
        np_val[ind_ij] = value

    def interpolate_by_points(self, tth, phi):
        """Interpolate by points."""
        l_phi_b = self.nu
        l_tth_b = self.gamma
        if len(l_tth_b) == 0:
            return numpy.zeros((tth.size, phi.size), dtype=float)
        # intensity: shape (n_gamma, n_nu)
        return calc_bilinear_interpolation_on_grid(
            l_tth_b, l_phi_b, numpy.array(self.intensity, dtype=float), tth, phi)

    def is_variables(self):
        """
        Redefine function
        """
        return numpy.any(self.intensity_refinement)


    def define_points(self, pd2d_meas: Pd2dMeas, step_gamma: float = 10., step_nu: float = 10.):
        gamma = numpy.asarray(pd2d_meas.gamma, dtype=float)
        nu = numpy.asarray(pd2d_meas.nu, dtype=float)
        # the intensities of the grid (gamma, nu), shape (n_gamma, n_nu)
        if pd2d_meas.is_attribute("gamma_nu_intensity_plus"):
            intensity = numpy.asarray(pd2d_meas.gn_intensity_plus, dtype=float) + \
                numpy.asarray(pd2d_meas.gn_intensity_minus, dtype=float)
        else:
            intensity = numpy.asarray(pd2d_meas.gn_intensity, dtype=float)

        points_tth = int((gamma.max()-gamma.min())/step_gamma + 2)
        points_phi = int((nu.max()-nu.min())/step_nu + 2)

        ttheta_bkgr = numpy.linspace(gamma.min(), gamma.max(), points_tth, endpoint=True)
        phi_bkgr = numpy.linspace(nu.min(), nu.max(), points_phi, endpoint=True)

        flags_tth = numpy.abs(gamma[na, :]-ttheta_bkgr[:, na])<step_gamma
        flags_phi = numpy.abs(nu[na, :]-phi_bkgr[:, na])<step_nu
        flags = flags_tth[:, :, na, na] * flags_phi[na, na, :, :]
        int_bkrg = numpy.zeros((points_tth, points_phi), dtype=float)
        for i_tth in range(points_tth):
            for i_phi in range(points_phi):
                flag = flags[i_tth, :, i_phi, :]
                flag_nan = numpy.isnan(intensity[flag])
                if numpy.all(flag_nan):
                    int_bkrg[i_tth, i_phi] = 0.
                else:
                    int_bkrg[i_tth, i_phi] = numpy.nanmin(intensity[flag][numpy.logical_not(flag_nan)])
        self.gamma = ttheta_bkgr
        self.nu = phi_bkgr
        self.intensity = numpy.round(int_bkrg, decimals=5)
        self.intensity_refinement = numpy.zeros(int_bkrg.shape, dtype=bool)
        self.intensity_sigma = numpy.zeros(int_bkrg.shape, dtype=float)
        self.intensity_mark = numpy.zeros(int_bkrg.shape, dtype=str)
        self.form_gamma_nu_intensity()
        return

    def get_dictionary(self):
        res = {}
        res["background_gamma"] = numpy.array(self.gamma, dtype=float)*numpy.pi/180.
        res["background_nu"] = numpy.array(self.nu, dtype=float)*numpy.pi/180.
        res["background_intensity"] = numpy.array(self.intensity, dtype=float)
        res["flags_background_intensity"] = numpy.array(self.intensity_refinement, dtype=bool)
        return res
