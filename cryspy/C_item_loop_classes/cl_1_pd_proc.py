from typing import NoReturn

import numpy
import scipy
import scipy.optimize

from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal
from cryspy.B_parent_classes.cl_1_item import ItemN
from cryspy.B_parent_classes.cl_2_loop import LoopN
from cryspy.C_item_loop_classes.processed_intensity import ProcessedIntensityLoop

from .cl_1_pd_background import PdBackgroundL


class PdProc(ItemN):
    """Calculated one point for diffraction pattern.

    This section contains the diffraction data set after processing
    and application of correction terms. If the data set is
    reprocessed, this section may be replaced (with the addition of
    a new _pd_block_id entry).
    """
    ATTR_MANDATORY_NAMES = ("ttheta", )
    ATTR_MANDATORY_TYPES = (float, )
    ATTR_MANDATORY_CIF = ("2theta", )

    ATTR_OPTIONAL_NAMES = (
        "ttheta_corrected", "d_spacing", "intensity_plus_net",
        "intensity_minus_net", "intensity_plus_total", "intensity_minus_total",
        "intensity_bkg_calc", "intensity_net", "intensity_total",
        "intensity_diff_total", "intensity_plus", "intensity_plus_sigma",
        "intensity_minus", "intensity_minus_sigma", "intensity",
        "intensity_sigma", "excluded")
    ATTR_OPTIONAL_TYPES = (float, float, float, float, float, float, float,
                           float, float, float, float, float, float, float,
                           float, float, bool)
    ATTR_OPTIONAL_CIF = (
        "2theta_corrected", "d_spacing", "intensity_plus_net",
        "intensity_minus_net", "intensity_plus_total", "intensity_minus_total",
        "intensity_bkg_calc", "intensity_net", "intensity_total",
        "intensity_diff_total", "intensity_plus", "intensity_plus_sigma",
        "intensity_minus", "intensity_minus_sigma", "intensity",
        "intensity_sigma", "excluded")

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    # parameters considered are refined parameters
    ATTR_REF = ()
    ATTR_SIGMA = tuple([f"{_h:}_sigma" for _h in ATTR_REF])
    ATTR_CONSTR_FLAG = tuple([f"{_h:}_constraint" for _h in ATTR_REF])
    ATTR_REF_FLAG = tuple([f"{_h:}_refinement" for _h in ATTR_REF])
    ATTR_CONSTR_MARK = tuple([f"{_h:}_mark" for _h in ATTR_REF])

    # formats if cif format
    D_FORMATS = {"ttheta": "{:.2f}",
        "ttheta_corrected": "{:.2f}", "d_spacing": "{:.5f}",
        "intensity_plus_net": "{:.2f}", "intensity_minus_net": "{:.2f}",
        "intensity_plus_total": "{:.2f}", "intensity_minus_total": "{:.2f}",
        "intensity_bkg_calc": "{:.2f}", "intensity_net": "{:.2f}",
        "intensity_total": "{:.2f}", "intensity_diff_total": "{:.2f}",
        "intensity_minus": "{:.2f}", "intensity_minus_sigma": "{:.2f}",
        "intensity": "{:.2f}", "intensity_sigma": "{:.2f}"}

    # constraints on the parameters
    D_CONSTRAINTS = {}

    # default values for the parameters
    D_DEFAULT = {"excluded": False}
    for key in ATTR_SIGMA:
        D_DEFAULT[key] = 0.
    for key in (ATTR_CONSTR_FLAG + ATTR_REF_FLAG):
        D_DEFAULT[key] = False
    for key in ATTR_CONSTR_MARK:
        D_DEFAULT[key] = ""

    PREFIX = "pd_proc"

    def __init__(self, **kwargs) -> NoReturn:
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


class PdProcL(ProcessedIntensityLoop, LoopN):
    """Calculated diffraction pattern.

    This section contains the diffraction data set after processing
    and application of correction terms. If the data set is
    reprocessed, this section may be replaced (with the addition of
    a new _pd_block_id entry).

    """
    ITEM_CLASS = PdProc
    ATTR_INDEX = "ttheta"
    AXIS_LABEL = r"$2\theta$ (degrees)"

    def estimate_background(self,
            pd_background: PdBackgroundL, offset_ttheta: float = 0):
        ttheta = numpy.array(self.ttheta, dtype=float)
        if self.is_attribute("intensity_plus"):
            signal_exp_sum = numpy.array(self.intensity_plus, dtype=float) + \
                numpy.array(self.intensity_minus, dtype=float)
            signal_exp_sum_sigma = numpy.sqrt(
                numpy.square(numpy.array(self.intensity_plus_sigma, dtype=float)) +
                numpy.square(numpy.array(self.intensity_minus_sigma, dtype=float)))
        else:
            signal_exp_sum = numpy.array(self.intensity, dtype=float)
            signal_exp_sum_sigma = numpy.array(self.intensity_sigma, dtype=float)

        signal_sum_net = numpy.array(self.intensity_plus_net, dtype=float) + \
            numpy.array(self.intensity_minus_net, dtype=float)
        included_points = numpy.logical_not(numpy.array(self.excluded, dtype=bool))

        variable_names = pd_background.get_variable_names()
        param_0 = [pd_background.get_variable_by_name(name) for name in variable_names]
        def temp_func(param):
            for name, value in zip(variable_names, param):
                pd_background.set_variable_by_name(name, value)
            model_bkgr = pd_background.interpolate_by_points(ttheta+offset_ttheta)
            chi_sq_sum = calc_chi_sq_by_signal(
                signal_exp_sum, signal_exp_sum_sigma, signal_sum_net + model_bkgr,
                included_points=included_points, flag_skip_nan=True)[0]
            return chi_sq_sum

        res = scipy.optimize.minimize(temp_func, param_0, method="Nelder-Mead")

        self.numpy_intensity_bkg_calc = pd_background.interpolate_by_points(ttheta+offset_ttheta)
        self.numpy_to_items()
        return res
