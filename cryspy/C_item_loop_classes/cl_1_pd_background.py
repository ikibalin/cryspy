from typing import NoReturn

import numpy
import scipy

from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal
from cryspy.A_functions_base.powder_peaks import calc_background_point_indices
from cryspy.B_parent_classes.cl_1_item import ItemN
from cryspy.B_parent_classes.cl_2_loop import LoopN
from cryspy.C_item_loop_classes.background_points import BackgroundPointsLoop
from cryspy.C_item_loop_classes.cl_1_pd_meas import PdMeasL

na = numpy.newaxis

class PdBackground(ItemN):
    """Background point in powder 1d experiment.
    """
    ATTR_MANDATORY_NAMES = ("ttheta", "intensity")
    ATTR_MANDATORY_TYPES = (float, float)
    ATTR_MANDATORY_CIF = ("2theta", "intensity")

    ATTR_OPTIONAL_NAMES = ()
    ATTR_OPTIONAL_TYPES = ()
    ATTR_OPTIONAL_CIF = ()

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    # parameters considered are refined parameters
    ATTR_REF = ("intensity", )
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

    PREFIX = "pd_background"

    def __init__(self, **kwargs) -> NoReturn:
        super().__init__()

        # defined for any integer and float parameters
        D_MIN = {"ttheta": 0}

        # defined for ani integer and float parameters
        D_MAX = {}

        self.__dict__["D_MIN"] = D_MIN
        self.__dict__["D_MAX"] = D_MAX
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)


class PdBackgroundL(BackgroundPointsLoop, LoopN):
    """Background points in powder 1d experiment.
    """
    ITEM_CLASS = PdBackground
    ATTR_INDEX = "ttheta"

    def define_points(self, pd_meas: PdMeasL, step_ttheta: float = 10.) -> None:
        """Define the background points from a measured profile.

        The peaks of the measured intensity (for polarized data the sum of
        up and down) are cut off by smoothing in a window of step_ttheta,
        and the result, shifted to fit the profile best, is the background.
        It is described by the fewest points whose linear interpolation
        stays within the sigma of the data (at least 2 % of the range of the
        background), kept about 5 degrees apart where the background allows
        it: few points are refined steadily. The old points are replaced.

        Parameters
        ----------
        pd_meas : PdMeasL
            The measured profile of the experiment.
        step_ttheta : float, optional
            Width of the smoothing window in 2theta, degrees: wider than
            the peaks, narrower than the changes of the background.
        """
        ttheta = numpy.array(pd_meas.ttheta, dtype=float)
        if pd_meas.items[0].is_attribute("intensity_plus"):
            intensity = (
                numpy.array(pd_meas.intensity_plus, dtype=float) +
                numpy.array(pd_meas.intensity_minus, dtype=float))
            intensity_sigma = numpy.sqrt(
                numpy.square(numpy.array(pd_meas.intensity_plus_sigma, dtype=float)) +
                numpy.square(numpy.array(pd_meas.intensity_minus_sigma, dtype=float)))
        else:
            intensity = numpy.array(pd_meas.intensity, dtype=float)
            intensity_sigma = numpy.array(pd_meas.intensity_sigma, dtype=float)

        step_n = int(step_ttheta/(ttheta[1]-ttheta[0]))
        if step_n == 0:
            step_n = 1
        intensity_bkg = estimate_background(intensity, step_n=step_n)

        delta_0 = 0.
        res = scipy.optimize.minimize(
            lambda p: calc_chi_sq(intensity_bkg, intensity, intensity_sigma, p),
            delta_0)
        delta_0 = res["x"]
        intensity_bkg += delta_0

        tolerance = max(float(numpy.median(intensity_sigma)), 0.02 * float(numpy.ptp(intensity_bkg)))
        index = calc_background_point_indices(ttheta, intensity_bkg, tolerance)
        self.numpy_ttheta = ttheta[index]
        self.numpy_intensity = intensity_bkg[index]
        self.items = []
        self.numpy_to_items()
        return

    def get_dictionary(self):
        res = {}
        res["background_ttheta"] = numpy.array(self.ttheta, dtype=float)*numpy.pi/180.
        res["background_intensity"] = numpy.array(self.intensity, dtype=float)
        res["flags_background_intensity"] = numpy.array(self.intensity_refinement, dtype=bool)
        return res

def estimate_background(y_exp, step_n: int = 10):
    n_points = numpy.arange(1, step_n+1)
    y_aver = y_exp.sum()/y_exp.size
    y_min = y_exp.min()
    flag = y_exp < y_aver + 2*(y_aver-y_min)

    y_bkg_es = numpy.copy(y_exp)

    n_total = y_bkg_es.size
    for iii in range(100):
        y_bkg_new = numpy.zeros_like(y_bkg_es)
        for i_point in range(n_total):
            ind_left = i_point - n_points
            ind_right = i_point + n_points

            flag_left = ind_left < 0
            if numpy.any(flag_left):
                ind_left[flag_left] = 0
                ind_right[flag_left] = 0

            flag_right = ind_right >= n_total
            if numpy.any(flag_right):
                ind_right[flag_right] = n_total-1
                ind_left[flag_right] = n_total-1

            y_left = y_bkg_es[ind_left]
            y_right = y_bkg_es[ind_right]

            y_bkg_new[i_point] = (y_left+y_right).sum()/(2*step_n)


        if iii != 99:
            flag = y_bkg_new > y_bkg_es
            y_bkg_new[flag] = y_bkg_es[flag]
        y_bkg_es = y_bkg_new
    y_bkg = y_bkg_es
    return y_bkg


def calc_chi_sq(y_bkg, y_exp, sy_exp, delta):
    """Chi-square of the background shifted by delta; points above it by
    more than one sigma (peaks) count as one sigma."""
    return calc_chi_sq_by_signal(y_exp, sy_exp, y_bkg + delta, residual_max=1.)[0]
