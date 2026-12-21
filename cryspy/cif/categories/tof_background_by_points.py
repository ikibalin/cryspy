
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.background_points import BackgroundPointsLoop
from cryspy.cif.categories.tof_meas import TOFMeasL

na = numpy.newaxis


class TOFBackgroundPoint(ItemN):
    """Background point in powder 1d experiment.
    """
    ATTR_MANDATORY_NAMES = ("time", "intensity")
    ATTR_MANDATORY_TYPES = (float, float)
    ATTR_MANDATORY_CIF = ("time", "intensity")

    ATTR_OPTIONAL_NAMES = ("id", )
    ATTR_OPTIONAL_TYPES = (str, )
    ATTR_OPTIONAL_CIF = ("id", )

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

    PREFIX = "tof_backgroundpoint"

    def __init__(self, **kwargs) -> None:
        super().__init__()

        # defined for any integer and float parameters
        D_MIN = {"time": 0}

        # defined for ani integer and float parameters
        D_MAX = {}

        self.__dict__["D_MIN"] = D_MIN
        self.__dict__["D_MAX"] = D_MAX
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)


class TOFBackgroundPointL(BackgroundPointsLoop, LoopN):
    """Background points in powder 1d experiment.
    """
    ITEM_CLASS = TOFBackgroundPoint
    # the key of the points is their id (two points may have the same
    # position while it is being refined or typed); the position is time
    ATTR_INDEX = "id"
    FLAG_GIVE_MISSING_IDS = True
    ATTR_POSITION = "time"

    def define_points(self, tof_meas: TOFMeasL, step_time: float = 200.) -> None:
        """Define the background points from a measured time-of-flight profile.

        The peaks of the measured intensity (for polarized data the sum of
        up and down) are cut off by smoothing in a window of step_time, and
        the result, shifted to fit the profile best, is the background. It
        is described by the fewest points whose linear interpolation stays
        within the sigma of the data (at least 2 % of the range of the
        background). The old points are replaced.

        Parameters
        ----------
        tof_meas : TOFMeasL
            The measured profile of the experiment.
        step_time : float, optional
            Width of the smoothing window in time, microseconds: wider than
            the peaks, narrower than the changes of the background.
        """
        time = numpy.array(tof_meas.time, dtype=float)
        intensity, intensity_sigma = tof_meas.take_intensity_sum()
        order = numpy.argsort(time)
        self.form_points_by_profile(time[order], numpy.asarray(intensity, dtype=float)[order],
                                    numpy.asarray(intensity_sigma, dtype=float)[order], step_time)

    def get_dictionary(self):
        res = {}
        res["background_time"] = numpy.array(self.time, dtype=float)
        res["background_intensity"] = numpy.array(self.intensity, dtype=float)
        res["flags_background_intensity"] = numpy.array(
            self.intensity_refinement, dtype=bool)
        return res
