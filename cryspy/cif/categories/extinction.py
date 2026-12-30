
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.objects import form_items_by_dictionary


class Extinction(ItemN):
    """Extinction of a single crystal or of the crystallites of a powder.

The strong reflections are weakened by extinction in single-crystal
(diffrn) and powder (pd, pd2d, tof) experiments; in a powder every
crystallite is a small crystal of the given radius.

If model is "gauss" or "lorentz", then the following parameters are considered:
    - mosaicity in minutes
    - radius in micrometers

If model is "qani", then the following parameters are considered:
    - q_hh, q_kk, q_ll, q_hk, q_hl, q_kl
    """

    ATTR_MANDATORY_NAMES = ("model", )
    ATTR_MANDATORY_TYPES = (str, )
    ATTR_MANDATORY_CIF = ("model", )

    ATTR_OPTIONAL_NAMES = ("mosaicity", "radius", "q_hh", "q_kk", "q_ll", "q_hk", "q_hl", "q_kl")
    ATTR_OPTIONAL_TYPES = (float, float, float, float, float, float, float, float)
    ATTR_OPTIONAL_CIF = ("mosaicity", "radius", "q_hh", "q_kk", "q_ll", "q_hk", "q_hl", "q_kl")

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    # parameters considered are refined parameters
    ATTR_REF = ("mosaicity", "radius", "q_hh", "q_kk", "q_ll", "q_hk", "q_hl", "q_kl")
    ATTR_SIGMA = tuple([f"{_h:}_sigma" for _h in ATTR_REF])
    ATTR_CONSTR_FLAG = tuple([f"{_h:}_constraint" for _h in ATTR_REF])
    ATTR_REF_FLAG = tuple([f"{_h:}_refinement" for _h in ATTR_REF])
    ATTR_CONSTR_MARK = tuple([f"{_h:}_mark" for _h in ATTR_REF])

    # constraints on the parameters
    D_CONSTRAINTS = {"model": ["gauss", "lorentz", "qani"]}

    # default values for the parameters
    D_DEFAULT = {}
    for key in ATTR_SIGMA:
        D_DEFAULT[key] = 0.
    for key in (ATTR_CONSTR_FLAG + ATTR_REF_FLAG):
        D_DEFAULT[key] = False
    for key in ATTR_CONSTR_MARK:
        D_DEFAULT[key] = ""

    PREFIX = "extinction"

    def __init__(self, **kwargs) -> None:
        super().__init__()

        # defined for any integer and float parameters
        D_MIN = {"mosaicity": 0., "radius": 0.}

        # defined for ani integer and float parameters
        D_MAX = {}

        self.__dict__["D_MIN"] = D_MIN
        self.__dict__["D_MAX"] = D_MAX
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    # def calc_extinction(self, cell, h, k, l, f_sq, wavelength:float,
    #                     flag_derivatives:bool=False):
    #     """
    #     f_sq in 10-12cm
    #     extinction for spherical model

    #     Parameters
    #     ----------
    #         DESCRIPTION.
    #         DESCRIPTION.
    #         DESCRIPTION.
    #         DESCRIPTION.
    #         DESCRIPTION.
    #         DESCRIPTION.
    #     flag_derivatives : TYPE, optional
    #         DESCRIPTION. The default is False.

    #     Returns
    #     -------
    #     TYPE
    #         DESCRIPTION.


    def get_dictionary(self):
        res = {}
        model_extinction = self.model
        res["extinction_model"] = model_extinction
        if model_extinction == "qani":
            res["extinction_q_hh"] = numpy.array([self.q_hh], dtype=float)
            res["extinction_q_kk"] = numpy.array([self.q_kk], dtype=float)
            res["extinction_q_ll"] = numpy.array([self.q_ll], dtype=float)
            res["extinction_q_hk"] = numpy.array([self.q_hk], dtype=float)
            res["extinction_q_hl"] = numpy.array([self.q_hl], dtype=float)
            res["extinction_q_kl"] = numpy.array([self.q_kl], dtype=float)
            res["flags_extinction_q_hh"] = numpy.array([self.q_hh_refinement], dtype=bool)
            res["flags_extinction_q_kk"] = numpy.array([self.q_kk_refinement], dtype=bool)
            res["flags_extinction_q_ll"] = numpy.array([self.q_ll_refinement], dtype=bool)
            res["flags_extinction_q_hk"] = numpy.array([self.q_hk_refinement], dtype=bool)
            res["flags_extinction_q_hl"] = numpy.array([self.q_hl_refinement], dtype=bool)
            res["flags_extinction_q_kl"] = numpy.array([self.q_kl_refinement], dtype=bool)
        else:
            radius = self.radius
            mosaicity = self.mosaicity
            res["extinction_radius"] = numpy.array([radius], dtype=float)
            res["extinction_mosaicity"] = numpy.array([mosaicity], dtype=float)
            res["flags_extinction_radius"] = numpy.array([self.radius_refinement], dtype=bool)
            res["flags_extinction_mosaicity"] = numpy.array([self.mosaicity_refinement], dtype=bool)
        return res

class ExtinctionL(LoopN):
    """Description of extinction in loop.

if model is "gauss" or "lorentz", then the following parameters are considered:
    - mosaicity in minutes
    - radius in micrometers

if model is "qani", then the following parameters are considered:
    - q_hh, q_kk, q_ll, q_hk, q_hl, q_kl
    """
    ITEM_CLASS = Extinction
    ATTR_INDEX = None
    def __init__(self, loop_name: str = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name
