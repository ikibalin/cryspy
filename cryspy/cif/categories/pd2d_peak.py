"""Reflections of a phase in a 2D powder pattern: Pd2dPeak, Pd2dPeakL."""

from cryspy.cif.base.hkl_cell import calc_d_sthovl_for_hkl
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.objects import form_items_by_dictionary


class Pd2dPeak(ItemN):
    """Reflection of a phase in a 2D powder pattern (pd2d_peak).

    Written by the calculation of a 2D powder pattern, one loop per
    phase, like pd_peak of 1D powders and tof_peak. In a 2D pattern the
    intensity of a reflection depends on the angle alpha between the
    scattering vector and the magnetic field, so the loop gives the
    integrated intensities for the two polarizations of the beam at
    alpha = 90 degrees (Q perpendicular to the field) and at alpha = 0
    (Q parallel to the field). The intensities are those of one
    reflection: without the multiplicity, the scale, the Lorentz factor
    and the texture.

    Attributes
    ----------
        - index_h, index_k, index_l (mandatory)
        - index_mult, ttheta, gamma, nu: multiplicity, 2theta of the
          reflection and gamma, nu of its maximum with a texture (degrees)
        - f_nucl_sq: squared nuclear structure factor
        - intensity_plus_perp, intensity_minus_perp: intensities at
          Q perpendicular to the field
        - intensity_plus_par, intensity_minus_par: intensities at Q
          parallel to the field
        - sintlambda, d_spacing
        - intensity_plus, intensity_minus: integrated intensities up and
          down of the profile matching (the same at all the azimuths)
    """

    ATTR_MANDATORY_NAMES = ("index_h", "index_k", "index_l")
    ATTR_MANDATORY_TYPES = (int, int, int)
    ATTR_MANDATORY_CIF = ("index_h", "index_k", "index_l")

    ATTR_OPTIONAL_NAMES = ("index_mult", "ttheta", "gamma", "nu", "f_nucl_sq",
                           "intensity_plus_perp", "intensity_minus_perp",
                           "intensity_plus_par", "intensity_minus_par",
                           "sintlambda", "d_spacing", "intensity_plus", "intensity_minus")
    ATTR_OPTIONAL_TYPES = (int, float, float, float, float, float, float, float, float,
                           float, float, float, float)
    ATTR_OPTIONAL_CIF = ("index_mult", "2theta", "gamma", "nu", "f_nucl_sq",
                         "intensity_plus_perp", "intensity_minus_perp",
                         "intensity_plus_par", "intensity_minus_par",
                         "sint/lambda", "d_spacing", "intensity_plus", "intensity_minus")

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
    D_FORMATS = {"ttheta": "{:.3f}", "gamma": "{:.3f}", "nu": "{:.3f}", "f_nucl_sq": "{:.5f}",
                 "intensity_plus_perp": "{:.5f}", "intensity_minus_perp": "{:.5f}",
                 "intensity_plus_par": "{:.5f}", "intensity_minus_par": "{:.5f}",
                 "intensity_plus": "{:.5f}", "intensity_minus": "{:.5f}",
                 "sintlambda": "{:.5f}", "d_spacing": "{:.5f}"}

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

    PREFIX = "pd2d_peak"

    def __init__(self, **kwargs) -> None:
        super().__init__()

        # defined for any integer and float parameters
        D_MIN = {"ttheta": 0., "sintlambda": 0., "d_spacing": 0.}

        # defined for ani integer and float parameters
        D_MAX = {}

        self.__dict__["D_MIN"] = D_MIN
        self.__dict__["D_MAX"] = D_MAX
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)
    def calc_d_sthovl(self, cell:ItemN):
        """Calculate d and sin(theta)/lambda for the reflection.
        """
        calc_d_sthovl_for_hkl(cell, self)


class Pd2dPeakL(LoopN):
    """Reflections of a phase in a 2D powder pattern and their intensities
    at Q perpendicular and parallel to the magnetic field (loop pd2d_peak,
    one per phase, named by the phase)."""

    ITEM_CLASS = Pd2dPeak
    ATTR_INDEX = None

    def __init__(self, loop_name: str = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name
    def calc_d_sthovl(self, cell:ItemN):
        """Calculate d and sin(theta)/lambda for the reflections in the loop.
        """
        calc_d_sthovl_for_hkl(cell, self)
