"""Magnetization of a powder averaged over the orientations of the grains: MagnetizationPowder."""
import numpy

from cryspy.cif.base.itemn import ItemN


class MagnetizationPowder(ItemN):
    """Powder magnetization: the magnetization along the field of a powder,
averaged over the orientations of its grains.

The magnetization along the field of every point is the average of the one
of a single crystal over the directions of the field: n_theta polar angles
(Gauss-Legendre in cos theta) times 2 n_theta + 1 azimuths on the hemisphere
(the magnetization along the field does not change when the field changes
sign). The directions field_theta, field_phi of the points are not needed.
The default n_theta = 6 (78 directions) averages the susceptibility
exactly; the g-tensor and the crystal field in high fields at low
temperatures may need more.
    """

    ATTR_MANDATORY_NAMES = ("n_theta", )
    ATTR_MANDATORY_TYPES = (int, )
    ATTR_MANDATORY_CIF = ("n_theta", )

    ATTR_OPTIONAL_NAMES = ()
    ATTR_OPTIONAL_TYPES = ()
    ATTR_OPTIONAL_CIF = ()

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    ATTR_REF = ()
    ATTR_SIGMA = ()
    ATTR_CONSTR_FLAG = ()
    ATTR_REF_FLAG = ()
    ATTR_CONSTR_MARK = ()

    D_CONSTRAINTS: dict = {}
    D_DEFAULT = {"n_theta": 6}

    PREFIX = "magnetization_powder"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {"n_theta": 1}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def get_dictionary(self) -> dict:
        """Number of the polar angles of the averaging."""
        return {"magnetization_powder_n_theta": numpy.array([self.n_theta], dtype=int)}
