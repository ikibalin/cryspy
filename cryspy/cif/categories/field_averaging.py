"""Averaging over the directions of the magnetic field in a powder: FieldAveraging."""
import numpy

from cryspy.cif.base.itemn import ItemN


class FieldAveraging(ItemN):
    """How the intensities of a powder in a magnetic field are averaged over
the directions of the field around the scattering vector (1D powder, constant
wavelength and time of flight).

"analytical": the exact average of the intensities of the moments linear in
the field (susceptibility, atom_site_susceptibility); the default.
"numerical": the average of the intensities over n_directions directions of
the field evenly spaced in the plane perpendicular to the scattering
vector; needed for the moments not linear in the field (g-tensor
atom_site_g_tensor, table of moments atom_site_moment_table), taken for them
also without this category. With n_directions >= 3 it equals the analytical
average for the susceptibility.
    """

    ATTR_MANDATORY_NAMES = ("method", )
    ATTR_MANDATORY_TYPES = (str, )
    ATTR_MANDATORY_CIF = ("method", )

    ATTR_OPTIONAL_NAMES = ("n_directions", )
    ATTR_OPTIONAL_TYPES = (int, )
    ATTR_OPTIONAL_CIF = ("n_directions", )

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

    D_CONSTRAINTS = {"method": ["analytical", "numerical"]}
    D_DEFAULT = {"method": "analytical", "n_directions": 36}

    PREFIX = "field_averaging"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {"n_directions": 3}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def get_dictionary(self) -> dict:
        """Method and number of the directions of the averaging."""
        return {"field_averaging_method": numpy.array([self.method], dtype=str),
                "field_averaging_n_directions": numpy.array([self.n_directions], dtype=int)}
