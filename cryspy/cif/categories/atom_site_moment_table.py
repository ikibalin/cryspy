"""Moments of the atoms by a table: AtomSiteMomentTable(L), AtomSiteMomentTableScale(L)."""
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.objects import form_items_by_dictionary


class AtomSiteMomentTable(ItemN):
    """Moment of a magnetic atom in a field of a given direction: a row of a
table of moments by the direction of the field, calculated outside CrysPy
(a model of exchange-coupled ions, a calculation of the crystal field).

The atom in the field takes the moment of the row whose direction of the
field is the nearest; the size of the field is not used (a table for one
size of the field). The directions and the moments are given in the
Cartesian system x || a*, z || c of the atom of atom_site; its copies by the
symmetry turn them as axial vectors. The moments are multiplied by the
scale of the atom (atom_site_moment_table_scale).
    """

    ATTR_MANDATORY_NAMES = ("label", "field_theta", "field_phi", "moment_x", "moment_y", "moment_z")
    ATTR_MANDATORY_TYPES = (str, float, float, float, float, float)
    ATTR_MANDATORY_CIF = ("label", "field_theta", "field_phi", "moment_x", "moment_y", "moment_z")

    ATTR_OPTIONAL_NAMES = ("id", )
    ATTR_OPTIONAL_TYPES = (str, )
    ATTR_OPTIONAL_CIF = ("id", )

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

    D_FORMATS = {"field_theta": "{:.3f}", "field_phi": "{:.3f}",
                 "moment_x": "{:.5f}", "moment_y": "{:.5f}", "moment_z": "{:.5f}"}
    D_CONSTRAINTS: dict = {}
    D_DEFAULT: dict = {}

    PREFIX = "atom_site_moment_table"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        # polar angle from z || c, azimuth from x || a*, in degrees
        self.__dict__["D_MIN"] = {"field_theta": 0.}
        self.__dict__["D_MAX"] = {"field_theta": 180.}
        for key, attr in kwargs.items():
            setattr(self, key, attr)


class AtomSiteMomentTableL(LoopN):
    """Table of moments of the magnetic atoms by the direction of the field
(rows: label, field_theta, field_phi in degrees, moment_x, moment_y,
moment_z in μB, Cartesian x || a*, z || c)."""

    ITEM_CLASS = AtomSiteMomentTable
    # several rows per atom: the rows are keyed by their id
    ATTR_INDEX = "id"
    FLAG_GIVE_MISSING_IDS = True

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def get_dictionary(self) -> dict:
        """Labels of the rows, the unit vectors of the field directions (3,
        n_row) and the moments (3, n_row, μB)."""
        theta = numpy.radians(numpy.array(self.field_theta, dtype=float))
        phi = numpy.radians(numpy.array(self.field_phi, dtype=float))
        return {
            "atom_table_row_label": numpy.array(self.label, dtype=str),
            "atom_table_field_direction": numpy.stack(
                [numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)],
                axis=0),
            "atom_table_moment": numpy.array([self.moment_x, self.moment_y, self.moment_z], dtype=float),
        }


class AtomSiteMomentTableScale(ItemN):
    """Scale of the moments of an atom given by a table of moments
(atom_site_moment_table): the size of the moment when the table gives its
directions, refinable."""

    ATTR_MANDATORY_NAMES = ("label", "scale")
    ATTR_MANDATORY_TYPES = (str, float)
    ATTR_MANDATORY_CIF = ("label", "scale")

    ATTR_OPTIONAL_NAMES = ()
    ATTR_OPTIONAL_TYPES = ()
    ATTR_OPTIONAL_CIF = ()

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    ATTR_REF = ("scale", )
    ATTR_SIGMA = tuple([f"{_h:}_sigma" for _h in ATTR_REF])
    ATTR_CONSTR_FLAG = tuple([f"{_h:}_constraint" for _h in ATTR_REF])
    ATTR_REF_FLAG = tuple([f"{_h:}_refinement" for _h in ATTR_REF])
    ATTR_CONSTR_MARK = tuple([f"{_h:}_mark" for _h in ATTR_REF])

    D_FORMATS = {"scale": "{:.5f}"}
    D_CONSTRAINTS: dict = {}
    D_DEFAULT = {"scale": 1., "scale_sigma": 0., "scale_refinement": False,
                 "scale_constraint": False, "scale_mark": ""}

    D_REFERENCES = {"label": "atom_site.label"}
    REQUIRED_CATEGORIES = ("atom_site_scat", )
    D_PROPOSALS = {"scale": 1.}

    PREFIX = "atom_site_moment_table_scale"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)


class AtomSiteMomentTableScaleL(LoopN):
    """Scales of the moments of the atoms given by a table of moments
(atom_site_moment_table), one row per atom: the atoms whose moments are
taken from the table."""

    ITEM_CLASS = AtomSiteMomentTableScale
    ATTR_INDEX = "label"

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def get_dictionary(self) -> dict:
        """Labels of the atoms and their scales with the refinement flags."""
        return {
            "atom_table_label": numpy.array(self.label, dtype=str),
            "atom_table_scale": numpy.array(self.scale, dtype=float),
            "flags_atom_table_scale": numpy.array(self.scale_refinement, dtype=bool),
        }
