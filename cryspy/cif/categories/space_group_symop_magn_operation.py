

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.space_group_symop_magn_centering import (
    SpaceGroupSymopMagnCentering,
    form_magnetic_symmetry_element,
    take_magnetic_symmetry_elements,
)
from cryspy.numerics.objects import form_items_by_dictionary


class SpaceGroupSymopMagnOperation(ItemN):
    """SpaceGroupSymopMagnOperation describes magnetic space-group symmetry operation.
Use together with space_group_symop_magn_centering to define magnetic space group in mcif format.

The symmetry operation is given in the form of xyz string. For example, "x,y,z,+1" or "-y,x-y+1/2,z,-1".
    """

    ATTR_MANDATORY_NAMES = ("xyz", )
    ATTR_MANDATORY_TYPES = (str, )
    ATTR_MANDATORY_CIF = ("xyz", )

    ATTR_OPTIONAL_NAMES = ("id", "description")
    ATTR_OPTIONAL_TYPES = (str, str)
    ATTR_OPTIONAL_CIF = ("id", "description")

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ("r", "b", "r_11", "r_12", "r_13", "r_21", "r_22",
                      "r_23", "r_31", "r_32", "r_33", "b_1", "b_2", "b_3",
                      "theta", "sym_elem")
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

    PREFIX = "space_group_symop_magn_operation"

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

    def form_object(self) -> None:
        """Form the symmetry element sym_elem (and r_ij, b_i, theta) from xyz."""
        form_magnetic_symmetry_element(self)

    def get_symop_magn_operation_by_magn_centering(
            self, space_group_symop_magn_centering:
            SpaceGroupSymopMagnCentering):
        """Get symop magn operations by symop magn centering."""
        pass


class SpaceGroupSymopMagnOperationL(LoopN):
    """SpaceGroupSymopMagnOperation describes magnetic space-group symmetry operation.
Use together with space_group_symop_magn_centering to define magnetic space group in mcif format.

The symmetry operation is given in the form of xyz string. For example, "x,y,z,+1" or "-y,x-y+1/2,z,-1".
    """

    ITEM_CLASS = SpaceGroupSymopMagnOperation
    ATTR_INDEX = "id"

    def __init__(self, loop_name: str = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def get_sym_elems(self):
        """Symmetry elements of the rows, shape (14, n_row)."""
        return take_magnetic_symmetry_elements(self)

