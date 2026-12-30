"""Radial Slater functions of the orbitals of an atom: AtomRhoOrbitalRadialSlater,
AtomRhoOrbitalRadialSlaterL."""

import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.objects import form_items_by_dictionary

ORBITALS = ("1s", "2s", "3s", "4s", "5s", "6s", "2p", "3p", "4p", "5p", "6p",
            "3d", "4d", "5d", "6d", "4f", "5f", "6f")


class AtomRhoOrbitalRadialSlater(ItemN):
    """Slater function of the radial functions of the orbitals of an atom,
    for the magnetic form factor of the atom.

    One row is one normalized Slater function
    N r^(n0 - 1) exp(-zeta0 r), N = (2 zeta0)^(n0 + 1/2) / sqrt((2 n0)!),
    with the exponent zeta0 in atomic units (Bohr⁻¹), as in the tables of
    Clementi & Roetti, At. Data Nucl. Data Tables 14, 177 (1974). The
    column coeff_<orbital> (coeff_3d, coeff_4f, ...) gives its coefficient in
    the radial function of the orbital; 0 or '.' when the function is not
    used by the orbital.

    Attributes
    ----------
        - n0, zeta0 (mandatory)
        - id, coeff_1s, ..., coeff_6f (optional)
    """

    ATTR_MANDATORY_NAMES = ("n0", "zeta0")
    ATTR_MANDATORY_TYPES = (int, float)
    ATTR_MANDATORY_CIF = ("n0", "zeta0")

    ATTR_OPTIONAL_NAMES = ("id", ) + tuple(f"coeff_{orbital:}" for orbital in ORBITALS)
    ATTR_OPTIONAL_TYPES = (str, ) + tuple(float for orbital in ORBITALS)
    ATTR_OPTIONAL_CIF = ATTR_OPTIONAL_NAMES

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

    D_CONSTRAINTS = {}
    D_DEFAULT = {}

    PREFIX = "atom_rho_orbital_radial_slater"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {"n0": 1, "zeta0": 0.}
        self.__dict__["D_MAX"] = {}
        for key, attr in kwargs.items():
            setattr(self, key, attr)


class AtomRhoOrbitalRadialSlaterL(LoopN):
    """Radial functions of the orbitals of an atom by Slater functions: the
    magnetic form factor of the atom is calculated from the radial function
    of its magnetic orbital instead of the tabulated <j0>, <j2>.

    One loop per atom, named by the label of the atom (loop_Mn1). The rows
    are all Slater functions of the atom (as in the tables of Clementi &
    Roetti), the columns coeff_<orbital> their coefficients in the
    orbitals: 0 or '.' for a function that the orbital does not use. The
    magnetic orbital is the open shell of the ion (3d of Mn2+) or the only
    orbital of the loop.
    """

    ITEM_CLASS = AtomRhoOrbitalRadialSlater
    # several functions per atom: the rows are keyed by their id
    ATTR_INDEX = "id"
    FLAG_GIVE_MISSING_IDS = True

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def take_orbitals(self) -> list:
        """Orbitals of the loop: those with a nonzero coefficient."""
        return [orbital for orbital in ORBITALS
                if numpy.any(self.take_coefficients(orbital) != 0.)]

    def take_coefficients(self, orbital: str) -> numpy.ndarray:
        """Coefficients of the Slater functions in the orbital (0 for '.' and
        for a missing column), shape (n_function,)."""
        name = f"coeff_{orbital:}"
        l_value = [getattr(item, name) if item.is_attribute(name) else None for item in self.items]
        return numpy.array([0. if value is None else float(value) for value in l_value], dtype=float)

    def get_radial_slater(self, orbital: str) -> numpy.ndarray:
        """Principal numbers n0, exponents zeta0 (Bohr⁻¹) and coefficients of
        the Slater functions of the orbital, shape (3, n_function)."""
        coeff = self.take_coefficients(orbital)
        flag = coeff != 0.
        return numpy.stack([
            numpy.array(self.n0, dtype=float)[flag],
            numpy.array(self.zeta0, dtype=float)[flag],
            coeff[flag]], axis=0)
