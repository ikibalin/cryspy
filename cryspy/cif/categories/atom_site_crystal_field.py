"""Spin Hamiltonian of a magnetic atom: crystal field by Stevens parameters.

The moment induced by the field is the thermal average over the multiplet
of the ion split by the crystal field (Stevens parameters B_n^m, meV) and
by the Zeeman term (numerics/magnetism/crystal_field.py). J and g of the
ion are taken from the tables of magnetic ions (cryspy/knowledge): the
ground term of a rare-earth ion, the spin of a 3d ion.
"""
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.magnetism.crystal_field import STEVENS_INDICES, take_stevens_name
from cryspy.numerics.objects import form_items_by_dictionary

STEVENS_NAMES = tuple(take_stevens_name(n, m) for n, m in STEVENS_INDICES)


class AtomSiteCrystalField(ItemN):
    """Crystal field of a magnetic atom by the Stevens parameters of its
spin Hamiltonian: the moment induced by the magnetic field at the
temperature of the experiment, with the excited levels of the crystal
field.

The parameters B_n^m (meV) of the Stevens operators O_n^m (b_2_0, b_2_m2
for m = -2, ..., b_6_6) are given in the local axes of the atom
(atom_local_axes) or, without them, in the Cartesian system x || a*,
z || c; the ones not given are zero. Give only the parameters allowed by
the symmetry of the site. The convention is that of PyCrystalField. The
ion (Ho3+, Ni2+) gives J and g: the ground term of a rare-earth ion, the
spin of a 3d ion."""

    ATTR_MANDATORY_NAMES = ("label", "ion")
    ATTR_MANDATORY_TYPES = (str, str)
    ATTR_MANDATORY_CIF = ("label", "ion")

    ATTR_OPTIONAL_NAMES = STEVENS_NAMES
    ATTR_OPTIONAL_TYPES = (float, ) * len(STEVENS_NAMES)
    ATTR_OPTIONAL_CIF = STEVENS_NAMES

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    ATTR_REF = STEVENS_NAMES
    ATTR_SIGMA = tuple([f"{_h:}_sigma" for _h in ATTR_REF])
    ATTR_CONSTR_FLAG = tuple([f"{_h:}_constraint" for _h in ATTR_REF])
    ATTR_REF_FLAG = tuple([f"{_h:}_refinement" for _h in ATTR_REF])
    ATTR_CONSTR_MARK = tuple([f"{_h:}_mark" for _h in ATTR_REF])

    # B_6^m are of the order of 1e-5 meV
    D_FORMATS = {name: "{:.4e}" for name in STEVENS_NAMES}
    D_CONSTRAINTS: dict = {}
    D_DEFAULT: dict = {}
    for key in ATTR_SIGMA:
        D_DEFAULT[key] = 0.
    for key in (ATTR_CONSTR_FLAG + ATTR_REF_FLAG):
        D_DEFAULT[key] = False
    for key in ATTR_CONSTR_MARK:
        D_DEFAULT[key] = ""

    D_REFERENCES = {"label": "atom_site.label"}
    REQUIRED_CATEGORIES = ("atom_site_scat", )
    D_PROPOSALS = {"ion": "atom_site.type_symbol"}

    PREFIX = "atom_site_crystal_field"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def take_stevens_parameters(self) -> tuple:
        """Stevens parameters (27,) in meV (zero when not given) and their
        refinement flags (27,)."""
        parameters = numpy.array([getattr(self, name) if self.is_attribute(name) else 0.
                                  for name in STEVENS_NAMES], dtype=float)
        flags = numpy.array([self.is_attribute(name) and getattr(self, f"{name:}_refinement")
                             for name in STEVENS_NAMES], dtype=bool)
        return parameters, flags


class AtomSiteCrystalFieldL(LoopN):
    """Crystal fields of the magnetic atoms by the Stevens parameters of
their spin Hamiltonians, one row per atom: the atoms whose moments in the
magnetic field are calculated from the crystal field."""

    ITEM_CLASS = AtomSiteCrystalField
    ATTR_INDEX = "label"

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def get_dictionary(self) -> dict:
        """Labels and ions of the atoms, their Stevens parameters (27,
        n_atom) in meV and the refinement flags."""
        l_parameters, l_flags = zip(*[item.take_stevens_parameters() for item in self.items])
        return {
            "atom_cef_label": numpy.array(self.label, dtype=str),
            "atom_cef_ion": numpy.array(self.ion, dtype=str),
            "atom_cef_parameters": numpy.stack(l_parameters, axis=1),
            "flags_atom_cef_parameters": numpy.stack(l_flags, axis=1),
        }
