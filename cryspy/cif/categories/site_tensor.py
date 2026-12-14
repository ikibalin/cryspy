"""Symmetric 3x3 tensors of the atom sites: susceptibility, exchange,
g-tensor.

A tensor is given by its six components 11, 22, 33, 12, 13, 23 in the
Cartesian system x || a*, z || c and a type: isotropic (one value, the
component 11) or anisotropic (the components allowed by the symmetry of
the site). The categories atom_site_susceptibility, atom_site_exchange and
atom_site_g_tensor take their attributes, constraints and dictionary from
SiteTensorItem and SiteTensorLoop; a new tensor of a site is a class with
the names below.
"""
import numpy

from cryspy.numerics.objects import form_items_by_dictionary

na = numpy.newaxis

TENSOR_COMPONENTS = ("11", "22", "33", "12", "13", "23")

# the constraint of an isotropic tensor: the component 11 sets 22 and 33
SC_ISOTROPIC = numpy.array([[1., 0., 0., 0., 0., 0.]] * 3 + [[0.] * 6] * 3, dtype=float)


def calc_independent_lines(m):
    """Indices of the independent components of a constraint matrix.

    ``m`` is the matrix of ``calc_constr_matrix``: an independent component
    keeps its own value (row i is the unit vector e_i).
    """
    n_comp = m.shape[0]
    unity = numpy.eye(n_comp)
    return [i for i in range(n_comp) if numpy.allclose(m[i, :], unity[i, :])]


def calc_constr_matrix(matrix):
    """Constraint matrix that sets every component from the independent ones.

    ``matrix`` is the symmetry projector P of a site (the average of the
    tensor over the site symmetry, ``calc_sc_chi``). The independent
    components L are the first linearly independent columns of P, and the
    tensor allowed by the symmetry is v = P[:, L] P[L, L]^-1 v_L. The returned
    matrix C has these columns at L and zeros elsewhere, so ``C @ v`` uses the
    independent components only and applying it twice changes nothing
    (the values, and the sigmas sqrt(C**2 @ sigma**2), are idempotent).
    """
    n_comp = matrix.shape[0]
    l_ind = []
    for i_comp in range(n_comp):
        if numpy.linalg.matrix_rank(matrix[:, l_ind + [i_comp]], tol=1e-8) > len(l_ind):
            l_ind.append(i_comp)
    res = numpy.zeros((n_comp, n_comp), dtype=float)
    if len(l_ind) > 0:
        res[:, l_ind] = matrix[:, l_ind] @ numpy.linalg.inv(matrix[numpy.ix_(l_ind, l_ind)])
    return numpy.round(res, 10)


class SiteTensorItem:
    """Mixin of an item (with ItemN) of a symmetric tensor of an atom site.

    A class gives TENSOR_NAME (the attributes "<name>_11", ...), TENSOR_CIF
    (their names in the file, "<cif>_11"), TYPE_VALUES (isotropic, then
    anisotropic type), D_KEYS (the keys of the crystal dictionary: "label",
    "index", "tensor", "flags", "sc") and PREFIX; the attributes, their
    flags, sigmas and formats are made from them.
    """

    TENSOR_NAME: str = ""
    TENSOR_CIF: str = ""
    TYPE_VALUES: tuple = ()
    D_KEYS: dict = {}

    def __init_subclass__(cls, **kwargs):
        name, name_cif = cls.TENSOR_NAME, cls.TENSOR_CIF
        attr_ref = tuple(f"{name:}_{comp:}" for comp in TENSOR_COMPONENTS)
        cls.ATTR_MANDATORY_NAMES = ("label", )
        cls.ATTR_MANDATORY_TYPES = (str, )
        cls.ATTR_MANDATORY_CIF = ("label", )
        cls.ATTR_OPTIONAL_NAMES = (f"{name:}_type", ) + attr_ref
        cls.ATTR_OPTIONAL_TYPES = (str, ) + (float, ) * 6
        cls.ATTR_OPTIONAL_CIF = (f"{name_cif:}_type", ) + tuple(
            f"{name_cif:}_{comp:}" for comp in TENSOR_COMPONENTS)
        cls.ATTR_NAMES = cls.ATTR_MANDATORY_NAMES + cls.ATTR_OPTIONAL_NAMES
        cls.ATTR_TYPES = cls.ATTR_MANDATORY_TYPES + cls.ATTR_OPTIONAL_TYPES
        cls.ATTR_CIF = cls.ATTR_MANDATORY_CIF + cls.ATTR_OPTIONAL_CIF
        cls.ATTR_INT_NAMES = ()
        cls.ATTR_INT_PROTECTED_NAMES = ()
        cls.ATTR_REF = attr_ref
        cls.ATTR_SIGMA = tuple(f"{attr:}_sigma" for attr in attr_ref)
        cls.ATTR_CONSTR_FLAG = tuple(f"{attr:}_constraint" for attr in attr_ref)
        cls.ATTR_REF_FLAG = tuple(f"{attr:}_refinement" for attr in attr_ref)
        cls.ATTR_CONSTR_MARK = tuple(f"{attr:}_mark" for attr in attr_ref)
        cls.D_FORMATS = {attr: "{:.5f}" for attr in attr_ref}
        cls.D_CONSTRAINTS = {f"{name:}_type": list(cls.TYPE_VALUES)}
        d_default = {key: 0. for key in cls.ATTR_SIGMA}
        d_default.update({key: False for key in cls.ATTR_CONSTR_FLAG + cls.ATTR_REF_FLAG})
        d_default.update({key: "" for key in cls.ATTR_CONSTR_MARK})
        cls.D_DEFAULT = d_default
        cls.D_REFERENCES = {"label": "atom_site.label"}
        super().__init_subclass__(**kwargs)

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def _set_components(self, suffix: str, values) -> None:
        for comp, value in zip(TENSOR_COMPONENTS, values):
            self.__dict__[f"{self.TENSOR_NAME:}_{comp:}{suffix:}"] = value

    def _take_components(self, suffix: str, dtype=float):
        return numpy.array([getattr(self, f"{self.TENSOR_NAME:}_{comp:}{suffix:}")
                            for comp in TENSOR_COMPONENTS], dtype=dtype)

    def is_isotropic(self) -> bool:
        """The type of the tensor is isotropic (Ciso, Jiso, Giso)."""
        attr_type = f"{self.TENSOR_NAME:}_type"
        return self.is_attribute(attr_type) and \
            getattr(self, attr_type).lower() == self.TYPE_VALUES[0].lower()

    def is_anisotropic(self) -> bool:
        """The type of the tensor is anisotropic (Cani, Jani, Gani)."""
        attr_type = f"{self.TENSOR_NAME:}_type"
        return self.is_attribute(attr_type) and \
            getattr(self, attr_type).lower() == self.TYPE_VALUES[1].lower()

    def get_flags_tensor(self):
        """Refinement flags of the six components (bool, (6,))."""
        return self._take_components("_refinement", dtype=bool)

    def apply_iso_constraint(self) -> None:
        """Isotropic tensor: the components 22 and 33 equal 11, the other
        ones are zero; only 11 is refined."""
        if not self.is_isotropic():
            return
        # only the component 11 of an isotropic tensor is given
        for suffix in ("", "_sigma"):
            self._set_components(suffix, SC_ISOTROPIC[:, 0] * getattr(self, f"{self.TENSOR_NAME:}_11{suffix:}"))
        flags = numpy.zeros(6, dtype=bool)
        flags[0] = getattr(self, f"{self.TENSOR_NAME:}_11_refinement")
        self._set_components("_refinement", flags)
        self._set_components("_constraint", numpy.arange(6) > 0)

    def apply_space_group_constraint(self, atom_site, space_group, cell) -> None:
        """Anisotropic tensor: the components allowed by the symmetry of the
        site; the others are set from them (Peterse, Palm, Acta Cryst.
        (1966), 20, 147, table 1)."""
        if not self.is_anisotropic():
            return
        item_as = atom_site.items[atom_site.label.index(self.label)]
        sc_tensor = calc_constr_matrix(item_as.calc_sc_chi(space_group, cell))
        values = sc_tensor.dot(self._take_components(""))
        sigmas = numpy.sqrt(numpy.square(sc_tensor).dot(numpy.square(self._take_components("_sigma"))))
        flags_constraint = numpy.ones(6, dtype=bool)
        flags_constraint[calc_independent_lines(sc_tensor)] = False
        sc_bool = numpy.logical_not(numpy.isclose(numpy.round(sc_tensor, decimals=5), 0.))
        # a refined component refines the independent one it follows
        flags_refinement = sc_bool.T.dot(self._take_components("_refinement", dtype=bool)) * \
            numpy.logical_not(flags_constraint)
        self._set_components("", values)
        self._set_components("_sigma", sigmas)
        self._set_components("_refinement", flags_refinement)
        self._set_components("_constraint", flags_constraint)


class SiteTensorLoop:
    """Mixin of a loop (with LoopN) of the tensors of the sites, rows keyed
    by the label of the atom."""

    ATTR_INDEX = "label"

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def apply_iso_constraint(self) -> None:
        """Isotropic constraint on the tensors of the isotropic type."""
        for item in self.items:
            item.apply_iso_constraint()

    def apply_space_group_constraint(self, atom_site, space_group, cell) -> None:
        """Symmetry constraint of the sites on the anisotropic tensors."""
        for item in self.items:
            item.apply_space_group_constraint(atom_site, space_group, cell)

    def get_flags_tensor(self):
        """Refinement flags of the tensors (bool, (6, n_row))."""
        return numpy.stack([item.get_flags_tensor() for item in self.items], axis=1)

    def take_tensors(self, suffix: str = ""):
        """Components (6, n_row) of the tensors, or of their sigmas
        (suffix "_sigma")."""
        return numpy.stack([item._take_components(suffix) for item in self.items], axis=1)

    def get_dictionary(self) -> dict:
        """Labels, tensors and refinement flags under the keys D_KEYS of
        the item class; the indices of the atoms and the constraints are
        added by the crystal (form_site_tensor_dictionary)."""
        d_keys = self.ITEM_CLASS.D_KEYS
        return {d_keys["label"]: numpy.array(self.label, dtype=str),
                d_keys["tensor"]: self.take_tensors(),
                d_keys["flags"]: self.get_flags_tensor()}

    def take_tensors_from_dictionary(self, ddict: dict) -> None:
        """Write the tensors of the crystal dictionary, with their
        constraints, back into the rows."""
        d_keys = self.ITEM_CLASS.D_KEYS
        tensors = (ddict[d_keys["sc"]] * ddict[d_keys["tensor"]][na, :, :]).sum(axis=1)
        for item, values in zip(self.items, tensors.transpose()):
            item._set_components("", values)

    def take_sigma_from_dictionary(self, ddict: dict, ind_component: int, ind_row: int, sigma: float) -> None:
        """Give the sigma of one refined component to every component it
        sets.

        The constraint of a site (D_KEYS["sc"]) is a projector: the tensor
        used in the calculation is ``column @ refined values``, so the
        refined component k enters component i with the weight
        ``column[i]`` (1/3 for chi_11 = chi_22 = chi_33 on a cubic site)
        and its sigma is ``|column[i]| * sigma``.
        """
        item = self.items[ind_row]
        column = ddict[self.ITEM_CLASS.D_KEYS["sc"]][:, ind_component, ind_row]
        for i_comp in numpy.flatnonzero(numpy.abs(column) > 1e-12):
            setattr(item, f"{item.TENSOR_NAME:}_{TENSOR_COMPONENTS[i_comp]:}_sigma",
                    float(abs(column[i_comp]) * sigma))

