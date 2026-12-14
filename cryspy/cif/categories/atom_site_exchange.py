"""Exchange of the atom sites: AtomSiteExchange, AtomSiteExchangeL."""
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.site_tensor import SiteTensorItem, SiteTensorLoop


class AtomSiteExchange(SiteTensorItem, ItemN):
    """Exchange of a magnetic atom with its neighbours in the mean field: the
molecular field J <S>.S in K on the operator S of the model of the atom,
the effective spin 1/2 of the g-tensor (atom_site_g_tensor) or the
angular momentum J of the crystal field (atom_site_crystal_field).

J is the sum of the exchange tensors with the neighbours, taken with the
same averaged <S> as the atom; positive J (antiferromagnetic) lowers the
induced moment (Curie-Weiss temperature -J/4 for the g-tensor,
-J J(J+1)/3 for a free multiplet J). One row per atom with one of these
models (the same label). The tensor is given in the Cartesian system
x || a*, z || c: isotropic (type Jiso, the value J_11) or anisotropic
(type Jani, the components allowed by the symmetry of the site).
    """

    TENSOR_NAME = "j"
    TENSOR_CIF = "J"
    TYPE_VALUES = ("Jiso", "Jani")
    D_KEYS = {"label": "atom_exchange_label", "index": "atom_exchange_index",
              "tensor": "atom_exchange_tensor", "flags": "flags_atom_exchange_tensor",
              "sc": "atom_sc_exchange"}
    PREFIX = "atom_site_exchange"
    # the atom needs a g-tensor or a crystal field: one of two categories,
    # checked when the dictionary is formed (take_model_exchange_tensors)
    REQUIRED_CATEGORIES = ("atom_site_scat", )


class AtomSiteExchangeL(SiteTensorLoop, LoopN):
    """Exchange of the magnetic atoms with their neighbours in the mean
field: the molecular field J <S>.S in K on the effective spin 1/2 of the
g-tensor or the angular momentum J of the crystal field (one row per atom
of atom_site_g_tensor or atom_site_crystal_field)."""

    ITEM_CLASS = AtomSiteExchange
