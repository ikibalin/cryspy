"""Exchange of the atom sites: AtomSiteExchange, AtomSiteExchangeL."""
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.site_tensor import SiteTensorItem, SiteTensorLoop


class AtomSiteExchange(SiteTensorItem, ItemN):
    """Exchange of the atoms with a g-tensor with their neighbours: the
molecular (mean) field J <S> on the effective spin 1/2, in K.

J is the sum of the exchange tensors with the neighbours, taken with the
same averaged spin as the atom; positive J (antiferromagnetic) lowers the
induced moment (Curie-Weiss temperature -J/4). One row per atom of
atom_site_g_tensor (the same label). The tensor is given in the Cartesian
system x || a*, z || c: isotropic (type Jiso, the value J_11) or
anisotropic (type Jani, the components allowed by the symmetry of the site).
    """

    TENSOR_NAME = "j"
    TENSOR_CIF = "J"
    TYPE_VALUES = ("Jiso", "Jani")
    D_KEYS = {"label": "atom_exchange_label", "index": "atom_exchange_index",
              "tensor": "atom_exchange_tensor", "flags": "flags_atom_exchange_tensor",
              "sc": "atom_sc_exchange"}
    PREFIX = "atom_site_exchange"
    REQUIRED_CATEGORIES = ("atom_site_g_tensor", )


class AtomSiteExchangeL(SiteTensorLoop, LoopN):
    """Exchange of the atoms with a g-tensor with their neighbours: the
molecular (mean) field J <S> on the effective spin 1/2, in K (one row per
atom of atom_site_g_tensor)."""

    ITEM_CLASS = AtomSiteExchange
