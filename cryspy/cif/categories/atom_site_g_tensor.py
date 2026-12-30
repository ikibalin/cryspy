"""g-tensor of the atom sites: AtomSiteGTensor, AtomSiteGTensorL."""
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.site_tensor import SiteTensorItem, SiteTensorLoop


class AtomSiteGTensor(SiteTensorItem, ItemN):
    """g-tensor of the magnetic ions (an effective spin 1/2, a Kramers
doublet): the moment induced by the field saturates in a strong field and
follows the Curie law in a weak one, m = 1/2 tanh(x) g (g B)/|g B| with
x = μB |g B| / (2 kB T). Used for the paramagnetic moments in a field of
rare-earth ions at low temperature; the exchange with the neighbours is
added by atom_site_exchange.

One row per atom of atom_site (the same label). The dimensionless tensor
is given in the Cartesian system x || a*, z || c: isotropic (type Giso, the
value g_11) or anisotropic (type Gani, the components allowed by the
symmetry of the site).
    """

    TENSOR_NAME = "g"
    TENSOR_CIF = "g"
    TYPE_VALUES = ("Giso", "Gani")
    D_KEYS = {"label": "atom_g_label", "index": "atom_g_index",
              "tensor": "atom_g_tensor", "flags": "flags_atom_g_tensor",
              "sc": "atom_sc_g_tensor"}
    PREFIX = "atom_site_g_tensor"
    REQUIRED_CATEGORIES = ("atom_site_scat", )


class AtomSiteGTensorL(SiteTensorLoop, LoopN):
    """g-tensor of the magnetic ions (effective spin 1/2): moments induced
by the field that saturate, one row per atom of atom_site."""

    ITEM_CLASS = AtomSiteGTensor
