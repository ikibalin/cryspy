"""Data blocks of a CrysPy object taken by the procedures of the refinement
(texture, magnetic broadening, stacking faults)."""
from cryspy.cif.base.globaln import GlobalN
from cryspy.model.crystal import Crystal
from cryspy.model.pd import Pd


def take_crystal_by_label(rcif_object: GlobalN, phase_label: str = ""):
    """Crystal with the data name phase_label (case is ignored), the first
    crystal for "", None when there is none."""
    l_crystal = [item for item in rcif_object.items if isinstance(item, Crystal)]
    if phase_label.strip() == "":
        return l_crystal[0] if l_crystal else None
    for item in l_crystal:
        if item.data_name.lower() == phase_label.strip().lower():
            return item
    return None


def take_powder_1d_experiments(rcif_object: GlobalN, experiment: str = "") -> list:
    """Powder experiments at constant wavelength (pd), or the one with the
    data name experiment (case is ignored)."""
    name = experiment.strip().lower()
    return [item for item in rcif_object.items if isinstance(item, Pd)
            and (name == "" or item.data_name.lower() == name)]
