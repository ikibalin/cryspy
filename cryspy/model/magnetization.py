"""Magnetization of a single crystal or a powder in a magnetic field: Magnetization."""
import numpy

from cryspy.cif.base.datan import DataN
from cryspy.cif.categories.chi2 import Chi2
from cryspy.cif.categories.magnetization_meas import MagnetizationMeasL
from cryspy.cif.categories.magnetization_powder import MagnetizationPowder
from cryspy.cif.categories.phase import PhaseL
from cryspy.cif.categories.refine_ls import RefineLs
from cryspy.cif.categories.setup import Setup
from cryspy.exceptions import CrysPyError


class Magnetization(DataN):
    """Magnetization of a single crystal measured in magnetic fields of
    given sizes and directions (curves M(H), rotations M(theta, phi)), or
    of a powder (magnetization_powder) in fields of given sizes; every
    point may have its own temperature: curves M(T) and maps M(H, T).

    The magnetization along the field (emu/g) is calculated from the
    moments of the atoms induced by the field: susceptibility
    (atom_site_susceptibility), g-tensor of an effective spin 1/2 with the
    exchange (atom_site_g_tensor, atom_site_exchange) or a table of moments
    (atom_site_moment_table) of the crystals of the phases, summed with the
    scales of the phases.

    Attributes
    ----------
        - phase, magnetization_meas (mandatory)
        - setup (temperature of the points without their own),
          magnetization_powder (the sample is a powder), chi2, refine_ls
          (optional)
    """

    CLASSES_MANDATORY = (PhaseL, MagnetizationMeasL)
    CLASSES_OPTIONAL = (Setup, MagnetizationPowder, Chi2, RefineLs)
    CLASSES = CLASSES_MANDATORY + CLASSES_OPTIONAL

    PREFIX = "magnetization"

    D_DEFAULT: dict = {}

    def __init__(self, data_name=None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = []
        self.__dict__["data_name"] = data_name
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def get_dictionary(self) -> dict:
        """Dictionary of the block; the directions of the field are needed
        for a single crystal."""
        if not self.is_attribute("magnetization_powder") and self.is_attribute("magnetization_meas"):
            l_id = [str(item.id) for item in self.magnetization_meas.items
                    if not (item.is_attribute("field_theta") and item.is_attribute("field_phi"))]
            if len(l_id) > 0:
                raise CrysPyError(
                    f"The magnetization {self.data_name:} of a single crystal needs the direction of the "
                    f"field (field_theta, field_phi) of the points {', '.join(l_id[:5]):}; for a powder "
                    "add magnetization_powder.")
        return super().get_dictionary()

    def apply_constraints(self):
        """No constraints."""
        pass

    def plots(self):
        """Measured and calculated magnetization along the field."""
        if self.is_attribute("magnetization_meas"):
            return self.magnetization_meas.plots()
        return []

    def take_values_not_by_paths(self, ddict_diffrn, l_parameter_name: list | None = None,
                                 l_sigma: list | None = None):
        """Write the calculated magnetization along the field
        (m_parallel_calc) into the measured points."""
        if "m_parallel_calc" in ddict_diffrn and self.is_attribute("magnetization_meas"):
            for item, value in zip(self.magnetization_meas.items, ddict_diffrn["m_parallel_calc"]):
                item.m_parallel_calc = float(numpy.round(value, decimals=5))
