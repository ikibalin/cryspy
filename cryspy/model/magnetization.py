"""Magnetization of a single crystal in a magnetic field: Magnetization."""
import numpy

from cryspy.cif.base.datan import DataN
from cryspy.cif.categories.chi2 import Chi2
from cryspy.cif.categories.magnetization_meas import MagnetizationMeasL
from cryspy.cif.categories.phase import PhaseL
from cryspy.cif.categories.refine_ls import RefineLs
from cryspy.cif.categories.setup import Setup


class Magnetization(DataN):
    """Magnetization of a single crystal measured in magnetic fields of
    given sizes and directions: curves M(H) and rotations M(theta, phi).

    The magnetization along the field (emu/g) is calculated from the
    moments of the atoms induced by the field: susceptibility
    (atom_site_susceptibility), g-tensor of an effective spin 1/2 with the
    exchange (atom_site_g_tensor, atom_site_exchange) or a table of moments
    (atom_site_moment_table) of the crystals of the phases, summed with the
    scales of the phases.

    Attributes
    ----------
        - phase, magnetization_meas (mandatory)
        - setup (temperature of the points without their own), chi2,
          refine_ls (optional)
    """

    CLASSES_MANDATORY = (PhaseL, MagnetizationMeasL)
    CLASSES_OPTIONAL = (Setup, Chi2, RefineLs)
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
