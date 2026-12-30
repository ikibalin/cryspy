"""Errors of define_powder_experiment say what the object has: no
measured pattern at all, or powder experiments defined already."""
import os

import pytest

import cryspy
from cryspy.refinement.powder_indexing import define_powder_experiment

F_PBSO4 = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
    "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif")

RCIF_CRYSTAL = """global_
data_fe
_cell_length_a 5.0
_cell_length_b 5.0
_cell_length_c 5.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt "P m -3 m"
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
  Fe  Fe3+  0.0  0.0  0.0  1.0
"""


def test_object_without_measured_pattern_is_told_to_simulate():
    obj = cryspy.str_to_globaln(RCIF_CRYSTAL)
    with pytest.raises(cryspy.CrysPyError) as error:
        define_powder_experiment(obj, 2.4)
    assert "defined already" not in str(error.value)
    assert "no measured powder pattern" in str(error.value)
    assert "simulation_unpolarized_neutron_powder_diffraction" in str(error.value)


def test_defined_experiment_is_named():
    obj = cryspy.load_file(F_PBSO4)
    with pytest.raises(cryspy.CrysPyError, match="defined already: pd_pd"):
        define_powder_experiment(obj, 1.9)


def test_object_without_measured_pattern_is_told_before_the_wavelength_is_asked():
    """The assistant ran it without a wavelength on a crystal alone: the
    user was asked for the wavelength of a pattern the object does not have."""
    obj = cryspy.str_to_globaln(RCIF_CRYSTAL)
    result = cryspy.call_assistant_tool(obj, "run_procedure", {"name": "define_powder_experiment"})
    assert not result.get("missing")
    assert "no measured powder pattern" in result["text"]
