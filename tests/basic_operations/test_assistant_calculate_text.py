"""Text of the tool calculate of the AI assistant: what it says after a
calculation (no refinement to undo) and without experiments."""
import os

import pytest

import cryspy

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
_atom_site_adp_type
_atom_site_B_iso_or_equiv
  Fe  Fe3+  0.0  0.0  0.0  1.0  Biso  0.3
"""


def test_calculation_with_a_warning_offers_no_undo():
    """A calculation is no refinement: its warnings (here an occupancy
    above 1 marked for refinement) come without 'undo_refinement returns ...' and
    without the hint of refine_one_by_one, and its table of the marked
    parameters is not titled 'Refined parameters'."""
    obj = cryspy.load_file(F_PBSO4)
    path = "crystal_pbso4.atom_site[Pb].occupancy"
    assert not cryspy.call_assistant_tool(obj, "set_parameter", {"path": path, "value": 1.5})["flag_error"]
    assert not cryspy.call_assistant_tool(obj, "refine_parameters", {"pattern": path})["flag_error"]
    text = cryspy.call_assistant_tool(obj, "calculate")["text"]
    assert "Occupancies outside" in text
    assert "undo_refinement" not in text
    assert "refine_one_by_one" not in text
    # the marked occupancy is listed, but not as refined
    assert "Refined parameters" not in text
    s_table = text.split("Marked for refinement, not refined by this step:\n")[1]
    assert f"{path:} = 1.5" in s_table.splitlines()


def test_calculation_without_experiments_says_so():
    """A crystal alone has nothing to compare with: calculate fails, with
    the message of a refinement that names the simulations, instead of
    'chi_sq = 0'."""
    obj = cryspy.str_to_globaln(RCIF_CRYSTAL)
    result = cryspy.call_assistant_tool(obj, "calculate")
    assert result["flag_error"]
    assert "chi_sq = 0" not in result["text"]
    assert "no experiment" in result["text"]
    assert "simulation_unpolarized_neutron_powder_diffraction" in result["text"]
    with pytest.raises(cryspy.RefinementError) as error:
        cryspy.rhochi_rietveld_refinement(obj)
    assert str(error.value) in result["text"]
