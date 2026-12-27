"""Text of the tool calculate of the AI assistant: what it says after a
calculation (no refinement to undo)."""
import os

import cryspy

F_PBSO4 = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
    "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif")


def test_calculation_with_a_warning_offers_no_undo():
    """A calculation is no refinement: its warnings (here an occupancy
    above 1 marked for refinement) come without 'undo_refinement returns ...' and
    without the hint of refine_one_by_one."""
    obj = cryspy.load_file(F_PBSO4)
    path = "crystal_pbso4.atom_site[Pb].occupancy"
    assert not cryspy.call_assistant_tool(obj, "set_parameter", {"path": path, "value": 1.5})["flag_error"]
    assert not cryspy.call_assistant_tool(obj, "refine_parameters", {"pattern": path})["flag_error"]
    text = cryspy.call_assistant_tool(obj, "calculate")["text"]
    assert "Occupancies outside" in text
    assert "undo_refinement" not in text
    assert "refine_one_by_one" not in text
