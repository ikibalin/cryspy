"""A data block of no known type (read as a plain DataN) says why: the
closest data class, the mandatory categories it lacks and the categories
that class does not have (explain_unknown_data_block); the AI assistant
sees it in summarize_object and after a failed tool."""
import cryspy
from cryspy.B_parent_classes.attributes import explain_unknown_data_block
from cryspy.procedure_assistant.tools import call_assistant_tool

MEASURED_ALONE = """global_

data_pnpd
loop_
_pd_meas_2theta
_pd_meas_intensity_plus
_pd_meas_intensity_plus_sigma
_pd_meas_intensity_minus
_pd_meas_intensity_minus_sigma
10.0 100.0 10.0 90.0 9.5
10.2 120.0 11.0 95.0 9.7
10.4 105.0 10.2 92.0 9.6
"""

CELL_AND_MEASURED = """global_

data_mixed
_cell_length_a 5.0
_cell_length_b 5.0
_cell_length_c 5.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_pd_meas_2theta
_pd_meas_intensity
_pd_meas_intensity_sigma
10.0 100.0 10.0
10.2 120.0 11.0
"""


def test_measured_pattern_alone_lacks_the_categories_of_pd():
    data = cryspy.str_to_globaln(MEASURED_ALONE).items[0]
    assert type(data).__name__ == "DataN"
    assert explain_unknown_data_block(data, cryspy.L_DATA_CLASS) == \
        "as Pd it lacks setup, pd_instr_resolution, phase, pd_background"


def test_categories_of_two_classes():
    data = cryspy.str_to_globaln(CELL_AND_MEASURED).items[0]
    text = explain_unknown_data_block(data, cryspy.L_DATA_CLASS)
    # the closest class lacks the fewest categories among those with one foreign category
    assert text.startswith("as Crystal it lacks ") and text.endswith("Crystal has no category pd_meas")


def test_known_and_unrelated_blocks_say_nothing():
    obj = cryspy.str_to_globaln("global_\n\ndata_notes\n_my_note_text unknown_value\n")
    assert explain_unknown_data_block(obj.items[0], cryspy.L_DATA_CLASS) == ""
    pd = cryspy.Pd(data_name="pnpd")
    assert explain_unknown_data_block(pd, cryspy.L_DATA_CLASS) == ""


def test_assistant_sees_why_a_block_is_unknown():
    obj = cryspy.str_to_globaln(MEASURED_ALONE)
    text = call_assistant_tool(obj, "summarize_object")["text"]
    assert "not a known type of data block" in text and "as Pd it lacks setup" in text
    # a failed tool says it too: the procedures of a type do not see the block
    result = call_assistant_tool(obj, "show_item", {"path": "pd_pnpd"})
    assert result["flag_error"]
    assert "'data_pnpd': as Pd it lacks setup" in result["text"]
    # a tool that works does not repeat it
    result = call_assistant_tool(obj, "show_model")
    assert not result["flag_error"] and "no known type" not in result["text"]
