"""Categories with FLAG_HIDDEN_FROM_ASSISTANT (the report of the analysis
_report_md) are not seen by the tools of AI assistants; every other
category, also an unknown one, is seen."""

import pytest

import cryspy
from cryspy.assistant.tools import L_ASSISTANT_TOOLS, call_assistant_tool
from cryspy.cif.base.attributes import (
    is_hidden_from_assistant,
    take_visible_items,
)
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.categories.atom_site_susceptibility import AtomSiteSusceptibility
from cryspy.cif.categories.report_md import ReportMd

F_CRYSTAL = cryspy.find_example_file("crystal_Ho2Ti2O7.rcif")
REPORT_TEXT = "conclusion of an earlier session"


def form_object():
    """Crystal Ho2Ti2O7 with a report of the analysis."""
    with open(F_CRYSTAL) as fid:
        obj = cryspy.str_to_globaln("global_test\n" + fid.read())
    obj.add_items([ReportMd(md=f"# Report\n\n{REPORT_TEXT}")])
    return obj


def form_arguments(tool, word: str) -> dict:
    """Arguments of a tool that point to the hidden category by the word."""
    return {name: word for name, d_param in tool.parameters.items()
            if name in tool.required or (name in ("pattern", "path", "name", "block")
                                         and d_param.get("type", "string") == "string")}


def test_flag_is_false_by_default():
    assert ItemN.FLAG_HIDDEN_FROM_ASSISTANT is False
    assert ReportMd.FLAG_HIDDEN_FROM_ASSISTANT is True
    assert is_hidden_from_assistant(ReportMd(md="text"))
    assert not is_hidden_from_assistant(AtomSiteSusceptibility)
    obj = form_object()
    for data in obj.items:
        if not isinstance(data, ReportMd):
            assert not is_hidden_from_assistant(data)
    assert not is_hidden_from_assistant("text")
    assert not is_hidden_from_assistant(None)


def test_unknown_category_is_seen():
    # a category CrysPy does not know is kept in a data block of no known type
    obj = cryspy.str_to_globaln("global_test\n\ndata_notes\n_my_note_text unknown_value\n")
    l_unknown = obj.items[0].items
    assert len(l_unknown) == 1
    assert type(l_unknown[0]).__dict__.get("IS_GENERIC", False)
    assert not is_hidden_from_assistant(l_unknown[0])
    assert "unknown_value" in call_assistant_tool(obj, "show_model")["text"]


@pytest.mark.parametrize("tool", [
    tool for tool in L_ASSISTANT_TOOLS
    if tool.flag_object_needed and not tool.flag_object_changed and not tool.flag_outside_object],
    ids=lambda tool: tool.name)
@pytest.mark.parametrize("word", ["report_md", "report", "md"])
def test_reading_tools_do_not_show_report(tool, word):
    obj = form_object()
    result = call_assistant_tool(obj, tool.name, form_arguments(tool, word))
    assert REPORT_TEXT not in result["text"]
    # the name may only come back in an error about the argument given
    assert "report_md" not in result["text"] or (word == "report_md" and result["flag_error"])


@pytest.mark.parametrize("name, arguments", [
    ("set_attribute", {"path": "report_md.md", "value": "new text"}),
    ("remove_item", {"path": "report_md"}),
    ("call_method", {"path": "report_md", "method": "report"}),
    ("add_item", {"category": "report", "values": {"md": "new text"}}),
])
def test_report_cannot_be_changed(name, arguments):
    obj = form_object()
    result = call_assistant_tool(obj, name, arguments)
    assert REPORT_TEXT not in result["text"]
    assert obj.report_md.md == f"# Report\n\n{REPORT_TEXT}"
    assert len([item for item in obj.items if isinstance(item, ReportMd)]) == 1


def test_show_item_of_the_report_says_where_the_results_are():
    """R&R asked show_item report_md for the results of a profile matching:
    the error says what the item is and which tools give the results."""
    result = call_assistant_tool(form_object(), "show_item", {"path": "report_md"})
    assert result["flag_error"] and REPORT_TEXT not in result["text"]
    assert "Report of the analysis of the file in Markdown (class ReportMd)" in result["text"]
    assert 'list_parameters {"refined_only": true}' in result["text"]


def test_object_keeps_report():
    # the tools read a view: the object, saved by CrysPy Editor and read by
    # R&R, keeps the report
    obj = form_object()
    call_assistant_tool(obj, "show_model")
    call_assistant_tool(obj, "summarize_object")
    assert REPORT_TEXT in obj.to_cif()
    assert len(take_visible_items(obj)) == len(obj.items) - 1


def test_any_category_can_be_hidden(monkeypatch):
    # its rows (paths with a label, attributes, CIF tags) disappear; the
    # name itself may come back in an error about the argument given
    l_marker = ("atom_site_susceptibility[", "atom_site_susceptibility.chi",
                "_atom_site_susceptibility_chi", "atom_site_susceptibility:")
    l_call = [("show_model", {}), ("summarize_object", {}),
              ("list_attributes", {"pattern": "chi_11"}),
              ("show_item", {"path": "atom_site_susceptibility"}),
              ("describe_category", {"name": "atom_site_susceptibility"})]
    obj = form_object()
    for name, arguments in l_call:
        text = call_assistant_tool(obj, name, arguments)["text"]
        assert any(marker in text for marker in l_marker), name
    monkeypatch.setattr(AtomSiteSusceptibility, "FLAG_HIDDEN_FROM_ASSISTANT", True)
    for name, arguments in l_call:
        text = call_assistant_tool(obj, name, arguments)["text"]
        assert not any(marker in text for marker in l_marker), (name, text)
