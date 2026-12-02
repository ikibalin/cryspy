"""The report of the analysis in Markdown (_report_md, class ReportMd): the
text survives load - change - save - load of the rcif file unchanged."""
import cryspy
from cryspy.A_functions_base.function_1_strings import (
    form_prefixed_text_lines,
    take_prefixed_text,
)

RCIF = """global_

data_si
_cell_length_a 5.43
_cell_length_b 5.43
_cell_length_c 5.43
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_IT_coordinate_system_code 1
_space_group_name_H-M_alt "F d -3 m"
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_adp_type
_atom_site_B_iso_or_equiv
_atom_site_occupancy
Si Si 0 0 0 Biso 0.5 1.0
"""

# Markdown with every line a CIF reader could take for something else: a
# heading ('#' is a comment), ';' (end of a text field), 'data_', 'loop_',
# a tag, blank lines and indentation (pycifstar strips the lines)
REPORT = """# Analysis report

## R@R 1

- chi_sq/n = 2.3 before, 1.1 after
;a line that starts with a semicolon
data_not_a_block
loop_
_not_a_tag 1
    indented line # not a comment


| parameter | value |
|---|---|
| cell.length_a | 5.4310(2) |

![chi_sq](data:image/png;base64,iVBORw0KGgo=)"""


def take_report(obj):
    return obj["report_md"]


def test_prefixed_text_lines_give_the_text_back():
    l_line = form_prefixed_text_lines(REPORT)
    assert l_line[0] == ";> \\" and l_line[-1] == ";"
    # no line of the field starts a CIF token
    assert all(line.startswith(">") for line in l_line[1:-1])
    # what a reader that strips the lines gives (the value after the first ';')
    value = "\n".join(line.strip() for line in l_line[:-1])[1:]
    assert take_prefixed_text(value) == REPORT


def test_blank_lines_at_the_ends_are_kept():
    for text in ("text\n", "\ntext\n\n", "", "\n"):
        item = cryspy.ReportMd.from_cif(cryspy.ReportMd(md=text).to_cif())
        assert item.md == text


def test_text_without_the_prefix_is_kept_as_it_is():
    assert take_prefixed_text("plain text\nwritten by hand") == "plain text\nwritten by hand"


def test_report_round_trip_through_a_file(tmp_path):
    obj = cryspy.str_to_globaln(RCIF)
    assert take_report(obj) is None  # an old file has no report
    obj.add_items([cryspy.ReportMd(md=REPORT)])
    f_name = tmp_path / "with_report.rcif"
    f_name.write_text(obj.to_cif())

    obj_2 = cryspy.load_file(str(f_name))
    assert take_report(obj_2).md == REPORT
    assert obj_2["crystal_si"].cell.length_a == 5.43  # the rest of the file is read as before

    # change, save and load again
    text_added = "\n\n## R@R 2\n\nThe refinement of the cell is stable."
    take_report(obj_2).md += text_added
    f_name.write_text(obj_2.to_cif())
    obj_3 = cryspy.load_file(str(f_name))
    assert take_report(obj_3).md == REPORT + text_added


def test_report_is_reached_by_its_name():
    obj = cryspy.str_to_globaln(RCIF)
    obj.add_items([cryspy.ReportMd(md=REPORT)])
    # 'report' is the method report() of the object; the item is 'report_md'
    assert obj.is_attribute("report_md") and obj.report_md.md == REPORT
    assert callable(obj.report)


def test_file_without_report_is_written_without_it():
    obj = cryspy.str_to_globaln(RCIF)
    assert "_report_md" not in obj.to_cif()


def test_report_written_by_hand_without_prefix_is_read():
    obj = cryspy.str_to_globaln(RCIF.replace(
        "global_\n", "global_\n\n_report_md\n;\nFirst words of the report.\n;\n"))
    assert take_report(obj).md.strip() == "First words of the report."


def test_item_text_of_the_rcif_tab_gives_the_same_report():
    item = cryspy.ReportMd(md=REPORT)
    item_2 = cryspy.ReportMd.from_cif(item.to_cif())
    assert item_2.md == REPORT


def test_view_shows_the_markdown_as_html():
    s_html = cryspy.ReportMd(md=REPORT).report_html()
    assert "<h3>Analysis report</h3>" in s_html
    assert "<img alt='chi_sq' src='data:image/png;base64,iVBORw0KGgo='>" in s_html
    assert "<table" in s_html
    assert cryspy.ReportMd(md="").report_html() == ""
