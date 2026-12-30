"""Text of the object for AI assistants (show_model, show_item of a data
block): the long loops of a data block show their first rows, so that the
categories after them are seen (cryspy/assistant/tools_model.py)."""
import cryspy
from cryspy import call_assistant_tool
from cryspy.assistant.tools_model import N_ROWS_OF_LONG_LOOP

CRYSTAL = """global_
data_nacl
_cell_length_a 5.6402
_cell_length_b 5.6402
_cell_length_c 5.6402
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt "F m -3 m"
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_adp_type
_atom_site_B_iso_or_equiv
_atom_site_occupancy
Na Na 0 0 0 Biso 0.8 1
Cl Cl 0.5 0.5 0.5 Biso 0.7 1
"""


def form_powder():
    """NaCl with a calculated neutron powder pattern of 2201 points: the
    reflections pd_peak_nacl come after the points in the rcif text."""
    obj = cryspy.str_to_globaln(CRYSTAL)
    cryspy.simulation_unpolarized_neutron_powder_diffraction(obj, wavelength=2.4, ttheta_min=10., ttheta_max=120.)
    cryspy.rhochi_no_refinement(obj)
    return obj


def count_rows(text: str, last_header: str) -> int:
    """Rows of the loop of the rcif text whose last column is last_header."""
    l_line = text.split("\n")
    index = l_line.index(last_header)
    n_row = 0
    for line in l_line[index + 1:]:
        if line.strip() == "" or line.startswith(("_", "loop_", "[")):
            break
        n_row += 1
    return n_row


def test_show_model_shows_the_reflections_after_a_long_pattern():
    obj = form_powder()
    for name, arguments in (("show_model", {}), ("show_item", {"path": "pd_unpd"})):
        text = call_assistant_tool(obj, name, arguments)["text"]
        assert "_pd_peak_intensity_plus" in text, name
        assert count_rows(text, "_pd_peak_intensity_minus") == 6, name
        assert count_rows(text, "_pd_meas_intensity_sigma") == N_ROWS_OF_LONG_LOOP, name
        assert "pd_unpd.pd_meas (2201 rows)" in text.split("\n")[0], name
        assert "the rest is cut" not in text, name
    assert count_rows(obj.to_cif(), "_pd_meas_intensity_sigma") == 2201  # the object keeps its points


def test_show_item_of_a_long_loop_shows_its_rows():
    obj = form_powder()
    text = call_assistant_tool(obj, "show_item", {"path": "pd_unpd.pd_meas"})["text"]
    assert count_rows(text, "_pd_meas_intensity_sigma") > 100
    assert "first" not in text.split("\n")[0]


def test_a_wrong_path_of_a_category_gets_the_categories_of_the_block():
    """The loop of the reflections is named after the phase (pd_peak_nacl):
    the error for 'pd_unpd.pd_peak' names the categories of pd_unpd."""
    obj = form_powder()
    text = call_assistant_tool(obj, "show_item", {"path": "pd_unpd.pd_peak"})["text"]
    assert text.startswith("Error: 'pd_unpd.pd_peak' is not found.")
    assert "pd_unpd.pd_peak_nacl" in text and "pd_unpd.refln_nacl" in text
    assert "pd_unpd.pd_peak_nacl[" not in text  # categories, not their rows
