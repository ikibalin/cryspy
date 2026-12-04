"""Data for the buttons of the chat with the assistant: options of
questions, requests proposed from the object, progress of long tools."""
import pytest

import cryspy

RCIF = """global_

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
  O   O2-   0.5  0.0  0.0  1.0  Biso  0.5
"""


@pytest.fixture
def single_crystal():
    """The crystal with simulated single crystal intensities, its scale
    changed so that a refinement has something to do."""
    cryspy_object = cryspy.str_to_globaln(RCIF)
    cryspy.simulation_single_crystal(cryspy_object)
    cryspy_object.diffrn_sc.phase.scale = 0.7
    return cryspy_object


def test_requests_for_empty_object_and_crystal():
    l_request = cryspy.suggest_assistant_requests(None)
    assert {"label": "What can you do?", "request": "What can you do?"} in l_request
    assert any(item["request"] == "@add_crystal_from_cod" for item in l_request)
    l_request = cryspy.suggest_assistant_requests(cryspy.str_to_globaln(RCIF))
    l_text = [item["request"] for item in l_request]
    assert "@run_procedure simulation_unpolarized_neutron_powder_diffraction" in l_text
    assert "@summarize_object" in l_text
    assert len(l_request) <= 5


def test_requests_for_experiments_are_recipes(single_crystal):
    l_request = cryspy.suggest_assistant_requests(single_crystal)
    assert l_request[0]["request"].startswith("@refine")
    assert "sc" in l_request[0]["label"]
    # no simulation is proposed when there are experiments
    assert not any("simulation" in item["request"] for item in l_request)


def test_refine_without_marked_parameters_asks_with_options(single_crystal):
    result = cryspy.call_assistant_tool(single_crystal, "refine")
    assert not result["flag_error"]
    [d_missing] = result["missing"]
    assert d_missing["name"] == "parameters" and "scale" in d_missing["options"]
    result = cryspy.call_assistant_tool(single_crystal, "refine", {"parameters": "scale"})
    assert not result["flag_error"], result["text"]
    assert "Marked for refinement" in result["text"]
    assert single_crystal.diffrn_sc.phase.scale == pytest.approx(1., rel=1e-3)
    assert "chi_sq_per_n" in result["metrics"]


def test_refine_reports_progress_and_stops(single_crystal):
    single_crystal.diffrn_sc.phase.scale_refinement = True
    l_info = []
    result = cryspy.call_assistant_tool(single_crystal, "refine", progress=l_info.append)
    assert not result["flag_error"] and len(l_info) > 0 and "chi_sq_per_n" in l_info[0]
    single_crystal.diffrn_sc.phase.scale = 0.5
    result = cryspy.call_assistant_tool(single_crystal, "refine", progress=lambda info: False)
    assert result["text"].startswith("Refinement stopped by the user.")


def test_other_keys_of_tool_results_pass(monkeypatch):
    from cryspy.procedure_assistant import tools
    tool = tools.take_assistant_tool("summarize_object")
    monkeypatch.setattr(tool, "function", lambda obj: {"text": "done", "extra": [1, 2]})
    result = cryspy.call_assistant_tool(cryspy.str_to_globaln(RCIF), "summarize_object")
    assert result["text"] == "done" and result["extra"] == [1, 2] and result["metrics"] == {}


def test_summary_gives_the_values_of_the_categories(single_crystal):
    """The conditions of an experiment, the cell and the space group are in
    the summary (an assistant asked for the temperature found no action);
    a long loop is given with its number of rows, a short one with its rows."""
    single_crystal.diffrn_sc.setup.temperature = 1.8
    text = cryspy.call_assistant_tool(single_crystal, "summarize_object")["text"]
    assert "  cell: length_a 5, length_b 5, length_c 5, angle_alpha 90" in text
    assert "name_hm_alt P m -3 m" in text and "crystal_system cubic" in text
    assert "  atom_site: 2 rows: label Fe" in text  # a short loop gives its rows
    assert "temperature 1.8" in text and "diffrn_refln: " in text
    assert "kinds of the experiment: single_crystal, unpolarized, nuclear" in text
    assert all(len(line) <= 302 for line in text.splitlines())


def test_scale_refined_on_satellites_only_is_warned(single_crystal):
    """The scale of an experiment with magnetic satellites only is fully
    correlated with the moments: refined alone it is warned, refined with
    nuclear reflections it is not."""
    from cryspy.procedure_assistant import history
    diffrn = single_crystal.diffrn_sc
    diffrn.phase.scale_refinement = True
    assert history.find_scales_of_satellites_only(single_crystal) == []
    for item in diffrn.diffrn_refln.items:
        item.index_l = float(item.index_l) + 0.5
    assert history.find_scales_of_satellites_only(single_crystal) == ["sc"]
    l_warning = history.find_warnings({}, single_crystal, flag_compare=False)
    assert any(text.startswith("The scale of sc is refined on magnetic satellites only") for text in l_warning)


def test_summary_names_the_symmetry_of_the_crystal(single_crystal):
    """An assistant read parent_space_group (C m c m) of a magnetic crystal
    as its space group: the summary says which symmetry the crystal has,
    and a short loop gives the values of its rows."""
    text = cryspy.call_assistant_tool(single_crystal, "summarize_object")["text"]
    assert "symmetry of the crystal: the space group (no magnetic structure)" in text
    assert "  atom_site: 2 rows: label Fe, type_symbol Fe3+, fract_x 0" in text
    from cryspy.procedure_assistant.tools_model import form_crystal_not_found
    assert form_crystal_not_found(single_crystal, "Pm-3m").endswith("the crystals of the object are: fe.")
