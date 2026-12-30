"""Help pages and assistant tools (cryspy.assistant)."""
import json
import os
import re

import numpy
import pytest

import cryspy
from cryspy.assistant import help as cryspy_help
from cryspy.assistant.parameters import (
    find_parameter_records,
    take_parameter_record,
)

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
  Fe  Fe3+  0.0  0.0  0.0  1.0  Biso  0.3()
  O   O2-   0.5  0.0  0.0  1.0  Biso  0.5
"""


def take_object():
    return cryspy.str_to_globaln(RCIF)


def take_all_cif_tags() -> set:
    from cryspy.cif.categories.atom_rho_multipole import AtomRhoMultipole
    set_tag = set()
    for item_class in cryspy.L_ITEM_CLASS + [AtomRhoMultipole]:
        for name in item_class.ATTR_CIF:
            set_tag.add(f"_{item_class.PREFIX}_{name}".lower())
    return set_tag


def test_guides_use_existing_cif_tags():
    """A guide must not invent rcif tags."""
    set_tag = take_all_cif_tags()
    n_tag = 0
    for page in cryspy_help.load_guide_pages():
        l_tag = re.findall(r"`(_[A-Za-z][\w\-\[\]/]*)", page.text)
        # tags in the rcif examples
        l_tag += [tag for tag in re.findall(
            r"^\s*(_[A-Za-z][\w\-\[\]/]*)", page.text, flags=re.MULTILINE)]
        n_tag += len(l_tag)
        for tag in l_tag:
            assert tag.lower() in set_tag, f"{page.name}: unknown tag {tag}"
    assert n_tag > 30


def test_guides_have_titles_and_keywords():
    l_page = cryspy_help.load_guide_pages()
    assert len(l_page) >= 10
    for page in l_page:
        assert page.title != page.name
        assert len(page.keywords) > 0
        assert not page.text.startswith("---")


def test_help_keywords_english_only():
    """Keywords are English only: requests in other languages are
    translated to English by the program before the search."""
    for page in cryspy_help.load_guide_pages():
        for keyword in page.keywords:
            assert keyword.isascii(), (page.name, keyword)


@pytest.mark.parametrize("query, page_name", [
    ("how to describe thermal vibrations", "atomic_displacement"),
    ("what should be used to describe thermal vibrations",
     "atomic_displacement"),
    ("how to describe multipoles", "multipoles"),
    ("multipole model of form factor", "multipoles"),
    ("twins", "twinning"),
    ("background of powder pattern", "powder"),
    ("atom_site_aniso", "atom_site_aniso"),
])
def test_search_help(query, page_name):
    l_page = cryspy_help.search_help(query)
    assert page_name in [page.name for page in l_page[:2]]


def test_get_help_by_name_and_unknown():
    assert "atom_rho_multipole" in cryspy.get_help("multipoles")
    assert "_atom_site_aniso_U_11" in cryspy.get_help("atom_site_aniso")
    assert "Nothing is found" in cryspy.get_help("zzzz qqqq")
    # a common word of the text of a page ("else") does not find the page
    assert "Nothing is found" in cryspy.get_help("And what else do you know?")


def test_formula_of_the_peak_widths_is_in_the_help_and_the_category():
    """R&R asked for the formula of the widths of the powder peaks and its
    units: the help and describe_category give it (one line, no indents)."""
    for query in ("peak width formula of the resolution U V W", "Caglioti FWHM"):
        text = cryspy.get_help(query)
        assert "H_G² = U tan²θ + V tanθ + W" in text and "H_L = X tanθ + Y / cosθ" in text, query
    text = cryspy.call_assistant_tool(None, "describe_category", {"name": "pd_instr_resolution"})["text"]
    line = text.split("\n")[0]
    assert "H_L = X tanθ + Y/cosθ (X Y in degrees)" in line and "  " not in line


def test_category_pages_for_all_classes():
    l_name = [page.name for page in cryspy_help.load_category_pages()]
    for item_class in cryspy.L_ITEM_CLASS:
        assert item_class.PREFIX.lower() in l_name
    assert "atom_rho_multipole" in l_name
    assert "crystal" in l_name


def test_parameter_paths():
    obj = take_object()
    record = take_parameter_record(obj, "crystal_fe.atom_site[Fe].b_iso_or_equiv")
    assert record is not None
    assert record.flag_refinement
    assert record.value == pytest.approx(0.3)
    # brackets are literal, '*' is a wildcard
    assert len(find_parameter_records(obj, "atom_site[O]")) == 5
    assert len(find_parameter_records(obj, "*.atom_site[*].fract_x")) == 2
    assert len(find_parameter_records(obj, "", flag_refined_only=True)) == 1


def test_tools_change_object():
    obj = take_object()
    call = cryspy.call_assistant_tool
    result = call(obj, "refine_parameters", {"pattern": "atom_site[O].fract"})
    assert result["flag_object_changed"]
    # O on 3d site (1/2, 0, 0) of Pm-3m: all coordinates are fixed
    assert "Not refinable" in result["text"]
    call(obj, "set_parameter", {"path": "cell.length_a", "value": "5.1"})
    assert obj.crystal_fe.cell.length_a == pytest.approx(5.1)
    call(obj, "fix_parameters", {})
    assert len(obj.get_variable_names()) == 0
    result = call(obj, "add_atom", {
        "crystal": "fe", "label": "Fe2", "type_symbol": "Fe2+",
        "fract_x": 0.5, "fract_y": 0.5, "fract_z": 0.5})
    assert "added" in result["text"]
    assert len(obj.crystal_fe.atom_site.items) == 3
    obj_2 = cryspy.str_to_globaln(obj.to_cif())
    assert len(obj_2.crystal_fe.atom_site.items) == 3


def test_tool_errors_are_text():
    obj = take_object()
    call = cryspy.call_assistant_tool
    assert call(obj, "unknown", {})["text"].startswith("Error")
    assert "needs arguments" in call(obj, "set_parameter", {"path": "a"})["text"]
    assert "Error" in call(obj, "set_parameter",
                           {"path": "cell.length_a", "value": "abc"})["text"]
    assert "no CrysPy object" in call(None, "list_parameters", {})["text"]
    assert "Atomic displacement" in call(None, "get_help",
                                         {"query": "thermal vibrations"})["text"]


def test_tool_descriptions_are_json():
    l_tool = cryspy.assistant_tools()
    json.dumps(l_tool)
    l_name = [tool["function"]["name"] for tool in l_tool]
    assert "get_help" in l_name and "refine" in l_name
    assert "refine_parameters(pattern: string)" in cryspy.assistant_tools_as_text()


def test_calculate_powder_example():
    dir_cryspy = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))
    f_name = os.path.join(
        dir_cryspy, "examples", "rhochi_unpolarized_powder_1d_PbSO4",
        "rhochi_unpolarized_powder_1d_PbSO4.rcif")
    obj = cryspy.load_file(f_name)
    result = cryspy.call_assistant_tool(obj, "calculate")
    assert "chi_sq" in result["text"]


@pytest.mark.parametrize("pattern, n_record", [
    ("atom_site.fract_x", 2),  # labels left out, as models write it
    ("atomic positions", 6),
    ("fract_x, fract_y", 4),
    ("b_iso | cell.length_a", 3),
    ("unit cell", 6),
])
def test_patterns_of_requests(pattern, n_record):
    assert len(find_parameter_records(take_object(), pattern)) == n_record


def test_unset_optional_parameter_is_named():
    """The strain Y of a phase absent from the file is not a parameter
    yet: the error names its path and says how to give it a value (it read
    as the value 'y' of local axes before), then it can be refined."""
    dir_cryspy = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))
    obj = cryspy.load_file(os.path.join(
        dir_cryspy, "examples", "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif"))
    phase = obj.pd_pd.phase.items[0]
    assert not phase.is_attribute("y")
    call = cryspy.call_assistant_tool
    result = call(obj, "refine_parameters", {"pattern": "phase.y"})
    assert result["flag_error"]
    assert f"pd_pd.phase[{phase.label}].y is not set yet" in result["text"]
    assert "set_attribute" in result["text"] and "atom_local_axes" not in result["text"]
    call(obj, "set_attribute", {"path": f"pd_pd.phase[{phase.label}].y", "value": 0.})
    result = call(obj, "refine_parameters", {"pattern": "phase.y"})
    assert not result["flag_error"] and phase.y_refinement


def test_no_match_is_error_with_names():
    obj = take_object()
    result = cryspy.call_assistant_tool(
        obj, "refine_parameters", {"pattern": "scale_factor"})
    assert result["flag_error"]
    assert result["text"].startswith("Error: no parameters match")
    assert "atom_site.fract_x" in result["text"]
    result = cryspy.call_assistant_tool(
        obj, "refine_parameters", {"pattern": "atom_site[O].fract"})
    # all coordinates of O are fixed by symmetry: nothing is done
    assert result["flag_error"]
    result = cryspy.call_assistant_tool(
        obj, "refine_parameters", {"pattern": "cell.length_a"})
    assert not result["flag_error"]


def test_fix_all_parameters():
    obj = take_object()
    call = cryspy.call_assistant_tool
    call(obj, "refine_parameters", {"pattern": "cell.length_a, b_iso"})
    assert len(obj.get_variable_names()) == 3
    result = call(obj, "fix_parameters", {"pattern": ""})
    assert "All 3 refined parameters" in result["text"]
    assert len(obj.get_variable_names()) == 0
    assert not call(obj, "fix_parameters", {})["flag_error"]
    assert call(obj, "fix_parameters", {"pattern": "polarization"})["flag_error"]


def test_structure_factor_of_one_reflection():
    obj = take_object()
    call = cryspy.call_assistant_tool
    # Pm-3m, Fe at 0 0 0 and O on 3d (1/2 0 0), (0 1/2 0), (0 0 1/2):
    # F(110) = b(Fe) T(Fe) + b(O) T(O) (-1 - 1 + 1)
    text_1 = call(obj, "calculate_structure_factor",
                  {"h": 1, "k": 1, "l": 0})["text"]
    text_2 = call(obj, "calculate_structure_factor", {"hkl": "(1 1 0)"})["text"]
    assert text_1 == text_2
    b_fe, b_o = 0.9450, 0.5803  # 10^-12 cm
    sthovl_sq = 2 / (2 * 5.0)**2
    f_110 = (b_fe * numpy.exp(-0.3 * sthovl_sq)
             - b_o * numpy.exp(-0.5 * sthovl_sq))
    f_text = float(re.search(r"F_N = (-?[\d.]+)", text_1).group(1))
    assert f_text == pytest.approx(f_110, abs=2e-3)
    assert call(obj, "calculate_structure_factor", {"hkl": "1 0"})["flag_error"]


# Arguments asked from the user ("missing", as MCP elicitation)

def tool_plan(cryspy_object, cell: list, geometry: str,
              wavelength: float = 0.) -> str:
    if wavelength == 0.:
        raise cryspy.ArgumentsNeeded(
            [{"name": "wavelength", "question": "the wavelength",
              "type": "number", "hint": "Å", "proposal": 1.26}],
            message="The wavelength is not given in the data.")
    return (f"Plan for {' '.join(f'{value:g}' for value in cell):} in "
            f"{geometry:} geometry at {wavelength:g} Å.")


@pytest.fixture
def plan_tool(monkeypatch):
    from cryspy.assistant import tools
    tool = tools.AssistantTool(
        "plan_measurement", "Plan of the measurement.", tool_plan,
        {"cell": {"type": "array", "items": {"type": "number"},
                  "minItems": 6, "maxItems": 6,
                  "question": "the unit cell parameters",
                  "hint": "a b c alpha beta gamma"},
         "geometry": {"type": "string", "enum": ["normal beam", "four circle"],
                      "question": "the geometry of measurements"},
         "wavelength": {"type": "number"}},
        required=("cell", "geometry"), flag_object_needed=False)
    monkeypatch.setattr(tools, "L_ASSISTANT_TOOLS",
                        tools.L_ASSISTANT_TOOLS + [tool])
    return tool


def test_missing_arguments_are_asked(plan_tool):
    result = cryspy.call_assistant_tool(None, "plan_measurement", {})
    assert not result["flag_error"] and not result["flag_object_changed"]
    assert result["text"] == ("plan_measurement needs to know: the unit cell "
                              "parameters; the geometry of measurements.")
    assert [d_missing["name"] for d_missing in result["missing"]] == [
        "cell", "geometry"]
    d_cell = result["missing"][0]
    assert d_cell["hint"] == "a b c alpha beta gamma" and d_cell["minItems"] == 6
    json.dumps(result["missing"])  # plain data for any program

    arguments = {"cell": cryspy.convert_assistant_answer(d_cell, "5 6 4 90 90 90"),
                 "geometry": cryspy.convert_assistant_answer(
                     result["missing"][1], "Normal Beam")}
    assert arguments == {"cell": [5., 6., 4., 90., 90., 90.],
                         "geometry": "normal beam"}
    # the tool asks for a value it finds missing itself
    result = cryspy.call_assistant_tool(None, "plan_measurement", arguments)
    assert result["text"] == ("The wavelength is not given in the data.\n"
                              "plan_measurement needs to know: the wavelength.")
    assert result["missing"] == [{"name": "wavelength", "question": "the wavelength",
                                  "type": "number", "hint": "Å", "proposal": 1.26}]
    arguments["wavelength"] = 1.26
    result = cryspy.call_assistant_tool(None, "plan_measurement", arguments)
    assert result["text"] == "Plan for 5 6 4 90 90 90 in normal beam geometry at 1.26 Å."
    assert result["missing"] == []


@pytest.mark.parametrize("text, message", [
    ("5 6 4", "6 values are expected, 3 are given."),
    ("5 6 4 90 90 x", "'x' is not a number."),
])
def test_wrong_answer_is_explained(plan_tool, text, message):
    d_cell = cryspy.call_assistant_tool(None, "plan_measurement", {})["missing"][0]
    with pytest.raises(ValueError, match=re.escape(message)):
        cryspy.convert_assistant_answer(d_cell, text)


D_K = {"name": "k", "question": "the propagation vector k (reciprocal lattice units)",
       "type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3,
       "hint": "three numbers or fractions, as 0 0 1/2"}


@pytest.mark.parametrize("text, vector", [
    # answers as R&R of a small model gave them: refused and asked again before
    ("k = (0, 0, 0) in reciprocal lattice units (the Gamma point), on the Mn2+ sites of "
     "crystal_mnf2, with a start moment of 5 μB.", [0., 0., 0.]),
    ("0 0 0 (k in reciprocal lattice units, the Gamma point). Mn2+ sites, start moment 5 μB.",
     [0., 0., 0.]),
    ("0 0 1/2. It is the vector of the satellites.", [0., 0., 0.5]),
    ("[0.5, 0, 0.5] from the indexing", [0.5, 0., 0.5]),
])
def test_vector_answer_followed_by_a_comment_is_read(text, vector):
    assert cryspy.convert_assistant_answer(D_K, text) == pytest.approx(vector)


@pytest.mark.parametrize("text, message", [
    ("0 0 1/2 or 1/2 0 0", "'or' is not a number."),  # two vectors: not clear which
    ("0 0 0 1 (a moment of 1)", "'(a' is not a number."),  # four numbers
    ("0 0 (the Gamma point)", "'(the' is not a number."),
    ("Use k = 0 0 0", "'Use' is not a number."),
])
def test_vector_answer_that_is_not_clear_is_refused(text, message):
    with pytest.raises(ValueError, match=re.escape(message)):
        cryspy.convert_assistant_answer(D_K, text)


def test_answer_types():
    convert = cryspy.convert_assistant_answer
    assert convert({"type": "integer"}, " 63 ") == 63
    assert convert({"type": "array", "items": {"type": "number"}}, "[5, 6; 4]") == [5., 6., 4.]
    with pytest.raises(ValueError, match="'Cmcm' is not an integer. Expected: number of the space group."):
        convert({"type": "integer", "hint": "number of the space group"}, "Cmcm")
    with pytest.raises(ValueError, match="is not one of: Biso, Uiso"):
        convert({"type": "string", "enum": ["Biso", "Uiso"]}, "Bani")


def test_required_argument_without_question_stays_error():
    result = cryspy.call_assistant_tool(take_object(), "set_parameter", {"value": 1})
    assert result["flag_error"] and result["missing"] == []


# Procedures of the menus of CrysPy Editor run by the assistant

RCIF_TWO = RCIF + RCIF.replace("global_\n", "").replace("data_fe", "data_fe2")


def scale_cell(cell: cryspy.Cell, factor: float):
    """Test procedure: a copy of the cell scaled by the factor.

    Parameters
    ----------
    cell : Cell
        Unit cell to scale.
    factor : float
        Scale factor of the lengths. It is
        applied to a, b and c.

    Returns
    -------
    Cell
        The scaled cell.
    """
    return cryspy.Cell(length_a=cell.length_a * factor, length_b=cell.length_b * factor,
                       length_c=cell.length_c * factor)


@pytest.fixture
def scale_procedure(monkeypatch):
    monkeypatch.setattr(cryspy, "L_FUNCTION_ADD", cryspy.L_FUNCTION_ADD + [scale_cell])


def test_procedures_with_parameters_are_listed():
    text = cryspy.call_assistant_tool(take_object(), "list_procedures", {})["text"]
    assert "- rhochi_rietveld_refinement(): " in text
    assert "mempy_cycle_with_parameters(parameter_lambda: number=1e-05, iteration_max: integer=1000" in text
    assert "report_main_axes_of_magnetization_ellipsoids(cell: Cell, atom_site_susceptibility: " in text


def test_procedure_asks_value_and_object(scale_procedure):
    obj = cryspy.str_to_globaln(RCIF_TWO)
    assert "scale_cell(cell: Cell, factor: number): Test procedure" in \
        cryspy.call_assistant_tool(obj, "list_procedures", {})["text"]
    result = cryspy.call_assistant_tool(obj, "run_procedure", {"name": "scale_cell"})
    assert not result["flag_error"]
    assert result["missing"] == [
        {"name": "cell", "question": "the unit cell to scale", "type": "string",
         "enum": ["fe.cell", "fe2.cell"], "hint": "fe.cell, fe2.cell"},
        {"name": "factor", "question": "the scale factor of the lengths", "type": "number",
         "hint": "factor"}]
    arguments = {"name": "scale_cell", "factor": "2",
                 "cell": cryspy.convert_assistant_answer(result["missing"][0], "FE2.cell")}
    result = cryspy.call_assistant_tool(obj, "run_procedure", arguments)
    # the result is given in rcif format
    assert result["text"].startswith("scale_cell finished.\n_cell_length_a 10.0")
    assert result["missing"] == []


def test_procedure_takes_the_only_object(scale_procedure):
    result = cryspy.call_assistant_tool(take_object(), "run_procedure", {"name": "scale_cell", "factor": 3})
    assert result["missing"] == [] and "_cell_length_a 15.0" in result["text"]


def test_procedure_without_object_is_error():
    obj = cryspy.str_to_globaln(RCIF)
    result = cryspy.call_assistant_tool(obj, "run_procedure",
                                        {"name": "report_main_axes_of_magnetization_ellipsoids"})
    assert result["flag_error"] and "the object has none" in result["text"]


def test_description_from_docstring(scale_procedure):
    from cryspy.assistant.procedures import describe_procedure
    d_procedure = describe_procedure(scale_cell)
    assert d_procedure["title"] == "Scale Cell" and d_procedure["group"] == "Scale"
    assert d_procedure["summary"] == "Test procedure: a copy of the cell scaled by the factor."
    assert d_procedure["returns"] == "Cell\n    The scaled cell."
    assert d_procedure["parameters"] == [
        {"name": "cell", "kind": "cif", "description": "Unit cell to scale.", "classes": ["Cell"],
         "question": "the unit cell to scale"},
        {"name": "factor", "kind": "basic", "description": "Scale factor of the lengths. It is applied to a, b and c.",
         "type": "number", "question": "the scale factor of the lengths"}]


def test_description_without_docstring_sections():
    import cryspy.mem.mempy as mempy
    from cryspy.assistant.procedures import describe_procedure, form_title
    assert form_title("rhochi_no_refinement") == "RhoChi No Refinement"
    assert form_title("mempy_cycle_with_parameters") == "MEMPy Cycle With Parameters"
    d_procedure = describe_procedure(cryspy.rhochi_rietveld_refinement_with_parameters)
    assert d_procedure["summary"].startswith("Run refinement by RhoChi")
    assert [d_param["name"] for d_param in d_procedure["parameters"]] == [
        "cryspy_object", "optimization_method"]  # callback is not a parameter of the menu
    assert describe_procedure(mempy.mempy_cycle_with_parameters)["parameters"][-1]["default"] == 10


def test_procedures_are_documented():
    """Every procedure of the menus has a summary and a description of its
    parameters (they become the menus, the forms and the questions)."""
    from cryspy.assistant.procedures import describe_procedures
    for d_procedure in describe_procedures():
        assert d_procedure["summary"], d_procedure["name"]
        for d_param in d_procedure["parameters"]:
            if d_param["kind"] != "global":
                assert d_param["description"], (d_procedure["name"], d_param["name"])


def test_answer_with_unit_limits_null_and_aliases():
    convert = cryspy.convert_assistant_answer
    assert convert({"type": "number", "hint": "Å"}, "2.36 A") == 2.36
    assert convert({"type": "number"}, "1e-5") == 1e-5
    with pytest.raises(ValueError, match="'1.2 or 2.4' is not a number"):
        convert({"type": "number"}, "1.2 or 2.4")
    with pytest.raises(ValueError, match="-1 is less than 0."):
        convert({"type": "number", "minimum": 0}, "-1")
    with pytest.raises(ValueError, match="1200 is more than 1000."):
        convert({"type": "integer", "maximum": 1000}, "1200")
    d_ub = {"type": ["array", "null"], "items": {"type": "number"}, "minItems": 9, "maxItems": 9}
    assert convert(d_ub, "identity") is None and convert(d_ub, "None") is None
    assert convert(d_ub, "1 0 0 0 1 0 0 0 1") == [1., 0., 0., 0., 1., 0., 0., 0., 1.]
    d_geometry = {"type": "string", "enum": ["NB", "4C"],
                  "aliases": {"NB": ["normal beam", "normal"], "4C": ["four circle", "eulerian"]}}
    assert convert(d_geometry, "Normal beam geometry") == "NB"
    assert convert(d_geometry, "4c") == "4C"
    with pytest.raises(ValueError, match="is not one of: NB, 4C"):
        convert(d_geometry, "kappa")


def test_missing_required_argument_is_asked_from_user():
    """A tool called by the user ('@set_parameter' typed in a chat) asks
    the required arguments that are not given; a model gets an error."""
    obj = take_object()
    result = cryspy.call_assistant_tool(obj, "set_parameter", {"path": "cell.length_a"}, ask_required=True)
    assert not result["flag_error"]
    assert [d_missing["name"] for d_missing in result["missing"]] == ["value"]
    assert result["missing"][0]["question"] == "the value"
    assert result["missing"][0]["hint"] != ""  # the description of the argument
    result = cryspy.call_assistant_tool(obj, "refine_parameters", {}, ask_required=True)
    assert [d_missing["name"] for d_missing in result["missing"]] == ["pattern"]
    assert cryspy.call_assistant_tool(obj, "refine_parameters", {})["flag_error"]


def test_cod_asks_formula(monkeypatch):
    from cryspy.io import cod
    obj = take_object()
    result = cryspy.call_assistant_tool(obj, "add_crystal_from_cod", {})
    assert not result["flag_error"]
    assert [d_missing["name"] for d_missing in result["missing"]] == ["formula"]
    assert "COD number" in result["missing"][0]["question"]
    l_call = []

    def fake_add_crystal_from_cod(cryspy_object, formula="", cod_id="", data_name=""):
        l_call.append((formula, cod_id))
        raise ValueError("no internet in the test")

    monkeypatch.setattr(cod, "add_crystal_from_cod", fake_add_crystal_from_cod)
    # the answer to the question may be the COD number
    cryspy.call_assistant_tool(obj, "add_crystal_from_cod", {"formula": "9008460"})
    cryspy.call_assistant_tool(obj, "add_crystal_from_cod", {"formula": "TiO2"})
    assert l_call == [("", "9008460"), ("TiO2", "")]


def test_patterns_of_all_parameters_and_regular_expressions():
    from cryspy.assistant.parameters import find_parameter_records
    obj = cryspy.str_to_globaln("""global_
data_cell
_cell_length_a 5.0
_cell_length_b 6.0
_cell_length_c 7.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
""")
    n_all = len(find_parameter_records(obj, ""))
    for pattern in (".*", "*", "all", "All parameters", "all refinable parameters"):
        assert len(find_parameter_records(obj, pattern)) == n_all, pattern
    for pattern in ("cell.length_.*", "cell.length_*", "*.cell.length_*"):
        assert len(find_parameter_records(obj, pattern)) == 3, pattern


def test_unforeseen_error_of_a_tool_says_where_it_happened():
    """An error CrysPy did not foresee (not CrysPyError) names its place in
    the code of CrysPy, kept by the book of complaints for the developers;
    a foreseen error is only its message."""
    from cryspy.assistant.tools import form_tool_error
    from cryspy.refinement.stages.phase import take_crystal_of_phase, take_unit_cell_of_phase
    try:
        take_unit_cell_of_phase({})
    except KeyError as error:
        d_out = form_tool_error("calculate", error, False)
    assert d_out["error_place"].startswith("cryspy/refinement/stages/phase.py:")
    assert d_out["error_place"].endswith(" take_unit_cell_of_phase")
    assert d_out["text"].startswith("Error in calculate: KeyError: 'unit_cell_parameters' (at cryspy/refinement/")
    try:
        take_crystal_of_phase([], "pbcn")
    except cryspy.RefinementError as error:
        d_out = form_tool_error("calculate", error, False)
    assert "error_place" not in d_out and "names no crystal" in d_out["text"]
