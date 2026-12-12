"""A path names one block of the object: lower-case words joined by '_'
and '.'. A class name (Cell, AtomSiteL, Pd) is never taken as a path, also
when its lower case is a path ('Cell' and 'cell'): the tools of AI
assistants refuse it, say which paths the blocks of the class have and
label class names as classes in their outputs."""
import os

import pytest

import cryspy
from cryspy.procedure_assistant.attributes import PATH_RULE, explain_class_name

DIR_EXAMPLE = os.path.join(os.path.dirname(__file__), "..", "..", "examples",
                           "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T")
FILE_RCIF = os.path.join(DIR_EXAMPLE, "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif")


@pytest.fixture
def powder():
    return cryspy.load_file(FILE_RCIF)


def call(obj, name, arguments=None):
    return cryspy.call_assistant_tool(obj, name, arguments)


@pytest.mark.parametrize(("name", "arguments", "class_name", "path"), [
    ("show_item", {"path": "Cell"}, "Cell", "crystal_phase1.cell"),
    ("show_item", {"path": "AtomSiteL"}, "AtomSiteL", "crystal_phase1.atom_site"),
    ("set_attribute", {"path": "Setup", "value": 1}, "Setup", "pd_powder1.setup"),
    ("list_methods", {"path": "Pd"}, "Pd", "pd_powder1"),
    ("call_method", {"path": "Pd", "method": "estimate_background"}, "Pd", "pd_powder1"),
])
def test_class_name_is_refused_as_path(powder, name, arguments, class_name, path):
    s_cif = powder.to_cif()
    result = call(powder, name, arguments)
    assert result["flag_error"]
    assert f"'{class_name:}' is a class name, not a path" in result["text"]
    assert f"the paths of its blocks: {path:}" in result["text"]
    assert PATH_RULE in result["text"]
    assert powder.to_cif() == s_cif  # nothing is done with a class name


def test_paths_still_work(powder):
    assert call(powder, "show_item", {"path": "crystal_phase1.cell"})["text"].startswith("_cell_length_a")
    # a category alone is a path when one block has it
    assert call(powder, "show_item", {"path": "cell"})["text"].startswith("_cell_length_a")
    result = call(powder, "list_methods", {"path": "pd_powder1"})
    assert not result["flag_error"] and "define_background_points" in result["text"]


def test_class_name_has_its_own_argument(powder):
    result = call(powder, "list_methods", {"class_name": "Pd", "pattern": "background"})
    assert not result["flag_error"]
    assert "path pd_powder1 (class Pd):" in result["text"]
    assert call(powder, "list_methods", {"class_name": "NoSuchClass"})["flag_error"]
    assert not call(powder, "list_methods", {"class_name": "Crystal"})["flag_error"]
    result = call(powder, "list_methods", {"class_name": "Diffrn"})
    assert result["flag_error"] and "the object has no block of class Diffrn" in result["text"]


def test_explain_class_name(powder):
    assert explain_class_name(powder, "cell") == ""  # lower case: a path
    assert explain_class_name(powder, "pd_powder1") == ""
    assert explain_class_name(powder, "NoSuchClass") == ""
    assert explain_class_name(powder, "Diffrn") == \
        "'Diffrn' is a class name, not a path; the object has no block of this class."
    # a hidden category is not named, as if it were not there
    assert explain_class_name(powder, "ReportMd") == ""


def test_outputs_label_paths_and_classes(powder):
    text = call(powder, "summarize_object")["text"]
    assert "data block, path 'pd_powder1' (class Pd, data name 'powder1'):" in text
    assert text.endswith(PATH_RULE)
    text = call(powder, "describe_category", {"name": "cell"})["text"]
    assert text.startswith("category cell (class Cell)")
