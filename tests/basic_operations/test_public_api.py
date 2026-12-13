"""The public API: cryspy.__all__ and cryspy.assistant.__all__ name what
programs may use, and every public function has a numpydoc docstring.

The docstrings of the modules cryspy/__init__.py and cryspy/assistant.py
are checked by ruff (D, numpydoc); the functions they re-export live in
other modules and are checked here."""
import inspect
import warnings

import pytest

import cryspy
from cryspy import assistant
from cryspy.assistant.procedures import parse_docstring


def take_public_functions() -> dict:
    """{name: function} of the public functions; the names of
    cryspy.assistant start with 'assistant.'."""
    d_function = {}
    for module, prefix in ((cryspy, ""), (assistant, "assistant.")):
        for name in module.__all__:
            obj = getattr(module, name)
            if callable(obj) and not inspect.isclass(obj) and not inspect.ismodule(obj):
                d_function[prefix + name] = obj
    return d_function


def take_undocumented_parameters(function) -> list[str]:
    """Positional parameters without an entry in the section Parameters
    (["docstring"] when there is no docstring)."""
    doc = inspect.getdoc(function)
    if not doc:
        return ["docstring"]
    d_parameter = parse_docstring(doc)["parameters"]
    return [param.name for param in inspect.signature(function).parameters.values()
            if param.kind in (param.POSITIONAL_ONLY, param.POSITIONAL_OR_KEYWORD)
            and param.name != "self" and param.name not in d_parameter]


@pytest.mark.parametrize("module", [cryspy, assistant])
def test_all_names_exist(module):
    assert [name for name in module.__all__ if not hasattr(module, name)] == []
    assert len(module.__all__) == len(set(module.__all__))


def test_functions_and_classes_are_public():
    s_public = set(cryspy.__all__)
    l_object = cryspy.L_FUNCTION + cryspy.L_ITEM_CLASS + cryspy.L_LOOP_CLASS + cryspy.L_DATA_CLASS
    assert sorted({obj.__name__ for obj in l_object} - s_public) == []


def test_functions_and_classes_return_lists():
    l_function = cryspy.functions("flip ratio")
    assert len(l_function) > 0 and all(callable(function) for function in l_function)
    assert cryspy.functions() == cryspy.L_FUNCTION + cryspy.L_FUNCTION_ADD
    assert cryspy.Cell in cryspy.classes("cell")
    assert all(inspect.isclass(class_) for class_ in cryspy.classes())
    assert l_function[0].__name__ in cryspy.describe_functions("flip ratio")
    assert "|Cell " in cryspy.describe_classes("cell")


def test_functions_flag_long_is_deprecated():
    with pytest.warns(DeprecationWarning, match="describe_functions"):
        cryspy.functions("flip ratio", flag_long=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cryspy.functions("flip ratio")


def test_public_functions_have_numpydoc_docstrings():
    l_wrong = [f"{name}: {', '.join(take_undocumented_parameters(function))}"
               for name, function in sorted(take_public_functions().items())
               if take_undocumented_parameters(function)]
    assert l_wrong == []


# Names that CrysPy Editor takes from CrysPy (December 2026); they must stay
# public, so that the subpackages can be renamed without breaking it.
NAMES_USED_BY_CRYSPY_EDITOR = {
    cryspy: {
        "GlobalN", "L_DATA_CLASS", "calc_chi_sq_by_signal", "find_example_file",
        "calc_equivalent_reflections", "calc_index_hkl_multiplicity_in_range",
        "calc_sthovl_by_unit_cell_parameters", "mempy_cycle_with_parameters",
    },
    assistant: {
        "AssistantTool", "L_ASSISTANT_TOOLS", "MAX_RECIPE_DEPTH",
        "S_RECIPE_FORMAT", "S_TEMPLATE", "check_recipe", "check_recipe_text",
        "delete_user_recipe", "describe_procedure", "explain_unknown_data_block",
        "find_cif_objects", "find_steps_not_done", "form_matching_methods_text",
        "form_matching_tools_text", "is_number", "list_recipe_files",
        "parse_docstring", "parse_recipe", "recipes_as_text", "save_user_recipe",
        "set_user_recipe_folder", "take_document_folder", "take_parameter_records",
        "take_procedure_parameters", "take_recipe", "take_recipes",
        "tool_index_documents",
    },
}


@pytest.mark.parametrize("module", [cryspy, assistant], ids=["cryspy", "assistant"])
def test_names_used_by_cryspy_editor_are_public(module):
    assert sorted(NAMES_USED_BY_CRYSPY_EDITOR[module] - set(module.__all__)) == []
