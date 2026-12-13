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
from cryspy.procedure_assistant.procedures import parse_docstring

# Public functions whose docstrings have no "Parameters" entry for every
# parameter yet (roadmap, section 0); remove a name when its docstring is
# written. A new public function is documented from the start.
KNOWN_UNDOCUMENTED = {
    "add_crystal_from_cod",
    "add_package",
    "calc_beta_by_u",
    "calc_chi_sq",
    "calc_d_sthovl_for_hkl",
    "calc_euler_angles_by_rotation_matrix_ij",
    "calc_extinction",
    "calc_extinction_2",
    "calc_f_minus_sq",
    "calc_f_plus_sq",
    "calc_factor_in_front_of_density_for_fm",
    "calc_flip_ratio",
    "calc_fract_by_sym_elem",
    "calc_index_atom_symmetry_closest_to_fract_xyz",
    "calc_inverse_d_by_hkl_abc_angles",
    "calc_inverse_d_by_hkl_abc_cosines",
    "calc_mRmCmRT",
    "calc_modulus_sq_by_complex_vector",
    "calc_moment_2d_by_susceptibility",
    "calc_moment_by_sym_elem",
    "calc_moment_perp",
    "calc_phase_3d",
    "calc_product_matrices",
    "calc_product_matrix_vector",
    "calc_roots",
    "calc_rotation_matrix_by_two_vectors",
    "calc_rotation_matrix_ij_by_euler_angles",
    "calc_scalar_product_by_complex_vectors",
    "calc_scalar_product_by_vectors",
    "calc_sthovl_by_hkl_abc_angles",
    "calc_sthovl_by_hkl_abc_cosines",
    "calc_vector_angle",
    "calc_vector_product",
    "calc_volume_uc_by_abc_angles",
    "calc_volume_uc_by_abc_cosines",
    "change_variable_name",
    "cif_to_crystal",
    "ciftext_to_html",
    "delete_package",
    "describe_attributes",
    "error_estimation_simplex",
    "estimate_inversed_hessian_matrix",
    "file_to_globaln",
    "gammanu_to_tthphi",
    "get_crystal_system_by_it_number",
    "get_functions_of_objet",
    "get_help",
    "get_j0_j2_by_symbol",
    "get_name_hall_by_it_number",
    "get_name_hm_extended_by_it_number_it_coordinate_system_code",
    "get_name_hm_full_by_it_number",
    "get_name_hm_short_by_it_number",
    "get_name_schoenflies_by_it_number",
    "get_prefix_of_loop",
    "get_scat_length_neutron",
    "get_string_by_symm_elem",
    "get_table_html_for_variables",
    "group_methods_for_menu",
    "group_procedures_for_menu",
    "is_progress_record",
    "load_cif_from_cod",
    "load_file",
    "md_to_html",
    "next_value_choice",
    "ortogonalize_matrix",
    "propose_mark",
    "read_den_file",
    "recal_int_to_gammanu_grid",
    "recal_int_to_tthphi_grid",
    "remove_constraint",
    "report_refined_parameters",
    "save_to_den_file",
    "scalar_product",
    "search_documents",
    "set_parameter_marks",
    "str_to_globaln",
    "str_to_items",
    "take_constraints",
    "take_marked_parameters",
    "take_refinable_cif_tags",
    "take_value_choices",
    "tof_non_convoluted_pseudo_voigt",
    "transfer_to_chi_3d",
    "transfer_to_density_3d",
    "transform_digits_to_string",
    "transform_fraction_with_label_to_string",
    "transform_r_b_to_string",
    "transform_string_to_digits",
    "transform_string_to_r_b",
    "transform_to_p1",
    "tthphi_to_gammanu",
    "update_document_index",
    "value_error_mark_to_string",
    "variable_name_to_string",
}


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
               if name not in KNOWN_UNDOCUMENTED and take_undocumented_parameters(function)]
    assert l_wrong == []


def test_known_undocumented_are_still_undocumented():
    d_function = take_public_functions()
    assert sorted(name for name in KNOWN_UNDOCUMENTED
                  if name not in d_function or not take_undocumented_parameters(d_function[name])) == []


# Names that CrysPy Editor takes from CrysPy (December 2026); they must stay
# public, so that the subpackages can be renamed without breaking it.
NAMES_USED_BY_CRYSPY_EDITOR = {
    cryspy: {
        "GlobalN", "L_DATA_CLASS", "calc_chi_sq_by_signal",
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
