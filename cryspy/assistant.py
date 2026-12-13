"""Public interface of the AI assistant of CrysPy for programs.

CrysPy Editor, PyColl5 and other programs that run the AI assistant import
what they need from this module (``from cryspy import assistant``), not from
the inner modules of ``cryspy.procedure_assistant``, whose names may change
when the package is reorganized. The names below stay.

Groups:
  - recipes: plans of an analysis written as text, checked and run by the
    assistant (parse_recipe, take_recipes, run_recipe, ...);
  - tools: the tools given to a language model (L_ASSISTANT_TOOLS,
    AssistantTool, call_assistant_tool, form_matching_tools_text);
  - procedures and methods: their parameters and descriptions for forms
    and menus (describe_procedure, take_procedure_parameters, ...);
  - refined parameters of an object (take_parameter_records);
  - documents of the user searched by the assistant (set_document_folder,
    tool_index_documents, ...).
"""
from cryspy.B_parent_classes.attributes import explain_unknown_data_block
from cryspy.procedure_assistant.documents import (
    set_document_embedding,
    set_document_folder,
    take_document_folder,
)
from cryspy.procedure_assistant.methods import form_matching_methods_text
from cryspy.procedure_assistant.parameters import (
    ParameterRecord,
    is_number,
    take_parameter_records,
)
from cryspy.procedure_assistant.procedures import (
    describe_procedure,
    find_cif_objects,
    parse_docstring,
    take_procedure_parameters,
)
from cryspy.procedure_assistant.recipes import (
    MAX_RECIPE_DEPTH,
    S_RECIPE_FORMAT,
    S_TEMPLATE,
    Recipe,
    RecipeStep,
    check_recipe,
    check_recipe_text,
    delete_user_recipe,
    find_steps_not_done,
    list_recipe_files,
    parse_recipe,
    recipes_as_text,
    run_recipe,
    save_user_recipe,
    set_user_recipe_folder,
    take_recipe,
    take_recipes,
    take_user_recipe_folder,
)
from cryspy.procedure_assistant.tools import (
    L_ASSISTANT_TOOLS,
    AssistantTool,
    call_assistant_tool,
    convert_assistant_answer,
    form_matching_tools_text,
    suggest_assistant_requests,
)
from cryspy.procedure_assistant.tools_documents import tool_index_documents

__all__ = [
    # recipes
    "MAX_RECIPE_DEPTH",
    "S_RECIPE_FORMAT",
    "S_TEMPLATE",
    "Recipe",
    "RecipeStep",
    "check_recipe",
    "check_recipe_text",
    "delete_user_recipe",
    "find_steps_not_done",
    "list_recipe_files",
    "parse_recipe",
    "recipes_as_text",
    "run_recipe",
    "save_user_recipe",
    "set_user_recipe_folder",
    "take_recipe",
    "take_recipes",
    "take_user_recipe_folder",
    # tools
    "L_ASSISTANT_TOOLS",
    "AssistantTool",
    "call_assistant_tool",
    "convert_assistant_answer",
    "form_matching_tools_text",
    "suggest_assistant_requests",
    # procedures and methods
    "describe_procedure",
    "find_cif_objects",
    "form_matching_methods_text",
    "parse_docstring",
    "take_procedure_parameters",
    "explain_unknown_data_block",
    # refined parameters
    "ParameterRecord",
    "is_number",
    "take_parameter_records",
    # documents
    "set_document_embedding",
    "set_document_folder",
    "take_document_folder",
    "tool_index_documents",
]
