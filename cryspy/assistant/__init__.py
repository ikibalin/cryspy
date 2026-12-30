"""Public interface of the AI assistant of CrysPy for programs.

CrysPy Editor, PyColl5 and other programs that run the AI assistant import
what they need from this module (``from cryspy import assistant``), not from
the inner modules of ``cryspy.assistant``, whose names may change
when the package is reorganized. The names below stay.

Groups:
  - recipes: plans of an analysis written as text, checked and run by the
    assistant (parse_recipe, take_recipes, run_recipe, ...);
  - tools: the tools given to a language model (L_ASSISTANT_TOOLS,
    AssistantTool, call_assistant_tool, form_matching_tools_text);
  - long results of the tools given to a model in parts, read again with
    the tool read_result (keep_result, give_result, shorten_observation);
  - procedures and methods: their parameters and descriptions for forms
    and menus (describe_procedure, take_procedure_parameters, ...);
  - refined parameters of an object (take_parameter_records);
  - documents of the user searched by the assistant (set_document_folder,
    tool_index_documents, ...).
"""
from cryspy.assistant.documents import (
    set_document_embedding,
    set_document_folder,
    take_document_folder,
)
from cryspy.assistant.methods import form_matching_methods_text
from cryspy.assistant.model_state import form_fit_summary, form_model_state
from cryspy.assistant.parameters import (
    ParameterRecord,
    is_number,
    take_parameter_records,
)
from cryspy.assistant.procedures import (
    describe_procedure,
    find_cif_objects,
    parse_docstring,
    take_procedure_parameters,
)
from cryspy.assistant.recipes import (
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
from cryspy.assistant.results import give_result, keep_result, shorten_observation
from cryspy.assistant.tools import (
    L_ASSISTANT_TOOLS,
    AssistantTool,
    call_assistant_tool,
    convert_assistant_answer,
    form_matching_tools_text,
    suggest_assistant_requests,
)
from cryspy.assistant.tools_documents import tool_index_documents
from cryspy.cif.base.attributes import explain_unknown_data_block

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
    # long results of the tools given in parts (tool read_result)
    "give_result",
    "keep_result",
    "shorten_observation",
    # procedures and methods
    "describe_procedure",
    "find_cif_objects",
    "form_matching_methods_text",
    "parse_docstring",
    "take_procedure_parameters",
    "explain_unknown_data_block",
    # report of an analysis
    "form_fit_summary",
    "form_model_state",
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
