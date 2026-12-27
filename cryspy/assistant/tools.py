"""Tools of CrysPy for AI assistants and other programs.

Every tool takes the CrysPy object and keyword arguments with plain values
(str, float, bool) and returns text, so it can be called by a language
model through JSON. CrysPy Editor and any other front end use the same
tools:

    >>> import cryspy
    >>> obj = cryspy.load_file("main.rcif")
    >>> cryspy.call_assistant_tool(obj, "list_parameters", {"pattern": "cell"})
    {'text': '...', 'flag_object_changed': False}

assistant_tools() describes the tools in the JSON schema format used by
chat models ("tools" of OpenAI and llama.cpp).

A tool that lacks information only the user knows (unit cell, wavelength,
...) does not fail: the result has the key 'missing', a list of the
arguments to ask the user (as "elicitation" of the Model Context Protocol).
The program asks them, checks each answer with convert_assistant_answer and
calls the tool again with the answers added to the arguments:

    >>> result = cryspy.call_assistant_tool(obj, name, arguments)
    >>> for d_missing in result["missing"]:
    ...     arguments[d_missing["name"]] = cryspy.convert_assistant_answer(
    ...         d_missing, input(d_missing["question"]))
    >>> result = cryspy.call_assistant_tool(obj, name, arguments)

A required argument is asked from the user when its description has
"question"; a tool asks for other values by raising ArgumentsNeeded. When
the user calls a tool directly (e.g. '@set_parameter' typed in a chat)
call_assistant_tool(..., ask_required=True) asks every required argument
that is not given; a chat model gets an error instead and corrects its call.
"""
import inspect
import json
import logging
import math
import os
import re
import traceback
from collections.abc import Callable
from fractions import Fraction
from typing import Any

import numpy

from cryspy.assistant import experiments, recipes
from cryspy.assistant.attributes import (
    PATH_RULE,
    explain_allowed_value,
    explain_class_name,
    take_assistant_class_names,
    take_visible_view,
)
from cryspy.assistant.constraints import (
    add_constraint,
    take_constraints,
    take_marked_parameters,
)
from cryspy.assistant.help import get_help
from cryspy.assistant.history import (
    FIT_MODEL,
    FIT_PROFILE_MATCHING,
    START_OF_REFINEMENT,
    add_other_fit,
    calc_change,
    find_stuck_at_zero,
    form_metrics,
    format_metrics,
    is_data_current,
    is_same_fit,
    keep_checkpoint,
    keep_snapshot,
    mark_data_stale,
    restore_snapshot,
    take_history,
    take_last_fit,
    take_values,
)
from cryspy.assistant.menus import group_methods_for_menu
from cryspy.assistant.methods import (
    count_name_words,
    covers_request,
    describe_method,
    find_method_blocks,
    find_parameter_blocks,
    format_method,
    score_method,
    score_text,
    take_method_parameters,
    take_methods,
    take_request_words,
    take_word_weights,
)
from cryspy.assistant.parameters import (
    explain_value_words,
    find_parameter_records,
    find_unset_parameter_paths,
    is_all_pattern,
    suggest_parameter_names,
    take_parameter_record,
    take_parameter_records,
)
from cryspy.assistant.procedures import (
    describe_procedure,
    describe_procedures,
    find_cif_objects,
    take_procedure_parameters,
    take_procedures,
)
from cryspy.assistant.proposals import expand_k_argument, propose_arguments
from cryspy.assistant.recipes import (
    recipes_as_text,
    suggest_recipes,
    take_recipe,
)
from cryspy.assistant.refinement import (
    CORRELATION_LIMIT as ONE_BY_ONE_CORRELATION_LIMIT,
)
from cryspy.assistant.refinement import (
    SIGNIFICANCE,
    is_profile_parameter,
    refine_one_by_one,
    take_numerical_correlation,
)
from cryspy.assistant.requirements import (
    add_requirement_choices,
    check_requirements,
    form_requirements_text,
    has_requirements,
)
from cryspy.assistant.results import tool_read_result
from cryspy.assistant.tool_base import (
    MAX_PARAMETERS_IN_LIST,
    ArgumentsNeeded,
    format_value,
)
from cryspy.assistant.tools_documents import (
    tool_index_documents,
    tool_list_documents,
    tool_search_documents,
    tool_search_knowledge,
)
from cryspy.assistant.tools_model import (
    tool_add_atom,
    tool_add_crystal_from_cod,
    tool_add_fullprof_files,
    tool_add_item,
    tool_calculate_structure_factor,
    tool_convert_to_p1,
    tool_describe_category,
    tool_list_atoms_in_unit_cell,
    tool_list_attributes,
    tool_remove_item,
    tool_report_distances_and_angles,
    tool_report_ellipsoids,
    tool_save_fullprof_files,
    tool_set_attribute,
    tool_show_item,
    tool_show_model,
)
from cryspy.cif.base.attributes import (
    explain_unknown_data_block,
    is_hidden_from_assistant,
    take_visible_items,
)
from cryspy.cif.base.datan import DataN
from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.base.loopn import LoopN
from cryspy.exceptions import CrysPyError
from cryspy.model.crystal import Crystal

logger = logging.getLogger(__name__)

CORRELATION_LIMIT = 0.7
MISSING_KEYS = ("type", "items", "minItems", "maxItems", "enum", "aliases",
                "minimum", "maximum", "hint", "proposal", "s_proposal", "options", "not_known")
NULL_WORDS = ("none", "null", "identity", "-")
# an answer that the value is not known: the value "not_known" of the question, when it has one
RE_NOT_KNOWN = re.compile(r"^\W*(not known|unknown|not sure|i am not sure|i'm not sure|(i )?(do not|don't) know|"
                          r"no idea|n/a|неизвестно|не известно|не знаю|не уверен|inconnu|je ne sais pas|"
                          r"unbekannt|weiß nicht)\W*$", re.IGNORECASE)
RE_FRACTION = re.compile(r"^\s*[-+]?\d+\s*/\s*\d+\s*$")
RE_NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


class AssistantTool:
    """A function with the description of its arguments for a chat model."""

    def __init__(self, name: str, description: str, function: Callable,
                 parameters: dict[str, dict] | None = None,
                 required: tuple = (), flag_object_changed: bool = False,
                 flag_object_needed: bool = True,
                 flag_extra_arguments: bool = False,
                 flag_outside_object: bool = False):
        self.name = name
        self.description = description
        self.function = function
        self.parameters = parameters if parameters is not None else {}
        self.required = required
        self.flag_object_changed = flag_object_changed
        self.flag_object_needed = flag_object_needed
        # arguments not in parameters are given to the function as they are
        self.flag_extra_arguments = flag_extra_arguments
        # the tool acts outside the object: it writes files, reads files
        # into the object or uses the internet (an analysis that must
        # change nothing but a copy of the object leaves such tools out)
        self.flag_outside_object = flag_outside_object

    def to_dict(self) -> dict:
        """Description in the 'tools' format of chat completion APIs."""
        return {
            "type": "function",
            "function": {
                "name": self.name,
                "description": self.description,
                "parameters": {
                    "type": "object",
                    "properties": self.parameters,
                    "required": list(self.required),
                },
            },
        }

    def to_short_text(self) -> str:
        """One line for the prompt of a small model."""
        l_argument = []
        for name, d_param in self.parameters.items():
            s_type = d_param.get("type", "string")
            if name in self.required:
                l_argument.append(f"{name:}: {s_type:}")
            else:
                l_argument.append(f"{name:}?: {s_type:}")
        return f"- {self.name:}({', '.join(l_argument):}): {self.description:}"

    @property
    def flag_core(self) -> bool:
        """A general tool that the prompt of a model always describes; the
        other (special) tools are described with the request when they fit
        it (form_matching_tools_text), so the prompt does not grow with
        every new tool."""
        return self.name in CORE_TOOLS


# general tools of every analysis: help, parameters, refinement, recipes,
# questions to the user, items, methods and procedures of the object (the
# special ones, e.g. absorption, twins, geometry, documents, are found by
# the words of the request: find_matching_tools)
CORE_TOOLS = frozenset({
    "get_help", "summarize_object", "list_parameters", "refine_parameters", "fix_parameters",
    "set_parameter", "diagnose_fit", "list_attributes", "set_attribute", "show_item",
    "describe_category", "calculate", "refine", "refine_one_by_one", "undo_refinement",
    "list_recipes", "get_recipe", "use_recipe", "suggest_recipes", "ask_user",
    "get_recipe_guide", "check_recipe_text", "save_recipe", "add_item", "remove_item",
    "list_methods", "call_method", "list_procedures", "run_procedure",
})


def format_dictionary_name(name) -> str:
    """Name of a parameter from the dictionary pipeline as text.

    ('crystal_pbso4', 'atom_fract_xyz', (0, 1)) -> 'crystal_pbso4.atom_fract_xyz[0, 1]'
    """
    if isinstance(name, tuple) and len(name) == 3 and isinstance(name[0], str):
        index = ", ".join(str(int(i)) for i in numpy.atleast_1d(name[2]))
        return f"{name[0]:}.{name[1]:}[{index:}]"
    return str(name)


def form_refined_parameter_table(cryspy_object) -> str:
    l_record = [record for record in take_parameter_records(cryspy_object)
                if record.flag_refinement]
    ls_out = []
    for record in l_record:
        if record.sigma != 0.:
            ls_out.append(f"{record.path:} = {format_value(record.value):} "
                          f"+- {format_value(record.sigma):}")
        else:
            ls_out.append(f"{record.path:} = {format_value(record.value):}")
    return "\n".join(ls_out)


NOTHING_MARKED_TEXT = (
    "No parameter is marked for refinement, so none was refined: the model was calculated with the "
    "present values (a profile matching fitted only the intensities of the reflections). Mark the "
    "parameters first (refine_parameters with a pattern; for a profile matching the cell, the zero "
    "shift, then the peak width, as in the recipe profile_matching) and run it again.")


def format_rhochi_result(result: dict, cryspy_object, flag_refined: bool = True) -> str:
    """Chi-square, refined parameters and strong correlations as text.

    flag_refined: the parameters marked for refinement were refined; after
    a calculation their table is not titled 'Refined parameters' (the
    title a reader takes as the proof of a refinement)."""
    ls_out = []
    if "chi_sq" in result:
        s_chi = f"chi_sq = {float(result['chi_sq']):.5g}"
        if "n_point" in result and float(result["n_point"]) > 0:
            s_chi += (f", points = {int(result['n_point']):}, chi_sq/n = "
                      f"{float(result['chi_sq']) / float(result['n_point']):.4g}")
        ls_out.append(s_chi)
    table = form_refined_parameter_table(cryspy_object)
    if table != "":
        s_title = "Refined parameters:" if flag_refined else "Marked for refinement, not refined by this step:"
        ls_out.append(f"{s_title:}\n{table:}")
    names = result.get("parameter_path", result.get("parameter_name", []))
    if "parameter_name" in result and len(result["parameter_name"]) == 0:  # a refinement of nothing
        ls_out.append(NOTHING_MARKED_TEXT)
    matrix = result.get("correlation_matrix", None)
    if matrix is not None and len(names) == len(matrix):
        l_pair = []
        for ind_1 in range(len(names)):
            for ind_2 in range(ind_1 + 1, len(names)):
                value = float(matrix[ind_1][ind_2])
                if abs(value) >= CORRELATION_LIMIT:
                    l_pair.append((abs(value), value, ind_1, ind_2))
        l_pair.sort(reverse=True)
        if len(l_pair) > 0:
            ls_out.append(f"Correlations |r| >= {CORRELATION_LIMIT:}:")
            for _, value, ind_1, ind_2 in l_pair[:20]:
                ls_out.append(
                    f"{format_dictionary_name(names[ind_1]):} - "
                    f"{format_dictionary_name(names[ind_2]):}: {value:.2f}")
        else:
            ls_out.append(f"No correlations with |r| >= {CORRELATION_LIMIT:}.")
    return "\n".join(ls_out)


def tool_get_help(cryspy_object, query: str) -> str:
    return get_help(query)


N_MAX_SUMMARY_LINE = 300  # characters of the values of a category in the summary
N_MAX_SUMMARY_TEXT = 40  # longer texts (descriptions) are left out of the summary
N_MAX_SUMMARY_LABELS = 12  # labels of the rows of a loop shown in the summary
N_MAX_SUMMARY_ROWS = 4  # a loop with so few rows is shown with the values of its rows


def form_values_text(item) -> str:
    """'attribute value, ...' of the attributes an item has (texts longer
    than N_MAX_SUMMARY_TEXT, as descriptions, left out)."""
    ls_value = []
    for attribute in item.ATTR_NAMES:
        if not item.is_attribute(attribute):
            continue
        value = getattr(item, attribute)
        s_value = f"{value:g}" if isinstance(value, float) else str(value)
        if len(s_value) <= N_MAX_SUMMARY_TEXT:
            ls_value.append(f"{attribute:} {s_value:}")
    return ", ".join(ls_value)


def shorten_summary_line(text: str) -> str:
    if len(text) > N_MAX_SUMMARY_LINE:
        text = text[:max(text.rfind(", ", 0, N_MAX_SUMMARY_LINE), text.rfind("; ", 0, N_MAX_SUMMARY_LINE))] + ", ..."
    return text


def describe_category_values(category) -> str:
    """One line of a category of a data block in the summary: the values of
    an item (setup: wavelength 2.369, temperature 1.8, ...: the conditions
    of an experiment, the cell, the space group), the values of the rows
    of a short loop (propagation vectors, symmetry operations) or the
    number of rows of a longer loop with their keys (ATTR_INDEX of the
    loop). It is the same for every category: no name of a category is
    known here."""
    name = category.get_name()
    if isinstance(category, LoopN):
        n_row = len(category.items)
        if 0 < n_row <= N_MAX_SUMMARY_ROWS:
            return shorten_summary_line(f"{name:}: {n_row:} rows: " + "; ".join(
                form_values_text(row) for row in category.items))
        # the key of the rows (ATTR_INDEX: label, id, ...) of any loop
        attr_index = getattr(category, "ATTR_INDEX", None)
        l_label = [] if attr_index is None else [
            str(getattr(row, attr_index)) for row in category.items if row.is_attribute(attr_index)]
        s_label = ""
        if l_label:
            s_more = ", ..." if len(l_label) > N_MAX_SUMMARY_LABELS else ""
            s_label = f" ({', '.join(l_label[:N_MAX_SUMMARY_LABELS]):}{s_more:})"
        return f"{name:}: {n_row:} rows{s_label:}"
    text = form_values_text(category)
    return shorten_summary_line(f"{name:}: {text:}" if text else name)


def describe_crystal_symmetry(crystal) -> str:
    """Which symmetry the crystal has now: a magnetic superspace group (with
    propagation vectors), a magnetic space group (mcif) or a space group;
    parent_space_group is the paramagnetic group it comes from."""
    s_parent = " (parent_space_group is the paramagnetic group it comes from, not the symmetry now)" \
        if crystal.is_attribute("parent_space_group") else ""
    if crystal.is_attribute("space_group_symop_magn_ssg_operation"):
        n_k = len(crystal.cell_wave_vector.items) if crystal.is_attribute("cell_wave_vector") else 0
        return (f"symmetry of the crystal: a magnetic superspace group with {n_k:} propagation "
                f"vectors (space_group_symop_magn_ssg_operation, cell_wave_vector){s_parent:}")
    if crystal.is_attribute("space_group_symop_magn_operation"):
        return f"symmetry of the crystal: a magnetic space group (space_group_symop_magn_operation){s_parent:}"
    if crystal.is_attribute("space_group"):
        return "symmetry of the crystal: the space group (no magnetic structure)"
    return ""


def take_data_classes() -> list[type]:
    from cryspy.io.cryspy_objects import L_DATA_CLASS
    return list(L_DATA_CLASS)


def form_unknown_blocks_note(cryspy_object) -> str:
    """Why the data blocks of no known type of the object are none of the
    data classes (explain_unknown_data_block); "" when there are none."""
    if not isinstance(cryspy_object, GlobalN):
        return ""
    l_data_class = take_data_classes()
    ls_out = [f"'{item.get_name():}': {s_reason:}" for item in take_visible_items(cryspy_object)
              if isinstance(item, DataN) and (s_reason := explain_unknown_data_block(item, l_data_class))]
    if not ls_out:
        return ""
    return "Data blocks of no known type (the procedures of a type do not see them): " + "; ".join(ls_out) + "."


def tool_summarize_object(cryspy_object) -> str:
    ls_out = []
    if isinstance(cryspy_object, GlobalN):
        l_item = take_visible_items(cryspy_object)
    else:
        l_item = [cryspy_object]
    d_kind = experiments.take_object_kinds(cryspy_object) if isinstance(cryspy_object, GlobalN) else {}
    for item in l_item:
        if isinstance(item, DataN):
            ls_out.append(f"data block, path '{item.get_name():}' (class {type(item).__name__:}, "
                          f"data name '{item.data_name:}'):")
            s_unknown = explain_unknown_data_block(item, take_data_classes())
            if s_unknown:
                ls_out.append(f"  not a known type of data block, the procedures of its type do not see it: "
                              f"{s_unknown:}")
            ls_out.extend(f"  {line:}" for line in map(describe_category_values,
                                                       take_visible_items(item)))
            if isinstance(item, Crystal) and describe_crystal_symmetry(item):
                ls_out.append(f"  {describe_crystal_symmetry(item):}")
            if isinstance(cryspy_object, GlobalN) and isinstance(item, experiments.EXPERIMENT_CLASSES):
                s_missing = experiments.describe_phases_without_crystal(cryspy_object, item)
                if s_missing:
                    ls_out.append("  " + s_missing.replace("\n- ", "\n  "))
            l_kind = d_kind.get(str(item.data_name), [])
            if l_kind:
                ls_out[-1] += f"\n  kinds of the experiment: {', '.join(l_kind):}"
            if "satellites" in l_kind and "nuclear" in l_kind:
                ls_out[-1] += ("\n  its reflections with fractional indices are satellites of a "
                               "propagation vector k: the crystal has no magnetic structure with k "
                               "and gives them no intensity")
        else:
            ls_out.append(f"item {item.get_name():}")
    if len(ls_out) == 0:
        ls_out.append("The object is empty.")
    l_record = take_parameter_records(cryspy_object)
    n_refined = sum(1 for record in l_record if record.flag_refinement)
    ls_out.append(f"Refinable parameters: {len(l_record):}, "
                  f"marked for refinement: {n_refined:}.")
    ls_out.append(PATH_RULE)
    return "\n".join(ls_out)


def form_no_match_error(cryspy_object, pattern: str) -> str:
    """Error text with the names the model can use in the next call."""
    l_unset = find_unset_parameter_paths(cryspy_object, pattern) if pattern.strip() else []
    if l_unset:
        return (f"Error: no parameters match '{pattern:}': {form_path_list(l_unset):} "
                f"{'is' if len(l_unset) == 1 else 'are'} not set yet (optional, absent from the file). Give a "
                f"start value first (set_attribute {l_unset[0]:} 0, or a better one), then refine_parameters.")
    l_name = suggest_parameter_names(cryspy_object, pattern)
    s_name = ", ".join(l_name) if len(l_name) > 0 else "none"
    s_explanation = explain_value_words(pattern)
    if s_explanation == "":
        # '_' stays in a word: 'a' of 'length_a' is not the value 'A'
        l_word = [word for word in re.split(r"[^A-Za-z0-9_+\-]+", pattern) if word != ""]
        s_explanation = " ".join(dict.fromkeys(
            explain_allowed_value(word) for word in l_word if explain_allowed_value(word)))
    s_explanation = f" {s_explanation:}" if s_explanation else ""
    return (f"Error: no parameters match '{pattern:}'.{s_explanation:} Parameters of this "
            f"object look like: {s_name:}.")


def tool_list_parameters(cryspy_object, pattern: str = "",
                         refined_only: bool = False) -> str:
    l_record = find_parameter_records(
        cryspy_object, pattern, flag_refined_only=refined_only)
    if len(l_record) == 0:
        if not refined_only or len(find_parameter_records(
                cryspy_object, pattern)) == 0:
            return form_no_match_error(cryspy_object, pattern)
        if pattern.strip() == "":
            return "No parameters are marked for refinement."
        return "No parameters matching the pattern are marked for refinement."
    ls_out = ["path | value | sigma | refined | constrained"]
    for record in l_record[:MAX_PARAMETERS_IN_LIST]:
        ls_out.append(
            f"{record.path:} | {format_value(record.value):} | "
            f"{format_value(record.sigma):} | {record.flag_refinement:} | "
            f"{record.flag_constraint:}")
    if len(l_record) > MAX_PARAMETERS_IN_LIST:
        ls_out.append(f"... {len(l_record) - MAX_PARAMETERS_IN_LIST:} more, "
                      "give a narrower pattern.")
    return "\n".join(ls_out)


def tool_refine_parameters(cryspy_object, pattern: str) -> str:
    if pattern.strip() == "":
        return "Error: give a pattern of the parameters to refine."
    l_record = find_parameter_records(cryspy_object, pattern)
    if len(l_record) == 0:
        return form_no_match_error(cryspy_object, pattern)
    l_free, l_constrained = [], []
    for record in l_record:
        if record.set_refinement(True):
            l_free.append(record.path)
        else:
            l_constrained.append(record.path)
    ls_out = []
    if len(l_free) > 0:
        ls_out.append("Marked for refinement:\n" + "\n".join(l_free))
    if len(l_constrained) > 0:
        ls_out.append("Not refinable because of constraints:\n"
                      + "\n".join(l_constrained))
    if len(l_free) == 0:
        ls_out.insert(0, "Error: none of the matching parameters can be "
                         "refined.")
    s_warning = warn_wavelength_with_cell(cryspy_object)
    if s_warning:
        ls_out.append(s_warning)
    return "\n".join(ls_out)


def warn_wavelength_with_cell(cryspy_object) -> str:
    """A warning when a wavelength and a cell length are both refined: 2theta
    of a reflection depends on their ratio only, so they correlate fully;
    "" otherwise."""
    l_path = [record.path for record in find_parameter_records(cryspy_object, "", flag_refined_only=True)]
    l_wavelength = [path for path in l_path if path.endswith(".wavelength")]
    if not (l_wavelength and any(".cell.length_" in path for path in l_path)):
        return ""
    return (f"Warning: the wavelength ({', '.join(l_wavelength)}) and the cell lengths are refined together: "
            "2theta of a reflection depends on their ratio only, so they correlate fully and cannot be refined "
            "at once. Refine the cell with a known wavelength, or the wavelength with the known cell of a "
            "standard; fix one of them (fix_parameters).")


def tool_fix_parameters(cryspy_object, pattern: str = "") -> str:
    if pattern.strip() in ("", "*", "all"):
        l_record = find_parameter_records(
            cryspy_object, "", flag_refined_only=True)
        n_variable = len(cryspy_object.get_variable_names())
        # also the refined parameters without a path (e.g. of nested loops)
        cryspy_object.fix_variables()
        if n_variable == 0:
            return "No parameters were marked for refinement: all are fixed."
        ls_out = [f"All {n_variable:} refined parameters are fixed now."]
        ls_out.extend(record.path for record in l_record)
        return "\n".join(ls_out)
    l_match = find_parameter_records(cryspy_object, pattern)
    if len(l_match) == 0:
        return form_no_match_error(cryspy_object, pattern)
    l_record = [record for record in l_match if record.flag_refinement]
    for record in l_record:
        record.set_refinement(False)
    if len(l_record) == 0:
        return (f"The {len(l_match):} parameters matching '{pattern:}' "
                "were not refined: nothing to fix.")
    return "Fixed:\n" + "\n".join(record.path for record in l_record)


# a start value is a guess: the fit is judged only after it is refined
START_VALUE_FIRST = ("A start value is a guess: refine these parameters first, before other ones are "
                     "added, and judge the fit after it.")


def set_zero_parameters(cryspy_object, path: str, value: float) -> str:
    """Start values: every free parameter matching the pattern that is zero
    gets the value; the others keep theirs."""
    l_record = [record for record in find_parameter_records(cryspy_object, path)
                if not record.flag_constraint]
    if len(l_record) == 0:
        return form_no_match_error(cryspy_object, path)
    l_set = [record for record in l_record if record.value == 0.]
    for record in l_set:
        record.set_value(value)
    s_kept = (f"; {len(l_record) - len(l_set):} non-zero values kept"
              if len(l_set) < len(l_record) else "")
    if len(l_set) == 0:
        return f"No parameter matching '{path:}' is zero: all {len(l_record):} values are kept."
    return (f"Start value {format_value(value):} set for {len(l_set):} parameters "
            f"({', '.join(record.path for record in l_set[:10])}){s_kept:}. {START_VALUE_FIRST:}")


def tool_set_parameter(cryspy_object, path: str, value: float, if_zero: bool = False) -> str:
    if if_zero:
        return set_zero_parameters(cryspy_object, path, value)
    record = take_parameter_record(cryspy_object, path)
    if record is None:
        l_record = find_parameter_records(cryspy_object, path)
        if len(l_record) == 1:
            record = l_record[0]
        elif len(l_record) > 1:
            return ("Error: the path is ambiguous, give one of:\n"
                    + "\n".join(record.path for record in l_record[:20]))
        else:
            return form_no_match_error(cryspy_object, path)
    if record.flag_constraint:
        return (f"Error: {record.path:} is constrained by symmetry and "
                "cannot be set.")
    old_value = record.value
    record.set_value(value)
    return (f"{record.path:}: {format_value(old_value):} -> "
            f"{format_value(record.value):}. If it is a start value, {START_VALUE_FIRST[0].lower():}"
            f"{START_VALUE_FIRST[1:]:}")


def parse_mark_paths(parameters: str) -> dict[str, str]:
    """'x=path_1, y=path_2' (or 'x: path_1; y: path_2') -> {'x': path_1, ...}."""
    d_mark_path = {}
    for part in re.split(r"\s*[,;\n]\s*", parameters.strip()):
        if part == "":
            continue
        l_mark_path = re.split(r"\s*[=:]\s*", part, maxsplit=1)
        if len(l_mark_path) != 2:
            raise ValueError(f"'{part:}' is not 'mark=path'")
        d_mark_path[l_mark_path[0]] = l_mark_path[1]
    return d_mark_path


def tool_list_constraints(cryspy_object) -> str:
    l_expression = take_constraints(cryspy_object)
    l_marked = [d_par for d_par in take_marked_parameters(cryspy_object) if d_par["mark"] != ""]
    ls_out = ["Constraints:"] + [f"  {expression:}" for expression in l_expression]
    if len(l_expression) == 0:
        ls_out = ["No constraints."]
    if len(l_marked) > 0:
        ls_out.append("Marked parameters:")
        ls_out.extend(f"  {d_par['mark']:} = {d_par['path']:} ({format_value(d_par['value']):})"
                      for d_par in l_marked)
    return "\n".join(ls_out)


def tool_add_constraint(cryspy_object, expression: str, parameters: str = "",
                        sigma: float | None = None) -> str:
    try:
        d_mark_path = parse_mark_paths(parameters)
        item = add_constraint(cryspy_object, expression, d_mark_path, sigma=sigma)
    except ValueError as error:
        return f"Error: {error:}"
    return f"Constraint {item.id:} added: {item.expression:}\n" + tool_list_constraints(cryspy_object)


def calculate_object(cryspy_object, flag_matching: bool = False) -> dict:
    """The calculation of the object at the present parameters: a profile
    matching (free intensities) of all the powder patterns (pd, tof, pd2d) when
    flag_matching, otherwise of those whose crystals have no atoms yet
    (their intensities cannot be calculated), the model for the others."""
    from cryspy.refinement.rhochi import calc_profile_matching, rhochi_no_refinement
    l_without_peaks = experiments.take_experiments_without_peaks(cryspy_object)
    if flag_matching or l_without_peaks:
        return calc_profile_matching(cryspy_object, None if flag_matching else l_without_peaks)
    return rhochi_no_refinement(cryspy_object)


def tool_calculate(cryspy_object, flag_model_change: bool = False) -> dict:
    """flag_model_change: the model was changed on purpose before the
    calculation (set_chi_type): a worse chi_sq/n is expected, the next
    refinement is compared with this calculation."""
    history = take_history(cryspy_object)
    result = calculate_object(cryspy_object)
    # experiments without atoms are matched: their chi_sq is of a profile matching
    fit = FIT_PROFILE_MATCHING if experiments.take_experiments_without_peaks(cryspy_object) else FIT_MODEL
    d_metrics = form_metrics(result, cryspy_object, d_previous=history.d_metrics,
                             flag_model_change=flag_model_change, fit=fit)
    keep_checkpoint(cryspy_object, d_metrics)
    text = form_calculation_text("Calculation finished.", result, cryspy_object, d_metrics,
                                 flag_undo_hint=False, flag_refined=False)
    for name in experiments.take_experiments_without_peaks(cryspy_object):
        text += f"\nNote: {name}: {experiments.NO_PEAKS_TEXT}"
    if flag_model_change:
        text += ("\nThe model is changed, not refined: the change of chi_sq/n comes from the change; "
                 "do not undo it. Refine the parameters of the new model next.")
    return {"text": text, "metrics": d_metrics}


def form_calculation_text(title: str, result: dict, cryspy_object, d_metrics: dict,
                          flag_undo_hint: bool = True, flag_refined: bool = True) -> str:
    """flag_undo_hint: the warnings of a refinement say that undo_refinement
    returns the parameters before it; a calculation has none to return.
    flag_refined: see format_rhochi_result."""
    # the change of chi_sq/n, R_F2 and the warnings first: a long table of parameters may be cut
    ls_out = [title, format_metrics(d_metrics, flag_undo_hint=flag_undo_hint),
              format_rhochi_result(result, cryspy_object, flag_refined=flag_refined)]
    return "\n".join(line for line in ls_out if line != "")


# parameters proposed when the user asks to refine with nothing marked
L_REFINE_PROPOSALS = ("scale", "background", "cell", "fract", "b_iso")


def take_refine_proposals(cryspy_object) -> list[str]:
    """Patterns of L_REFINE_PROPOSALS that match parameters of the object."""
    return [pattern for pattern in L_REFINE_PROPOSALS
            if len(find_parameter_records(cryspy_object, pattern)) > 0]


# tools that fit the pattern: a guessed background is defined from the measured pattern first
BACKGROUND_FIRST_TOOLS = ("refine", "profile_matching", "refine_one_by_one")
KEEP_BACKGROUND_PARAMETER = {
    "type": "boolean", "description": (
        "Keep a background of a constant or two points at most as it is (false by default: it is "
        "first defined from the measured pattern, a step that does not depend on the model).")}


def define_background_first(cryspy_object, name: str, kwargs: dict) -> str:
    """The background of the 1D powder patterns is defined from the
    measured pattern (define_guessed_backgrounds) before a tool of
    BACKGROUND_FIRST_TOOLS when it is a guess and the argument
    keep_background (taken out of kwargs) is not true: the background does
    not depend on the model, a Rietveld refinement and a profile matching
    need it alike. The text of the step, or ''. Before the snapshot:
    undo_refinement keeps the points (the snapshot holds values, not the
    points of a loop)."""
    if name not in BACKGROUND_FIRST_TOOLS or kwargs.pop("keep_background", False):
        return ""
    ls_background = experiments.define_guessed_backgrounds(cryspy_object)
    if not ls_background:
        return ""
    return ("Background defined before the fit (it does not depend on the model; undo_refinement keeps it, "
            "keep_background true skips this step):\n" + "\n".join(ls_background))


def tool_refine(cryspy_object, parameters: str = "", *, progress: Callable | None = None) -> dict:
    """Refinement of the marked parameters. When nothing is marked the
    user is asked which parameters to refine (options as buttons) and
    they are marked first. progress(info) is called after every iteration
    (see rhochi_rietveld_refinement); returning False stops it."""
    from cryspy.refinement.rhochi import rhochi_rietveld_refinement
    l_without_peaks = experiments.take_experiments_without_peaks(cryspy_object)
    if l_without_peaks:
        return {"text": f"Error: no Rietveld refinement: {', '.join(l_without_peaks)}: {experiments.NO_PEAKS_TEXT}"}
    s_marked = ""
    if len(cryspy_object.get_variable_names()) == 0:
        if parameters.strip() == "":
            l_option = take_refine_proposals(cryspy_object)
            if len(l_option) == 0:
                return {"text": "Error: no parameters are marked for refinement. "
                                "Use refine_parameters first."}
            raise ArgumentsNeeded([{
                "name": "parameters", "type": "string",
                "question": "No parameters are marked for refinement. Which ones to refine?",
                "options": l_option[:MAX_USER_OPTIONS],
                "hint": "a pattern of the parameter paths, e.g. 'scale' or 'atom_site.fract'"}],
                "Nothing is marked for refinement.")
        s_marked = tool_refine_parameters(cryspy_object, parameters)
        if s_marked.startswith("Error"):
            return {"text": s_marked}
    result = run_refinement_with_history(
        cryspy_object, lambda callback: rhochi_rietveld_refinement(cryspy_object, callback=callback),
        progress=progress, s_marked=s_marked)
    take_history(cryspy_object).matching_mode = ""
    return result


MODEL_CHANGE_TOLERANCE = 1e-6  # relative change of chi_sq/n taken as the same model


def take_start_metrics(d_start: dict, d_previous: dict | None, fit: str = FIT_MODEL) -> tuple[dict, str]:
    """(the metrics a refinement of the model is compared with, a note or
    ''): the previous calculation when the model at the start of the
    refinement gives its chi_sq/n, otherwise the start (labeled
    START_OF_REFINEMENT). A small model set three parameters back by hand
    after a refinement; the next refinement improved the fit but was
    compared with the refinement before and undone as "worse"."""
    d_start = dict(d_start, label=START_OF_REFINEMENT)
    if d_previous is None or not is_same_fit(d_previous, fit) or "chi_sq_per_n" not in d_previous:
        return d_start, ""
    change = calc_change(d_start.get("chi_sq_per_n", math.nan), d_previous["chi_sq_per_n"])
    if change is not None and abs(change) <= MODEL_CHANGE_TOLERANCE:
        return d_previous, ""
    return d_start, (f"The model was changed after the previous calculation (set_parameter, ...): chi_sq/n "
                     f"{d_previous['chi_sq_per_n']:.5g} then, {d_start.get('chi_sq_per_n', math.nan):.5g} at the "
                     "start of this refinement, which this refinement is compared with.")


def form_profile_after_matching_note(l_path: list[str]) -> list[str]:
    """A note when the first refinement of the model after a profile
    matching refines the parameters of the profile still marked by it
    together with those of the intensities: the intensities of the model
    are not right yet and pull the profile (a small model got negative U, V
    and background so)."""
    l_profile = [path for path in l_path if is_profile_parameter(path)]
    if not l_profile or len(l_profile) == len(l_path):
        return []
    return [f"The parameters of the profile marked by the profile matching were refined with those of the "
            f"intensities ({len(l_profile):}: {form_path_list(l_profile):}): the intensities of the model "
            "are not right yet and can pull the peak width and the background. Refine the intensities with "
            "the profile fixed (fix_parameters, then refine_parameters of the scale, ...) when this step "
            "gives unphysical values."]


def run_refinement_with_history(cryspy_object, run_refinement: Callable, *,
                                progress: Callable | None = None, s_marked: str = "",
                                s_title: str = "Refinement finished.", fit: str = FIT_MODEL) -> dict:
    """Refinement run_refinement(callback) of the object with a snapshot for
    undo_refinement and the metrics compared with the previous calculation;
    fit: FIT_MODEL or FIT_PROFILE_MATCHING. A refinement of the model is
    compared with the model at its start values when the previous
    calculation is of a profile matching (not comparable) or of another
    model (changed since by set_parameter, ...; see take_start_metrics)."""
    from cryspy.refinement.rhochi import rhochi_no_refinement
    history = take_history(cryspy_object)
    d_previous = history.d_metrics
    flag_start = fit == FIT_MODEL and not is_same_fit(d_previous, fit)
    l_note = []
    if fit == FIT_MODEL:
        d_start = form_metrics(rhochi_no_refinement(cryspy_object), cryspy_object)
        d_previous, s_changed = take_start_metrics(d_start, history.d_metrics)
        if s_changed:
            l_note.append(s_changed)
    d_last = {}  # the last iteration of the minimizer: chi_sq and the number of points
    l_value_before = [(record.path, record.value) for record in take_parameter_records(cryspy_object)
                      if record.flag_refinement]

    def callback(info: dict):
        d_last.update(info)
        if progress is not None:
            return progress(info)
        return None

    keep_snapshot(cryspy_object)
    try:
        result = run_refinement(callback)
    except Exception:
        history.l_snapshot.pop()  # nothing is changed: nothing to undo
        raise
    result = take_numerical_correlation(cryspy_object, result)
    history.l_value_refined = take_values(cryspy_object)
    d_metrics = form_metrics(result, cryspy_object, n_point=d_last.get("n_point"),
                             d_previous=d_previous, d_value_before=dict(l_value_before), fit=fit)
    if flag_start:
        add_other_fit(d_metrics, history.d_metrics)
    if "n_point" in d_metrics:
        result = dict(result, n_point=d_metrics["n_point"])
    l_stuck = find_stuck_at_zero(l_value_before, cryspy_object)
    if l_stuck:
        l_note.append(
            "These parameters stayed exactly 0: at 0 their effect and its gradient vanish "
            "(extinction radius and mosaicity, magnetic moments), so the refinement cannot move "
            "them; set a start value first (set_parameter, e.g. radius 30, mosaicity 60, "
            "moment 1): " + ", ".join(l_stuck[:10]) + ".")
    if flag_start and not is_same_fit(history.d_metrics, FIT_MODEL):
        l_note.extend(form_profile_after_matching_note([path for path, _ in l_value_before]))
    if l_note:
        d_metrics["notes"] = l_note
    keep_checkpoint(cryspy_object, d_metrics)
    if result.get("stopped", False):
        s_title = "Refinement stopped by the user."
    text = form_calculation_text(s_title, result, cryspy_object, d_metrics)
    if s_marked != "":
        text = f"{s_marked:}\n{text:}"
    return {"text": text, "metrics": d_metrics}


# the zero shift of the angle (pd, pd2d) and of the time of flight
ZERO_SHIFT_SUFFIXES = (".setup.offset_ttheta", ".tof_parameters.zero")


def form_positions_not_refined_note(cryspy_object) -> str:
    """A note on the parameters of the peak positions of the powder
    patterns never refined (not marked, sigma 0): the cell lengths of their
    crystals and the zero shift, or ''. A cell from the indexing has
    sigma 0; a small model ran the profile matching with the background
    alone and kept the cell of the indexing to the end."""
    s_crystal = {crystal.get_name() for block in experiments.take_powder_experiments(cryspy_object)
                 for crystal in experiments.take_experiment_crystals(cryspy_object, block)}
    l_path = [record.path for record in take_parameter_records(cryspy_object)
              if not record.flag_refinement and not record.flag_constraint and not record.sigma
              and ((record.path.split(".")[0] in s_crystal and ".cell.length_" in record.path)
                   or record.path.endswith(ZERO_SHIFT_SUFFIXES))]
    if not l_path:
        return ""
    return (f"Not refined yet (sigma 0, not marked): {form_path_list(l_path):}. They place the peaks: refine them "
            "in the profile matching (refine_parameters, e.g. 'cell.length' and 'offset_ttheta') before the "
            "peak shape.")


def tool_profile_matching(cryspy_object, fixed_intensities: bool = False, *,
                          progress: Callable | None = None) -> dict:
    """Profile matching (rhochi_profile_matching) of the powder patterns
    with the marked parameters; with nothing marked only the intensities
    are fitted."""
    from cryspy.refinement.rhochi import rhochi_profile_matching
    if fixed_intensities:
        s_title = "Profile matching with the fixed intensities of pd_peak finished."
    else:
        s_title = "Profile matching finished: the intensities (>= 0) are written to pd_peak."
    d_procedure: dict = {}
    try:
        result = run_refinement_with_history(
            cryspy_object,
            lambda callback: d_procedure.setdefault("result", rhochi_profile_matching(
                cryspy_object, fixed_intensities=fixed_intensities, callback=callback)),
            progress=progress, s_title=s_title, fit=FIT_PROFILE_MATCHING)
    except ValueError as error:
        return {"text": f"Error: {error:}"}
    take_history(cryspy_object).matching_mode = "fixed_intensities" if fixed_intensities else "refine_intensities"
    take_history(cryspy_object).flag_profile_matched = True
    for s_note in (form_background_kept_note(d_procedure.get("result", {})),
                   form_positions_not_refined_note(cryspy_object)):
        if s_note:
            result["text"] += f"\n{s_note:}"
    result["text"] += (
        "\nThe intensities are not calculated from the structure: the misfit tells about the peak positions, "
        "widths, asymmetry and the background only (diagnose_fit with profile_matching true). The tools "
        "'refine' and 'calculate' return to the Rietveld model when the crystals have atoms.")
    return result


def form_background_kept_note(result: dict) -> str:
    """The marked background points the profile matching kept
    (rhochi_profile_matching, "background_not_refined"), or ''."""
    d_kept = result.get("background_not_refined") or {}
    if len(d_kept) == 0:
        return ""
    s_points = "; ".join(f"{name:} at {', '.join(f'{value:.2f}' for value in values)}°"
                         for name, values in d_kept.items())
    return (f"Background points kept, not refined: {s_points:}. The free intensities of the overlapping "
            "peaks make up their background (a lower background, higher intensities), so the profile "
            "matching does not determine them; they keep their values (from the measured pattern: "
            "adapt_background_points) and stay marked for the Rietveld refinement.")


MULTISTART_MAX_PARAMETER_LINES = 15


def form_multistart_lines(d_multistart: dict, l_value_before: list) -> list[str]:
    """Lines of refine_multistart: the minima, the parameters changed by
    the deeper minimum, the estimate of the number of minima, the verdict."""
    l_minimum = d_multistart["minima"]
    chi_sq_first = d_multistart["chi_sq_first"] / d_multistart["n_point"]
    ls_out = [f"Multistart: chi_sq at {d_multistart['n_start']:} quasi-random start values, "
              f"{d_multistart['n_local']:} refinements (the first from the present values), "
              f"{len(l_minimum):} distinct minima (chi_sq/n, times found):"]
    for i_minimum, d_minimum in enumerate(l_minimum[:MAX_STEP_LINES]):
        s_first = " (the usual refinement)" if abs(d_minimum["chi_sq_per_n"] - chi_sq_first) <= \
            1e-9 * max(chi_sq_first, 1.) else ""
        s_kept = " <- kept" if i_minimum == 0 else ""
        ls_out.append(f"{i_minimum + 1:}. {d_minimum['chi_sq_per_n']:.5g}, found {d_minimum['n_found']:}"
                      f"{s_first:}{s_kept:}")
    d_before = dict(l_value_before)
    if d_multistart["deeper"]:
        ls_change = []
        for path, value in zip(d_multistart["parameter_path"], l_minimum[0]["parameter_values"]):
            value_before = d_before.get(path)
            if value_before is not None and not math.isclose(float(value_before), value, rel_tol=1e-3,
                                                             abs_tol=1e-6):
                ls_change.append(f"{path:}: {format_value(float(value_before)):} -> {format_value(value):}")
        ls_out.append(f"A deeper minimum is found and kept (chi_sq/n {chi_sq_first:.5g} -> "
                      f"{l_minimum[0]['chi_sq_per_n']:.5g}): the usual refinement stopped in a local minimum. "
                      "Changed parameters:")
        ls_out.extend(ls_change[:MULTISTART_MAX_PARAMETER_LINES])
        if len(ls_change) > MULTISTART_MAX_PARAMETER_LINES:
            ls_out.append(f"... {len(ls_change) - MULTISTART_MAX_PARAMETER_LINES:} more.")
    else:
        ls_out.append("No deeper minimum: the usual refinement is at the deepest minimum found. A large chi_sq/n "
                      "then comes from the model (a missing parameter or category, a wrong model) or from the "
                      "errors of the data, not from the start values.")
    n_estimate = d_multistart["n_minima_estimate"]
    if math.isfinite(n_estimate):
        ls_out.append(f"Estimated number of minima in the searched range: {n_estimate:.3g} "
                      "(Boender, Rinnooy Kan); more than found means that more starts may find others.")
    else:
        ls_out.append("Too few refinements to estimate the number of minima (n_local larger gives more).")
    return ls_out


def tool_refine_multistart(cryspy_object, n_start: int = 64, n_local: int = 4,
                           profile_matching: bool | None = None, *,
                           progress: Callable | None = None) -> dict:
    """rhochi_multistart of the marked parameters with a report; by
    default the fit of the last refinement (a profile matching or the
    Rietveld refinement), as refine_one_by_one."""
    from cryspy.refinement.multistart import rhochi_multistart
    if len(cryspy_object.get_variable_names()) == 0:
        return {"text": "Error: no parameters are marked for refinement: mark those to search over first "
                        "(refine_parameters)."}
    last_mode = take_last_matching_mode(cryspy_object)
    if profile_matching is None:
        matching_mode = last_mode
    else:
        matching_mode = (last_mode or "refine_intensities") if profile_matching else ""
    if matching_mode and not experiments.take_powder_experiments(cryspy_object):
        matching_mode = ""
    if not matching_mode:
        l_without_peaks = experiments.take_experiments_without_peaks(cryspy_object)
        if l_without_peaks:
            return {"text": f"Error: no Rietveld refinement: {', '.join(l_without_peaks)}: "
                            f"{experiments.NO_PEAKS_TEXT} (profile_matching true searches by profile matching)"}
    n_start = int(min(max(int(n_start), 8), 1024))
    n_local = int(min(max(int(n_local), 1), 50))
    l_value_before = [(record.path, record.value) for record in take_parameter_records(cryspy_object)
                      if record.flag_refinement]
    d_out = {}

    def run(callback):
        result = rhochi_multistart(cryspy_object, n_start, n_local, profile_matching=bool(matching_mode),
                                   fixed_intensities=matching_mode == "fixed_intensities", callback=callback)
        d_out.update(result["multistart"])
        return result
    fit = FIT_PROFILE_MATCHING if matching_mode else FIT_MODEL
    try:
        result = run_refinement_with_history(cryspy_object, run, progress=progress,
                                             s_title="Multistart finished.", fit=fit)
    except ValueError as error:
        return {"text": f"Error: {error:}"}
    history = take_history(cryspy_object)
    history.matching_mode = matching_mode
    history.l_value_multistart = take_values(cryspy_object)
    result["text"] += "\n" + "\n".join(form_multistart_lines(d_out, l_value_before))
    result["metrics"]["multistart"] = {key: d_out[key] for key in ("deeper", "n_local", "n_start",
                                                                   "n_minima_estimate")}
    return result


def format_step_value(d_step: dict) -> str:
    if d_step.get("sigma", 0.) not in (0., None):
        return f"{format_value(d_step['value']):} +- {format_value(d_step['sigma']):}"
    return format_value(d_step["value"])


# a longer selection reports the fixed parameters grouped by the reason
MAX_STEP_LINES = 30
MAX_PATHS_IN_LINE = 20


def form_path_list(l_path: list[str]) -> str:
    s_more = (f", ... {len(l_path) - MAX_PATHS_IN_LINE:} more" if len(l_path) > MAX_PATHS_IN_LINE else "")
    return ", ".join(l_path[:MAX_PATHS_IN_LINE]) + s_more


def form_step_lines(l_step: list[dict]) -> list[str]:
    """A line for every step; for many steps the kept ones and the fixed
    ones grouped by the reason (the text must fit the context of a model)."""
    if len(l_step) <= MAX_STEP_LINES:
        return [f"{d_step['path']:}: {d_step['decision']:} = {format_step_value(d_step):}, "
                f"{d_step['reason']:}" for d_step in l_step]
    ls_out = [f"{d_step['path']:}: kept = {format_step_value(d_step):}, p = {d_step.get('p_value', 0.):.2g}"
              for d_step in l_step if d_step["decision"] == "kept"]
    d_group: dict = {}
    for d_step in l_step:
        if d_step["decision"] != "kept":
            reason = d_step["reason"].split(" (")[0]
            d_group.setdefault(reason, []).append(d_step["path"])
    for reason, l_path in d_group.items():
        ls_out.append(f"Fixed, {reason:} ({len(l_path):}): {form_path_list(l_path):}")
    return ls_out


def take_last_matching_mode(cryspy_object) -> str:
    """The matching mode of the last calculation of the session: "" when it
    was of the model or there was none (Rietveld refinement), otherwise the
    intensities of the last profile matching ("refine_intensities" or
    "fixed_intensities"). The kind of fit of the calculation decides, not
    the last tool: calculate, diagnose_fit and undo_refinement calculate too."""
    if take_last_fit(cryspy_object) != FIT_PROFILE_MATCHING:
        return ""
    return take_history(cryspy_object).matching_mode or "refine_intensities"


def choose_one_by_one_mode(cryspy_object, l_free: list, profile_matching: bool | None,
                           last_mode: str) -> tuple[str, list[str], bool]:
    """(matching_mode of refine_one_by_one, the paths of the candidates that
    change only the intensities, True when these candidates turn the mode
    of the last refinement, a profile matching, into Rietveld). A profile
    matching does not see the intensities, so the parameters of the
    structure are judged by the Rietveld refinement unless profile_matching
    asks for it explicitly."""
    if profile_matching is None:
        matching_mode = last_mode
    elif profile_matching:
        matching_mode = last_mode or "refine_intensities"
    else:
        matching_mode = ""
    if matching_mode and not experiments.take_powder_experiments(cryspy_object):
        matching_mode = ""
    l_intensity = [record.path for record in l_free if not is_profile_parameter(record.path)]
    flag_rietveld = bool(matching_mode) and profile_matching is None and bool(l_intensity)
    return ("" if flag_rietveld else matching_mode), l_intensity, flag_rietveld


def form_one_by_one_mode_lines(matching_mode: str, l_intensity: list[str], flag_rietveld: bool) -> list[str]:
    """Lines of refine_one_by_one on how its steps were refined."""
    if flag_rietveld:
        return ["Every step is a Rietveld refinement although the last refinement was a profile matching: "
                "the candidates change the intensities, which a profile matching does not see "
                f"({form_path_list(l_intensity):})."]
    if not matching_mode:
        return []
    ls_out = ["Every step is a profile matching of the powder patterns ("
              + ("fixed intensities" if matching_mode == "fixed_intensities" else "free intensities")
              + "), as the last refinement; profile_matching false refines by the Rietveld method."]
    if l_intensity:
        ls_out.append("Warning: a profile matching does not depend on the intensities, so these candidates "
                      f"cannot change chi_sq/n: {form_path_list(l_intensity):}.")
    return ls_out


def tool_refine_one_by_one(cryspy_object, pattern: str, significance: float = SIGNIFICANCE,  # noqa: PLR0913
                           correlation_limit: float = ONE_BY_ONE_CORRELATION_LIMIT,
                           start_value: float | None = None,
                           rejected_value: float | None = None,
                           profile_matching: bool | None = None, *,
                           progress: Callable | None = None) -> dict:
    """refine_one_by_one with a report; undo_refinement returns the state
    before the whole selection. profile_matching: every step by a profile
    matching of the powder patterns (True) or by the Rietveld refinement
    (False); by default as the last refinement (tool profile_matching or
    refine)."""
    l_free = [record for record in find_parameter_records(cryspy_object, pattern)
              if not record.flag_constraint]
    if len(l_free) == 0:
        return {"text": form_no_match_error(cryspy_object, pattern)}
    flag_all = is_all_pattern(pattern)
    if flag_all and rejected_value is not None:
        return {"text": "Error: rejected_value with all parameters would set the cell, the positions, "
                        "the scale and every other parameter to it; give it only with the pattern of "
                        "the parameters for which this value means 'absent' (e.g. "
                        "'atom_site_moment' with 0), or call without rejected_value."}
    history = take_history(cryspy_object)
    matching_mode, l_intensity, flag_rietveld_by_candidates = choose_one_by_one_mode(
        cryspy_object, l_free, profile_matching, take_last_matching_mode(cryspy_object))
    l_value_before = [(record.path, record.value) for record in l_free]
    keep_snapshot(cryspy_object)
    try:
        d_out = refine_one_by_one(
            cryspy_object, pattern, significance=significance,
            correlation_limit=correlation_limit, start_value=start_value,
            rejected_value=rejected_value, progress=progress, matching_mode=matching_mode)
    except Exception:
        restore_snapshot(cryspy_object)
        raise
    result = d_out["result"]
    history.l_value_refined = take_values(cryspy_object)
    fit = FIT_PROFILE_MATCHING if matching_mode else FIT_MODEL
    d_previous = history.d_metrics
    flag_start = not is_same_fit(d_previous, fit)
    # the start of the steps is of the same fit and of the present model
    d_previous, s_changed = take_start_metrics(
        {"chi_sq_per_n": d_out["chi_sq_per_n_start"], "n_point": d_out["n_point"], "fit": fit},
        d_previous, fit)
    d_metrics = form_metrics(result, cryspy_object, n_point=d_out["n_point"],
                             d_previous=d_previous, d_value_before=dict(l_value_before), fit=fit)
    if flag_start:
        add_other_fit(d_metrics, history.d_metrics)
    if s_changed:
        d_metrics["notes"] = [*d_metrics.get("notes", []), s_changed]
    keep_checkpoint(cryspy_object, d_metrics)
    l_kept = [d_step for d_step in d_out["steps"] if d_step["decision"] == "kept"]
    n_nonzero = sum(1 for _, value in l_value_before if value != 0.)
    s_pattern = "all parameters" if flag_all else f"parameters matching '{pattern:}'"
    ls_out = [f"Refined one by one {len(d_out['steps']):} of {len(l_free):} {s_pattern:}: "
              f"{len(l_kept):} kept refined, {len(d_out['steps']) - len(l_kept):} fixed; "
              f"chi_sq/n {d_out['chi_sq_per_n_start']:.5g} -> {d_out['chi_sq_per_n']:.5g}."]
    if matching_mode or flag_rietveld_by_candidates:
        history.matching_mode = matching_mode
        history.flag_profile_matched = history.flag_profile_matched or bool(matching_mode)
    ls_out.extend(form_one_by_one_mode_lines(matching_mode, l_intensity, flag_rietveld_by_candidates))
    if d_out["stopped"]:
        ls_out.append("Stopped by the user: the parameters after the last step are not tried.")
    if len(d_out["unused"]) > 0:
        ls_out.append(f"Not tried, the refinement does not use them ({len(d_out['unused']):}): "
                      + form_path_list(d_out["unused"]))
    if rejected_value is None and n_nonzero > 0 and not flag_all:
        ls_out.append(f"{n_nonzero:} candidates were not 0 before and were tried from their values; "
                      "to compare every candidate with the model without it give rejected_value "
                      "(e.g. 0 for magnetic moments).")
    ls_out.extend(form_step_lines(d_out["steps"]))
    # its own line says what undo_refinement returns
    ls_out.append(form_calculation_text("Final model:", result, cryspy_object, d_metrics, flag_undo_hint=False))
    ls_out.append("undo_refinement returns all parameters to the state before this action.")
    return {"text": "\n".join(ls_out), "metrics": d_metrics, "steps": d_out["steps"]}


def tool_diagnose_fit(cryspy_object, experiment: str = "", profile_matching: bool | None = None) -> str:
    """The residuals of the calculated data of the last step, however they
    were calculated (a Rietveld refinement, a profile matching, a procedure
    of the user that writes pd_proc, ...): the data are calculated again
    only when there are none of this session, the object was changed since,
    or profile_matching asks for another kind of fit than the last one."""
    from cryspy.assistant.diagnostics import diagnose_object
    from cryspy.assistant.experiments import take_crystals
    fit_last = take_last_fit(cryspy_object)
    if profile_matching is None:
        fit = fit_last or FIT_MODEL
    else:
        fit = FIT_PROFILE_MATCHING if profile_matching else FIT_MODEL
    flag_matching = fit == FIT_PROFILE_MATCHING
    flag_missing = any(experiments.flag_experiment_without_crystal(cryspy_object, block)
                       for block in experiments.take_experiments(cryspy_object))
    s_data = ""
    # nothing is calculated while a phase has no crystal
    if take_crystals(cryspy_object) and not flag_missing:
        if fit == fit_last and is_data_current(cryspy_object):
            s_data = f"Diagnosed: the calculated data of the last step ({fit:}), not calculated again."
        else:
            s_reason = ("no calculation in this session" if fit_last is None else
                        f"a {fit:} is asked, the last step was a {fit_last:}" if fit != fit_last else
                        "the object was changed after the last calculation")
            s_data = calculate_for_diagnosis(cryspy_object, flag_matching, s_reason)
    text = diagnose_object(cryspy_object, experiment, flag_matching=flag_matching,
                           calculate=lambda: calculate_object(cryspy_object, flag_matching))
    s_local = describe_local_minimum_possible(cryspy_object)
    if s_local and not text.startswith("Error"):
        text += f"\n- LOCAL_MINIMUM_POSSIBLE: {s_local:}"
    return f"{s_data:}\n{text:}" if s_data else text


LOCAL_MINIMUM_MIN_CHI_SQ_PER_N = 2.  # below it the fit is good enough to leave the start values alone
LOCAL_MINIMUM_P_VALUE = 1e-3  # chi-squared test: a smaller p-value is not by chance


def describe_local_minimum_possible(cryspy_object) -> str:
    """A hint to refine_multistart when the last calculation fits worse than
    the errors allow (chi_sq/n > LOCAL_MINIMUM_MIN_CHI_SQ_PER_N and the
    chi-squared test of the marked parameters rejects the fit) at the
    values where a refinement of this session stopped, and no multistart
    was done at them; '' otherwise. The test
    alone cannot tell a local minimum from an incomplete model: the
    multistart does (no deeper minimum: the model)."""
    from cryspy.numerics.multistart import calc_chi_sq_p_value
    history = take_history(cryspy_object)
    d_metrics = history.d_metrics or {}
    n_parameter = len(cryspy_object.get_variable_names())
    chi_sq_per_n, n_point = d_metrics.get("chi_sq_per_n"), d_metrics.get("n_point")
    if n_parameter == 0 or chi_sq_per_n is None or not n_point or chi_sq_per_n <= LOCAL_MINIMUM_MIN_CHI_SQ_PER_N:
        return ""
    l_value = take_values(cryspy_object)
    # a local minimum is of a refinement: at its values and before a multistart there
    if history.l_value_refined != l_value or history.l_value_multistart == l_value:
        return ""
    p_value = calc_chi_sq_p_value(chi_sq_per_n * n_point, n_point, n_parameter)
    if p_value >= LOCAL_MINIMUM_P_VALUE:
        return ""
    return (f"chi_sq/n = {chi_sq_per_n:.4g} is not explained by the errors (chi-squared test, p = {p_value:.2g}): "
            f"the refinement of the {n_parameter:} marked parameters may have stopped in a local minimum, or the "
            "model misses something. refine_multistart searches for a deeper minimum from many start values "
            "(no deeper minimum: the model).")


def calculate_for_diagnosis(cryspy_object, flag_matching: bool, s_reason: str) -> str:
    """Calculate the object for diagnose_fit (a profile matching when
    flag_matching) and keep it as the last calculation; the line that says
    so."""
    history = take_history(cryspy_object)
    result = calculate_object(cryspy_object, flag_matching)
    flag_fitted = flag_matching or bool(experiments.take_experiments_without_peaks(cryspy_object))
    fit = FIT_PROFILE_MATCHING if flag_fitted else FIT_MODEL
    keep_checkpoint(cryspy_object, form_metrics(result, cryspy_object, d_previous=history.d_metrics, fit=fit))
    return f"Diagnosed: a {fit:} calculated at the present parameters ({s_reason:})."


MAX_SCAN_POINTS = 41


def tool_scan_parameter(cryspy_object, path: str, start: float, stop: float,
                        n_point: int = 21) -> dict:
    """chi_sq/n on a grid of values of one parameter; the best value is
    kept (undo_refinement returns the old one). A refinement finds only the
    nearest minimum: a zero shift or a cell parameter far from the truth,
    or a start value of the extinction, is found by the scan."""
    from cryspy.assistant.parameters import take_parameter_record
    from cryspy.refinement.rhochi import rhochi_no_refinement
    record = take_parameter_record(cryspy_object, path)
    if record is None:
        return {"text": form_no_match_error(cryspy_object, path)}
    n_point = int(min(max(int(n_point), 3), MAX_SCAN_POINTS))
    history = take_history(cryspy_object)
    keep_snapshot(cryspy_object)
    # the present value is a candidate too: the scan never makes the fit worse
    l_value = numpy.append(numpy.linspace(float(start), float(stop), n_point), float(record.value))
    l_chi_sq_per_n = []
    for value in l_value:
        record.set_value(value)
        result = rhochi_no_refinement(cryspy_object)
        l_chi_sq_per_n.append(result["chi_sq"] / max(result["n_point"], 1))
    chi_sq_per_n = numpy.array(l_chi_sq_per_n, dtype=float)
    chi_sq_per_n[~numpy.isfinite(chi_sq_per_n)] = numpy.inf
    i_best = int(numpy.argmin(chi_sq_per_n))
    record.set_value(l_value[i_best])
    result = rhochi_no_refinement(cryspy_object)
    d_metrics = form_metrics(result, cryspy_object, d_previous=history.d_metrics)
    keep_checkpoint(cryspy_object, d_metrics)
    l_index = sorted(set(numpy.linspace(0, n_point - 1, 7).round().astype(int)) | {i_best} - {n_point})
    ls_out = [f"Scan of {record.path:} from {l_value[0]:.6g} to {l_value[n_point - 1]:.6g} ({n_point:} values):",
              ", ".join(f"{l_value[i]:.6g}: {chi_sq_per_n[i]:.5g}" for i in l_index) + " (value: chi_sq/n)"]
    if i_best == n_point:
        ls_out.append(f"The present value {l_value[i_best]:.6g} (chi_sq/n = {chi_sq_per_n[i_best]:.5g}) "
                      "is better than every value of the scan: it is kept.")
    else:
        ls_out.append(f"Best value {l_value[i_best]:.6g} (chi_sq/n = {chi_sq_per_n[i_best]:.5g}) is set; "
                      "refine it next to find the exact minimum.")
    if i_best in (0, n_point - 1):
        ls_out.append("The best value is at the end of the range: scan a wider range in that direction.")
    s_metrics = format_metrics(d_metrics, flag_undo_hint=False)
    if s_metrics:
        ls_out.append(s_metrics)
    return {"text": "\n".join(ls_out), "metrics": d_metrics}


def tool_undo_refinement(cryspy_object) -> dict:
    snapshot = restore_snapshot(cryspy_object)
    if snapshot is None:
        return {"text": "Error: there is no refinement to undo."}
    # calculated again as the restored state was calculated (a profile matching or the model)
    fit = take_last_fit(cryspy_object) or FIT_MODEL
    result = calculate_object(cryspy_object, fit == FIT_PROFILE_MATCHING)
    d_metrics = form_metrics(result, cryspy_object, fit=fit)
    keep_checkpoint(cryspy_object, d_metrics)
    n_refined = sum(1 for _, flag in snapshot["flags"] if flag)
    text = (f"The parameters and their refinement flags are returned to the state before the "
            f"last refinement ({n_refined:} marked for refinement).\n"
            + format_rhochi_result(result, cryspy_object, flag_refined=False))
    s_metrics = format_metrics(d_metrics, flag_undo_hint=False)
    if s_metrics != "":
        text = f"{text:}\n{s_metrics:}"
    return {"text": text, "metrics": d_metrics}


def tool_list_recipes(cryspy_object) -> str:
    return ("Recipes (typical algorithms of analysis; get_recipe gives the steps):\n"
            + recipes_as_text())


def tool_get_recipe(cryspy_object, name: str) -> str:
    recipe = take_recipe(name)
    if recipe is None:
        return f"Error: recipe '{name:}' is not known. Known recipes:\n{recipes_as_text():}"
    return recipe.to_text()


def tool_use_recipe(cryspy_object, name: str) -> str:
    """The steps of a recipe used by a step of another recipe: they are
    done now, then the work goes on with the next step of that recipe."""
    recipe = take_recipe(name)
    if recipe is None:
        return f"Error: recipe '{name:}' is not known. Known recipes:\n{recipes_as_text():}"
    return (f"Do the steps of recipe {recipe.name:} now; after its last step go on with the "
            f"next step of the recipe that uses it.\n{recipe.to_text():}")


def take_suggested_recipes(cryspy_object) -> dict[str, list[str]]:
    """{name of the best recipe: names of the experiments it is for}."""
    d_name: dict = {}
    for name, l_kind in experiments.take_object_kinds(cryspy_object).items():
        l_recipe = suggest_recipes(l_kind)
        if l_recipe:
            d_name.setdefault(l_recipe[0].name, []).append(name)
    return d_name


# simulations proposed for crystals without experiments
L_SIMULATION_REQUESTS = (
    ("Simulate a powder pattern", "simulation_unpolarized_neutron_powder_diffraction"),
    ("Simulate single crystal intensities", "simulation_single_crystal"))


def suggest_assistant_requests(cryspy_object=None) -> list[dict]:
    """Requests proposed to the user as buttons, made from the object.

    The buttons are shown in an empty chat and after an answer; they are
    made from the object, not by a model.

    Parameters
    ----------
    cryspy_object : GlobalN, optional
        The object of the user; None: the requests without an object.

    Returns
    -------
    list of dict
        [{"label": text of the button, "request": what is sent when it is
        clicked}] with at most MAX_USER_OPTIONS items; requests starting
        with '@' are commands (a recipe or a tool) that run without a model.
    """
    l_request = []
    d_recipe = take_suggested_recipes(cryspy_object) if cryspy_object is not None else {}
    for recipe_name, l_name in d_recipe.items():
        recipe = take_recipe(recipe_name)
        s_title = recipe_name.replace("_", " ")
        s_title = s_title[0].upper() + s_title[1:]
        l_request.append({"label": f"{s_title:} ({', '.join(l_name):})",
                          "request": f"@{recipe.name if recipe else recipe_name:}"})
    l_crystal = [item for item in getattr(cryspy_object, "items", [])
                 if type(item).__name__ in ("Crystal", "MagCrystal")]
    if l_crystal and not d_recipe:
        for label, procedure in L_SIMULATION_REQUESTS:
            l_request.append({"label": label, "request": f"@run_procedure {procedure:}"})
    if cryspy_object is not None and len(getattr(cryspy_object, "items", [])) > 0:
        l_request.append({"label": "Summarize the data", "request": "@summarize_object"})
    else:
        l_request.append({"label": "Load a crystal structure from COD",
                          "request": "@add_crystal_from_cod"})
    l_request.append({"label": "What can you do?", "request": "What can you do?"})
    return l_request[:MAX_USER_OPTIONS]


def tool_suggest_recipes(cryspy_object) -> str:
    d_kind = experiments.take_object_kinds(cryspy_object)
    if len(d_kind) == 0:
        return "Error: the object has no experiments."
    ls_out = []
    for name, l_kind in d_kind.items():
        l_recipe = suggest_recipes(l_kind)
        s_recipe = ", ".join(recipe.name for recipe in l_recipe) if l_recipe else "no recipe"
        ls_out.append(f"{name:} ({', '.join(l_kind):}): {s_recipe:}")
    d_name = take_suggested_recipes(cryspy_object)
    if d_name:
        ls_out.append("Run: " + "; ".join(f"{recipe:} for {', '.join(l_name):}"
                                          for recipe, l_name in d_name.items())
                      + " (get_recipe gives the steps).")
    return "\n".join(ls_out)


def tool_get_recipe_guide(cryspy_object) -> str:
    return recipes.form_recipe_guide()


def tool_check_recipe_text(cryspy_object, text: str) -> str:
    return recipes.check_recipe_text(text)


def tool_save_recipe(cryspy_object, text: str, **answers) -> str:
    """Save a recipe of the user; replacing a recipe of the user is asked
    from the user (the answer comes as 'replace', never from the model's
    description of the tool)."""
    folder = recipes.take_user_recipe_folder()
    if folder is None:
        return "Error: the folder of the recipes of the user is not set; the recipe is not saved."
    s_check = recipes.check_recipe_text(text)
    if s_check.startswith("Error"):
        return f"{s_check:} The recipe is not saved."
    name = recipes.parse_recipe(text).name
    path = os.path.join(folder, f"{name:}{recipes.RECIPE_EXTENSION:}")
    if os.path.isfile(path):
        if "replace" not in answers:
            raise ArgumentsNeeded([{
                "name": "replace", "type": "boolean", "hint": "yes or no",
                "question": f"Replace your recipe {name:} in the CookBook by the new text?"}],
                f"Your CookBook has the recipe {name:} already ({path:}).")
        if not convert_argument(answers["replace"], {"type": "boolean"}):
            return (f"Error: the recipe {name:} is not saved: the user keeps the old one. "
                    "Give the recipe another name to save it.")
    path = recipes.save_user_recipe(text)
    return f"Recipe {name:} is saved: {path:}. The assistant uses it from the next request."


ANSWER_PREFIX = "answer_"
MAX_USER_QUESTIONS = 5
# answers of one question shown as buttons
MAX_USER_OPTIONS = 5


def take_option(answer, l_option: list[str]):
    """The option given by its number ('2'), else the answer itself."""
    text = str(answer).strip()
    if l_option and text.isdigit() and 1 <= int(text) <= len(l_option):
        return l_option[int(text) - 1]
    return text


def tool_ask_user(cryspy_object, question: str = "", questions: list[str] | None = None,
                  options: list[str] | None = None, **answers) -> str:
    """Questions of the model to the user, asked as 'missing' (the user
    answers them in the dialog of the program, the answers come back as
    answer_1, answer_2, ...); the result gives the answers to the model."""
    l_question = [str(item).strip() for item in (questions or []) if str(item).strip() != ""]
    if question.strip() != "":
        l_question.insert(0, question.strip())
    if len(l_question) == 0:
        return "Error: ask_user needs the question."
    l_question = l_question[:MAX_USER_QUESTIONS]
    l_option = [str(item).strip() for item in (options or []) if str(item).strip() != ""]
    if len(l_question) > 1:
        l_option = []  # the options are of a single question
    l_name = [f"{ANSWER_PREFIX:}{number:}" for number in range(1, len(l_question) + 1)]
    if not all(name in answers for name in l_name):
        l_missing = []
        for name, text in zip(l_name, l_question):
            d_missing: dict[str, Any] = {"name": name, "type": "string",
                                         "question": text if text.endswith("?") else f"{text:}?"}
            if l_option:
                # shown as buttons by the programs; the hint for older ones
                d_missing["options"] = l_option[:MAX_USER_OPTIONS]
                d_missing["hint"] = "; ".join(f"{number:}: {option:}" for number, option in
                                              enumerate(l_option, start=1)) + "; or your own answer"
            l_missing.append(d_missing)
        raise ArgumentsNeeded(l_missing)
    ls_out = ["The user answered:"]
    for name, text in zip(l_name, l_question):
        ls_out.append(f"- {text:} -> {take_option(answers[name], l_option):}")
    return "\n".join(ls_out)


S_NONLINEAR_MODEL = (
    "{crystal}: the polarized data are at {n} fields and temperatures ({conditions}): the susceptibility "
    "(linear in the field) is the first step; then try the g-tensor of an effective spin 1/2 "
    "(atom_site_g_tensor: the moment saturates in a strong field and follows the Curie law; remove_item "
    "of the susceptibility rows and add_item of atom_site_g_tensor for the same atoms) and, for rare "
    "earths, the crystal field (atom_site_crystal_field); keep the model with the clearly better chi_sq/n.")


def tool_check_polarized_powder_model(cryspy_object, experiment: str = "",  # noqa: C901, PLR0912
                                      field: float | None = None,
                                      polarization: float | None = None,
                                      magnetic_atoms: list[str] | None = None,
                                      lande: float | None = None) -> dict:
    l_experiment = experiments.take_polarized_powder_experiments(cryspy_object, experiment)
    if len(l_experiment) == 0:
        return {"text": "Error: no polarized powder experiment (intensities up and down)"
                        + (f" named '{experiment:}'." if experiment.strip() else ".")}
    ls_change: list[str] = []
    l_missing: list[dict] = []
    l_crystal: list[Crystal] = []
    for pd in l_experiment:
        if field is not None and experiments.take_field(pd) == 0.:
            experiments.set_field(pd, field)
            ls_change.append(f"{pd.data_name:}: magnetic field = {field:} T")
        if polarization is not None and experiments.take_polarization(pd) == 0.:
            experiments.set_polarization(pd, polarization)
            ls_change.append(f"{pd.data_name:}: polarization = {polarization:}")
        if experiments.take_field(pd) == 0.:
            l_missing.append({
                "name": "field", "question": f"the magnetic field of {pd.data_name:} in tesla",
                "type": "number", "hint": "a number in T, e.g. 1.0"})
        if experiments.take_polarization(pd) == 0.:
            l_missing.append({
                "name": "polarization", "question": f"the polarization of the beam of {pd.data_name:}",
                "type": "number", "minimum": -1., "maximum": 1., "hint": "a number from -1 to 1, e.g. 0.9"})
        l_crystal.extend(crystal for crystal in experiments.take_experiment_crystals(cryspy_object, pd)
                         if crystal not in l_crystal)
    l_new: list = []
    l_crystal_ask = []  # crystals without a model of the moments, their atoms not given
    for crystal in l_crystal:
        if len(experiments.take_induced_moment_atoms(crystal)) > 0:
            continue
        l_label = [str(item.label) for item in crystal.atom_site.items]
        l_given = [label for label in (magnetic_atoms or []) if label in l_label]
        if not l_given:
            l_crystal_ask.append(crystal)
            continue
        for label in l_given:
            lande_atom = experiments.take_lande_of_atom(crystal, label) if lande is None else lande
            ls_change.append(experiments.add_susceptibility(crystal, label, lande_atom))
            l_new.append(crystal.atom_site_susceptibility[label])
    d_question = form_magnetic_atoms_question(l_crystal_ask, flag_answered=bool(l_new))
    if d_question is not None:
        l_missing.append(d_question)
    l_missing = list({d_missing["name"]: d_missing for d_missing in l_missing}.values())
    if len(l_missing) > 0:
        raise ArgumentsNeeded(l_missing, "The model gives no magnetic scattering in the polarized powder "
                                         "patterns: " + ", ".join(d["question"] for d in l_missing) + ".")
    # new tensors and zero ones (up = down, no derivative step) get the best start value
    for crystal in l_crystal:
        if crystal.is_attribute("atom_site_susceptibility"):
            l_new.extend(item for item in crystal.atom_site_susceptibility.items if item not in l_new and all(
                float(getattr(item, f"chi_{ij:}", 0.)) == 0. for ij in ("11", "22", "33")))
    if len(l_new) > 0:
        for item in l_new:
            item.chi_type = "Ciso"
        chi_start = experiments.scan_chi_start(cryspy_object, l_new)
        ls_change.append(f"start value chi_11 = {chi_start:g} mu_B/T (Ciso), the best of "
                         f"{', '.join(f'{chi:g}' for chi in experiments.L_CHI_START):} for "
                         + ", ".join(str(item.label) for item in l_new))
    result = tool_calculate(cryspy_object)
    ls_out = ["Changed:\n" + "\n".join(ls_change)] if ls_change else []
    ls_check, flag_magnetic = form_polarized_powder_checks(cryspy_object, l_experiment, l_crystal)
    ls_out.extend(ls_check)
    ls_out.extend(f"ANISOTROPY_ALLOWED: {s_anisotropy:}" for s_anisotropy in dict.fromkeys(
        experiments.describe_anisotropy_allowed(cryspy_object, pd) for pd in l_experiment) if s_anisotropy)
    if not flag_magnetic:
        ls_out.insert(0, "Error: the model gives no magnetic scattering.")
    ls_out.append(result["text"])
    return {"text": "\n".join(ls_out), "metrics": result["metrics"]}


def form_polarized_powder_checks(cryspy_object, l_experiment: list, l_crystal: list) -> tuple[list[str], bool]:
    """Lines of check_polarized_powder_model after the calculation (does the
    model give magnetic scattering, do the data call for a nonlinear model)
    and False when a pattern has no magnetic scattering."""
    ls_out, flag_magnetic = [], True
    for pd in l_experiment:
        difference = experiments.calc_polarized_difference(pd)
        if difference is None:
            continue
        if difference < experiments.POLARIZED_DIFFERENCE_TOLERANCE:
            flag_magnetic = False
            ls_out.append(f"{pd.data_name:}: the calculated patterns up and down are equal although the "
                          "field, the polarization and the magnetic atoms are given: check the magnetic atoms.")
        else:
            ls_out.append(f"{pd.data_name:}: the calculated patterns up and down differ "
                          f"(max |up - down| / max (up + down) = {difference:.3g}): the model gives "
                          "magnetic scattering.")
    for crystal in l_crystal:
        l_condition = experiments.take_field_conditions(cryspy_object, crystal)
        if len(l_condition) > 1:
            s_condition = "; ".join(f"{field_c:g} T" + ("" if temperature is None else f", {temperature:g} K")
                                    for field_c, temperature in l_condition)
            ls_out.append(S_NONLINEAR_MODEL.format(crystal=crystal.data_name, n=len(l_condition),
                                                   conditions=s_condition))
    return ls_out, flag_magnetic


def form_magnetic_atoms_question(l_crystal: list, flag_answered: bool) -> dict | None:
    """One question of the magnetic atoms of the crystals that have no model
    of the moments yet, or None when none is asked.

    Only the crystals with ions of magnetic elements (the knowledge base)
    are asked, so that a nonmagnetic phase (a can of Al, an impurity) needs
    no answer; when no crystal has them, all are asked. Once the magnetic
    atoms are given (flag_answered), the crystals they do not name are
    nonmagnetic. The proposal joins the proposals of the crystals."""
    if flag_answered or not l_crystal:
        return None
    l_with_ions = [crystal for crystal in l_crystal if propose_magnetic_atoms_question(crystal, {}).get("proposal")]
    l_ask = l_with_ions or l_crystal
    l_label = [str(item.label) for crystal in l_ask for item in crystal.atom_site.items]
    s_crystal = ", ".join(crystal.data_name for crystal in l_ask)
    d_missing = {"name": "magnetic_atoms",
                 "question": f"the list of the magnetic atoms of {s_crystal:} (they get a susceptibility tensor)",
                 "type": "array", "items": {"type": "string", "enum": l_label}, "minItems": 1,
                 "hint": "labels of atoms: " + ", ".join(l_label)}
    l_proposal, l_s_proposal = [], []
    for crystal in l_with_ions:
        d_crystal = propose_magnetic_atoms_question(crystal, {})
        l_proposal.extend(d_crystal["proposal"])
        l_s_proposal.append(str(d_crystal.get("s_proposal", "")))
    if l_proposal:
        d_missing.update(proposal=l_proposal, s_proposal="; ".join(l_s_proposal))
    return d_missing


def propose_magnetic_atoms_question(crystal: Crystal, d_missing: dict) -> dict:
    """The question of the magnetic atoms with the atoms of the magnetic
    ions of the knowledge base as the proposal (proposals.py)."""
    from cryspy.assistant.proposals import propose_magnetic_atoms
    d_out = propose_magnetic_atoms(crystal, d_missing)
    if isinstance(d_out.get("proposal"), str):
        d_out["proposal"] = [label.strip() for label in d_out["proposal"].split(",") if label.strip()]
    return d_out


def add_flip_ratio_magnetic_atoms(cryspy_object, l_experiment: list, magnetic_atoms: list[str] | None,
                                  lande: float | None, ls_change: list[str]) -> dict | None:
    """The given magnetic atoms of the crystals of the flip ratio experiments
    without a susceptibility get one, as for a polarized powder: the Lande
    factor of the ion of each atom (2, spin only, when not known) unless
    lande is given; the question of the magnetic atoms (the ions of the
    knowledge base proposed) for the crystals without them, or None."""
    l_crystal_ask, flag_answered = [], False
    for diffrn in l_experiment:
        for crystal in experiments.take_experiment_crystals(cryspy_object, diffrn):
            if len(experiments.take_susceptible_atoms(crystal)) > 0 or crystal in l_crystal_ask:
                continue
            l_label = [str(item.label) for item in crystal.atom_site.items]
            l_given = [label for label in (magnetic_atoms or []) if label in l_label]
            for label in l_given:
                lande_atom = experiments.take_lande_of_atom(crystal, label) if lande is None else lande
                ls_change.append(experiments.add_susceptibility(crystal, label, lande_atom))
            flag_answered = flag_answered or bool(l_given)
            if not l_given:
                l_crystal_ask.append(crystal)
    return form_magnetic_atoms_question(l_crystal_ask, flag_answered=flag_answered)


def tool_check_flip_ratio_model(cryspy_object, experiment: str = "",  # noqa: C901, PLR0912
                                field: float | None = None,
                                polarization: float | None = None,
                                magnetic_atoms: list[str] | None = None,
                                lande: float | None = None) -> dict:
    l_experiment = experiments.take_flip_ratio_experiments(cryspy_object, experiment)
    if len(l_experiment) == 0:
        return {"text": "Error: no experiment with flip ratios (diffrn_refln_fr)"
                        + (f" named '{experiment:}'." if experiment.strip() else ".")}
    ls_change = []
    for diffrn in l_experiment:
        if field is not None and experiments.take_field(diffrn) == 0.:
            experiments.set_field(diffrn, field)
            ls_change.append(f"{diffrn.data_name:}: magnetic field = {field:} T")
        if polarization is not None and experiments.take_polarization(diffrn) == 0.:
            experiments.set_polarization(diffrn, polarization)
            ls_change.append(f"{diffrn.data_name:}: polarization = {polarization:}")
    l_missing: list[dict[str, Any]] = []
    for diffrn in l_experiment:
        if experiments.take_field(diffrn) == 0.:
            l_missing.append({
                "name": "field", "question": f"the magnetic field of {diffrn.data_name:} in tesla",
                "type": "number", "hint": "a number in T, e.g. 1.0"})
        if experiments.take_polarization(diffrn) == 0.:
            l_missing.append({
                "name": "polarization", "question": f"the polarization of the beam of {diffrn.data_name:}",
                "type": "number", "minimum": -1., "maximum": 1., "hint": "a number from -1 to 1, e.g. 0.9"})
    d_question = add_flip_ratio_magnetic_atoms(cryspy_object, l_experiment, magnetic_atoms, lande, ls_change)
    if d_question is not None:
        l_missing.append(d_question)
    l_missing = list({d_missing["name"]: d_missing for d_missing in l_missing}.values())
    if len(l_missing) > 0:
        l_problem = []
        for diffrn in l_experiment:
            l_problem.extend(experiments.find_flip_ratio_problems(cryspy_object, diffrn))
        raise ArgumentsNeeded(l_missing, "The model gives no magnetic scattering: "
                                         + "; ".join(l_problem) + ".")
    # new tensors and zero ones (FR = 1, no derivative step) get the best start value
    l_item, l_label = [], []
    for diffrn in l_experiment:
        for crystal in experiments.take_experiment_crystals(cryspy_object, diffrn):
            for item in crystal.atom_site_susceptibility.items:
                if (str(item.label) in (magnetic_atoms or []) and item.chi_type == "Ciso") or all(
                        float(getattr(item, f"chi_{ij:}", 0.)) == 0. for ij in ("11", "22", "33")):
                    if item.chi_type != "Ciso":
                        item.chi_type = "Ciso"
                    if item not in l_item:
                        l_item.append(item)
                        l_label.append(f"{crystal.data_name:}: {item.label:}")
    if len(l_item) > 0:
        chi_start = experiments.scan_chi_start(cryspy_object, l_item)
        ls_change.append(f"start value chi_11 = {chi_start:g} mu_B/T (Ciso), the best of "
                         f"{', '.join(f'{chi:g}' for chi in experiments.L_CHI_START):} for "
                         + ", ".join(l_label))
    result = tool_calculate(cryspy_object)
    ls_out = ["Changed:\n" + "\n".join(ls_change)] if ls_change else []
    flag_magnetic = True
    for diffrn in l_experiment:
        deviation = experiments.calc_flip_ratio_deviation(diffrn)
        if deviation is None or deviation < experiments.FLIP_RATIO_TOLERANCE:
            flag_magnetic = False
            ls_out.append(f"{diffrn.data_name:}: all calculated flip ratios are equal to 1 although "
                          "the field, the polarization and the magnetic atoms are given: check the "
                          "magnetic atoms and the reflections.")
        else:
            ls_out.append(f"{diffrn.data_name:}: the calculated flip ratios differ from 1 "
                          f"(max |FR_calc - 1| = {deviation:.3g}): the model gives magnetic scattering.")
        s_anisotropy = experiments.describe_anisotropy_allowed(cryspy_object, diffrn)
        if s_anisotropy:
            ls_out.append(f"ANISOTROPY_ALLOWED: {s_anisotropy:}")
    if not flag_magnetic:
        ls_out.insert(0, "Error: the model gives no magnetic scattering.")
    ls_out.append(result["text"])
    return {"text": "\n".join(ls_out), "metrics": result["metrics"]}


def tool_check_twin_time_reversal(cryspy_object, experiment: str = "", apply: bool = True) -> dict:
    l_row = experiments.scan_twin_time_reversal(cryspy_object, experiment, flag_apply=apply)
    if len(l_row) == 0:
        return {"text": "Error: no flip ratio experiment with twin domains (jana_twin)"
                        + (f" named '{experiment:}'." if experiment.strip() else ".")}
    ls_out = ["Time reversal of the twin domains (theta = -1 reverses the ordered moments):",
              "experiment | twin | chi_sq theta=+1 | chi_sq theta=-1 | chosen"]
    flag_changed = False
    for d_row in l_row:
        if d_row["flag_equal"]:
            s_chosen = f"{d_row['chosen']:+d} (no difference: the domain does not depend on it)"
        else:
            s_chosen = f"{d_row['chosen']:+d}"
            if d_row["chosen"] != d_row["previous"]:
                s_chosen += f" (was {d_row['previous']:+d})"
                flag_changed = True
        ls_out.append(f"{d_row['experiment']:} | {d_row['id']:} | {d_row['chi_sq_plus']:.6g} | "
                      f"{d_row['chi_sq_minus']:.6g} | {s_chosen:}")
    if not apply:
        ls_out.append("Nothing is changed (apply = no).")
    elif flag_changed:
        ls_out.append("The better time reversal is written to _jana_twin_time_reversal.")
    result = tool_calculate(cryspy_object, flag_model_change=apply and flag_changed)
    ls_out.append(result["text"])
    return {"text": "\n".join(ls_out), "metrics": result["metrics"]}


def tool_set_chi_type(cryspy_object, chi_type: str, atoms: str = "") -> dict:
    l_changed = experiments.set_chi_type(cryspy_object, chi_type, atoms)
    if len(l_changed) == 0:
        if not any(crystal.is_attribute("atom_site_susceptibility")
                   for crystal in experiments.take_crystals(cryspy_object)):
            return {"text": "Error: no atom has a susceptibility tensor (atom_site_susceptibility)."}
        return {"text": f"The susceptibility tensors are {chi_type:} already."}
    text = f"Susceptibility type {chi_type:} is set for:\n" + "\n".join(l_changed)
    if not experiments.take_experiments(cryspy_object):  # a crystal alone: nothing to calculate
        return {"text": text}
    # the model is changed: the next refinement is compared with this calculation
    result = tool_calculate(cryspy_object, flag_model_change=True)
    return {"text": text + "\n" + result["text"], "metrics": result["metrics"]}


def tool_estimate_absorption(cryspy_object, experiment: str = "",
                             crystal_size: float | None = None) -> str:
    from cryspy.refinement.absorption import (
        D_VERDICT,
        estimate_absorption_of_diffrn,
        take_diffrn_experiments,
    )
    l_diffrn = take_diffrn_experiments(cryspy_object, experiment)
    if len(l_diffrn) == 0:
        return ("Error: no single crystal experiment"
                + (f" named '{experiment:}'." if experiment.strip() else "."))
    dict_global = cryspy_object.get_dictionary()
    l_result = [estimate_absorption_of_diffrn(cryspy_object, diffrn, crystal_size or 0., dict_global)
                for diffrn in l_diffrn]
    l_unknown = [d_res for d_res in l_result
                 if d_res["verdict"] == "unknown" and "radius" not in d_res and d_res.get("mu") is not None]
    if len(l_unknown) > 0 and crystal_size is None:
        # 'not known' is an answer (0): the transmissions of a few sizes are given instead
        raise ArgumentsNeeded([{
            "name": "crystal_size", "question": "the mean size of the crystal in mm",
            "type": "number", "minimum": 0., "hint": "a number in mm, e.g. 2, or not known",
            "options": ["not known"], "not_known": 0.}],
            "The size of the crystal is needed to estimate the absorption.")
    ls_out = []
    if len(l_unknown) > 0:
        ls_out.append("The size of the crystal is not known: the absorption is not judged and not corrected; "
                      "the transmissions below for a few sizes show when it matters (give exptl_crystal "
                      "size_rad or its sizes when they are known).")
    for d_res in l_result:
        ls_out.append(f"{d_res['name']:}: {D_VERDICT[d_res['verdict']]:}.")
        ls_out.extend(f"  {line:}" for line in d_res["lines"])
    if any(d_res["verdict"] in ("needed", "small") for d_res in l_result):
        ls_out.append("Next: apply_absorption_correction with the sizes of the crystal "
                      "(an ellipsoid when the crystal is not isometric), then refine.")
    return "\n".join(ls_out)


def tool_apply_absorption_correction(cryspy_object, correction_type: str = "",  # noqa: PLR0912
                                     sizes: list[float] | None = None,
                                     direction_max: list[float] | None = None,
                                     direction_mid: list[float] | None = None,
                                     mu: float | None = None, experiment: str = "") -> dict:
    from cryspy.cif.categories.exptl_absorpt import ExptlAbsorpt, ExptlCrystal
    from cryspy.refinement.absorption import (
        apply_absorption_correction,
        take_diffrn_experiments,
    )
    l_diffrn = take_diffrn_experiments(cryspy_object, experiment)
    if len(l_diffrn) == 0:
        return {"text": "Error: no single crystal experiment"
                        + (f" named '{experiment:}'." if experiment.strip() else ".")}
    correction_type = correction_type.strip().lower()
    l_missing = []
    flag_sizes = all(diffrn.is_attribute("exptl_crystal") and diffrn.exptl_crystal.get_sizes() is not None
                     for diffrn in l_diffrn)
    if sizes is None and not flag_sizes and correction_type != "none":
        l_missing.append({
            "name": "sizes", "question": "the sizes of the crystal in mm: one number (sphere, "
                                         "diameter) or three (largest, middle, smallest)",
            "type": "array", "items": {"type": "number"}, "minItems": 1, "maxItems": 3,
            "hint": "e.g. 2 or 3 2 1"})
    if len(l_missing) > 0:
        raise ArgumentsNeeded(l_missing, "The shape of the crystal is needed for the correction.")
    keep_snapshot(cryspy_object)
    ls_change = []
    for diffrn in l_diffrn:
        if not diffrn.is_attribute("exptl_crystal"):
            diffrn.add_items([ExptlCrystal()])
        exptl_crystal = diffrn.exptl_crystal
        if sizes is not None:
            l_size = sorted((abs(float(size)) for size in numpy.atleast_1d(sizes)), reverse=True)
            if len(l_size) == 1:
                exptl_crystal.size_rad = 0.5 * l_size[0]
            else:
                l_size = (l_size + [l_size[-1]] * 3)[:3]
                for name, size in zip(("size_max", "size_mid", "size_min"), l_size):
                    setattr(exptl_crystal, name, size)
            ls_change.append(f"{diffrn.data_name:}: sizes of the crystal {', '.join(f'{x:g}' for x in l_size)} mm")
        if direction_max is not None and direction_mid is not None:
            exptl_crystal.set_axes_by_directions(direction_max, direction_mid)
            ls_change.append(f"{diffrn.data_name:}: axes of the ellipsoid along {list(direction_max)} and "
                             f"{list(direction_mid)}")
        if mu is not None:
            if not diffrn.is_attribute("exptl_absorpt"):
                diffrn.add_items([ExptlAbsorpt(correction_type="none")])
            # replaces mu from the composition (resonant absorbers, measured mu)
            diffrn.exptl_absorpt.coefficient_mu = float(mu)
        type_diffrn = correction_type
        if type_diffrn == "":
            sizes_diffrn = exptl_crystal.get_sizes()
            type_diffrn = "gaussian" if sizes_diffrn is not None and not numpy.allclose(
                sizes_diffrn, sizes_diffrn[0]) else "sphere"
        ls_change.append(apply_absorption_correction(cryspy_object, type_diffrn, diffrn.data_name))
    result = tool_calculate(cryspy_object, flag_model_change=True)
    return {"text": "\n".join(ls_change) + "\n" + result["text"], "metrics": result["metrics"]}


def tool_list_procedures(cryspy_object) -> str:
    ls_out = []
    for d_procedure in describe_procedures():
        ls_param = []
        for d_param in d_procedure["parameters"]:
            if d_param["kind"] == "global":
                continue
            s_type = d_param.get("type") or "|".join(d_param.get("classes", []))
            s_default = f"={d_param['default']!r:}" if "default" in d_param else ""
            ls_param.append(f"{d_param['name']:}: {s_type:}{s_default:}")
        ls_out.append(f"- {d_procedure['name']:}({', '.join(ls_param):}): {d_procedure['summary']:}")
    return "\n".join(ls_out)


def form_procedure_result(name: str, result, cryspy_object) -> str:
    from cryspy.cif.base.itemn import ItemN
    from cryspy.cif.base.loopn import LoopN
    if isinstance(result, dict) and "chi_sq" in result:
        # a refinement names its parameters, a calculation (rhochi_no_refinement) does not
        return f"{name:} finished.\n" + format_rhochi_result(
            result, cryspy_object, flag_refined="parameter_name" in result)
    if isinstance(result, (list, tuple)) and len(result) > 0 and all(
            isinstance(item, (ItemN, LoopN, DataN)) for item in result):
        result = [item for item in result if not is_hidden_from_assistant(item)] or None
    if result is None or is_hidden_from_assistant(result):
        return f"{name:} finished."
    if isinstance(result, (ItemN, LoopN, DataN, GlobalN)):
        text = take_visible_view(result).to_cif()
    elif isinstance(result, list) and all(isinstance(item, (ItemN, LoopN, DataN, GlobalN)) for item in result):
        text = "\n\n".join(take_visible_view(item).to_cif() for item in result)
    else:  # numbers, arrays (a list of the U_ij of the magnetization ellipsoids), text
        text = str(result)
    if len(text) > 4000:
        text = text[:4000] + "\n[... the rest is cut ...]"
    return f"{name:} finished.\n{text:}"


def explain_unknown_procedure(cryspy_object, name: str) -> str:
    """The error of run_procedure for a name that is no procedure: a tool
    is called as an action of its own, a recipe is taken by get_recipe."""
    if take_assistant_tool(name) is not None:
        return (f"Error: '{name:}' is a tool, not a procedure: call it as an action of its own ({name:} with its "
                "arguments), not through run_procedure.")
    if take_recipe(name) is not None:
        return (f"Error: '{name:}' is a recipe, not a procedure: take its steps with get_recipe "
                f'{{"name": "{name:}"}} and do them.')
    return f"Error: procedure '{name:}' is not known. Available:\n" + tool_list_procedures(cryspy_object)


def tool_run_procedure(cryspy_object, name: str, **arguments) -> str:
    """Run a procedure: the object, and the items of the object found by
    their classes, are given at once; values without a default and items
    found more than once are asked from the user (ArgumentsNeeded) with
    the questions made from the docstring of the procedure."""
    d_function = take_procedures()
    if name not in d_function:
        return explain_unknown_procedure(cryspy_object, name)
    function = d_function[name]
    # a function of take_procedures has its parameters and its description
    d_param_type = {param: types for param, _, types, _ in take_procedure_parameters(function) or []}
    l_described = (describe_procedure(function) or {"parameters": []})["parameters"]
    l_param = [d_param["name"] for d_param in l_described]
    arguments = expand_k_argument(arguments, l_param)
    kwargs, l_missing = {}, []
    for d_param in l_described:
        param, kind = d_param["name"], d_param["kind"]
        d_ask = {"name": param, "question": d_param.get("question", param)}
        if kind == "global":
            kwargs[param] = cryspy_object
        elif kind == "basic":
            if param in arguments:
                kwargs[param] = convert_argument(arguments[param], d_param)
            elif "default" not in d_param:
                l_missing.append(dict(d_ask, type=d_param["type"], hint=param))
        elif kind == "cif":
            d_found = find_cif_objects(cryspy_object, d_param_type[param])
            s_type = " or ".join(d_param["classes"])
            if param in arguments and str(arguments[param]) in d_found:
                kwargs[param] = d_found[str(arguments[param])]
            elif len(d_found) == 1:
                kwargs[param] = list(d_found.values())[0]
            elif len(d_found) == 0:
                return f"Error: {name:} needs {s_type:} ({param:}), the object has none."
            else:
                l_missing.append(dict(d_ask, type="string", enum=list(d_found), hint=", ".join(d_found)))
    l_missing = apply_requirements(
        cryspy_object, function, None, dict(arguments, **kwargs), l_missing, name)
    l_missing = propose_arguments(cryspy_object, None, l_param, dict(arguments, **kwargs), l_missing)
    if l_missing:
        raise ArgumentsNeeded(l_missing)
    return form_procedure_result(name, function(**kwargs), cryspy_object)


def apply_requirements(cryspy_object, function, block, arguments: dict,
                       l_missing: list, title: str):
    """Check the categories a function needs and adds (sections Needs and
    Adds of its docstring, requirements.py) before it is called: the
    given values must have the needed categories, the missing ones are
    asked with the possible values as options. Returns the questions;
    raises CrysPyError when the call cannot be done."""
    if not has_requirements(function):
        return l_missing
    d_check = check_requirements(cryspy_object, function, block, arguments)
    if d_check["errors"]:
        raise CrysPyError(f"{title:} cannot be done yet: " + " ".join(d_check["errors"])
                          + "\n" + form_requirements_text(d_check, title, flag_short=True))
    l_missing, error = add_requirement_choices(d_check, l_missing)
    if error:
        raise CrysPyError(error.removeprefix("Error: "))
    return l_missing


def tool_check_requirements(cryspy_object, name: str, path: str = "") -> str:
    """What the object has of the CIF categories that a method or a
    procedure needs and adds, and the possible values of its parameters."""
    l_text = []
    for block_path, block in find_method_blocks(cryspy_object, path, name)[:MAX_METHOD_BLOCKS]:
        function = take_methods(type(block))[name]
        l_text.append(form_requirement_report(cryspy_object, function, block,
                                              f"{name:} of {block_path:}"))
    if not l_text and name in take_procedures():
        l_text.append(form_requirement_report(cryspy_object, take_procedures()[name], None, name))
    if not l_text:
        l_text = describe_category_requirements(cryspy_object, name, path)
    if not l_text:
        return (f"Error: '{name:}' is neither a method of {path or 'the object':}, a "
                "procedure nor a category; list_methods, list_procedures and "
                "describe_category give them.")
    return "\n\n".join(l_text)


def describe_category_requirements(cryspy_object, category: str, path: str = "") -> list:
    """What the data blocks have of a category and of the rows it needs."""
    from cryspy.assistant import dependencies, items
    try:
        item_class = items.take_category_class(category)
    except ValueError:
        return []
    l_data = [data for data in items.take_data_blocks(cryspy_object)
              if items.accepts(data, item_class) and path in ("", data.get_name())]
    return [dependencies.describe_category_rows(cryspy_object, data, item_class) for data in l_data]


def form_requirement_report(cryspy_object, function, block, title: str) -> str:
    if not has_requirements(function):
        return (f"{title:} does not name the categories it needs and adds; "
                "describe_category and summarize_object show the object.")
    d_check = check_requirements(cryspy_object, function, block)
    return form_requirements_text(d_check, title) + (
        "\nCall it with the values of the parameters; it adds only what is missing.")


MAX_METHOD_BLOCKS = 40


# list_methods: methods described in full, and the length of the one-line
# list of the other methods (characters) that fits the context of small models
N_METHOD_BEST = 5
N_CHAR_METHOD_LINES = 4000


def format_method_line(function) -> str:
    """'name: first sentence of the docstring' of a method."""
    sentence = re.split(r"(?<=[^.][.])\s", describe_method(function)["summary"], maxsplit=1)[0]
    return f"{function.__name__:}: {sentence:}"


def form_block_not_found_error(cryspy_object, path: str, class_name: str = "") -> str:
    """Error for a path (or a class name) that gives no data block, loop or
    item."""
    if class_name.strip() != "" and class_name.strip() not in take_assistant_class_names():
        return f"Error: '{class_name:}' is not a class of a data block, loop or item."
    if class_name.strip() != "" and path.strip() == "":
        return f"Error: the object has no block of class {class_name.strip():}."
    return (f"Error: '{path:}' is not the path of a data block, loop or item of the object "
            f"(summarize_object gives them). {PATH_RULE:}")


def tool_list_methods(cryspy_object, path: str = "", pattern: str = "", class_name: str = "") -> str:  # noqa: C901, PLR0912, PLR0915
    """The methods of the data blocks, loops and items (methods.py), the
    same methods of blocks of one class listed once. The methods matching
    the pattern best come first with their arguments and descriptions;
    all other methods follow in one line each ('name: summary', names only
    when the object has too many), so the model always chooses by meaning
    from the whole list."""
    l_block = find_method_blocks(cryspy_object, path, class_name=class_name)
    if len(l_block) == 0:
        return form_block_not_found_error(cryspy_object, path, class_name)
    word = pattern.strip().lower()
    d_class: dict = {}
    for block_path, block in l_block:
        d_class.setdefault(type(block), []).append(block_path)
    d_path = {cls: ("paths " if len(l_path) > 1 else "path ") + ", ".join(l_path[:5])
              + (f", ... ({len(l_path):})" if len(l_path) > 5 else "") + f" (class {cls.__name__:})"
              for cls, l_path in d_class.items()}
    # a pattern of several words (a request) is matched word by word against
    # the names and the whole docstrings (methods.score_method)
    l_word = take_request_words(word)
    l_scored = []
    for cls, l_path in d_class.items():
        s_path = " ".join(l_path).lower()
        for name, function in take_methods(cls).items():
            if word == "":
                score = 0
            elif word in name.lower() or word in s_path:
                score = len(l_word) + 1
            else:
                score = score_method(function, l_word)
            l_scored.append((score, cls, name, function))
    if len(l_scored) == 0:
        return f"Error: no methods in {path or class_name or 'the object':}."
    # menus of the methods as in CrysPy Editor (Calculate, Report, ...): a
    # long list is shown by menus, a menu name as pattern opens that menu
    d_menu = {cls: {name: menu for menu, l_name in group_methods_for_menu(take_methods(cls))
                    if menu is not None for name in l_name}
              for cls in d_class}
    l_menu_scored = [item for item in l_scored
                     if word != "" and d_menu[item[1]].get(item[2], "").lower() == word]
    if l_menu_scored:
        menu = d_menu[l_menu_scored[0][1]][l_menu_scored[0][2]]
        ls_out = [f"Methods of the menu {menu:}:"]
        for cls in d_class:
            l_line = [format_method_line(function) for _, cls_menu, _, function in l_menu_scored
                      if cls_menu is cls]
            if l_line:
                ls_out.append(f"{d_path[cls]:}:")
                ls_out.extend(f"  {line:}" for line in l_line)
        ls_out.append("list_methods with the method name as pattern gives its arguments.")
        ls_out.append("Call one with call_method {\"path\": <block>, \"method\": <name>, <its arguments>}.")
        return "\n".join(ls_out)
    score_best = max(item[0] for item in l_scored)
    l_best = []
    if score_best > 0:
        # long requests: also the methods that miss one word
        score_min = score_best - 1 if len(l_word) > 2 else score_best
        l_best = sorted((item for item in l_scored if item[0] >= max(score_min, 1)),
                        key=lambda item: -item[0])[:N_METHOD_BEST]
    elif path.strip() != "" or class_name.strip() != "":
        l_best = l_scored[:N_METHOD_BEST]
    ls_out = []
    if l_best:
        if not word:
            ls_out.append("Methods:")
        elif score_best < len(l_word):
            ls_out.append("Methods with only some words of the request (check that they fit, "
                          "otherwise choose from the other methods or ask the user):")
        else:
            ls_out.append("Best matching methods:")
        for cls in d_class:
            l_function = [function for _, cls_best, _, function in l_best if cls_best is cls]
            if l_function:
                ls_out.append(f"{d_path[cls]:}:")
                ls_out.extend(f"  {format_method(describe_method(function)):}" for function in l_function)
        l_top = [item[0] for item in l_best]
        if word and len(l_top) > 1 and l_top[0] == l_top[1] <= len(l_word):
            ls_out.append("Several methods match equally: if you are not sure which one the user "
                          "means, ask the user (ask_user with options) before calling one.")
    elif word:
        ls_out.append(f"No method has the words of '{pattern:}'. Choose by the descriptions "
                      "below; if none fits for sure, ask the user (ask_user with options).")
    l_rest = [item for item in l_scored if not any(item[3] is best[3] for best in l_best)]
    if l_rest:
        ls_rest = []
        for cls in d_class:
            l_line = [format_method_line(function) for _, cls_rest, _, function in l_rest
                      if cls_rest is cls]
            if l_line:
                ls_rest.append((cls, l_line))
        n_char = sum(len(line) + 4 for _, l_line in ls_rest for line in l_line)
        ls_out.append("Other methods:" if l_best else "Methods:")
        flag_menus = False
        for cls, l_line in ls_rest:
            if n_char <= N_CHAR_METHOD_LINES:
                ls_out.append(f"{d_path[cls]:}:")
                ls_out.extend(f"  {line:}" for line in l_line)
                continue
            # too many for a small model: the menus with the names of their
            # methods, the methods out of menus with their summaries
            ls_out.append(f"{d_path[cls]:}:")
            d_in_menu: dict = {}
            for line in l_line:
                name = line.split(":")[0]
                menu_of_method = d_menu[cls].get(name)
                if menu_of_method is None:
                    ls_out.append(f"  {line:}")
                else:
                    d_in_menu.setdefault(menu_of_method, []).append(name)
            for menu, l_name in sorted(d_in_menu.items()):
                flag_menus = True
                ls_out.append(f"  menu {menu:}: {', '.join(l_name):}")
        if flag_menus:
            ls_out.append("list_methods with a menu name (e.g. Calculate, Report) as pattern "
                          "gives the descriptions of its methods.")
        ls_out.append("list_methods with the method name as pattern gives its arguments.")
    ls_out.append("Call one with call_method {\"path\": <block>, \"method\": <name>, <its arguments>}.")
    return "\n".join(ls_out)


def add_new_data_block(cryspy_object, block) -> str:
    """Add a data block made by a method (e.g. make_magnetic_supercell) to the
    object, unless a block with its name is there already."""
    name = block.get_name()
    if name in [item.get_name() for item in cryspy_object.items]:
        return f"The object has a data block {name:} already: the new block is not added."
    cryspy_object.add_items([block])
    return f"The new data block {name:} is added to the object."


def answer_method_not_found(cryspy_object, method: str, path: str, arguments: dict, class_name: str = ""):
    """A procedure named as a method (a model mixes up call_method and
    run_procedure) is run as the procedure it is; otherwise the error says
    where the method is, or that the path (class_name) gives no block."""
    if (path.strip() or class_name.strip()) and not find_method_blocks(cryspy_object, path,
                                                                       class_name=class_name):
        return form_block_not_found_error(cryspy_object, path, class_name)
    l_all = find_method_blocks(cryspy_object, "", method)
    if not l_all and method in take_procedures():
        return tool_run_procedure(cryspy_object, method, **arguments)
    s_where = (f"; it is a method of {', '.join(block_path for block_path, _ in l_all[:5]):}"
               if l_all else "; list_methods gives the methods")
    return f"Error: {path or class_name or 'the object':} has no method '{method:}'{s_where:}."


def tool_call_method(cryspy_object, method: str, path: str = "", class_name: str = "",  # noqa: PLR0912
                     **arguments) -> str:
    """Call a method of the blocks given by the path (every block that has
    it when the path is a category or empty, or of the class class_name); items of the object
    for its parameters are found by their classes, the other values
    without a default are asked from the user (ArgumentsNeeded)."""
    if isinstance(arguments.get("arguments"), dict):  # {"arguments": {...}} of a model
        arguments.update(arguments.pop("arguments"))
    l_block = find_method_blocks(cryspy_object, path, method, class_name)
    if len(l_block) == 0:
        return answer_method_not_found(cryspy_object, method, path, arguments, class_name)
    l_text = []
    for block_path, block in l_block[:MAX_METHOD_BLOCKS]:
        function = take_methods(type(block))[method]
        d_param_type = {param: types for param, _, types, _ in take_method_parameters(function) or []}
        l_described = describe_method(function)["parameters"]
        l_param = [d_param["name"] for d_param in l_described]
        arguments_block = expand_k_argument(arguments, l_param)
        kwargs, l_missing = {}, []
        for d_param in l_described:
            param = d_param["name"]
            d_ask = {"name": param, "question": d_param["question"]}
            if d_param["kind"] == "basic":
                if param in arguments_block:
                    kwargs[param] = convert_argument(arguments_block[param], d_param)
                elif "default" not in d_param:
                    l_missing.append(dict(d_ask, type=d_param["type"], hint=d_param["description"] or param))
                continue
            d_found = find_parameter_blocks(cryspy_object, block, param, d_param_type[param])
            s_type = " or ".join(d_param["classes"])
            if param in arguments_block and str(arguments_block[param]) in d_found:
                kwargs[param] = d_found[str(arguments_block[param])]
            elif len(d_found) == 1:
                kwargs[param] = list(d_found.values())[0]
            elif len(d_found) == 0:
                if "default" in d_param:
                    continue
                return f"Error: {method:} of {block_path:} needs {s_type:} ({param:}), the object has none."
            else:
                l_missing.append(dict(d_ask, type="string", enum=list(d_found), hint=", ".join(d_found)))
        l_missing = apply_requirements(
            cryspy_object, function, block, dict(arguments_block, **kwargs), l_missing,
            f"{method:} of {block_path:}")
        l_missing = propose_arguments(cryspy_object, block, l_param,
                                      dict(arguments_block, **kwargs), l_missing)
        if l_missing:
            raise ArgumentsNeeded(l_missing)
        result = getattr(block, method)(**kwargs)
        if isinstance(result, DataN) and result is not block:
            l_text.append(f"{block_path:}.{method:} finished. "
                          + add_new_data_block(cryspy_object, result))
        else:
            l_text.append(form_procedure_result(f"{block_path:}.{method:}", result, cryspy_object))
    if len(l_block) > MAX_METHOD_BLOCKS:
        l_text.append(f"Only the first {MAX_METHOD_BLOCKS:} of {len(l_block):} blocks; give the path.")
    return "\n".join(l_text)


S_PATH = ("Parameter path or pattern: 'crystal_pbso4.cell.length_a', "
          "'atom_site[Fe].fract_x', 'b_iso', '*.pd_background[*].intensity'. "
          "Without '*' any path containing the text matches; the labels "
          "may be left out ('atom_site.fract_x'). Several patterns are "
          "separated by ','. Words work too: 'atomic positions', "
          "'scale factor', 'polarization', 'unit cell', 'adp'. "
          "Write the path only, without the value or '()' of rcif.")

L_ASSISTANT_TOOLS: list[AssistantTool] = [
    AssistantTool(
        "get_help",
        "Search CrysPy help: how to describe something in rcif "
        "(thermal vibrations, multipoles, extinction, twins, powder, ...) "
        "or the description of a category.",
        tool_get_help,
        {"query": {"type": "string",
                   "description": "Question, topic or category name."}},
        required=("query", ), flag_object_needed=False),
    AssistantTool(
        "search_knowledge",
        "Search the knowledge base of CrysPy (Markdown files inside CrysPy) for physics "
        "data: magnetic ions of an element (usual valence, configuration, Lande factor, "
        "free-ion moment g·J), the usual charges of ions for the charge balance; answer "
        "from the fragments found.",
        tool_search_knowledge,
        {"query": {"type": "string",
                   "description": "The question or the key words in English (as 'usual ion "
                                  "of Tb', 'Lande factor Ho3+')."},
         "n_results": {"type": "integer", "minimum": 1, "maximum": 10,
                       "description": "Number of fragments (default 4)."}},
        required=("query", ), flag_object_needed=False),
    AssistantTool(
        "search_documents",
        "Search the documents of the user (papers, books, reports: PDF, txt, md in their "
        "folder) for a question about physics, a compound, an experiment or a method; "
        "answer from the fragments found and cite them as [file, page].",
        tool_search_documents,
        {"query": {"type": "string",
                   "description": "The question or the key words (the words of the documents, "
                                  "e.g. in English, are found best)."},
         "n_results": {"type": "integer", "minimum": 1, "maximum": 10,
                       "description": "Number of fragments (default 4)."},
         "folder": {"type": "string",
                    "description": "Folder of the documents, only to change it."}},
        required=("query", ), flag_object_needed=False),
    AssistantTool(
        "list_documents",
        "List the documents of the user that search_documents reads (files, pages, "
        "fragments, files that could not be read).",
        tool_list_documents,
        {"folder": {"type": "string",
                    "description": "Folder of the documents, only to change it."}},
        flag_object_needed=False),
    AssistantTool(
        "index_documents",
        "Read the new and changed documents of the user and make the embedding vectors of "
        "all fragments for the search by meaning (slow the first time).",
        tool_index_documents,
        {"folder": {"type": "string",
                    "description": "Folder of the documents, only to change it."}},
        flag_object_needed=False, flag_outside_object=True),
    AssistantTool(
        "summarize_object",
        "Short overview of the loaded object: data blocks, their categories "
        "and the number of refined parameters.",
        tool_summarize_object),
    AssistantTool(
        "list_parameters",
        "List refinable parameters with values, sigmas and flags.",
        tool_list_parameters,
        {"pattern": {"type": "string", "description": S_PATH},
         "refined_only": {"type": "boolean",
                          "description": "Only the parameters marked for refinement."}}),
    AssistantTool(
        "refine_parameters",
        "Mark the parameters matching the pattern for refinement (as '()' "
        "after a value in rcif); to try one parameter give its path from "
        "list_parameters, e.g. 'crystal_fe.cell.length_a'.",
        tool_refine_parameters,
        {"pattern": {"type": "string", "description": S_PATH}},
        required=("pattern", ), flag_object_changed=True),
    AssistantTool(
        "fix_parameters",
        "Switch off refinement of the parameters matching the pattern "
        "(all parameters if the pattern is empty).",
        tool_fix_parameters,
        {"pattern": {"type": "string", "description": S_PATH}},
        flag_object_changed=True),
    AssistantTool(
        "set_parameter",
        "Set the value of one parameter; with if_zero, a start value for every parameter "
        "matching the pattern that is zero (e.g. extinction radius, magnetic moments).",
        tool_set_parameter,
        {"path": {"type": "string", "description": S_PATH},
         "value": {"type": "number", "description": "New value."},
         "if_zero": {"type": "boolean", "description":
                     "Set only the parameters matching the pattern whose value is 0."}},
        required=("path", "value"), flag_object_changed=True),
    AssistantTool(
        "diagnose_fit",
        "What is wrong in the fit, read from the residuals of every experiment, one line per "
        "finding with a keyword: NO_INTENSITY (observed reflections the model gives no "
        "intensity, e.g. magnetic satellites), SIGMA (a high chi_sq/n with a low "
        "R_F2: sigmas of the data too small, not a wrong model), SHIFT (peak positions: "
        "zero shift or cell), WIDTH (profile), "
        "SCALE, INTENSITY_TREND (displacement parameters), INTENSITY_SCATTER (structure), "
        "EXTINCTION, BACKGROUND, UNEXPLAINED_PEAK (impurity, magnetic peaks), WORST "
        "reflections, DATA (reflections per parameter); for a 1D powder pattern NEXT names the "
        "next step of the route of a powder refinement (help 'powder strategy'). Use it to choose "
        "the next step.",
        tool_diagnose_fit,
        {"experiment": {"type": "string", "description": "Name of one experiment; all if empty."},
         "profile_matching": {"type": "boolean", "description": (
             "By default the calculated data of the last step are diagnosed, however they were "
             "calculated; true: a profile matching (free integrated intensities: the background, the "
             "zero shift, the cell and the peak shape alone), false: the structure model, calculated "
             "again when the last step was the other one.")}}),
    AssistantTool(
        "scan_parameter",
        "Calculate chi_sq/n for n_point values of one parameter from start to stop "
        "and keep the best value; for a parameter far from its minimum, where refine "
        "fails (zero shift, a cell parameter, a start value of extinction radius or "
        "mosaicity). undo_refinement returns the old value.",
        tool_scan_parameter,
        {"path": {"type": "string", "description": "Path of one parameter from list_parameters."},
         "start": {"type": "number", "description": "First value."},
         "stop": {"type": "number", "description": "Last value."},
         "n_point": {"type": "integer", "description": f"Number of values (3 to {MAX_SCAN_POINTS:})."}},
        required=("path", "start", "stop"), flag_object_changed=True),
    AssistantTool(
        "list_attributes",
        "List all attributes of the object (also text ones such as "
        "atom_site_susceptibility.chi_type or extinction.model) with their values "
        "and allowed values.",
        tool_list_attributes,
        {"pattern": {"type": "string", "description": (
            "Path or pattern: 'chi_type', '*.extinction.model', "
            "'atom_site[Fe]'; empty for all.")}}),
    AssistantTool(
        "set_attribute",
        "Set the value of one attribute of any category (text, integer or number), "
        "e.g. 'exp.extinction.model' to 'gauss'; text values must be allowed values.",
        tool_set_attribute,
        {"path": {"type": "string", "description": "Path from list_attributes."},
         "value": {"type": "string", "description": "New value."}},
        required=("path", "value"), flag_object_changed=True),
    AssistantTool(
        "list_constraints",
        "List the constraints between refined parameters (x+y=1, hard or soft) and "
        "the marks of the parameters used in them.",
        tool_list_constraints),
    AssistantTool(
        "add_constraint",
        "Add a constraint between refined parameters, e.g. 'x+y=1' "
        "to keep the sum of two occupancies; the parameters are named by "
        "marks, given in 'parameters' as 'x=path_1, y=path_2' (they are "
        "refined then). Without sigma the equation is linear and holds "
        "exactly; with sigma it is soft (restraint, any formula of the marks).",
        tool_add_constraint,
        {"expression": {"type": "string",
                        "description": "Linear equation of the marks: 'x+y=1', '2*a-b=0'."},
         "parameters": {"type": "string",
                        "description": ("Marks of the parameters: 'x=crystal_fe.atom_site[Fe1].occupancy, "
                                        "y=crystal_fe.atom_site[Co1].occupancy'; empty if "
                                        "the parameters are marked already.")},
         "sigma": {"type": "number",
                   "description": "Allowed deviation of a soft constraint; omit for a hard one."}},
        required=("expression", ), flag_object_changed=True),
    AssistantTool(
        "show_item",
        "Show in rcif format one data block, category (item or loop) or one item of a loop; "
        "for the path of an attribute its value and its item.",
        tool_show_item,
        {"path": {"type": "string", "description": (
            "Path: 'crystal_fe', 'crystal_fe.cell', 'crystal_fe.atom_site[Fe]' or an attribute "
            "'diffrn_exp1.setup.field'; the data block may be given by its data name ('exp1'). "
            "Never a class name.")}},
        required=("path", )),
    AssistantTool(
        "describe_category",
        "Attributes of a category (any CrysPy item or loop class) with types, "
        "refinable ones and allowed values; without a name the categories of the object.",
        tool_describe_category,
        {"name": {"type": "string", "description": (
            "Category, e.g. 'cell', 'atom_site_susceptibility', 'extinction'.")}},
        flag_object_needed=False),
    AssistantTool(
        "calculate",
        "Calculate the model without refinement: the agreement factors (chi_sq/n of every "
        "experiment, R_F2 of single crystals) and the calculated data.",
        tool_calculate, flag_object_changed=True),
    AssistantTool(
        "refine",
        "Refine the parameters marked for refinement (RhoChi); returns "
        "chi-square, the change of chi_sq/n (and of R_F2 for single crystals) "
        "since the previous calculation, refined values, strong correlations "
        "and warnings (unphysical values).",
        tool_refine,
        {"parameters": {"type": "string",
                        "description": "Pattern of the parameters to mark first when none "
                                       "is marked (optional)."},
         "keep_background": KEEP_BACKGROUND_PARAMETER},
        flag_object_changed=True),
    AssistantTool(
        "profile_matching",
        "Profile matching (Le Bail fit) of the powder patterns: the integrated intensities of "
        "the reflections are fitted (>= 0) instead of being calculated from the structure, "
        "with the parameters marked for refinement (cell, zero shift, peak width, background), "
        "and written to pd_peak; with fixed_intensities those of pd_peak are kept and only "
        "the peak positions and shapes are refined.",
        tool_profile_matching,
        {"fixed_intensities": {"type": "boolean", "description":
                               "Keep the intensities of pd_peak fixed (false by default)."},
         "keep_background": KEEP_BACKGROUND_PARAMETER},
        flag_object_changed=True),
    AssistantTool(
        "refine_one_by_one",
        "Refine the parameters matching the pattern one by one (forward selection): each is "
        "refined with those kept before it and stays refined only if chi_sq decreases "
        "significantly (F-test) and "
        "no high correlation appears, otherwise it is fixed and the next one is tried; "
        "returns the decision for every parameter.",
        tool_refine_one_by_one,
        {"pattern": {"type": "string", "description": S_PATH + " '*' for all parameters."},
         "significance": {"type": "number", "description":
                          f"Confidence level of the F-test of the decrease of chi_sq, {SIGNIFICANCE:g} "
                          "by default; 0 keeps every decrease."},
         "correlation_limit": {"type": "number", "description":
                               f"|r| that counts as high correlation, {ONE_BY_ONE_CORRELATION_LIMIT:g} by default."},
         "start_value": {"type": "number", "description": "Start value for candidates equal to 0."},
         "rejected_value": {"type": "number", "description":
                            "Value of a parameter that is not refined, e.g. 0 for moments: all "
                            "candidates get it first and the rejected ones keep it; by default "
                            "they keep their values."},
         "profile_matching": {"type": "boolean", "description": (
             "Each step by a profile matching of the powder patterns (free intensities: the peak "
             "width, the background, the cell before the structure); false: by the Rietveld "
             "refinement. By default as the last refinement (profile_matching or refine).")},
         "keep_background": KEEP_BACKGROUND_PARAMETER},
        required=("pattern", ), flag_object_changed=True),
    AssistantTool(
        "refine_multistart",
        "Search for a deeper (global) minimum of chi-square when a refinement may be stuck in a local "
        "minimum: the marked parameters are refined, chi-square is calculated at many quasi-random "
        "start values around them and the refinement is repeated from the most promising ones "
        "(multistart, MLSL); the deepest minimum is kept. Returns the minima found and whether a "
        "deeper one exists: none means that a large chi_sq/n comes from the model, not from the "
        "start values.",
        tool_refine_multistart,
        {"n_start": {"type": "integer", "description": "Number of start values (64 by default)."},
         "n_local": {"type": "integer", "description":
                     "Largest number of refinements from the start values (4 by default)."},
         "profile_matching": {"type": "boolean", "description": (
             "Search by a profile matching of the powder patterns (true) or by the Rietveld "
             "refinement (false); by default as the last refinement.")}},
        flag_object_changed=True),
    AssistantTool(
        "undo_refinement",
        "Return the parameters and their refinement flags to the state "
        "before the last refinement (e.g. when chi-square got worse or a "
        "value is unphysical).",
        tool_undo_refinement, flag_object_changed=True),
    AssistantTool(
        "list_recipes",
        "List the recipes: typical algorithms of analysis (e.g. the "
        "step-by-step structure refinement).",
        tool_list_recipes, flag_object_needed=False),
    AssistantTool(
        "get_recipe",
        "Steps of a recipe: for each step the actions, what counts as "
        "success and what to do otherwise. Follow them one action at a time.",
        tool_get_recipe,
        {"name": {"type": "string", "description": "Name of the recipe from list_recipes."}},
        required=("name", ), flag_object_needed=False),
    AssistantTool(
        "use_recipe",
        "Inside a recipe: do the steps of another recipe of the CookBook here (recipes are "
        "built from recipes), then go on with the next step.",
        tool_use_recipe,
        {"name": {"type": "string", "description": "Name of the recipe from list_recipes."}},
        required=("name", ), flag_object_needed=False),
    AssistantTool(
        "suggest_recipes",
        "Kinds of the experiments of the object (single crystal, powder, flip ratios, "
        "polarized or not, nuclear or magnetic crystals) and the recipes for them.",
        tool_suggest_recipes),
    AssistantTool(
        "ask_user",
        "Ask the user when the request is not clear or only the user knows the answer "
        "(which parameters, a condition, a choice); the result is the answers. Ask all "
        "questions of the moment at once; never ask what another action can find.",
        tool_ask_user,
        {"question": {"type": "string", "description": "The question to the user."},
         "questions": {"type": "array", "items": {"type": "string"},
                       "description": f"Several questions (at most {MAX_USER_QUESTIONS:}), "
                                      "instead of question."},
         "options": {"type": "array", "items": {"type": "string"},
                     "description": f"Possible answers of a single question, at most "
                                    f"{MAX_USER_OPTIONS:} (the user clicks one or types "
                                    "another); for a yes/no question [\"yes\", \"no\"]."}},
        flag_object_needed=False, flag_extra_arguments=True),
    AssistantTool(
        "get_recipe_guide",
        "How to write a recipe (a typical algorithm of the CookBook) from the words "
        "of the user: the format, the kinds of experiments, the recipes as examples "
        "and the way of work.",
        tool_get_recipe_guide, flag_object_needed=False),
    AssistantTool(
        "check_recipe_text",
        "Check the text of a recipe: errors with their lines (format, unknown tools "
        "or arguments) or the steps of the correct recipe with remarks.",
        tool_check_recipe_text,
        {"text": {"type": "string", "description": "The whole text of the recipe."}},
        required=("text", ), flag_object_needed=False),
    AssistantTool(
        "save_recipe",
        "Save a correct recipe to the CookBook of the user (asks before replacing "
        "a recipe of the user); only after the user agrees with the text.",
        tool_save_recipe,
        {"text": {"type": "string", "description": "The whole text of the recipe."}},
        required=("text", ), flag_object_needed=False, flag_extra_arguments=True,
        flag_outside_object=True),
    AssistantTool(
        "check_flip_ratio_model",
        "Calculate the model of the flip ratio experiments and check that it gives "
        "magnetic scattering (not all calculated flip ratios equal to 1); when no atom has a "
        "susceptibility tensor, give the magnetic atoms an isotropic one (Lande factor of the ion "
        "from the knowledge base) with the best start value; asks the user for a zero magnetic "
        "field or polarization and proposes the magnetic atoms.",
        tool_check_flip_ratio_model,
        {"experiment": {"type": "string",
                        "description": "Name of the experiment; empty for all with flip ratios."},
         "field": {"type": "number", "description": "Magnetic field, T."},
         "polarization": {"type": "number", "description": "Polarization of the beam."},
         "magnetic_atoms": {"type": "array", "items": {"type": "string"},
                            "description": "Labels of the magnetic atoms."},
         "lande": {"type": "number", "description": (
             "Lande factor of all the magnetic atoms; by default that of the ion of each atom "
             "in the knowledge base (2 when not known).")}},
        flag_object_changed=True),
    AssistantTool(
        "check_polarized_powder_model",
        "Polarized powder in a magnetic field (patterns up and down): check that the model gives "
        "magnetic scattering; when no atom has a model of the induced moments, give the magnetic "
        "atoms an isotropic susceptibility tensor (Lande factor of the ion from the knowledge base) "
        "with the best start value; asks the user for a zero field or polarization and proposes "
        "the magnetic atoms. Says when data at several fields and temperatures call for the "
        "g-tensor or the crystal field.",
        tool_check_polarized_powder_model,
        {"experiment": {"type": "string",
                        "description": "Name of the experiment; empty for all polarized powders."},
         "field": {"type": "number", "description": "Magnetic field, T."},
         "polarization": {"type": "number", "description": "Polarization of the beam."},
         "magnetic_atoms": {"type": "array", "items": {"type": "string"},
                            "description": "Labels of the magnetic atoms."},
         "lande": {"type": "number", "description": (
             "Lande factor of all the magnetic atoms; by default that of the ion of each atom "
             "in the knowledge base (2 when not known).")}},
        flag_object_changed=True),
    AssistantTool(
        "check_twin_time_reversal",
        "For flip ratio experiments with twin domains (jana_twin): calculate chi-square with "
        "the time reversal +1 and -1 of every domain (-1 reverses its ordered moments, e.g. "
        "antiferromagnetic or field-selected domains) and keep the better one.",
        tool_check_twin_time_reversal,
        {"experiment": {"type": "string",
                        "description": "Name of the experiment; empty for all with flip ratios."},
         "apply": {"type": "boolean",
                   "description": "Write the better time reversal (yes by default); no only reports."}},
        flag_object_changed=True),
    AssistantTool(
        "estimate_absorption",
        "Estimate whether single crystal data (intensities, flip ratios, data for MEM) need an "
        "absorption correction: mu from the structure, transmission of the crystal, change of "
        "chi_sq/n when absorption is ignored and a test of the equivalent reflections; asks the "
        "size of the crystal when it is not given. Changes nothing.",
        tool_estimate_absorption,
        {"experiment": {"type": "string",
                        "description": "Name of the experiment; empty for all single crystal ones."},
         "crystal_size": {"type": "number", "description": "Mean size of the crystal, mm."}}),
    AssistantTool(
        "apply_absorption_correction",
        "Switch on the absorption correction of single crystal experiments (exptl_absorpt, "
        "exptl_crystal): a sphere or an ellipsoid of the given sizes; mu is calculated from the "
        "measured crystal (phase of the experiment); asks the sizes of the crystal when they are unknown.",
        tool_apply_absorption_correction,
        {"correction_type": {"type": "string", "enum": ["gaussian", "sphere", "none"],
                             "description": "'gaussian' (ellipsoid), 'sphere' or 'none' (switch "
                                            "off); empty: by the sizes."},
         "sizes": {"type": "array", "items": {"type": "number"},
                   "description": "Sizes of the crystal, mm: the diameter or the largest, middle "
                                  "and smallest dimensions."},
         "direction_max": {"type": "array", "items": {"type": "number"},
                           "description": "Direction of the largest dimension, Cartesian x || a*, z || c."},
         "direction_mid": {"type": "array", "items": {"type": "number"},
                           "description": "Direction of the middle dimension."},
         "mu": {"type": "number", "description": "Linear absorption coefficient, 1/mm; only to "
                                         "replace mu calculated from the crystal (Gd, Sm, Eu, Cd, Dy)."},
         "experiment": {"type": "string",
                        "description": "Name of the experiment; empty for all single crystal ones."}},
        flag_object_changed=True),
    AssistantTool(
        "set_chi_type",
        "Set the type of the susceptibility tensors: 'Ciso' (isotropic, only chi_11 is "
        "refined) or 'Cani' (anisotropic, the components allowed by the symmetry of the site).",
        tool_set_chi_type,
        {"chi_type": {"type": "string", "enum": ["Ciso", "Cani"]},
         "atoms": {"type": "string",
                   "description": "Labels of the atoms; empty for all atoms with a susceptibility."}},
        required=("chi_type", ), flag_object_changed=True),
    AssistantTool(
        "show_model",
        "Show the object, or one data block, in rcif format.",
        tool_show_model,
        {"block": {"type": "string",
                   "description": "Name of a data block; empty for all."}}),
    AssistantTool(
        "add_atom",
        "Add an atom to the atom_site loop of a crystal.",
        tool_add_atom,
        {"crystal": {"type": "string", "description": "Name of the crystal data block."},
         "label": {"type": "string"},
         "type_symbol": {"type": "string", "description": "Element or ion, e.g. Fe3+."},
         "fract_x": {"type": "number"},
         "fract_y": {"type": "number"},
         "fract_z": {"type": "number"},
         "occupancy": {"type": "number"},
         "adp_type": {"type": "string", "enum": ["Biso", "Uiso"],
                      "description": "By default as the other atoms."},
         "b_iso_or_equiv": {"type": "number",
                            "description": "Isotropic B (or U for Uiso), Å²."}},
        required=("crystal", "label", "type_symbol", "fract_x", "fract_y",
                  "fract_z"),
        flag_object_changed=True),
    AssistantTool(
        "add_item",
        "Add a row to a loop of a data block (the loop is created when there is none) or "
        "a single item, of any category: atom_rho_multipole, atom_local_axes, "
        "atom_site_scat, atom_site_susceptibility, extinction, ... describe_category "
        "gives the attributes of a category; the values are given by their names. "
        "Mandatory values that are not given are asked from the user.",
        tool_add_item,
        {"category": {"type": "string", "description": "Name of the category, e.g. atom_rho_multipole."},
         "block": {"type": "string",
                   "description": "Data block; empty when only one data block can have the category."},
         "values": {"type": "object",
                    "description": 'Values of the attributes, e.g. {"atom_label": "Fe", '
                                   '"atom_type_symbol": "Fe3+", "orbital": "3d"}.'}},
        required=("category", ), flag_object_changed=True, flag_extra_arguments=True),
    AssistantTool(
        "remove_item",
        "Remove a row of a loop, a whole loop or a single item from a data block.",
        tool_remove_item,
        {"path": {"type": "string",
                  "description": "e.g. crystal_fe.atom_rho_multipole[Fe] for a row, "
                                 "crystal_fe.atom_rho_multipole for the loop."}},
        required=("path", ), flag_object_changed=True),
    AssistantTool(
        "calculate_structure_factor",
        "Nuclear structure factor F_N (complex, |F_N|, |F_N|^2) of one "
        "reflection hkl for the crystals of the object.",
        tool_calculate_structure_factor,
        {"h": {"type": "number"}, "k": {"type": "number"},
         "l": {"type": "number"},
         "hkl": {"type": "string",
                 "description": "The indices as text, e.g. '5 0 3'; "
                                "instead of h, k, l."},
         "crystal": {"type": "string",
                     "description": "Name of the crystal; empty for all."}}),
    AssistantTool(
        "list_atoms_in_unit_cell",
        "All atoms of the unit cell made by the symmetry elements (the "
        "structure in P1): fractional coordinates and ordered moments of "
        "every atom; nothing is changed. For distances and angles use "
        "report_distances_and_angles.",
        tool_list_atoms_in_unit_cell,
        {"crystal": {"type": "string",
                     "description": "Name of the crystal; empty for all."},
         "atoms": {"type": "string",
                   "description": "Labels of atom_site to list, e.g. 'N1 C1'; "
                                  "empty for all atoms."}}),
    AssistantTool(
        "report_distances_and_angles",
        "Interatomic distance (2 atoms, 'N1 C1'), bond angle (3 atoms, the "
        "vertex in the middle), torsion angle (4 atoms) with standard "
        "uncertainties and symmetry operations, the closest equivalent atoms "
        "taken; one atom: its neighbours (bonds) and the angles between them; "
        "no atoms: all bonds and angles; hydrogen_bonds: the D-H...A bonds. "
        "Nothing is changed (method add_distances_and_angles stores them).",
        tool_report_distances_and_angles,
        {"atoms": {"type": "string",
                   "description": "Labels of atom_site: 'N1 C1', 'O1 Fe1 O2', 'Fe1' "
                                  "or empty for all."},
         "max_distance": {"type": "number",
                          "description": "Largest bond length, Å; 3 by default."},
         "angles": {"type": "boolean",
                    "description": "Angles between the bonds; true by default."},
         "cif": {"type": "boolean",
                 "description": "As CIF loops _geom_bond, _geom_angle, _geom_torsion."},
         "hydrogen_bonds": {"type": "boolean",
                            "description": "Hydrogen bonds D-H...A instead."},
         "crystal": {"type": "string",
                     "description": "Name of the crystal; empty for all."}}),
    AssistantTool(
        "convert_to_p1",
        "Add a copy of a crystal in space group P1: every atom of the unit "
        "cell becomes a separate atom ('Fe1_1', 'Fe1_2', ...) with rotated "
        "anisotropic displacement parameters, moments and susceptibility "
        "tensors.",
        tool_convert_to_p1,
        {"crystal": {"type": "string",
                     "description": "Name of the crystal; may be empty when there is one."},
         "name": {"type": "string",
                  "description": "Data name of the new crystal; by default the old one with '_p1'."}},
        flag_object_changed=True),
    AssistantTool(
        "report_ellipsoids",
        "Principal axes of the atomic ellipsoids: displacement ellipsoids "
        "(kind 'ADP': U_i, rms displacements) or magnetization ellipsoids "
        "of the susceptibility tensors (kind 'susceptibility': |χ_i| and the "
        "moments induced by a field), with their directions in Cartesian and "
        "crystal axes; for the atoms of atom_site or of the whole unit cell.",
        tool_report_ellipsoids,
        {"kind": {"type": "string", "enum": ["ADP", "susceptibility"]},
         "crystal": {"type": "string",
                     "description": "Name of the crystal; empty for all."},
         "unit_cell": {"type": "boolean",
                       "description": "For every atom of the unit cell (orientations "
                                      "of the equivalent atoms)."},
         "field": {"type": "number",
                   "description": "Magnetic field, T, for the induced moments; 1 by default."}}),
    AssistantTool(
        "add_crystal_from_cod",
        "Download a crystal structure from the Crystallography Open "
        "Database (COD, needs internet) and add it to the object as a "
        "crystal data block.",
        tool_add_crystal_from_cod,
        {"formula": {"type": "string",
                     "description": "Chemical formula, e.g. 'Al', 'TiO2'; "
                                    "the first COD entry is taken."},
         "cod_id": {"type": "string",
                    "description": "COD number, e.g. '9008460'; instead of "
                                   "the formula."},
         "name": {"type": "string",
                  "description": "Name of the new data block; by default "
                                 "the formula."}},
        flag_object_changed=True, flag_outside_object=True),
    AssistantTool(
        "add_fullprof_files",
        "Convert FullProf files (.pcr and the data file) to CrysPy: add the "
        "crystals and the powder pattern of the .pcr file to the object, to "
        "cross-check a FullProf refinement in CrysPy (nuclear phases, constant "
        "wavelength neutrons or X-rays).",
        tool_add_fullprof_files,
        {"file_pcr": {"type": "string", "description": "The .pcr file of FullProf."},
         "file_data": {"type": "string",
                       "description": "The data file; by default the one named in the .pcr file."}},
        flag_object_changed=True, flag_outside_object=True),
    AssistantTool(
        "save_fullprof_files",
        "Convert the object to FullProf: export the crystals and the powder "
        "experiments as FullProf files (.pcr and .dat), to cross-check the "
        "calculation of CrysPy in FullProf.",
        tool_save_fullprof_files,
        {"file_pcr": {"type": "string", "description": "The .pcr file to write."}},
        flag_outside_object=True),
    AssistantTool(
        "list_methods",
        "List the methods of the data blocks, loops and items of the object (e.g. "
        "define_background_points of a powder experiment, define_points of pd_background) "
        "with their arguments; call one with call_method.",
        tool_list_methods,
        {"path": {"type": "string", "description": (
            "Path of a data block, loop or item: 'pd_pnd', 'pd_pnd.pd_background'; or a "
            "category for all of them: 'pd_background'; empty for all. Never a class name.")},
         "class_name": {"type": "string", "description": (
             "Class of the blocks, for all blocks of this class: 'Pd', 'PdBackgroundL'.")},
         "pattern": {"type": "string",
                     "description": ("A word of the name or the description of the method, "
                                     "or of the block, e.g. 'background'.")}}),
    AssistantTool(
        "call_method",
        "Call a method from list_methods of a data block, loop or item; its arguments "
        "are further arguments (e.g. \"step_ttheta\": 2). Items of the object the method "
        "needs (as pd_meas) are found by themselves, missing values are asked from the user.",
        tool_call_method,
        {"method": {"type": "string", "description": "Name of the method."},
         "path": {"type": "string", "description": (
             "Path of a data block, loop or item: 'pd_pnd', 'pd_pnd.pd_background'; or a "
             "category ('pd_background') or empty to call it for every block that has it. "
             "Never a class name.")},
         "class_name": {"type": "string", "description": (
             "Class of the blocks, to call it for every block of this class: 'Pd'.")}},
        required=("method", ), flag_object_changed=True, flag_extra_arguments=True),
    AssistantTool(
        "check_requirements",
        "Check what the object already has and what is missing for a category "
        "(atom_rho_multipole, texture_sh_coefficient, ...) or for a method or a procedure "
        "that adds a description (multipoles, texture, magnetic broadening, ...): the CIF "
        "categories it needs and adds, and the possible values (as the atoms that can get "
        "multipoles).",
        tool_check_requirements,
        {"name": {"type": "string", "description": "Name of the category, the method or the procedure."},
         "path": {"type": "string", "description": (
             "Data block of the method ('crystal_mnf2'); empty for all.")}},
        required=("name", )),
    AssistantTool(
        "list_procedures",
        "List CrysPy procedures that can be run on the object "
        "(MEM, simulations, reports, ...).",
        tool_list_procedures),
    AssistantTool(
        "run_procedure",
        "Run a CrysPy procedure from list_procedures by its name; its "
        "parameters are further arguments (e.g. \"iteration_max\": 500). "
        "Missing values are asked from the user; results that are rcif "
        "objects are given in rcif format.",
        tool_run_procedure,
        {"name": {"type": "string"}}, required=("name", ),
        flag_object_changed=True, flag_extra_arguments=True),
    AssistantTool(
        "read_result",
        "Read a part of a long result of an earlier action that was shown cut, with "
        "\"[... more lines not shown: read_result id ...]\" at its end: the lines from a line, "
        "or only the lines with some words (a parameter, a reflection, a data block).",
        tool_read_result,
        {"id": {"type": "string",
                "description": "Id of the result, as \"r3\" in \"Result of refine [r3]\"."},
         "from_line": {"type": "integer", "minimum": 1,
                       "description": "First line to read (default 1)."},
         "words": {"type": "string",
                   "description": "Words, separated by spaces: only the lines with one of them."}},
        required=("id", ), flag_object_needed=False),
]


def take_assistant_tool(name: str) -> AssistantTool | None:
    for tool in L_ASSISTANT_TOOLS:
        if tool.name == name:
            return tool
    return None


def assistant_tools() -> list[dict]:
    """Descriptions of the tools for a chat model (JSON schema format)."""
    return [tool.to_dict() for tool in L_ASSISTANT_TOOLS]


# special tools given with a request, and the length of their descriptions
N_MATCHING_TOOLS = 3
N_CHAR_TOOL_DESCRIPTION = 300


# a word of at most so many tools (names and descriptions) is specific
N_RARE_WORD_TOOLS = 2


def count_tools_with_word(word: str) -> int:
    """Number of tools with the word (stem) in the name or the description."""
    return sum(1 for tool in L_ASSISTANT_TOOLS if score_text(tool.name, tool.description, [word]))


def find_matching_tools(request: str, max_tools: int = N_MATCHING_TOOLS) -> list[AssistantTool]:
    """Special tools (not in CORE_TOOLS) that fit a request, best first,
    with the rules of methods.find_matching_methods: at least two words of
    the request in the name and the description, at least one meaningful
    word in the name ('Is an absorption correction needed?' finds
    estimate_absorption, 'Load the crystal from COD' add_crystal_from_cod),
    only the tools close to the best one. One word is enough only when it
    is rare among the descriptions of all tools ('COD'), not a common one
    ('cell', 'parameter', 'structure'). The found words should weigh
    enough among the request words (methods.covers_request): 'add' and
    'atom' do not make add_atom an answer to 'Add the magnetic form factor
    through multipoles for the atom Cu'."""
    l_word = take_request_words(request)
    if len(l_word) == 0:
        return []
    l_found = []
    n_min = 1 if len(l_word) == 1 else 2
    d_weight = take_word_weights(l_word)
    for tool in L_ASSISTANT_TOOLS:
        if tool.flag_core:
            continue
        n_name, n_generic = count_name_words(tool.name, l_word)
        score = score_text(tool.name, tool.description, l_word)
        if n_name == 0:
            continue
        if score < n_min and not any(count_tools_with_word(word) <= N_RARE_WORD_TOOLS
                                     for word in l_word if score_text(tool.name, "", [word])):
            continue
        l_word_found = [word for word in l_word if score_text(tool.name, tool.description, [word])]
        if not covers_request(l_word_found, l_word, d_weight):
            continue
        l_found.append((score + n_name + 0.5 * n_generic, tool.name, tool))
    if len(l_found) == 0:
        return []
    l_found.sort(key=lambda item: (-item[0], item[1]))
    score_best = l_found[0][0]
    return [tool for score, _, tool in l_found if score >= score_best - 1][:max_tools]


def form_tool_signature(tool: AssistantTool) -> str:
    """'name(argument, optional?)'."""
    l_argument = [name if name in tool.required else f"{name:}?" for name in tool.parameters]
    return f"{tool.name:}({', '.join(l_argument):})"


def form_matching_tools_text(request: str, max_tools: int = N_MATCHING_TOOLS) -> str:
    """Text of find_matching_tools for the prompt of a language model.

    The text is given with the request; it is '' when no special tool fits.

    Parameters
    ----------
    request : str
        The request of the user.
    max_tools : int
        Maximal number of tools.
    """
    l_tool = find_matching_tools(request, max_tools)
    if len(l_tool) == 0:
        return ""
    ls_out = ["Actions that may do this:"]
    for tool in l_tool:
        description = " ".join(tool.description.split())
        if len(description) > N_CHAR_TOOL_DESCRIPTION:
            description = description[:N_CHAR_TOOL_DESCRIPTION].rsplit(" ", 1)[0] + " ..."
        ls_out.append(f"- {form_tool_signature(tool):}: {description:}")
    return "\n".join(ls_out)


def assistant_tools_as_text() -> str:
    """Compact description of the tools for the prompt of a small model."""
    return "\n".join(tool.to_short_text() for tool in L_ASSISTANT_TOOLS)


TEXT_KEYS = ("text", "label", "name", "value")  # the text of an object given for a string


def take_text(value) -> str:
    """A value as text; a model may write a text as an object, e.g. an option
    of a question as {"text": ..., "action": ...}: then its text."""
    if isinstance(value, dict):
        for key in TEXT_KEYS:
            if key in value:
                return str(value[key])
    return str(value)


CONJUNCTIONS = frozenset(("and", "&", "и", "et", "und"))


def take_array_words(text: str, d_param: dict) -> list[str]:
    """The values of an array written as text: 'Ho1, Ti1', '[Ho1 Ti1]' or
    'Ho1 and Ti1' (a conjunction is no value unless it is a possible one)."""
    l_word = [word for word in re.split(r"[\s,;]+", text.strip(" []()")) if word != ""]
    l_enum = [str(item).lower() for item in d_param.get("items", {}).get("enum", [])]
    return [word for word in l_word if word.lower() not in CONJUNCTIONS or word.lower() in l_enum]


def convert_argument(value, d_param: dict):  # noqa: C901, PLR0912
    """Value of the argument of the type given by its JSON schema; raises
    ValueError or TypeError when it does not fit.

    Keys of d_param: "type" (a list with "null" accepts None, also given as
    'none', 'null', 'identity' or '-'), "items", "minItems", "maxItems"
    (arrays), "minimum", "maximum" (numbers), "enum" and "aliases" ({item
    of enum: [words]}: the item whose word is in the answer)."""
    s_type = d_param.get("type", "string")
    if isinstance(s_type, list):
        if "null" in s_type and (value is None or (
                isinstance(value, str) and value.strip().lower() in NULL_WORDS)):
            return None
        l_type = [item for item in s_type if item != "null"]
        d_param = dict(d_param, type=l_type[0] if l_type else "string")
        return convert_argument(value, d_param)
    if s_type == "array":
        if isinstance(value, str):
            value = take_array_words(value, d_param)
        l_value = [convert_argument(item, d_param.get("items", {}))
                   for item in value]
        n_min = d_param.get("minItems", 0)
        n_max = d_param.get("maxItems", len(l_value))
        if not n_min <= len(l_value) <= n_max:
            s_number = (f"{n_min:}" if n_min == n_max
                        else f"from {n_min:} to {n_max:}")
            raise ValueError(f"{s_number:} values are expected, "
                             f"{len(l_value):} are given.")
        return l_value
    if s_type == "object":
        if isinstance(value, str):  # '{"atom_label": "Fe"}' written as text
            try:
                value = json.loads(value)
            except json.JSONDecodeError:
                raise ValueError(f"'{value:}' is not a JSON object.") from None
        if not isinstance(value, dict):
            raise ValueError(f"'{value:}' is not a JSON object.")
        return value
    if s_type in ("number", "integer"):
        s_kind = "a number" if s_type == "number" else "an integer"
        if isinstance(value, str) and s_type == "number" and \
                RE_FRACTION.match(value):  # '1/3', exact for k vectors
            value = float(Fraction(value.replace(" ", "")))
        if isinstance(value, str):  # '2.36 A': the only number with its unit
            l_number = RE_NUMBER.findall(value)
            if len(l_number) == 1:
                value = l_number[0]
        try:
            out: Any = float(value) if s_type == "number" else int(value)
        except ValueError:
            raise ValueError(f"'{value:}' is not {s_kind:}.") from None
        if "minimum" in d_param and out < d_param["minimum"]:
            raise ValueError(f"{out:g} is less than {d_param['minimum']:g}.")
        if "maximum" in d_param and out > d_param["maximum"]:
            raise ValueError(f"{out:g} is more than {d_param['maximum']:g}.")
    elif s_type == "boolean":
        if isinstance(value, str):
            return value.strip().lower() in ("true", "yes", "1")
        return bool(value)
    else:
        out = take_text(value)
    if "enum" in d_param:
        d_enum = {str(item).lower(): item for item in d_param["enum"]}
        if str(out).lower() not in d_enum:
            s_lower = str(out).lower()
            for item, l_word in d_param.get("aliases", {}).items():
                if any(re.search(rf"(?<!\w){re.escape(str(word).lower()):}(?!\w)", s_lower)
                       for word in l_word):
                    return item
            raise ValueError(f"'{out:}' is not one of: "
                             f"{', '.join(str(item) for item in d_param['enum']):}.")
        out = d_enum[str(out).lower()]
    return out


def take_leading_vector(text: str, d_missing: dict) -> str | None:
    """The numbers of the vector an answer starts with when a comment
    follows: '0 0 1/2' of 'k = (0, 0, 1/2), the vector of the satellites'.
    None when the question is not of a fixed number of numbers, the answer
    does not start with them or its comment gives another vector."""
    s_type = d_missing.get("type")
    if isinstance(s_type, list):  # ["array", "null"]
        s_type = next((item for item in s_type if item != "null"), None)
    n_number = d_missing.get("minItems")
    if s_type != "array" or d_missing.get("items", {}).get("type") != "number" or \
            not n_number or d_missing.get("maxItems") != n_number:
        return None
    s_number = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:/\d+)?"
    # n numbers in a row, not the digits of a word (Ho3+, ho2ti2o7)
    s_vector = rf"(?<![\w./]){s_number:}(?:[\s,;]+{s_number:}){{{n_number - 1:}}}(?![\w/])"
    s_name = re.escape(str(d_missing.get("name", "")))
    s_prefix = rf"(?:{s_name:}\s*(?:=|:|is)\s*)?" if s_name else ""
    match = re.match(rf"\s*{s_prefix:}[\[(]?\s*({s_vector:})\s*[\])]?(?![\s,;]*{s_number:})",
                     text, flags=re.IGNORECASE)
    if match is None or re.search(s_vector, text[match.end():]):
        return None
    return match.group(1)


def convert_assistant_answer(d_missing: dict, text: str):
    """Value of the answer of the user to a question of 'missing'.

    Raises ValueError with a message for the user when the answer does not
    fit. An answer to a question of a vector of numbers may go on with a
    comment ('0 0 0 (the Gamma point)', 'k = (0, 0, 1/2) from the
    satellites'): the vector it starts with is taken.

    Parameters
    ----------
    d_missing : dict
        The question, an item of 'missing' of call_assistant_tool; its
        key "not_known" is the value of an answer 'not known', 'not sure'.
    text : str
        The answer of the user.
    """
    if "not_known" in d_missing and RE_NOT_KNOWN.match(text):
        return d_missing["not_known"]  # 'not known', 'not sure': the value the question gives for it
    try:
        return convert_argument(text.strip(), d_missing)
    except (TypeError, ValueError) as error:
        error_answer: Exception = error
        s_vector = take_leading_vector(text, d_missing)
        if s_vector is not None:
            try:
                return convert_argument(s_vector, d_missing)
            except (TypeError, ValueError) as error_vector:
                error_answer = error_vector
        message = str(error_answer)
        if d_missing.get("hint"):
            message = f"{message:} Expected: {d_missing['hint']:}."
        raise ValueError(message) from error_answer


def form_missing(name: str, d_param: dict) -> dict:
    """The dict of 'missing' for the argument of a tool."""
    d_missing = {"name": name,
                 "question": d_param.get("question", f"the {name.replace('_', ' '):}")}
    d_missing.update({key: d_param[key] for key in MISSING_KEYS
                      if key in d_param})
    if "hint" not in d_missing and d_param.get("description"):
        d_missing["hint"] = d_param["description"]
    return d_missing


def form_missing_text(name: str, l_missing: list[dict],
                      message: str = "") -> str:
    s_question = "; ".join(d_missing["question"] for d_missing in l_missing)
    s_text = f"{name:} needs to know: {s_question:}{'' if s_question.endswith('?') else '.':}"
    return f"{message:}\n{s_text:}" if message else s_text


def call_assistant_tool(cryspy_object, name: str,
                        arguments: dict | None = None, *,
                        ask_required: bool = False,
                        progress: Callable | None = None) -> dict:
    """Run a tool by name with arguments from a chat model.

    Never raises: errors are returned as text, so that the model can read
    them and correct the call.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object the tool works on.
    name : str
        Name of the tool (L_ASSISTANT_TOOLS).
    arguments : dict, optional
        Arguments of the tool as given by the model.
    ask_required : bool
        The user called the tool (not a model), so every required argument
        that is not given is asked ('missing'), not only those with
        "question".
    progress : Callable, optional
        progress(info) of long tools (refine: after every iteration, info as
        in rhochi_rietveld_refinement); returning False stops the tool,
        which reports that it was stopped.

    Returns
    -------
    dict
        Keys 'text', 'flag_object_changed', 'flag_error' (True if the tool
        did not do what was asked: the text starts with "Error"; a chat
        program must not report such a call as done) and 'missing' (the
        arguments to ask the user, see the module docstring; an empty list
        when nothing is missing), 'metrics' (numbers of the result:
        "chi_sq", "n_point", "chi_sq_per_n", "chi_sq_per_n_previous",
        "chi_sq_per_n_change", "r_f2" and "r_f2_previous" ({data block:
        R_F2} of single crystals), "n_refined", "max_correlation",
        "warnings", "fit" ("model" or "profile matching": chi_sq/n of
        different fits are not compared); see history.form_metrics; empty for tools without
        numbers) and, when the tool raised an exception, 'error_type' (its
        class name). Other keys of a tool's result are passed on as they
        are; the text always says everything the model needs.
    """
    result = run_assistant_tool(cryspy_object, name, arguments, ask_required=ask_required,
                                progress=progress)
    result["flag_error"] = str(result["text"]).startswith("Error")
    if result["flag_error"]:
        # a block of no known type is often why a procedure finds no experiment
        s_note = form_unknown_blocks_note(cryspy_object)
        if s_note and s_note not in result["text"]:
            result["text"] = f"{result['text']}\n{s_note}"
    result.setdefault("missing", [])
    result.setdefault("metrics", {})
    return result


def form_tool_error(name: str, error: Exception, flag_object_changed: bool) -> dict:
    """The answer of a tool that failed; an error CrysPy did not foresee
    (not CrysPyError) also says where it happened, for the developers: the
    book of complaints keeps the text of the failed action."""
    text = f"Error in {name:}: {type(error).__name__:}: {error:}"
    place = "" if isinstance(error, CrysPyError) else take_error_place(error)
    d_out: dict[str, Any] = {"text": f"{text:} (at {place:})" if place else text,
                             "flag_object_changed": flag_object_changed, "error_type": type(error).__name__}
    if place:
        d_out["error_place"] = place
    return d_out


def take_error_place(error: BaseException) -> str:
    """'cryspy/refinement/experiments/pd.py:234 calc_chi_sq_for_pd_by_dictionary':
    the deepest frame of the traceback in the code of CrysPy; "" outside it."""
    package = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    l_frame = [frame for frame in traceback.extract_tb(error.__traceback__)
               if os.path.abspath(frame.filename).startswith(package + os.sep)]
    if not l_frame:
        return ""
    frame = l_frame[-1]
    path = os.path.relpath(os.path.abspath(frame.filename), os.path.dirname(package)).replace(os.sep, "/")
    return f"{path:}:{frame.lineno:} {frame.name:}"


def run_assistant_tool(cryspy_object, name: str, arguments: dict | None = None,  # noqa: PLR0912
                       ask_required: bool = False, progress: Callable | None = None) -> dict:
    tool = take_assistant_tool(name)
    if tool is None:
        return {"text": f"Error: unknown tool '{name:}'. Known tools: "
                        + ", ".join(tool.name for tool in L_ASSISTANT_TOOLS),
                "flag_object_changed": False}
    if tool.flag_object_needed and cryspy_object is None:
        return {"text": "Error: no CrysPy object is loaded.",
                "flag_object_changed": False}
    if not isinstance(arguments, dict):
        arguments = {}
    kwargs = {}
    try:
        for key, value in arguments.items():
            if key in tool.parameters:
                kwargs[key] = convert_argument(value, tool.parameters[key])
            elif tool.flag_extra_arguments:
                kwargs[key] = value
    except (TypeError, ValueError) as error:
        return {"text": f"Error in arguments of {name:}: {error:}",
                "flag_object_changed": False}
    # a class name is never taken as a path ('Cell' is not 'cell'): one kind
    # of name for one block, otherwise a path is not unique
    s_class = explain_class_name(cryspy_object, str(kwargs.get("path", "")))
    if s_class:
        return {"text": f"Error in arguments of {name:}: {s_class:} {PATH_RULE:}",
                "flag_object_changed": False}
    l_missing = [key for key in tool.required if key not in kwargs]
    l_ask = [key for key in l_missing if ask_required or "question" in tool.parameters[key]]
    if len(l_missing) > len(l_ask):
        return {"text": f"Error: {name:} needs arguments: {', '.join(l_missing):}",
                "flag_object_changed": False}
    if len(l_ask) > 0:
        l_missing = [form_missing(key, tool.parameters[key]) for key in l_ask]
        return {"text": form_missing_text(name, l_missing),
                "flag_object_changed": False, "missing": l_missing}
    if progress is not None and "progress" in inspect.signature(tool.function).parameters:
        kwargs["progress"] = progress
    s_background = define_background_first(cryspy_object, name, kwargs)
    n_checkpoint = take_history(cryspy_object).n_checkpoint if cryspy_object is not None else 0
    d_out = call_tool_function(tool, cryspy_object, kwargs)
    if cryspy_object is not None and (d_out["flag_object_changed"] or s_background) \
            and take_history(cryspy_object).n_checkpoint == n_checkpoint:
        mark_data_stale(cryspy_object)  # changed without a calculation: diagnose_fit calculates again
    if s_background:  # an error stays first: a text starting with "Error" is a failed call
        flag_error = str(d_out["text"]).startswith("Error")
        d_out["text"] = (f"{d_out['text']:}\n{s_background:}" if flag_error
                         else f"{s_background:}\n{d_out['text']:}")
        d_out["flag_object_changed"] = True
    return d_out


def call_tool_function(tool: AssistantTool, cryspy_object, kwargs: dict) -> dict:
    """The answer of the tool to the arguments kwargs: a dict with 'text'
    and 'flag_object_changed' (see run_assistant_tool)."""
    name = tool.name
    try:
        text = tool.function(cryspy_object, **kwargs)
    except ArgumentsNeeded as error:
        return {"text": form_missing_text(name, error.l_missing, error.message),
                "flag_object_changed": False, "missing": error.l_missing}
    except Exception as error:  # noqa: BLE001 (the error is the answer of the tool to the model)
        logger.debug("Tool %s failed", name, exc_info=True)
        return form_tool_error(name, error, tool.flag_object_changed)
    if isinstance(text, dict):  # a tool with numbers: {"text", "metrics", ...}
        return dict(text, flag_object_changed=tool.flag_object_changed)
    return {"text": text, "flag_object_changed": tool.flag_object_changed}
