"""The state of the model as facts of the object, for the report of an analysis.

A program that keeps a report of an analysis (Rock and Roll of CrysPy
Editor) writes this part itself at the end of a session: the agent that
plays the person writes only the interpretation, and a number of the report
is never one a model invented or took from another calculation.
"""
import math

from cryspy.assistant import experiments
from cryspy.assistant.tool_base import format_value
from cryspy.cif.base.parameter_paths import take_parameter_records
from cryspy.numerics.strings import value_error_mark_to_string

L_RESOLUTION = ("u", "v", "w", "x", "y")
L_ASYMMETRY = ("p1", "p2", "p3", "p4")
L_CELL_LENGTHS = ("length_a", "length_b", "length_c")
L_CELL_ANGLES = ("angle_alpha", "angle_beta", "angle_gamma")


def format_parameter(item, attribute: str) -> str:
    """'10.4068(12)' of a refined parameter with its sigma, the value
    otherwise; '-' when the item has no such attribute."""
    if item is None or not item.is_attribute(attribute):
        return "-"
    value = float(getattr(item, attribute))
    sigma = float(getattr(item, f"{attribute}_sigma", 0.) or 0.)
    if sigma > 0. and math.isfinite(sigma):
        return value_error_mark_to_string(value, sigma, "")
    return format_value(value)


def take_item(block, name: str):
    return getattr(block, name) if block.is_attribute(name) else None


def take_calculation(cryspy_object) -> tuple[dict, str]:
    """The calculation of the object at its present parameters, as the
    tool calculate does, and the error that stopped it ('' without one).
    An object without experiments or crystals, or with a phase that names
    no crystal, is not calculated."""
    from cryspy.assistant.tools import calculate_object
    if not experiments.take_crystals(cryspy_object) or not experiments.take_experiments(cryspy_object) or any(
            experiments.flag_experiment_without_crystal(cryspy_object, block)
            for block in experiments.take_experiments(cryspy_object)):
        return {}, ""
    try:
        return calculate_object(cryspy_object), ""
    except Exception as error:  # noqa: BLE001 - the state reports any error of the model
        return {}, f"{type(error).__name__}: {error}"


def describe_calculation(cryspy_object, block, l_without_peaks: list) -> str:
    """How the experiment is calculated: from its model, by profile
    matching (no atoms yet), or not (a phase without a crystal)."""
    if experiments.take_phases_without_crystal(cryspy_object, block):
        return "not calculated: a phase names no crystal"
    if experiments.flag_experiment_without_crystal(cryspy_object, block):
        return "not calculated: the pattern has no phase"
    if block.get_name() in l_without_peaks:
        return "profile matching (no atoms yet)"
    return "model"


def form_experiments_table(cryspy_object, d_result: dict, error: str) -> list[str]:
    l_without_peaks = experiments.take_experiments_without_peaks(cryspy_object)
    d_chi_sq = d_result.get("experiments", {})
    ls_out = ["| Experiment | Calculation | chi_sq/n | Points |", "|---|---|---|---|"]
    for block in experiments.take_experiments(cryspy_object):
        name = block.get_name()
        chi_sq, n_point = d_chi_sq.get(name, (None, 0))
        s_chi = f"{chi_sq / n_point:.4g}" if chi_sq is not None and n_point > 0 else "-"
        s_point = str(n_point) if chi_sq is not None else "-"
        ls_out.append(f"| {name} | {describe_calculation(cryspy_object, block, l_without_peaks)} | "
                      f"{s_chi} | {s_point} |")
    if error:
        ls_out.append(f"\nThe calculation failed: {error}")
    return ls_out


def count_atoms(crystal) -> int:
    """Atoms of nonzero occupancy (the placeholder X1 of a cell only is none)."""
    if not crystal.is_attribute("atom_site"):
        return 0
    return sum(1 for atom in crystal.atom_site.items
               if not atom.is_attribute("occupancy") or float(atom.occupancy) != 0.)


def form_crystals_table(cryspy_object) -> list[str]:
    ls_out = ["| Crystal | Space group | a, b, c (Å) | alpha, beta, gamma (°) | Atoms |", "|---|---|---|---|---|"]
    for crystal in experiments.take_crystals(cryspy_object):
        cell = take_item(crystal, "cell")
        space_group = take_item(crystal, "space_group")
        s_group = str(space_group.name_hm_alt) if space_group is not None and \
            space_group.is_attribute("name_hm_alt") else "-"
        s_length = ", ".join(format_parameter(cell, name) for name in L_CELL_LENGTHS)
        s_angle = ", ".join(format_parameter(cell, name) for name in L_CELL_ANGLES)
        n_atom = count_atoms(crystal)
        s_atom = str(n_atom) if n_atom > 0 else "none yet (cell only)"
        ls_out.append(f"| {crystal.get_name()} | {s_group} | {s_length} | {s_angle} | {s_atom} |")
    return ls_out


def form_powder_profile_table(cryspy_object) -> list[str]:
    """The profile of every 1D powder pattern: zero shift, resolution,
    asymmetry and the number of background points."""
    l_block = [block for block in experiments.take_experiments(cryspy_object) if type(block).__name__ == "Pd"]
    if not l_block:
        return []
    ls_out = ["| Experiment | Zero shift (°) | U, V, W, X, Y | p1, p2, p3, p4 | Background points |",
              "|---|---|---|---|---|"]
    for block in l_block:
        resolution, asymmetry = take_item(block, "pd_instr_resolution"), take_item(block, "pd_instr_reflex_asymmetry")
        background = take_item(block, "pd_background")
        n_point = len(background.items) if background is not None else 0
        ls_out.append(f"| {block.get_name()} | {format_parameter(take_item(block, 'setup'), 'offset_ttheta')} | "
                      f"{', '.join(format_parameter(resolution, name) for name in L_RESOLUTION)} | "
                      f"{', '.join(format_parameter(asymmetry, name) for name in L_ASYMMETRY)} | {n_point} |")
    return ls_out


def form_refined_table(cryspy_object) -> list[str]:
    l_record = [record for record in take_parameter_records(cryspy_object) if record.flag_refinement]
    if not l_record:
        return ["No parameter is marked for refinement."]
    ls_out = ["| Parameter | Value |", "|---|---|"]
    for record in l_record:
        sigma = float(record.sigma or 0.)
        s_value = value_error_mark_to_string(float(record.value), sigma, "") \
            if sigma > 0. and math.isfinite(sigma) else format_value(record.value)
        ls_out.append(f"| {record.path} | {s_value} |")
    return ls_out


def form_model_state(cryspy_object) -> str:
    """The state of the model as Markdown, the facts for the report of an analysis.

    The experiments with chi_sq/n, the crystals, the profile of the powder
    patterns and the parameters marked for refinement, written by the
    program and not by a language model. The object is calculated once at
    its present parameters, as the tool calculate does (an experiment whose
    crystals have no atoms yet by profile matching, the others from their
    model), so that every chi_sq/n belongs to this one calculation; its
    calculated data are those of the present parameters afterwards. A value
    refined has its sigma in brackets.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object of the file.

    Returns
    -------
    str
        Markdown with level-3 headings and tables; "" when the object has
        neither an experiment nor a crystal.
    """
    if not experiments.take_experiments(cryspy_object) and not experiments.take_crystals(cryspy_object):
        return ""
    d_result, error = take_calculation(cryspy_object)
    ls_out = []
    if experiments.take_experiments(cryspy_object):
        ls_out += ["### Experiments", "", *form_experiments_table(cryspy_object, d_result, error), ""]
    if experiments.take_crystals(cryspy_object):
        ls_out += ["### Crystals", "", *form_crystals_table(cryspy_object), ""]
    l_profile = form_powder_profile_table(cryspy_object)
    if l_profile:
        ls_out += ["### Profile of the powder patterns", "", *l_profile, ""]
    ls_out += ["### Parameters marked for refinement", "", *form_refined_table(cryspy_object)]
    return "\n".join(ls_out).strip()


def form_fit_summary(cryspy_object) -> str:
    """chi_sq/n of every experiment in one line, to compare models.

    A program that keeps the models tried in an analysis (Rock and Roll of
    CrysPy Editor) writes this line next to every saved model, so that the
    comparison uses numbers of a calculation and not of a language model.
    The object is calculated once at its present parameters, as by
    form_model_state.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object of the file.

    Returns
    -------
    str
        "pd_pd 2.31 (model); diffrn_h 1.05 (profile matching)" with
        chi_sq/n to four digits; "-" for an experiment not calculated, the
        error of a calculation that failed, "" without experiments.
    """
    l_experiment = experiments.take_experiments(cryspy_object)
    if not l_experiment:
        return ""
    d_result, error = take_calculation(cryspy_object)
    if error:
        return f"calculation failed: {error}"
    l_without_peaks = experiments.take_experiments_without_peaks(cryspy_object)
    d_chi_sq = d_result.get("experiments", {})
    ls_out = []
    for block in l_experiment:
        name = block.get_name()
        chi_sq, n_point = d_chi_sq.get(name, (None, 0))
        s_chi = f"{chi_sq / n_point:.4g}" if chi_sq is not None and n_point > 0 else "-"
        ls_out.append(f"{name} {s_chi} ({describe_calculation(cryspy_object, block, l_without_peaks)})")
    return "; ".join(ls_out)
