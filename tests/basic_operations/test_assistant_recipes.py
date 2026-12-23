"""Recipes and the history of refinements for AI assistants."""
import cryspy
from cryspy.assistant import history
from cryspy.assistant.parameters import take_parameter_record
from cryspy.assistant.recipes import check_recipe, take_recipe, take_recipes, take_step_warnings
from cryspy.assistant.tools import take_assistant_tool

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


def test_recipe_actions_are_tools():
    l_recipe = take_recipes()
    assert {"refine_structure", "refine_flip_ratio_nuclear", "choose_recipes"} <= {
        recipe.name for recipe in l_recipe}
    for recipe in l_recipe:
        assert check_recipe(recipe) == []
        assert len(recipe.steps) > 0
        for step in recipe.steps:
            for name, arguments in step.actions:
                tool = take_assistant_tool(name)
                assert tool is not None, f"{recipe.name}.{step.name}: unknown tool {name}"
                if not tool.flag_extra_arguments:
                    assert set(arguments) <= set(tool.parameters)


def test_every_recipe_file_of_cryspy_is_read_and_used():
    """A recipe file that does not parse is left out with a log message
    only: every file of recipe_files must be a correct recipe."""
    import glob
    import os

    from cryspy.assistant import recipes
    folder = os.path.join(os.path.dirname(recipes.__file__), "recipe_files")
    l_name = {recipe.name for recipe in take_recipes()}
    for path in glob.glob(os.path.join(folder, "*.txt")):
        recipe = recipes.read_recipe_file(path)
        assert check_recipe(recipe) == [], path
        assert recipe.name in l_name, path


def test_get_recipe_lists_steps():
    result = cryspy.call_assistant_tool(None, "get_recipe", {"name": "refine_structure"})
    assert not result["flag_error"]
    for step in take_recipe("refine_structure").steps:
        assert step.name in result["text"]
    assert "refine_structure" in cryspy.call_assistant_tool(None, "list_recipes")["text"]


def test_get_unknown_recipe_is_error_with_names():
    result = cryspy.call_assistant_tool(None, "get_recipe", {"name": "magic"})
    assert result["flag_error"]
    assert "refine_structure" in result["text"]


def test_run_unknown_recipe_raises():
    obj = cryspy.str_to_globaln(RCIF)
    try:
        cryspy.run_recipe(obj, "magic")
    except ValueError as error:
        assert "refine_structure" in str(error)
    else:
        raise AssertionError("ValueError is expected")


def test_snapshot_restores_values_sigmas_and_flags():
    obj = cryspy.str_to_globaln(RCIF)
    path = "crystal_fe.atom_site[Fe].b_iso_or_equiv"
    record = take_parameter_record(obj, path)
    history.keep_checkpoint(obj, {"chi_sq_per_n": 10.})
    record.set_refinement(True)  # marked after the checkpoint (refine_parameters)
    history.keep_snapshot(obj)
    record.set_value(-1.)  # as a refinement would do
    record.item.b_iso_or_equiv_sigma = 0.5
    history.keep_checkpoint(obj, {"chi_sq_per_n": 20.})
    snapshot = history.restore_snapshot(obj)
    assert snapshot is not None
    assert record.value == 0.3
    assert record.sigma == 0.
    assert not record.flag_refinement
    assert history.take_history(obj).d_metrics == {"chi_sq_per_n": 10.}
    assert history.restore_snapshot(obj) is None


def test_undo_without_refinement_is_error():
    obj = cryspy.str_to_globaln(RCIF)
    result = cryspy.call_assistant_tool(obj, "undo_refinement")
    assert result["flag_error"]


def test_chi_sq_per_point_is_compared():
    """The number of points may change: chi_sq/n is compared, not chi_sq."""
    obj = cryspy.str_to_globaln(RCIF)
    d_metrics = history.form_metrics({"chi_sq": 110., "n_point": 10}, obj,
                                     d_previous={"chi_sq_per_n": 10., "n_point": 5})
    assert d_metrics["chi_sq_per_n"] == 11.
    assert abs(d_metrics["chi_sq_per_n_change"] - 0.1) < 1e-12
    assert "chi_sq/n got worse" in " ".join(d_metrics["warnings"])
    text = history.format_metrics(d_metrics)
    assert "10 -> 11" in text and "worse" in text and "undo_refinement" in text
    # more points, a larger chi_sq, the same fit
    d_metrics = history.form_metrics({"chi_sq": 200.}, obj,
                                     d_previous={"chi_sq_per_n": 10., "n_point": 20})
    assert d_metrics["warnings"] == []
    assert "unchanged" in history.format_metrics(d_metrics)


def test_warnings_negative_adp_of_refined_parameters_only():
    obj = cryspy.str_to_globaln(RCIF)
    record_o = take_parameter_record(obj, "crystal_fe.atom_site[O].b_iso_or_equiv")
    record_o.set_value(-0.2)
    assert history.form_metrics({"chi_sq": 90.}, obj)["warnings"] == []
    record_o.set_refinement(True)
    s_warning = " ".join(history.form_metrics({"chi_sq": 90.}, obj)["warnings"])
    assert "atom_site[O].b_iso_or_equiv" in s_warning
    assert "atom_site[Fe]" not in s_warning


def test_unphysical_value_before_the_refinement_is_told():
    """A negative B of Tb was negative before the refinement too: the model
    undid the refinement, found the same value and set it to 0 by hand.
    The warning says which values were so before, for which undo does not
    help."""
    obj = cryspy.str_to_globaln(RCIF)
    path_o = "crystal_fe.atom_site[O].b_iso_or_equiv"
    path_fe = "crystal_fe.atom_site[Fe].b_iso_or_equiv"
    for path, value in ((path_o, -0.2), (path_fe, -0.1)):
        record = take_parameter_record(obj, path)
        record.set_value(value)
        record.set_refinement(True)
    d_before = {path_o: 0.3, path_fe: -0.1}  # O got negative now, Fe was negative before
    l_warning = history.form_metrics({"chi_sq": 90.}, obj, d_value_before=d_before)["warnings"]
    s_warning = " ".join(l_warning)
    assert f"Negative isotropic thermal parameters (unphysical): {path_fe}, {path_o}." in s_warning
    assert f"Already so before this refinement: {path_fe}" in s_warning
    assert "undo_refinement does not change them" in s_warning
    assert path_o not in s_warning.split("Already so")[1]
    # without the values before (a calculation) the warning is as it was
    assert "Already so" not in " ".join(history.form_metrics({"chi_sq": 90.}, obj)["warnings"])


class Reflection:
    def __init__(self, intensity, intensity_calc, excluded=False):
        self.intensity = intensity
        self.intensity_calc = intensity_calc
        self.excluded = excluded

    def is_attribute(self, name):
        return True


class Reflections:
    def __init__(self, items):
        self.items = items


def test_r_f2():
    """R_F2 = sum |I_obs - I_calc| / sum I_obs without excluded reflections."""
    loop = Reflections([Reflection(10., 8.), Reflection(30., 33.), Reflection(5., 50., excluded=True)])
    assert abs(history.calc_r_f2(loop) - 5. / 40.) < 1e-12
    assert history.calc_r_f2(Reflections([])) is None


def test_r_f2_change_is_a_warning():
    obj = cryspy.str_to_globaln(RCIF)
    d_metrics = {"chi_sq": 1., "r_f2": {"exp": 0.12}, "r_f2_previous": {"exp": 0.10}}
    s_warning = " ".join(history.find_warnings(d_metrics, obj))
    assert "R_F2 of exp got worse" in s_warning
    text = history.format_metrics(dict(d_metrics, warnings=[]))
    assert "R_F2 of exp: 0.1000 -> 0.1200 (+20 %, worse)" in text


def test_tools_without_numbers_have_empty_metrics():
    obj = cryspy.str_to_globaln(RCIF)
    result = cryspy.call_assistant_tool(obj, "summarize_object")
    assert result["metrics"] == {}


def test_run_recipe_reports_each_step():
    obj = cryspy.str_to_globaln(RCIF)
    l_step = []
    result = cryspy.run_recipe(obj, "refine_structure", callback=lambda *args: l_step.append(args))
    assert [args[:2] for args in l_step] == [(name, status) for name, status, _ in result["steps"]]


def test_condition_with_kinds_of_experiments():
    from cryspy.assistant.recipes import (
        check_condition_kinds,
        take_condition_kinds,
    )
    assert take_condition_kinds("powder_1d or tof; remark") == [("powder_1d",), ("tof",)]
    assert take_condition_kinds("single_crystal, unpolarized") == [("single_crystal", "unpolarized")]
    assert take_condition_kinds("the user asks for occupancies") is None
    obj = cryspy.str_to_globaln(RCIF)  # no experiments
    assert check_condition_kinds(obj, "powder_1d or tof") is False
    assert check_condition_kinds(obj, "peaks are shifted") is None


def test_set_start_values_only_for_zero_parameters():
    obj = cryspy.str_to_globaln(RCIF)
    call = cryspy.call_assistant_tool
    text = call(obj, "set_parameter", {"path": "b_iso", "value": 0.4, "if_zero": True})["text"]
    assert "No parameter matching 'b_iso' is zero" in text
    call(obj, "set_parameter", {"path": "atom_site[O].b_iso_or_equiv", "value": 0.})
    text = call(obj, "set_parameter", {"path": "b_iso", "value": 0.4, "if_zero": True})["text"]
    assert "Start value 0.4 set for 1 parameters" in text and "1 non-zero values kept" in text
    assert obj.crystal_fe.atom_site["O"].b_iso_or_equiv == 0.4
    assert obj.crystal_fe.atom_site["Fe"].b_iso_or_equiv == 0.3


def test_parameters_stuck_at_zero_are_named():
    from cryspy.assistant.history import find_stuck_at_zero
    obj = cryspy.str_to_globaln(RCIF)
    cryspy.call_assistant_tool(obj, "set_parameter", {"path": "atom_site[O].b_iso_or_equiv", "value": 0.})
    cryspy.call_assistant_tool(obj, "refine_parameters", {"pattern": "b_iso"})
    l_before = [("crystal_fe.atom_site[O].b_iso_or_equiv", 0.), ("crystal_fe.atom_site[Fe].b_iso_or_equiv", 0.3)]
    assert find_stuck_at_zero(l_before, obj) == ["crystal_fe.atom_site[O].b_iso_or_equiv"]


def test_better_fit_with_warnings_points_to_one_by_one():
    """Positions and B_iso refined together improved chi_sq/n but gave a
    negative B_iso: the step was undone and nothing kept. With several
    refined parameters and a better chi_sq/n the result points to
    refine_one_by_one; with one parameter only to the undo."""
    d_metrics = {"chi_sq_per_n": 9., "chi_sq_per_n_previous": 10., "chi_sq_per_n_change": -0.1,
                 "n_refined": 8, "warnings": ["Negative isotropic thermal parameters (unphysical): x."]}
    text = history.format_metrics(d_metrics)
    assert "undo_refinement returns" in text and history.ONE_BY_ONE_HINT in text
    assert history.ONE_BY_ONE_HINT not in history.format_metrics(dict(d_metrics, n_refined=1))
    assert history.ONE_BY_ONE_HINT not in history.format_metrics(dict(d_metrics, chi_sq_per_n_change=0.05))


def test_profile_matching_defines_the_background_before_the_first_fit():
    """The start points of a file are often a guess far from the pattern:
    the recipe finds the background from the measured pattern first."""
    step = take_recipe("profile_matching").steps[0]
    l_action = [action for action, _ in step.actions]
    assert ("call_method", {"method": "define_background_points"}) in step.actions
    assert l_action.index("call_method") < l_action.index("profile_matching")


def test_profile_matching_accepts_not_sure_about_the_resolution():
    step = [step for step in take_recipe("profile_matching").steps if step.name == "width"][0]
    assert "not sure" in step.goal and "never cancelled" in step.goal


def test_start_step_is_not_failed_by_a_worse_chi_sq():
    l_warning = ["chi_sq/n got worse by 7.4 % since the previous calculation.", "Negative B_iso of Fe."]
    step_start = take_recipe("profile_matching").steps[0]
    assert take_step_warnings(step_start, l_warning) == ["Negative B_iso of Fe."]
    step_zero = [step for step in take_recipe("profile_matching").steps if step.name == "zero"][0]
    assert take_step_warnings(step_zero, l_warning) == l_warning
