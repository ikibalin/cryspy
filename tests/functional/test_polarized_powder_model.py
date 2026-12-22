"""The model of the moments induced by the field in a polarized powder
pattern (check_polarized_powder_model, recipe refine_polarized_powder).

R&R refined a polarized powder of Ho2Ti2O7 without any atom with a
susceptibility: the recipe set chi_11 only "if_zero", which finds nothing
when the crystal has no atom_site_susceptibility, and nothing else added it.
"""
import os

import cryspy
from cryspy.assistant import experiments
from cryspy.assistant.recipes import take_recipe

F_HOTI = os.path.join(os.path.dirname(__file__), "Ho2Ti2O7_5K_1T_powder_1d_test", "main.rcif")


def load_without_magnetic_atoms():
    obj = cryspy.load_file(F_HOTI)
    crystal = obj.crystal_phase1
    crystal.items.remove(crystal.atom_site_susceptibility)
    crystal.items.remove(crystal.atom_site_scat)
    return obj


def test_check_proposes_the_magnetic_atoms_and_adds_the_susceptibility():
    obj = load_without_magnetic_atoms()
    result = cryspy.call_assistant_tool(obj, "check_polarized_powder_model")
    assert [d_missing["name"] for d_missing in result["missing"]] == ["magnetic_atoms"]
    assert "Ho1" in result["missing"][0]["proposal"]

    result = cryspy.call_assistant_tool(obj, "check_polarized_powder_model", {"magnetic_atoms": ["Ho1"]})
    assert not result["flag_error"], result["text"]
    assert "the model gives magnetic scattering" in result["text"]
    crystal = obj.crystal_phase1
    assert experiments.take_induced_moment_atoms(crystal) == ["Ho1"]
    # Ho3+ (4f10, 5I8): g_J = 5/4 from the knowledge base, not the spin-only 2
    assert abs(crystal.atom_site_scat["Ho1"].lande - 1.25) < 1e-6
    assert crystal.atom_site_susceptibility["Ho1"].chi_11 > 0.


AL_CRYSTAL = """global_
data_al
_cell_length_a 4.05
_cell_length_b 4.05
_cell_length_c 4.05
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt "F m -3 m"
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_B_iso_or_equiv
Al1 Al 0 0 0 0.5
"""


def test_a_nonmagnetic_phase_needs_no_magnetic_atoms():
    """The pattern has a second phase without magnetic ions (a can of Al):
    only the magnetic atoms of Ho2Ti2O7 are asked, and once given the check
    goes on; before, the Al phase was asked for again at every call."""
    from cryspy.cif.categories.phase import Phase
    obj = load_without_magnetic_atoms()
    obj.add_items([cryspy.str_to_globaln(AL_CRYSTAL).items[0]])
    obj.pd_powder1.phase.items.append(Phase(label="al", scale=0.01, igsize=0.))
    result = cryspy.call_assistant_tool(obj, "check_polarized_powder_model")
    assert [d_missing["name"] for d_missing in result["missing"]] == ["magnetic_atoms"]
    d_question = result["missing"][0]
    assert "phase1" in d_question["question"] and "al" not in d_question["question"].split("of ")[1].split(" are")[0]
    assert "Ho1" in d_question["proposal"] and "Al1" not in d_question["proposal"]
    result = cryspy.call_assistant_tool(obj, "check_polarized_powder_model", {"magnetic_atoms": ["Ho1"]})
    assert result["missing"] == [] and not result["flag_error"], result["text"]
    assert "the model gives magnetic scattering" in result["text"]
    assert not obj.crystal_al.is_attribute("atom_site_susceptibility")


def test_check_keeps_a_present_model():
    obj = cryspy.load_file(F_HOTI)
    chi_11 = float(obj.crystal_phase1.atom_site_susceptibility["Ho1"].chi_11)
    result = cryspy.call_assistant_tool(obj, "check_polarized_powder_model")
    assert result["missing"] == [] and not result["flag_error"], result["text"]
    assert abs(float(obj.crystal_phase1.atom_site_susceptibility["Ho1"].chi_11) - chi_11) < 1e-9
    assert "Changed" not in result["text"]


def test_several_fields_call_for_the_g_tensor():
    obj = cryspy.load_file(F_HOTI)
    obj_2 = cryspy.load_file(F_HOTI)
    pd_2 = obj_2.pd_powder1
    pd_2.data_name = "powder2"
    pd_2.setup.field = 5.
    obj.items.append(pd_2)
    crystal = obj.crystal_phase1
    assert experiments.take_field_conditions(obj, crystal) == [(1., None), (5., None)]
    result = cryspy.call_assistant_tool(obj, "check_polarized_powder_model")
    assert "atom_site_g_tensor" in result["text"], result["text"]


def test_recipe_gives_the_susceptibility_before_refining_it():
    recipe = take_recipe("refine_polarized_powder")
    l_action = [action for action, _ in recipe.steps[0].actions]
    assert "check_polarized_powder_model" in l_action
    assert ("call_method", {"method": "define_background_points"}) in recipe.steps[0].actions
    assert "nonlinear" in [step.name for step in recipe.steps]


def test_peak_at_a_forbidden_reflection_is_named_and_kept():
    """(200) of Fd-3m is forbidden for the nuclear structure; in a field the
    local anisotropy of Ho gives it. find_propagation_vectors called it a
    peak not explained by anything and proposed to exclude it: a single
    peak is never significant among all candidates, and the reflections of
    the k = 0 candidate were taken with the magnetic ones."""
    from cryspy.refinement.magnetic_irreps import form_powder_propagation_text, take_powder_propagation_vectors
    obj = load_without_magnetic_atoms()
    d_found = take_powder_propagation_vectors(obj)
    assert (2, 0, 0) in [hkl for _, hkl in d_found["forbidden"]["powder1"]]
    text = form_powder_propagation_text(obj, d_found)
    assert "(2 0 0)" in text and "do not exclude them" in text
    assert "set_chi_type Cani" in text


def test_a_negative_susceptibility_is_unphysical():
    """Ti of Ho2Ti2O7 got a negative susceptibility in a run of R&R and
    nothing said so: the refinement warns and proposes the model without
    the susceptibility of the atom."""
    from cryspy.assistant.history import find_warnings
    rcif = cryspy.file_to_globaln(os.path.join(
        os.path.dirname(__file__), "Ho2Ti2O7_5K_1T_powder_1d_test", "main.rcif"))
    crystal = [block for block in rcif.items if type(block).__name__ == "Crystal"][0]
    item = crystal.atom_site_susceptibility.items[0]
    item.chi_11 = -2.7
    item.chi_11_refinement = True
    l_warning = find_warnings({}, rcif)
    assert any(warning.startswith("Negative susceptibility") and "remove_item" in warning
               for warning in l_warning), l_warning
