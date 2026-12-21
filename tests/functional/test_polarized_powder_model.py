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
