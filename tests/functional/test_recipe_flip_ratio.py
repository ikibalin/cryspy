"""Recipes for flip ratios of a paramagnetic crystal with a nuclear space group (Ho2Ti2O7)."""
import os
import re

import cryspy

F_HOTI = os.path.join(os.path.dirname(__file__), "HoTi_single_test", "main.rcif")


def load_without_magnetic_atoms():
    obj = cryspy.load_file(F_HOTI)
    crystal = obj.crystal_ho2ti2o7
    crystal.items.remove(crystal.atom_site_susceptibility)
    crystal.items.remove(crystal.atom_site_scat)
    return obj


def test_suggest_recipes_for_flip_ratios():
    obj = cryspy.load_file(F_HOTI)
    text = cryspy.call_assistant_tool(obj, "suggest_recipes")["text"]
    assert "expHo2Ti2O7 (single_crystal, polarized, flip_ratio, nuclear): refine_flip_ratio_nuclear" in text
    assert "Run: refine_flip_ratio_nuclear for expHo2Ti2O7" in text


def test_check_asks_for_field_and_magnetic_atoms():
    """The magnetic atoms are proposed from the knowledge base as for a
    polarized powder (Ho3+, Ti in doubt by the charge balance), and each
    one gets the Lande factor of its ion; no question of a Lande factor."""
    obj = load_without_magnetic_atoms()
    obj.diffrn_expho2ti2o7.setup.field = 0.
    result = cryspy.call_assistant_tool(obj, "check_flip_ratio_model")
    assert [d_missing["name"] for d_missing in result["missing"]] == ["field", "magnetic_atoms"]
    assert "magnetic field of expHo2Ti2O7 (setup.field) is zero" in result["text"]
    d_atoms = result["missing"][1]
    assert d_atoms["question"].startswith("the list of the magnetic atoms of Ho2Ti2O7")
    assert d_atoms["proposal"] == ["Ho1", "Ti1"] and "charge balance gives Ti" in d_atoms["s_proposal"]
    assert cryspy.convert_assistant_answer(d_atoms, "Ho1") == ["Ho1"]
    assert cryspy.convert_assistant_answer(d_atoms, "Ho1 and Ti1") == ["Ho1", "Ti1"]
    result = cryspy.call_assistant_tool(obj, "check_flip_ratio_model", {"field": 1., "magnetic_atoms": ["Ho1"]})
    assert obj.crystal_ho2ti2o7.atom_site_scat.items[0].lande == 1.25
    obj = load_without_magnetic_atoms()
    obj.diffrn_expho2ti2o7.setup.field = 0.
    result = cryspy.call_assistant_tool(
        obj, "check_flip_ratio_model", {"field": 1., "magnetic_atoms": ["Ho1"], "lande": 1.3})
    assert not result["flag_error"], result["text"]
    assert result["missing"] == []
    assert "the model gives magnetic scattering" in result["text"]
    assert obj.diffrn_expho2ti2o7.setup.field == 1.
    assert obj.crystal_ho2ti2o7.atom_site_scat.items[0].lande == 1.3  # given: not that of the ion



def test_check_names_the_start_value_of_chi_it_sets():
    """A new susceptibility gets the best start value of a scan: the text
    names that value only (it gave 0.1, the value before the scan, and
    then the value of the scan, and R&R asked which one is stored)."""
    obj = load_without_magnetic_atoms()
    result = cryspy.call_assistant_tool(obj, "check_flip_ratio_model", {"magnetic_atoms": ["Ho1"], "lande": 1.25})
    chi_11 = obj.crystal_ho2ti2o7.atom_site_susceptibility["Ho1"].chi_11
    assert re.findall(r"chi_11 = ([^ ]+) mu_B/T", result["text"]) == [f"{chi_11:g}"]

def test_recipe_refines_susceptibility_from_scratch():
    """A new magnetic atom: the start value of chi is scanned, then Ciso,
    Cani, kappa, polarization and extinction are refined."""
    obj = load_without_magnetic_atoms()
    cryspy.call_assistant_tool(obj, "check_flip_ratio_model", {"magnetic_atoms": ["Ho1"], "lande": 1.25})
    result = cryspy.run_recipe(obj, "refine_flip_ratio_nuclear")
    d_status = {name: status for name, status, _ in result["steps"]}
    assert d_status["start"] == "done"
    assert d_status["chi_iso"] == "done"
    assert d_status["chi_aniso"] == "done"
    item = obj.crystal_ho2ti2o7.atom_site_susceptibility.items[0]
    assert item.chi_type == "Cani"
    # the values of the refined model in main.rcif: chi_11 = 3.329(29), chi_12 = 3.254(26)
    assert 2.5 < item.chi_11 < 4.5 and 2.5 < item.chi_12 < 4.5
    assert "at the end" in result["text"]


def test_ciso_and_cani_are_not_parameters():
    """Ciso and Cani are values of chi_type, not parameters: a pattern
    'atom_site_susceptibility.Ciso' is an error that says how to set them."""
    obj = cryspy.load_file(F_HOTI)
    call = cryspy.call_assistant_tool
    call(obj, "fix_parameters", {})
    for pattern in ("atom_site_susceptibility.Ciso", "Cani"):
        result = call(obj, "refine_parameters", {"pattern": pattern})
        assert result["flag_error"]
        assert "values of atom_site_susceptibility.chi_type" in result["text"]
        assert "set_chi_type" in result["text"]
    assert len(obj.get_variable_names()) == 0
    result = call(obj, "refine_parameters", {"pattern": "chi_11"})
    assert "values of atom_site_susceptibility.chi_type" not in result["text"]


def test_set_chi_type_is_not_a_worse_refinement():
    """Ciso after the refined Cani model gives a worse chi_sq/n: it is a
    change of the model, not a refinement to undo."""
    obj = cryspy.load_file(F_HOTI)
    cryspy.call_assistant_tool(obj, "calculate")
    result = cryspy.call_assistant_tool(obj, "set_chi_type", {"chi_type": "Ciso"})
    assert result["metrics"]["chi_sq_per_n_change"] > 0.
    assert result["metrics"]["warnings"] == []
    assert "Warning" not in result["text"] and "undo_refinement returns" not in result["text"]
    assert "The model is changed, not refined" in result["text"]
    # the next refinement is compared with the changed model
    cryspy.call_assistant_tool(obj, "refine_parameters", {"pattern": "chi_11"})
    result = cryspy.call_assistant_tool(obj, "refine")
    assert result["metrics"]["chi_sq_per_n_change"] < 0., result["text"]


def test_isotropic_susceptibility_of_an_anisotropic_site_is_named():
    """Ho on the site -3m of F d -3 m (local <111> axis, an Ising ion): Ciso
    gives chi_sq/n near 800, which kappa or the Lande factor cannot cure.
    The check and the diagnosis name Cani with its free components; Cani
    refined from the Ciso values gives chi_11 and chi_12 of main.rcif
    (3.329, 3.254) within 0.1 and the hint goes away. The extinction
    refined with them has two minima: that of main.rcif (radius 79,
    mosaicity 2909, chi_sq/n 12.1, reached by BFGS) and the limit of a large
    radius and a small mosaicity (chi_sq/n 16.9, reached by the least
    squares from the same start)."""
    obj = load_without_magnetic_atoms()
    call = cryspy.call_assistant_tool
    text = call(obj, "check_flip_ratio_model", {"magnetic_atoms": ["Ho1"]})["text"]
    assert "ANISOTROPY_ALLOWED: the sites of Ho1 (chi_11, chi_12) allow" in text
    call(obj, "refine_parameters", {"pattern": "chi_11"})
    call(obj, "refine", {})
    text = call(obj, "diagnose_fit", {})["text"]
    assert "- ANISOTROPY_ALLOWED:" in text and "set_chi_type Cani for Ho1" in text
    call(obj, "set_chi_type", {"chi_type": "Cani", "atoms": "Ho1"})
    call(obj, "refine_parameters", {"pattern": "atom_site_susceptibility"})
    result = call(obj, "refine", {})
    item = obj.crystal_ho2ti2o7.atom_site_susceptibility["Ho1"]
    assert abs(item.chi_11 - 3.329) < 0.1 and abs(item.chi_12 - 3.254) < 0.1, result["text"]
    assert "ANISOTROPY_ALLOWED" not in call(obj, "diagnose_fit", {})["text"]
