"""Magnetic models of a propagation vector without data
(Crystal.report_magnetic_models)."""
import pytest
from test_magnetic_k_crystal_tools import form_crystal
from test_rank_magnetic_representations import CRYSTAL, K_VECTOR, TBTE3, take_rows

import cryspy
from cryspy.cif.functions import magnetic_k
from cryspy.exceptions import CrysPyError


def take_models(report) -> dict:
    """{name: (model, free Fourier parameters, domains)}"""
    return {row[2].strip(): (int(row[1]), row[4].strip(), row[5].strip())
            for row in take_rows(report)}


def test_models_of_p21m():
    """P 1 21/m 1, k = (1/2, 0, 0): every operation keeps k, so a
    one-dimensional representation has one domain. A sum Γi⊕Γj keeps the
    operations where the characters are equal; the inversion keeps Friedel
    pairs together, so only the sums that lose the inversion (Γ1⊕Γ3,
    Γ2⊕Γ4) have a second domain, the 2_1 axis."""
    crystal = cryspy.str_to_globaln(CRYSTAL).crystal_phase
    d_model = take_models(crystal.report_magnetic_models(*K_VECTOR, "Mn1"))
    assert [d_model[f"Γ{i}"][0] for i in (1, 2, 3, 4)] == [1, 2, 3, 4]
    assert len(d_model) == 10
    # Γ1 allows the moment along b only (cos and sin), Γ2 in the ac plane
    assert d_model["Γ1"][1] == "Mn1 2" and d_model["Γ2"][1] == "Mn1 4"
    assert d_model["Γ1"][2] == "1"
    assert d_model["Γ1⊕Γ3"][2] == "2: -x,y+1/2,-z,+1"
    assert d_model["Γ2⊕Γ4"][2] == "2: -x,y+1/2,-z,+1"
    assert d_model["Γ1⊕Γ2"][2] == "1"
    # the crystal is not changed
    assert crystal.is_attribute("space_group")
    assert not crystal.is_attribute("atom_site_moment_fourier")
    # without the superpositions the numbers of the others are the same
    d_single = take_models(crystal.report_magnetic_models(
        *K_VECTOR, "Mn1", try_superpositions=False))
    assert {name: value[0] for name, value in d_single.items()} == {
        f"Γ{i}": i for i in (1, 2, 3, 4)}


def test_models_without_form_factor():
    """TbTe3 after a nuclear refinement (no atom_site_scat): the models are
    listed all the same; the two domains are the two arms of the star of
    k = (1/2, 1/2, 0) in C m c m."""
    crystal = cryspy.str_to_globaln(TBTE3).crystal_tbte3
    d_model = take_models(crystal.report_magnetic_models(0.5, 0.5, 0., "Tb"))
    assert all(value[2] == "2: -x,y,-z+1/2,+1" for name, value in d_model.items()
               if "⊕" not in name)
    assert not crystal.is_attribute("atom_site_scat")


def test_models_without_magnetic_atoms():
    """magnetic_atoms left empty (the default of the menu of CrysPy
    Editor): the magnetic atoms of the crystal are taken, instead of a
    table where every model is 'not possible: Unknown magnetic atoms []'."""
    crystal = cryspy.str_to_globaln(TBTE3).crystal_tbte3
    report = crystal.report_magnetic_models(0.5, 0.5, 0.)
    assert "Unknown magnetic atoms" not in report
    assert report == crystal.report_magnetic_models(0.5, 0.5, 0., "Tb")
    # no magnetic element: one clear error instead of the table
    text = CRYSTAL.split("loop_\n_atom_site_scat_label")[0].replace("Mn1 Mn ", "Zn1 Zn ")
    crystal = cryspy.str_to_globaln(text).crystal_phase
    with pytest.raises(CrysPyError, match="Give magnetic_atoms"):
        crystal.report_magnetic_models(*K_VECTOR)


def test_models_share_the_group_of_k(monkeypatch):
    """Every model is built by add_propagation_vector, whose report has the
    isotropy subgroups and the superspace groups of all the representations:
    they are formed once for the group of k, not again for every model (the
    models of Ho2Ti2O7 at k = 0 took many minutes)."""
    l_call = []

    def count(function):
        def counted(*arguments, **keywords):
            l_call.append(function.__name__)
            return function(*arguments, **keywords)
        return counted

    monkeypatch.setattr(magnetic_k, "D_K_GROUP", {}, raising=False)  # formed in this test
    for name in ("calc_isotropy_subgroups", "form_superspace_group"):
        monkeypatch.setattr(magnetic_k, name, count(getattr(magnetic_k, name)))
    crystal = form_crystal("P n m a", (5., 6., 7., 90, 90, 90), [("Mn1", "Mn", 0.1, 0.25, 0.3)],
                           magnetic="Mn1")
    report = crystal.report_magnetic_models(0.5, 0., 0., "Mn1")
    d_model = take_models(report)
    assert len(d_model) >= 4 and all("mode" in name for name in d_model)
    # one call per two-dimensional representation (X1, X2) and per model
    assert l_call.count("calc_isotropy_subgroups") == 2
    assert l_call.count("form_superspace_group") == len(d_model)
    assert crystal.report_magnetic_models(0.5, 0., 0., "Mn1") == report
    assert len(l_call) == 2 + len(d_model)
