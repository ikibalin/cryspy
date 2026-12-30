"""The state of the model written by the program into the report of an
analysis (cryspy.assistant.form_model_state): the numbers of one
calculation of the object, not of a language model."""
import os
import warnings

import cryspy
from cryspy import assistant
from cryspy.refinement.rhochi import rhochi_no_refinement

FILE_PBSO4 = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
                          "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif")


def load_pbso4():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cryspy.load_file(FILE_PBSO4)


def test_state_of_a_rietveld_model():
    """chi_sq/n is that of rhochi_no_refinement, per experiment as in total;
    the crystal, the profile and the marked parameters are those of the file."""
    obj = load_pbso4()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = rhochi_no_refinement(obj)
        text = assistant.form_model_state(obj)
    assert result["experiments"] == {"pd_pd": (result["chi_sq"], result["n_point"])}
    s_chi = f"{result['chi_sq'] / result['n_point']:.4g}"
    assert f"| pd_pd | model | {s_chi} | {result['n_point']} |" in text
    assert "| crystal_pbso4 | P n m a | 8.47793, 5.39682, 6.9581 | 90, 90, 90 | 5 |" in text
    assert "| pd_pd | -0.138 | 0.12205, -0.33588, 0.2838, 0, 0.14871 | 0, 0, 0, 0 | 10 |" in text
    assert "| pd_pd.pd_instr_resolution.u | 0.12205 |" in text


def test_state_of_a_cell_without_atoms_and_of_a_phase_without_crystal():
    """A crystal of a cell only is calculated by profile matching and has no
    atoms yet; a refined value has its sigma; a phase that names no crystal
    is not calculated."""
    obj = load_pbso4()
    obj.items.remove(obj.crystal_pbso4)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        text = assistant.form_model_state(obj)
        assert "| pd_pd | not calculated: a phase names no crystal | - | - |" in text
        assert "### Crystals" not in text
        cryspy.add_crystal_by_cell(obj, "pbso4", "P n m a", 8.47793, 5.39682, 6.9581)
        obj.crystal_pbso4.cell.length_a_sigma = 0.0012
        text = assistant.form_model_state(obj)
    assert "| pd_pd | profile matching (no atoms yet) |" in text
    assert "| crystal_pbso4 | P n m a | 8.4779(12), 5.39682, 6.9581 | 90, 90, 90 | none yet (cell only) |" in text


def test_fit_summary_of_a_model():
    """One line with chi_sq/n of every experiment, of the same calculation
    as form_model_state, to compare saved models."""
    obj = load_pbso4()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = rhochi_no_refinement(obj)
        summary = assistant.form_fit_summary(obj)
    assert summary == f"pd_pd {result['chi_sq'] / result['n_point']:.4g} (model)"
    assert assistant.form_fit_summary(cryspy.GlobalN.make_container((), (), "global_")) == ""
