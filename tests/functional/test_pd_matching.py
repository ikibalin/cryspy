"""Profile matching of 1D powder patterns (rhochi_profile_matching)."""
import os

import numpy
import pytest

import cryspy
from cryspy.cif.categories.pd_peak import PdPeakL

DIR = os.path.dirname(__file__)
F_PBSO4 = os.path.join(DIR, "PbSO4_unpol_powder_test", "main.rcif")
F_HO2TI2O7 = os.path.join(DIR, "Ho2Ti2O7_5K_1T_powder_1d_test", "main.rcif")


def take_block(rcif, class_name: str):
    return [block for block in rcif.items if type(block).__name__ == class_name][0]


def take_peaks(experiment, label: str):
    return [item for item in experiment.items
            if isinstance(item, PdPeakL) and item.loop_name == label][0]


def load_pbso4(ttheta_max: float = None):
    rcif = cryspy.file_to_globaln(F_PBSO4)
    experiment = take_block(rcif, "Pd")
    if ttheta_max is not None:
        experiment.range.ttheta_max = ttheta_max
    rcif.fix_variables()
    return rcif, experiment, take_block(rcif, "Crystal")


def test_fixed_intensities_reproduce_rietveld():
    rcif, _, _ = load_pbso4()
    chi_sq_rietveld = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    chi_sq_fixed = cryspy.rhochi_profile_matching(rcif, fixed_intensities=True)["chi_sq"]
    assert chi_sq_fixed == pytest.approx(chi_sq_rietveld, rel=1e-6)


def test_free_intensities_unpolarized():
    rcif, experiment, crystal = load_pbso4()
    chi_sq_rietveld = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    # the atoms are not used: the result does not depend on them
    crystal.atom_site.items[0].fract_x = 0.3
    chi_sq_matching = cryspy.rhochi_profile_matching(rcif)["chi_sq"]
    assert chi_sq_matching < 0.6 * chi_sq_rietveld
    peaks = take_peaks(experiment, "pbso4")
    intensity_plus = peaks.numpy_intensity_plus
    assert numpy.all(intensity_plus >= 0.)
    assert numpy.any(intensity_plus > 0.)
    # unpolarized neutrons: the halves up and down are equal
    assert numpy.allclose(intensity_plus, peaks.numpy_intensity_minus)
    # the procedure writes nothing about itself to the experiment
    s_cif = rcif.to_cif()
    assert "matching" not in s_cif

    # the fitted intensities kept fixed give the same pattern after the rcif
    rcif_2 = cryspy.str_to_globaln(s_cif)
    chi_sq_fixed = cryspy.rhochi_profile_matching(rcif_2, fixed_intensities=True)["chi_sq"]
    # pd_peak keeps two decimals of the intensities
    assert chi_sq_fixed == pytest.approx(chi_sq_matching, rel=1e-4)

    # the next calculation is a Rietveld one again
    assert cryspy.rhochi_no_refinement(rcif)["chi_sq"] > chi_sq_rietveld


def test_free_intensities_and_zero_shift():
    rcif, experiment, _ = load_pbso4(ttheta_max=60.)
    offset_true = experiment.setup.offset_ttheta
    experiment.setup.offset_ttheta = offset_true + 0.05
    chi_sq_start = cryspy.rhochi_profile_matching(rcif)["chi_sq"]
    experiment.setup.offset_ttheta_refinement = True
    result = cryspy.rhochi_profile_matching(rcif)
    # the zero shift of the Rietveld refinement is found again with free
    # intensities, with its error
    assert experiment.setup.offset_ttheta == pytest.approx(offset_true, abs=0.02)
    assert experiment.setup.offset_ttheta_sigma > 0.
    assert result["chi_sq"] < 0.3 * chi_sq_start


def test_scale_marked_in_a_profile_matching_keeps_its_value():
    """The profile matching does not use the scale of the phase. Marked
    with the profile parameters (as R&R did), it is not changed at all,
    and the Rietveld calculation after it is as good as before. The least
    squares moved it (by 3e6 over the whole range of this pattern; chi_sq/n
    of 4e14 after it in a session of R&R)."""
    rcif, experiment, crystal = load_pbso4(ttheta_max=60.)
    chi_sq_rietveld = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    for name in ("length_a", "length_b", "length_c"):
        setattr(crystal.cell, f"{name:}_refinement", True)
    experiment.setup.offset_ttheta_refinement = True
    for name in ("u", "v", "w"):
        setattr(experiment.pd_instr_resolution, f"{name:}_refinement", True)
    for point in experiment.pd_background.items:
        point.intensity_refinement = True
    phase = experiment.phase.items[0]
    scale = phase.scale
    phase.scale_refinement = True
    cryspy.rhochi_profile_matching(rcif)
    assert phase.scale == pytest.approx(scale, rel=1e-12)  # kept out of the minimization: not even rounded
    assert cryspy.rhochi_no_refinement(rcif)["chi_sq"] < 2. * chi_sq_rietveld


def refine_length_a(fixed_intensities):
    """Cell length a refined from a shifted value by the Rietveld refinement
    (None) or the profile matching with the intensities of the Rietveld
    calculation kept fixed."""
    rcif, experiment, crystal = load_pbso4(ttheta_max=60.)
    cryspy.rhochi_no_refinement(rcif)
    intensity_plus = take_peaks(experiment, "pbso4").numpy_intensity_plus
    crystal.cell.length_a = crystal.cell.length_a * 1.001
    crystal.cell.length_a_refinement = True
    if fixed_intensities is None:
        cryspy.rhochi_rietveld_refinement(rcif)
    else:
        cryspy.rhochi_profile_matching(rcif, fixed_intensities=fixed_intensities)
    return crystal.cell.length_a, intensity_plus, take_peaks(experiment, "pbso4").numpy_intensity_plus


def test_fixed_intensities_and_cell():
    length_a_rietveld = refine_length_a(None)[0]
    length_a, intensity_start, intensity_end = refine_length_a(True)
    # the same cell (the structure factors depend on the cell only weakly)
    assert length_a == pytest.approx(length_a_rietveld, abs=2e-4)
    assert length_a != pytest.approx(8.479343 * 1.001, abs=1e-3)
    # the intensities are not changed
    assert numpy.allclose(intensity_end, intensity_start, atol=0.01)


def test_fixed_intensities_need_pd_peak():
    rcif, experiment, _ = load_pbso4()
    experiment.items[:] = [item for item in experiment.items if not isinstance(item, PdPeakL)]
    with pytest.raises(ValueError, match="pd_peak"):
        cryspy.rhochi_profile_matching(rcif, fixed_intensities=True)


def test_polarized_powder():
    rcif = cryspy.file_to_globaln(F_HO2TI2O7)
    rcif.fix_variables()
    experiment = take_block(rcif, "Pd")
    chi_sq_rietveld = cryspy.rhochi_no_refinement(rcif)["chi_sq"]
    chi_sq_fixed = cryspy.rhochi_profile_matching(rcif, fixed_intensities=True)["chi_sq"]
    assert chi_sq_fixed == pytest.approx(chi_sq_rietveld, rel=1e-6)

    result = cryspy.rhochi_profile_matching(rcif)
    assert result["chi_sq"] < 0.3 * chi_sq_rietveld
    peaks = take_peaks(experiment, "phase1")
    intensity_plus = peaks.numpy_intensity_plus
    intensity_minus = peaks.numpy_intensity_minus
    assert numpy.all(intensity_plus >= 0.) and numpy.all(intensity_minus >= 0.)
    # the field polarizes Ho: up and down differ
    assert not numpy.allclose(intensity_plus, intensity_minus)


def test_procedure_for_menus_and_assistants():
    description = cryspy.describe_procedure(cryspy.rhochi_profile_matching)
    l_name = [d_param["name"] for d_param in description["parameters"]]
    assert "fixed_intensities" in l_name and "callback" not in l_name


def test_assistant_tool_and_recipe():
    """The tool profile_matching (undo works as after refine) and the recipe:
    the zero shift and the cell refined with free intensities."""
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    result = cryspy.call_assistant_tool(rcif, "profile_matching")
    assert not result["flag_error"], result["text"]
    assert "pd_peak" in result["text"]

    result = cryspy.run_recipe(rcif, "profile_matching")
    d_status = {name: status for name, status, _ in result["steps"]}
    assert d_status["start"] == "done", result["text"]
    assert d_status["zero"] in ("done", "undone") and d_status["cell"] in ("done", "undone"), result["text"]
    assert numpy.all(take_peaks(experiment, "pbso4").numpy_intensity_plus >= 0.)

    rcif, _, _ = load_pbso4(ttheta_max=40.)
    result = cryspy.run_recipe(rcif, "refine_with_fixed_intensities")
    d_status = {name: status for name, status, _ in result["steps"]}
    assert d_status["start"] == "done", result["text"]


def test_refine_one_by_one_follows_the_profile_matching():
    """After a profile matching the parameters are tried one by one with
    free intensities too: the Rietveld refinement of a crystal whose
    structure is not refined yet judged the peak widths by its intensities."""
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    # a wrong scale spoils the Rietveld intensities only
    phase = experiment.phase.items[0]
    phase.scale = 0.5 * phase.scale
    chi_sq_rietveld = cryspy.call_assistant_tool(rcif, "calculate")["metrics"]["chi_sq_per_n"]
    chi_sq_matching = cryspy.call_assistant_tool(rcif, "profile_matching")["metrics"]["chi_sq_per_n"]
    assert chi_sq_matching < 0.9 * chi_sq_rietveld
    result = cryspy.call_assistant_tool(rcif, "refine_one_by_one", {"pattern": "pd_instr_resolution.w"})
    assert not result["flag_error"], result["text"]
    assert "Every step is a profile matching" in result["text"]
    assert result["metrics"]["chi_sq_per_n"] <= chi_sq_matching * (1. + 1e-6)

    result = cryspy.call_assistant_tool(
        rcif, "refine_one_by_one", {"pattern": "pd_instr_resolution.w", "profile_matching": False})
    assert "Every step is a profile matching" not in result["text"]
    assert result["metrics"]["chi_sq_per_n"] > chi_sq_matching
    # the Rietveld steps are judged from their own start, not from the profile matching
    assert result["metrics"]["previous_label"] == "the start of this refinement"
    assert not any("got worse" in warning for warning in result["metrics"]["warnings"]), result["text"]


def test_refine_one_by_one_of_the_structure_after_a_profile_matching():
    """After a profile matching the parameters of the structure are tried
    by the Rietveld refinement: a profile matching does not see the
    intensities, so every candidate was fixed as "not reduced"."""
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    phase = experiment.phase.items[0]
    phase.scale = 0.5 * phase.scale  # the Rietveld refinement finds it again
    cryspy.call_assistant_tool(rcif, "profile_matching")
    result = cryspy.call_assistant_tool(rcif, "refine_one_by_one", {"pattern": "phase.scale"})
    assert not result["flag_error"], result["text"]
    assert "Every step is a Rietveld refinement" in result["text"]
    assert "1 kept refined" in result["text"], result["text"]
    # asked explicitly, the profile matching is kept and the candidates are named
    cryspy.call_assistant_tool(rcif, "profile_matching")
    result = cryspy.call_assistant_tool(
        rcif, "refine_one_by_one", {"pattern": "phase.scale", "profile_matching": True})
    assert "cannot change chi_sq/n" in result["text"]


def test_refine_one_by_one_in_a_profile_matching_with_the_background_marked():
    """The marked background stays refined in every step of the profile
    matching: the number of points comes with the refinement, as with a
    calculation. It was 0, so chi_sq/n was inf and every candidate was
    fixed as diverged (a session of R&R)."""
    rcif, experiment, _ = load_pbso4(ttheta_max=60.)
    offset_true = experiment.setup.offset_ttheta
    experiment.setup.offset_ttheta = offset_true + 0.05
    for point in experiment.pd_background.items:
        point.intensity_refinement = True
    cryspy.call_assistant_tool(rcif, "profile_matching")
    result = cryspy.call_assistant_tool(
        rcif, "refine_one_by_one", {"pattern": "offset_ttheta", "profile_matching": True})
    assert not result["flag_error"], result["text"]
    assert "1 kept refined" in result["text"], result["text"]
    assert experiment.setup.offset_ttheta == pytest.approx(offset_true, abs=0.02)


def test_parameters_of_the_profile():
    from cryspy.assistant.refinement import is_profile_parameter
    assert is_profile_parameter("pd_pd.pd_instr_resolution.u")
    assert is_profile_parameter("crystal_pbso4.cell.length_a")
    assert is_profile_parameter("pd_pd.pd_background[3].intensity")
    assert is_profile_parameter("pd_pd.setup.offset_ttheta") and is_profile_parameter("pd_pd.phase[pbso4].igsize")
    assert not is_profile_parameter("pd_pd.phase[pbso4].scale")
    assert not is_profile_parameter("pd_pd.setup.field")
    assert not is_profile_parameter("crystal_ho.atom_site_susceptibility[Ho1].chi_11")
    assert not is_profile_parameter("crystal_pbso4.atom_site[Pb].fract_x")


def load_pbso4_with_guessed_background():
    rcif, experiment, crystal = load_pbso4(ttheta_max=40.)
    background = experiment.pd_background
    background.items[:] = background.items[:2]
    for item in background.items:
        item.intensity = 100.
    return rcif, experiment, crystal


@pytest.mark.parametrize("name, arguments", [
    ("profile_matching", {}),
    ("refine", {"parameters": "scale"}),
    ("refine_one_by_one", {"pattern": "scale", "profile_matching": False})])
def test_a_guessed_background_is_defined_before_any_fit(name, arguments):
    """A small model asked for the recipe profile_matching called the tool
    profile_matching alone, with the constant background of the file. The
    background does not depend on the model: before every fit (Rietveld,
    profile matching, one by one) a guessed background is defined from the
    measured pattern (kept by undo_refinement, as define_background_points
    of the recipes); keep_background true keeps it."""
    rcif, experiment, _ = load_pbso4_with_guessed_background()
    result = cryspy.call_assistant_tool(rcif, name, dict(arguments))
    assert not result["flag_error"], result["text"]
    assert result["text"].startswith("Background defined before the fit"), result["text"]
    assert "the background was a guess" in result["text"]
    assert len(experiment.pd_background.items) > 2
    assert numpy.ptp(numpy.array(experiment.pd_background.intensity)) > 1.
    assert "undo_refinement keeps it" in result["text"]

    rcif, experiment, _ = load_pbso4_with_guessed_background()
    result = cryspy.call_assistant_tool(rcif, name, dict(arguments, keep_background=True))
    assert not result["flag_error"], result["text"]
    assert "the background was a guess" not in result["text"]
    assert len(experiment.pd_background.items) == 2


def test_a_background_of_points_is_kept_by_a_fit():
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    l_ttheta = list(experiment.pd_background.ttheta)
    result = cryspy.call_assistant_tool(rcif, "refine", {"parameters": "scale"})
    assert "the background was a guess" not in result["text"]
    assert list(experiment.pd_background.ttheta) == l_ttheta


def test_two_fitted_background_points_are_not_a_guess():
    """In the R&R run on testRR adapt_background_points left two points
    (4 and 80 degrees) and the profile matching refined them; then
    refine_one_by_one took them for a guess, replaced them by 11 points of
    the measured pattern alone, and every step diverged. Two points marked
    or refined are a fitted background; two unmarked equal ones of a file
    are still a guess."""
    from cryspy.assistant.experiments import is_background_guess
    rcif, experiment, _ = load_pbso4_with_guessed_background()
    assert is_background_guess(experiment)
    l_point = experiment.pd_background.items
    l_point[1].intensity = 2. * l_point[0].intensity
    for point in l_point:
        point.intensity_sigma = 0.
    assert is_background_guess(experiment)  # two points of a file, never fitted
    l_point[0].intensity_refinement = True
    assert not is_background_guess(experiment)
    l_point[0].intensity_refinement = False
    l_point[1].intensity_sigma = 0.03
    assert not is_background_guess(experiment)
    result = cryspy.call_assistant_tool(rcif, "refine", {"parameters": "scale"})
    assert "the background was a guess" not in result["text"]
    assert len(experiment.pd_background.items) == 2


def test_an_error_of_a_fit_stays_an_error_after_the_background():
    """The text of a failed call starts with Error (flag_error) also when the
    background was defined before it."""
    rcif, _, _ = load_pbso4_with_guessed_background()
    result = cryspy.call_assistant_tool(rcif, "refine_one_by_one", {"pattern": "no_such_parameter"})
    assert result["flag_error"], result["text"]
    assert "Background defined before the fit" in result["text"]


def test_refinement_of_the_model_after_a_profile_matching_is_not_worse():
    """The first refinement of the model after a profile matching was
    compared with the chi_sq/n of the profile matching (free intensities,
    far lower): a recipe and a small model undid a good step of the scale
    as "worse" and stopped. It is compared with the model at its start
    values; the profile matching is named as not comparable."""
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    for item in experiment.phase.items:
        item.scale = 3. * item.scale  # a model far from the data
    result = cryspy.call_assistant_tool(rcif, "profile_matching")
    assert not result["flag_error"], result["text"]
    chi_sq_per_n_matching = result["metrics"]["chi_sq_per_n"]
    result = cryspy.call_assistant_tool(rcif, "refine", {"parameters": "scale"})
    assert not result["flag_error"], result["text"]
    d_metrics = result["metrics"]
    assert not any("got worse" in warning for warning in d_metrics["warnings"]), result["text"]
    assert d_metrics["fit"] == "model"
    assert d_metrics["other_fit"] == "profile matching"
    assert d_metrics["chi_sq_per_n"] > chi_sq_per_n_matching  # the profile matching fits better
    assert d_metrics["chi_sq_per_n_change"] < 0.  # better than the model at the start
    assert "the start of this refinement" in result["text"]
    assert "not comparable" in result["text"]
    # the next refinement of the model is compared with this one
    result = cryspy.call_assistant_tool(rcif, "refine", {"parameters": "scale"})
    assert result["metrics"]["chi_sq_per_n_previous"] == pytest.approx(d_metrics["chi_sq_per_n"], rel=1e-9)
    assert "not comparable" not in result["text"]


def test_a_refined_background_off_between_the_peaks_is_not_advised_again():
    """After a profile matching with the background points refined, the
    background was still off between the peaks (the badly described peaks
    pull it) and the diagnosis advised to place the points again: a small
    model did so again and again. Now it says why and goes on."""
    from cryspy.assistant.diagnostics import BACKGROUND_PULLED, advise_powder_step
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    l_sign = [("BACKGROUND", "the calculated background is too high at 10-20 °")]
    text = advise_powder_step(rcif, experiment, l_sign, flag_matching=True)
    assert "adapt_background_points" in text
    for item in experiment.pd_background.items:
        item.intensity_refinement = True
    text = advise_powder_step(rcif, experiment, l_sign, flag_matching=True)
    assert "adapt_background_points" not in text
    assert text.startswith(f"NEXT: {BACKGROUND_PULLED}")
    assert "Rietveld" in text
    # other findings of the profile are still advised
    text = advise_powder_step(rcif, experiment, l_sign + [("WIDTH", "the peaks are wider")], flag_matching=True)
    assert "adapt_background_points" not in text and "peak width" in text


def test_a_model_after_a_profile_matching_goes_on_with_the_intensities():
    """After a profile matching the diagnosis of the model found the
    background off (the too weak peaks pull it) and sent a small model back
    to the profile matching, again and again. After a profile matching, a
    systematic misfit of the intensities comes first. pd_peak of the file is of an old profile: only a profile matching
    since the file was opened counts (a small model skipped the profile
    matching of a file with pd_peak)."""
    from cryspy.assistant.diagnostics import PROFILE_MATCHED, advise_powder_step
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    assert any(isinstance(item, PdPeakL) for item in experiment.items)
    l_sign = [("SCALE", "observed peaks are 5 times the calculated ones"),
              ("BACKGROUND", "the calculated background is too high at 10-20 °")]
    text = advise_powder_step(rcif, experiment, l_sign, flag_matching=False)
    assert "profile matching" in text and PROFILE_MATCHED not in text
    cryspy.call_assistant_tool(rcif, "profile_matching")
    text = advise_powder_step(rcif, experiment, l_sign, flag_matching=False)
    assert text.startswith(f"NEXT: {PROFILE_MATCHED}"), text
    assert "scale" in text
    # a scatter of some peaks is no systematic error: the profile is advised as before
    l_scatter = [("INTENSITY_SCATTER", "peak groups misfit one by one")] + l_sign[1:]
    assert PROFILE_MATCHED not in advise_powder_step(rcif, experiment, l_scatter, flag_matching=False)
    # the peaks the model does not explain are still named
    text = advise_powder_step(rcif, experiment, l_sign + [("UNEXPLAINED_PEAK", "at 12.3°")], flag_matching=False)
    assert "find_propagation_vectors" in text


def test_a_polarized_powder_without_susceptibility_gets_it_first():
    """A small model read INTENSITY_TREND of a polarized powder in a field
    as displacement parameters: the induced moments, not described yet,
    were the cause. Without atom_site_susceptibility the advice of the
    intensities names the susceptibility first."""
    from cryspy.assistant.diagnostics import advise_powder_step
    from cryspy.cif.categories.atom_site_susceptibility import AtomSiteSusceptibilityL
    rcif = cryspy.file_to_globaln(F_HO2TI2O7)
    experiment = take_block(rcif, "Pd")
    l_sign = [("INTENSITY_TREND", "I_obs/I_calc falls with sin(theta)/lambda")]
    text = advise_powder_step(rcif, experiment, l_sign, flag_matching=False)
    assert "check_polarized_powder_model" not in text  # the susceptibility is in the file
    crystal = take_block(rcif, "Crystal")
    crystal.items[:] = [item for item in crystal.items if not isinstance(item, AtomSiteSusceptibilityL)]
    text = advise_powder_step(rcif, experiment, l_sign, flag_matching=False)
    assert "check_polarized_powder_model" in text
    assert text.index("susceptibility") < text.index("B_iso")


def test_profile_marked_by_a_profile_matching_is_named_in_the_next_refinement():
    """A small model refined after a profile matching the scale with U, V
    and the background still marked by it: they took unphysical values.
    The first refinement of the model names them."""
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    cryspy.call_assistant_tool(rcif, "refine_parameters", {"pattern": "pd_instr_resolution.w"})
    cryspy.call_assistant_tool(rcif, "profile_matching")
    cryspy.call_assistant_tool(rcif, "refine_parameters", {"pattern": "scale"})
    result = cryspy.call_assistant_tool(rcif, "refine")
    assert "parameters of the profile marked by the profile matching" in result["text"], result["text"]
    assert "pd_instr_resolution.w" in result["text"]
    # the next refinement of the model does not repeat it
    result = cryspy.call_assistant_tool(rcif, "refine")
    assert "parameters of the profile marked by the profile matching" not in result["text"]


def test_fit_of_a_polarized_powder_says_it_is_of_the_sum():
    """A small model found the chi_sq/n of the diagnosis of a polarized
    powder (of the sum up + down) different from that of the refinement
    (sum and difference) and took one for an error."""
    rcif = cryspy.file_to_globaln(F_HO2TI2O7)
    cryspy.call_assistant_tool(rcif, "calculate")
    text = cryspy.call_assistant_tool(rcif, "diagnose_fit")["text"]
    assert "chi_sq/n of the sum up + down = " in text, text
    assert "compare a diagnosis with a diagnosis" in text


def test_refinement_after_a_change_by_hand_is_compared_with_its_start():
    """A small model set parameters back by hand after a refinement; the
    next refinement improved the fit but was compared with the refinement
    before and undone as "worse". It is compared with its own start."""
    rcif, experiment, _ = load_pbso4(ttheta_max=40.)
    cryspy.call_assistant_tool(rcif, "refine", {"parameters": "scale"})
    path = "pd_pd.pd_instr_resolution.w"
    record_value = cryspy.call_assistant_tool(rcif, "set_parameter", {"path": path, "value": 0.5})
    assert not record_value["flag_error"], record_value["text"]
    cryspy.call_assistant_tool(rcif, "fix_parameters")
    result = cryspy.call_assistant_tool(rcif, "refine", {"parameters": "scale"})
    d_metrics = result["metrics"]
    assert d_metrics["previous_label"] == "the start of this refinement", result["text"]
    assert not any("got worse" in warning for warning in d_metrics["warnings"]), result["text"]
    assert "The model was changed after the previous calculation" in result["text"]
    # without a change the previous calculation is kept as the reference
    result = cryspy.call_assistant_tool(rcif, "refine")
    assert "previous_label" not in result["metrics"], result["text"]


def test_diagnosis_reads_the_calculated_data_of_the_last_step():
    """diagnose_fit calculated the object again in the kind given by its
    argument (the structure model by default), also right after a profile
    matching: a small model got the diagnosis of another calculation than
    the one it had made. Now it reads the calculated data of the last step
    and calculates only when there are none, the object was changed since,
    or the other kind is asked."""
    rcif, _, _ = load_pbso4(ttheta_max=40.)
    text = cryspy.call_assistant_tool(rcif, "diagnose_fit")["text"]
    assert text.startswith("Diagnosed: a model calculated at the present parameters "
                           "(no calculation in this session)."), text
    cryspy.call_assistant_tool(rcif, "profile_matching")
    text = cryspy.call_assistant_tool(rcif, "diagnose_fit")["text"]
    assert text.startswith("Diagnosed: the calculated data of the last step (profile matching), "
                           "not calculated again."), text
    assert "INTENSITY_TREND" not in text and "SCALE:" not in text  # free intensities
    # a change without a calculation makes the data stale
    cryspy.call_assistant_tool(rcif, "set_parameter", {"path": "pd_pd.pd_instr_resolution.w", "value": 0.3})
    text = cryspy.call_assistant_tool(rcif, "diagnose_fit")["text"]
    assert "(the object was changed after the last calculation)" in text.splitlines()[0], text
    assert text.startswith("Diagnosed: a profile matching calculated"), text
    # the other kind when it is asked
    text = cryspy.call_assistant_tool(rcif, "diagnose_fit", {"profile_matching": False})["text"]
    assert text.startswith("Diagnosed: a model calculated at the present parameters "
                           "(a model is asked, the last step was a profile matching)."), text
    text = cryspy.call_assistant_tool(rcif, "diagnose_fit")["text"]
    assert text.startswith("Diagnosed: the calculated data of the last step (model)"), text


def test_one_by_one_and_undo_follow_the_kind_of_the_last_calculation():
    """refine_one_by_one took its mode from the last of the tools
    profile_matching and refine, and undo_refinement calculated the model:
    a calculation of the model after a profile matching left the steps one
    by one in the profile matching, and an undo inside the profile matching
    left the object calculated as a model. Both follow the kind of fit of
    the last calculation (Rietveld without one)."""
    rcif, _, _ = load_pbso4(ttheta_max=40.)
    cryspy.call_assistant_tool(rcif, "profile_matching")
    cryspy.call_assistant_tool(rcif, "calculate")  # the model again
    result = cryspy.call_assistant_tool(rcif, "refine_one_by_one", {"pattern": "pd_instr_resolution.w"})
    assert not result["flag_error"], result["text"]
    assert "Every step is a profile matching" not in result["text"]
    assert result["metrics"]["fit"] == "model"
    # an undo inside the profile matching calculates a profile matching
    cryspy.call_assistant_tool(rcif, "fix_parameters")
    cryspy.call_assistant_tool(rcif, "profile_matching")
    cryspy.call_assistant_tool(rcif, "refine_parameters", {"pattern": "pd_instr_resolution.w"})
    cryspy.call_assistant_tool(rcif, "profile_matching")
    result = cryspy.call_assistant_tool(rcif, "undo_refinement")
    assert result["metrics"]["fit"] == "profile matching", result["text"]
    result = cryspy.call_assistant_tool(rcif, "refine_one_by_one", {"pattern": "pd_instr_resolution.w"})
    assert "Every step is a profile matching" in result["text"]


def test_profile_matching_names_the_cell_never_refined():
    """A cell from the indexing has sigma 0: a small model ran the profile
    matching with the background alone and kept that cell to the end. The
    tool names the cell lengths and the zero shift never refined, and not
    after they are refined."""
    rcif, experiment, crystal = load_pbso4(ttheta_max=40.)
    for name in ("length_a", "length_b", "length_c"):
        setattr(crystal.cell, f"{name:}_sigma", 0.)
    experiment.setup.offset_ttheta_sigma = 0.
    call = cryspy.call_assistant_tool
    call(rcif, "refine_parameters", {"pattern": "pd_background"})
    text = call(rcif, "profile_matching", {"keep_background": True})["text"]
    assert "Not refined yet (sigma 0, not marked): " in text, text
    assert "crystal_pbso4.cell.length_a" in text and "pd_pd.setup.offset_ttheta" in text
    call(rcif, "refine_parameters", {"pattern": "cell.length, offset_ttheta"})
    text = call(rcif, "profile_matching", {"keep_background": True})["text"]
    assert "Not refined yet" not in text, text


def test_background_under_overlapping_peaks_is_kept_in_the_profile_matching():
    """Polarized Ho2Ti2O7 to 82 degrees: above 60 degrees the reflections
    overlap into a continuum, and with free intensities a lower background
    is made up by higher intensities. R&R refined the background with them
    and the point at 80 degrees went to -21000 under measured counts of
    600. The points the peaks make up are kept (their marks stay), the
    others are refined."""
    rcif = cryspy.file_to_globaln(F_HO2TI2O7)
    rcif.fix_variables()
    experiment = take_block(rcif, "Pd")
    l_point = experiment.pd_background.items
    for point in l_point:
        point.intensity_refinement = True
    l_before = [point.intensity for point in l_point]
    result = cryspy.rhochi_profile_matching(rcif)
    l_kept = result["background_not_refined"][experiment.data_name]
    assert 82. in numpy.round(l_kept, 2) and 5. not in numpy.round(l_kept, 2)
    for point, before in zip(l_point, l_before):
        assert point.intensity_refinement
        if numpy.any(numpy.isclose(point.ttheta, l_kept)):
            assert point.intensity == before
    assert l_point[0].intensity != l_before[0]
    text = cryspy.call_assistant_tool(rcif, "profile_matching", {"keep_background": True})
    assert "Background points kept, not refined" in str(text)
