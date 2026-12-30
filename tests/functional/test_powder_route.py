"""The route of a powder refinement: the peaks the model does not explain,
the propagation vector that explains them, and their exclusion."""
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.refinement.magnetic_irreps import find_propagation_vectors, take_propagation_vectors
from cryspy.refinement.rhochi import rhochi_no_refinement

FILE_PBSO4 = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
                          "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif")


def load_pbso4_with_peaks(l_extra=None):
    """PbSO4 whose measured pattern is its calculated one plus peaks at
    l_extra ("free": two positions where the model has no peak)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
        rhochi_no_refinement(obj)
    experiment = obj.pd_pd
    proc = experiment.pd_proc
    ttheta = numpy.array(proc.ttheta, dtype=float)
    ttheta_corrected = numpy.array(proc.ttheta_corrected, dtype=float)
    y_calc = numpy.array(proc.intensity_plus_net, dtype=float) + numpy.array(proc.intensity_minus_net, dtype=float) \
        + numpy.array(proc.intensity_bkg_calc, dtype=float)
    net = y_calc - numpy.array(proc.intensity_bkg_calc, dtype=float)
    sigma = numpy.array(proc.intensity_sigma, dtype=float)

    def is_free(position) -> bool:  # the model has no peak there
        index = numpy.abs(ttheta_corrected - position) < 0.3
        return bool(numpy.all(net[index] < sigma[index]))
    if l_extra == "free":  # two free positions far apart, no satellites
        l_extra = []
        for position in numpy.arange(20., 150., 0.5):
            if is_free(position) and all(abs(position - other) > 4. for other in l_extra):
                l_extra.append(float(position))
        l_extra = l_extra[:2]
    y_obs = y_calc.copy()
    for position in l_extra:
        y_obs += 30. * numpy.sqrt(y_calc.mean()) * numpy.exp(-0.5 * numpy.square((ttheta_corrected - position) / 0.06))
    meas = experiment.pd_meas
    d_obs = dict(zip(numpy.round(ttheta, 6), y_obs))
    for item in meas.items:
        key = round(float(item.ttheta), 6)
        if key in d_obs:
            item.intensity = float(d_obs[key])
            item.intensity_sigma = float(numpy.sqrt(max(d_obs[key], 1.)))
    return obj, l_extra


FILE_HO2BANIO5 = os.path.join(os.path.dirname(FILE_PBSO4), "..", "rhochi_unpolarized_powder_1d_k_Ho2BaNiO5",
                              "rhochi_unpolarized_powder_1d_k_Ho2BaNiO5.rcif")


def test_magnetic_satellites_give_their_propagation_vector():
    """Ho2BaNiO5 (D1B, 1.5 K) without its magnetic moments: the magnetic
    satellites of the data are unexplained, and they give the known
    k = (1/2, 0, 1/2) of the published structure."""
    with open(FILE_HO2BANIO5, encoding="utf-8") as fid:
        text = fid.read()
    head, rest = text.split("_atom_site_moment_Fourier_param.sin\n", 1)
    body, tail = rest.split("\n\n", 1)
    body = "\n".join(" ".join(line.split()[:3] + ["0.0", "0.0"]) for line in body.split("\n") if line.strip())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.str_to_globaln(f"{head}_atom_site_moment_Fourier_param.sin\n{body}\n\n{tail}")
        d_found = take_propagation_vectors(obj)
        text = find_propagation_vectors(obj)
    best = d_found["vectors"][0]
    assert best["k"] == (0.5, 0., 0.5) and best["n_satellite"] >= 10 and best["n_chance"] < 3.
    assert "| (1/2, 0, 1/2) |" in text and "Potentially magnetic atoms: Ho, Ni" in text


def test_a_few_peaks_are_not_taken_for_satellites():
    """Two peaks at free positions: some commensurate k matches them, but
    not more than chance among all the candidates."""
    obj, l_extra = load_pbso4_with_peaks("free")
    assert len(l_extra) == 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d_found = take_propagation_vectors(obj)
    assert len(d_found["unexplained"]["pd"]) == 2 and d_found["vectors"] == []


def test_peaks_without_a_reason_are_excluded():
    obj, l_extra = load_pbso4_with_peaks("free")
    assert len(l_extra) == 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        text = find_propagation_vectors(obj)
        assert "exclude_unexplained_peaks" in text
        result = obj.pd_pd.exclude_unexplained_peaks()
        assert result.startswith("2 regions excluded")
        rhochi_no_refinement(obj)
    assert len(obj.pd_pd.exclude.items) == 2
    assert obj.pd_pd.take_unexplained_peaks() == []  # excluded: not seen again


def test_a_model_that_explains_everything():
    obj, _ = load_pbso4_with_peaks([])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert "explains every peak" in find_propagation_vectors(obj)


def test_pattern_without_a_crystal_is_indexed_and_matched():
    """PbSO4 without its crystal: the peaks give its orthorhombic cell
    (a = 8.48, b = 5.40, c = 6.96 Å, Pbnm), which describes the pattern by
    profile matching as well as the full model of the example."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
        obj.items.remove(obj.crystal_pbso4)
        obj.pd_pd.phase.items.clear()
        text = cryspy.index_powder_pattern(obj)
        assert "| 1 | orthorhombic |" in text
        result = cryspy.add_indexed_phase(obj, 1)
        assert "phase_1 (orthorhombic, P m m m" in result
        cell = obj.crystal_phase_1.cell
        assert numpy.allclose(sorted([cell.length_a, cell.length_b, cell.length_c]), [5.40, 6.96, 8.48], rtol=3e-3)
        d_out = cryspy.rhochi_profile_matching(obj)
    assert d_out["chi_sq"] / 2910 < 8.


def test_indexing_takes_the_range_and_the_background_defined_before():
    """PbSO4 without its crystal, its range from 35 degrees and 45-50
    degrees excluded. Background points on the peaks or of zero intensity
    (far under the pattern) stop the indexing.
    Defined first (adapt_background_points: between the peaks, at least 5
    degrees apart, in the range), the background is kept by the indexing
    and by the phase added; the lines are in the range and outside the
    excluded region."""
    from cryspy.cif.categories.exclude import Exclude, ExcludeL
    obj = load_pbso4_without_crystal()
    experiment = obj.pd_pd
    experiment.phase.items.clear()
    experiment.range.ttheta_min = 35.
    exclude = ExcludeL()
    exclude.items.append(Exclude(id="1", ttheta_min=45., ttheta_max=50.))
    experiment.add_items([exclude])
    # points at the tops of the strongest peaks, as a bad background of a session
    ttheta = numpy.array(experiment.pd_meas.ttheta, dtype=float)
    intensity = numpy.array(experiment.pd_meas.intensity, dtype=float)
    l_top = [index for index in range(1, ttheta.size - 1) if ttheta[index] >= 35.
             and intensity[index] == intensity[max(index - 25, 0):index + 26].max()]
    l_top = sorted(sorted(l_top, key=lambda index: -intensity[index])[:15])
    background = experiment.pd_background
    background.numpy_ttheta = ttheta[l_top]
    background.numpy_intensity = intensity[l_top]
    background.numpy_intensity_refinement = numpy.zeros(len(l_top), dtype=bool)
    background.items = []
    background.numpy_to_items()
    background.form_missing_ids()
    with pytest.raises(cryspy.CrysPyError, match="sit on peaks"):
        cryspy.index_powder_pattern(obj)
    # two points of zero intensity, as a new experiment has them: the floors would be peaks
    background.numpy_ttheta = numpy.array([4., 80.])
    background.numpy_intensity = numpy.zeros(2)
    background.numpy_intensity_refinement = numpy.zeros(2, dtype=bool)
    background.items = []
    background.numpy_to_items()
    background.form_missing_ids()
    with pytest.raises(cryspy.CrysPyError, match="lie far under even the lowest points"):
        cryspy.index_powder_pattern(obj)
    experiment.adapt_background_points()
    l_ttheta = numpy.array(experiment.pd_background.ttheta, dtype=float)
    assert l_ttheta.min() >= 35. and numpy.all(numpy.diff(l_ttheta) >= 5. - 1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        text = cryspy.index_powder_pattern(obj)
    s_line = next(line for line in text.splitlines() if "lines of its single peaks" in line)
    # 2theta of the lines corrected for the zero shift (-0.138 degrees)
    position = numpy.array([float(value) for value in s_line.split(": ")[1].rstrip(".").split(", ")]) - 0.138
    assert position.min() >= 35. and not numpy.any((position >= 45.) & (position <= 50.))
    cryspy.add_indexed_phase(obj, 1)
    assert numpy.allclose(experiment.pd_background.ttheta, l_ttheta)


def test_assistant_names_a_crystal_without_atoms():
    """A crystal of a known cell only (the placeholder atom X1) gives no
    calculated intensities: calculate and diagnose_fit fit them to the
    pattern (profile matching) and say so, refine (Rietveld) refuses, the
    profile matching runs and, with nothing marked, says that only the
    intensities were fitted. A wavelength refined with the cell is warned
    of; a tool or a recipe given to run_procedure is named as such."""
    from cryspy.assistant.tools import run_assistant_tool
    obj = load_pbso4_without_crystal()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cryspy.add_crystal_by_cell(obj, "pbso4", "P n m a", 8.47793, 5.39682, 6.9581)
        text = run_assistant_tool(obj, "calculate", {})["text"]
        assert "Note: pd_pd: its phases have a cell but no atoms yet" in text
        assert "nothing is missing from the file" in text
        # the intensities are fitted: the right cell describes the pattern as the full model does
        loop_peak = next(item for item in obj.pd_pd.items if type(item).__name__ == "PdPeakL")
        assert sum(abs(value) for value in loop_peak.intensity_plus) > 0.
        assert float(text.split("chi_sq/n = ")[1].split()[0].rstrip(",")) < 10.
        text = run_assistant_tool(obj, "diagnose_fit", {})["text"]
        assert "- NO_ATOMS: its phases have a cell but no atoms yet" in text and "- FIT: chi_sq/n" in text
        assert not any(key in text for key in ("SCALE", "INTENSITY_TREND", "INTENSITY_SCATTER"))
        run_assistant_tool(obj, "refine_parameters", {"pattern": "pd_background"})
        assert run_assistant_tool(obj, "refine", {})["text"].startswith("Error: no Rietveld refinement: pd_pd")
        text = run_assistant_tool(obj, "refine_parameters", {"pattern": "wavelength, cell"})["text"]
        assert "Warning: the wavelength (pd_pd.setup.wavelength) and the cell lengths" in text
        text = run_assistant_tool(obj, "run_procedure", {"name": "profile_matching"})["text"]
        assert "is a tool, not a procedure" in text
        text = run_assistant_tool(obj, "run_procedure", {"name": "refine_powder"})["text"]
        assert "is a recipe, not a procedure" in text
        run_assistant_tool(obj, "fix_parameters", {})
        text = run_assistant_tool(obj, "profile_matching", {})["text"]
        assert "chi_sq/n" in text and "No parameter is marked for refinement, so none was refined" in text
        text = run_assistant_tool(obj, "run_procedure", {"name": "rhochi_profile_matching"})["text"]
        assert "No parameter is marked for refinement" in text


def test_diagnosis_names_the_next_step_of_the_route():
    """diagnose_fit of a 1D powder pattern ends with NEXT: the profile
    first when it misfits, the peaks the model does not explain, the
    indexing without a crystal."""
    from cryspy.assistant.tools import tool_diagnose_fit
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
        obj.pd_pd.setup.offset_ttheta = float(obj.pd_pd.setup.offset_ttheta) + 0.05  # the peaks shifted
        text = tool_diagnose_fit(obj)
        assert "SHIFT" in text and "NEXT: the profile first, without the structure" in text
        assert "the zero shift (offset_ttheta) or the cell" in text
        text_matching = tool_diagnose_fit(obj, profile_matching=True)
        assert "NEXT: refine in the profile matching the zero shift" in text_matching

        obj, _ = load_pbso4_with_peaks("free")
        text = tool_diagnose_fit(obj, profile_matching=True)
        assert "UNEXPLAINED_PEAK" in text and "find_propagation_vectors" in text

        obj = cryspy.load_file(FILE_PBSO4)
        obj.items.remove(obj.crystal_pbso4)
        obj.pd_pd.phase.items.clear()
        assert "NEXT: no crystal describes the pattern" in tool_diagnose_fit(obj)


FILE_HO2TI2O7_POLARIZED = os.path.join(os.path.dirname(FILE_PBSO4), "..", "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T",
                                       "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif")


def test_polarized_pattern_without_a_crystal_is_indexed():
    """Polarized Ho2Ti2O7 (5 K, 1 T; 0.2 degree steps, broad peaks) without
    its crystal: the sum of up and down gives the F cubic cell of the
    pyrochlore (a = 10.27 Å at room temperature, Fd-3m). The peaks of two
    points at the top are found, the blends and the broad lines of the high
    angles (above 36 degrees) are left out, and the F cubic lattice is not
    given as I tetragonal, R hexagonal or a sub-cell of a lower symmetry."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_HO2TI2O7_POLARIZED)
        obj.items.remove(obj.crystal_phase1)
        text = cryspy.index_powder_pattern(obj)
    s_line = next(line for line in text.splitlines() if "lines of its single peaks" in line)
    assert max(float(value) for value in s_line.split(": ")[1].rstrip(".").split(", ")) < 36.
    row = next(line for line in text.splitlines() if line.startswith("| 1 |"))
    assert "| cubic | F |" in row
    assert abs(float(row.split("|")[4].split(",")[0]) - 10.26) < 0.02
    result = cryspy.add_indexed_phase(obj, 1)
    assert "F m -3 m" in result


def form_measured_pattern_alone(flag_polarized: bool) -> str:
    """The rcif text of the measured pattern of PbSO4 alone (a data block
    with pd_meas only, as a file of measured data); polarized: the
    intensity split into equal up and down."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        meas = cryspy.load_file(FILE_PBSO4).pd_pd.pd_meas
    ttheta = numpy.array(meas.ttheta, dtype=float)
    y_obs = numpy.array(meas.intensity, dtype=float)
    sigma = numpy.array(meas.intensity_sigma, dtype=float)
    if flag_polarized:
        ls_row = [f"{x:.3f} {0.5 * y:.3f} {s / numpy.sqrt(2.):.3f} {0.5 * y:.3f} {s / numpy.sqrt(2.):.3f}"
                  for x, y, s in zip(ttheta, y_obs, sigma)]
        s_head = ("_pd_meas_2theta\n_pd_meas_intensity_plus\n_pd_meas_intensity_plus_sigma\n"
                  "_pd_meas_intensity_minus\n_pd_meas_intensity_minus_sigma")
    else:
        ls_row = [f"{x:.3f} {y:.3f} {s:.3f}" for x, y, s in zip(ttheta, y_obs, sigma)]
        s_head = "_pd_meas_2theta\n_pd_meas_intensity\n_pd_meas_intensity_sigma"
    return "global_\n\ndata_meas\nloop_\n" + s_head + "\n" + "\n".join(ls_row) + "\n"


def test_measured_pattern_alone_becomes_an_experiment_then_is_indexed():
    """A measured pattern without setup: it becomes a powder experiment
    (its wavelength and radiation asked), its background is defined, then
    it is indexed and the phase added; each step is its own procedure."""
    obj = cryspy.str_to_globaln(form_measured_pattern_alone(False))
    assert type(obj.items[0]).__name__ == "DataN"
    with pytest.raises(cryspy.CrysPyError, match="define_powder_experiment"):
        cryspy.index_powder_pattern(obj)
    with pytest.raises(cryspy.ArgumentsNeeded) as error:
        cryspy.define_powder_experiment(obj, 0.)
    assert error.value.l_missing[0]["name"] == "wavelength"
    with pytest.raises(cryspy.ArgumentsNeeded) as error:
        cryspy.define_powder_experiment(obj, 1.912)
    assert error.value.l_missing[0]["name"] == "radiation"
    result = cryspy.define_powder_experiment(obj, 1.912, radiation="neutrons")
    assert "is now a powder experiment (pd_meas" in result and "adapt_background_points" in result
    experiment = obj.pd_meas
    assert float(experiment.setup.wavelength) == pytest.approx(1.912)
    # the background is defined before the indexing, not by it
    with pytest.raises(cryspy.CrysPyError, match="no background points"):
        cryspy.index_powder_pattern(obj)
    experiment.adapt_background_points()
    l_background = list(experiment.pd_background.ttheta)
    text = cryspy.index_powder_pattern(obj)
    row = next(line for line in text.splitlines() if line.startswith("| 1 |"))
    assert "| orthorhombic | P |" in row
    cryspy.add_indexed_phase(obj, 1)
    assert list(experiment.pd_background.ttheta) == l_background and len(experiment.phase.items) == 1
    cell = obj.crystal_phase_1.cell
    assert numpy.allclose(sorted([cell.length_a, cell.length_b, cell.length_c]), [5.40, 6.96, 8.48], rtol=5e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cryspy.rhochi_no_refinement(obj)
    assert len(experiment.pd_proc.items) == len(experiment.pd_meas.items)


def test_polarized_pattern_alone_becomes_a_neutron_experiment():
    """A polarized measured pattern alone is of neutrons: no question; the
    magnetic field, polarization and flipping efficiency are named to give
    before a refinement of the magnetic structure."""
    obj = cryspy.str_to_globaln(form_measured_pattern_alone(True))
    result = cryspy.define_powder_experiment(obj, 1.912)
    assert "neutrons" in result and "setup.field" in result
    assert obj.pd_meas.setup.radiation == "neutrons"


def load_pbso4_without_crystal():
    """PbSO4 whose crystal is missing: its phase pbso4 names no crystal."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
    obj.items.remove(obj.crystal_pbso4)
    return obj


def test_phase_without_a_crystal_is_named_by_the_assistant():
    """A phase naming no crystal (the file of an experiment alone): calculate
    gives the reason instead of 'list.index(x): x not in list', and the
    summary and diagnose_fit name the phase."""
    from cryspy.assistant.tools import run_assistant_tool
    obj = load_pbso4_without_crystal()
    text = run_assistant_tool(obj, "calculate", {})["text"]
    assert "The phase 'pbso4' of the experiment pd_pd names no crystal" in text and "crystal_pbso4" in text
    assert "(at " not in text  # a foreseen error of CrysPy: no place in the code
    text = run_assistant_tool(obj, "diagnose_fit", {})["text"]
    assert "PHASE_WITHOUT_CRYSTAL: the phase 'pbso4'" in text and "index_powder_pattern" in text
    text = run_assistant_tool(obj, "summarize_object", {})["text"]
    assert "PHASE_WITHOUT_CRYSTAL: the phase 'pbso4'" in text
    text = run_assistant_tool(obj, "profile_matching", {})["text"]
    assert "The phase 'pbso4' names no crystal" in text


def test_pattern_without_a_phase_is_a_powder_experiment_to_index():
    """A powder pattern without its phase loop (no phase known yet) is read
    as a powder experiment, not as an unknown data block: the summary and
    the errors of a calculation give the route of the indexing, which adds
    the phase."""
    from cryspy.assistant.tools import run_assistant_tool
    obj = load_pbso4_without_crystal()
    obj.pd_pd.items[:] = [item for item in obj.pd_pd.items if type(item).__name__ not in (
        "PhaseL", "PdPeakL", "PdProcL", "ReflnL")]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.str_to_globaln(obj.to_cif())
    experiment = obj.pd_pd
    assert type(experiment).__name__ == "Pd" and not experiment.is_attribute("phase")
    text = run_assistant_tool(obj, "summarize_object", {})["text"]
    assert "NO_PHASE: the powder pattern has no phase" in text and "index_powder_pattern" in text
    for name in ("calculate", "profile_matching"):
        text = run_assistant_tool(obj, name, {})["text"]
        assert "The experiment pd_pd has no phase" in text, text
        assert "add_indexed_phase" in text and "(at " not in text
    text = run_assistant_tool(obj, "diagnose_fit", {})["text"]
    assert "NO_PHASE" in text and "index_powder_pattern" in text
    experiment.adapt_background_points()
    cryspy.index_powder_pattern(obj)
    cryspy.add_indexed_phase(obj, 1)
    assert [str(phase.label) for phase in experiment.phase.items] == ["phase_1"]


def test_crystal_of_a_known_cell_is_added_for_the_profile_matching():
    """The cell of the phase pbso4 given by the person (that of the example):
    add_crystal_by_cell makes the crystal of the phase, and the profile
    matching describes the pattern as well as with the crystal of the
    example (both have free intensities: the same chi_sq)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
        chi_sq_example = cryspy.rhochi_profile_matching(obj)["chi_sq"]
        obj = load_pbso4_without_crystal()
        text = cryspy.add_crystal_by_cell(obj, "pbso4", "P n m a", 8.47793, 5.39682, 6.9581)
        assert "It is the crystal of the phase pbso4 of pd" in text
        assert [phase.label for phase in obj.pd_pd.phase.items] == ["pbso4"]
        chi_sq = cryspy.rhochi_profile_matching(obj)["chi_sq"]
    assert chi_sq == pytest.approx(chi_sq_example, rel=1e-6)
    with pytest.raises(cryspy.CrysPyError, match="is in the object already"):
        cryspy.add_crystal_by_cell(obj, "pbso4", "P n m a", 8.47793, 5.39682, 6.9581)
    with pytest.raises(cryspy.CrysPyError, match="a, b and c"):
        cryspy.add_crystal_by_cell(obj, "other", "P n m a", 8.47793)
    with pytest.raises(cryspy.CrysPyError, match="not a known Hermann-Mauguin symbol"):
        cryspy.add_crystal_by_cell(obj, "other", "Q n m a", 8.47793, 5.39682, 6.9581)
    # a new label is added as a phase; the tetragonal c is needed, b = a
    text = cryspy.add_crystal_by_cell(obj, "impurity", "I 4/m m m", 3.9, length_c=11.2)
    assert "added as a phase (scale 1) to pd" in text and obj.crystal_impurity.cell.length_b == pytest.approx(3.9)


def test_indexed_cell_becomes_the_crystal_of_the_phase_without_one():
    """Polarized Ho2Ti2O7 without its crystal keeps its phase phase1: the
    indexed cell becomes the crystal of this phase (no second phase), and
    the profile matching runs."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_HO2TI2O7_POLARIZED)
        obj.items.remove(obj.crystal_phase1)
        cryspy.index_powder_pattern(obj)
        result = cryspy.add_indexed_phase(obj, 1)
        assert "is the crystal of the phase of the same label in powder1" in result
        assert [phase.label for phase in obj.pd_powder1.phase.items] == ["phase1"]
        assert obj.crystal_phase1.space_group.name_hm_alt.replace(" ", "") == "Fm-3m"
        d_out = cryspy.rhochi_profile_matching(obj)
    assert d_out["chi_sq"] / len(obj.pd_powder1.pd_proc.items) < 20.


def test_adapted_background_from_zero_points_refines_as_well():
    """Polarized Ho2Ti2O7 with a wrong background (zero at the two ends):
    adapt_background_points after a calculation and a refinement of the
    points give a fit at least as good as the six points of the example
    (chi_sq/n 4.33 with its refined background; 4.04 here) with about as
    many points (7 here: none closer than three peak widths)."""
    from cryspy.assistant.tools import run_assistant_tool
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_HO2TI2O7_POLARIZED)
        background = obj.pd_powder1.pd_background
        background.items[:] = [background.items[0], background.items[-1]]
        for point in background.items:
            point.intensity = 0.
        run_assistant_tool(obj, "fix_parameters", {})
        result = rhochi_no_refinement(obj)
        assert result["chi_sq"] / result["n_point"] > 100.
        text = obj.pd_powder1.adapt_background_points()
        assert "all marked for refinement" in text and "minus the calculated peaks" in text
        assert all(obj.pd_powder1.pd_background.intensity_refinement)
        n_point = len(obj.pd_powder1.pd_background.items)
        cryspy.rhochi_rietveld_refinement(obj)
        result = rhochi_no_refinement(obj)
    assert 3 <= n_point <= 8
    assert result["chi_sq"] / result["n_point"] < 4.33
    # without a calculated pattern the points are found from the measured one, its peaks cut out
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_HO2TI2O7_POLARIZED)
    obj.pd_powder1.items.remove(obj.pd_powder1.pd_proc)
    text = obj.pd_powder1.adapt_background_points()
    assert "Found from the measured pattern alone" in text
    assert min(numpy.diff(obj.pd_powder1.pd_background.ttheta)) >= 5. - 1e-6


def test_profile_matching_diagnosis_finds_the_peak_asymmetry():
    """PbSO4 measured as its model with a known asymmetry (p1 = 0.3,
    p2 = 0.05, Berar-Baldinozzi): diagnose_fit of the profile matching
    reports ASYMMETRY with the asymmetry parameters at zero, and not at the
    values of the pattern; the parameters are left as they were."""
    from cryspy.assistant.tools import run_assistant_tool
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
        experiment = obj.pd_pd
        asymmetry = experiment.pd_instr_reflex_asymmetry
        asymmetry.p1, asymmetry.p2 = 0.3, 0.05
        rhochi_no_refinement(obj)
        proc = experiment.pd_proc
        y_model = sum(numpy.array(column, dtype=float) for column in (
            proc.intensity_plus_net, proc.intensity_minus_net, proc.intensity_bkg_calc))
        ttheta = numpy.array(experiment.pd_meas.ttheta, dtype=float)
        y_meas = numpy.interp(ttheta, numpy.array(proc.ttheta, dtype=float), y_model)
        for item, value in zip(experiment.pd_meas.items, y_meas):
            item.intensity = float(value)
        assert "ASYMMETRY" not in run_assistant_tool(obj, "diagnose_fit", {"profile_matching": True})["text"]
        asymmetry.p1, asymmetry.p2 = 0., 0.
        text = run_assistant_tool(obj, "diagnose_fit", {"profile_matching": True})["text"]
    assert "- ASYMMETRY: the observed peaks are more asymmetric than the calculated ones" in text
    assert "Its origin decides" in text and "stacking faults" in text
    assert "the instrumental one (pd_instr_reflex_asymmetry p1, p2" in text.split("- NEXT: ")[1]
    assert (asymmetry.p1, asymmetry.p2, asymmetry.p3, asymmetry.p4) == (0., 0., 0., 0.)
