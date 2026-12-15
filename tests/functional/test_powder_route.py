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
    points at the top are found, the blends of the high angles are left
    out, and the F cubic lattice is not given as I tetragonal, R hexagonal
    or a sub-cell of a lower symmetry."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_HO2TI2O7_POLARIZED)
        obj.items.remove(obj.crystal_phase1)
        text = cryspy.index_powder_pattern(obj)
    assert "Left out:" in text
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


def test_measured_pattern_alone_is_indexed_and_becomes_an_experiment():
    """A measured pattern without setup: its wavelength is asked for the
    indexing, its radiation for the new powder experiment of the phase;
    then the profile matching describes it."""
    obj = cryspy.str_to_globaln(form_measured_pattern_alone(False))
    assert type(obj.items[0]).__name__ == "DataN"
    with pytest.raises(cryspy.ArgumentsNeeded) as error:
        cryspy.index_powder_pattern(obj)
    assert error.value.l_missing[0]["name"] == "wavelength"
    text = cryspy.index_powder_pattern(obj, wavelength=1.912)
    row = next(line for line in text.splitlines() if line.startswith("| 1 |"))
    assert "| orthorhombic | P |" in row
    with pytest.raises(cryspy.ArgumentsNeeded) as error:
        cryspy.add_indexed_phase(obj, 1)
    assert error.value.l_missing[0]["name"] == "radiation"
    result = cryspy.add_indexed_phase(obj, 1, radiation="neutrons")
    assert "is now a powder experiment (pd_meas" in result
    experiment = obj.pd_meas
    assert float(experiment.setup.wavelength) == pytest.approx(1.912)
    # the zero shift of PbSO4 (-0.138 degrees), refined with the cell
    assert float(experiment.setup.offset_ttheta) == pytest.approx(-0.138, abs=0.05)
    assert len(experiment.pd_background.items) >= 2 and len(experiment.phase.items) == 1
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
    cryspy.index_powder_pattern(obj, wavelength=1.912)
    result = cryspy.add_indexed_phase(obj, 1)
    assert "neutrons" in result and "setup.field" in result
    assert obj.pd_meas.setup.radiation == "neutrons"


def load_pbso4_without_crystal(label: str = "pbso4"):
    """PbSO4 whose crystal is missing: its phase (label) names no crystal."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
    obj.items.remove(obj.crystal_pbso4)
    obj.pd_pd.phase.items[0].label = label
    return obj


def test_phase_without_a_crystal_is_named_by_the_assistant():
    """A phase naming no crystal (the file of an experiment alone): calculate
    gives the reason instead of 'list.index(x): x not in list', and the
    summary and diagnose_fit name the phase; a label that is a space group
    (Pnma) makes the cell asked from the person before the indexing."""
    from cryspy.assistant.tools import run_assistant_tool
    obj = load_pbso4_without_crystal()
    text = run_assistant_tool(obj, "calculate", {})["text"]
    assert "The phase 'pbso4' of the experiment pd_pd names no crystal" in text and "crystal_pbso4" in text
    assert "(at " not in text  # a foreseen error of CrysPy: no place in the code
    text = run_assistant_tool(obj, "diagnose_fit", {})["text"]
    assert "PHASE_WITHOUT_CRYSTAL: the phase 'pbso4'" in text and "index_powder_pattern" in text
    assert "ask_user" not in text
    obj = load_pbso4_without_crystal("Pnma")
    text = run_assistant_tool(obj, "diagnose_fit", {})["text"]
    assert "Pnma is the symbol of a space group: ask the person (ask_user) for the cell" in text
    assert "add_crystal_by_cell" in text
    text = run_assistant_tool(obj, "summarize_object", {})["text"]
    assert "PHASE_WITHOUT_CRYSTAL: the phase 'Pnma'" in text
    text = run_assistant_tool(obj, "profile_matching", {})["text"]
    assert "The phase 'Pnma' names no crystal" in text


def test_crystal_of_a_known_cell_is_added_for_the_profile_matching():
    """The cell of the phase Pnma given by the person (that of the example):
    add_crystal_by_cell makes the crystal of the phase, and the profile
    matching describes the pattern as well as with the crystal of the
    example (both have free intensities: the same chi_sq)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_PBSO4)
        chi_sq_example = cryspy.rhochi_profile_matching(obj)["chi_sq"]
        obj = load_pbso4_without_crystal("Pnma")
        text = cryspy.add_crystal_by_cell(obj, "Pnma", "P n m a", 8.47793, 5.39682, 6.9581)
        assert "It is the crystal of the phase Pnma of pd" in text
        assert [phase.label for phase in obj.pd_pd.phase.items] == ["Pnma"]
        chi_sq = cryspy.rhochi_profile_matching(obj)["chi_sq"]
    assert chi_sq == pytest.approx(chi_sq_example, rel=1e-6)
    with pytest.raises(cryspy.CrysPyError, match="is in the object already"):
        cryspy.add_crystal_by_cell(obj, "Pnma", "P n m a", 8.47793, 5.39682, 6.9581)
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


def test_space_group_of_the_label_of_a_phase():
    """The label of a phase without a crystal gives the space group of the
    indexed cell only for its lattice and when the indexing fixes the axes."""
    from cryspy.refinement.powder_indexing import choose_space_group_of_label
    assert choose_space_group_of_label("Fd-3m", "cubic", "F")[0] == "Fd-3m"
    assert choose_space_group_of_label("P 63/m m c", "hexagonal", "P")[0] == "P 63/m m c"
    assert choose_space_group_of_label("R-3m", "hexagonal", "R")[0] == "R-3m"
    space_group, text = choose_space_group_of_label("Pbcn", "orthorhombic", "P")
    assert space_group is None and "axes of the indexing may be permuted" in text
    space_group, text = choose_space_group_of_label("Pbcn", "cubic", "F")
    assert space_group is None and "another lattice" in text
    assert choose_space_group_of_label("phase1", "cubic", "F") == (None, "")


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
        assert "all marked for refinement" in text and "Added at 2theta" in text
        assert all(obj.pd_powder1.pd_background.intensity_refinement)
        n_point = len(obj.pd_powder1.pd_background.items)
        cryspy.rhochi_rietveld_refinement(obj)
        result = rhochi_no_refinement(obj)
    assert 3 <= n_point <= 8
    assert result["chi_sq"] / result["n_point"] < 4.33
    # without a calculated pattern there is nothing to adapt to
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_HO2TI2O7_POLARIZED)
    obj.pd_powder1.items.remove(obj.pd_powder1.pd_proc)
    with pytest.raises(cryspy.CrysPyError, match="calculate the model"):
        obj.pd_powder1.adapt_background_points()
