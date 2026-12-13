"""Pinned results of the calculation, the guard of the refactoring of
stage 3 of the roadmap (one calculation instead of its copies).

For every rcif file of examples/ and tests/functional/ with measured data
the values are compared with those of pinned_results.json, written by the
code before the refactoring:

- chi_sq and the number of points, also with the precalculated data that
  the refinement uses;
- the analytical first derivatives of chi_sq and the diagonal of the
  second ones;
- chi_sq after a shift of every refined parameter alone (the numerical
  derivatives of the refinement), except for the slow 2D files.

The procedures of the powder route are pinned as well: the lines and the
cells of the indexing, the propagation vectors of unexplained peaks and
the diagnosis of a fit.

A change of the physics changes these values on purpose: then write the
file again with ``python tests/functional/test_pinned_results.py`` and
say why in the commit. The tolerances (relative 1e-7 for chi_sq, 1e-6 for
the derivatives) allow another order of the sums of a refactored function,
not another formula.
"""
import json
import logging
import os
import sys
import warnings

import numpy
import pytest

import cryspy
from cryspy.A_functions_base.powder_indexing import index_powder_lines
from cryspy.procedure_rhochi.rhochi_by_dictionary import rhochi_calc_chi_sq_by_dictionary

DIR_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FILE_PINNED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pinned_results.json")
DIR_EXAMPLES = os.path.join(DIR_ROOT, "examples")

# the files of measured data and a model (chi_sq of a file without
# experiments is 0; loop_operations gives nan, wrong files fail to load)
L_FILE = [
    "examples/mempy_magnetization_density_Yb2Ti2O7_2K_1T/mempy_magnetization_density_Yb2Ti2O7_2K_1T.rcif",
    "examples/mempy_spin_density_YTiO3/mempy_spin_density_YTiO3.rcif",
    "examples/only_for_test/CuDSON.rcif",
    "examples/only_for_test/Mg2Sb3Ho3O14.rcif",
    "examples/only_for_test/Mg2Sb3Yb3O14.rcif",
    "examples/only_for_test/TbCo2Ni3.rcif",
    "examples/only_for_test/emso.rcif",
    "examples/only_for_test/mnbi4te7_single_lambdaover2.rcif",
    "examples/rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T/rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif",
    "examples/rhochi_polarized_powder_2d_DyAl_5K_5T/rhochi_polarized_powder_2d_DyAl_5K_5T.rcif",
    "examples/rhochi_polozed_powder_2d_example_HB-3A/HB-3A_example.rcif",
    "examples/rhochi_single_susceptibility_Ho2Ti2O7/rhochi_single_susceptibility_Ho2Ti2O7.rcif",
    "examples/rhochi_single_susceptibility_Ho2Ti2O7_simulation_und/rhochi_single_susceptibility_Ho2Ti2O7.rcif",
    "examples/rhochi_unpolarized_powder_1d_PbSO4/rhochi_unpolarized_powder_1d_PbSO4.rcif",
    "examples/rhochi_unpolarized_powder_1d_k_Ho2BaNiO5/rhochi_unpolarized_powder_1d_k_Ho2BaNiO5.rcif",
    "examples/rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2/rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2.rcif",
    "examples/rhochi_unpolarized_powder_1d_xrays_PbSO4/rhochi_unpolarized_powder_1d_xrays_PbSO4.rcif",
    "examples/rhochi_unpolarized_single_crystal_k_Cs3Cr2Br9/rhochi_unpolarized_single_crystal_k_Cs3Cr2Br9.rcif",
    "examples/rhochi_unpolarized_tof_powder_CeCuAl/rhochi_unpolarized_tof_powder_CeCuAl.rcif",
    "tests/functional/Fe3O4_150K_6T_powder_2d_test/Fe3O4_150K_6.0T.rcif",
    "tests/functional/Ho2Ti2O7_5K_1T_powder_1d_test/main.rcif",
    "tests/functional/HoTi_single_test/main.rcif",
    "tests/functional/IG_Fe_core_Mn_shell_powder1d_fp_test/cryspy_zero_field/main.rcif",
    "tests/functional/MEM_test/mnbi4te7_mem_from_model_data_2channel/main.rcif",
    "tests/functional/MEM_test/mnbi4te7_tensorMEM/main.rcif",
    "tests/functional/MEM_test/mnf2_moments/MnF2_multipole_prior.rcif",
    "tests/functional/MEM_test/mnf2_moments/main.rcif",
    "tests/functional/MEM_test/mnf2_moments/mnF2_80K.rcif",
    "tests/functional/MEM_test/mnf2_moments/mnf2_unpol_SC.rcif",
    "tests/functional/PbSO4_unpol_powder_test/main.rcif",
    "tests/functional/magnetic_k/cs3cr2br9_crysfml.rcif",
    "tests/functional/mcif_test/1k.rcif",
    "tests/functional/mcif_test/2k.rcif",
    "tests/functional/mcif_test/k_vectors/k_structure.rcif",
    "tests/functional/mcif_test/pd_test.rcif",
    "tests/functional/sycos_sysin/LaB6.rcif",
    "tests/functional/test_tof/model_gauss.rcif",
    "tests/functional/test_tof/model_pV.rcif",
    "tests/functional/tof/tof_sigma.rcif",
    "tests/functional/tof_sc/c60.rcif",
    "tests/functional/twin_tbte3/main.rcif",
    "tests/functional/two_phases_simul_pd/main.rcif",
]
# a calculation of more than 5 s: no shifts of the parameters
L_SLOW = [
    "examples/rhochi_polarized_powder_2d_DyAl_5K_5T/rhochi_polarized_powder_2d_DyAl_5K_5T.rcif",
    "tests/functional/test_tof/model_pV.rcif",
]
RELATIVE_SHIFT = 1e-3  # of a refined parameter (an absolute 1e-3 for a zero one)
RTOL_CHI_SQ = 1e-7
RTOL_DERIVATIVE = 1e-6

FILE_PBSO4 = os.path.join(DIR_EXAMPLES, "rhochi_unpolarized_powder_1d_PbSO4", "rhochi_unpolarized_powder_1d_PbSO4.rcif")
FILE_HO2BANIO5 = os.path.join(DIR_EXAMPLES, "rhochi_unpolarized_powder_1d_k_Ho2BaNiO5",
                              "rhochi_unpolarized_powder_1d_k_Ho2BaNiO5.rcif")


def format_way(way) -> str:
    return f"{way[0]}.{way[1]}{list(numpy.atleast_1d(way[2]).tolist())}"


def compute_chi_sq_results(rel_path: str) -> dict:
    """chi_sq, its derivatives and chi_sq at shifted parameters of a file."""
    obj = cryspy.load_file(os.path.join(DIR_ROOT, rel_path))
    global_dict = obj.get_dictionary()
    dict_in_out = {}
    chi_sq, n_point, _, _, l_way = rhochi_calc_chi_sq_by_dictionary(
        global_dict, dict_in_out=dict_in_out, flag_calc_analytical_derivatives=False)
    chi_sq_pre = rhochi_calc_chi_sq_by_dictionary(
        global_dict, dict_in_out=dict_in_out, flag_use_precalculated_data=True)[0]
    chi_sq_a, _, der_chi_sq, dder_chi_sq, l_way_a = rhochi_calc_chi_sq_by_dictionary(
        global_dict, dict_in_out={}, flag_calc_analytical_derivatives=True)
    d_out = {"chi_sq": float(chi_sq), "n_point": int(n_point), "chi_sq_precalculated": float(chi_sq_pre),
             "chi_sq_analytical": float(chi_sq_a), "parameters": [format_way(way) for way in l_way],
             "der_chi_sq": [float(value) for value in der_chi_sq],
             "dder_chi_sq_diagonal": [float(value) for value in numpy.diagonal(dder_chi_sq)],
             "parameters_analytical": [format_way(way) for way in l_way_a]}
    if rel_path in L_SLOW:
        return d_out
    l_shifted = []
    for way in l_way:
        value = global_dict[way[0]][way[1]][way[2]]
        shift = RELATIVE_SHIFT * abs(value) if value != 0. else RELATIVE_SHIFT
        global_dict[way[0]][way[1]][way[2]] = value + shift
        l_shifted.append(float(rhochi_calc_chi_sq_by_dictionary(
            global_dict, dict_in_out=dict_in_out, flag_use_precalculated_data=True)[0]))
        global_dict[way[0]][way[1]][way[2]] = value
    d_out["chi_sq_shifted"] = l_shifted
    return d_out


def remove_pbso4_crystal():
    obj = cryspy.load_file(FILE_PBSO4)
    obj.items.remove(obj.crystal_pbso4)
    obj.pd_pd.phase.items.clear()
    return obj


def remove_ho2banio5_moments():
    """Ho2BaNiO5 without its magnetic moments: its satellites unexplained."""
    with open(FILE_HO2BANIO5, encoding="utf-8") as fid:
        text = fid.read()
    head, rest = text.split("_atom_site_moment_Fourier_param.sin\n", 1)
    body, tail = rest.split("\n\n", 1)
    body = "\n".join(" ".join(line.split()[:3] + ["0.0", "0.0"]) for line in body.split("\n") if line.strip())
    return cryspy.str_to_globaln(f"{head}_atom_site_moment_Fourier_param.sin\n{body}\n\n{tail}")


def form_lines(cell, flag_allowed) -> numpy.ndarray:
    """2theta (degrees, wavelength 1.5 Å) of the reflections of a cell
    (Å, degrees) allowed by its centring, between 5 and 70 degrees."""
    from cryspy.A_functions_base.unit_cell import calc_sthovl_by_unit_cell_parameters
    grid = numpy.array(numpy.meshgrid(*[numpy.arange(-8, 9)] * 3, indexing="ij")).reshape(3, -1)
    grid = grid[:, numpy.any(grid != 0, axis=0) & flag_allowed(grid)]
    # the angles of unit_cell in radians
    cell = numpy.concatenate([numpy.array(cell[:3], dtype=float), numpy.radians(cell[3:])])
    sthovl = calc_sthovl_by_unit_cell_parameters(grid.astype(float), cell)[0]
    ttheta = numpy.degrees(2. * numpy.arcsin(numpy.clip(1.5 * sthovl, 0., 1.)))
    return numpy.unique(numpy.round(ttheta[(ttheta > 5.) & (ttheta < 70.)], 3))


def compute_procedure_results() -> dict:
    """The procedures of the powder route on the examples."""
    from cryspy.procedure_assistant.tools import tool_diagnose_fit
    from cryspy.procedure_rhochi.rhochi_magnetic_irreps import take_propagation_vectors
    d_out = {}
    d_out["index_powder_pattern_pbso4"] = cryspy.index_powder_pattern(remove_pbso4_crystal())
    d_found = take_propagation_vectors(remove_ho2banio5_moments())
    d_out["propagation_vectors_ho2banio5"] = {
        "vectors": [{"k": list(d_vector["k"]), "n_satellite": int(d_vector["n_satellite"]),
                     "n_chance": float(d_vector["n_chance"])} for d_vector in d_found["vectors"]],
        "unexplained": {name: [[float(value) for value in peak] for peak in l_peak]
                        for name, l_peak in d_found["unexplained"].items()}}
    d_out["diagnose_fit_pbso4"] = tool_diagnose_fit(cryspy.load_file(FILE_PBSO4))
    d_out["diagnose_fit_ho2banio5"] = tool_diagnose_fit(cryspy.load_file(FILE_HO2BANIO5))
    for name, cell, flag_allowed in (
            ("cubic_f", (10.26, 10.26, 10.26, 90., 90., 90.),
             lambda hkl: ((hkl[0] + hkl[1]) % 2 == 0) & ((hkl[0] + hkl[2]) % 2 == 0)),
            ("hexagonal_r", (4.76, 4.76, 12.99, 90., 90., 120.), lambda hkl: (-hkl[0] + hkl[1] + hkl[2]) % 3 == 0)):
        d_out[f"index_powder_lines_{name}"] = form_index_results(
            form_lines(cell, flag_allowed)[:12], ("cubic", "hexagonal", "tetragonal"))
        d_out[f"index_powder_lines_{name}_zero_shift"] = form_index_results(
            form_lines(cell, flag_allowed)[:12] + 0.1, ("cubic", "hexagonal"), flag_zero_shift=True)
    return d_out


def form_index_results(ttheta, l_system, flag_zero_shift: bool = False) -> list:
    l_result = index_powder_lines(ttheta, 1.5, tolerance_ttheta=0.02, l_system=l_system,
                                  flag_zero_shift=flag_zero_shift)
    return [{"system": d_cell["system"], "centring": d_cell["centring"],
             "cell": [float(value) for value in d_cell["cell"]], "m20": float(d_cell["m20"]),
             "zero": float(d_cell["zero"]),
             "n_indexed": int(d_cell["n_indexed"])} for d_cell in l_result[:5]]


def compute_all() -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d_out = {"chi_sq": {rel_path: compute_chi_sq_results(rel_path) for rel_path in L_FILE}}
        d_out["procedures"] = compute_procedure_results()
    return d_out


@pytest.fixture(scope="module")
def pinned() -> dict:
    with open(FILE_PINNED, encoding="utf-8") as fid:
        return json.load(fid)


def assert_close(value, reference, rtol: float, name: str):
    value, reference = numpy.asarray(value, dtype=float), numpy.asarray(reference, dtype=float)
    assert value.shape == reference.shape, name
    # a derivative small against the largest of the file is compared to that
    # one; nan (a second derivative not calculated) stays nan
    finite = numpy.abs(reference[numpy.isfinite(reference)])
    atol = rtol * float(finite.max()) if finite.size > 0 else 0.
    assert numpy.allclose(value, reference, rtol=rtol, atol=atol, equal_nan=True), (name, value, reference)


@pytest.mark.parametrize("rel_path", L_FILE)
def test_chi_sq_and_derivatives_are_pinned(pinned, rel_path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d_value = compute_chi_sq_results(rel_path)
    d_reference = pinned["chi_sq"][rel_path]
    assert d_value["n_point"] == d_reference["n_point"]
    assert d_value["parameters"] == d_reference["parameters"]
    assert d_value["parameters_analytical"] == d_reference["parameters_analytical"]
    for key in ("chi_sq", "chi_sq_precalculated", "chi_sq_analytical", "chi_sq_shifted"):
        if key in d_reference:
            assert_close(d_value[key], d_reference[key], RTOL_CHI_SQ, f"{rel_path}: {key}")
    for key in ("der_chi_sq", "dder_chi_sq_diagonal"):
        assert_close(d_value[key], d_reference[key], RTOL_DERIVATIVE, f"{rel_path}: {key}")


def test_procedures_of_the_powder_route_are_pinned(pinned):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d_value = compute_procedure_results()
    d_reference = pinned["procedures"]
    for key in ("index_powder_pattern_pbso4", "diagnose_fit_pbso4", "diagnose_fit_ho2banio5"):
        assert d_value[key] == d_reference[key], key
    d_k, d_k_reference = d_value["propagation_vectors_ho2banio5"], d_reference["propagation_vectors_ho2banio5"]
    assert [d["k"] for d in d_k["vectors"]] == [d["k"] for d in d_k_reference["vectors"]]
    assert [d["n_satellite"] for d in d_k["vectors"]] == [d["n_satellite"] for d in d_k_reference["vectors"]]
    assert_close([d["n_chance"] for d in d_k["vectors"]], [d["n_chance"] for d in d_k_reference["vectors"]],
                 RTOL_DERIVATIVE, "n_chance")
    assert d_k["unexplained"].keys() == d_k_reference["unexplained"].keys()
    for name, l_peak in d_k["unexplained"].items():
        assert_close(l_peak, d_k_reference["unexplained"][name], RTOL_DERIVATIVE, f"unexplained {name}")
    for key in [key for key in d_reference if key.startswith("index_powder_lines_")]:
        l_cell, l_reference = d_value[key], d_reference[key]
        assert [(d["system"], d["centring"], d["n_indexed"]) for d in l_cell] == \
            [(d["system"], d["centring"], d["n_indexed"]) for d in l_reference], key
        for d_cell, d_cell_reference in zip(l_cell, l_reference):
            assert_close(d_cell["cell"], d_cell_reference["cell"], RTOL_DERIVATIVE, f"{key} cell")
            assert_close(d_cell["m20"], d_cell_reference["m20"], RTOL_DERIVATIVE, f"{key} m20")
            assert abs(d_cell["zero"] - d_cell_reference["zero"]) < 1e-6, f"{key} zero"


if __name__ == "__main__":  # write the pinned values again (a change of the physics)
    logging.disable(logging.CRITICAL)
    with open(FILE_PINNED, "w", encoding="utf-8") as fid:
        json.dump(compute_all(), fid, indent=1)
        fid.write("\n")
    sys.stdout.write(f"written {FILE_PINNED}\n")
