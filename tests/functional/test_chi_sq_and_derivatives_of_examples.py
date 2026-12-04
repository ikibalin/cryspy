"""Fixer of the calculation: chi_sq of every example, the precalculated data
of the minimizer and the analytical derivatives of chi_sq.

The refactoring of the calculation (Roadmap, stage 3) must not change
chi_sq: the values of the examples are kept here with the relative
tolerance CHI_SQ_TOLERANCE (1e-6: different platforms and BLAS give the
last digits differently, a change of the model gives far more). Every
analytical derivative of chi_sq is either NaN (not implemented: nothing
may take chi_sq for independent of the parameter) or equal to the central
finite difference within DERIVATIVE_TOLERANCE. The data kept for the next
call of the minimizer follow every refined parameter, also one refined
alone (the kept part must not be the one this parameter changes).
"""
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.procedure_rhochi.rhochi_by_dictionary import rhochi_calc_chi_sq_by_dictionary

DIR_EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples")

# (file of the example, chi_sq without refinement, number of points)
L_EXAMPLE = [
    ("rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T/rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif",
     3273.868338018281, 756),
    ("rhochi_polarized_powder_2d_DyAl_5K_5T/rhochi_polarized_powder_2d_DyAl_5K_5T.rcif", 67620.69074672606, 20481),
    ("rhochi_single_susceptibility_Ho2Ti2O7/rhochi_single_susceptibility_Ho2Ti2O7.rcif", 1135.4124520959047, 94),
    ("rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2/rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2.rcif",
     2171.1988106500667, 4901),
    ("rhochi_unpolarized_powder_1d_k_Ho2BaNiO5/rhochi_unpolarized_powder_1d_k_Ho2BaNiO5.rcif", 10735.340996506675, 400),
    ("rhochi_unpolarized_single_crystal_k_Cs3Cr2Br9/rhochi_unpolarized_single_crystal_k_Cs3Cr2Br9.rcif",
     194.31730969991543, 62),
    ("rhochi_unpolarized_powder_1d_PbSO4/rhochi_unpolarized_powder_1d_PbSO4.rcif", 21016.130275675474, 2910),
    ("rhochi_unpolarized_powder_1d_xrays_PbSO4/rhochi_unpolarized_powder_1d_xrays_PbSO4.rcif", 6493.175635911986, 7001),
    ("rhochi_unpolarized_tof_powder_CeCuAl/rhochi_unpolarized_tof_powder_CeCuAl.rcif", 10711.721264458864, 3692),
    ("only_for_test/CuDSON.rcif", 104444.83339194974, 2113),
    ("only_for_test/emso.rcif", 858018.8198684104, 55848),
    ("only_for_test/Mg2Sb3Yb3O14.rcif", 101.66484104964229, 128),
    ("only_for_test/Mg2Sb3Ho3O14.rcif", 573.3120532779399, 535),
    ("only_for_test/mnbi4te7_single_lambdaover2.rcif", 438.6224394920049, 142),
]
L_FILE = [item[0] for item in L_EXAMPLE]
L_ID = [item[0].split("/")[-1] for item in L_EXAMPLE]
CHI_SQ_TOLERANCE = 1e-6
DERIVATIVE_TOLERANCE = 2e-3
# relative step of the central difference: the truncation error goes as the
# step squared, the rounding error of chi_sq as its inverse
STEP = 1e-6


def take_dictionary(file_name: str) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cryspy.load_file(os.path.join(DIR_EXAMPLES, file_name)).get_dictionary()


def calc_chi_sq(global_dict: dict, dict_in_out: dict = None, flag_use_precalculated_data: bool = False,
                flag_calc_analytical_derivatives: bool = False):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return rhochi_calc_chi_sq_by_dictionary(
            global_dict, dict_in_out={} if dict_in_out is None else dict_in_out,
            flag_use_precalculated_data=flag_use_precalculated_data,
            flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)


def take_parameter_id(way) -> str:
    return f"{way[0]}.{way[1]}{tuple(int(index) for index in numpy.atleast_1d(way[2]))}"


@pytest.mark.parametrize("file_name, chi_sq, n_point", L_EXAMPLE, ids=L_ID)
def test_chi_sq_of_the_example_is_kept(file_name, chi_sq, n_point):
    result = calc_chi_sq(take_dictionary(file_name))
    assert result[1] == n_point
    assert result[0] == pytest.approx(chi_sq, rel=CHI_SQ_TOLERANCE)


@pytest.mark.parametrize("file_name", L_FILE, ids=L_ID)
def test_precalculated_data_follow_every_parameter(file_name):
    """The minimizer reuses the data of the call before: after a step of
    any refined parameter chi_sq is that of a fresh calculation (a stale
    part would make the finite-difference gradient wrong)."""
    global_dict = take_dictionary(file_name)
    dict_in_out = {}
    chi_sq_0, _, _, _, l_way = calc_chi_sq(global_dict, dict_in_out)
    for way in l_way:
        values = global_dict[way[0]][way[1]]
        value_0 = float(values[way[2]])
        values[way[2]] = value_0 + 0.01 * max(abs(value_0), 0.1)
        chi_sq_cached = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)[0]
        chi_sq_fresh = calc_chi_sq(global_dict)[0]
        values[way[2]] = value_0
        chi_sq_back = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)[0]
        assert chi_sq_cached == pytest.approx(chi_sq_fresh, rel=1e-9), take_parameter_id(way)
        assert chi_sq_back == pytest.approx(chi_sq_0, rel=1e-9), take_parameter_id(way)


@pytest.mark.parametrize("file_name", L_FILE, ids=L_ID)
def test_analytical_derivatives_are_unknown_or_right(file_name):
    global_dict = take_dictionary(file_name)
    chi_sq_0, _, der_chi_sq, _, l_way = calc_chi_sq(global_dict, flag_calc_analytical_derivatives=True)
    assert len(der_chi_sq) == len(l_way)
    l_wrong = []
    for way, derivative in zip(l_way, numpy.asarray(der_chi_sq, dtype=float)):
        if numpy.isnan(derivative):
            continue  # not implemented: told as unknown
        values = global_dict[way[0]][way[1]]
        value_0 = float(values[way[2]])
        step = STEP * max(abs(value_0), 1e-2)
        values[way[2]] = value_0 + step
        chi_sq_plus = calc_chi_sq(global_dict)[0]
        values[way[2]] = value_0 - step
        chi_sq_minus = calc_chi_sq(global_dict)[0]
        values[way[2]] = value_0
        numerical = (chi_sq_plus - chi_sq_minus) / (2. * step)
        scale = max(abs(numerical), abs(derivative), 1e-6 * chi_sq_0 / max(abs(value_0), 1e-2))
        if abs(derivative - numerical) > DERIVATIVE_TOLERANCE * scale:
            l_wrong.append(f"{take_parameter_id(way)}: analytical {derivative:.6g}, numerical {numerical:.6g}")
    assert l_wrong == []



def take_single_refinements(global_dict: dict) -> list:
    """Ways (block, key, index) of the first element of every array of a
    block that can be refined (flags_<key> of the same shape)."""
    l_way = []
    for block_name, block in global_dict.items():
        if not isinstance(block, dict):
            continue
        for key in block.keys():
            if key.startswith("flags_") and key[6:] in block.keys():
                values = numpy.asarray(block[key[6:]])
                if values.size > 0 and values.dtype.kind in "fc" and values.shape == numpy.shape(block[key]):
                    l_way.append((block_name, key[6:], numpy.unravel_index(0, values.shape)))
    return l_way


@pytest.mark.parametrize("file_name", L_FILE, ids=L_ID)
def test_precalculated_data_follow_a_parameter_refined_alone(file_name):
    """As test_precalculated_data_follow_every_parameter, but with only one
    parameter refined: a part of the calculation kept for the other
    refined parameters must not hide the change of this one."""
    global_dict = take_dictionary(file_name)
    l_way = take_single_refinements(global_dict)
    for block in global_dict.values():
        if isinstance(block, dict):
            for key in block.keys():
                if key.startswith("flags_"):
                    block[key] = numpy.zeros_like(block[key], dtype=bool)
    l_wrong = []
    for way in l_way:
        flags = global_dict[way[0]]["flags_" + way[1]]
        flags[way[2]] = True
        values = global_dict[way[0]][way[1]]
        value_0 = values[way[2]]
        dict_in_out = {}
        calc_chi_sq(global_dict, dict_in_out)
        values[way[2]] = value_0 + 0.01 * max(abs(value_0), 0.1)
        chi_sq_cached = calc_chi_sq(global_dict, dict_in_out, flag_use_precalculated_data=True)[0]
        chi_sq_fresh = calc_chi_sq(global_dict)[0]
        values[way[2]] = value_0
        flags[way[2]] = False
        if chi_sq_cached != pytest.approx(chi_sq_fresh, rel=1e-9):
            l_wrong.append(f"{take_parameter_id(way)}: cached {chi_sq_cached:.10g}, fresh {chi_sq_fresh:.10g}")
    assert l_wrong == []
