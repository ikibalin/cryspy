"""chi_sq and the refinement by dictionaries give named results that unpack as tuples."""
import os

import cryspy
from cryspy.refinement.by_dictionary import rhochi_calc_chi_sq_by_dictionary, rhochi_rietveld_refinement_by_dictionary
from cryspy.refinement.results import ChiSqResult, RefinementResult

FILE_NAME = os.path.join(os.path.dirname(__file__), "single_crystal.rcif")


def take_global_dict() -> dict:
    return cryspy.load_file(FILE_NAME).get_dictionary()


def test_chi_sq_result_has_names_and_unpacks():
    result = rhochi_calc_chi_sq_by_dictionary(take_global_dict(), dict_in_out={})
    assert isinstance(result, ChiSqResult)
    chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter_names = result
    assert result.chi_sq == chi_sq and result.n_point == n_point > 0
    assert result.parameter_names == parameter_names
    assert der_chi_sq.shape == (len(parameter_names),)
    assert dder_chi_sq.shape == (len(parameter_names), len(parameter_names))


def test_refinement_result_has_names_and_unpacks():
    global_dict = take_global_dict()
    global_dict["diffrn_ho2ti2o7"]["flags_extinction_radius"][:] = True
    result = rhochi_rietveld_refinement_by_dictionary(global_dict)
    assert isinstance(result, RefinementResult)
    chi_sq, parameter_names, dict_in_out, optimize_result = result
    assert result.chi_sq == chi_sq
    assert result.dict_in_out is dict_in_out
    assert result.optimize_result is optimize_result
    assert len(optimize_result.x) >= 1
    assert ("diffrn_ho2ti2o7", "extinction_radius", (0, )) in parameter_names
