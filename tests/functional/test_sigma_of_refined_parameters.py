"""Sigmas of the refined parameters are those of the least squares.

The covariance of the parameters at the minimum is (J^T J)^-1, J the
Jacobian of the residuals (exp - model)/sigma; it is found here
independently, by finite differences of the residual vector. CrysPy takes
the sigmas from the inverse Hessian H^-1 of chi^2 (numerical second
derivatives), and H = 2 J^T J: the sigmas were sqrt(diag(H^-1)), sqrt(2)
too small.

The refined parameters are the susceptibility of Ho on its cubic site
(flip ratios of HoTi): the inverse Hessian is in the units of the
dictionary, where the refined component is the one before the symmetry
projector (test_susceptibility_sigma_constraint checks the projection).
"""
import os

import numpy
import pytest

import cryspy
from cryspy.cif.base.parameter_paths import take_parameter_entries, take_parameter_records
from cryspy.refinement.by_dictionary import form_residual_vector, rhochi_calc_chi_sq_by_dictionary

F_NAME = os.path.join(os.path.dirname(os.path.abspath(__file__)), "HoTi_single_test", "main.rcif")
L_PATH = ["crystal_ho2ti2o7.atom_site_susceptibility[Ho1].chi_11",
          "crystal_ho2ti2o7.atom_site_susceptibility[Ho1].chi_12"]


def calc_sigma_by_residuals(global_object, l_path: list) -> numpy.ndarray:
    """sqrt(diag((J^T J)^-1)) at the parameters of the object, in the units
    of the dictionary; J by central differences of the residual vector."""
    global_dict = global_object.get_dictionary()
    d_entry = take_parameter_entries(global_object, global_dict, l_path=l_path)
    l_way = [d_entry[path].way for path in l_path]

    def calc_residual(values):
        for (block_name, key, index), value in zip(l_way, values):
            array = numpy.array(global_dict[block_name][key], dtype=float)
            array[index] = value
            global_dict[block_name][key] = array
        dict_in_out: dict = {}
        rhochi_calc_chi_sq_by_dictionary(global_dict, dict_in_out=dict_in_out)
        return form_residual_vector(global_dict, dict_in_out)

    param_0 = numpy.array([numpy.array(global_dict[block_name][key], dtype=float)[index]
                           for block_name, key, index in l_way])
    l_column = []
    for i_param, value in enumerate(param_0):
        step = 1e-4 * (abs(value) + 1e-3)
        param_plus, param_minus = param_0.copy(), param_0.copy()
        param_plus[i_param] += step
        param_minus[i_param] -= step
        l_column.append((calc_residual(param_plus) - calc_residual(param_minus)) / (2. * step))
    jacobian = numpy.stack(l_column, axis=1)
    return numpy.sqrt(numpy.diag(numpy.linalg.inv(jacobian.T @ jacobian)))


def test_sigmas_are_those_of_the_least_squares():
    global_object = cryspy.load_file(F_NAME)
    global_object.fix_variables()
    d_record = {record.path: record for record in take_parameter_records(global_object)}
    for path in L_PATH:
        assert d_record[path].set_refinement(True), path
    cryspy.rhochi_rietveld_refinement(global_object)

    inv_hessian = global_object.inversed_hessian
    d_sigma = dict(zip([str(label) for label in inv_hessian.label], inv_hessian.sigma))
    sigma = numpy.array([d_sigma[path] for path in L_PATH])
    sigma_expected = calc_sigma_by_residuals(global_object, L_PATH)
    # the Hessian of chi^2 has the term sum(r d2r/dp2) too (chi^2/n = 12
    # here) and steps of 1 %: 2-4 % from J^T J; sqrt(2) too small before
    assert sigma == pytest.approx(sigma_expected, rel=0.1)
