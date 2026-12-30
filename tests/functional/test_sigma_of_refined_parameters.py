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


def calc_jacobian_t_jacobian(global_object, l_path: list) -> numpy.ndarray:
    """J^T J at the parameters of the object, in the units of the
    dictionary; J by central differences of the residual vector."""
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
    calc_residual(param_0)
    return jacobian.T @ jacobian


def calc_sigma_by_residuals(global_object, l_path: list) -> numpy.ndarray:
    """sqrt(diag((J^T J)^-1)) at the parameters of the object, in the units
    of the dictionary (calc_jacobian_t_jacobian)."""
    return numpy.sqrt(numpy.diag(numpy.linalg.inv(calc_jacobian_t_jacobian(global_object, l_path))))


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


RCIF_FE = """global_
data_fe
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt "F m -3 m"
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_adp_type
_atom_site_B_iso_or_equiv
  Fe  Fe  0.0  0.0  0.0  1.0  Biso  0.3
"""
L_PATH_POWDER = ["crystal_fe.cell.length_a", "pd_unpd.setup.offset_ttheta", "pd_unpd.phase[fe].scale",
                 "crystal_fe.atom_site[Fe].b_iso_or_equiv"]


def test_sigmas_and_correlations_of_a_powder_are_those_of_the_least_squares():
    """The sigmas were taken from second differences of chi^2 with steps
    of 1 % of each value: 0.04 Å for the cell length 4 Å, whose sigma is
    2e-4 Å. A simulated pattern (Poisson-like noise, fixed seed) gave
    sigma(a) 2.7 times too large and r(a, zero shift) 0.006 instead of 0.91.
    The sigmas of the least squares are now the steps."""
    global_object = cryspy.str_to_globaln(RCIF_FE)
    cryspy.simulation_unpolarized_neutron_powder_diffraction(
        global_object, wavelength=2.4, ttheta_min=20., ttheta_max=120., ttheta_step=0.1)
    meas = global_object.pd_unpd.pd_meas
    intensity = numpy.array(meas.intensity, dtype=float)
    sigma_intensity = numpy.sqrt(numpy.maximum(intensity, 1.))
    meas.numpy_intensity = intensity + numpy.random.default_rng(3).normal(size=intensity.size) * sigma_intensity
    meas.numpy_intensity_sigma = sigma_intensity
    meas.numpy_to_items()
    d_record = {record.path: record for record in take_parameter_records(global_object)}
    for path in L_PATH_POWDER:
        assert d_record[path].set_refinement(True), path
    cryspy.rhochi_rietveld_refinement(global_object)

    inv_hessian = global_object.inversed_hessian
    l_label = [str(label) for label in inv_hessian.label]
    l_index = [l_label.index(path) for path in L_PATH_POWDER]
    correlation = numpy.array(inv_hessian.correlation_matrix, dtype=float)[numpy.ix_(l_index, l_index)]
    sigma = numpy.array(inv_hessian.sigma, dtype=float)[l_index]
    sigma_expected = calc_sigma_by_residuals(global_object, L_PATH_POWDER)
    covariance = numpy.linalg.inv(calc_jacobian_t_jacobian(global_object, L_PATH_POWDER))
    assert sigma == pytest.approx(sigma_expected, rel=0.02)
    assert correlation == pytest.approx(covariance / numpy.outer(sigma_expected, sigma_expected), abs=0.02)
    assert numpy.all(numpy.abs(correlation) <= 1. + 1e-9)
