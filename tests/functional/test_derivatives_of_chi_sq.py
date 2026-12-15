"""Analytical derivatives of chi_sq of single crystals and powders: every
parameter has its column (a parameter without an analytical derivative
shifted the columns of the ones after it, or the calculation failed), a
derivative not implemented is NaN, not zero, and the scale of unpolarized
intensities has its derivative."""
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.refinement.by_dictionary import rhochi_calc_chi_sq_by_dictionary

DIR_EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples")


def calc_chi_sq(global_dict: dict, flag_calc_analytical_derivatives: bool = False):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return rhochi_calc_chi_sq_by_dictionary(
            global_dict, dict_in_out={}, flag_calc_analytical_derivatives=flag_calc_analytical_derivatives)


def test_parameter_without_derivative_keeps_the_columns_aligned():
    """mnbi4te7: the susceptibility of the crystal has no analytical
    derivative; the calculation failed with IndexError."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(os.path.join(
            DIR_EXAMPLES, "only_for_test", "mnbi4te7_single_lambdaover2.rcif")).get_dictionary()
    _, _, der_chi_sq, dder_chi_sq, l_way = calc_chi_sq(global_dict, flag_calc_analytical_derivatives=True)
    assert len(der_chi_sq) == len(l_way) and numpy.shape(dder_chi_sq) == (len(l_way), len(l_way))
    d_der = {way[1]: value for way, value in zip(l_way, der_chi_sq)}
    assert numpy.isnan(d_der["atom_para_susceptibility"])
    assert numpy.isfinite(d_der["extinction_radius"]) and numpy.isfinite(d_der["c_lambda2"])



def test_experiment_parameter_without_derivative_is_nan():
    """mnbi4te7: the wavelength of a single crystal experiment has no
    analytical derivative; its refinement failed with AttributeError."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(os.path.join(
            DIR_EXAMPLES, "only_for_test", "mnbi4te7_single_lambdaover2.rcif")).get_dictionary()
    diffrn_name = [name for name in global_dict.keys() if name.startswith("diffrn_")][0]
    global_dict[diffrn_name]["flags_wavelength"] = numpy.ones_like(global_dict[diffrn_name]["wavelength"], dtype=bool)
    _, _, der_chi_sq, _, l_way = calc_chi_sq(global_dict, flag_calc_analytical_derivatives=True)
    d_der = {way[1]: value for way, value in zip(l_way, der_chi_sq)}
    assert len(der_chi_sq) == len(l_way) and numpy.isnan(d_der["wavelength"])

@pytest.mark.parametrize("file_name", [
    "rhochi_polarized_powder_2d_DyAl_5K_5T/rhochi_polarized_powder_2d_DyAl_5K_5T.rcif",
    "rhochi_unpolarized_powder_1d_PbSO4/rhochi_unpolarized_powder_1d_PbSO4.rcif",
    "rhochi_unpolarized_tof_powder_CeCuAl/rhochi_unpolarized_tof_powder_CeCuAl.rcif"])
def test_powder_derivatives_not_implemented_are_nan(file_name):
    """Powder patterns gave zero derivatives (as if chi_sq did not depend on
    the parameters) or failed (pd2d, UnboundLocalError)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_dict = cryspy.load_file(os.path.join(DIR_EXAMPLES, file_name)).get_dictionary()
    _, _, der_chi_sq, _, l_way = calc_chi_sq(global_dict, flag_calc_analytical_derivatives=True)
    assert len(der_chi_sq) == len(l_way) and numpy.all(numpy.isnan(der_chi_sq))


def test_scale_of_unpolarized_intensities_has_its_derivative():
    """The derivative of chi_sq over the scale of a single crystal was zero
    (FIXME): unpolarized intensities are scale (I+ + I-)."""
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "basic_operations"))
    from test_assistant_chat_buttons import RCIF
    obj = cryspy.str_to_globaln(RCIF)
    cryspy.simulation_single_crystal(obj)
    obj.diffrn_sc.phase.scale = 0.7
    obj.diffrn_sc.phase.scale_refinement = True
    obj.crystal_fe.atom_site["O"].b_iso_or_equiv_refinement = True
    global_dict = obj.get_dictionary()
    _, _, der_chi_sq, _, l_way = calc_chi_sq(global_dict, flag_calc_analytical_derivatives=True)
    i_scale = [way[1] for way in l_way].index("phase_scale")
    values = global_dict[l_way[i_scale][0]]["phase_scale"]
    value_0 = float(values[0])
    step = 1e-6 * value_0
    values[0] = value_0 + step
    chi_sq_plus = calc_chi_sq(global_dict)[0]
    values[0] = value_0 - step
    chi_sq_minus = calc_chi_sq(global_dict)[0]
    values[0] = value_0
    assert der_chi_sq[i_scale] == pytest.approx((chi_sq_plus - chi_sq_minus) / (2. * step), rel=1e-5)


def form_crystal_field_dictionary(exchange: float, c_lambda2: float | None, flag_powder: bool = False):
    """Flip ratios and magnetization of the crystal field of Ho2Ti2O7
    simulated (of a single crystal, or of a powder at two fields and two
    temperatures), then three Stevens parameters and the scale of the
    magnetization changed by 5 % and marked as refined."""
    from cryspy.numerics.magnetism.crystal_field import STEVENS_INDICES
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="crystal_field", exchange=exchange)
    cryspy.simulation_fliping_ratio(cryspy_object)
    if flag_powder:
        cryspy.simulation_magnetization_powder(
            cryspy_object, field_min=1., field_max=2., field_step=1., temperature_min=5., temperature_max=10.,
            temperature_step=5., n_theta=2)
        name = "magnetization_magn_powder"
    else:
        cryspy.simulation_magnetization_single_crystal(
            cryspy_object, field_theta=60., field_phi=30., field_min=1., field_max=2., field_step=1.)
        name = "magnetization_magn_single_crystal"
    global_dict = cryspy_object.get_dictionary()
    dict_crystal = global_dict["crystal_ho2ti2o7"]
    if c_lambda2 is not None:
        global_dict["diffrn_fr"]["c_lambda2"] = numpy.array([c_lambda2])
        global_dict["diffrn_fr"]["flags_c_lambda2"] = numpy.array([False])
    index_parameter = [STEVENS_INDICES.index(nm) for nm in ((2, 0), (4, 3), (6, 6))]
    dict_crystal["atom_cef_parameters"][index_parameter, 0] *= 1.05
    flags = numpy.zeros(dict_crystal["atom_cef_parameters"].shape, dtype=bool)
    flags[index_parameter, 0] = True
    dict_crystal["flags_atom_cef_parameters"] = flags
    global_dict[name]["phase_scale"] *= 1.05
    global_dict[name]["flags_phase_scale"] = numpy.ones_like(global_dict[name]["phase_scale"], dtype=bool)
    return global_dict


@pytest.mark.parametrize(("exchange", "c_lambda2", "flag_powder"), [
    (0., None, False), (0.05, None, False), (0., 0.05, False), (0.05, None, True)])
def test_stevens_parameters_have_analytical_derivatives(exchange, c_lambda2, flag_powder):
    """d chi_sq/dB_n^m of the flip ratios (with the lambda/2 contamination)
    and of the magnetization of a single crystal or a powder, by the linear
    response of the levels, and d chi_sq/d scale of the magnetization,
    against central differences."""
    global_dict = form_crystal_field_dictionary(exchange, c_lambda2, flag_powder)
    _, _, der_chi_sq, _, l_way = calc_chi_sq(global_dict, flag_calc_analytical_derivatives=True)
    assert [way[1] for way in l_way] == ["atom_cef_parameters"] * 3 + ["phase_scale"]
    for way, derivative in zip(l_way, der_chi_sq):
        array = global_dict[way[0]][way[1]]
        value = array[way[2]]
        step = 1e-5 * abs(value)
        array[way[2]] = value + step
        chi_sq_plus = calc_chi_sq(global_dict)[0]
        array[way[2]] = value - step
        chi_sq_minus = calc_chi_sq(global_dict)[0]
        array[way[2]] = value
        assert derivative == pytest.approx((chi_sq_plus - chi_sq_minus) / (2. * step), rel=1e-5)
