"""The gradient methods of the refinement (BFGS, ...) take the analytical
derivatives of chi_sq where they are known: the refinement of the Stevens
parameters reaches the same minimum as with the finite differences of
scipy, with fewer calculations of chi_sq."""
import logging

import numpy
import pytest

import cryspy
from cryspy.numerics.magnetism.crystal_field import STEVENS_INDICES
from cryspy.refinement import by_dictionary
from cryspy.refinement.by_dictionary import rhochi_rietveld_refinement_by_dictionary


def form_stevens_refinement() -> dict:
    """Magnetization of the crystal field of Ho2Ti2O7 simulated, then two
    Stevens parameters changed by 3 % and the scale by 5 %, all refined."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="crystal_field")
    cryspy.simulation_magnetization_single_crystal(
        cryspy_object, field_theta=60., field_phi=30., field_min=2., field_max=6., field_step=2.,
        temperature_min=5., temperature_max=15., temperature_step=5.)
    global_dict = cryspy_object.get_dictionary()
    dict_crystal = global_dict["crystal_ho2ti2o7"]
    index_parameter = [STEVENS_INDICES.index(nm) for nm in ((2, 0), (4, 0))]
    dict_crystal["atom_cef_parameters"][index_parameter, 0] *= 1.03
    flags = numpy.zeros(dict_crystal["atom_cef_parameters"].shape, dtype=bool)
    flags[index_parameter, 0] = True
    dict_crystal["flags_atom_cef_parameters"] = flags
    dict_magnetization = global_dict["magnetization_magn_single_crystal"]
    dict_magnetization["phase_scale"] = dict_magnetization["phase_scale"] * 1.05
    dict_magnetization["flags_phase_scale"] = numpy.ones_like(dict_magnetization["phase_scale"], dtype=bool)
    return global_dict


def test_refinement_by_analytical_gradient(monkeypatch, caplog):
    global_dict = form_stevens_refinement()
    x_simulated = numpy.concatenate([[1.], global_dict["crystal_ho2ti2o7"]["atom_cef_parameters"][
        [STEVENS_INDICES.index((2, 0)), STEVENS_INDICES.index((4, 0))], 0] / 1.03])
    with caplog.at_level(logging.INFO, logger="cryspy"):
        chi_sq, _, _, res = rhochi_rietveld_refinement_by_dictionary(global_dict, "BFGS")
    assert "Derivatives are calculated analytically." in [record.getMessage() for record in caplog.records]
    # the simulated data and parameters are reached again (sigmas of 1 %:
    # chi_sq of the start ~ 1e3)
    assert chi_sq < 1e-3
    assert res.x == pytest.approx(x_simulated, rel=1e-3)

    monkeypatch.setattr(by_dictionary, "GRADIENT_METHODS", ())
    global_dict_numerical = form_stevens_refinement()
    chi_sq_numerical, _, _, res_numerical = rhochi_rietveld_refinement_by_dictionary(
        global_dict_numerical, "BFGS")
    assert chi_sq_numerical < 1e-3
    # 3 parameters: scipy calculates chi_sq 4 times per gradient, the
    # analytical gradient once and chi_sq once; the finite differences
    # stop farther from the minimum
    assert res.nfev < res_numerical.nfev


def test_refinement_without_known_derivatives_is_numerical(caplog):
    """A powder has no analytical derivatives: the gradient of scipy."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility")
    cryspy.simulation_polarized_neutron_powder_diffraction(
        cryspy_object, ttheta_min=10., ttheta_max=30., ttheta_step=0.5)
    global_dict = cryspy_object.get_dictionary()
    dict_pd = [value for key, value in global_dict.items() if key.startswith("pd_")][0]
    dict_pd["phase_scale"] = dict_pd["phase_scale"] * 1.05
    dict_pd["flags_phase_scale"] = numpy.ones_like(dict_pd["phase_scale"], dtype=bool)
    with caplog.at_level(logging.INFO, logger="cryspy"):
        chi_sq = rhochi_rietveld_refinement_by_dictionary(global_dict, "BFGS")[0]
    assert "Derivatives are calculated numerically." in [record.getMessage() for record in caplog.records]
    assert chi_sq < 1e-3
