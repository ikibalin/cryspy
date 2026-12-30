"""Refinement with a linear constraint between two parameters (x+y=b)."""
import logging
import os

import numpy

import cryspy
from cryspy.assistant.parameters import (
    take_dict_paths,
    take_parameter_records,
)
from cryspy.refinement.rhochi import log_refined_parameters

F_NAME = os.path.join(os.path.dirname(__file__), "twin_tbte3", "main.rcif")


def test_refinement_keeps_linear_constraint(caplog):
    obj = cryspy.load_file(F_NAME)
    # only the two coordinates: the extinction radius 0 of the file makes
    # the Hessian of all parameters singular
    obj.fix_variables()
    cryspy.add_constraint(obj, "y1 + y2 = 1.5", {
        "y1": "tbte3.atom_site[Te1].fract_y", "y2": "tbte3.atom_site[Te2].fract_y"})
    atom_site = obj.crystal_tbte3.atom_site
    # the start values do not satisfy the constraint
    assert not numpy.isclose(atom_site["Te1"].fract_y + atom_site["Te2"].fract_y, 1.5)

    with caplog.at_level(logging.INFO, logger="cryspy"):
        cryspy.rhochi_rietveld_refinement(obj)
    l_message = [record.getMessage() for record in caplog.records]
    # fitting and constrained parameters are logged by their full paths
    i_fit = l_message.index("Number of fitting parameters 1")
    assert l_message[i_fit + 1].startswith(" - crystal_tbte3.atom_site[Te1].fract_y ")
    assert " - crystal_tbte3.atom_site[Te2].fract_y" in l_message
    # optimal parameters are logged by their full paths and marks
    assert any(record.getMessage().startswith(" - crystal_tbte3.atom_site[Te2].fract_y ")
               and record.getMessage().endswith("[y2]") for record in caplog.records)

    y_1, y_2 = atom_site["Te1"].fract_y, atom_site["Te2"].fract_y
    assert numpy.isclose(y_1 + y_2, 1.5, atol=1e-10)
    assert abs(y_1 - 0.92893) < 0.01
    # dependent parameter: sigma from the covariance of the free one
    assert atom_site["Te2"].fract_y_sigma > 0.
    assert numpy.isclose(atom_site["Te1"].fract_y_sigma, atom_site["Te2"].fract_y_sigma)


def test_dependent_parameter_gets_the_sigma_of_the_least_squares(monkeypatch):
    """When the numerical inverse Hessian fails (singular), the covariance
    of the least squares is taken, mapped to the dependent parameters: the
    sigmas of the free parameters were paired with the names of all of
    them, and the dependent one got none."""
    from cryspy.refinement import rhochi
    obj = cryspy.load_file(F_NAME)
    obj.fix_variables()
    cryspy.add_constraint(obj, "y1 + y2 = 1.5", {
        "y1": "tbte3.atom_site[Te1].fract_y", "y2": "tbte3.atom_site[Te2].fract_y"})
    monkeypatch.setattr(rhochi, "estimate_inversed_hessian_matrix",
                        lambda func, param_0, steps=None: (None, numpy.zeros(len(param_0))))
    cryspy.rhochi_rietveld_refinement(obj)
    atom_site = obj.crystal_tbte3.atom_site
    assert atom_site["Te1"].fract_y_sigma > 0.
    assert numpy.isclose(atom_site["Te1"].fract_y_sigma, atom_site["Te2"].fract_y_sigma)
    assert obj.is_attribute("inversed_hessian")


def test_refinement_with_soft_constraint():
    def refine(sigma):
        obj = cryspy.load_file(F_NAME)
        obj.fix_variables()
        cryspy.add_constraint(obj, "y1 + y2 = 1.5", {
            "y1": "tbte3.atom_site[Te1].fract_y", "y2": "tbte3.atom_site[Te2].fract_y"},
            sigma=sigma)
        cryspy.rhochi_rietveld_refinement(obj)
        atom_site = obj.crystal_tbte3.atom_site
        return atom_site["Te1"].fract_y + atom_site["Te2"].fract_y

    # the data alone move the sum to 1.569 (the other parameters are fixed,
    # chi_sq ~ 1e7): a tight restraint keeps the start sum 1.5, a loose one
    # lets the data decide
    assert abs(refine(1e-5) - 1.5) < 1e-3
    assert refine(1e-2) > 1.55


def test_dict_paths_of_refined_parameters():
    obj = cryspy.load_file(F_NAME)
    obj.fix_variables()
    crystal = obj.crystal_tbte3
    crystal.atom_site["Te1"].occupancy_refinement = True
    crystal.atom_site["Te2"].fract_y_refinement = True
    crystal.cell.length_c_refinement = True
    value_before = crystal.atom_site["Te1"].occupancy
    d_path = take_dict_paths(obj, obj.get_dictionary())
    assert sorted(d_path.values()) == [
        "crystal_tbte3.atom_site[Te1].occupancy", "crystal_tbte3.atom_site[Te2].fract_y",
        "crystal_tbte3.cell.length_c"]
    # the ways are those of the refinement
    assert d_path[("crystal_tbte3", "unit_cell_parameters", (2, ))] == "crystal_tbte3.cell.length_c"
    # values are restored after the search
    assert numpy.isclose(crystal.atom_site["Te1"].occupancy, value_before, rtol=0., atol=1e-12)


def test_log_with_text_values(caplog):
    # loops unknown to the data block (atom_site_susceptibility of a diffrn
    # block): a value written as text by a refinement becomes a number,
    # their numerical columns are typed as in the known categories
    f_name = os.path.join(
        os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
        "rhochi_single_susceptibility_Ho2Ti2O7", "rhochi_single_susceptibility_Ho2Ti2O7.rcif")
    obj = cryspy.load_file(f_name)
    dict_global = obj.get_dictionary()
    record = [record for record in take_parameter_records(obj)
              if record.path == "diffrn_ho2ti2o7.atom_site_susceptibility[Ho1].chi_11"][0]
    setattr(record.item, record.attribute, "3.329")
    d_path = take_dict_paths(obj, dict_global)
    assert "crystal_ho2ti2o7.atom_site_susceptibility[Ho1].chi_11" in d_path.values()
    assert record.value == 3.329
    with caplog.at_level(logging.INFO, logger="cryspy"):
        log_refined_parameters(obj)
    assert " - diffrn_ho2ti2o7.atom_site_susceptibility[Ho1].chi_11 3.32900 ± 0.04800" in \
        [record.getMessage() for record in caplog.records]


def test_report_refined_parameters_is_logged(caplog):
    f_name = os.path.join(
        os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
        "rhochi_single_susceptibility_Ho2Ti2O7", "rhochi_single_susceptibility_Ho2Ti2O7.rcif")
    obj = cryspy.load_file(f_name)
    report = cryspy.report_refined_parameters(obj)
    l_line = report.split("\n")
    assert len(l_line) == len([record for record in take_parameter_records(obj)
                               if record.flag_refinement])
    assert all(line.startswith(" - ") for line in l_line)
    with caplog.at_level(logging.INFO, logger="cryspy"):
        log_refined_parameters(obj)
    assert [record.getMessage() for record in caplog.records] == \
        ["Optimal parameters:"] + l_line
    obj.fix_variables()
    assert cryspy.report_refined_parameters(obj) == ""


def test_refinement_with_constraint_on_u_iso(caplog):
    """u1 + u2 = 0.02 holds for u_iso_or_equiv (b_iso = 8 pi^2 u_iso in the
    dictionary), also when only u1 is refined by the user."""
    obj = cryspy.load_file(F_NAME)
    obj.fix_variables()
    atom_site = obj.crystal_tbte3.atom_site
    atom_site["Te1"].u_iso_or_equiv = 0.01
    atom_site["Te2"].u_iso_or_equiv = 0.005
    cryspy.add_constraint(obj, "u1 + u2 = 0.02", {
        "u1": "tbte3.atom_site[Te1].u_iso_or_equiv", "u2": "tbte3.atom_site[Te2].u_iso_or_equiv"})
    atom_site["Te2"].u_iso_or_equiv_refinement = False
    with caplog.at_level(logging.INFO, logger="cryspy"):
        cryspy.rhochi_rietveld_refinement(obj)
    assert " - crystal_tbte3.atom_site[Te2].u_iso_or_equiv" in \
        [record.getMessage() for record in caplog.records]
    assert atom_site["Te2"].u_iso_or_equiv_refinement
    u_1, u_2 = atom_site["Te1"].u_iso_or_equiv, atom_site["Te2"].u_iso_or_equiv
    assert numpy.isclose(u_1 + u_2, 0.02, rtol=0., atol=1e-10)
    assert not numpy.isclose(u_1, 0.01, rtol=0., atol=1e-5)
    assert numpy.isclose(atom_site["Te1"].u_iso_or_equiv_sigma, atom_site["Te2"].u_iso_or_equiv_sigma)
