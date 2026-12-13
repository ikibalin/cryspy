"""Steps shared by the powder experiments pd, pd2d and tof from a phase to
the intensities of its reflections (procedure_rhochi.rhochi_powder_phase)."""
import numpy
import pytest

from cryspy.procedure_rhochi.rhochi_powder_phase import (
    calc_powder_iint_2d_of_phase,
    choose_texture_correction,
    take_unit_cell_of_phase,
)


def test_unit_cell_of_a_phase_with_the_constraints_of_its_symmetry():
    """A refined cubic cell keeps b = c = a (sc_uc, v_uc); not refined, the
    cell is taken as it is."""
    d_crystal = {"unit_cell_parameters": numpy.array([5., 5.1, 4.9, 1.5, 1.6, 1.7]),
                 "flags_unit_cell_parameters": numpy.array([True, False, False, False, False, False]),
                 "sc_uc": numpy.zeros((6, 6)), "v_uc": numpy.array([0., 0., 0., 0.5, 0.5, 0.5]) * numpy.pi}
    d_crystal["sc_uc"][:3, 0] = 1.
    unit_cell_parameters, flag = take_unit_cell_of_phase(d_crystal)
    assert flag
    assert numpy.allclose(unit_cell_parameters, [5., 5., 5., 0.5 * numpy.pi, 0.5 * numpy.pi, 0.5 * numpy.pi])
    d_crystal["flags_unit_cell_parameters"][:] = False
    unit_cell_parameters, flag = take_unit_cell_of_phase(d_crystal)
    assert not flag and unit_cell_parameters is d_crystal["unit_cell_parameters"]


def test_one_texture_correction_of_a_phase():
    correction = numpy.array([0.9, 1.1])
    assert choose_texture_correction("fe", None, None) is None
    assert choose_texture_correction("fe", correction, None) is correction
    assert choose_texture_correction("fe", None, correction) is correction
    with pytest.raises(ValueError, match="'fe' has both"):
        choose_texture_correction("fe", correction, correction)


def test_intensities_of_a_2d_pattern():
    """Ordered moments perpendicular to the field (alpha = 90 deg): no
    polarization dependence, I+ = I- = |F_N|^2 + |F_M_perp|^2; without a
    magnetic part |F_N|^2; the intensities of the call before are taken
    when nothing they depend on is refined."""
    f_nucl = numpy.array([2. + 1.j, -1.])
    f_m_perp = numpy.array([[0.5, 0.], [0., 1.j], [0., 0.]], dtype=complex)
    alpha_det = numpy.full((3, 4), 0.5 * numpy.pi)
    d_factor = {"f_nucl": f_nucl, "flag_f_nucl": False, "flag_para": False, "flag_ordered": True,
                "f_m_perp_o": f_m_perp, "flag_f_m_perp_o": False}
    dict_in_out_phase = {}
    iint_plus, iint_minus = calc_powder_iint_2d_of_phase(d_factor, 0.9, 0.95, 1., alpha_det, dict_in_out_phase)
    expected = numpy.array([5.25, 2.])
    assert iint_plus.shape == (3, 4, 2)
    assert numpy.allclose(iint_plus, expected) and numpy.allclose(iint_minus, expected)
    assert dict_in_out_phase["iint_plus"] is iint_plus
    dict_in_out_phase["iint_plus"] = dict_in_out_phase["iint_minus"] = numpy.zeros(2)
    assert not calc_powder_iint_2d_of_phase(
        d_factor, 0.9, 0.95, 1., alpha_det, dict_in_out_phase, flag_use_precalculated_data=True)[0].any()
    assert calc_powder_iint_2d_of_phase(
        d_factor, 0.9, 0.95, 1., alpha_det, dict_in_out_phase, flag_use_precalculated_data=True,
        flags_beam_polarization=True)[0].any()
    d_factor = {"f_nucl": f_nucl, "flag_f_nucl": False, "flag_para": False, "flag_ordered": False}
    iint_plus, iint_minus = calc_powder_iint_2d_of_phase(d_factor, 0.9, 0.95, 1., alpha_det, {})
    assert numpy.allclose(iint_plus, [5., 1.]) and numpy.allclose(iint_minus, [5., 1.])
