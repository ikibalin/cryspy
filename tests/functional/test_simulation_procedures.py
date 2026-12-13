"""Every simulation procedure runs on the paramagnetic and on the magnetic
example crystal, also when parameters of the unit cell are marked as refined
(the derivatives by the unit cell were taken then, and the flipping ratio of
a paramagnetic crystal failed with KeyError 'eq_css')."""
import numpy
import pytest

import cryspy

CRYSTALS = {
    "paramagnetic": cryspy.simulation_paramagnetic_crystal,
    "magnetic": cryspy.simulation_magnetic_crystal,
}


def take_crystal_object(crystal_kind: str, refined_cell: bool):
    cryspy_object = cryspy.str_to_globaln("global_")
    CRYSTALS[crystal_kind](cryspy_object)
    if refined_cell:
        crystal = [item for item in cryspy_object.items if isinstance(item, cryspy.Crystal)][0]
        crystal.cell.length_a_refinement = True
    return cryspy_object


def take_experiments(cryspy_object, experiment_class):
    return [item for item in cryspy_object.items if isinstance(item, experiment_class)]


def check_flip_ratio(cryspy_object):
    diffrn = take_experiments(cryspy_object, cryspy.Diffrn)[0]
    fr = numpy.array(diffrn.diffrn_refln.fr, dtype=float)
    fr_calc = numpy.array(diffrn.diffrn_refln.fr_calc, dtype=float)
    assert fr.size > 0 and numpy.all(numpy.isfinite(fr_calc))
    # the simulated data are the calculated ones, and the field polarizes the moments
    assert numpy.allclose(fr, fr_calc, atol=1e-5)
    assert numpy.abs(fr - 1.).max() > 1e-3


def check_single_crystal(cryspy_object):
    diffrn = take_experiments(cryspy_object, cryspy.Diffrn)[0]
    intensity = numpy.array(diffrn.diffrn_refln.intensity, dtype=float)
    assert intensity.size > 0 and numpy.all(numpy.isfinite(intensity))
    assert intensity.max() > 0.


def check_powder(cryspy_object):
    pd = take_experiments(cryspy_object, cryspy.Pd)[0]
    intensity = numpy.array(pd.pd_proc.intensity_plus_net, dtype=float) + \
        numpy.array(pd.pd_proc.intensity_minus_net, dtype=float)
    assert intensity.size > 0 and numpy.all(numpy.isfinite(intensity))
    assert intensity.max() > 0.


def check_powder_2d(cryspy_object):
    pd2d = take_experiments(cryspy_object, cryspy.Pd2d)[0]
    intensity_plus = numpy.array(pd2d.pd2d_meas.gn_intensity_plus, dtype=float)
    intensity_minus = numpy.array(pd2d.pd2d_meas.gn_intensity_minus, dtype=float)
    assert intensity_plus.shape == (111, 41) and numpy.all(numpy.isfinite(intensity_plus))
    # Bragg peaks above the flat background (half of it in each polarization)
    assert intensity_plus.max() > 2. * intensity_plus.min()
    # the simulated data are the calculated ones
    calc_plus = numpy.array(pd2d.pd2d_proc.intensity_plus_net, dtype=float) + \
        0.5 * numpy.array(pd2d.pd2d_proc.intensity_bkg_calc, dtype=float)
    assert numpy.allclose(intensity_plus, calc_plus, atol=1e-4)
    assert intensity_minus.shape == intensity_plus.shape


def check_tof(cryspy_object):
    tof = take_experiments(cryspy_object, cryspy.TOF)[0]
    intensity = numpy.array(tof.tof_meas.intensity, dtype=float)
    assert intensity.size == 8001 and numpy.all(numpy.isfinite(intensity))
    assert intensity.max() > 2. * intensity.min()


SIMULATIONS = {
    "simulation_polarized_neutron_powder_diffraction_2d": check_powder_2d,
    "simulation_unpolarized_tof_powder_diffraction": check_tof,
    "simulation_fliping_ratio": check_flip_ratio,
    "simulation_single_crystal": check_single_crystal,
    "simulation_unpolarized_neutron_powder_diffraction": check_powder,
    "simulation_polarized_neutron_powder_diffraction": check_powder,
}


@pytest.mark.parametrize("refined_cell", [False, True])
@pytest.mark.parametrize("crystal_kind", list(CRYSTALS))
@pytest.mark.parametrize("simulation", list(SIMULATIONS))
def test_simulation(simulation, crystal_kind, refined_cell):
    cryspy_object = take_crystal_object(crystal_kind, refined_cell)
    getattr(cryspy, simulation)(cryspy_object)
    SIMULATIONS[simulation](cryspy_object)


@pytest.mark.parametrize("refined_cell", [False, True])
@pytest.mark.parametrize("crystal_kind", list(CRYSTALS))
def test_simulation_current_experiments(crystal_kind, refined_cell):
    cryspy_object = take_crystal_object(crystal_kind, refined_cell)
    cryspy.simulation_fliping_ratio(cryspy_object)
    diffrn = take_experiments(cryspy_object, cryspy.Diffrn)[0]
    fr_before = numpy.array(diffrn.diffrn_refln.fr, dtype=float)
    for item in diffrn.diffrn_refln.items:
        item.fr = 1.
    cryspy.simulation_current_experiments(cryspy_object)
    assert numpy.allclose(numpy.array(diffrn.diffrn_refln.fr, dtype=float), fr_before, atol=1e-5)


@pytest.mark.parametrize("crystal_kind", list(CRYSTALS))
def test_simulation_current_powder_2d_and_tof(crystal_kind):
    """The calculated 2D and TOF patterns become the measured ones."""
    cryspy_object = take_crystal_object(crystal_kind, False)
    cryspy.simulation_polarized_neutron_powder_diffraction_2d(
        cryspy_object, gamma_min=10., gamma_max=40., gamma_step=1., nu_min=-4., nu_max=4., nu_step=1.)
    cryspy.simulation_unpolarized_tof_powder_diffraction(cryspy_object, time_min=4000., time_max=8000.)
    pd2d = take_experiments(cryspy_object, cryspy.Pd2d)[0]
    tof = take_experiments(cryspy_object, cryspy.TOF)[0]
    plus_before = numpy.array(pd2d.pd2d_meas.gn_intensity_plus, dtype=float)
    intensity_before = numpy.array(tof.tof_meas.intensity, dtype=float)
    pd2d.pd2d_meas = cryspy.simulation.simulation.form_pd2d_meas(
        pd2d.pd2d_meas.gamma, pd2d.pd2d_meas.nu, numpy.ones_like(plus_before), numpy.ones_like(plus_before))
    for item in tof.tof_meas.items:
        item.intensity = 1.
    cryspy.simulation_current_experiments(cryspy_object)
    assert numpy.allclose(numpy.array(pd2d.pd2d_meas.gn_intensity_plus, dtype=float), plus_before, atol=1e-4)
    assert numpy.allclose(numpy.array(tof.tof_meas.intensity, dtype=float), intensity_before, atol=1e-4)
