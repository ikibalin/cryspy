"""Every simulation procedure runs on the paramagnetic and on the magnetic
example crystal, also when parameters of the unit cell are marked as refined
(the derivatives by the unit cell were taken then, and the flipping ratio of
a paramagnetic crystal failed with KeyError 'eq_css')."""
import numpy
import pytest

import cryspy
from cryspy.refinement.by_dictionary import EXPERIMENTS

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


def check_magnetization(cryspy_object):
    magnetization = take_experiments(cryspy_object, cryspy.Magnetization)[0]
    m_parallel = numpy.array(magnetization.magnetization_meas.m_parallel, dtype=float)
    m_parallel_calc = numpy.array(magnetization.magnetization_meas.m_parallel_calc, dtype=float)
    assert m_parallel.size > 0 and numpy.all(numpy.isfinite(m_parallel_calc))
    # the simulated data are the calculated ones
    assert numpy.allclose(m_parallel, m_parallel_calc, atol=1e-5)


SIMULATIONS = {
    "simulation_polarized_neutron_powder_diffraction_2d": check_powder_2d,
    "simulation_unpolarized_tof_powder_diffraction": check_tof,
    "simulation_fliping_ratio": check_flip_ratio,
    "simulation_single_crystal": check_single_crystal,
    "simulation_unpolarized_neutron_powder_diffraction": check_powder,
    "simulation_polarized_neutron_powder_diffraction": check_powder,
    "simulation_magnetization": check_magnetization,
    "simulation_magnetization_rotation": check_magnetization,
}

# the kind of experiment (prefix of its data block, by_dictionary.EXPERIMENTS)
# that every simulation makes
PREFIX_OF_SIMULATION = {
    "simulation_polarized_neutron_powder_diffraction_2d": "pd2d_",
    "simulation_unpolarized_tof_powder_diffraction": "tof_",
    "simulation_fliping_ratio": "diffrn_",
    "simulation_single_crystal": "diffrn_",
    "simulation_unpolarized_neutron_powder_diffraction": "pd_",
    "simulation_polarized_neutron_powder_diffraction": "pd_",
    "simulation_magnetization": "magnetization_",
    "simulation_magnetization_rotation": "magnetization_",
}


def test_every_kind_of_experiment_is_simulated():
    assert {prefix for prefix, _ in EXPERIMENTS} == set(PREFIX_OF_SIMULATION.values())
    assert set(SIMULATIONS) == set(PREFIX_OF_SIMULATION)


@pytest.mark.parametrize("refined_cell", [False, True])
@pytest.mark.parametrize("crystal_kind", list(CRYSTALS))
@pytest.mark.parametrize("simulation", list(SIMULATIONS))
def test_simulation(simulation, crystal_kind, refined_cell):
    cryspy_object = take_crystal_object(crystal_kind, refined_cell)
    getattr(cryspy, simulation)(cryspy_object)
    SIMULATIONS[simulation](cryspy_object)
    type_names = [item.get_dictionary()["type_name"] for item in cryspy_object.items
                  if not isinstance(item, cryspy.Crystal)]
    assert all(name.startswith(PREFIX_OF_SIMULATION[simulation]) for name in type_names)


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


def check_paramagnetic_magnetization(cryspy_object):
    check_magnetization(cryspy_object)
    magnetization = take_experiments(cryspy_object, cryspy.Magnetization)[0]
    m_parallel = numpy.array(magnetization.magnetization_meas.m_parallel, dtype=float)
    # the field magnetizes the paramagnet along itself
    assert numpy.all(m_parallel > 0.)


def simulate_short_powder(cryspy_object):
    cryspy.simulation_polarized_neutron_powder_diffraction(
        cryspy_object, ttheta_min=10., ttheta_max=30., ttheta_step=0.5)


@pytest.mark.parametrize(("model", "exchange", "simulations"), [
    ("g_tensor", 0., ("fr", "pd", "magn")),
    ("g_tensor", -0.5, ("fr", "pd", "magn")),
    ("crystal_field", 0., ("fr", "pd", "magn")),
    # the powder of the crystal field with the exchange takes 10 s
    ("crystal_field", 0.05, ("fr", "magn")),
])
def test_simulation_of_paramagnetic_models(model, exchange, simulations):
    """Every model of the moments of the paramagnetic crystal is simulated
    by every experiment of a single crystal and a 1D powder."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model=model, exchange=exchange)
    steps = {"fr": (cryspy.simulation_fliping_ratio, check_flip_ratio),
             "pd": (simulate_short_powder, check_powder),
             "magn": (cryspy.simulation_magnetization, check_paramagnetic_magnetization)}
    for name in simulations:
        simulate, check = steps[name]
        simulate(cryspy_object)
        check(cryspy_object)
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_exchange_changes_the_magnetization():
    """An antiferromagnetic exchange lowers the magnetization of the g-tensor."""
    l_magnetization = []
    for exchange in (0., 2.):
        cryspy_object = cryspy.str_to_globaln("global_")
        cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor", exchange=exchange)
        cryspy.simulation_magnetization(cryspy_object, field_max=1., field_step=0.5)
        magnetization = take_experiments(cryspy_object, cryspy.Magnetization)[0]
        l_magnetization.append(numpy.array(magnetization.magnetization_meas.m_parallel, dtype=float))
    assert numpy.all(l_magnetization[1] < l_magnetization[0])


def test_simulation_of_paramagnetic_model_errors():
    cryspy_object = cryspy.str_to_globaln("global_")
    with pytest.raises(cryspy.CrysPyError, match="one of"):
        cryspy.simulation_paramagnetic_crystal(cryspy_object, model="ising")
    with pytest.raises(cryspy.CrysPyError, match="not of the susceptibility"):
        cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility", exchange=1.)


def test_simulation_unsupported_by_model_leaves_object_calculable():
    """The 2D powder does not take the g-tensor: its simulation fails
    without leaving its experiment in the object."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor")
    with pytest.raises(cryspy.CrysPyError, match="2D powder"):
        cryspy.simulation_polarized_neutron_powder_diffraction_2d(
            cryspy_object, gamma_min=10., gamma_max=20., gamma_step=1., nu_min=-2., nu_max=2., nu_step=1.)
    assert take_experiments(cryspy_object, cryspy.Pd2d) == []
    cryspy.simulation_fliping_ratio(cryspy_object)
    check_flip_ratio(cryspy_object)


def test_simulation_current_magnetization():
    """The calculated magnetization becomes the measured one."""
    cryspy_object = take_crystal_object("paramagnetic", False)
    cryspy.simulation_magnetization(cryspy_object, field_max=2., field_step=1.)
    magnetization = take_experiments(cryspy_object, cryspy.Magnetization)[0]
    m_before = numpy.array(magnetization.magnetization_meas.m_parallel, dtype=float)
    for item in magnetization.magnetization_meas.items:
        item.m_parallel = 1.
    cryspy.simulation_current_experiments(cryspy_object)
    assert numpy.allclose(numpy.array(magnetization.magnetization_meas.m_parallel, dtype=float), m_before, atol=1e-5)


def test_simulation_of_magnetization_rotation():
    """The field turned around [1 1 0] of the cubic Ho2Ti2O7: the directions
    lie in the plane perpendicular to the axis, the first one along the
    part of a* in it, and the Ising moments make the magnetization depend
    on the angle; the calculated values are the measured ones."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor")
    cryspy.simulation_magnetization_rotation(
        cryspy_object, temperature=2., field=0.5, axis_u=1., axis_v=1., axis_w=0., angle_step=15.)
    check_paramagnetic_magnetization(cryspy_object)
    magnetization = take_experiments(cryspy_object, cryspy.Magnetization)[0]
    loop = magnetization.magnetization_meas
    theta = numpy.radians(numpy.array(loop.field_theta, dtype=float))
    phi = numpy.radians(numpy.array(loop.field_phi, dtype=float))
    direction = numpy.stack([numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)])
    assert direction.shape == (3, 24)
    assert numpy.allclose(numpy.array(loop.field, dtype=float), 0.5)
    assert numpy.allclose(numpy.array([1., 1., 0.]) @ direction, 0., atol=1e-4)
    assert numpy.allclose(direction[:, 0], numpy.array([1., -1., 0.]) / numpy.sqrt(2.), atol=1e-4)
    m_parallel = numpy.array(loop.m_parallel, dtype=float)
    assert m_parallel.max() > 1.05 * m_parallel.min()
    # the field B and -B give the same magnetization along the field
    assert numpy.allclose(m_parallel[:12], m_parallel[12:], rtol=1e-4)
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_magnetization_rotation_errors():
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility")
    with pytest.raises(cryspy.CrysPyError, match="must not be zero"):
        cryspy.simulation_magnetization_rotation(cryspy_object, axis_u=0., axis_v=0., axis_w=0.)
    with pytest.raises(cryspy.CrysPyError, match="angle step"):
        cryspy.simulation_magnetization_rotation(cryspy_object, angle_step=0.)
    assert len(take_experiments(cryspy_object, cryspy.Magnetization)) == 0
