"""Every simulation procedure runs on the paramagnetic and on the magnetic
example crystal, also when parameters of the unit cell are marked as refined
(the derivatives by the unit cell were taken then, and the flipping ratio of
a paramagnetic crystal failed with KeyError 'eq_css')."""
import numpy
import pytest
from scipy import constants, integrate

import cryspy
from cryspy.refinement.by_dictionary import EXPERIMENTS

CRYSTALS = {
    "paramagnetic": cryspy.simulation_paramagnetic_crystal,
    "magnetic": cryspy.simulation_magnetic_crystal,
    "incommensurate": lambda cryspy_object: cryspy.simulation_magnetic_crystal(
        cryspy_object, structure="incommensurate"),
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
    "simulation_magnetization_single_crystal": check_magnetization,
    "simulation_magnetization_crystal_rotation": check_magnetization,
    "simulation_magnetization_powder": check_magnetization,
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
    "simulation_magnetization_single_crystal": "magnetization_",
    "simulation_magnetization_crystal_rotation": "magnetization_",
    "simulation_magnetization_powder": "magnetization_",
}


# experiments without the magnetic satellites of a propagation vector yet
NOT_FOR_PROPAGATION_VECTOR = (
    "simulation_polarized_neutron_powder_diffraction_2d", "simulation_unpolarized_tof_powder_diffraction")


def test_every_kind_of_experiment_is_simulated():
    assert {prefix for prefix, _ in EXPERIMENTS} == set(PREFIX_OF_SIMULATION.values())
    assert set(SIMULATIONS) == set(PREFIX_OF_SIMULATION)


@pytest.mark.parametrize("refined_cell", [False, True])
@pytest.mark.parametrize("crystal_kind", list(CRYSTALS))
@pytest.mark.parametrize("simulation", list(SIMULATIONS))
def test_simulation(simulation, crystal_kind, refined_cell):
    cryspy_object = take_crystal_object(crystal_kind, refined_cell)
    if crystal_kind == "incommensurate" and simulation in NOT_FOR_PROPAGATION_VECTOR:
        with pytest.raises(cryspy.CrysPyError, match="propagation vector"):
            getattr(cryspy, simulation)(cryspy_object)
        assert len(cryspy_object.items) == 1
        return
    getattr(cryspy, simulation)(cryspy_object)
    if crystal_kind == "incommensurate" and simulation == "simulation_fliping_ratio":
        # the helix has no net moment: nothing at the integer hkl
        diffrn = take_experiments(cryspy_object, cryspy.Diffrn)[0]
        assert numpy.allclose(numpy.array(diffrn.diffrn_refln.fr_calc, dtype=float), 1.)
    else:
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


@pytest.mark.parametrize("crystal_kind", ["paramagnetic", "magnetic"])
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
             "magn": (cryspy.simulation_magnetization_single_crystal, check_paramagnetic_magnetization)}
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
        cryspy.simulation_magnetization_single_crystal(cryspy_object, field_max=1., field_step=0.5)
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
    cryspy.simulation_magnetization_single_crystal(cryspy_object, field_max=2., field_step=1.)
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
    cryspy.simulation_magnetization_crystal_rotation(
        cryspy_object, axis_u=1., axis_v=1., axis_w=0., angle_step=15., field_min=0.5, field_max=0.5,
        temperature_min=2., temperature_max=2.)
    check_paramagnetic_magnetization(cryspy_object)
    magnetization = take_experiments(cryspy_object, cryspy.Magnetization)[0]
    loop = magnetization.magnetization_meas
    theta = numpy.radians(numpy.array(loop.field_theta, dtype=float))
    phi = numpy.radians(numpy.array(loop.field_phi, dtype=float))
    direction = numpy.stack([numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)])
    assert direction.shape == (3, 24)
    assert numpy.allclose(numpy.array(loop.field, dtype=float), 0.5)
    assert numpy.allclose(numpy.array(loop.rotation_angle, dtype=float), 15. * numpy.arange(24))
    assert numpy.allclose(numpy.array([1., 1., 0.]) @ direction, 0., atol=1e-4)
    assert numpy.allclose(direction[:, 0], numpy.array([1., -1., 0.]) / numpy.sqrt(2.), atol=1e-4)
    m_parallel = numpy.array(loop.m_parallel, dtype=float)
    assert m_parallel.max() > 1.05 * m_parallel.min()
    # the field B and -B give the same magnetization along the field
    assert numpy.allclose(m_parallel[:12], m_parallel[12:], rtol=1e-4)
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_magnetization_rotation_at_fields_and_temperatures():
    """A rotation around [001] for every field and temperature, one after
    another: the curves of the plot are the rotations by the angle; the
    magnetization grows with the field and falls with the temperature."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor")
    cryspy.simulation_magnetization_crystal_rotation(
        cryspy_object, angle_step=30., field_min=0.5, field_max=1.5, field_step=1., temperature_min=2.,
        temperature_max=6., temperature_step=4.)
    loop = take_experiments(cryspy_object, cryspy.Magnetization)[0].magnetization_meas
    assert len(loop.items) == 12 * 2 * 2
    assert numpy.allclose(numpy.array(loop.field, dtype=float), numpy.tile(numpy.repeat([0.5, 1.5], 12), 2))
    assert numpy.allclose(numpy.array(loop.temperature, dtype=float), numpy.repeat([2., 6.], 24))
    assert numpy.allclose(numpy.array(loop.rotation_angle, dtype=float), numpy.tile(30. * numpy.arange(12), 4))
    abscissa, label, curve_labels = loop.take_abscissa()
    assert label == "Rotation angle (deg.)" and numpy.allclose(abscissa[:12], 30. * numpy.arange(12))
    assert list(dict.fromkeys(curve_labels)) == [
        "B = 0.5 T, T = 2 K", "B = 1.5 T, T = 2 K", "B = 0.5 T, T = 6 K", "B = 1.5 T, T = 6 K"]
    m_parallel = numpy.array(loop.m_parallel, dtype=float).reshape((2, 2, 12))
    assert numpy.all(m_parallel[:, 1] > m_parallel[:, 0]) and numpy.all(m_parallel[1] < m_parallel[0])
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_magnetization_rotation_errors():
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility")
    with pytest.raises(cryspy.CrysPyError, match="must not be zero"):
        cryspy.simulation_magnetization_crystal_rotation(cryspy_object, axis_u=0., axis_v=0., axis_w=0.)
    with pytest.raises(cryspy.CrysPyError, match="angle step"):
        cryspy.simulation_magnetization_crystal_rotation(cryspy_object, angle_step=0.)
    with pytest.raises(cryspy.CrysPyError, match="must be positive"):
        cryspy.simulation_magnetization_crystal_rotation(cryspy_object, field_min=0., field_max=1.)
    assert len(take_experiments(cryspy_object, cryspy.Magnetization)) == 0


def calc_ising_m_parallel(field: float, temperature: float, flag_powder: bool) -> float:
    """Magnetization along the field per Ho (μB) of the Ising doublet of
    model_g_tensor_Ho2Ti2O7 (g_par = 20 along the local <111>, g_perp = 0)
    without exchange: (g_par/2) c tanh(g_par μB B c / 2kT) along the field
    at the angle arccos(c) to the axis; for a powder averaged over c in
    [0, 1], for a field along [001] c = 1/sqrt(3) at every site."""
    x = 10. * constants.physical_constants["Bohr magneton"][0] * field / (constants.k * temperature)
    if flag_powder:
        return 10. * integrate.quad(lambda c: c * numpy.tanh(x * c), 0., 1.)[0]
    return 10. / numpy.sqrt(3.) * numpy.tanh(x / numpy.sqrt(3.))


def test_simulation_of_powder_magnetization_of_ising_doublet():
    """M(T) of a powder at 1 T is the analytical average of the Ising
    doublet over the orientations (in the units of the single crystal along
    [001] at 10 K), and decreases with the temperature."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor")
    cryspy.simulation_magnetization_single_crystal(
        cryspy_object, field_theta=0., field_min=1., field_max=1., temperature_min=10., temperature_max=10.)
    m_single = take_experiments(cryspy_object, cryspy.Magnetization)[0].magnetization_meas
    emu_per_g_per_mu_b = float(m_single.m_parallel[0]) / calc_ising_m_parallel(1., 10., False)
    cryspy.simulation_magnetization_powder(
        cryspy_object, field_min=1., field_max=1., temperature_min=2., temperature_max=20., temperature_step=6.)
    magnetization = [item for item in take_experiments(cryspy_object, cryspy.Magnetization)
                     if item.data_name == "magn_powder"][0]
    loop = magnetization.magnetization_meas
    assert magnetization.magnetization_powder.n_theta == 6
    temperature = numpy.array(loop.temperature, dtype=float)
    assert numpy.allclose(temperature, [2., 8., 14., 20.])
    m_parallel = numpy.array(loop.m_parallel, dtype=float)
    m_expected = emu_per_g_per_mu_b * numpy.array([calc_ising_m_parallel(1., value, True) for value in temperature])
    # 6 polar angles: 3e-6 at 2 K, the rest is the 5 digits written
    assert m_parallel == pytest.approx(m_expected, rel=1e-5)
    assert numpy.all(numpy.diff(m_parallel) < 0.)
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_powder_magnetization_map():
    """A map M(H, T): curves M(H) one after another for every temperature,
    growing with the field and falling with the temperature."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor", exchange=0.5)
    cryspy.simulation_magnetization_powder(
        cryspy_object, field_min=1., field_max=7., field_step=3., temperature_min=2., temperature_max=10.,
        temperature_step=4., n_theta=3)
    loop = take_experiments(cryspy_object, cryspy.Magnetization)[0].magnetization_meas
    assert numpy.allclose(numpy.array(loop.field, dtype=float), numpy.tile([1., 4., 7.], 3))
    assert numpy.allclose(numpy.array(loop.temperature, dtype=float), numpy.repeat([2., 6., 10.], 3))
    assert not loop.is_attribute("field_theta")
    m_parallel = numpy.array(loop.m_parallel, dtype=float).reshape((3, 3))
    assert numpy.all(numpy.diff(m_parallel, axis=1) > 0.) and numpy.all(numpy.diff(m_parallel, axis=0) < 0.)
    abscissa, label, curve_labels = loop.take_abscissa()
    assert label == "Field (T)" and curve_labels[:4] == ["T = 2 K"] * 3 + ["T = 6 K"]
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_powder_magnetization_errors():
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility")
    with pytest.raises(cryspy.CrysPyError, match="must be positive"):
        cryspy.simulation_magnetization_powder(cryspy_object, temperature_min=0.)
    with pytest.raises(cryspy.CrysPyError, match="must not be below"):
        cryspy.simulation_magnetization_powder(cryspy_object, temperature_min=10., temperature_max=5.)
    with pytest.raises(cryspy.CrysPyError, match="at least 1"):
        cryspy.simulation_magnetization_powder(cryspy_object, n_theta=0)
    assert len(take_experiments(cryspy_object, cryspy.Magnetization)) == 0


def test_magnetization_of_single_crystal_needs_directions():
    """Points without the direction of the field are of a powder only."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility")
    cryspy_object.add_items(cryspy.str_to_globaln(
        "data_magn\n_setup_temperature 5.0\nloop_\n_phase_label\n_phase_scale\n  ho2ti2o7  1.0\n"
        "loop_\n_magnetization_meas_field\n_magnetization_meas_m_parallel\n"
        "_magnetization_meas_m_parallel_sigma\n  1.0  10.0  0.1\n").items)
    with pytest.raises(cryspy.CrysPyError, match="needs the direction of the field"):
        cryspy.rhochi_no_refinement(cryspy_object)


def test_simulation_of_incommensurate_helix():
    """The single crystal of the helix gets the satellites h k l +- 0.2817
    of k = (0, 0, 0.2817) with intensity, the 1D powder its magnetic peaks:
    the powder without the moments has less intensity."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_magnetic_crystal(cryspy_object, structure="incommensurate")
    crystal = take_experiments(cryspy_object, cryspy.Crystal)[0]
    assert crystal.data_name == "helix"
    cryspy.simulation_single_crystal(cryspy_object)
    diffrn = take_experiments(cryspy_object, cryspy.Diffrn)[0]
    index_l = numpy.array(diffrn.diffrn_refln.index_l, dtype=float)
    intensity = numpy.array(diffrn.diffrn_refln.intensity, dtype=float)
    fraction_l = numpy.round(index_l - numpy.floor(index_l), 4)
    flags_satellite = numpy.isin(fraction_l, [0.2817, 0.7183])
    assert flags_satellite.sum() > 50
    assert numpy.all(numpy.isin(fraction_l, [0., 0.2817, 0.7183]))
    assert intensity[flags_satellite].max() > 0.1
    cryspy.simulation_unpolarized_neutron_powder_diffraction(cryspy_object)
    pd = take_experiments(cryspy_object, cryspy.Pd)[0]
    intensity_pd = numpy.array(pd.pd_meas.intensity, dtype=float)
    for item in crystal.atom_site_moment_fourier.items:
        item.cos, item.sin = 0., 0.
    cryspy.simulation_current_experiments(cryspy_object)
    assert numpy.array(pd.pd_meas.intensity, dtype=float).sum() < intensity_pd.sum()


def test_simulation_of_magnetic_crystal_errors():
    with pytest.raises(cryspy.CrysPyError, match="one of"):
        cryspy.simulation_magnetic_crystal(cryspy.str_to_globaln("global_"), structure="spiral")


def test_simulation_of_single_crystal_magnetization_in_given_directions():
    """Every call adds a block of its own: M(H, T) along [001] and along
    [111] of the Ising Ho2Ti2O7, the points keep the direction given; along
    [111] one of the four local axes is parallel to the field, so the
    magnetization is larger at high field."""
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="g_tensor")
    theta_111, phi_111 = numpy.degrees(numpy.arccos(1. / numpy.sqrt(3.))), 45.
    for theta, phi in ((0., 0.), (theta_111, phi_111)):
        cryspy.simulation_magnetization_single_crystal(
            cryspy_object, field_theta=theta, field_phi=phi, field_min=1., field_max=7., field_step=3.,
            temperature_min=2., temperature_max=10., temperature_step=8.)
    l_magnetization = take_experiments(cryspy_object, cryspy.Magnetization)
    assert [item.data_name for item in l_magnetization] == ["magn_single_crystal", "magn_single_crystal_2"]
    loop_001, loop_111 = (item.magnetization_meas for item in l_magnetization)
    assert numpy.allclose(numpy.array(loop_111.field_theta, dtype=float), theta_111, atol=1e-3)
    assert numpy.allclose(numpy.array(loop_111.field_phi, dtype=float), phi_111)
    assert numpy.allclose(numpy.array(loop_001.temperature, dtype=float), numpy.repeat([2., 10.], 3))
    m_001 = numpy.array(loop_001.m_parallel, dtype=float)
    m_111 = numpy.array(loop_111.m_parallel, dtype=float)
    # at 7 T, 2 K: (1 + 3 x 1/3) / 4 = 1/2 of the moment against 1/sqrt(3)
    assert m_111[2] / m_001[2] == pytest.approx(0.5 * numpy.sqrt(3.), rel=1e-2)
    result = cryspy.rhochi_no_refinement(cryspy_object)
    assert result["chi_sq"] / result["n_point"] < 1e-6


def test_simulation_of_single_crystal_magnetization_errors():
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object, model="susceptibility")
    with pytest.raises(cryspy.CrysPyError, match="from 0 to 180"):
        cryspy.simulation_magnetization_single_crystal(cryspy_object, field_theta=200.)
    with pytest.raises(cryspy.CrysPyError, match="must not be negative"):
        cryspy.simulation_magnetization_single_crystal(cryspy_object, field_min=-1.)
    assert len(take_experiments(cryspy_object, cryspy.Magnetization)) == 0
