"""Simulation procedures take the wavelength and the 2theta range."""
import numpy
import pytest

import cryspy
from cryspy.exceptions import CrysPyError


@pytest.fixture
def crystal_object():
    cryspy_object = cryspy.str_to_globaln("global_")
    cryspy.simulation_paramagnetic_crystal(cryspy_object)
    return cryspy_object


def test_unpolarized_powder_on_given_points(crystal_object):
    cryspy.simulation_unpolarized_neutron_powder_diffraction(
        crystal_object, wavelength=2.4, ttheta_min=10., ttheta_max=70., ttheta_step=0.5)
    pd = crystal_object.pd_unpd
    ttheta = numpy.array(pd.pd_meas.ttheta)
    assert ttheta.size == 121
    assert ttheta[0] == pytest.approx(10.) and ttheta[-1] == pytest.approx(70.)
    assert pd.setup.wavelength == pytest.approx(2.4)
    # Bragg peaks above the flat background
    assert numpy.array(pd.pd_meas.intensity).max() > 2. * pd.pd_background.items[0].intensity
    # the first peak 111 of the cubic cell: 2 asin(lambda sqrt(3) / (2 a))
    a = crystal_object.crystal_ho2Ti2o7.cell.length_a
    ttheta_111 = numpy.degrees(2. * numpy.arcsin(2.4 * numpy.sqrt(3.) / (2. * a)))
    assert numpy.array(pd.pd_peak_ho2ti2o7.ttheta).min() == pytest.approx(ttheta_111, abs=1e-3)


def test_polarized_powder_defaults_kept(crystal_object):
    cryspy.simulation_polarized_neutron_powder_diffraction(crystal_object)
    ttheta = numpy.array(crystal_object.pd_pnpd.pd_meas.ttheta)
    assert ttheta[0] == pytest.approx(4.) and ttheta[-1] == pytest.approx(80.)


def test_single_crystal_reflections_in_range(crystal_object):
    cryspy.simulation_single_crystal(crystal_object, wavelength=0.84, ttheta_min=20., ttheta_max=40.)
    refln = crystal_object.diffrn_sc.diffrn_refln
    index_hkl = numpy.array([refln.index_h, refln.index_k, refln.index_l], dtype=float)
    a = crystal_object.crystal_ho2Ti2o7.cell.length_a
    ttheta = numpy.degrees(2. * numpy.arcsin(0.84 * numpy.linalg.norm(index_hkl, axis=0) / (2. * a)))
    assert ttheta.size > 0 and ttheta.min() >= 20. - 1e-6 and ttheta.max() <= 40. + 1e-6
    assert crystal_object.diffrn_sc.setup.wavelength == pytest.approx(0.84)


def test_polarized_powder_2d_on_given_grid(crystal_object):
    cryspy.simulation_polarized_neutron_powder_diffraction_2d(
        crystal_object, wavelength=0.84, magnetic_field=2., gamma_min=10., gamma_max=30., gamma_step=0.5,
        nu_min=-3., nu_max=6., nu_step=1.5)
    pd2d = crystal_object.pd2d_pnpd2d
    assert numpy.allclose(pd2d.pd2d_meas.gamma, numpy.arange(10., 30.25, 0.5))
    assert numpy.allclose(pd2d.pd2d_meas.nu, numpy.arange(-3., 6.75, 1.5))
    assert pd2d.setup.wavelength == pytest.approx(0.84)
    assert pd2d.setup.field == pytest.approx(2.)
    plus = numpy.array(pd2d.pd2d_meas.gn_intensity_plus, dtype=float)
    minus = numpy.array(pd2d.pd2d_meas.gn_intensity_minus, dtype=float)
    # the field polarizes the paramagnetic Ho: up and down differ
    assert numpy.abs(plus - minus).max() > 1e-3 * plus.max()


def test_tof_powder_peak_times(crystal_object):
    """The peaks of the cubic cell are at t = 2 L sin(theta) d m_n / h, d = a / |hkl|."""
    from scipy.constants import h, m_n
    cryspy.simulation_unpolarized_tof_powder_diffraction(
        crystal_object, ttheta_bank=90., flight_path=10., time_min=2000., time_max=12000., time_step=5.)
    tof = crystal_object.tof_untof
    time = numpy.array(tof.tof_meas.time)
    assert time.size == 2001 and time[0] == pytest.approx(2000.) and time[-1] == pytest.approx(12000.)
    a = crystal_object.crystal_ho2Ti2o7.cell.length_a
    peak = tof.tof_peak_ho2ti2o7
    index_hkl = numpy.array([peak.index_h, peak.index_k, peak.index_l], dtype=float)
    d_hkl = a / numpy.linalg.norm(index_hkl, axis=0)
    # metres, Angstrom to metres, seconds to microseconds
    time_hkl = 2. * 10. * numpy.sin(numpy.radians(45.)) * d_hkl * 1e-10 * m_n / h * 1e6
    assert d_hkl.size > 0
    # dtt1 is kept with 3 decimals (1e-3 us/A): 1e-2 us for d below 10 A
    assert numpy.array(peak.time, dtype=float) == pytest.approx(time_hkl, abs=1e-2)


def test_wrong_grids_of_powder_2d_and_tof(crystal_object):
    with pytest.raises(CrysPyError):
        cryspy.simulation_polarized_neutron_powder_diffraction_2d(crystal_object, gamma_min=60., gamma_max=5.)
    with pytest.raises(CrysPyError):
        cryspy.simulation_polarized_neutron_powder_diffraction_2d(crystal_object, nu_step=0.)
    with pytest.raises(CrysPyError):
        cryspy.simulation_polarized_neutron_powder_diffraction_2d(crystal_object, gamma_step=0.01, nu_step=0.01)
    with pytest.raises(CrysPyError):
        cryspy.simulation_unpolarized_tof_powder_diffraction(crystal_object, flight_path=0.)
    with pytest.raises(CrysPyError):
        cryspy.simulation_unpolarized_tof_powder_diffraction(crystal_object, time_min=5000., time_max=4000.)


def test_wrong_ranges_and_satellites_without_k(crystal_object):
    with pytest.raises(CrysPyError):
        cryspy.simulation_single_crystal(crystal_object, ttheta_min=50., ttheta_max=40.)
    with pytest.raises(CrysPyError):
        cryspy.simulation_unpolarized_neutron_powder_diffraction(crystal_object, wavelength=-1.)
    with pytest.raises(CrysPyError):
        cryspy.simulation_single_crystal(crystal_object, satellites_only=True)
