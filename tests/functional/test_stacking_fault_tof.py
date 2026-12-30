"""Stacking faults in a time-of-flight powder pattern (loop stacking_fault of a tof block).

The crystal of PbSO4 with an invented time-of-flight experiment: the
reflections with k odd see the fault shift (0 1/2 0) of the layers (0 0 1)
and are spread along the rods, the others stay sharp.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.refinement.by_dictionary import rhochi_calc_chi_sq_by_dictionary

DIR = os.path.dirname(__file__)
F_PBSO4 = os.path.join(DIR, "PbSO4_unpol_powder_test", "main.rcif")

# an invented backscattering bank: d from about 0.9 to 2.7 angstrom, FWHM about 1 % of the time
TIME = numpy.linspace(5500., 16000., 1000)
TOF_TEXT = """data_tofpbso4
_tof_parameters_zero 0.0
_tof_parameters_dtt1 6000.0
_tof_parameters_dtt2 0.0
_tof_parameters_2theta_bank 145.0
_tof_parameters_neutrons thermal

_tof_profile_peak_shape Gauss
_tof_profile_sigma0 400.0
_tof_profile_sigma1 300.0
_tof_profile_sigma2 0.0
_tof_profile_alpha0 0.0
_tof_profile_alpha1 0.3
_tof_profile_beta0 0.04
_tof_profile_beta1 0.002

_tof_background_time_max 17000.0
_tof_background_coeff1 0.0

_range_time_min 5500.0
_range_time_max 16000.0

loop_
_phase_label
_phase_scale
_phase_igsize
pbso4 1.0 0.0

loop_
_tof_meas_time
_tof_meas_intensity
_tof_meas_intensity_sigma
""" + "\n".join(f"{time:.3f} 1.0 1.0" for time in TIME) + "\n"


def take_block(rcif, class_name: str):
    return [block for block in rcif.items if type(block).__name__ == class_name][0]


def load_pbso4_tof():
    rcif_pd = cryspy.file_to_globaln(F_PBSO4)
    rcif = cryspy.str_to_globaln(take_block(rcif_pd, "Crystal").to_cif() + "\n" + TOF_TEXT)
    rcif.fix_variables()
    return rcif, take_block(rcif, "TOF")


def calc_signal(rcif):
    dict_in_out = {}
    rhochi_calc_chi_sq_by_dictionary(rcif.get_dictionary(), dict_in_out=dict_in_out,
                                     flag_use_precalculated_data=False, flag_calc_analytical_derivatives=False)
    dict_tof = dict_in_out["tof_tofpbso4"]
    return dict_tof["signal_plus"] + dict_tof["signal_minus"], dict_tof["phases"]["pbso4"]


def test_tof_block_reads_the_stacking_faults():
    rcif, _ = load_pbso4_tof()
    s_out = cryspy.add_stacking_fault(rcif, normal="0 0 1", shift="0 1/2 0", probability=0.2)
    assert "tofpbso4, phase pbso4" in s_out and "k odd" in s_out
    rcif_2 = cryspy.str_to_globaln(rcif.to_cif())
    row = take_block(rcif_2, "TOF").stacking_fault.items[0]
    assert row.shift_y == pytest.approx(0.5) and row.probability == pytest.approx(0.2)
    assert "0.2000" in cryspy.report_stacking_fault(rcif)


def test_zero_probability_is_the_bragg_pattern():
    rcif, _ = load_pbso4_tof()
    signal_bragg = calc_signal(rcif)[0]
    cryspy.add_stacking_fault(rcif, normal="0 0 1", shift="0 1/2 0", probability=0.)
    signal_zero = calc_signal(rcif)[0]
    assert numpy.allclose(signal_zero, signal_bragg)


def test_faults_spread_k_odd_and_keep_the_integrated_intensity():
    rcif, _ = load_pbso4_tof()
    signal_bragg = calc_signal(rcif)[0]
    cryspy.add_stacking_fault(rcif, normal="0 0 1", shift="0 1/2 0", probability=0.2)
    signal_fault, dict_phase = calc_signal(rcif)
    flag_faulted = dict_phase["stacking_fault_flag_hkl"]
    index_hkl = dict_phase["index_hkl"]
    assert numpy.any(flag_faulted)
    assert numpy.all(index_hkl[1, flag_faulted] % 2 == 1)
    assert not numpy.any(index_hkl[1, ~flag_faulted] % 2 == 1)
    # the intensity moves between the points, the total is kept (the tails of
    # the rods out of the pattern are lost)
    assert signal_fault.sum() == pytest.approx(signal_bragg.sum(), rel=0.05)
    assert signal_fault.max() < signal_bragg.max() * 1.001
    assert numpy.abs(signal_fault - signal_bragg).max() > 0.05 * signal_bragg.max()
    # the cache of the phase keeps the Bragg profile
    assert dict_phase["profile_tof"].shape == (TIME.size, index_hkl.shape[1])


def test_small_probability_is_close_to_the_bragg_pattern():
    rcif, _ = load_pbso4_tof()
    signal_bragg = calc_signal(rcif)[0]
    cryspy.add_stacking_fault(rcif, normal="0 0 1", shift="0 1/2 0", probability=1e-4)
    signal_fault = calc_signal(rcif)[0]
    # sampled on a grid of half the step of the data; the intensities of the
    # rods come from the model of the layers scaled to the structure factors
    # of the phase (about 2 % as at constant wavelength)
    assert numpy.abs(signal_fault - signal_bragg).max() < 0.03 * signal_bragg.max()
