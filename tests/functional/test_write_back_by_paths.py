"""Refined parameters come back from the dictionary to the object by their paths.

The write-back (take_parameters_from_dictionary) finds the place of every
refined parameter in the dictionary by its path, so no parameter of an
experiment is forgotten. The paths below were not written back before, or
their sigmas were lost: the wavelength and the offsets of the polarization
of single crystals, the offsets and the extinction of 2d powders, the sigmas
of the TOF parameters, background and profile.
"""
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.B_parent_classes.parameter_paths import (
    take_parameter_entries,
    take_parameter_records,
)

DIR_FUNCTIONAL = os.path.dirname(os.path.abspath(__file__))

L_FILE_PATH = [
    (os.path.join("HoTi_single_test", "main.rcif"), [
        "diffrn_expho2ti2o7.setup.wavelength",
        "diffrn_expho2ti2o7.setup.offset_sycos",
        "diffrn_expho2ti2o7.setup.offset_sysin"]),
    (os.path.join("Fe3O4_150K_6T_powder_2d_test", "test.rcif"), [
        "pd2d_pnd.setup.offset_ttheta",
        "pd2d_pnd.setup.offset_sycos",
        "pd2d_pnd.setup.offset_sysin",
        "pd2d_pnd.extinction.mosaicity",
        "pd2d_pnd.extinction.radius"]),
    (os.path.join("test_tof", "model_pV.rcif"), [
        "tof_tof1.tof_parameters.zero",
        "tof_tof1.tof_parameters.dtt1",
        "tof_tof1.tof_parameters.dtt2",
        "tof_tof1.tof_background.coeff1",
        "tof_tof1.tof_profile.alpha0",
        "tof_tof1.tof_profile.beta0"]),
]


@pytest.mark.parametrize("file_name, l_path", L_FILE_PATH)
def test_refined_values_and_sigmas_come_back_by_paths(file_name, l_path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_object = cryspy.load_file(os.path.join(DIR_FUNCTIONAL, file_name))
    d_record = {record.path: record for record in take_parameter_records(global_object)}
    for path in l_path:
        assert d_record[path].set_refinement(True), path
    dict_global = global_object.get_dictionary()
    d_entry = take_parameter_entries(global_object, dict_global, l_path=l_path)

    l_parameter_name, l_sigma, d_expected = [], [], {}
    for i_path, path in enumerate(l_path):
        entry = d_entry[path]
        block_name, key, index = entry.way
        array = numpy.array(dict_global[block_name][key], dtype=float)
        array[index] += 0.01 * (abs(array[index]) + 1.) * (i_path + 1)
        dict_global[block_name][key] = array
        sigma = 0.001 * (i_path + 1)
        l_parameter_name.append(entry.way)
        l_sigma.append(sigma)
        d_expected[path] = ((array[index] - entry.offset) / entry.slope,
                            sigma / abs(entry.slope))

    global_object.take_parameters_from_dictionary(
        dict_global, l_parameter_name=l_parameter_name, l_sigma=numpy.array(l_sigma))

    for path, (value, sigma) in d_expected.items():
        assert d_record[path].value == pytest.approx(value, rel=1e-9), path
        assert d_record[path].sigma == pytest.approx(sigma, rel=1e-9), path
