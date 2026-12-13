"""MEM reconstruction of the nuclear density from several experiments.

The preliminary step joined the matrices of the experiments along the wrong
axis (they are not used afterwards) and failed for the channel nucl as soon
as the experiments had different numbers of reflections.
"""
import os
import warnings

import numpy

import cryspy
from cryspy.procedure_mempy import mempy_by_dictionary
from cryspy.procedure_mempy.mempy import take_mem_dictionaries

F_NAME = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "mempy_spin_density_YTiO3", "mempy_spin_density_YTiO3.rcif")


def test_channel_nucl_with_several_experiments(monkeypatch):
    monkeypatch.setattr(mempy_by_dictionary, "save_density_to_den_file", lambda *args, **kwargs: None)
    obj = cryspy.file_to_globaln(F_NAME)
    dict_crystal, dict_mem_parameters, l_dict_diffrn = take_mem_dictionaries(obj)
    n_hkl = [dict_diffrn["index_hkl"].shape[1] for dict_diffrn in l_dict_diffrn]
    assert len(set(n_hkl)) > 1
    dict_mem_parameters = dict(dict_mem_parameters)
    dict_mem_parameters.update({"channel_nucl": True, "flag_uniform_prior_density": False})
    dict_in_out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = mempy_by_dictionary.mempy_reconstruction_by_dictionary(
            dict_crystal, dict_mem_parameters, l_dict_diffrn, dict_in_out, iteration_max=3)
    assert numpy.isfinite(res["chi_sq"])
    for dict_diffrn, n in zip(l_dict_diffrn, n_hkl):
        assert dict_in_out["dict_in_out_" + dict_diffrn["type_name"]]["mem_nucl"].shape[0] == n
    assert numpy.all(numpy.isfinite(dict_in_out["density_channel_nucl"]))
