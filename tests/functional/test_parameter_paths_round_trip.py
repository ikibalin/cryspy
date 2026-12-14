"""The paths of the refined parameters and their places in the dictionary.

A refined parameter has a path in the object
(``crystal_fe.atom_site[Fe1].fract_x``) and a place in the dictionary of the
refinement (``("crystal_fe", "atom_fract_xyz", (0, 0))``) with a linear map
between their values (take_parameter_entries). The refinement changes the
dictionary and writes it back to the object (take_parameters_from_dictionary:
by these paths, and by hand for the arrays a data block reduces by symmetry,
KEYS_NOT_BY_PATHS). For every refined parameter of
the example files the tests check that the two agree: a change of the value
in the dictionary comes back to the parameter of the path, and only to the
data block of this parameter.
"""
import copy
import glob
import os
import warnings

import numpy
import pytest

import cryspy
from cryspy.cif.base.parameter_paths import (
    take_parameter_entries,
    take_parameter_records,
)

DIR_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# files that are not complete models on purpose
FILES_NOT_MODELS = {
    os.path.join("tests", "functional", "Fe3O4_150K_6T_powder_2d_test", "main.rcif"),
    os.path.join("tests", "functional", "constraints", "input.rcif"),
}

# tensors of the sites (susceptibility, exchange, g) that the write-back
# projects on the symmetry of the site: a change
# of one element comes back shared with the elements linked to it
KEYS_PROJECTED = {"atom_para_susceptibility", "atom_exchange_tensor", "atom_g_tensor"}

# the write-back keeps 5 decimals of the cell angles (degrees) and rational
# fractional coordinates with denominators up to 10^5 (Wyckoff positions):
# the step below is 0.01 or more, so 1e-3 of it is far above these roundings
RTOL = 1e-3


def take_model_files() -> list:
    l_file = sorted(glob.glob(os.path.join(DIR_ROOT, "examples", "**", "*.rcif"), recursive=True)
                    + glob.glob(os.path.join(DIR_ROOT, "tests", "**", "*.rcif"), recursive=True))
    return [os.path.relpath(file_name, DIR_ROOT) for file_name in l_file
            if os.path.relpath(file_name, DIR_ROOT) not in FILES_NOT_MODELS]


def take_numbers(d_record: dict) -> dict:
    return {path: float(record.value) for path, record in d_record.items()
            if isinstance(record.value, (int, float)) and not isinstance(record.value, bool)}


@pytest.mark.parametrize("file_name", take_model_files())
def test_dictionary_values_come_back_to_their_paths(file_name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        global_object = cryspy.load_file(os.path.join(DIR_ROOT, file_name))
        if not isinstance(global_object, cryspy.GlobalN):
            pytest.skip("not a data container")
        dict_global = global_object.get_dictionary()
        d_entry = take_parameter_entries(global_object, dict_global)
        # the values as the write-back keeps them (symmetry of the sites)
        global_object.take_parameters_from_dictionary(copy.deepcopy(dict_global))

    l_way = [entry.way for entry in d_entry.values()]
    assert len(set(l_way)) == len(l_way), "two paths share a place in the dictionary"

    # blocks CrysPy does not know (generic DataN) are not refined
    l_generic = [block.get_name() for block in global_object.items
                 if type(block) is cryspy.DataN]
    d_record = {record.path: record for record in take_parameter_records(global_object)}
    d_base = take_numbers(d_record)
    l_problem = []
    for path, entry in d_entry.items():
        block_name, key, index = entry.way
        if block_name in l_generic:
            continue
        dict_changed = copy.deepcopy(dict_global)
        array = numpy.array(dict_changed[block_name][key], dtype=float)
        step = 0.01 * (abs(array[index]) + 1.)
        array[index] += step
        dict_changed[block_name][key] = array
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            global_object.take_parameters_from_dictionary(dict_changed)
        d_after = take_numbers(d_record)
        d_change = {name: d_after[name] - d_base[name] for name in d_base
                    if not numpy.isclose(d_after[name], d_base[name], rtol=1e-9, atol=1e-12)}
        expected = step / entry.slope
        change = d_change.get(path, 0.)
        if path.split(".")[-1].startswith("fract_"):
            # a coordinate comes back into the cell
            change = expected + ((change - expected + 0.5) % 1. - 0.5)
        if key in KEYS_PROJECTED:
            flag_good = change * expected > 0.
        else:
            flag_good = abs(change - expected) <= RTOL * abs(expected)
        l_other_block = [name for name in d_change
                         if name.split(".")[0] != path.split(".")[0]]
        if not flag_good or l_other_block:
            l_problem.append(f"{path:} ({key:}{list(index):}): changed by {change:.6g} "
                             f"instead of {expected:.6g}, other blocks {l_other_block:}")
        for name in d_change:
            d_record[name].set_value(d_base[name])
    assert l_problem == []
