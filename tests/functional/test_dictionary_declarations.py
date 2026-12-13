"""The dictionaries made from rcif files agree with their declarations.

Every data block and every cache of an experiment (dict_in_out, after a
calculation of chi_sq) is compared with its declaration in
cryspy/numerics/dictionaries.py: a new key, a new dtype or a new axis of
an array makes this test fail until the declaration is written.
"""
import os
import warnings

import pytest

import cryspy
from cryspy.numerics.dictionaries import check_dictionary, take_declaration
from cryspy.refinement.by_dictionary import rhochi_calc_chi_sq_by_dictionary

DIR = os.path.dirname(__file__)
ROOT = os.path.dirname(os.path.dirname(DIR))

FILES = (
    "HoTi_single_test/main.rcif",  # flipping ratios, susceptibility
    "mnbi4te7_single_lambdaover2/main.rcif",  # lambda/2
    "twin_tbte3/main.rcif",  # twins
    "MEM_test/mnf2_moments/MnF2_multipole_prior.rcif",  # multipoles, magnetic domains
    "MEM_test/mempy_magnetization_density_Yb2Ti2O7_2K_1T/"
    "mempy_magnetization_density_Yb2Ti2O7_2K_1T.rcif",  # MEM parameters
    "Ho2Ti2O7_5K_1T_powder_1d_test/main.rcif",  # polarized powder
    "two_phases_simul_pd/main.rcif",  # two phases
    "sycos_sysin/LaB6.rcif",
    "magnetic_k/cs3cr2br9_crysfml.rcif",  # propagation vector
    "mcif_test/2k.rcif",  # magnetic space group
    "test_tof/model_pV.rcif",
    "tof/tof_sigma.rcif",
    "../../examples/rhochi_polarized_powder_2d_DyAl_5K_5T/"
    "rhochi_polarized_powder_2d_DyAl_5K_5T.rcif",  # 2D polarized powder
)


@pytest.mark.parametrize("file_name", FILES)
def test_dictionaries_agree_with_declarations(file_name):
    with warnings.catch_warnings():
        # the files are read for their dictionaries; their warnings are tested elsewhere
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(os.path.join(DIR, file_name))
        global_dict = obj.get_dictionary()
        dict_in_out = {}
        rhochi_calc_chi_sq_by_dictionary(global_dict, dict_in_out=dict_in_out)
    problems, n_checked = [], 0
    for in_out, ddict in ((False, global_dict), (True, dict_in_out)):
        for name, block in ddict.items():
            declaration = take_declaration(name, in_out) if isinstance(block, dict) else None
            if declaration is not None:
                n_checked += 1
                problems.extend(f"{name}: {problem}" for problem in check_dictionary(block, declaration))
    assert n_checked >= 2
    assert problems == []
