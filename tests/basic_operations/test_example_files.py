"""Example rcif files of CrysPy are found by name, not by the folders of
the package (cryspy.find_example_file)."""
import os

import pytest

import cryspy


def test_example_file_is_found_and_read():
    f_name = cryspy.find_example_file("crystal_Ho2Ti2O7.rcif")
    assert os.path.isfile(f_name)
    assert isinstance(cryspy.load_file(f_name), cryspy.GlobalN)


def test_unknown_example_file_lists_the_files():
    with pytest.raises(FileNotFoundError, match="diffrn_sc.rcif"):
        cryspy.find_example_file("no_such_file.rcif")
