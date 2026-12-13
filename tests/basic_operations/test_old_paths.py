"""The module paths of CrysPy before 0.22 (cryspy.A_functions_base.unit_cell,
...) lead to the new modules with a DeprecationWarning (cryspy/_old_paths.py)."""
import importlib
import pickle
import sys

import pytest

import cryspy
from cryspy import _old_paths


def forget_old_module(name: str):
    """Remove an old module and its old package from the imported modules,
    so that the next import warns again."""
    package = name.split(".")[1]
    for module_name in list(sys.modules):
        if module_name == name or module_name == f"cryspy.{package:}":
            sys.modules.pop(module_name)
    if package in vars(cryspy):
        delattr(cryspy, package)


def take_old_package(name: str):
    """Import an old package anew (its warning is not the one tested)."""
    sys.modules.pop(name, None)
    with pytest.warns(DeprecationWarning):
        return importlib.import_module(name)


@pytest.mark.parametrize("old_name", sorted(_old_paths.D_OLD_MODULE))
def test_old_module_is_the_new_module(old_name):
    take_old_package(old_name.rsplit(".", 1)[0])
    sys.modules.pop(old_name, None)
    new_name = _old_paths.D_OLD_MODULE[old_name]
    with pytest.warns(DeprecationWarning, match=new_name.replace(".", r"\.")):
        module = importlib.import_module(old_name)
    assert module is importlib.import_module(new_name)
    assert module.__spec__.name == new_name


@pytest.mark.parametrize("old_name", sorted(_old_paths.D_OLD_PACKAGE))
def test_old_package_names_where_its_modules_are(old_name):
    sys.modules.pop(old_name, None)
    with pytest.warns(DeprecationWarning, match="removed in CrysPy 0.23"):
        importlib.import_module(old_name)


def test_warning_names_the_line_of_the_import():
    take_old_package("cryspy.C_item_loop_classes")
    sys.modules.pop("cryspy.C_item_loop_classes.cl_1_cell", None)
    with pytest.warns(DeprecationWarning) as record:
        from cryspy.C_item_loop_classes.cl_1_cell import Cell
    assert Cell is cryspy.Cell
    assert record[-1].filename == __file__


def test_old_package_as_attribute_of_cryspy():
    forget_old_module("cryspy.E_data_classes.cl_1_crystal")
    with pytest.warns(DeprecationWarning):
        crystal_class = cryspy.E_data_classes.cl_1_crystal.Crystal
    assert crystal_class is cryspy.Crystal


def test_objects_pickled_with_old_module_names_are_read():
    forget_old_module("cryspy.C_item_loop_classes.cl_1_cell")
    cell = cryspy.Cell(length_a=3.)
    text = pickle.dumps(cell, protocol=0).replace(
        b"cryspy.cif.categories.cell", b"cryspy.C_item_loop_classes.cl_1_cell")
    assert b"C_item_loop_classes" in text
    with pytest.warns(DeprecationWarning):
        cell_old = pickle.loads(text)  # noqa: S301 (the text is made here)
    assert isinstance(cell_old, cryspy.Cell) and cell_old.length_a == 3.


def test_unknown_old_module_is_not_found():
    with pytest.raises(ImportError):
        importlib.import_module("cryspy.A_functions_base.no_such_module")
