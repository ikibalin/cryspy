"""The old module paths are kept for old programs and warn of the new path."""
import importlib
import sys

import pytest


def test_old_module_of_take_items_by_class():
    for name in ("cryspy.B_parent_classes", "cryspy.B_parent_classes.preocedures"):
        sys.modules.pop(name, None)
    with pytest.warns(DeprecationWarning) as record:
        module = importlib.import_module("cryspy.B_parent_classes.preocedures")
    assert "cryspy.cif.base.datan" in str(record[-1].message)
    from cryspy.cif.base.datan import take_items_by_class
    assert module.take_items_by_class is take_items_by_class
