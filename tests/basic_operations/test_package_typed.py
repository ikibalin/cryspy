"""The package declares its types (PEP 561)."""
import os

import cryspy


def test_package_declares_its_types():
    # type checkers read the annotations of an installed cryspy
    assert os.path.isfile(os.path.join(os.path.dirname(cryspy.__file__), "py.typed"))
