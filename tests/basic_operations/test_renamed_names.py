"""Misspelled names are kept for old programs and warn of the new name."""
import importlib
import sys

import numpy
import pytest

from cryspy.numerics.profiles import powder_diffraction_const_wavelength as profiles
from cryspy.refinement import by_dictionary as rhochi_by_dictionary


def test_old_profile_names_give_the_same_profile():
    ttheta = numpy.linspace(0.3, 0.4, 5)
    ttheta_hkl = numpy.array([0.35])
    args = (0.1, -0.05, 0.02, 0., 0.3, 0.01, 0., 0., 0., 0.)
    profile = profiles.calc_profile_pseudo_voigt(ttheta, ttheta_hkl, *args)[0]
    with pytest.warns(DeprecationWarning, match="calc_profile_pseudo_voigt"):
        profile_old = profiles.calc_profile_pseudo_voight(ttheta, ttheta_hkl, *args)[0]
    assert numpy.allclose(profile_old, profile)
    for name in ("calc_profile_pseudo_voight_extra_lorentz", "calc_profile_pseudo_voight_2d"):
        assert callable(getattr(profiles, name))


def test_old_punishment_name():
    with pytest.warns(DeprecationWarning, match="calc_punishment_function"):
        assert rhochi_by_dictionary.calc_punishement_function({}) == 0.


def test_old_module_of_take_items_by_class():
    for name in ("cryspy.B_parent_classes", "cryspy.B_parent_classes.preocedures"):
        sys.modules.pop(name, None)
    with pytest.warns(DeprecationWarning) as record:
        module = importlib.import_module("cryspy.B_parent_classes.preocedures")
    assert "cryspy.cif.base.datan" in str(record[-1].message)
    from cryspy.cif.base.datan import take_items_by_class
    assert module.take_items_by_class is take_items_by_class
