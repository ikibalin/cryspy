"""One function gives the element of a type symbol (it replaced four copies
with different edge cases in magnetic_ions, view_structure,
structure_geometry and charge_form_factor)."""
import pytest

from cryspy.numerics.strings import take_element


@pytest.mark.parametrize(("type_symbol", "element"), [
    ("Fe3+", "Fe"), ("O2-", "O"), ("Fe", "Fe"), ("D", "D"), ("H", "H"),
    ("fe", "Fe"),  # lower case
    ("157Gd", "Gd"), ("13C2-", "C"),  # isotopes
    ("Dummy", "Du"), ("H(D)", "H"), ("  Mn2+ ", "Mn"),
    ("", ""), ("3+", ""),  # no element
])
def test_take_element(type_symbol, element):
    assert take_element(type_symbol) == element


def test_old_module_names_lead_to_the_same_function():
    from cryspy.cif.functions import magnetic_ions, structure_geometry
    from cryspy.numerics.scattering import charge_form_factor
    assert magnetic_ions.take_element is take_element
    assert structure_geometry.take_element is take_element
    assert charge_form_factor.take_element is take_element
