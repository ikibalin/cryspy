"""Declarations of the dictionaries of the refinement (cryspy/numerics/dictionaries.py)."""
import typing

import numpy
import pytest

from cryspy.numerics import dictionaries
from cryspy.numerics.dictionaries import Axes, DictCrystal, DictInOutPd, DictPd, check_dictionary, take_declaration

ALL_DECLARATIONS = sorted({declaration for _, declaration in
                           dictionaries.DECLARATIONS + dictionaries.DECLARATIONS_IN_OUT}
                          | {dictionaries.DictInOutPhasePd, dictionaries.DictInOutPhasePd2d,
                             dictionaries.DictInOutPhaseTof, dictionaries.DictInOutPhaseDiffrn,
                             dictionaries.DictShell}, key=lambda declaration: declaration.__name__)


def take_pd(n_point: int = 4) -> dict:
    return {
        "name": "powder", "type_name": "pd_powder",
        "ttheta": numpy.linspace(0.1, 0.5, n_point),
        "signal_exp": numpy.ones((2, n_point)),
        "excluded_points": numpy.zeros(n_point, dtype=bool),
        "resolution_parameters": numpy.zeros(5),
        "flags_resolution_parameters": numpy.zeros(5, dtype=bool),
        "phase_name": numpy.array(["fe"]),
        "phase_scale": numpy.array([1.]),
        "flags_phase_scale": numpy.array([True]),
        "flag_chi_sq_sum": True,
    }


def test_agreeing_dictionary_has_no_problems():
    assert check_dictionary(take_pd(), DictPd) == []


def test_unknown_key_is_reported():
    ddict = take_pd()
    ddict["ttheta_deg"] = numpy.zeros(4)
    assert check_dictionary(ddict, DictPd) == ["ttheta_deg: not declared in DictPd"]


def test_wrong_dtype_is_reported():
    ddict = take_pd()
    ddict["flags_phase_scale"] = numpy.array([1.])
    assert check_dictionary(ddict, DictPd) == [
        "flags_phase_scale: dtype float64 instead of kind 'b'"]


def test_complex_declaration_accepts_real_values():
    """A scattering length without absorption may come out real."""
    ddict = {"name": "fe", "type_name": "crystal_fe",
             "atom_scat_length_neutron": numpy.array([0.945, 0.5])}
    assert check_dictionary(ddict, DictCrystal) == []


def test_fixed_axis_is_checked():
    ddict = take_pd()
    ddict["resolution_parameters"] = numpy.zeros(4)
    ddict["flags_resolution_parameters"] = numpy.zeros(4, dtype=bool)
    problems = check_dictionary(ddict, DictPd)
    assert "resolution_parameters: shape (4,) instead of (5,)" in problems


def test_named_axis_has_one_length_in_a_dictionary():
    ddict = take_pd()
    ddict["excluded_points"] = numpy.zeros(5, dtype=bool)
    assert check_dictionary(ddict, DictPd) == [
        "excluded_points: n_point = 5, but 4 in another key"]


def test_flags_have_the_shape_of_their_parameter():
    ddict = take_pd()
    ddict["phase_name"] = numpy.array(["fe", "o"])
    ddict["phase_scale"] = numpy.array([1., 2.])
    problems = check_dictionary(ddict, DictPd)
    assert "flags_phase_scale: shape (1,) instead of (2,)" in problems


def test_scalar_and_none_values():
    ddict = take_pd()
    ddict["flag_chi_sq_sum"] = "yes"
    ddict["flag_asymmetry"] = None
    assert check_dictionary(ddict, DictPd) == ["flag_chi_sq_sum: str instead of bool"]


def test_caches_of_phases_are_checked_by_their_declaration():
    dict_in_out = {
        "ttheta": numpy.zeros(4),
        "phases": {"fe": {"index_hkl": numpy.zeros((3, 2), dtype=int),
                          "ttheta_hkl": numpy.zeros(3)}},
    }
    assert check_dictionary(dict_in_out, DictInOutPd) == [
        "phases[fe].ttheta_hkl: n_hkl = 3, but 2 in another key"]


@pytest.mark.parametrize("type_name, in_out, name", [
    ("crystal_fe", False, "DictCrystal"),
    ("mag_crystal_fe", False, "DictCrystal"),
    ("pd_powder", False, "DictPd"),
    ("pd2d_powder", False, "DictPd2d"),
    ("pd2d_powder", True, "DictInOutPd2d"),
    ("tof_bank1", True, "DictInOutTof"),
    ("diffrn_fr", True, "DictInOutDiffrn"),
    ("mem_parameters", False, "DictMem"),
])
def test_declaration_by_type_name(type_name, in_out, name):
    assert take_declaration(type_name, in_out).__name__ == name


def test_undeclared_block_has_no_declaration():
    assert take_declaration("linear_constraints") is None
    assert take_declaration("crystal_fe", in_out=True) is None


@pytest.mark.parametrize("declaration", ALL_DECLARATIONS, ids=lambda declaration: declaration.__name__)
def test_every_key_is_declared_with_a_docstring_and_known_types(declaration):
    """Every array names its axes; every key has a docstring in the source."""
    import inspect
    source = inspect.getsource(declaration)
    for key, hint in typing.get_type_hints(declaration, include_extras=True).items():
        if typing.get_origin(hint) is typing.Annotated:
            base, *metadata = typing.get_args(hint)
            assert any(base == array for array, _ in dictionaries.ARRAY_KINDS), key
            assert any(isinstance(item, Axes) for item in metadata), key
        lines = source.split("\n")
        l_index = [i for i, line in enumerate(lines) if line.strip().startswith(f"{key}:")]
        if l_index:  # the key may come from a base class
            assert lines[l_index[0] + 1].strip().startswith('"""'), key
