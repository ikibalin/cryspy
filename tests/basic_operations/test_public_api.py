"""The public API: cryspy.__all__ and cryspy.assistant.__all__ name what
programs may use."""
import inspect
import warnings

import pytest

import cryspy
from cryspy import assistant


@pytest.mark.parametrize("module", [cryspy, assistant])
def test_all_names_exist(module):
    assert [name for name in module.__all__ if not hasattr(module, name)] == []
    assert len(module.__all__) == len(set(module.__all__))


def test_functions_and_classes_are_public():
    s_public = set(cryspy.__all__)
    l_object = cryspy.L_FUNCTION + cryspy.L_ITEM_CLASS + cryspy.L_LOOP_CLASS + cryspy.L_DATA_CLASS
    assert sorted({obj.__name__ for obj in l_object} - s_public) == []


def test_functions_and_classes_return_lists():
    l_function = cryspy.functions("flip ratio")
    assert len(l_function) > 0 and all(callable(function) for function in l_function)
    assert cryspy.functions() == cryspy.L_FUNCTION + cryspy.L_FUNCTION_ADD
    assert cryspy.Cell in cryspy.classes("cell")
    assert all(inspect.isclass(class_) for class_ in cryspy.classes())
    assert l_function[0].__name__ in cryspy.describe_functions("flip ratio")
    assert "|Cell " in cryspy.describe_classes("cell")


def test_functions_flag_long_is_deprecated():
    with pytest.warns(DeprecationWarning, match="describe_functions"):
        cryspy.functions("flip ratio", flag_long=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cryspy.functions("flip ratio")
