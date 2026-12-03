"""The public API is documented (CLAUDE.md, Code conventions): every
function and class of the namespace cryspy has a docstring, and every
procedure of the menus of CrysPy Editor has the numpydoc section
Parameters with each of its parameters, which the forms of the Editor
and the AI assistants read (cryspy.describe_procedure)."""
import inspect

import pytest

import cryspy
from cryspy.procedure_assistant.procedures import take_procedures


def take_public_callables() -> list:
    l_out = []
    for name in sorted(dir(cryspy)):
        obj = getattr(cryspy, name)
        if name.startswith("_") or not (inspect.isfunction(obj) or inspect.isclass(obj)):
            continue
        if getattr(obj, "__module__", "").startswith("cryspy"):
            l_out.append((name, obj))
    return l_out


def test_public_functions_and_classes_have_docstrings():
    l_missing = [name for name, obj in take_public_callables() if not (obj.__doc__ or "").strip()]
    assert l_missing == []


@pytest.mark.parametrize("name", sorted(take_procedures()))
def test_procedure_docstring_has_its_parameters(name):
    function = take_procedures()[name]
    doc = inspect.getdoc(function) or ""
    l_line = doc.split("\n")
    assert l_line[0].strip() != "", "a one-line summary first"
    l_parameter = [parameter.name for parameter in inspect.signature(function).parameters.values()
                   if parameter.kind in (parameter.POSITIONAL_ONLY, parameter.POSITIONAL_OR_KEYWORD)]
    if l_parameter:
        assert "Parameters" in l_line
        l_missing = [p for p in l_parameter if not any(line.startswith(f"{p} :") for line in l_line)]
        assert l_missing == []
