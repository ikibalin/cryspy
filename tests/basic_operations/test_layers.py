"""The layers of the package import only the layers below them (CLAUDE.md,
Architecture): A_functions_base does not know the CIF classes, the CIF
classes do not know the procedures, and so on. Imports inside functions
are checked too: a lazy import hides a cycle but keeps the dependency."""
import ast
import functools
import os

import cryspy

DIR_PACKAGE = os.path.dirname(cryspy.__file__)

# rank of every subpackage; a module imports only lower ranks or its own
# subpackage. "cryspy" is the package namespace (__init__, __main__).
D_RANK = {
    "exceptions": 0,
    "A_functions_base": 1,
    "B_parent_classes": 2,
    "C_item_loop_classes": 3,
    "D_functions_item_loop": 4,
    "E_data_classes": 5,
    "F_functions_data": 6,
    "H_functions_global": 7,
    "procedure_rhochi": 8,
    "procedure_mempy": 8,
    "procedure_simulation": 9,
    "procedure_assistant": 10,
    "assistant": 11,  # cryspy/assistant.py, the public interface of the assistant
    "cryspy": 12,
}

# (importing module, imported layer): known exceptions with the reason; to
# be removed when the package is restructured (roadmap, module layout).
KNOWN_EXCEPTIONS = {
    # paths of the refined parameters; parameters.py belongs below rhochi
    ("cryspy/procedure_rhochi/rhochi.py", "procedure_assistant"):
        "parameter paths of the inversed Hessian",
    # the list of procedures is the package namespace itself
    ("cryspy/procedure_assistant/procedures.py", "cryspy"):
        "cryspy.L_FUNCTION, cryspy.L_FUNCTION_ADD",
}


def take_layer(module_name: str) -> str:
    l_part = module_name.split(".")
    if len(l_part) == 1 or l_part[1] in ("__init__", "__main__"):
        return "cryspy"
    return l_part[1]


def take_imported_modules(tree: ast.AST):
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module is not None:
            yield node.lineno, node.module
        elif isinstance(node, ast.Import):
            for alias in node.names:
                yield node.lineno, alias.name


@functools.lru_cache(maxsize=1)
def take_layer_imports() -> tuple:
    """(file, line, own layer, imported layer) of every import of another
    layer of cryspy."""
    l_import = []
    dir_root = os.path.dirname(DIR_PACKAGE)
    for dir_name, _, l_file in os.walk(DIR_PACKAGE):
        for file_name in sorted(l_file):
            if not file_name.endswith(".py"):
                continue
            f_name = os.path.join(dir_name, file_name)
            path = os.path.relpath(f_name, dir_root).replace(os.sep, "/")
            own_layer = take_layer(path[:-3].replace("/", "."))
            with open(f_name, encoding="utf-8") as fid:
                tree = ast.parse(fid.read())
            for line, module_name in take_imported_modules(tree):
                if module_name.split(".")[0] != "cryspy":
                    continue
                layer = take_layer(module_name)
                if layer != own_layer:
                    l_import.append((path, line, own_layer, layer))
    return tuple(l_import)


def test_every_layer_has_a_rank():
    l_dir = [name for name in os.listdir(DIR_PACKAGE)
             if os.path.isfile(os.path.join(DIR_PACKAGE, name, "__init__.py"))]
    l_layer = l_dir + ["exceptions"]
    assert sorted(set(l_layer) - set(D_RANK)) == []


def test_layers_import_only_lower_layers():
    l_wrong = []
    for path, line, own_layer, layer in take_layer_imports():
        if (path, layer) in KNOWN_EXCEPTIONS:
            continue
        if D_RANK[layer] >= D_RANK[own_layer]:
            l_wrong.append(f"{path}:{line}: {own_layer} imports {layer}")
    assert l_wrong == []


def test_known_exceptions_are_still_needed():
    s_found = {(path, layer) for path, _, _, layer in take_layer_imports()}
    assert sorted(set(KNOWN_EXCEPTIONS) - s_found) == []
