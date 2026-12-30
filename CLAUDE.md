# CLAUDE.md

Guidance for Claude Code (and human contributors) working in this repository.

## Project

CrysPy is a Python library for crystallographic analysis of neutron (and X-ray)
diffraction data: polarized/unpolarized single crystal and powder refinement
(RhoChi), TOF, magnetic space groups (mcif), and MEM reconstruction of
magnetization/spin density. Input and output are CIF-like `.rcif` files parsed
with `pycifstar`. Runtime dependencies: `numpy`, `scipy`, `pycifstar`;
visualization libraries are optional extras (`cryspy[plot]` = `matplotlib`,
`cryspy[view3d]` = `py3Dmol`, `ipywidgets`; `cryspy[pdf]` = `pypdf` for
`cryspy.search_documents`; `cryspy[all]`). Import them only through
`cryspy.numerics.optional_import.optional_module` (lazy, with a clear
message), never at module level, so `import cryspy` works without them.
Supported Python: 3.10+ (numpy >= 2.0).

## Commands

```bash
pixi run unit-tests        # tests/basic_operations/
pixi run functional-tests  # tests/functional/ (parallel, -n 2)
pixi run examples-tests    # tests/test_scripts.py, runs examples/ and checks chi_sq
pixi run test              # all of the above
```

Without pixi: `pip install -e .[dev]`, then `python -m pytest <path>`.
Run a single test with `python -m pytest tests/path/test_x.py::test_name -v`.
CI also runs `ruff check .` and `mypy` (the subpackages of `[tool.mypy]` in
`pyproject.toml`); both fail the build on an error.

## Architecture

The package is layered: a subpackage imports only the ones above it in
the table, also inside functions (`tests/basic_operations/test_layers.py`
checks it; `refinement` and `mem` are one layer, `assistant` is the last).

| Layer | Contents |
|---|---|
| `numerics` | Pure numerical functions on numpy arrays, no classes from other layers: `crystallography` (unit cell, symmetry, space groups, geometry), `scattering` (structure factors, form factors, extinction, absorption, flip ratios), `profiles` (powder profiles, intensities, indexing), `magnetism` (moments induced by the field: g-tensor, exchange, crystal field, tables; magnetization), `mem`; general helpers (`matrix_operations.py`, `strings.py`, ...) at the top. |
| `cif.base` | Generic `ItemN`, `LoopN`, `DataN`, `GlobalN` (CIF item / loop / data block / global), parameter paths. |
| `cif.categories` | Concrete CIF categories (`cell.py`, `atom_site.py`, ...). |
| `cif.functions` | Functions operating on item/loop objects (reports, views, magnetic ions, multipoles). |
| `model` | Data blocks: `Crystal`, `MagCrystal`, `Diffrn`, `Pd`, `Pd2d`, `TOF`, ... |
| `io` | Reading and writing rcif files and strings, COD, FullProf files. |
| `refinement`, `mem`, `simulation` | Procedures: refinement (RhoChi, with `stages` and `experiments`), MEM, simulation. |
| `assistant` | Tools of AI assistants; `cryspy/assistant/__init__.py` is their public interface. |

The old module paths (`cryspy.A_functions_base.unit_cell`, ...) still work
until CrysPy 0.23 with a DeprecationWarning (`cryspy/_old_paths.py`); new
code uses the new ones.

Refinement goes through the dictionary API (`refinement/by_dictionary.py`):
objects are converted to plain dicts (`crystal_*`, `pd_*`, `diffrn_*`, ...) and
the numerical core works on those dicts. New physics goes into `numerics`
first, then gets wired into the dict pipeline, then into the CIF classes.
Every key of these dicts and of the caches `dict_in_out` (the phases of an
experiment under `"phases"`) is declared in `numerics/dictionaries.py`
with its type, axes and unit; a new key gets its declaration there
(`check_dictionary`, `tests/functional/test_dictionary_declarations.py`).
Flags of refined parameters are boolean arrays of the shape of the parameter.

Public API is re-exported from `cryspy/__init__.py` and named in its `__all__`;
programs that run the AI assistant (CrysPy Editor, PyColl5) import it from
`cryspy.assistant` (`cryspy/assistant/__init__.py`), not from its modules. A new
public function gets a numpydoc docstring with every parameter
(`tests/basic_operations/test_public_api.py`).

## Code conventions

- Match the surrounding code: `import numpy` (not `np`), `na = numpy.newaxis`,
  snake_case names, `calc_<quantity>_by_<inputs>` for numerical functions.
- Vectorize with numpy. Arrays carry the component axis first
  (e.g. `index_hkl` has shape `(3, n_hkl)`, a 3x3 matrix is stored as 9
  components along axis 0); extra axes are for reflections, atoms, symmetry
  elements. Avoid Python loops over reflections or points.
- Derivatives: numerical functions take `flag_<param>: bool` arguments and
  return `(value, dder)`, where `dder` is a dict of derivatives keyed by
  parameter name (`"m_real"`, `"m_imag"` for complex inputs). Keep this
  contract when adding functions so they compose with existing ones.
- Coordinate systems must be explicit. The Cartesian system is x || a*, z || c.
  State in the docstring which system (fractional, Cartesian, reciprocal) and
  which units (Å, Å⁻¹, μB, degrees vs radians) every argument uses.
- Every new public function gets a docstring with parameters, shapes and units,
  and a reference (paper, International Tables, FullProf/Jana convention) when
  implementing a published formula.
- Procedures (functions in `L_FUNCTION`/`L_FUNCTION_ADD` that take the object
  `GlobalN` or CIF items/loops) are shown in the menus of CrysPy Editor, in
  forms of their parameters and by AI assistants from their type hints and
  docstring only (`cryspy.describe_procedure`). Write their docstring in the
  numpydoc format: a one-line summary, then `Parameters` with `name : type`
  and an indented description for every parameter except keyword-only ones
  such as `callback`. The first sentence of the description is the question
  asked from the user ("Maximal number of iterations."); give units there.
- Public methods of the classes derived from `DataN`, `LoopN`, `ItemN`
  (`Pd.define_background_points`, `PdBackgroundL.define_points`) are called
  by AI assistants the same way (`assistant/methods.py`, tools
  `list_methods`, `call_method`): give them type hints and a numpydoc
  docstring that says what they really do. A method without a docstring is
  not offered; internal steps start with `get_`, `form_`, `take_` or `_`.
- How the rows of a category depend on the other categories is said by
  its class (`ItemN`): `D_REFERENCES` (attribute -> `"category.column"`
  it names, the first one is the key of the row: `{"atom_label":
  "atom_site.label"}`), `REQUIRED_CATEGORIES` (rows needed with the same
  key: multipoles need `atom_site_scat` and `atom_local_axes`),
  `D_PROPOSALS` (a value taken from the row with the same key, or a fixed
  one) and the classmethod `propose_values` for values found by a
  calculation or the knowledge base (`"sure": False` when the user should
  confirm). From these alone an AI assistant adds any item or loop
  (`add_item`, `assistant/dependencies.py`): the possible keys,
  the missing rows of the required categories, the known values, and one
  round of questions with options for the values in doubt. Give a new
  category these definitions instead of writing a method to add it.
- Every loop declares the key of its rows, `ATTR_INDEX`, an attribute
  unique in the loop; paths (`crystal_fe.atom_site[Fe1].fract_x`) and
  `loop[key]` name a row only by it (`cif/base/parameter_paths.py`,
  no other attribute is guessed). Where no column is unique by nature
  (several rows per atom, background points), the loop is keyed by an `id`
  with `FLAG_GIVE_MISSING_IDS = True`: rows read or made without it get
  1, 2, ... A repeated key gives a `CrysPyWarning` on reading.
- A category that records the analysis (the report `_report_md` of R&R)
  and describes neither the experiment nor the model sets
  `FLAG_HIDDEN_FROM_ASSISTANT = True` (default `False`, also for unknown
  categories): the tools of AI assistants don't show, change or add it
  (`cif/base/attributes.py`, `is_hidden_from_assistant`,
  `take_visible_items`); CrysPy Editor and the file keep it. Code of
  `assistant` that walks the object takes its items through
  these functions, not `.items`.
- A procedure or a method is still written when it computes rows a user
  would have to type (dummy atoms of local axes, the allowed texture
  coefficients). It names the categories it adds in the docstring section
  `Adds` after `Returns` (`atom_rho_multipole : atom_label = atom_label`
  for a row keyed by a parameter); the categories it needs come from the
  classes of these rows, `Needs` lists only what they cannot say. The
  assistant checks the object with them (`requirements.py`, tool
  `check_requirements`, also for a category) and offers `add_item` for
  the same rows. When a function is not sure of a value (an ion of
  another element, a guessed orbital), it raises `cryspy.ArgumentsNeeded`
  with options and a proposal instead of guessing silently.
- A request to an AI assistant gets the procedures, methods and categories
  (CIF items and loops, action `add_item`) whose names and descriptions fit
  it (`methods.form_matching_methods_text`, BM25 weights: rare words count
  more than `add`, `magnetic`, `atom`). Only the description is searched,
  not the `Parameters` section, so say in the summary and the first
  paragraph what the function does, and in the docstring of an item class
  what the category describes, with the words users type ("magnetic form
  factor through multipoles" for `atom_rho_multipole`).
- Menus of CrysPy Editor (procedures and methods of an object) come from the
  first word of the names (`calc_` -> Calculate, `report_` -> Report;
  `assistant/menus.py`). A line `Menu: <name>` in the docstring
  sets the menu by hand, `Menu: -` hides the function from the menus only
  (AI assistants and scripts still see it).
- Tools of AI assistants (`assistant/tools.py`): only the general
  ones in `CORE_TOOLS` are described in the prompt of a model; the special
  ones are given with a request whose words are in their name and
  description (`find_matching_tools`). Give a new special tool a specific
  name with the words users type (`estimate_absorption`,
  `add_crystal_from_cod`); add a tool to `CORE_TOOLS` only when almost any
  analysis needs it. An argument `path` takes only paths (lower-case words
  joined by `_` and `.`: `crystal_fe.atom_site[Fe1].fract_x`), never a class
  name, so that a path stays unique: `run_assistant_tool` refuses a class
  name with the paths of its blocks (`explain_class_name`, `PATH_RULE`).
  A tool that selects blocks by class takes `class_name`; outputs label a
  class as `(class Cell)` next to its path.
- Physical data that people should read and correct (magnetic ions:
  usual valences, Lande factors, free-ion moments; usual ionic charges) live
  as Markdown tables in the knowledge base `cryspy/knowledge/*.md`, read by
  `numerics/knowledge_tables.py` and searched by AI assistants
  (`search_knowledge`, the same BM25/embedding search as the documents of
  the user). Don't hardcode such values in the code; add a row or a file.

## Software engineering practices

**Scope and changes**
- Keep each change focused on one purpose; don't mix refactoring with physics
  changes in one commit or PR.
- Read the existing implementation before writing new code; extend existing
  helpers (`matrix_operations.py`, `symmetry_elements.py`, `unit_cell.py`, ...)
  instead of duplicating them.
- Prefer the simplest correct solution. Don't add abstractions, options or
  configuration that no current caller needs.
- Don't change public function signatures or `.rcif` formats without keeping
  backward compatibility; old input files must keep loading.

**Correctness and numerics**
- Validate inputs at the boundaries (CIF parsing, public API) with clear error
  messages; trust internal calls.
- Compare floats with tolerances (`numpy.allclose`, `pytest.approx`), never
  with `==`. Choose tolerances deliberately and document why.
- Watch for degenerate cases: zero-length vectors, sin θ/λ = 0, empty
  reflection lists, special positions, complex vs real dtypes.
- When a formula has an analytical derivative, check it against a finite
  difference in a test.
- Never silence an exception or warning to make a test pass; fix the cause.

**Testing**
- Every bug fix comes with a test that fails before the fix and passes after.
- Every new feature comes with fast unit tests in `tests/basic_operations/`
  on small arrays, plus a functional test in `tests/functional/` with a
  minimal `.rcif` when it touches the refinement pipeline.
- Verify against an independent reference where possible (analytical special
  case, FullProf, Jana, published data), not only against the code's own output.
- Keep tests deterministic: fixed random seeds, no network, no dependence on
  the working directory (build paths from `os.path.dirname(__file__)`).
- Run the relevant test suite before declaring a task done; report failures
  honestly with their output.

**Performance**
- Measure before optimizing. Vectorize first; cache results that are reused
  across refinement iterations (see `dict_in_out` and
  `flag_use_precalculated_data`).
- Don't trade readability for speed without a measured benefit.

**Readability**
- Names should state the physical quantity (`sthovl`, `f_m_perp`,
  `unit_cell_parameters`), not generic `x`, `tmp`, `data2`.
- Comments explain *why* (physics, convention, non-obvious trick), not *what*.
- Keep functions short and single-purpose; split long formulas into named
  intermediate quantities.
- Delete dead code instead of commenting it out; git keeps history.
- Don't `print` inside the library. Report progress with
  `logger = logging.getLogger(__name__)` (`logger.info`, `logger.debug`),
  problems the user should fix in the input with `warnings.warn`, and
  errors with exceptions. CrysPy Editor and PyColl5 show the log in their
  own windows.

**Security and hygiene**
- Never commit secrets, credentials or personal data.
- Don't commit generated or scratch files. Use `tmp/` (git-ignored) for
  experiments, outputs and throwaway scripts.
- Don't add dependencies without a strong reason; declare any new one in
  `pyproject.toml` (the single source of truth), then update `pixi.lock`.

## Git workflow

The full contributor workflow (labels, version bumps, releases) is in
`CONTRIBUTING.md`; the essentials:

- `master` is the release branch; `develop` is the integration branch.
  Branch off `develop` and open PRs into `develop`.
- Branch names are kebab-case, optionally prefixed by the issue number
  (`66-error-during-refinement-of-anisotropic-thermal-parameters`).
- Commit messages: short imperative summary line ("Fix TOF Lorentz half-angle
  scale convention"), with details in the body when needed.
- Every PR needs at least one label (`[scope] bug`, `[scope] enhancement`,
  `[scope] documentation`, `[scope] maintenance`, `[scope] significant`);
  CI checks this.
- CI (`.github/workflows/ci.yml`) runs unit, functional and examples tests
  via pixi on every push and PR; keep them green.
- Versions come from git tags via `versioningit`; don't hardcode versions.
