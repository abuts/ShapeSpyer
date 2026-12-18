# ShapeSpyer Code Review Checklist

Use this checklist when reviewing Python changes or auditing a module for
refactoring opportunities. Report findings by severity (**Critical**, **High**,
**Medium**, **Low**) with exact file paths, line ranges, impact, and a concrete
fix.

## 1. Scientific, Domain & Data Invariants (Critical / High)

- **Units & Physical Consistency**: Are length, angle, mass, density, SLD, or
  energy units explicit and consistent across module and file-format boundaries
  (e.g., nm vs Å, radians vs degrees)?
- **Atom & Topology Correspondence**: Do transformations preserve atom
  ordering, atom/residue naming, molecule counts, component fractions, and
  bond/angle/dihedral index alignment across `shapes/stage/`, `shapes/models/`,
  `shapes/cgmap/`, and `shapes/ioports/`?
  - Never assume equal SMILES or topology labels imply identical atom order,
    names, stereochemistry, coordinates, or units.
- **Options Dependency Order (`shapes/basics/options.py`)**: Does any caller
  (`InputParser.parseCLI`, `OptionsSerDes.deserialize`, `shapes/project/`) set
  dependent options *before* their prime attributes? Remember setters do not
  trigger an automatic re-validation cascade (see `dev_docs/basics.md`).
- **Numerical & Array Edge Cases**: Are empty arrays, single-atom/single-frame
  trajectories, zero-division (e.g., zero counts/volumes/areas), NaN/Inf, and
  integer-vs-float dtype assumptions handled cleanly?
- **External Package Boundaries**: When consuming `sinccity` or other external
  packages, is the boundary explicit without creating reverse runtime
  dependencies back to `shapespyer`?

## 2. Backward Compatibility & Repo Policies (High)

- **CLI & Entry Points**: Do edits to `scripts/*.py` or `scripts/bash_cli.py`
  preserve existing flags, positional arguments, defaults, exit codes, and
  `[project.scripts]` entry-point signatures in `pyproject.toml`?
- **File Formats & Output Layout**: Do changes preserve established engine file
  formats (GROMACS `.gro`/`.itp`/`.top`, NAMD `.pdb`/`.psf`/`.prm`, DL_POLY /
  DL_MESO `CONFIG`/`FIELD`/history, `.dcd`/`.xyz`) and output filenames?
- **Historical Paths**: Are unreachable or legacy algorithmic paths preserved
  unless the user explicitly approved removal? (Flag unreachable paths in a
  review as informational/medium with their apparent purpose rather than
  deleting them.)
- **Generated & Reference Material**: Are `docs/_build/`, `bench/`, and
  `tests/analysis/baseline/` untouched unless explicitly requested and verified?
- **Unrecognized User Changes**: Does the diff avoid reverting, renaming, or
  overwriting existing uncommitted work?

## 3. Security & Artifact Portability (Critical / High)

- **Local Path Leakage**: Do fixtures, manifests, logs, reference outputs,
  notebooks, or docs contain developer-specific absolute paths (`/home/`,
  `/Users/`, `C:\Users\...`, virtualenv paths, worktree names, usernames)?
- **Subprocess & Shell Safety**:
  - In `shapes/project/` (`S404`/`S603` ignored there for engine execution) and
    `scripts/`, are subprocess calls using argument lists (`shell=False`) with
    validated inputs instead of interpolated shell strings?
  - Are resolved runtime paths kept separate from serialized manifests?
- **Deserialization & File I/O**: Is `yaml.safe_load` used instead of
  `yaml.load`? Are file paths validated against traversal when loaded from
  manifests/user inputs? Are files opened with explicit `encoding="utf-8"` and
  context managers (`with open(...)`)?
- **Secrets & Network**: No hardcoded tokens, credentials, or unexpected
  network downloads outside explicit `pooch`/documented data fetching.

## 4. Architecture, Performance & Maintainability (Medium)

- **Duplication**: Look for repeated parsers, geometry math, file-writer
  boilerplate, or engine-specific `if/elif` chains that can share a helper or
  mapping table.
- **Function Size & Complexity**: Flag functions that exceed Ruff's configured
  thresholds (`max-complexity = 18`, `max-args = 12`, `max-locals = 24`,
  `max-statements = 80`, `max-branches = 18`) or mix CLI parsing, business
  logic, and file I/O in one monolithic function.
- **Error Handling**: Avoid bare `except:` or overly broad `except Exception:`
  that hides domain errors (`BLE001`), and raise contextual exceptions (`from
  err`) instead of swallowing errors or calling `sys.exit()` inside library
  code (`shapes/`).
- **Performance & Memory**: Check for Python loops over per-atom/per-frame
  coordinates where vectorized NumPy/MDTraj operations apply, repeated file
  re-parsing inside loops, or loading full trajectories into memory when
  streaming/chunking is appropriate.
- **State & Side Effects**: Flag hidden global mutable state (especially in
  `shapes/basics/globals.py` consumers), implicit current-working-directory
  mutations (`os.chdir`), or import-time side effects.

## 5. Testing, Typing, Linting & Docstrings (Medium / Low)

- **Test Coverage & Isolation**:
  - Do bugfixes and refactors have focused unit tests in
    `tests/shapes_unit_tests/`, `tests/CG/`, or `tests/analysis/`?
  - Do tests use `tmp_path` / mocks instead of mutating repository fixtures or
    invoking external MD engines?
- **Ruff Compliance**:
  - For enforced modules (`shapes/project/**`, `tests/analysis/**`, etc.), check
    for zero Ruff violations (`ANN`, `B`, `C90`, `FURB`, `N`, `NPY`, `PERF`,
    `PL*`, `PT`, `RET`, `RUF`, `S`, `SIM`, `SLF`, `TC`, `TRY`, `UP`, etc.).
  - Note project-specific ignores in `pyproject.toml`: `PTH` (either `os.path`
    or `pathlib` is allowed), `RET505`/`RET506`/`RET507`, `SIM108`, `SIM118`,
    `TRY003`, `ANN401`, `FBT001`, `G`.
- **Docstrings (`pydoclint` + `docformatter`)**:
  - Use **NumPy** docstring style (`Parameters`, `Returns`, `Raises`, `Notes`).
  - Match parameter names, types, and default values (`check-arg-defaults =
    true`), document raised exceptions (`DOC501` is enabled in Ruff), and wrap
    summaries/descriptions to 82 chars (`line-length = 99` for code).
  - Preserve existing comments and author attribution/docstrings unrelated to
    the change.
