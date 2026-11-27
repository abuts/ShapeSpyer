# ShapeSpyer Refactoring & Improvement Patterns

Follow these concrete patterns when improving code in ShapeSpyer while keeping
changes safe, reviewable, and compliant with repository rules.

## 1. Safe Refactoring Sequence

1. **Characterize before changing**:
   - Run existing tests covering the target module (`uv run pytest -v ...`).
   - If refactoring legacy code in `shapes/basics/`, `shapes/designs/`,
     `shapes/ioports/`, `shapes/stage/`, or `scripts/` that lacks unit tests,
     add focused characterization tests in `tests/shapes_unit_tests/` first
     (mocking external binaries and using `tmp_path`).
2. **Refactor in small, behavior-preserving steps**:
   - Separate structural cleanup (extracting helpers, typing, docstrings) from
     behavioral changes/bugfixes whenever practical.
   - Keep `git diff` localized to the requested target; do not reformat
     unrelated files.

## 2. Structural Improvement Patterns

### Decouple I/O and CLI Parsing from Domain Logic
- Legacy scripts in `scripts/` often interleave `docopt`/`argparse`, filesystem
  mutation (`os.chdir`), subprocess calls, and scientific calculations.
- Extract pure computation functions (taking arrays/dataclasses/models and
  returning explicit typed values) into the appropriate `shapes/` submodule or
  module-level helpers, leaving `main()` as a thin CLI adapter.
- Keep `shapes/` library code free of `sys.exit()` and `print()` (prefer
  raising specific exceptions and using `logging`, respecting Ruff `T20`).

### Flatten Deep Nesting & Deduplicate Variants
- Replace nested `if` pyramids with early-return guard clauses.
- Replace repeated engine/format/shape branches (`if fmt == "gro": ... elif fmt
  == "pdb": ...`) with dispatch dictionaries or small dataclasses mapping
  format keys to handlers/metadata.
- Parameterize shared loops rather than copying blocks across NAMD/GROMACS/DL_MESO
  helpers, while keeping engine-specific unit conversions and atom-ordering
  rules explicit.

### Respect `shapes/basics/options.py` Prime Dependencies
- When refactoring option parsing, serialization, or project assembly:
  - Preserve the setter validation semantics in `shapes/basics/options.py`.
  - Keep prime-before-dependent assignment order in `InputParser.parseCLI`,
    `OptionsSerDes.deserialize`, and `shapes/project/`.
  - Update `dev_docs/basics.md` if an option or prime dependency changes.

### Separate Runtime Path Resolution from Serialized Manifests
- When refactoring `shapes/project/files/` or workflow scripts:
  - Resolve `Path(...).resolve()` in memory right before invoking a subprocess
    or opening files.
  - Persist only repository-relative paths, relative working directories,
    generic executable names (e.g., `python`), or `${REPO_ROOT}` placeholders.

### Modernize Types & NumPy Usage Incrementally
- Prefer Python 3.11+ typing syntax (`list[str]`, `X | None`, `Self`,
  `collections.abc.Sequence`) in Ruff-enforced modules (`UP` rules).
- Put type-only imports inside `if TYPE_CHECKING:` blocks where appropriate
  (`TC` rules).
- Replace per-element coordinate loops with vectorized NumPy operations (`NPY`
  rules, e.g., `np.random.default_rng()` instead of legacy global `np.random`
  when introducing new randomness—never alter seeded reference outputs without
  verifying baselines).

## 3. Gradual Lint & Docstring Uplift Protocol

`pyproject.toml` uses gradual Ruff adoption:

1. **Improving an already-enforced module** (e.g., `shapes/project/**`):
   - Keep `uv run ruff check .` and `uv run pydoclint <path>` at zero errors.
   - Follow NumPy docstring sections (`Parameters`, `Returns`, `Raises`) with
     `docformatter` wrapping (`82` chars).
2. **Improving an excluded legacy file without uplifting the whole folder**:
   - Fix issues only in the lines/functions you touch, plus any clear bugs.
   - You can preview Ruff diagnostics on that single file with:
     `uv run ruff check --no-exclude <path/to/file.py>`
   - Do **not** remove the folder from `[tool.ruff.lint] exclude` unless you
     are performing a dedicated uplift for that file/subpackage.
3. **Uplifting a legacy subpackage intentionally**:
   - Follow the comment in `pyproject.toml`: move the directory/file out of
     `exclude` into `[tool.ruff.lint.per-file-ignores]` with temporary rule
     ignores, fix rules category-by-category, and remove ignores as they pass.

## 4. Verification Matrix

| Change Scope | Minimum Commands |
| :--- | :--- |
| `shapes/project/**` | `uv run pytest -v tests/shapes_unit_tests/project && uv run ruff check shapes/project && uv run pydoclint shapes/project` |
| `shapes/cgmap/**` | `uv run pytest -v tests/CG && uv run ruff check --no-exclude <edited_files>` |
| `scripts/*.py` or `pyproject.toml` `[project.scripts]` | `uv run pytest -v` (relevant tests) + `uv run <cli-name> --help` |
| Analysis scripts / `tests/analysis/**` | `uv run pytest -v tests/analysis && uv run ruff check tests/analysis` |
| Protein / `pdbfixer` paths | `uv sync --extra protein && uv run pytest -v <relevant tests>` |
| Final pre-commit / broad refactor | `uv run pytest -v && uv run ruff check .` |
