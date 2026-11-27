---
name: python-review-refactor
description: >-
  Review, refactor, and improve Python code in the ShapeSpyer repository.
  Use when the user asks for a code review, PR/diff review, refactoring,
  cleanup, performance or reliability improvement, or gradual lint/docstring
  uplift in `shapes/` or `scripts/`.
---

# ShapeSpyer Python Code Review, Refactoring, and Improvement

Use this workflow when reviewing, refactoring, or improving Python modules in
ShapeSpyer (`shapes/`, `scripts/`, and `tests/`). It keeps changes aligned with
the repository's scientific invariants, gradual lint-adoption policy, and CLI
compatibility requirements in [AGENTS.md](../../../AGENTS.md).

## Mode Selection

Determine which mode the user needs before making edits:

1. **Review-only** (user asks to review a branch, diff, PR, or module):
   Read the target files and diffs without editing source files, apply the
   checklist in [review-checklist.md](./references/review-checklist.md), and
   deliver severity-ranked findings with exact file/line references and
   concrete remediation suggestions.
2. **Refactor / Improve** (user asks to clean up, simplify, speed up, harden,
   or uplift code):
   Baseline tests first, apply targeted improvements following
   [refactoring-patterns.md](./references/refactoring-patterns.md), and verify
   all relevant checks pass after the final edit.

## Workflow

### Step 1: Scope the Target and Lint Regime

1. Inspect `git status --short` and `git diff` (if reviewing uncommitted or
   branch changes) so unrecognized user edits are preserved untouched.
2. Check whether each target file is **Ruff-enforced** or **excluded** under
   `[tool.ruff.lint]` in [pyproject.toml](../../../pyproject.toml):
   - **Enforced** (e.g., `shapes/project/**`, `shapes/__init__.py`,
     `tests/analysis/**`): edits must pass `ruff check` cleanly with full type
     annotations (`ANN`) and NumPy docstrings (`pydoclint`).
   - **Excluded legacy** (e.g., `shapes/basics/*.py`, `shapes/cgmap/**`,
     `shapes/designs/**`, `shapes/ioports/**`, `shapes/models/**`,
     `shapes/stage/**`, `scripts/**`, `tests/CG/**`,
     `tests/shapes_unit_tests/**`): keep scope focused. Do **not** turn a
     focused bugfix or refactor into a repo-wide lint rewrite. Only promote a
     subpackage from `exclude` to `[tool.ruff.lint.per-file-ignores]` when
     explicitly uplifting that subpackage.
3. Identify public boundaries touched by the change:
   - Entry points in `[project.scripts]` inside
     [pyproject.toml](../../../pyproject.toml).
   - File-format I/O (`shapes/ioports/`), topology/coordinate/unit mappings
     (`shapes/stage/`, `shapes/models/`, `shapes/cgmap/`), or options ordering
     (`shapes/basics/options.py`, `shapes/basics/input.py`).
   - External engine integrations (GROMACS, NAMD, DL_MESO, DL_POLY) and
     external packages (such as `sinccity`).

### Step 2: Run the Review Checklist

Evaluate the target code against
[review-checklist.md](./references/review-checklist.md), prioritizing in order:

1. **Correctness & Scientific Invariants**: units, atom ordering/naming,
   molecule counts, component fractions, topology/coordinate correspondence,
   options prime-before-dependent assignment order, and boundary/empty inputs.
2. **Compatibility & Scope Safety**: CLI args/exit behavior, file naming,
   existing comments/docstrings, unreachable historical paths (never delete
   without user approval), and `docs/_build/` / `bench/` / `tests/analysis/baseline/`
   protections.
3. **Architecture & Maintainability**: duplicated logic, deep nesting, oversized
   functions (`ruff` limits: complexity 18, args 12, locals 24, statements 80,
   branches 18), hidden side effects, and clean separation of pure computation
   from filesystem/subprocess orchestration.
4. **Portability & Security**: no developer-specific absolute paths persisted
   in manifests, fixtures, logs, or docs; safe subprocess invocation (no
   unsanitized shell strings) and safe file/YAML loading.
5. **Style, Typing & Docstrings**: `pyproject.toml` Ruff rules, `pydoclint`
   NumPy docstrings (`wrap-summaries = 82`, `wrap-descriptions = 82` via
   `docformatter`), and concise comments explaining *why*.

### Step 3: Plan and Apply Improvements (Refactor Mode Only)

Consult [refactoring-patterns.md](./references/refactoring-patterns.md) before
editing:

- **Baseline first**: run the targeted `pytest` tests before editing. If a
  legacy module lacks unit coverage around the behavior you are changing, write
  characterization tests first.
- **Keep behavior invariant unless fixing a verified bug**: preserve CLI flags,
  return types, topology ordering, output filenames, and units.
- **Avoid half-measures**: extract shared helpers rather than duplicating
  logic, use early returns to flatten nesting, and parameterize variants via
  mappings/tables instead of sprawling `if/elif` chains.
- **Protect serialized artifacts**: resolve absolute paths only in memory for
  execution; serialize repo-relative paths or placeholders (`${REPO_ROOT}`).

### Step 4: Verify After Final Edits

Run only the checks applicable to the modified files (report exact commands run,
results, and any unexercised external-engine or optional-dependency paths):

1. **Targeted unit tests**:
   `uv run pytest -v <relevant test paths>`
   (and `uv run pytest -v` for broader/final verification when feasible; add
   `--extra protein` when `pdbfixer` paths are touched).
2. **Linter**:
   `uv run ruff check <modified files or .>`
   (for excluded legacy files you explicitly want to inspect, pass
   `--no-exclude` temporarily without modifying `pyproject.toml` unless
   uplifting the subpackage).
3. **Docstrings & formatting** (for enforced/refactored modules):
   `uv run pydoclint <modified paths>`
   `uv run docformatter --check <modified paths>`
4. **CLI smoke check** (when `scripts/` or `[project.scripts]` changed):
   `uv run <script-name> --help`
5. **Portability scan** (when manifests, fixtures, docs, or reference outputs
   changed): verify no `/home/`, `/Users/`, drive-qualified user paths, venv
   paths, or usernames appear in committed files.
