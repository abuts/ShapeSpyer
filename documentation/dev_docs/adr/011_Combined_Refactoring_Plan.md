# Combined Improved Refactoring Plan & Issue Ticket Backlog (`ShapeSpyer`)

> **Read-only audit performed on branch `10_refactoring` at `HEAD = 617bb4f8` (date `2026-12-18`, after reverting commit `247caf4a`).** No source files were modified, and none of the reverted changes from `247caf4a` were reused.  
> **Live verification executed:** `uv run --no-sync pytest -q`, `uv run --no-sync ruff check . --statistics`, `uv run --no-sync pydoclint shapes/project`, plus AST, import-graph, portability, and source inspections against [010_Gemini4_Hydrogen_Refactoring_plan.md](010_Gemini4_Hydrogen_Refactoring_plan.md).

---

## Part 1 — Live Baseline & Improvements Over the Hydrogen Plan

### 1.1 Live Verification on `HEAD` (`617bb4f8`)

| Check | Command | Live Result |
| :--- | :--- | :--- |
| **Unit tests** | `uv run --no-sync pytest -q` | **5 failed**, 1,012 passed, 1 skipped (all 5 failures in [test_namd_prepare_protein.py](../../../tests/shapes_unit_tests/test_namd_prepare_protein.py) due to unguarded optional `openmm`/`pdbfixer`) |
| **Ruff (enforced scope)** | `uv run --no-sync ruff check . --statistics` | **81 errors** (all in `documentation/user_doc/conf*.py` because [pyproject.toml](../../../pyproject.toml#L218) still excludes `"docs/**"`) |
| **Docstring lint** | `uv run --no-sync pydoclint shapes/project` | **6 errors** (`DOC105` in [analysis.py](../../../shapes/project/analysis.py#L761); `DOC502` in [manager.py](../../../shapes/project/files/manager.py#L332) and [species.py](../../../shapes/project/species.py#L61-L125)) |
| **AST & Graph Scans** | Custom read-only AST scripts | **3 bidirectional package cycles** (`shapes.basics` ↔ `{designs, ioports, stage}`), **13 `sys.exit()`** calls in `shapes/`, **4 `shell=True`** calls, **4 bare `except:`**, **27 mutable defaults** (`13` `list` + `14` `Vec3()`) |

### 1.2 Corrections to Hydrogen's Plan (`010`)

1. **Misdiagnosed `dens_range` swap:** [options.py](../../../shapes/basics/options.py#L1029-L1035) deliberately returns `[rmax, 0.0, dbin]` for 1- and 2-value `-r` flags (`-r rmax` and `-r rmax,dbin`). Naively swapping `rgrid[0]`/`rgrid[1]` in [utils.py](../../../shapes/basics/utils.py#L2248-L2249) would **break** 1- and 2-value CLI invocations. The real fix is an explicit `DensityGrid(rmin, rmax, dbin)` contract (`REF-016`).
2. **Partially misdiagnosed `infer_element` in NAMD SLD:** [mendeleyev.py](../../../shapes/basics/mendeleyev.py#L224) currently puts only 1-letter keys (`D, H, C, N, O, P, S`) in `Chemistry.ecsl`, so `CA` is *not* misidentified as `Ca` today. However, **two real bugs exist**: (a) **live today**, ion atoms `NA` and `CL` fall back to `'N'` (Nitrogen) and `'C'` (Carbon), silently corrupting ion NSLD; (b) **latent landmine**, adding 2-letter elements to `Chemistry.ecsl` immediately breaks `CA`/`CD`/`CE`/`HG1`/`OS` unless residue/ion context is checked first (`REF-029`).
3. **Undercounted mutable defaults:** Hydrogen found 13 list/dict defaults; AST inspection finds **27** because `Vec3` subclasses `list` and appears as a mutable default 14 times (`REF-025`).

### 1.3 Major Gaps Added to the Combined Plan

- **Broken local quality gates:** `ruff check .` (81 errors), `pydoclint shapes/project` (6 errors), and `pytest` without `--extra protein` (5 failures).
- **Core architecture cycle:** `shapes.basics` ↔ `{shapes.designs, shapes.ioports, shapes.stage}` caused solely by [shapes/basics/utils.py](../../../shapes/basics/utils.py) hosting workflow orchestrators inside the foundation layer (`REF-007`).
- **Stale CI target & 9 untested CLI scripts:** Repo runs [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L158-L191) (Hydrogen only audited stale [.gitlab-ci.yml](../../../.gitlab-ci.yml)), and `ci.yml` misses **9 of 42** `[project.scripts]` entries (`REF-004`).
- **Tracked developer-specific path leaks (`AGENTS.md` violation):** Real `/home/<user>` and Windows absolute `file://` paths in tracked source, docs, and notebooks (`REF-005`).
- **Additional verified bugs:** `scripts/ana_sans.py` (`atom.residue is None` crash, unvalidated `--qgrid`, duplicated `.itp` mass parser, unsanitized settings JSON), `generate_densities` `TIP3` off-by-one COG divisor and `msys`+`mset` filename double-concatenation, `radialDensities` 2-letter element truncation & OOB count `1`, `CoarseGrainer.__init__` silent `*_cgmap.json` disk writes, and `dlm_production_run.py:1108` missing `f` prefix.
- **Measured Ruff debt per excluded directory** (via `ruff check --config lint.exclude=[]`):
  `tests/CG` (21) → `shapes/models` (172) → `shapes/cgmap` (268) → `tests/shapes_unit_tests` (385) → `shapes/designs` (1,243) → `shapes/stage` (1,809) → `shapes/ioports` (2,261) → `shapes/basics` (3,302) → `scripts` (11,172).

---

## Part 2 — Combined Improved Phased Refactoring Plan

Each phase is independently mergeable, preserves external simulation engine formats (GROMACS, NAMD, DL_MESO, DL_POLY) and CLI contracts, and has an explicit verification gate.

### Phase 0 — Green Baseline, Test Guardrails, CI & Artifact Portability
**Goal:** Restore 100% green `pytest`, `ruff`, and `pydoclint`, remove tracked path leaks, and fix broken baseline/test harnesses before touching core algorithms.
- **Tickets:** `REF-001` – `REF-006`
- **Exit gate:** `uv run ruff check .`, `uv run pydoclint shapes/project`, and `uv run pytest -v` (both with and without `--extra protein`) all exit `0`; all 42 `[project.scripts]` pass `--help`.

### Phase 1 — Architectural Decoupling & Security / Concurrency Hardening (`shapes/project/` + `shapes/basics/`)
**Goal:** Break the core package dependency cycle and eliminate arbitrary import/deserialization, path traversal, shell injection, host path leakage in logs, and concurrency/lifecycle races.
- **Tickets:** `REF-007` – `REF-013`
- **Exit gate:** `uv run pytest -v tests/shapes_unit_tests/project`, `uv run ruff check shapes/project tests/analysis`, `uv run pydoclint shapes/project`, and new import-graph DAG test pass.

### Phase 2 — Critical Scientific, Math, Geometry & Domain Bug Fixes (`shapes/stage/`, `shapes/cgmap/`, `shapes/basics/utils.py`)
**Goal:** Fix all verified silent physics, geometry, chirality, COM, density, and CG mapping bugs without altering established file formats.
- **Tickets:** `REF-014` – `REF-018`
- **Exit gate:** Expanded math/stage/CG characterization tests pass; `bench/` acceptance suite shows no unintended baseline drift (any bugfix-induced numerical change documented and approved before updating references).

### Phase 3 — I/O Parsers & Topology Unification (`shapes/ioports/`, `shapes/models/`)
**Goal:** Fix guaranteed runtime crashes across DCD, HISTORY, ITP/PSF, FIELD, PDB, and XYZ parsers, and consolidate duplicate ITP/PSF parsing onto one implementation.
- **Tickets:** `REF-019` – `REF-023`
- **Exit gate:** Characterization tests for every `shapes/ioports/` and `shapes/models/` module pass.

### Phase 4 — Options, Designs & Core Library Hygiene (`shapes/basics/`, `shapes/designs/`)
**Goal:** Fix options/CLI/design/SMILES crashes and make `shapes/` safe for programmatic/Jupyter embedding (no `sys.exit`, no import-time RNG/NumPy side effects, no mutable defaults).
- **Tickets:** `REF-024` – `REF-027`
- **Exit gate:** `tests/shapes_unit_tests/basics`, `designs`, `test_protoresidue`, `test_box_cell`, `test_cell`, `test_inp_pars_to_options` pass; AST checks confirm 0 `sys.exit` in `shapes/` and 0 mutable defaults.

### Phase 5 — `scripts/` Consolidation, Broken Entry Points & Resource Unification
**Goal:** Eliminate ~4,000+ lines of copy-pasted I/O across `dlm_*.py` and `ana_solvent.py`/`ana_solution.py`, fix broken CLI entry points, replace `shell=True`, and unify NAMD resource discovery.
- **Tickets:** `REF-028` – `REF-034`
- **Exit gate:** All 42 CLI `--help` checks succeed with zero stray `.log` files in CWD; `tests/analysis/` and NAMD/CG/DL_MESO unit tests pass; `verify_baselines.py` passes.

### Phase 6 — Performance, Monolith Decomposition, Test Expansion, Lint Uplift & Historical Paths
**Goal:** Vectorize inner loops, stream multi-GB files, decompose `350–742`-line monoliths, close zero-coverage test blind spots, gradually burn down Ruff/docstring exclusions, and decide on preserved unreachable historical paths.
- **Tickets:** `REF-035` – `REF-038`
- **Exit gate:** Full `uv run pytest -v`, `uv run ruff check .`, `uv run pydoclint`, and `bench/` acceptance suite pass cleanly.

---

## Part 3 — Complete Issue Ticket Backlog with Suggested Solutions

---

### Phase 0 Tickets

#### `REF-001` — Fix Broken `uv run ruff check .` (`docs/**` vs `documentation/**`) & `pyproject.toml` Hygiene
- **Severity:** High | **Phase:** 0 | **Source:** New (live verification)
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L9), [pyproject.toml](../../../pyproject.toml#L57-L60), [pyproject.toml](../../../pyproject.toml#L208), [pyproject.toml](../../../pyproject.toml#L218), [pyproject.toml](../../../pyproject.toml#L248), [pyproject.toml](../../../pyproject.toml#L284-L287)
- **Problem & Impact:** After docs moved to `documentation/`, `pyproject.toml` still excludes `"docs/**"` (`L218`, `L284`), causing `uv run ruff check .` to fail locally with **81 errors** in `documentation/user_doc/conf*.py`. Also `"DOC501"` (`L208`) is immediately shadowed by `"DOC"` in `ignore` (`L248`), `[project.urls]` still points to GitLab (`L58-59`), and line 9 misspells `"Michael Seatom"`.
- **Suggested Solution:**
  1. Replace `"docs/**"` with `"documentation/**"` in `[tool.ruff.lint].exclude` and `per-file-ignores` (or clean `documentation/user_doc/conf.py` and keep only legacy `conf-markdown.py`/`conf-org.py` excluded).
  2. Remove dead `"DOC501"` from `select` (since `pydoclint` owns `DOC` checks).
  3. Confirm with maintainer and update `[project.urls]` to GitHub and fix `"Michael Seaton"`.
- **Verification:** `uv run ruff check .` exits `0` on a full checkout.

#### `REF-002` — Fix 6 `pydoclint` Violations in `shapes/project/`
- **Severity:** High | **Phase:** 0 | **Source:** New (live verification)
- **Affected Files:** [analysis.py](../../../shapes/project/analysis.py#L761), [manager.py](../../../shapes/project/files/manager.py#L332), [species.py](../../../shapes/project/species.py#L61-L125)
- **Problem & Impact:** `uv run pydoclint shapes/project` fails with 1 `DOC105` (`SansCurve.plot` string-quoted `"Axes | None"` vs docstring `Axes | None, default=None`) and 5 `DOC502` errors where methods document `ValueError` raised by helper calls.
- **Suggested Solution:**
  1. Add `from __future__ import annotations` (with `if TYPE_CHECKING: from matplotlib.axes import Axes`) in `shapes/project/analysis.py` so `ax: Axes | None = None` matches the docstring.
  2. For `DOC502` in `manager.py:332` and `species.py:61,85,101,125`, either move delegated-error notes to `Notes` or explicitly annotate `# noqa: DOC502` with a short comment (or raise/re-raise explicitly if appropriate), then add `uv run pydoclint shapes/project` to CI.
- **Verification:** `uv run pydoclint shapes/project` exits `0`.

#### `REF-003` — Fix 5 `pytest` Failures Without `--extra protein` & Path Validation Order in `namd_prepare_protein.py`
- **Severity:** High | **Phase:** 0 | **Source:** New (live verification)
- **Affected Files:** [namd_prepare_protein.py](../../../scripts/namd_prepare_protein.py#L125-L155), [test_namd_prepare_protein.py](../../../tests/shapes_unit_tests/test_namd_prepare_protein.py#L72-L245)
- **Problem & Impact:** `uv run pytest` fails 5 tests whenever the optional `protein` extra is not installed. Moreover, `prepare_protein()` imports `pdbfixer` (`L134`) *before* rejecting `input_path == output_path` or missing files.
- **Suggested Solution:**
  1. Move all `Path` validation (`input_path == output_path`, `output_path.exists()`, `not input_path.is_file()`) above `from pdbfixer import PDBFixer`, and catch `ImportError` with a clear message instructing `uv sync --extra protein`.
  2. Guard the 4 `openmm`/`pdbfixer`-dependent tests in `test_namd_prepare_protein.py` with `pytest.importorskip("openmm")` and `pytest.importorskip("pdbfixer")`, keeping `test_prepare_protein_rejects_input_overwrite` active even without the extra.
- **Verification:** `uv run pytest -q` passes with `0` failures both with `uv sync` and with `uv sync --extra protein`.

#### `REF-004` — Dynamically Cover All 42 CLI Entry Points in GitHub Actions & Retire Stale `.gitlab-ci.yml`
- **Severity:** Medium | **Phase:** 0 | **Source:** Hydrogen `010` + New (corrected CI file)
- **Affected Files:** [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L151-L203), [.gitlab-ci.yml](../../../.gitlab-ci.yml)
- **Problem & Impact:** `ci.yml` hardcodes 33 scripts, missing **9** declared entry points (`ana-lipid-tails`, `ana-sans`, `ana-trajectory`, `gmx-ana-gyration-pieces`, `gmx-ana-maxclust-for`, `gmx-posres-gro`, `namd-dspc-monolayer-groupdens`, `namd-prepare-protein`, `namd-setup-from-apl`). `.gitlab-ci.yml` is stale and out of sync.
- **Suggested Solution:**
  1. Replace the hardcoded `CLI_TOOLS` array in `ci.yml` with a short `uv run python -c` snippet using `tomllib` to iterate over every key in `pyproject.toml` `[project.scripts]`.
  2. Add `uv run pydoclint shapes/project` to the `pytest` job after `REF-002`.
  3. Confirm whether `.gitlab-ci.yml` is still used by any mirror; if not, remove it in a separate commit.
- **Verification:** Run the `tomllib` heartbeat loop locally against all 42 entry points; all exit `0`.

#### `REF-005` — Eliminate Developer-Specific Absolute Path Leaks & Fix Broken Portability Test
- **Severity:** High (`AGENTS.md` release-blocking policy) | **Phase:** 0 | **Source:** Hydrogen `010` + New
- **Affected Files:** [verify_baselines.py](../../../tests/analysis/test_scripts/verify_baselines.py#L36-L40), [dlm_atoms2beads.py](../../../scripts/dlm_atoms2beads.py#L86), [010_Gemini4_Hydrogen_Refactoring_plan.md](010_Gemini4_Hydrogen_Refactoring_plan.md), [example-dopc-etoh-gmx.rst](../../user_doc/example-dopc-etoh-gmx.rst#L168), [example-lips-ves-gmx.rst](../../user_doc/example-lips-ves-gmx.rst#L454), `examples/**/*.{ipynb,html,xvg,agr,mdp}`
- **Problem & Impact:**
  1. `verify_baselines.py:39` compares 2-char slice `value[1:3]` against 3-char string `":\\\\"`, so Windows drive-path detection silently always passes, and `verify_baselines.py` is not collected by `pytest`.
  2. Tracked source, docs, and tutorial notebooks contain real developer home directories (`/home/<user>` and 48 Windows `file://` absolute links in `010_Gemini4_Hydrogen_Refactoring_plan.md`).
- **Suggested Solution:**
  1. Fix `_assert_portable` in `verify_baselines.py` with a regex detecting `/home/`, `/Users/`, `[A-Za-z]:[/\\]`, and `file:///[A-Za-z]:/` (allowing explicit fictional placeholders like `/home/user`), and expose a `pytest`-collected wrapper test.
  2. Remove the commented `/home/<user>/...` line in `scripts/dlm_atoms2beads.py:86`.
  3. Convert Windows absolute `file://` links in `010_Gemini4_Hydrogen_Refactoring_plan.md` to repo-relative links, and replace real developer home paths in RST docs and tutorial notebooks with generic placeholders (`/home/user` or `${SHAPESPYER_ROOT}`).
  4. Leave historical `audit/` reports untouched per `AGENTS.md`.
- **Verification:** `pytest` portability check passes with 0 unapproved hits across tracked non-audit files.

#### `REF-006` — Fix Broken Unit Test Assertions & Unclosed File Handle in Existing Test Suite
- **Severity:** Medium | **Phase:** 0 | **Source:** Hydrogen `010`
- **Affected Files:** [test_martini_converter.py](../../../tests/CG/tests/test_martini_converter.py#L167-L185), [test_namd_solvate_output.py](../../../tests/shapes_unit_tests/test_namd_solvate_output.py#L56)
- **Problem & Impact:** `test_update_from_itp_missing_bead` deletes `itp_topology.beads[3]` and loops checking `if bead["name"] == "OS3":`, which never matches (the test passes vacuously even if missing-bead handling breaks). `test_namd_solvate_output.py:56` leaks an unclosed file handle.
- **Suggested Solution:** Assert the deleted bead name is actually present in `converter.beads` (`missing = next(b for b in converter.beads if b["name"] == deleted_name); assert missing["type"] == ""`), and wrap `open(...)` in `test_namd_solvate_output.py` in a `with` block.
- **Verification:** `uv run pytest -v tests/CG/tests/test_martini_converter.py tests/shapes_unit_tests/test_namd_solvate_output.py`.

---

### Phase 1 Tickets (Architecture, Security & Concurrency)

#### `REF-007` — Break the `shapes.basics` ↔ `{designs, ioports, stage}` Circular Package Dependency
- **Severity:** High (core architectural defect) | **Phase:** 1 | **Source:** New (import-graph scan)
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py), [01_shapespyer_architecture_diagrams.md](../add/01_shapespyer_architecture_diagrams.md), [01_extending_shapes_basics_module.md](../smg/01_extending_shapes_basics_module.md)
- **Problem & Impact:** Three bidirectional package cycles exist (`basics <-> stage`, `basics <-> ioports`, `basics <-> designs`), all originating exclusively from the 2,521-line `shapes/basics/utils.py` hosting high-level workflow orchestrators (`Generator`, `ReaderHandler`, `WriterHandler`, `StructurePlacer`) inside the foundation layer.
- **Suggested Solution:**
  1. Extract `LogConfiguration` into `shapes/basics/logging_config.py` (stdlib-only, zero upward imports).
  2. Extract `ReaderHandler`, `WriterHandler`, `StructurePlacer`, and `Generator` into a new top-level orchestration subpackage `shapes/workflow/` (`io_handlers.py`, `placer.py`, `generator.py`) depending unidirectionally on `basics`, `stage`, `ioports`, and `designs`.
  3. Keep thin backward-compatible re-export shims (or lazy `__getattr__`) in `shapes/basics/utils.py` so external scripts/notebooks keep working while internal modules import from `shapes.workflow` and `shapes.basics.logging_config`.
  4. Update architecture documentation and add an AST import-DAG unit test enforcing zero cycles across `shapes/` (excluding the deprecated shim).
- **Verification:** Import-DAG test + `uv run pytest -v` + `bench/` acceptance suite.

#### `REF-008` — Harden `shapes/project/` Deserialization (`_import_class`) & Path Containment
- **Severity:** Critical (arbitrary import & path traversal) | **Phase:** 1 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [item.py](../../../shapes/project/base/item.py#L100-L134), [item.py](../../../shapes/project/base/item.py#L334-L346), [records.py](../../../shapes/project/files/records.py#L91-L134), [manager.py](../../../shapes/project/files/manager.py#L663-L687), [library.py](../../../shapes/project/files/library.py#L244-L255)
- **Problem & Impact:**
  1. `BaseItem._import_class` runs unrestricted `__import__(module_name, ...)` on YAML input (allowing arbitrary module code execution and non-`type` callables like `os.system` or `builtins.eval`).
  2. `_deserialize_attr_value` does not enforce `.resolve().is_relative_to(root.resolve())` for `Path` (accepting absolute paths and `../` traversal) and lacks `isinstance(attr_data, list)` validation for `(list, tuple, set)`.
  3. `BaseItem.name` accepts `/`, `\`, `..`, which flows into directory creation, `fork_assets`, and `shutil.rmtree` (`library.py:554`).
  4. `prune_against_manifest` / `read_manifest` join untrusted `manifest.yaml` entries onto `destination_dir` and call `unlink()`/`rmdir()` without containment checks.
  5. `Index.ensure_asset_cached` passes remote `path["fname"]` directly to `pooch.retrieve` without rejecting path separators or `..`.
- **Suggested Solution:**
  1. Replace dynamic `__import__` with an explicit allowlist: `ALLOWED_BUILTINS = {"int", "float", "str", "bool", "list", "tuple", "set", "dict"}`, `pathlib.Path`, `shapes.basics.defaults` Enums (`Fill`, `Origin`), and a `BaseItem.__init_subclass__` registry under `shapes.project.*`. Assert `isinstance(obj, type)` before returning.
  2. Enforce `(root / deser_value).resolve().is_relative_to(root.resolve())` (rejecting absolute paths when `root` is set) and validate `isinstance(attr_data, list)` before sequence reconstruction.
  3. Validate `BaseItem.name` and `path["fname"]` (single safe path component: no `/`, `\`, `..`, null bytes, or empty string).
  4. Validate every `manifest.yaml` entry in `read_manifest` / `scan_against_manifest` / `prune_against_manifest` is relative and resolves inside `destination_dir.resolve()`.
- **Verification:** Add negative security tests in `tests/shapes_unit_tests/project/` for malicious `ser_data.yaml`, `manifest.yaml`, `BaseItem.name`, and remote `fname`; run `uv run pytest -v tests/shapes_unit_tests/project`.

#### `REF-009` — Sanitize Host Absolute Paths in `Job.run_program` Logs & Make `Gromacs.grompp` `-maxwarn` Configurable
- **Severity:** High (`AGENTS.md` portability) | **Phase:** 1 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [staging.py](../../../shapes/project/files/staging.py#L224-L267), [staging.py](../../../shapes/project/files/staging.py#L605-L615)
- **Problem & Impact:** `Job.run_program` writes `f"$ {shlex.join(args)}\n"` with resolved developer paths directly into persisted asset `.log` files (`L239`). `Gromacs.grompp` hardcodes `"-maxwarn", "4"` (`L612`), silently masking topology/force-field warnings.
- **Suggested Solution:**
  1. Keep resolved paths in `args` for `subprocess.Popen`, but add a `_sanitize_command_for_log(args, scratch, cwd)` helper that writes relative paths / `<SCRATCH>` / `<HOME>` placeholders and executable basenames into `self._log`.
  2. Add `maxwarn: int = 4` (or tighten after auditing actual GROMACS stage warnings) as an explicit keyword argument on `Gromacs.grompp`, logging a warning whenever `maxwarn > 0`.
- **Verification:** Unit tests in `tests/shapes_unit_tests/project/test_staging.py` asserting host home/root prefixes never appear in saved `job.log` and `maxwarn` is forwarded accurately.

#### `REF-010` — Fix `Job` Concurrency Races, Pipe Leak, `atexit` Leak, UTF-8 Truncation & `SystemExit` Handling
- **Severity:** High | **Phase:** 1 | **Source:** Hydrogen `010`
- **Affected Files:** [staging.py](../../../shapes/project/files/staging.py#L180-L185), [staging.py](../../../shapes/project/files/staging.py#L238-L265), [staging.py](../../../shapes/project/files/staging.py#L292-L321), [staging.py](../../../shapes/project/files/staging.py#L381-L417)
- **Problem & Impact:**
  1. `Job.cancel` checks `self.locked()` outside `self._lock`; if the background thread finishes right after, `cancel()` marks a succeeded job `"Cancelled"` and deletes its scratch outputs.
  2. `call_in_child` allocates `receiver, sender = context.Pipe()` *before* checking `self._stopping`, leaking both FDs when already stopping.
  3. `atexit.register(self.cancel)` retains strong references to completed background `Job`s if callers never poll `locked()`.
  4. `run_program` never flushes `decoder.decode(b"", final=True)` after EOF, dropping trailing partial UTF-8 bytes.
  5. `_child_main` / `_work_in_thread` catch `Exception` rather than `BaseException` (missing `SystemExit`).
- **Suggested Solution:**
  1. Guard state transitions (`_stopping`, `_ended`, `_process`) atomically under `self._lock`, and avoid deleting/overwriting outputs if the worker already finished cleanly before `_stopping` was set.
  2. Check `self._stopping` before creating `Pipe`, or close both ends in `except`/`finally`.
  3. Register a `weakref.ref(self)` callback (or unregister in `_work_in_thread`'s `finally:`) so finished jobs are garbage-collected.
  4. Call `decoder.decode(b"", final=True)` after the stdout read loop exits.
  5. Catch `BaseException` (re-raising `KeyboardInterrupt` where appropriate) in `_child_main` and `_work_in_thread` so `SystemExit` is reported back cleanly.
- **Verification:** Concurrency/lifecycle unit tests in `tests/shapes_unit_tests/project/test_staging.py`.

#### `REF-011` — Fix `AppFileManager.delete_dir` Unresolved Path Guard
- **Severity:** High (data-loss hazard) | **Phase:** 1 | **Source:** Hydrogen `010`
- **Affected Files:** [manager.py](../../../shapes/project/files/manager.py#L778-L816)
- **Problem & Impact:** `delete_dir` compares resolved `_projects_roots` / `assets_paths` against `directory` via `path.is_relative_to(directory)` without calling `directory = directory.resolve()`, allowing relative or symlinked paths to bypass the in-use guard and delete active session directories.
- **Suggested Solution:** Resolve `directory = directory.resolve()` at the top of `delete_dir` (and in `_assets_holding_under` / `_forget_dir` defensively).
- **Verification:** Unit test passing a relative/unnormalized path to `delete_dir` for an in-use project/asset directory and asserting `ValueError` is raised without deleting files.

#### `REF-012` — Fix `Composition` Observer Leaks, `Layers`/`Lamellae` Name Collisions & `SampleModel`/`Structure`/`Equilibration` Pre-Validation
- **Severity:** Medium–High | **Phase:** 1 | **Source:** Hydrogen `010`
- **Affected Files:** [composition.py](../../../shapes/project/composition.py#L72-L225), [layers.py](../../../shapes/project/layers.py#L402), [layers.py](../../../shapes/project/layers.py#L521), [sample_model.py](../../../shapes/project/sample_model.py#L111-L239), [sample_model.py](../../../shapes/project/sample_model.py#L368-L372), [structure.py](../../../shapes/project/structure.py#L81-L89), [analysis.py](../../../shapes/project/analysis.py#L357-L360)
- **Problem & Impact:**
  1. `Composition.detach()` is never called when a `Layer`/`Lamella` is removed from `Layers`/`Lamellae`, leaking observer subscriptions.
  2. `Layers.add` / `Lamellae.add` name new items `f"lr_{len(self)}"`, colliding after deleting an earlier layer.
  3. `SampleModel.assemble` and `Structure.assemble` instantiate `Job(...)` (creating scratch dirs/logs) *before* `recipe()` validates inputs; `Equilibration.run` appends `Stage` objects before executing.
  4. `SampleModel` assumes every `Buffer.components` entry is a `Salt`.
- **Suggested Solution:**
  1. Call `item.composition.detach()` (making `detach()` idempotent) on removal from `Layers`/`Lamellae` (or subscribe via weak methods).
  2. Add a `_next_layer_name()` helper generating the smallest unused `lr_<k>` name.
  3. Validate inputs / build recipes *before* creating `Job` scratch directories (or clean up the `Job` on validation error), validate `Equilibration` stage inputs before mutating `self.stages`, and check `isinstance(comp, Salt)` in `SampleModel`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/project` with new regression tests for layer delete+add, observer count, failed `recipe()` leaving no scratch dir, and non-`Salt` buffer components.

#### `REF-013` — Defer Network-Triggering `ForceField.load` in `Equilibration.__init__` & Fix 1-Row `SansCurve.data`
- **Severity:** Medium | **Phase:** 1 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [analysis.py](../../../shapes/project/analysis.py#L114), [analysis.py](../../../shapes/project/analysis.py#L673-L678)
- **Problem & Impact:** `Equilibration.__init__` eagerly runs `ForceField.load("CHARMM36")`, triggering `Library` sync/network calls during offline construction. `SansCurve.data` calls `np.loadtxt(dat, delimiter=",", unpack=True)` without `ndmin=2`, returning 0-D scalars for single-row `.dat` curves.
- **Suggested Solution:** Store `self._force_field = force_field` and resolve `"CHARMM36"` lazily in the `force_field` property / `run()`; load `SansCurve.data` with `arr = np.loadtxt(dat, delimiter=",", ndmin=2); q, intensity = arr[:, 0], arr[:, 1]`.
- **Verification:** Unit tests mocking `Library` offline and loading a 1-row `.dat` curve.

---

### Phase 2 Tickets (Critical Math, Geometry, Chemistry & Domain Bugs)

#### `REF-014` — Fix `Vec3` Cross Product, Chirality-Preserving Alignment & `AtomSet` Incremental COM
- **Severity:** Critical (silent physics/geometry corruption) | **Phase:** 2 | **Source:** Hydrogen `010`
- **Affected Files:** [protovector.py](../../../shapes/stage/protovector.py#L324-L420), [protoatomset.py](../../../shapes/stage/protoatomset.py#L299-L352)
- **Problem & Impact:**
  1. `Vec3.vecProd` (`L330`) computes `x1*y2 - y1*x1` instead of `x1*y2 - y1*x2`.
  2. `Vec3.cosAngleFrom` (`L344`) lacks zero-norm validation and `[-1.0, 1.0]` clamping, causing `acos` domain errors on floating-point `1.0 + 1e-16`.
  3. `Vec3.getMatrixAligningTo` (`L393-420`) divides by zero on zero-norm inputs and produces a `det = -1` inversion matrix for antiparallel vectors (flipping molecular chirality!).
  4. `AtomSet.addItem` / `popItem` (`L302-351`) mutate `self.mass` *before* weighting `self.rvec` by `self.mass`, alias `atom.getRvec()` on first insert, and divide by zero when popping the last atom.
- **Suggested Solution:**
  1. Fix `vecProd` Z-component to `x1*y2 - y1*x2`.
  2. Guard zero norms (`raise ValueError`) in `unit`, `cosAngleFrom`, `arr3alignedTo`, `getMatrixAligningTo`; clamp `cosAngleFrom` to `[-1.0, 1.0]`.
  3. For parallel vectors (`1 - c < 2*TINY`), return `np.eye(3)`. For antiparallel vectors (`1 + c < 2*TINY`), pick a deterministic orthogonal axis `u` (e.g., cross with `[1,0,0]` or `[0,1,0]`) and return the proper 180° Rodrigues rotation `2 * np.outer(u, u) - np.eye(3)` (`det = +1`).
  4. In `AtomSet.addItem` / `popItem`, capture `old_mass = self.mass` before updating, copy `Vec3(*atom.getRvec())` for the first atom, and reset `rvec = rcog = None` (or `Vec3()`) when `nitems == 0` or `mass == 0`.
- **Verification:** Unit tests checking right-hand cross-product identities, `det(R) == +1` and `R @ f == t` for parallel/antiparallel/arbitrary vectors, `angleFrom` on identical vectors, and `AtomSet.addItem`/`popItem` vs exact full-set COM/COG recomputation.

#### `REF-015` — Fix `Molecule.alignBoneToOX` Coordinate Writeback, Chirality Reflection & `setSmilesTopology` Bugs
- **Severity:** Critical | **Phase:** 2 | **Source:** Hydrogen `010`
- **Affected Files:** [protomolecule.py](../../../shapes/stage/protomolecule.py#L708-L784), [protomolecule.py](../../../shapes/stage/protomolecule.py#L2469-L2489), [protomolecule.py](../../../shapes/stage/protomolecule.py#L2975-L2990)
- **Problem & Impact:**
  1. `alignBoneToOX` (`L743-758`) computes rotated `vec2` in its first loop but **never writes it back** via `self.items[i].setRvec(list(vec2))`, leaving the molecule completely unaligned when `is_flatxz=False` and rotating unaligned coordinates when `is_flatxz=True`.
  2. Its `is_flatxz=True` branch uses `[[1,0,0],[0,cmax,smax],[0,smax,-cmax]]` (`det = -1`, reflection!) and divides by zero when `norm(vmax) == 0` (collinear molecules).
  3. `setSmilesTopology` increments `banums[baindx]` (always the last entry) instead of `banums[batoms.index(abname)]`, and fails on 2-letter elements (`Cl1`, `Br1`) where uppercase regex `([A-Z]+)\d` does not match lowercase second letters.
- **Suggested Solution:**
  1. Call `self.items[i].setRvec(list(vec2))` inside the first loop of `alignBoneToOX`.
  2. When `is_flatxz=True` and `norm(vmax) > TINY`, use proper X-axis rotation `[[1, 0, 0], [0, cos_a, -sin_a], [0, sin_a, cos_a]]` (`det = +1`) computed with `atan2(vmax[1], vmax[2])` from the already-aligned coordinates.
  3. Fix `banums[batoms.index(abname)] += 1` and update element regex to `r"([A-Z][a-z]?)\d"`.
- **Verification:** Unit tests verifying `alignBoneToOX` aligns the bone along `+X` with `det = +1` (preserving chirality for both `is_flatxz=False` and `True`), handles linear molecules without `ZeroDivisionError`, and handles `Cl`/`Br` SMILES topologies.

#### `REF-016` — Fix `Generator.generate_densities`, `ShapeOptions.dens_range`, `MolecularSystem.radialDensities` & `refreshScaled`
- **Severity:** Critical (silent scientific corruption) | **Phase:** 2 | **Source:** Hydrogen `010` + Corrected & Expanded
- **Affected Files:** [utils.py](../../../shapes/basics/utils.py#L2042-L2274), [options.py](../../../shapes/basics/options.py#L1028-L1036), [protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L615-L645), [protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1382), [protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1547-L1563), [protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1748)
- **Problem & Impact:**
  1. `utils.py:2207`: loops `molsys.items[:-1]` (when last residue is `"TIP3"`) then divides `rcog_pbc` by `len(molsys.items)` (off-by-one).
  2. `utils.py:2245, 2258`: mutates `self.opts.density.names` in place (`remove("msys")`/`remove("mset")`); when both `"msys"` and `"mset"` are requested, `inpName` accumulates *both* suffixes (`..._msys_Rc..._mset_...`).
  3. `utils.py:2259-2269`: `mset` loop passes `clist=self.opts.molecule.resnames` (whole system) instead of `[molset.name]`, computing full-system densities `N` times!
  4. `utils.py:2273`: `self.writer_handler.dfout.replace(".gro", "_PBCmols.gro")` discards the returned string.
  5. `options.py:1029-1035` + `utils.py:2248-2249`: `dens_range` uses `[rmax, 0.0, dbin]` for 1–2 inputs, making 3-value order (`[rmax, rmin, dbin]` vs `[rmin, rmax, dbin]`) confusing and undocumented.
  6. `protomolecularsystem.py:1551, 1559`: `radialDensities` computes `ibin = int(norm(axyz[ia]) / dbin)` ignoring `rmin`, extracts elements with `aname[0]` (corrupting `Na`, `Cl`, `Ca`, `Br`), initializes new histogram counts to `1` even when `ibin` is out of bounds (`L1558`), and crashes with `KeyError` when elements are absent from `elems_csl` (`L1382, L1748`).
- **Suggested Solution:**
  1. Introduce a `DensityGrid(rmin: float, rmax: float, dbin: float)` helper/property preserving 1-value (`-r rmax`) and 2-value (`-r rmax,dbin`) compatibility while explicitly normalizing `rmin < rmax` for 3-value input.
  2. In `generate_densities`: copy `density_names = list(self.opts.density.names)` and keep immutable `base_inp_name`; pass `clist=[molset.name]` in the `mset` loop; divide `rcog_pbc` by `len(molsys.items[:-1])` (guarded `> 0`); assign `self.writer_handler.dfout = ...replace(...)`.
  3. In `radialDensities`: compute `ibin = int((norm(axyz[ia]) - rmin) / dbin)`, resolve elements via `Chemistry.getElement(aname) or aname[0]`, initialize new `halst` entry count to `0` and increment only when `0 <= ibin < nbins`, and guard missing `elems_csl` keys with a clear warning/skip instead of `KeyError`.
  4. Fix `refreshScaled` box scaling so coordinates scale against the actual box vector components cleanly.
- **Verification:** Add unit tests covering 1/2/3-value `dens_range`, `msys`+`mset` isolation & filenames, `rmin > 0` radial binning, 2-letter elements, OOB atoms, and `TIP3` COG divisor; check `bench/` compatibility.

#### `REF-017` — Fix `Generator.order_species` Wrong Indexing Bug
- **Severity:** Critical | **Phase:** 2 | **Source:** Hydrogen `010`
- **Affected Files:** [utils.py](../../../shapes/basics/utils.py#L971-L999)
- **Problem & Impact:** `order_species` sets `l = i` (the CLI `resnames` index) and appends `nonprotein_mols_in[l]` when `is_name_new` is `False`, picking the wrong species whenever CLI order differs from input file order or raising `IndexError` when `len(resnames) > len(nonprotein_mols_in)`.
- **Suggested Solution:** Always append `nonprotein_mols_in[j]` (the matched input `MoleculeSet`), and build a clean `{name: molset}` lookup map to order species deterministically by `self.opts.molecule.resnames` (respecting the `slen = 4` PDB truncation rule).
- **Verification:** Unit tests with permuted `resnames` order (e.g., input `[B, A]`, CLI `["A", "B"]`) and PDB 4-char truncation.

#### `REF-018` — Fix `CoarseGrainer` Bead Weight/Mass Corruption, Typos, `sys.exit` & Side Effects
- **Severity:** Critical (corrupts CG bead COM & masses) | **Phase:** 2 | **Source:** Hydrogen `010` + Expanded
- **Affected Files:** [coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L82-L171), [coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L294-L306), [coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L602-L706), [martini_converter.py](../../../shapes/cgmap/martini_converter.py#L100-L115), [molecule_mapper.py](../../../shapes/cgmap/molecule_mapper.py)
- **Problem & Impact:**
  1. `_coarse_grain_molecule` (`L602-685`) sets `is_mass_itp = bead_mass > 1.0`, skips applying `bead_weights` when `is_mass_itp` is `True`, and then overwrites `bead_mass = bead_mol.getMass()` (unweighted atom sum!), corrupting both shared-atom bead COMs and `.itp` bead masses.
  2. `CoarseGrainer.__init__` calls `sys.exit()` (`L84, L105, L123`) and silently writes `<fname>_cgmap.json` beside input `.map` files (`L101, L117`).
  3. `water_pars["dmax"] *= 10.0` mutates the caller's dict in place (`L169, L299`).
  4. `MartiniMapConverter.from_file` (`L107`) calls `cls(MartiniMapConverter().parse_map_str(...))`, raising `TypeError` because `parse_map_str` returns `None` and `__init__` takes 0 args.
  5. Typo attributes (`isElemCSL`, `isMassElem`) and `MoleculeMapper.get_bead_names` ordering inconsistencies.
- **Suggested Solution:**
  1. Always apply `bead_weights` when computing `bead_mol`'s COM (using atomic masses × `weight`), and preserve `.itp` `bead["mass"]` when explicitly provided (`> 0` / `is_mass_itp`) instead of overwriting it with `bead_mol.getMass()`.
  2. Replace `sys.exit()` with `ValueError` (catch in `scripts/convert_aa2cg.py`), add opt-in `save_map_json: bool = False`, copy `water_pars = dict(water_pars)`, and replace bare `raise Exception` (`L702`) with `ValueError`.
  3. Fix `MartiniMapConverter.from_file` to instantiate `converter = cls()`, call `converter.parse_map_str(...)`, and return `converter`.
  4. Fix attribute typos and ensure `get_bead_names` preserves definition order.
- **Verification:** `uv run pytest -v tests/CG/` + new tests for shared-atom weighted beads with `.itp` masses, `MartiniMapConverter.from_file`, `water_pars` immutability, and invalid-extension `ValueError`.

---

### Phase 3 Tickets (I/O Ports & Topology Unification)

#### `REF-019` — Fix `DCDFile` (`iodcd.py`) Crash, Header Size & Cell Angle Order/Cosines
- **Severity:** High (guaranteed crash) | **Phase:** 3 | **Source:** Hydrogen `010`
- **Affected Files:** [iodcd.py](../../../shapes/ioports/iodcd.py#L128-L139), [iodcd.py](../../../shapes/ioports/iodcd.py#L304-L435)
- **Problem & Impact:** `logger` is undefined (`NameError` on instantiation because `__init__` calls `read_trajectory()`). `_calculate_header_size()` hardcodes `32` bytes instead of the real variable-length title header size. `_read_cell_parameters` unpacks `[a, alpha, b, beta, gamma, c]` instead of NAMD/CHARMM's `[a, cos(gamma), b, cos(beta), cos(alpha), c]` and lacks cosine-to-degree conversion.
- **Suggested Solution:**
  1. Define `logger = LogConfiguration().logger` (or `logging.getLogger(__name__)`).
  2. Record `self._header_size = self.input_file.tell()` directly after `_read_header()` (and parse `ntitle` dynamically rather than assuming 1 title line).
  3. Unpack `[a, gamma_raw, b, beta_raw, alpha_raw, c]` and convert values in `[-1.0, 1.0]` via `np.degrees(np.arccos(np.clip(val, -1.0, 1.0)))` (matching NAMD/CHARMM DCD spec, keeping direct degree values when `|val| > 1.0`).
- **Verification:** Unit tests reading synthetic minimal little-endian & big-endian DCD files (including triclinic cells) in `tmp_path`.

#### `REF-020` — Fix `HISTORYFile` (`iohistory.py`) & `Trajectory` (`iotraj.py`) Crashes and Full-File RAM Read
- **Severity:** High (guaranteed crashes & OOM on large trajectories) | **Phase:** 3 | **Source:** Hydrogen `010`
- **Affected Files:** [iohistory.py](../../../shapes/ioports/iohistory.py#L301-L355), [iohistory.py](../../../shapes/ioports/iohistory.py#L510-L535), [iotraj.py](../../../shapes/ioports/iotraj.py#L155-L205), [iotraj.py](../../../shapes/ioports/iotraj.py#L382-L390), [iotraj.py](../../../shapes/ioports/iotraj.py#L584-L596), [iotraj.py](../../../shapes/ioports/iotraj.py#L1755-L1775), [iotraj.py](../../../shapes/ioports/iotraj.py#L2340-L2440)
- **Problem & Impact:**
  1. `iohistory.py` reads the entire multi-GB file (`check_file.read()`) with bare `except:` to detect binary vs text, then checks raw `self._is_binary` (`None`) instead of `self.is_binary`, treating binary DL_MESO `HISTORY` files as text; `L523` assigns `cell_params.x = zdim` instead of `cell_params.c = zdim`.
  2. `iotraj.py`: `Trajectory.from_file(fpath, mode)` passes `mode` into `DCDTrajectory.__init__(fpath, fpath_ref, mode)` crashing `_read_ref_config`; `len()` is called on `int` properties (`L584-596`); `DLMHISTORYTrajectory.write` / `DLPHISTORYTrajectory.write` compute `% 3 - 1 == -1` instead of `// 3 - 1`, omit `last_step`, reference `self._fiopath` (typo for `self._fpath`), call `np.zeros(n, 3)` instead of `np.zeros((n, 3))`, and omit `\n` (`L2397`).
- **Suggested Solution:**
  1. Replace full-file text check in both `iohistory.py` and `iotraj.py` with a 4 KB binary/ASCII header probe (`f.read(4096)` checking `b"\x00"` / `UnicodeDecodeError`, catching explicit `(OSError, UnicodeDecodeError)` instead of bare `except:`).
  2. Use `self.is_binary` consistently in `iohistory.py`, fix `cell_params.c = zdim`, and clip `arccos` arguments.
  3. Fix `Trajectory.from_file` to pass `mode=mode` as keyword argument, remove bogus `len()` on `int` properties, and fix all 6 write-path typos in `DLMHISTORYTrajectory`/`DLPHISTORYTrajectory` (`// 3 - 1`, `last_step`, `self._fpath`, `np.zeros((n, 3))`, trailing `\n`, non-`None` `self._name`).
- **Verification:** Round-trip unit tests for `DLMHISTORYTrajectory`, `DLPHISTORYTrajectory`, `HISTORYFile`, and `Trajectory.from_file(..., mode="r")` on synthetic fixtures.

#### `REF-021` — Fix `iotop.py` & Consolidate `shapes/models/topology.py` Onto `iotop.py`
- **Severity:** Critical/High (broken setters + corrupted PSF angles & dropped residues) | **Phase:** 3 | **Source:** Hydrogen `010`
- **Affected Files:** [iotop.py](../../../shapes/ioports/iotop.py#L497-L530), [iotop.py](../../../shapes/ioports/iotop.py#L1825-L1850), [topology.py](../../../shapes/models/topology.py#L268-L335)
- **Problem & Impact:**
  1. `iotop.py:512-515`: `@staticmethod def is_valid_atom(self, topAtom=None, topAtoms=None)` always raises `TypeError` when called via `self.is_valid_atom(vprop, props)` from `Topology.atoms.setter`.
  2. `ITPTopology._write_atoms` / `PSFTopology._write_atoms` crash when `TopAtom.residue` is `None`, and `PSFTopology._write_atoms` (`L1836-1837`) overwrites valid `molecule` names with `"MAIN"`.
  3. `shapes/models/topology.py` duplicates ITP/PSF parsing and has two severe bugs in `parse_psf_file`: `L272-277` drops all residues after the first, and `L318-322` computes `ip = it*3` then indexes `parts[it]`, `parts[it+1]`, `parts[it+2]`, corrupting every multi-angle PSF line.
- **Suggested Solution:**
  1. Remove `self` from `@staticmethod is_valid_atom(topAtom, topAtoms)`, handle `atom.residue is None` safely in `_write_atoms`, and only default `molecule` to `"MAIN"` when empty/None.
  2. Fix multi-residue & `parts[ip:ip+3]` PSF angle parsing, and delegate `shapes/models/topology.py` (`parse_itp_file`, `parse_psf_file`) to `shapes/ioports/iotop.py` while keeping `models.topology`'s return schema and function signatures as thin compatibility wrappers.
- **Verification:** Unit tests for `Topology.atoms` setter, `PSFTopology` read/write round-trip, multi-residue & multi-angle PSF parsing, and existing `tests/shapes_unit_tests/` & `tests/CG/` topology tests.

#### `REF-022` — Fix `iofield.py` Missing `numpy` Import & `startmol` `UnboundLocalError`
- **Severity:** High (guaranteed `NameError`/`UnboundLocalError`) | **Phase:** 3 | **Source:** Hydrogen `010`
- **Affected Files:** [iofield.py](../../../shapes/ioports/iofield.py#L1-L30), [iofield.py](../../../shapes/ioports/iofield.py#L157-L342)
- **Problem & Impact:** `iofield.py:335` calls `np.array(...)` without importing `numpy as np` (`NameError`), and leaves `startmol` unbound if a FIELD file lacks a `molecules`/`close` section.
- **Suggested Solution:** Add `import numpy as np` at module top and initialize `startmol = None` (handling missing `molecules`/`close` blocks explicitly with a clear `ValueError` or empty molecule list).
- **Verification:** Unit tests parsing valid and minimal DL_MESO/DL_POLY `FIELD` files in `tmp_path`.

#### `REF-023` — Fix `iopdb.py` Infinite Loops / `altLoc` / Protein Boundary & `ioxyz.py` Column Mismatch
- **Severity:** High | **Phase:** 3 | **Source:** Hydrogen `010`
- **Affected Files:** [iopdb.py](../../../shapes/ioports/iopdb.py#L180-L195), [iopdb.py](../../../shapes/ioports/iopdb.py#L282-L325), [ioxyz.py](../../../shapes/ioports/ioxyz.py#L80-L180)
- **Problem & Impact:**
  1. `iopdb.py` enters infinite loops on empty files (`L182-184`) and non-`ATOM` records between header and first atom (`L284-290`), merges column-17 `altLoc` into `resnm` (`L306`), and absorbs trailing solvent/ions into the protein molecule in protein mode (`L316-317`).
  2. `ioxyz.py:write_mol_xyz` writes 7 columns while `read_mol_xyz` rejects any line with `len(parts) != 4`.
- **Suggested Solution:**
  1. Guard EOF (`if not line: break`) in every `readline()` loop in `iopdb.py`, slice fixed-width PDB columns cleanly (`altLoc = line[16:17]`, `resnm = line[17:20].strip()`), and stop absorbing trailing solvent/ions after `TER` or solvent `HETATM` in protein mode.
  2. Update `read_mol_xyz` to accept `len(parts) >= 4` (supporting both standard 4-column XYZ and ShapeSpyer's 7-column XYZ) and add `extended: bool = True` to `write_mol_xyz`.
- **Verification:** Characterization tests for empty PDB, header-only PDB, `altLoc`, `TER`+`HOH` protein PDB, and 4-col/7-col XYZ round-trips.

---

### Phase 4 Tickets (Options, Designs & Core Library Hygiene)

#### `REF-024` — Fix `shapes/basics/` Bugs (`options.py`, `input.py`, `help.py`, `mendeleyev.py`)
- **Severity:** High | **Phase:** 4 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [options.py](../../../shapes/basics/options.py#L513-L523), [options.py](../../../shapes/basics/options.py#L1100-L1190), [options.py](../../../shapes/basics/options.py#L1890-L1895), [input.py](../../../shapes/basics/input.py#L293-L358), [input.py](../../../shapes/basics/input.py#L513-L526), [help.py](../../../shapes/basics/help.py#L222), [mendeleyev.py](../../../shapes/basics/mendeleyev.py#L31-L117), [mendeleyev.py](../../../shapes/basics/mendeleyev.py#L256-L270)
- **Problem & Impact:**
  1. `ShapeOptions.__hash__` hashes mutable `list`s (`self.dmin_list`, `self.rmin_list`, `self.nmols`) -> `TypeError: unhashable type: 'list'`.
  2. `MoleculeOptions.fracs.setter` mutates input lists in place and skips length/monolayer validation when `layers.quantity == 1`.
  3. `OptionsSerDes.deserialize` (`L1890-1892`) mutates `Defaults.Shape.LAYERS` in place when `LAYERS` is missing from YAML.
  4. `InputParser.parseCLI`: `--nl` checks `len(args.nl)` (string length, so `--nl 10` has length 2!) instead of `len(nl)`; `--dbkinks` writes to `options.base.dbcis` instead of `options.smiles.dbcis`; protein flags are nested under `if args.inp:`.
  5. `help.py:222` references removed `self.opt_gopt` / `self.GETOPT` (`AttributeError`).
  6. `mendeleyev.py`: Iodine (`I`) is in `ebonds` but missing from `enames`/`etable`; `Chemistry.getElement` lacks `@staticmethod` and misses 1-char lowercase symbols.
- **Suggested Solution:**
  1. Convert list fields to `tuple(...)` inside `ShapeOptions.__hash__` (or set `__hash__ = None` if mutable options shouldn't be dict keys—check existing tests first).
  2. Copy input lists in `fracs.setter` and enforce validation uniformly across `layers.quantity >= 1`; copy `list(shape.get(Keys.Shape.LAYERS, Defaults.Shape.LAYERS))` in `OptionsSerDes.deserialize`.
  3. Fix `len(nl) == 1`, target `options.smiles.dbcis` for `--dbkinks`, and un-nest protein flags from `if args.inp:`.
  4. Remove/guard `self.opt_gopt + self.GETOPT` in `help.py:222`.
  5. Add `Iodine`/`I` to `Chemistry.enames` and `Chemistry.etable`, add `@staticmethod` to `Chemistry.getElement`, and normalize single-char input with `.capitalize()`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/basics tests/shapes_unit_tests/test_inp_pars_to_options.py` + new regression tests for every item above.

#### `REF-025` — Eliminate Library Anti-Patterns: 13 `sys.exit()` Calls, Import-Time Side Effects & All 27 Mutable Defaults
- **Severity:** High | **Phase:** 4 | **Source:** Hydrogen `010` + Expanded (27 defaults vs 13)
- **Affected Files:** [functions.py](../../../shapes/basics/functions.py#L108-L116), [globals.py](../../../shapes/basics/globals.py#L59), [utils.py](../../../shapes/basics/utils.py#L51), [protolattice.py](../../../shapes/designs/protolattice.py#L236), [protoshape.py](../../../shapes/designs/protoshape.py#L111-L1248), plus all 27 mutable-default sites across `shapes/designs/`, `shapes/stage/`, `scripts/ana_solvent.py`, and `scripts/ana_solution.py`
- **Problem & Impact:** Calling `sys.exit()` inside `shapes/` crashes Jupyter kernels and programmatic callers. `globals.py:59` resets Python's global RNG (`random.seed(127)`) on import, and `utils.py:51` globally mutates NumPy formatting (`np.set_printoptions(legacy="1.21")`). 27 functions use mutable `list` or `Vec3()` defaults that silently share state across calls.
- **Suggested Solution:**
  1. Replace all `sys.exit()` calls in `shapes/` with `ValueError` or `RuntimeError` (catching cleanly at CLI `main()` boundaries).
  2. Remove top-level `random.seed(127)` from `globals.py` (move deterministic seeding to explicit CLI/test fixtures where reproducibility is required) and remove top-level `np.set_printoptions(legacy="1.21")` from `utils.py` (use local `with np.printoptions(...)` if any exact string format needs it).
  3. Replace all 27 `= []` and `= Vec3(...)` defaults with `= None` and initialize fresh instances in the function body.
- **Verification:** AST guardrail test asserting 0 `sys.exit` in `shapes/`, 0 mutable defaults, and unchanged `np.get_printoptions()` on import; `uv run pytest -v` and `bench/` acceptance check.

#### `REF-026` — Fix `Layer.make` Monolayer Bug, `Rod` Missing Attributes & `Lattice` `nlat` Ordering
- **Severity:** Critical (`protolayer.py`) / High (`protoshape.py`, `protolattice.py`) | **Phase:** 4 | **Source:** Hydrogen `010`
- **Affected Files:** [protolayer.py](../../../shapes/designs/protolayer.py#L303-L383), [protoshape.py](../../../shapes/designs/protoshape.py#L1587-L1590), [protoshape.py](../../../shapes/designs/protoshape.py#L2044-L2060), [protolattice.py](../../../shapes/designs/protolattice.py#L60-L150)
- **Problem & Impact:**
  1. `Layer.make` (`L349-382`) executes leaflet inversion and a second `create_monolayer(...)` unconditionally — turning `'monolayer'` requests into bilayers! Also `layer_type=None` raises `UnboundLocalError` on `mref`, and `inv_vec = [-1, -1, -1]` is a 3D inversion (`det = -1`) flipping chiral lipids instead of a proper 180° rotation (`[-1, 1, -1]` or `[1, -1, -1]`, `det = +1`).
  2. `Rod.make` / `Rod.makeBlebs` reference non-existent `self.frcl` and `self.dminis_blebs` (`AttributeError`).
  3. `Lattice` `nlat` axis ordering inconsistency.
- **Suggested Solution:**
  1. Validate `layer_type in ("bilayer", "monolayer")` explicitly, wrap `L349-382` in `if layer_type == "bilayer":`, and review `inv_vec` chirality (documenting any intentional baseline change before updating `bench/` if a proper 180° rotation changes reference coordinates).
  2. Initialize `self.frcl` and `self.dminis_blebs` (or map to `self.frcs` / `self.dmin`) in `Rod.__init__`.
  3. Fix `nlat` axis indexing in `protolattice.py` with characterization tests.
- **Verification:** New unit tests for `Layer.make(layer_type="monolayer")` (exact 1 leaflet count), `Layer.make(layer_type="bilayer")`, `Rod.make`, `Rod.makeBlebs`, and `Lattice`.

#### `REF-027` — Fix `shapes/designs/smiles.py` Parsing & Branching Crashes
- **Severity:** High | **Phase:** 4 | **Source:** Hydrogen `010`
- **Affected Files:** [smiles.py](../../../shapes/designs/smiles.py#L193-L250), [smiles.py](../../../shapes/designs/smiles.py#L3486-L3930)
- **Problem & Impact:** `smlFile.readInSmiles` crashes when `smlnames=None` or when no `"Box"` line is present; `Smiles.getTopology` fails to initialize `_mol`/`_spc` on default `Smiles()` and rejects valid trivalent `P`, divalent `S`, iodine `I`, and bracketed ions; `genBranch` can hit `UnboundLocalError` on `vec1`.
- **Suggested Solution:**
  1. Default `smlnames = []` inside `readInSmiles` and provide a safe default/validation when `"Box"` is absent.
  2. Initialize `_mol`/`_spc` safely in `Smiles.__init__`/`getTopology`, expand supported valencies (`P`: 3/5, `S`: 2/4/6, `I`: 1, bracketed charged atoms `[Na+]`, `[Cl-]`, `[O-]`).
  3. Initialize `vec1` before conditional branches in `genBranch` (with explicit error if an invalid parent geometry occurs).
- **Verification:** Expand SMILES unit tests covering missing `"Box"`, `smlnames=None`, `P`/`S`/`I`/ion SMILES, and branched chains.

---

### Phase 5 Tickets (`scripts/` Consolidation & CLI Fixes)

#### `REF-028` — Fix `scripts/bash_cli.py` & Broken `gmx-run-for` Entry Point
- **Severity:** High (broken CLI & silently masked failures) | **Phase:** 5 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [bash_cli.py](../../../scripts/bash_cli.py#L11-L89), [pyproject.toml](../../../pyproject.toml#L90)
- **Problem & Impact:**
  1. `pyproject.toml:90` maps `gmx-run-for` to `gmx_equilibrate`, while `bash_cli.gmx_run_for` invokes non-existent `scripts/gmx-run-for.bsh`.
  2. `call_script` mutates `sys.argv[0]`, leaks host `sys.argv[1:]` when explicit `*args` are passed programmatically, invokes `.bsh` directly instead of `["bash", script_path, ...]`, and discards `process.returncode` (every wrapper exits `0` on failure!).
- **Suggested Solution:**
  1. Confirm with maintainer whether `gmx-run-for` should map to `gmx-equilibrate.bsh`, restore `gmx-run-for.bsh`, or deprecate the alias.
  2. Never mutate `sys.argv`; use `cli_args = list(args) if args else sys.argv[1:]` (filtering Jupyter `-f ...kernel...` cleanly only when reading `sys.argv`).
  3. Validate `script_path.is_file()`, execute `["bash", str(script_path), *cli_args]`, return `process.returncode`, and have every wrapper return `call_script(...)` so console entry points propagate non-zero exit codes.
- **Verification:** Unit tests in `tests/shapes_unit_tests/test_bash_cli.py` asserting every wrapper's `.bsh` exists, non-zero exit codes propagate, `sys.argv` is unmutated, and explicit `*args` don't inherit `sys.argv`.

#### `REF-029` — Fix NAMD Bilayer Analysis Bugs (`namd_bilayer_postprocessing.py` & `namd_bilayer_calculate_ndens_sld.py`)
- **Severity:** Critical (silent scientific corruption) | **Phase:** 5 | **Source:** Hydrogen `010` + Corrected
- **Affected Files:** [namd_bilayer_postprocessing.py](../../../scripts/namd_bilayer_postprocessing.py#L55-L115), [namd_bilayer_calculate_ndens_sld.py](../../../scripts/namd_bilayer_calculate_ndens_sld.py#L503-L535), [mendeleyev.py](../../../shapes/basics/mendeleyev.py#L224)
- **Problem & Impact:**
  1. `namd_bilayer_postprocessing.py:68` loops `for i in range(0, len(list_atoms))` but reads `list_atoms[0]` every iteration — summing the first atom `N` times and ignoring all other atoms! It also opens `outfile` and `'tmp'` in append (`'a'`) mode, corrupting re-runs.
  2. `namd_bilayer_calculate_ndens_sld.py:505-518`: `infer_element` currently misidentifies ion atoms `NA` as `'N'` (Nitrogen) and `CL` as `'C'` (Carbon) because `Chemistry.ecsl` lacks ion elements, and its 2-letter-before-1-letter order is a landmine that turns CHARMM `CA`/`CD`/`CE`/`HG1`/`OS` into Calcium/Cadmium/Cerium/Mercury/Osmium as soon as 2-letter elements are added to `Chemistry.ecsl`.
- **Suggested Solution:**
  1. Fix `list_atoms[i]` in `calc_density_split`, compute the sum/average in memory using NumPy arrays (eliminating the `'tmp'` append loop), and write `outfile` with mode `'w'`.
  2. Add standard counter-ion coherent scattering lengths (`Na`, `Cl`, `K`, `Mg`, `Ca`, `Br`) to `Chemistry.ecsl`.
  3. Update `infer_element(atom_name, resname)` to resolve monatomic ion residues (`NA`/`SOD`/`CL`/`CLA`/`K`/`POT`/`MG`/`CAL`) and explicit 2-letter ion names first, while mapping standard organic/protein/lipid CHARMM atom names (`CA`, `CB`, `CD`, `CE`, `HG1`, `OS`, `OH2`, etc.) by their leading 1-letter organic element (`C, H, N, O, P, S, D`), preferring PSF mass/element when available.
- **Verification:** Unit tests with synthetic multi-atom `.dat` profiles (confirming distinct atom values sum properly and re-runs overwrite cleanly) and `infer_element` tests for `CA/DPPC`, `HG1/SER`, `NA/SOD`, `CL/CLA`, `OH2/TIP3`.

#### `REF-030` — Deduplicate `ana_solvent.py` & `ana_solution.py`, Remove Import-Time `sys.exit`, `shell=True` & Bare `except:`
- **Severity:** High | **Phase:** 5 | **Source:** Hydrogen `010` + Expanded
- **Affected Files:** [ana_solvent.py](../../../scripts/ana_solvent.py#L23-L47), [ana_solvent.py](../../../scripts/ana_solvent.py#L409-L455), [ana_solvent.py](../../../scripts/ana_solvent.py#L560-L665), [ana_solution.py](../../../scripts/ana_solution.py#L24-L59), [ana_solution.py](../../../scripts/ana_solution.py#L1005-L1020)
- **Problem & Impact:**
  1. Both scripts print banners and execute `sys.exit(1)` **at import time** when `len(sys.argv) < 2`, use `"h:"` in `getopt` (requiring an argument for `-h`!), and duplicate ~450 lines of `read_mol_gro0`/`read_mol_gro`/`read_box_gro`/`write_out_gro`.
  2. `ana_solvent.py` has 2 bare `except:` blocks (`L414, L450`), crashes without `-b` (`L563, 659`), and raises `ZeroDivisionError` on solvent-only GRO files (`natmb == 0`).
  3. `ana_solution.py` uses `shell=True` (`L1010, L1017`) and fails when `dinp != '.'` (`L1013`).
- **Suggested Solution:**
  1. Move all banner printing and CLI parsing inside `main(argv: list[str] | None = None)` using `argparse` (preserving all existing flags).
  2. Extract shared GRO reader/writer functions into `scripts/_gro_solution_io.py` (with `with open(..., encoding="utf-8")`, explicit `(OSError, ValueError, EOFError)` handling, `natmb > 0` guards, and no `sys.exit` in helpers).
  3. Replace `shell=True` in `ana_solution.py` with list-argument `subprocess.run(..., shell=False)` and resolve paths with `Path(dinp) / ...`.
- **Verification:** Import test (`import scripts.ana_solvent; import scripts.ana_solution` with empty `sys.argv`), `--help` checks, and synthetic GRO unit tests (including `natmb == 0`, omitted `-b`, and `dinp != '.'`).

#### `REF-031` — Extract Shared DL_MESO I/O Helper Across All 8 `dlm_*.py` Scripts & Fix `dlm_equilibrate`/`dlm_production_run` Crashes
- **Severity:** High (guaranteed crashes, `shell=True`, ~4,000 lines duplicated) | **Phase:** 5 | **Source:** Hydrogen `010` + Expanded
- **Affected Files:** `scripts/dlm_ana_density.py`, `scripts/dlm_ana_gyration.py`, `scripts/dlm_ana_solvation.py`, [dlm_equilibrate.py](../../../scripts/dlm_equilibrate.py#L792-L1025), [dlm_production_run.py](../../../scripts/dlm_production_run.py#L925-L1145), `scripts/dlm_solvate.py`, `scripts/dlm_visualise_dcd.py`, `scripts/dlm_visualise_vmd.py`
- **Problem & Impact:**
  1. 8 `dlm_*.py` scripts copy-paste ~500+ lines each of `read_config`, `read_field`, `read_history_*`, `read_output_*` with unclosed file handles (`open(...).write(...)`).
  2. `dlm_equilibrate.py` & `dlm_production_run.py`: `--restart` unpacks 4 values from a 5-tuple (`ValueError`), `not not os.path.isfile(prod+"/HISTORY")` (`L929`) inverts the existence check, missing `--dlmeso` crashes on `"{0:s}}!".format(command)` (`ValueError`), `dlm_production_run.py:1108` omits the `f` prefix (`"{NL_INDENT}"` printed literally), and both invoke `subprocess.Popen(rundlmeso, shell=True, ...)`.
- **Suggested Solution:**
  1. Extract one clean, tested `scripts/_dlm_io.py` module (raising explicit `OSError`/`ValueError` — no `sys.exit`, no swallowed exceptions, proper `with open(...)` context managers, `numframe == 0` guards) shared by **all 8** scripts including `dlm_solvate.py` (with a follow-up path to converge onto `shapes/ioports/`).
  2. Fix the 5-tuple unpack, `not not` inversion, `}}!` format typos, missing `f` prefix on `L1108`, and replace `shell=True` with explicit command lists (`["mpirun", "-np", str(numcore), ..., command]`, `shell=False`).
- **Verification:** Unit tests on synthetic `CONFIG`/`FIELD`/`OUTPUT`/`HISTORY` fixtures + mocked `Popen` tests for `--restart`, missing `--dlmeso`, and multi-core `mpirun` argument list construction.

#### `REF-032` — Fix `namd_setup_from_apl.py` Path Leakage & Unify NAMD Resource Resolution
- **Severity:** High (`AGENTS.md` portability) | **Phase:** 5 | **Source:** Hydrogen `010`
- **Affected Files:** [namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L100-L165), [namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L433-L457), [namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L719-L721), [namd_setup_equil.py](../../../scripts/namd_setup_equil.py), [namd_setup_psf.py](../../../scripts/namd_setup_psf.py), [namd_solvate.py](../../../scripts/namd_solvate.py)
- **Problem & Impact:** `namd_setup_from_apl.py` embeds developer-specific resolved `REPO_ROOT` paths into `--help`, generated `run_setup.sh` (with CRLF line endings on Windows), and `setup_manifest.json`. `namd_setup_equil.py` writes Windows `\` separators from `os.path.relpath` into NAMD `.conf` files. Three NAMD scripts duplicate `toppar`/template discovery inconsistently.
- **Suggested Solution:**
  1. Extract a unified `scripts/namd_resources.py` resolver searching CWD → packaged `scripts/resources/` → repo `bench/NAMD/`.
  2. Display repo-relative default paths in `--help`, serialize `${REPO_ROOT}` or repo-relative paths in `setup_manifest.json` and `run_setup.sh`, write `.sh` files with `newline="\n"`, and normalize relative paths with `.as_posix()` in `namd_setup_equil.py`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/test_namd_*.py` + assertions that generated `setup_manifest.json`, `run_setup.sh`, and `--help` contain zero host absolute paths or `\r\n` endings.

#### `REF-033` — Harden `scripts/ana_sans.py` & Share `.itp` Mass Extraction with `shapes/project/species.py`
- **Severity:** Medium | **Phase:** 5 | **Source:** New
- **Affected Files:** [ana_sans.py](../../../scripts/ana_sans.py#L31-L61), [ana_sans.py](../../../scripts/ana_sans.py#L111-L143), [species.py](../../../shapes/project/species.py#L125-L150)
- **Problem & Impact:** `ana_sans.py:52` crashes (`TypeError`) if `atom.residue is None`; malformed `--qgrid` or `--sld` raises raw tracebacks instead of `parser.error`; `topology_masses` duplicates `Species.masses`; and `<out>.json` dumps raw `calculator.get_settings()` without path sanitization.
- **Suggested Solution:**
  1. Move `topology_masses` into a shared helper (e.g. `shapes/ioports/iotop.py` or `shapes/models/topology.py`) guarding `atom.residue is not None and atom.residue["name"] == residue`, and reuse it in both `ana_sans.py` and `Species.masses`.
  2. Validate `--qgrid` (`3` tokens, `0 < q_min < q_max`, `q_points >= 2`) and `--sld` floats via `parser.error(...)`.
  3. Sanitize any filesystem path fields inside `record["settings"]` before writing `<out>.json`.
- **Verification:** Unit tests for `topology_masses` (including `residue=None` atoms), CLI validation errors, and portable JSON output.

#### `REF-034` — Standardize CLI Hygiene, `LogConfiguration` CWD Safety & Windows `os.rename` Collisions
- **Severity:** Medium | **Phase:** 5 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [utils.py](../../../shapes/basics/utils.py#L2279-L2400), [shape.py](../../../scripts/shape.py), [smiles.py](../../../scripts/smiles.py), [densities.py](../../../scripts/densities.py), [convert_aa2cg.py](../../../scripts/convert_aa2cg.py), [ana_trajectory.py](../../../scripts/ana_trajectory.py)
- **Problem & Impact:** Running `--help` on several scripts initializes `LogConfiguration` before argument parsing and leaves stray `.log` files in CWD. `shape.py`, `smiles.py`, and `densities.py` call `os.rename(src, dst)`, which raises `FileExistsError` on Windows when `dst` already exists.
- **Suggested Solution:**
  1. Ensure every script parses CLI arguments (`main(argv=None)`) *before* initializing file logging handlers, so `--help` never writes to disk.
  2. Replace `os.rename` with `os.replace` for cross-platform atomic overwrite semantics on Windows and POSIX.
- **Verification:** Test invoking all 42 CLI entry points with `--help` inside an empty `tmp_path` CWD and asserting `list(tmp_path.iterdir()) == []`.

---

### Phase 6 Tickets (Performance, Modularity, Tests, Lint & Historical Paths)

#### `REF-035` — Vectorize Inner Loops & Stream Large Trajectory / GRO Files
- **Severity:** Medium (performance & memory scalability) | **Phase:** 6 | **Source:** Hydrogen `010`
- **Affected Files:** [protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L847-L855), [coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L595-L685), [iotraj.py](../../../shapes/ioports/iotraj.py), [staging.py](../../../shapes/project/files/staging.py#L668-L770)
- **Problem & Impact:**
  1. `findNeighboursKDT` invokes `tree.query_ball_point(vecs[k], dmax, workers=4)` inside a per-molecule loop instead of one batch query `tree.query_ball_point(vecs[:norg], dmax, workers=...)`.
  2. `CoarseGrainer` re-runs string matching and element lookups on every atom of every molecule of every frame instead of precompiling per-residue `(atom_indices, weights)` templates.
  3. `DLPHISTORYTrajectory._read_frames` reads large trajectory files twice; `Gromacs.rename_residue` / `center_residues` materialize full `.gro` files in memory and overwrite non-atomically.
- **Suggested Solution:**
  1. Batch `query_ball_point(vecs[:norg], dmax)` once per `findNeighboursKDT` call.
  2. Precompile per-species atom-to-bead NumPy index/weight plans in `CoarseGrainer` and stream trajectory frames out instead of buffering every CG frame in RAM.
  3. Single-pass stream `DLPHISTORYTrajectory._read_frames`, and stream `.gro` rewrites via `tempfile.NamedTemporaryFile` + `os.replace`.
- **Verification:** Exact numerical equivalence tests against current outputs + timing/memory check on multi-frame synthetic trajectories.

#### `REF-036` — Decompose Top Monolithic Functions & Duplicated Helpers
- **Severity:** Medium (maintainability) | **Phase:** 6 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** [protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L670-L1772) (`Densities` 742 L, `radialDensities` 354 L), [ana_trajectory.py](../../../scripts/ana_trajectory.py#L159-L891) (`ana_traj` 733 L), [smiles.py](../../../shapes/designs/smiles.py#L3486-L4490) (`genBranch` 604 L, `getMolecule` 397 L), [ana_lipid_tails.py](../../../scripts/ana_lipid_tails.py#L1002-L1498) (`ana_lipid_order` 497 L), [utils.py](../../../shapes/basics/utils.py#L1472-L1718) (`_gen_bilayer`/`_gen_monolayer`), [protolayer.py](../../../shapes/designs/protolayer.py#L551-L721) (`estimate_protein_*`)
- **Problem & Impact:** The top 20 functions range from `354` to `742` lines (far exceeding `pyproject.toml`'s 80-statement / 18-complexity limits) and interleave CLI/I/O with math, making isolated unit testing impossible. `_gen_bilayer`/`_gen_monolayer` and `estimate_protein_*` duplicate large code blocks.
- **Suggested Solution:** Incrementally extract pure, typed helper functions (grid setup, histogram/NSLD accumulation, file emission, unified `_gen_layer(layer_type=...)`, unified protein footprint estimator) behind existing public method signatures after characterization tests are in place.
- **Verification:** `uv run pytest -v`, `tests/analysis/test_scripts/verify_baselines.py`, and `bench/` acceptance suite match reference baselines.

#### `REF-037` — Close Zero-Coverage Test Blind Spots Across `shapes/` and `scripts/`
- **Severity:** Medium | **Phase:** 6 | **Source:** Hydrogen `010` + Refined
- **Affected Files:** Untested modules: `shapes/ioports/` (`ioconfig`, `iodcd`, `iofield`, `iofiles`, `iogro`, `iohistory`, `iopdb`, `ioxyz`), `shapes/stage/protoatomset.py`, `shapes/cgmap/coarse_grainer.py`, `shapes/designs/` (`protolattice`, `protolayer`, `protoshape`), and 18 `scripts/*.py` modules (`ana_sans`, `ana_solution`, `ana_solvent`, `bash_cli`, `convert_aa2cg`, `densities`, all 9 `dlm_*.py`, `namd_bilayer_*`).
- **Problem & Impact:** 8 of 11 `shapes/ioports/` modules and 18 of 29 `scripts/` modules have zero direct `pytest` coverage, letting `NameError` and `TypeError` bugs survive undetected.
- **Suggested Solution:** Add focused, fast, hermetic unit/characterization tests (using `tmp_path`, synthetic minimal fixtures, and mocked external binaries) alongside Phases 2–5 so every subpackage and script has at least import, `--help`, happy-path, and error-path coverage.
- **Verification:** `uv run pytest --cov=shapes --cov=scripts` confirms every module in `shapes/` and `scripts/` is exercised.

#### `REF-038` — Gradual Ruff / Docstring Uplift (`pyproject.toml`) & Explicit Disposition of 4 Unreachable Historical Paths
- **Severity:** Low–Medium | **Phase:** 6 | **Source:** Hydrogen `010` + Measured Debt Order
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L213-L292), plus unreachable historical paths: [protolayer.py](../../../shapes/designs/protolayer.py#L501-L548) (`create_monolayer` single-molecule `else:`), [smiles.py](../../../shapes/designs/smiles.py#L1446-L1591) (`_parseRings0`), [protomolecule.py](../../../shapes/stage/protomolecule.py#L1002-L1536) (`guessBondsFromDistances`/`guessBondsFromAtomNames`/`assignBonds`), [protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L583-L702) (`imagesVecs3`)
- **Problem & Impact:** Legacy directories remain completely excluded from Ruff/pydoclint, allowing regressions to creep back in; 4 historical unreachable paths add ~800 lines of unmaintained code, which per `AGENTS.md` must **not** be deleted without explicit user approval.
- **Suggested Solution:**
  1. Promote excluded folders in ascending order of measured Ruff debt (moving each from `exclude` to `[tool.ruff.lint.per-file-ignores]` and burning down rule categories one PR at a time):
     `tests/CG` (21) → `shapes/models` (172) → `shapes/cgmap` (268) → `tests/shapes_unit_tests` (385) → `shapes/designs` (1,243) → `shapes/stage` (1,809) → `shapes/ioports` (2,261) → `shapes/basics` (3,302) → `scripts` (11,172).
  2. Apply `pydoclint` (NumPy style) and `docformatter` (82-char wrap) as each subpackage is uplifted.
  3. Request explicit maintainer sign-off for each of the 4 historical unreachable paths (keep + document vs. archive/remove) before deleting any of them.
- **Verification:** `uv run ruff check .`, `uv run pydoclint <uplifted paths>`, `uv run docformatter --check <uplifted paths>`, and `uv run pytest -v`.
