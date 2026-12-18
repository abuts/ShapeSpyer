# ShapeSpyer Codebase Audit & Splittable Refactoring Ticket Backlog (`010` — Gemini 4 Hydrogen Audit)

> **Scope inspected:** `shapes/` (`basics`, `designs`, `stage`, `ioports`, `models`, `cgmap`, `project`), `scripts/`, `tests/` (`shapes_unit_tests`, `CG`, `analysis`), `pyproject.toml`, and CI configs.  
> **Note:** Originally produced as a static audit (`1,450` Python functions across `shapes/` and `scripts/`), and restructured here into **36 atomic, mechanically splittable tickets (`HYD-001`–`HYD-036`)** with concrete suggested fixes and portable repository-relative links. For the live-verified superset reconciled against `HEAD = 617bb4f8`, see [011_Combined_Refactoring_Plan.md](011_Combined_Refactoring_Plan.md).

---

## Executive Summary

ShapeSpyer has two distinct codebases living side by side:

1. **Modern Ruff-enforced application layer (`shapes/project/`)** — Well-typed and tested, with targeted concurrency, deserialization/path-containment, and state-lifecycle bugs.
2. **Legacy core & CLI layer (`shapes/basics`, `shapes/designs`, `shapes/stage`, `shapes/ioports`, `shapes/models`, `shapes/cgmap`, `scripts/`)** — Excluded from Ruff ([pyproject.toml](../../../pyproject.toml)), containing **guaranteed runtime crashes**, **silent scientific/physics calculation bugs**, **heavy copy-paste duplication** (notably across `dlm_*.py` scripts and `ana_solvent.py`/`ana_solution.py`), and **module-level side effects** (`random.seed`, `sys.exit`, unguarded file I/O).

---

## Phase Overview & Ticket Index

| Phase | Goal & Exit Gate | Tickets |
| :--- | :--- | :--- |
| **Phase 0: Safety Net, Tests & CI** | Fix broken test/portability assertions, add characterization coverage for untested paths, and cover all CLI scripts in CI. **Exit gate:** `uv run pytest -v` and Ruff pass on enforced paths. | `HYD-001` – `HYD-004` |
| **Phase 1: Security, Portability & Concurrency** | Eliminate arbitrary import/deserialization, path traversal, `shell=True`, local path leakage, and `Job`/collection concurrency races. **Exit gate:** `tests/shapes_unit_tests/project`, `ruff check`, `pydoclint` pass. | `HYD-005` – `HYD-013` |
| **Phase 2: Core Math, Domain & I/O Bug Fixes** | Fix silent physics/geometry/CG bugs and broken DCD/HISTORY/ITP/PSF/FIELD/PDB/XYZ parsers. **Exit gate:** `stage`, `ioports`, `models`, `cgmap` tests pass; `bench/` compatible. | `HYD-014` – `HYD-025` |
| **Phase 3: Options, Designs & Library Hygiene** | Remove `sys.exit` and import-time RNG/NumPy side effects from `shapes/`, fix `basics`/`designs` crashes, eliminate mutable defaults. **Exit gate:** `basics`, `designs`, `test_inp_pars_to_options` pass. | `HYD-026` – `HYD-028` |
| **Phase 4: `scripts/` Consolidation & CLI Cleanup** | Fix `bash_cli.py`/`gmx-run-for`, deduplicate `ana_solvent`/`ana_solution` and `dlm_*.py`, unify NAMD resources, fix NAMD bilayer SLD/postprocessing. **Exit gate:** All 42 `--help` checks & `tests/analysis/` pass. | `HYD-029` – `HYD-032` |
| **Phase 5: Performance & Modularity Refactors** | Split `350–742`-line monoliths, vectorize `findNeighboursKDT`, precompile CG plans, stream large files. **Exit gate:** Numerical equivalence against `bench/` & `tests/analysis/baseline/`. | `HYD-033` – `HYD-034` |
| **Phase 6: Lint Uplift & Historical Paths** | Gradually shrink `[tool.ruff.lint] exclude` in `pyproject.toml` and obtain explicit approval for 4 historical unreachable paths. **Exit gate:** Clean `ruff`, `pydoclint`, `docformatter`, and `pytest`. | `HYD-035` – `HYD-036` |

---

## Splittable Ticket Backlog

---

### Phase 0 — Safety Net, Test Infrastructure & CI Guardrails

### HYD-001 — Fix `verify_baselines.py` Windows Drive-Path Bug and Integrate Into `pytest`
- **Severity:** High | **Phase:** 0 | **Labels:** `testing`, `portability`, `phase-0` | **Dependencies:** None
- **Affected Files:** [tests/analysis/test_scripts/verify_baselines.py](../../../tests/analysis/test_scripts/verify_baselines.py#L27-L40)
- **Problem & Impact:** `_assert_portable` at `verify_baselines.py:39` compares a 2-character slice `value[1:3]` against the 3-character string `":\\\\"` (escaped backslash literal), which can never equal `True`. Windows drive-qualified path leaks therefore pass silently, and `verify_baselines.py` is not collected by `pytest`.
- **Suggested Fix:**
  1. Replace line 39 with a regex/prefix check matching `[A-Za-z]:[/\\]` and `file:///[A-Za-z]:/` (and `/home/`, `/Users/`).
  2. Add a `pytest`-collected test module (e.g. `tests/analysis/test_scripts/test_portability.py`) or wrapper test invoking `_assert_portable` on tracked manifests/baselines.
- **Verification:** Run `uv run pytest -v tests/analysis` and add a negative unit assertion confirming both `C:\Users\dev\...` and `C:/Users/dev/...` fail `_assert_portable`.

---

### HYD-002 — Fix Vacuous Assertion in `test_martini_converter.py` and Unclosed Handle in `test_namd_solvate_output.py`
- **Severity:** Medium | **Phase:** 0 | **Labels:** `testing`, `cgmap`, `phase-0` | **Dependencies:** None
- **Affected Files:** [tests/CG/tests/test_martini_converter.py](../../../tests/CG/tests/test_martini_converter.py#L167-L185), [tests/shapes_unit_tests/test_namd_solvate_output.py](../../../tests/shapes_unit_tests/test_namd_solvate_output.py#L56)
- **Problem & Impact:** `test_update_from_itp_missing_bead` deletes `itp_topology.beads[3]` and loops over `converter.beads` checking `if bead["name"] == "OS3":`, which never matches any bead, so the test passes vacuously. Separately, `test_namd_solvate_output.py:56` leaks an unclosed file descriptor.
- **Suggested Fix:**
  1. In `test_martini_converter.py`, record `removed_name = itp_topology.beads[3]["name"]` before `del`, then assert the matching bead exists in `converter.beads` and has `bead["type"] == ""`.
  2. In `test_namd_solvate_output.py`, wrap the `open(...)` call in a `with open(..., encoding="utf-8") as ...:` context manager.
- **Verification:** `uv run pytest -v tests/CG/tests/test_martini_converter.py tests/shapes_unit_tests/test_namd_solvate_output.py`.

---

### HYD-003 — Add Characterization Unit Tests for Untested Core & Script Paths
- **Severity:** High | **Phase:** 0 | **Labels:** `testing`, `characterization`, `phase-0` | **Dependencies:** None
- **Affected Files:** [scripts/bash_cli.py](../../../scripts/bash_cli.py), [scripts/ana_solvent.py](../../../scripts/ana_solvent.py), [scripts/ana_solution.py](../../../scripts/ana_solution.py), [shapes/ioports/iodcd.py](../../../shapes/ioports/iodcd.py), [shapes/ioports/iohistory.py](../../../shapes/ioports/iohistory.py), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py), [shapes/ioports/iotop.py](../../../shapes/ioports/iotop.py), [shapes/ioports/iofield.py](../../../shapes/ioports/iofield.py), [shapes/stage/protovector.py](../../../shapes/stage/protovector.py), [shapes/stage/protoatomset.py](../../../shapes/stage/protoatomset.py)
- **Problem & Impact:** 20 of 28 `scripts/*.py` modules and most of `shapes/ioports/` and `shapes/stage/` have zero direct `pytest` coverage, letting `NameError`/`TypeError` crashes and physics bugs reach `develop` unnoticed.
- **Suggested Fix:**
  1. Add focused characterization tests using `tmp_path`, synthetic minimal fixtures, and mocked subprocesses for `protovector`, `protoatomset`, `iodcd`, `iohistory`, `iotraj`, `iotop`, `iofield`, `bash_cli`, `ana_solvent`/`ana_solution`, and `dlm_*.py` shared readers.
  2. Keep tests hermetic (no external MD executables or network access).
- **Verification:** `uv run pytest -v` passes with `--extra protein` (or mocked optional deps) and covers all new characterization files.

---

### HYD-004 — Dynamically Cover All 42 `[project.scripts]` CLI Entry Points in CI
- **Severity:** Medium | **Phase:** 0 | **Labels:** `ci`, `cli`, `phase-0` | **Dependencies:** None
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L61-L103), [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L151-L203), [.gitlab-ci.yml](../../../.gitlab-ci.yml)
- **Problem & Impact:** Hardcoded `CLI_TOOLS` arrays in CI drift from `pyproject.toml` `[project.scripts]`, leaving 9 declared entry points unverified on `--help` and duplicating checks.
- **Suggested Fix:**
  1. Replace the hardcoded `CLI_TOOLS` list in `.github/workflows/ci.yml` with a short Python loop reading `[project.scripts]` via `tomllib` from `pyproject.toml` and running `uv run <cmd> --help` for all 42 entries.
  2. Confirm whether legacy `.gitlab-ci.yml` is still used; update or remove it in a separate commit.
- **Verification:** Execute the `tomllib` CLI `--help` loop locally across all 42 `[project.scripts]` entries with exit code `0`.

---

### Phase 1 — Security, Portability & Concurrency Hardening

### HYD-005 — Restrict `BaseItem._import_class` with Allowlist and Harden `Path`/Sequence Deserialization
- **Severity:** Critical | **Phase:** 1 | **Labels:** `security`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/base/item.py](../../../shapes/project/base/item.py#L100-L134), [shapes/project/base/item.py](../../../shapes/project/base/item.py#L315-L361), [tests/shapes_unit_tests/project/base/test_item.py](../../../tests/shapes_unit_tests/project/base/test_item.py)
- **Problem & Impact:** `BaseItem._import_class` uses unrestricted `__import__` on `ser_data.yaml` values (allowing arbitrary module imports and returning non-`type` callables), `Path` deserialization does not verify `.resolve().is_relative_to(root.resolve())`, and sequence deserialization lacks `isinstance(attr_data, list)` checks.
- **Suggested Fix:**
  1. Restrict `_import_class` to an explicit allowlist (`ALLOWED_BUILTINS = {"int", "float", "str", "bool", "list", "tuple", "set", "dict"}`, `pathlib.Path`, `shapes.basics.defaults` Enums, and `BaseItem` subclasses registered via `__init_subclass__` under `shapes.project.*`) and verify `isinstance(obj, type)`.
  2. In `_deserialize_attr_value` for `Path`, reject absolute paths when `root is not None` and verify `(root / deser_value).resolve().is_relative_to(root.resolve())`.
  3. Validate `isinstance(attr_data, list)` before reconstructing `list`/`tuple`/`set`.
- **Verification:** Add negative deserialization tests in `test_item.py` (`builtins.eval`, `os.system`, `../outside`, non-list sequence payload) and run `uv run pytest -v tests/shapes_unit_tests/project`.

---

### HYD-006 — Reject Path Traversal in `BaseItem.name`, Manifest Operations, and Remote `pooch` Downloads
- **Severity:** Critical | **Phase:** 1 | **Labels:** `security`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/base/item.py](../../../shapes/project/base/item.py#L65-L75), [shapes/project/files/records.py](../../../shapes/project/files/records.py#L86-L135), [shapes/project/files/manager.py](../../../shapes/project/files/manager.py#L605-L687), [shapes/project/files/library.py](../../../shapes/project/files/library.py#L244-L259), [shapes/project/files/library.py](../../../shapes/project/files/library.py#L545-L560)
- **Problem & Impact:** `BaseItem.name` accepts `/`, `\`, and `..` (which flow into `fork_assets` and `shutil.rmtree`); `prune_against_manifest` / `read_manifest` / `scan_against_manifest` join untrusted `manifest.yaml` entries without containment checks; and `Index.ensure_asset_cached` passes unvalidated `path["fname"]` to `pooch.retrieve`.
- **Suggested Fix:**
  1. Add a shared `_validate_safe_rel_name(name)` / `_resolve_within(root, rel)` helper rejecting empty strings, null bytes, `..`, and path separators in single-component names (`BaseItem.name`, `path["fname"]`).
  2. Enforce `.resolve().is_relative_to(destination_dir.resolve())` on every `manifest.yaml` `files`/`dirs` entry in `records.py` and `manager.py` before `unlink()`/`rmdir()`.
- **Verification:** Add traversal tests in `tests/shapes_unit_tests/project/files/test_records.py`, `test_manager.py`, and `test_library.py`; run `uv run pytest -v tests/shapes_unit_tests/project`.

---

### HYD-007 — Remove Host Absolute Path Leakage and Fix CRLF/Separator Bugs in NAMD Setup Scripts
- **Severity:** High (`AGENTS.md` portability) | **Phase:** 1 | **Labels:** `portability`, `scripts`, `namd`, `phase-1` | **Dependencies:** `HYD-001`
- **Affected Files:** [scripts/namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L100-L168), [scripts/namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L433-L457), [scripts/namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L719-L721), [scripts/namd_setup_equil.py](../../../scripts/namd_setup_equil.py), [tests/shapes_unit_tests/test_namd_setup_from_apl.py](../../../tests/shapes_unit_tests/test_namd_setup_from_apl.py)
- **Problem & Impact:** `namd_setup_from_apl.py` writes resolved `REPO_ROOT` host paths into `--help`, generated `run_setup.sh` (with CRLF line endings on Windows), and `setup_manifest.json`. `namd_setup_equil.py` writes Windows `\` path separators from `os.path.relpath` into NAMD `.conf` files.
- **Suggested Fix:**
  1. Display repo-relative default strings (`bench/NAMD/toppar`, `bench/NAMD/inp`) in `parse_args()`, and serialize `${REPO_ROOT}` or repo-relative paths in `run_setup.sh` and `setup_manifest.json` while keeping resolved paths in memory for execution.
  2. Open `.sh` outputs with `newline="\n"` so Windows runs emit LF scripts.
  3. Normalize relative paths in `namd_setup_equil.py` with `Path(...).as_posix()`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/test_namd_setup_from_apl.py tests/shapes_unit_tests/test_namd_setup_equil.py` plus assertions checking zero host paths and `\r` bytes in generated `.sh`/`.json`.

---

### HYD-008 — Sanitize Logged Command Lines in `Job.run_program` and Make `Gromacs.grompp` `-maxwarn` Configurable
- **Severity:** High (`AGENTS.md` portability) | **Phase:** 1 | **Labels:** `portability`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L224-L267), [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L583-L615), [tests/shapes_unit_tests/project/files/test_staging.py](../../../tests/shapes_unit_tests/project/files/test_staging.py)
- **Problem & Impact:** `Job.run_program` (`L239`) writes resolved host paths into saved asset `.log` files, violating the portable artifacts rule. `Gromacs.grompp` (`L612`) hardcodes `"-maxwarn", "4"`, silently masking up to 4 topology/force-field warnings.
- **Suggested Fix:**
  1. Add a `_sanitize_command_for_log(args, scratch, cwd)` helper in `staging.py` that preserves resolved `args` for `subprocess.Popen` while writing relative paths / `<SCRATCH>` / `<HOME>` placeholders and executable basenames into `self._log`.
  2. Expose `maxwarn: int = 4` (or tighten once GROMACS stage warnings are audited) as a keyword argument on `Gromacs.grompp`, logging a clear warning when `maxwarn > 0`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/project/files/test_staging.py` with new tests checking log sanitization and `maxwarn` forwarding.

---

### HYD-009 — Replace `shell=True` Subprocess Calls with Argument Lists (`shell=False`)
- **Severity:** High | **Phase:** 1 | **Labels:** `security`, `scripts`, `phase-1` | **Dependencies:** None
- **Affected Files:** [scripts/ana_solution.py](../../../scripts/ana_solution.py#L1010-L1017), [scripts/dlm_equilibrate.py](../../../scripts/dlm_equilibrate.py#L1009-L1021), [scripts/dlm_production_run.py](../../../scripts/dlm_production_run.py#L1130-L1142)
- **Problem & Impact:** Four `subprocess` invocations construct shell strings and pass `shell=True`, exposing command-injection risks on filenames/paths containing spaces or shell metacharacters.
- **Suggested Fix:**
  1. In `dlm_equilibrate.py` and `dlm_production_run.py`, build `rundlmeso: list[str]` (`["mpirun", "-np", str(numcore), ..., command]`) and pass `shell=False`.
  2. In `ana_solution.py`, build explicit argument lists for `gmx trjconv` / `gmx editconf` (or `shlex.split` for external command flags) with `shell=False`.
- **Verification:** Mocked `subprocess.Popen`/`run` unit tests verifying `shell=False` and list-form commands (including paths with spaces).

---

### HYD-010 — Fix `Job` Concurrency Races, `Pipe` FD Leak, `atexit` Pinning, UTF-8 Flush, and `SystemExit` Handling
- **Severity:** High | **Phase:** 1 | **Labels:** `concurrency`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L180-L194), [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L238-L322), [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L381-L417), [tests/shapes_unit_tests/project/files/test_staging.py](../../../tests/shapes_unit_tests/project/files/test_staging.py)
- **Problem & Impact:**
  1. `Job.cancel` checks `self.locked()` outside `self._lock`, risking deletion of completed scratch outputs.
  2. `call_in_child` creates `context.Pipe()` before checking `self._stopping`, leaking pipe FDs.
  3. `atexit.register(self.cancel)` retains strong references to finished background jobs if `locked()` isn't polled.
  4. `run_program` omits `decoder.decode(b"", final=True)` after EOF.
  5. `_work_in_thread` / `_child_main` miss `SystemExit`.
- **Suggested Fix:**
  1. Synchronize `_stopping`/`_ended`/`_process` checks inside `self._lock` in `cancel` and `locked()`.
  2. Check `self._stopping` before creating `Pipe`, or close both pipe ends in `finally`.
  3. Use `weakref.ref` for the `atexit` hook and unregister in `_work_in_thread`'s `finally:` block.
  4. Flush `decoder.decode(b"", final=True)` after stdout reaches EOF and handle `BaseException` cleanly in `_child_main`/`_work_in_thread`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/project/files/test_staging.py` with added lifecycle/cancellation tests.

---

### HYD-011 — Resolve `directory` in `AppFileManager.delete_dir` Before In-Use Guard
- **Severity:** High | **Phase:** 1 | **Labels:** `reliability`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/files/manager.py](../../../shapes/project/files/manager.py#L778-L816), [tests/shapes_unit_tests/project/files/test_manager.py](../../../tests/shapes_unit_tests/project/files/test_manager.py)
- **Problem & Impact:** `delete_dir` compares resolved `_projects_roots` / `assets_paths` against unresolved `directory` via `path.is_relative_to(directory)`, allowing relative or symlinked paths to bypass the in-use check and delete active data.
- **Suggested Fix:** Add `directory = directory.resolve()` at the start of `AppFileManager.delete_dir` (and defensively in `_assets_holding_under`).
- **Verification:** Unit test passing a relative path (`Path(".")` / symlink) pointing to an active project/asset dir to `delete_dir` and verifying `ValueError` is raised without deletion.

---

### HYD-012 — Fix `Composition.detach()` Leak and `Layers`/`Lamellae` Name Collisions
- **Severity:** Medium | **Phase:** 1 | **Labels:** `lifecycle`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/composition.py](../../../shapes/project/composition.py#L72-L225), [shapes/project/layers.py](../../../shapes/project/layers.py#L402), [shapes/project/layers.py](../../../shapes/project/layers.py#L521), [tests/shapes_unit_tests/project/test_composition.py](../../../tests/shapes_unit_tests/project/test_composition.py), [tests/shapes_unit_tests/project/test_layers.py](../../../tests/shapes_unit_tests/project/test_layers.py)
- **Problem & Impact:** Removing a `Layer`/`Lamella` never calls `Composition.detach()` (leaking observer callbacks), and `Layers.add`/`Lamellae.add` generate `name=f"lr_{len(self)}"`, colliding after item deletions.
- **Suggested Fix:**
  1. Call `item.composition.detach()` when removing items from `Layers`/`Lamellae` (making `detach()` safe if called once on removal).
  2. Replace `f"lr_{len(self)}"` with a helper finding the next unused `lr_<k>` index.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/project/test_composition.py tests/shapes_unit_tests/project/test_layers.py` with add-delete-add name collision and observer-count tests.

---

### HYD-013 — Pre-Validate `SampleModel`/`Structure`/`Equilibration`, Defer `ForceField.load`, and Fix 1-Row `SansCurve.data`
- **Severity:** Medium | **Phase:** 1 | **Labels:** `lifecycle`, `project`, `phase-1` | **Dependencies:** None
- **Affected Files:** [shapes/project/sample_model.py](../../../shapes/project/sample_model.py#L111-L239), [shapes/project/sample_model.py](../../../shapes/project/sample_model.py#L368-L372), [shapes/project/structure.py](../../../shapes/project/structure.py#L81-L89), [shapes/project/analysis.py](../../../shapes/project/analysis.py#L114), [shapes/project/analysis.py](../../../shapes/project/analysis.py#L357-L360), [shapes/project/analysis.py](../../../shapes/project/analysis.py#L676)
- **Problem & Impact:** `SampleModel.assemble` / `Structure.assemble` create `Job` scratch/log dirs before `recipe()` validation; `SampleModel` assumes all `Buffer.components` are `Salt`; `Equilibration.__init__` triggers network `Library` sync whenever `force_field=None`; `Equilibration.run` appends `Stage` before executing; `SansCurve.data` returns 0-D scalars for 1-row `.dat` curves.
- **Suggested Fix:**
  1. Validate inputs / `recipe()` before instantiating `Job(...)`, and append `Stage` to `Equilibration.stages` only after execution succeeds.
  2. Check `isinstance(component, Salt)` in `SampleModel`.
  3. Store `self._force_field = force_field` in `Equilibration.__init__` and resolve `"CHARMM36"` lazily in `force_field` / `run()`.
  4. Use `np.loadtxt(dat, delimiter=",", ndmin=2)` in `SansCurve.data`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/project/test_sample_model.py tests/shapes_unit_tests/project/test_structure.py tests/shapes_unit_tests/project/test_analysis.py` plus offline/1-row tests.

---

### Phase 2 — Critical Domain, Math & File-I/O Bug Fixes

### HYD-014 — Fix `Vec3` Cross Product, Chirality-Preserving Alignment, and `cosAngleFrom` Clamping
- **Severity:** Critical | **Phase:** 2 | **Labels:** `math`, `geometry`, `stage`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/stage/protovector.py](../../../shapes/stage/protovector.py#L316-L421)
- **Problem & Impact:** `Vec3.vecProd` (`L330`) computes `x1*y2 - y1*x1` instead of `x1*y2 - y1*x2`, corrupting cross products. `Vec3.getMatrixAligningTo` (`L393-420`) produces a `det = -1` inversion matrix for antiparallel vectors (flipping molecular chirality) and divides by zero on zero-norm vectors; `cosAngleFrom` (`L340-353`) lacks `[-1, 1]` clamping.
- **Suggested Fix:**
  1. Fix `vecProd` Z-component to `x1*y2 - y1*x2`.
  2. Guard zero-norm inputs (`raise ValueError`) in `unit`, `cosAngleFrom`, `arr3alignedTo`, and `getMatrixAligningTo`.
  3. Clamp `cosAngleFrom` to `[-1.0, 1.0]`.
  4. In `getMatrixAligningTo`, return `np.eye(3)` when parallel, and for antiparallel vectors construct a proper 180° rotation `2 * np.outer(u, u) - np.eye(3)` (`det = +1`) around a deterministic unit vector `u` orthogonal to `f`.
- **Verification:** Unit tests verifying cross-product orthogonality/right-hand rule, `det(R) == +1` for parallel/antiparallel/general vectors, and `angleFrom(v, v) == 0.0`.

---

### HYD-015 — Fix `AtomSet.addItem` and `popItem` Incremental COM Weighting
- **Severity:** Critical | **Phase:** 2 | **Labels:** `physics`, `stage`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/stage/protoatomset.py](../../../shapes/stage/protoatomset.py#L299-L352)
- **Problem & Impact:** `AtomSet.addItem` and `AtomSet.popItem` mutate `self.mass` *before* multiplying `self.rvec` by `self.mass`, corrupting incremental center-of-mass coordinates, aliasing `atom.getRvec()` on first insertion, and dividing by zero when popping the last atom.
- **Suggested Fix:**
  1. Save `prev_mass = self.mass` before updating `self.mass` in both `addItem` and `popItem`.
  2. Copy `Vec3(*atom.getRvec())` on first insertion so atom coordinates aren't mutated in place.
  3. Reset `self.rvec` / `self.rcog` safely when `self.nitems == 0` or `self.mass == 0.0`.
- **Verification:** Unit tests comparing incremental `addItem`/`popItem` COM and COG against direct summation after multiple insertions and full emptying.

---

### HYD-016 — Fix `Molecule.alignBoneToOX` Writeback/Chirality and `setSmilesTopology` Bugs
- **Severity:** Critical | **Phase:** 2 | **Labels:** `geometry`, `smiles`, `stage`, `phase-2` | **Dependencies:** `HYD-014`
- **Affected Files:** [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L708-L784), [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L2469-L2489), [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L2975-L2990)
- **Problem & Impact:** `Molecule.alignBoneToOX` computes rotated coordinates `vec2` in its first loop (`L743-758`) without writing them back via `setRvec(...)`, leaving atoms unaligned (and `is_flatxz=True` uses a `det=-1` reflection and divides by zero on collinear atoms). `setSmilesTopology` increments `banums[baindx]` (always the last entry) and crashes on 2-letter elements (`Cl1`, `Br1`) via `([A-Z]+)\d`.
- **Suggested Fix:**
  1. Call `self.items[i].setRvec(list(vec2))` in the first loop of `alignBoneToOX`.
  2. Replace the `det=-1` XZ-flattening matrix with a proper `det=+1` rotation around the X-axis and guard `norm(vmax) <= TINY`.
  3. Index `banums[batoms.index(abname)] += 1` and match element prefixes with `r"([A-Z][a-z]?)\d"`.
- **Verification:** Unit tests for `alignBoneToOX` (`is_flatxz=False`/`True`, collinear atoms, chirality check) and `setSmilesTopology` with `Cl`/`Br`.

---

### HYD-017 — Fix `Generator.generate_densities`, `dens_range`, `MolecularSystem.radialDensities`, and `refreshScaled`
- **Severity:** Critical | **Phase:** 2 | **Labels:** `physics`, `densities`, `stage`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py#L2042-L2274), [shapes/basics/options.py](../../../shapes/basics/options.py#L1028-L1036), [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L615-L645), [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1382), [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1547-L1563), [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1748)
- **Problem & Impact:** `generate_densities` mutates `Defaults.Density.NAMES`/`opts.density.names`, discards `.replace(".gro", "_PBCmols.gro")`, runs full-system densities `N` times in the `mset` loop, divides `rcog_pbc` by `len(molsys.items)` after looping `[:-1]`, and passes `dens_range` elements with an error-prone `[rmax, rmin, dbin]` order (note: `options.py:1029-1035` returns `[rmax, 0.0, dbin]` for 1–2 values, so a naive flip breaks 1/2-value `-r`). `radialDensities` ignores `rmin` when computing `ibin`, truncates elements to `aname[0]`, initializes counts to `1` on OOB atoms, and crashes on elements missing from `elems_csl`.
- **Suggested Fix:**
  1. Introduce an explicit `DensityGrid(rmin, rmax, dbin)` helper preserving 1/2-value `-r` CLI compatibility (`rmax` / `rmax,dbin`).
  2. In `generate_densities`: work on `list(self.opts.density.names)`, pass `clist=[molset.name]` in the `mset` loop, fix the `TIP3` COG divisor, and assign `self.writer_handler.dfout = ...replace(...)`.
  3. In `radialDensities`: use `int((norm(axyz[ia]) - rmin) / dbin)`, resolve element via `Chemistry.getElement(aname) or aname[0]`, initialize counts to `0` before bounds check, and handle missing `elems_csl` entries cleanly. Fix `refreshScaled` box scaling.
- **Verification:** Unit tests for 1/2/3-value `-r`, `mset` per-species isolation, `rmin > 0` binning, 2-letter elements, and `bench/` reference comparison.

---

### HYD-018 — Fix `Generator.order_species` Indexing Bug
- **Severity:** Critical | **Phase:** 2 | **Labels:** `basics`, `species`, `phase-2` | **Dependencies:** None
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py#L971-L999)
- **Problem & Impact:** `Generator.order_species` indexes `nonprotein_mols_in[l]` with `l = i` (CLI `resnames` index) instead of `j` (matched input species index), selecting the wrong species or raising `IndexError`.
- **Suggested Fix:** Always index `nonprotein_mols_in[j]` for matched species (or map by residue name, respecting the 4-char PDB truncation rule).
- **Verification:** Unit tests with permuted CLI `resnames` order and PDB 4-char residue names.

---

### HYD-019 — Fix `DCDFile` Undefined `logger`, Header Size, and Cell Angles
- **Severity:** High | **Phase:** 2 | **Labels:** `ioports`, `dcd`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/ioports/iodcd.py](../../../shapes/ioports/iodcd.py#L128-L139), [shapes/ioports/iodcd.py](../../../shapes/ioports/iodcd.py#L304-L435)
- **Problem & Impact:** `logger` is never defined (`NameError` during `__init__` -> `read_trajectory()`); `_calculate_header_size` hardcodes `32` bytes (`L423-431`); `_read_cell_parameters` (`L376-388`) swaps `alpha`/`gamma` and omits cosine-to-degree conversion.
- **Suggested Fix:**
  1. Define `logger = LogConfiguration().logger`.
  2. Track the exact header byte length from `self.input_file.tell()` after `_read_header()`.
  3. Unpack `[a, gamma, b, beta, alpha, c]` per DCD spec and convert values in `[-1, 1]` with `np.degrees(np.arccos(np.clip(v, -1.0, 1.0)))`.
- **Verification:** Unit tests reading synthetic minimal little-endian/big-endian DCD trajectories with `tmp_path`.

---

### HYD-020 — Fix `HISTORYFile` Binary Detection, `cell_params.c`, and Streaming Header Probe
- **Severity:** High | **Phase:** 2 | **Labels:** `ioports`, `dl_meso`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/ioports/iohistory.py](../../../shapes/ioports/iohistory.py#L300-L355), [shapes/ioports/iohistory.py](../../../shapes/ioports/iohistory.py#L510-L535)
- **Problem & Impact:** `HISTORYFile.is_binary` reads the whole multi-GB file into RAM with bare `except:`, and `read_trajectory`/`_read_header` check raw `self._is_binary` (`None`) instead of `self.is_binary`, misclassifying binary DL_MESO `HISTORY` files as text. Line 523 assigns `cell_params.x = zdim` instead of `cell_params.c = zdim`.
- **Suggested Fix:**
  1. Probe only the first 4 KB (`f.read(4096)`) checking `(OSError, UnicodeDecodeError)` instead of bare `except:` and full-file read.
  2. Reference `self.is_binary` instead of `self._is_binary` when opening/parsing.
  3. Fix `cell_params.c = zdim` and clip `arccos` inputs.
- **Verification:** Unit tests for binary DL_MESO and text DL_POLY `HISTORYFile` fixtures.

---

### HYD-021 — Fix `Trajectory.from_file`, `len()` on `int`, and `DLM`/`DLP` `HISTORY` Write Bugs in `iotraj.py`
- **Severity:** High | **Phase:** 2 | **Labels:** `ioports`, `trajectory`, `phase-2` | **Dependencies:** `HYD-019`, `HYD-020`
- **Affected Files:** [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py#L155-L205), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py#L382-L390), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py#L584-L596), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py#L1755-L1775), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py#L2340-L2440)
- **Problem & Impact:** `Trajectory.from_file(fpath, mode)` passes `mode` positionally into `DCDTrajectory.__init__(fpath, fpath_ref, mode)` (`L196`, `L382`), crashing `_read_ref_config`; `len()` is called on `int` properties (`L584-596`); `HISTORY` text/binary probe reads the full file with bare `except:` (`L185-190`); `DLMHISTORYTrajectory.write` / `DLPHISTORYTrajectory.write` crash on `% 3 - 1 == -1` (`L1758, 2344`), missing `last_step` (`L1769`), `self._name` (`None`), `self._fiopath` (`L2364`), `np.zeros(n, 3)` (`L2432`), and missing `\n` (`L2397`).
- **Suggested Fix:**
  1. Pass `mode=mode` as a keyword argument in `Trajectory.from_file` and use a 4 KB binary probe with `(OSError, UnicodeDecodeError)`.
  2. Remove `len()` calls on integer properties.
  3. Fix all write-path bugs (`// 3 - 1`, `last_step`, `self._fpath`, `np.zeros((n, 3))`, `\n`, non-`None` `_name`).
- **Verification:** Round-trip read/write unit tests for `DCDTrajectory`, `DLMHISTORYTrajectory`, and `DLPHISTORYTrajectory`.

---

### HYD-022 — Fix `iotop.py` Bugs and Consolidate `shapes/models/topology.py` Onto `iotop.py`
- **Severity:** Critical | **Phase:** 2 | **Labels:** `ioports`, `models`, `topology`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/ioports/iotop.py](../../../shapes/ioports/iotop.py#L497-L530), [shapes/ioports/iotop.py](../../../shapes/ioports/iotop.py#L1825-L1850), [shapes/models/topology.py](../../../shapes/models/topology.py#L268-L335), [tests/shapes_unit_tests/test_iotop.py](../../../tests/shapes_unit_tests/test_iotop.py)
- **Problem & Impact:** `Topology.is_valid_atom` is `@staticmethod` with `self` as first parameter, causing `Topology.atoms.setter` to raise `TypeError`; `ITPTopology._write_atoms`/`PSFTopology._write_atoms` crash on `residue=None`; `PSFTopology._write_atoms` overwrites non-empty `molecule` names with `"MAIN"`. Meanwhile, `shapes/models/topology.py` duplicates ITP/PSF parsing and has PSF bugs (`parse_psf_file` `L318-322` indexes `parts[it]` instead of `parts[ip]`; `L269-277` drops residues after the first).
- **Suggested Fix:**
  1. Remove `self` from `@staticmethod is_valid_atom`, guard `residue is None`, and only default empty `molecule` to `"MAIN"` in `iotop.py`.
  2. Fix multi-residue and `parts[ip:ip+3]` PSF angle parsing and delegate `shapes/models/topology.py` (`parse_itp_file`, `parse_psf_file`) to `shapes/ioports/iotop.py` while keeping `models.topology` public wrappers intact.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/test_iotop.py tests/CG` plus multi-residue/multi-angle PSF tests.

---

### HYD-023 — Fix `iofield.py` Missing `numpy` Import and `startmol` `UnboundLocalError`
- **Severity:** High | **Phase:** 2 | **Labels:** `ioports`, `dl_meso`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/ioports/iofield.py](../../../shapes/ioports/iofield.py#L1-L35), [shapes/ioports/iofield.py](../../../shapes/ioports/iofield.py#L157-L342)
- **Problem & Impact:** `iofield.py:335` calls `np.array(...)` without `import numpy as np` (`NameError`), and `startmol` raises `UnboundLocalError` when `molecules`/`close` is absent.
- **Suggested Fix:** Add `import numpy as np` and initialize `startmol = None` with explicit missing-block validation.
- **Verification:** Unit tests reading valid and minimal `FIELD` files in `tmp_path`.

---

### HYD-024 — Fix `iopdb.py` Infinite Loops/`altLoc`/Protein Mode and `ioxyz.py` Column Mismatch
- **Severity:** High | **Phase:** 2 | **Labels:** `ioports`, `pdb`, `xyz`, `phase-2` | **Dependencies:** `HYD-003`
- **Affected Files:** [shapes/ioports/iopdb.py](../../../shapes/ioports/iopdb.py#L180-L195), [shapes/ioports/iopdb.py](../../../shapes/ioports/iopdb.py#L282-L325), [shapes/ioports/ioxyz.py](../../../shapes/ioports/ioxyz.py#L80-L180)
- **Problem & Impact:** `iopdb.py` loops infinitely on empty files (`L182-184`) and non-`ATOM` records (`L284-290`), merges `altLoc` into `resnm` (`L306`), and absorbs trailing solvent/ions in protein mode (`L316-317`). `ioxyz.py:read_mol_xyz` requires 4 columns while `write_mol_xyz` emits 7 columns.
- **Suggested Fix:**
  1. Add EOF checks (`if not line: break`) in `iopdb.py`, slice fixed-width PDB columns (`altLoc = line[16:17]`, `resnm = line[17:20].strip()`), and stop protein-mode absorption on `TER`/solvent `HETATM`.
  2. Update `read_mol_xyz` to accept `len(parts) >= 4` (4-col standard and 7-col extended XYZ) and add `extended: bool = True` to `write_mol_xyz`.
- **Verification:** Characterization tests for empty/header-only/`altLoc`/`TER` PDBs and 4-col/7-col XYZ round-trips.

---

### HYD-025 — Fix `CoarseGrainer` Bead Weight/Mass Corruption, `MartiniMapConverter.from_file`, and `MoleculeMapper` Ordering
- **Severity:** Critical | **Phase:** 2 | **Labels:** `cgmap`, `physics`, `phase-2` | **Dependencies:** `HYD-002`
- **Affected Files:** [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L165-L305), [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L602-L685), [shapes/cgmap/martini_converter.py](../../../shapes/cgmap/martini_converter.py#L100-L115), [shapes/cgmap/molecule_mapper.py](../../../shapes/cgmap/molecule_mapper.py), [tests/CG/tests/test_martini_converter.py](../../../tests/CG/tests/test_martini_converter.py), [tests/CG/tests/test_molecule_mapper.py](../../../tests/CG/tests/test_molecule_mapper.py)
- **Problem & Impact:** `_coarse_grain_molecule` skips `bead_weights` whenever `.itp` bead mass `> 1.0`, then overwrites `bead_mass` with unweighted `bead_mol.getMass()`, corrupting shared-atom bead COMs and `.itp` masses; `coarse_grain_*` mutates caller `water_pars["dmax"]` in place; `isElemCSL`/`isMassElem` have typo names; `MartiniMapConverter.from_file` calls `cls(MartiniMapConverter().parse_map_str(...))` (`TypeError`); `MoleculeMapper.get_bead_names` loses definition order.
- **Suggested Fix:**
  1. Always weight atom contributions by `bead_weights` when computing `bead_mol` COM, and keep explicit `.itp` `bead["mass"]` when `is_mass_itp` is `True`.
  2. Copy `water_pars = dict(water_pars)` before scaling `"dmax"`, and fix attribute typos.
  3. Fix `MartiniMapConverter.from_file` to instantiate `cls()`, invoke `parse_map_str(...)`, and return it; preserve order in `get_bead_names`.
- **Verification:** `uv run pytest -v tests/CG` plus new tests for weighted shared-atom beads with `.itp` masses, `from_file`, and `water_pars` immutability.

---

### Phase 3 — Options, Designs & Library Hygiene

### HYD-026 — Remove `sys.exit()` and Import-Time Global Side Effects from `shapes/`
- **Severity:** High | **Phase:** 3 | **Labels:** `hygiene`, `basics`, `designs`, `cgmap`, `phase-3` | **Dependencies:** None
- **Affected Files:** [shapes/basics/functions.py](../../../shapes/basics/functions.py#L108-L116), [shapes/basics/globals.py](../../../shapes/basics/globals.py#L59), [shapes/basics/utils.py](../../../shapes/basics/utils.py#L51), [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L84-L123), [shapes/designs/protolattice.py](../../../shapes/designs/protolattice.py#L236), [shapes/designs/protoshape.py](../../../shapes/designs/protoshape.py#L111-L1248)
- **Problem & Impact:** 13 `sys.exit()` calls inside `shapes/` terminate Jupyter kernels and library callers; `globals.py:59` resets Python's RNG (`random.seed(127)`) on import; `utils.py:51` globally sets `np.set_printoptions(legacy="1.21")`.
- **Suggested Fix:**
  1. Replace all `sys.exit()` calls inside `shapes/` with `ValueError`/`RuntimeError` and catch them cleanly in CLI `main()` wrappers (`scripts/convert_aa2cg.py`, `scripts/shape.py`, etc.).
  2. Remove top-level `random.seed(127)` and `np.set_printoptions(legacy="1.21")` (using local `with np.printoptions(...)` only if needed for exact formatting, and explicit seeding in tests/CLI where determinism is required).
- **Verification:** AST check verifying 0 `sys.exit` calls in `shapes/`; `uv run pytest -v` and `bench/` acceptance suite pass.

---

### HYD-027 — Fix `shapes/basics/` Bugs (`options.py`, `input.py`, `help.py`, `mendeleyev.py`)
- **Severity:** High | **Phase:** 3 | **Labels:** `basics`, `options`, `cli`, `phase-3` | **Dependencies:** None
- **Affected Files:** [shapes/basics/options.py](../../../shapes/basics/options.py#L513-L523), [shapes/basics/options.py](../../../shapes/basics/options.py#L1100-L1190), [shapes/basics/options.py](../../../shapes/basics/options.py#L1890-L1895), [shapes/basics/input.py](../../../shapes/basics/input.py#L293-L358), [shapes/basics/input.py](../../../shapes/basics/input.py#L513-L526), [shapes/basics/help.py](../../../shapes/basics/help.py#L222), [shapes/basics/mendeleyev.py](../../../shapes/basics/mendeleyev.py#L31-L117), [shapes/basics/mendeleyev.py](../../../shapes/basics/mendeleyev.py#L256-L270)
- **Problem & Impact:** `ShapeOptions.__hash__` hashes lists (`TypeError`); `MoleculeOptions.fracs.setter` mutates caller lists and skips length/monolayer validation; `OptionsSerDes.deserialize` mutates `Defaults.Shape.LAYERS`; `InputParser.parseCLI` checks `len(args.nl)` (raw string length), maps `--dbkinks` to `options.base.dbcis`, and nests protein flags under `if args.inp:`; `help.py:222` references deleted `self.opt_gopt`/`GETOPT`; `Chemistry` omits `'I'` from `enames`/`etable` and `@staticmethod` from `getElement`.
- **Suggested Fix:**
  1. Convert lists to `tuple(...)` in `ShapeOptions.__hash__`, copy lists in `fracs.setter` & `deserialize`, and validate monolayer/length uniformly.
  2. Fix `len(nl) == 1`, target `options.smiles.dbcis`, un-nest protein flags, and remove `opt_gopt` from `help.py:222`.
  3. Add Iodine (`I`) to `Chemistry.enames`/`etable` and `@staticmethod` to `Chemistry.getElement`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/basics tests/shapes_unit_tests/test_inp_pars_to_options.py`.

---

### HYD-028 — Fix `shapes/designs/` Bugs and Eliminate Mutable Default Arguments
- **Severity:** Critical (`protolayer.py`) / High | **Phase:** 3 | **Labels:** `designs`, `smiles`, `hygiene`, `phase-3` | **Dependencies:** None
- **Affected Files:** [shapes/designs/protolayer.py](../../../shapes/designs/protolayer.py#L305-L382), [shapes/designs/protoshape.py](../../../shapes/designs/protoshape.py#L1587-L2054), [shapes/designs/protolattice.py](../../../shapes/designs/protolattice.py#L62-L605), [shapes/designs/smiles.py](../../../shapes/designs/smiles.py#L193-L3922), [shapes/stage/protoatom.py](../../../shapes/stage/protoatom.py#L426), [shapes/stage/protoatomset.py](../../../shapes/stage/protoatomset.py#L816), [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L52), [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L786), [shapes/stage/protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L519)
- **Problem & Impact:** `Layer.make` lacks `if layer_type == 'bilayer':` around leaflet inversion and second `create_monolayer`, turning `'monolayer'` requests into bilayers (`layer_type=None` raises `UnboundLocalError`); `Rod.make`/`makeBlebs` reference non-existent `self.frcl`/`self.dminis_blebs`; `protolattice.py` has `nlat` axis ordering issues; `smiles.py` crashes on `smlnames=None`, missing `"Box"`, trivalent `P`/divalent `S`/`I`/ions, and unbound `vec1` in `genBranch`; 27 mutable defaults (`list` and `Vec3()`) leak state across calls.
- **Suggested Fix:**
  1. Validate `layer_type` and guard the second leaflet in `Layer.make` with `if layer_type == 'bilayer':`.
  2. Initialize `self.frcl`/`self.dminis_blebs` on `Rod`, fix `nlat` indexing, and harden `smlFile.readInSmiles`, `Smiles.getTopology`, and `genBranch`.
  3. Replace all mutable default arguments (`= []`, `= Vec3()`) with `= None` across `shapes/` and `scripts/`.
- **Verification:** `uv run pytest -v tests/shapes_unit_tests/designs` + new `Layer.make("monolayer")`/`Rod`/`Lattice` tests + AST check for 0 mutable defaults.

---

### Phase 4 — `scripts/` Consolidation, Entry-Point Cleanup & Resource Unification

### HYD-029 — Fix `scripts/bash_cli.py` and Broken `gmx-run-for` Entry Point
- **Severity:** High | **Phase:** 4 | **Labels:** `scripts`, `cli`, `gromacs`, `phase-4` | **Dependencies:** `HYD-003`
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L90), [scripts/bash_cli.py](../../../scripts/bash_cli.py#L11-L89)
- **Problem & Impact:** `pyproject.toml:90` points `gmx-run-for` to `gmx_equilibrate`, while `gmx_run_for` calls missing `gmx-run-for.bsh`. `call_script` mutates `sys.argv[0]`, leaks host `sys.argv[1:]` into programmatic `*args` calls, executes `.bsh` without `bash`, and discards non-zero exit codes.
- **Suggested Fix:**
  1. Confirm with maintainer whether `gmx-run-for` should invoke `gmx-equilibrate.bsh` or restore `gmx-run-for.bsh`.
  2. Stop mutating `sys.argv`; use `cli_args = list(args) if args else sys.argv[1:]`, verify `script_path.is_file()`, execute `["bash", str(script_path), *cli_args]`, and return `process.returncode` from every wrapper function.
- **Verification:** Unit tests verifying every wrapper's target `.bsh` exists, non-zero exit codes propagate, and `sys.argv` stays untouched.

---

### HYD-030 — Deduplicate `ana_solvent.py` & `ana_solution.py` and Remove Import-Time `sys.exit()`
- **Severity:** High | **Phase:** 4 | **Labels:** `scripts`, `deduplication`, `phase-4` | **Dependencies:** `HYD-009`
- **Affected Files:** [scripts/ana_solvent.py](../../../scripts/ana_solvent.py#L23-L665), [scripts/ana_solution.py](../../../scripts/ana_solution.py#L24-L1020)
- **Problem & Impact:** Both scripts execute `sys.exit(1)` and print banners at import time if `len(sys.argv) < 2`, pass `"h:"` to `getopt` (breaking `-h`), duplicate ~300–450 lines of GRO parsing (`read_mol_gro`, `read_mol_gro0`, `read_box_gro`, `write_out_gro`), contain bare `except:` (`ana_solvent.py:414,450`), and crash without `-b`, on `natmb == 0` (`ZeroDivisionError`), or with `dinp != '.'` (`ana_solution.py:1013`).
- **Suggested Fix:**
  1. Move banners and CLI parsing inside `main(argv=None)` using `argparse` (preserving all flags).
  2. Extract shared GRO solution/solvent I/O into `scripts/_gro_solution_io.py` with `with open(..., encoding="utf-8")`, explicit `(OSError, ValueError, EOFError)` handling, and `natmb > 0` guards.
  3. Fix optional `-b` and `Path(dinp)` resolution.
- **Verification:** Import test with empty `sys.argv`, `--help` checks, and synthetic GRO unit tests (including `natmb == 0` and `dinp != '.'`).

---

### HYD-031 — Extract Shared DL_MESO/DL_POLY I/O Helper Across 8 `dlm_*.py` Scripts and Fix `--restart`/Format Crashes
- **Severity:** High | **Phase:** 4 | **Labels:** `scripts`, `deduplication`, `dl_meso`, `phase-4` | **Dependencies:** `HYD-009`
- **Affected Files:** [scripts/dlm_ana_density.py](../../../scripts/dlm_ana_density.py), [scripts/dlm_ana_gyration.py](../../../scripts/dlm_ana_gyration.py), [scripts/dlm_ana_solvation.py](../../../scripts/dlm_ana_solvation.py), [scripts/dlm_equilibrate.py](../../../scripts/dlm_equilibrate.py#L792-L1005), [scripts/dlm_production_run.py](../../../scripts/dlm_production_run.py#L925-L1125), [scripts/dlm_solvate.py](../../../scripts/dlm_solvate.py), [scripts/dlm_visualise_dcd.py](../../../scripts/dlm_visualise_dcd.py), [scripts/dlm_visualise_vmd.py](../../../scripts/dlm_visualise_vmd.py)
- **Problem & Impact:** ~500+ lines of `read_config`/`read_field`/`read_history_*`/`read_output_*` are copy-pasted across 8 `dlm_*.py` scripts with unclosed file handles; `dlm_equilibrate.py` and `dlm_production_run.py` unpack 4 values from a 5-tuple on `--restart` (`ValueError`), invert `HISTORY` existence via `not not os.path.isfile(...)`, and crash on `"{0:s}}!".format(...)` when `--dlmeso` is missing.
- **Suggested Fix:**
  1. Extract a shared `scripts/_dlm_io.py` helper (using `with open(...)`, explicit exceptions rather than `sys.exit`, and `numframe == 0` guards) used by all 8 scripts (or route via fixed `shapes/ioports/`).
  2. Fix the `--restart` 5-tuple unpack, `not not` inversion, and `}}!` format strings in `dlm_equilibrate.py` and `dlm_production_run.py`.
- **Verification:** Unit tests for shared DL_MESO readers + mocked `dlm_equilibrate`/`dlm_production_run` `--restart` and missing-binary tests.

---

### HYD-032 — Fix NAMD Bilayer Bugs, Unify NAMD Resource Discovery, and Standardize CLI CWD/File Hygiene
- **Severity:** Critical (`namd_bilayer_*`) / Medium | **Phase:** 4 | **Labels:** `scripts`, `namd`, `cli`, `phase-4` | **Dependencies:** `HYD-007`
- **Affected Files:** [scripts/namd_bilayer_postprocessing.py](../../../scripts/namd_bilayer_postprocessing.py#L68-L111), [scripts/namd_bilayer_calculate_ndens_sld.py](../../../scripts/namd_bilayer_calculate_ndens_sld.py#L504-L518), [scripts/namd_setup_psf.py](../../../scripts/namd_setup_psf.py), [scripts/namd_setup_equil.py](../../../scripts/namd_setup_equil.py), [scripts/namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py), [scripts/namd_solvate.py](../../../scripts/namd_solvate.py), [scripts/convert_aa2cg.py](../../../scripts/convert_aa2cg.py), [scripts/ana_trajectory.py](../../../scripts/ana_trajectory.py), [scripts/shape.py](../../../scripts/shape.py), [scripts/smiles.py](../../../scripts/smiles.py), [scripts/densities.py](../../../scripts/densities.py)
- **Problem & Impact:** `namd_bilayer_postprocessing.py:68` reads `list_atoms[0]` on every loop iteration and appends to `outfile`/`'tmp'`; `namd_bilayer_calculate_ndens_sld.py:505-518` misidentifies ions/protein atoms (`NA`/`CL` vs `CA`/`HG1`/`OS`) depending on 2-letter vs 1-letter `Chemistry.ecsl` matching; NAMD scripts duplicate `toppar`/template lookup; several scripts write `.log` files in CWD on `--help` or fail on Windows `os.rename` when target exists.
- **Suggested Fix:**
  1. Fix `list_atoms[i]` and overwrite `outfile` atomically via in-memory NumPy sums in `namd_bilayer_postprocessing.py`.
  2. Add counter-ions to `Chemistry.ecsl` and resolve `infer_element(atom_name, resname)` using residue/ion context before 1-letter organic element inference (`C, H, N, O, P, S, D`).
  3. Extract `scripts/namd_resources.py` (CWD → packaged `scripts/resources/` → `bench/NAMD/`), parse CLI args before initializing `LogConfiguration` so `--help` creates zero `.log` files, and replace `os.rename` with `os.replace`.
- **Verification:** `uv run pytest -v tests/analysis tests/shapes_unit_tests/test_namd_*.py` + `--help` in empty `tmp_path` CWD across all 42 scripts.

---

### Phase 5 — Performance & Modularity Refactors

### HYD-033 — Decompose Oversized Monolithic Functions and Duplicated Generation Helpers
- **Severity:** Medium | **Phase:** 5 | **Labels:** `modularity`, `maintainability`, `phase-5` | **Dependencies:** `HYD-017`, `HYD-028`, `HYD-030`
- **Affected Files:** [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L670-L1769), [shapes/basics/utils.py](../../../shapes/basics/utils.py#L1472-L1718), [shapes/designs/protolayer.py](../../../shapes/designs/protolayer.py#L551-L721), [shapes/designs/protoshape.py](../../../shapes/designs/protoshape.py#L1753-L2114), [shapes/designs/smiles.py](../../../shapes/designs/smiles.py#L3486-L4490), [scripts/ana_trajectory.py](../../../scripts/ana_trajectory.py#L159-L891), [scripts/ana_lipid_tails.py](../../../scripts/ana_lipid_tails.py#L1002-L1498)
- **Problem & Impact:** Top functions span 354–742 lines (`Densities`, `ana_traj`, `genBranch`, `ana_lipid_order`, `makeBlebs`, `radialDensities`), and `_gen_bilayer`/`_gen_monolayer` plus `estimate_protein_*` duplicate large blocks.
- **Suggested Fix:** Extract cohesive pure helper functions (grid setup, histogram/NSLD accumulation, output emission, shared `_gen_layer` and protein footprint estimator) behind unchanged public APIs.
- **Verification:** Full `uv run pytest -v` and `bench/` acceptance suite match reference outputs within tolerance.

---

### HYD-034 — Vectorize Inner Loops and Stream Large Trajectory / `.gro` Files
- **Severity:** Medium | **Phase:** 5 | **Labels:** `performance`, `memory`, `phase-5` | **Dependencies:** `HYD-020`, `HYD-021`, `HYD-025`
- **Affected Files:** [shapes/stage/protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L847-L855), [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L595-L685), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py), [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L668-L770)
- **Problem & Impact:** `findNeighboursKDT` runs `tree.query_ball_point(..., workers=4)` inside a per-molecule loop; `CoarseGrainer` re-parses element/bead-atom string matches on every molecule of every frame; `DLPHISTORYTrajectory._read_frames` reads large files twice; `Gromacs.rename_residue`/`center_residues` buffer full `.gro` files in RAM.
- **Suggested Fix:**
  1. Call `tree.query_ball_point(vecs[:norg], dmax, ...)` once as a batch query in `findNeighboursKDT`.
  2. Precompile per-species `(atom_indices, weights)` templates in `CoarseGrainer` and stream trajectory frames.
  3. Stream `DLPHISTORYTrajectory._read_frames` in a single pass and rewrite `.gro` files line-by-line via `NamedTemporaryFile` + `os.replace`.
- **Verification:** Numerical equivalence tests and memory/runtime sanity check on multi-frame synthetic trajectories.

---

### Phase 6 — Gradual Lint Uplift & Historical Paths

### HYD-035 — Gradual Ruff, `pydoclint`, and `docformatter` Uplift in `pyproject.toml`
- **Severity:** Low–Medium | **Phase:** 6 | **Labels:** `lint`, `typing`, `docstrings`, `phase-6` | **Dependencies:** `HYD-014`–`HYD-034`
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L213-L292)
- **Problem & Impact:** Legacy subpackages remain excluded from Ruff and `pydoclint`, preventing automated style, annotation, and docstring enforcement.
- **Suggested Fix:**
  1. Move subpackages from `[tool.ruff.lint] exclude` into `[tool.ruff.lint.per-file-ignores]` one subpackage at a time in priority order: `tests/CG/**` & `tests/shapes_unit_tests/**` → `shapes/models/**` & `shapes/cgmap/**` → `shapes/ioports/**` → `shapes/basics/**` → `shapes/stage/**` & `shapes/designs/**` → `scripts/**`.
  2. Burn down ignores category-by-category and align NumPy docstrings (`pydoclint`, `docformatter` 82-char wrap).
- **Verification:** `uv run ruff check .`, `uv run pydoclint <uplifted>`, `uv run docformatter --check <uplifted>`, and `uv run pytest -v`.

---

### HYD-036 — Maintainer Decision on 4 Preserved Historical / Unreachable Algorithmic Paths
- **Severity:** Informational (`AGENTS.md` policy) | **Phase:** 6 | **Labels:** `policy`, `cleanup`, `needs-approval`, `phase-6` | **Dependencies:** None
- **Affected Files:** [shapes/designs/protolayer.py](../../../shapes/designs/protolayer.py#L501-L548), [shapes/designs/smiles.py](../../../shapes/designs/smiles.py#L1446-L1591), [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L1002-L1536), [shapes/stage/protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L583-L702)
- **Problem & Impact:** Four self-consistent historical algorithmic paths are currently unreachable/unreferenced (`create_monolayer` single-molecule `else:` branch, `_parseRings0`, `guessBondsFromDistances`/`guessBondsFromAtomNames`/`assignBonds`, and `imagesVecs3`). Per `AGENTS.md`, they must **not** be deleted without explicit user approval.
- **Suggested Fix:**
  1. Present each path's purpose and reachability to the maintainer for an explicit keep-and-document vs. remove decision.
  2. Only after written maintainer approval, either document their intended use or remove them in a dedicated PR.
- **Verification:** Maintainer sign-off recorded in PR/ADR; if removed, `uv run pytest -v` and `bench/` pass.
