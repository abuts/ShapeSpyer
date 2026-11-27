# Combined Improved Refactoring Plan & Issue Ticket Backlog (`ShapeSpyer`)

> **Read-only audit on branch `10_refactoring` (`HEAD = 1f4c32c6`, date `2026-12-18`).** No repository source files were modified.  
> **Live verification executed:** `uv run --no-sync ruff check .`, `uv run --no-sync pydoclint shapes/project`, `uv run --no-sync pytest -q`, plus AST, import-graph, portability, and source inspections against [010_Gemini4_Hydrogen_Refactoring_plan.md](010_Gemini4_Hydrogen_Refactoring_plan.md).

---

## Part 1 — Critical Review & Reconciliation of the Hydrogen Plan vs. Current `HEAD`

### 1.1 Key Discovery: Commit `247caf4a` Already Landed a Major Subset of the Hydrogen Plan

Inspection of `git log` shows that [010_Gemini4_Hydrogen_Refactoring_plan.md](010_Gemini4_Hydrogen_Refactoring_plan.md) was produced **before** commit `247caf4a` (*"Gemini Neon modified repository, changed according to the Neon-generated modification plan"*, 83 files changed, `+3,012 / -3,911` lines). Executing the Hydrogen plan as written would waste effort on already-fixed bugs while missing **live CI/local regressions**, **residual half-fixes from `247caf4a`**, and **deeper architectural issues**.

**Verified already resolved in `247caf4a` (do not redo; keep regression tests):**
- `Vec3.vecProd`, `Vec3.getMatrixAligningTo` (proper `det = +1` 180° rotation + zero-norm guard), and `Vec3.cosAngleFrom` clamping in [protovector.py](../../../shapes/stage/protovector.py#L324-L430).
- `AtomSet.addItem` / `popItem` incremental COM weighting in [protoatomset.py](../../../shapes/stage/protoatomset.py#L299-L369).
- `Molecule.alignBoneToOX` coordinate writeback and `det = +1` XZ flattening in [protomolecule.py](../../../shapes/stage/protomolecule.py#L708-L786), plus `setSmilesTopology` `banums` indexing ([L2472-L2488](../../../shapes/stage/protomolecule.py#L2472-L2488)).
- `MoleculeSet.findNeighboursKDT` batched `query_ball_point` ([protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L833)).
- `Layer.make` `layer_type` guard ([protolayer.py](../../../shapes/designs/protolayer.py#L273-L294)), `CoarseGrainer._compiled_bead_plans` & `.itp` weight/mass fix ([coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L585-L700)), `HISTORY` 4 KB header probe ([iotraj.py](../../../shapes/ioports/iotraj.py#L186)), `namd_bilayer_postprocessing.py` loop index fix ([namd_bilayer_postprocessing.py](../../../scripts/namd_bilayer_postprocessing.py#L65-L70)), `namd_setup_from_apl.py` `${REPO_ROOT}` serialization ([namd_setup_from_apl.py](../../../scripts/namd_setup_from_apl.py#L108-L110)), `namd_resources.py` extraction, `_dlm_io.py` extraction for 7 of 9 `dlm_*.py` scripts, `shell=True` removal (now 0 occurrences across `shapes/` and `scripts/`), `random.seed(127)` removal from `globals.py`, and initial `shapes/project/` path-containment/concurrency fixes (`staging.py` `atexit.unregister`, `decoder.decode(b"", final=True)`, `SystemExit`; `layers.py` `_next_item_name`; `sample_model.py` `Salt` guard; `verify_baselines.py` portability check).

### 1.2 Live Baseline Failures & Gaps Missed by the Hydrogen Plan

| Finding | Live Evidence on `10_refactoring` | Hydrogen Plan Status |
| :--- | :--- | :--- |
| **`uv run ruff check .` fails locally (81 errors)** | [pyproject.toml](../../../pyproject.toml#L218) excludes `"docs/**"` instead of `"documentation/**"`, so `documentation/user_doc/conf*.py` fail Ruff (`47 E265`, `10 E261`, `10 E262`, `3 A001`, `3 I001`, `3 INP001`, `3 UP009`, `1 E501`, `1 W505`). CI's sparse checkout hides this. | Missed (`ruff` wasn't available). |
| **`uv run pydoclint shapes/project` fails (13 errors)** | 13 `DOC105`/`DOC501`/`DOC502`/`DOC503` violations across 6 files in `shapes/project/`. | Missed (assumed clean). |
| **`uv run pytest` fails 5 tests without `--extra protein`** | All 5 failures in [test_namd_prepare_protein.py](../../../tests/shapes_unit_tests/test_namd_prepare_protein.py) lack `pytest.importorskip`; [namd_prepare_protein.py](../../../scripts/namd_prepare_protein.py#L134-L141) imports `pdbfixer` before validating input/output collision. | Missed. |
| **Circular package dependency in `shapes.basics`** | `shapes.basics` ↔ `{shapes.stage, shapes.ioports, shapes.designs}` caused exclusively by [shapes/basics/utils.py](../../../shapes/basics/utils.py) acting as an orchestrator inside the foundation layer. | Missed. |
| **Stale CI audit target & 9 untested CLI entry points** | Repo migrated to [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L158-L191) (leaving stale `.gitlab-ci.yml`), and `ci.yml` misses **9 of 42** `[project.scripts]` entries. | Audited `.gitlab-ci.yml` only. |
| **Stale Ruff status in `pyproject.toml`** | `shapes/models/**`, `shapes/cgmap/**`, `tests/shapes_unit_tests/**`, and `shapes/basics/options.py` are **already** in `per-file-ignores` (0 diagnostics under current ignores). Remaining excluded debt: `designs` (1,248), `stage` (1,790), `ioports` (2,214), `basics` (3,271), `scripts` (9,646). | Treated those packages as still in `exclude`. |
| **Misdiagnosed `dens_range` order** | [options.py](../../../shapes/basics/options.py#L1035-L1041) returns `[rmax, 0.0, dbin]` for 1–2 values, so naively flipping `rgrid[0]`/`rgrid[1]` in `utils.py` would **break** 1- and 2-value `-r` flags. | Claimed a simple swap. |
| **Tracked developer-path leaks (`AGENTS.md` violation)** | Real user paths exist in tracked `scripts/dlm_atoms2beads.py` (developer `/home/<user>` path), `documentation/dev_docs/adr/010_Gemini4_Hydrogen_Refactoring_plan.md` (Windows absolute file-URI developer paths), `documentation/user_doc/example-*.rst` (developer `/home/<user>` paths), and 4 `examples/**/*.ipynb` (developer `/home/<user>` paths). | Missed. |
| **Residual bugs left open after `247caf4a`** | Missing `scripts/gmx-run-for.bsh` + dropped exit codes & `sys.argv` leakage in `bash_cli.py`; `ioxyz.py` 4-col vs 7-col mismatch; `generate_densities` `mset` loop / `dfout.replace` / `TIP3` divisor bug; `radialDensities` 2-letter elements & OOB init count; `CoarseGrainer` `sys.exit` + `water_pars` mutation + silent disk write; `item.py` broad `_import_class`; `staging.py` raw host-path logging + `-maxwarn 4`; `analysis.py` eager `ForceField.load`; 22 mutable defaults; 2 bare `except:` in `ana_solvent.py`; `ana_solvent`/`ana_solution` duplication; `dlm_solvate.py` not migrated to `_dlm_io.py`; `_dlm_io.py` swallowing `OSError` and calling `sys.exit`; `models/topology.py` still separate from `ioports/iotop.py`; `ana_sans.py` missing validation & `residue=None` crash. | Partly listed, partly new. |

---

## Part 2 — Combined Improved Phased Refactoring Plan

Each phase is scoped to be independently mergeable into `develop`, preserve all external simulation engine formats (GROMACS, NAMD, DL_MESO, DL_POLY) and CLI contracts, and pass clear verification gates.

### Phase 0 — Green Baseline, CI/Metadata Hygiene & Artifact Portability (Immediate)
**Goal:** Restore a 100% green local & CI baseline before structural refactors.
- **Tickets:** `REF-001` through `REF-006`.
- Fix `pyproject.toml` Ruff `"docs/**"` → `"documentation/**"` exclusion, contradictory `"DOC501"`/`"DOC"` & unused `"ERA"`, and stale GitLab URLs / author typo (`REF-001`).
- Resolve all 13 `pydoclint` failures in `shapes/project/` (`REF-002`).
- Make optional `protein` extra tests skip cleanly when `openmm`/`pdbfixer` are absent, and validate input/output path safety before importing `pdbfixer` (`REF-003`).
- Derive `.github/workflows/ci.yml` CLI `--help` smoke checks dynamically from `pyproject.toml` `[project.scripts]` (closing the 9-script gap) and retire/archive stale `.gitlab-ci.yml` (`REF-004`).
- Eliminate developer-specific absolute paths in tracked code, docs, and notebooks per `AGENTS.md` (`REF-005`).
- Fix `scripts/bash_cli.py` exit-code propagation, `sys.argv` isolation, and broken `gmx-run-for` entry point (`REF-006`).
- **Exit gate:** `uv run ruff check .`, `uv run pydoclint shapes/project`, and `uv run pytest -q` (both with and without `--extra protein`) all exit 0; all 42 `[project.scripts]` pass `--help`.

### Phase 1 — Architectural Decoupling & Remaining Core Correctness (`shapes/basics`, `stage`, `ioports`, `cgmap`)
**Goal:** Break the core package dependency cycle and eliminate all remaining verified math, I/O, and library-hygiene defects.
- **Tickets:** `REF-007` through `REF-013`.
- Break the `shapes.basics` ↔ `{designs, ioports, stage}` circular dependency by extracting `Generator`, `ReaderHandler`, `WriterHandler`, `StructurePlacer` into `shapes/workflow/` (keeping thin re-export shims in `shapes/basics/utils.py` for full backward compatibility) (`REF-007`).
- Remove import-time `np.set_printoptions(legacy="1.21")` from `shapes/basics/utils.py` (`REF-008`).
- Fix `Generator.generate_densities` (`dens_range` explicit contract, `mset` species filter, `dfout` reassignment, `len(molsys.items) - 1` divisor, non-mutating `density.names`) and `MolecularSystem.radialDensities` (2-letter elements via `Chemistry.getElement`, OOB initial count) (`REF-009`).
- Fix `shapes/ioports/ioxyz.py` read/write column mismatch (`REF-010`).
- Remove `sys.exit()`, silent `*_cgmap.json` writes in `__init__`, and `water_pars` in-place mutation from `CoarseGrainer` (`REF-011`).
- Eliminate all 22 remaining mutable default arguments (`List`, `Vec3()`) across `shapes/stage/` and `scripts/` (`REF-012`).
- Audit & fix remaining `iopdb.py` `altLoc` / protein-mode boundary edge cases (`REF-013`).
- **Exit gate:** All unit tests and `bench/` acceptance suite pass with zero unintended baseline diffs.

### Phase 2 — Security, Portability & Lifecycle Hardening (`shapes/project/`)
**Goal:** Close residual hardening gaps in the modern `shapes/project/` API.
- **Tickets:** `REF-014` through `REF-018`.
- Tighten `BaseItem._import_class` to validate `isinstance(obj, type)` and restrict to an explicit allowlist of serializable types/modules rather than all of `builtins` and `shapes.*` (`REF-014`).
- Sanitize host absolute paths in `Job.run_program` logged command lines so persisted asset `.log` files are portable (`REF-015`).
- Replace hardcoded `"-maxwarn", "4"` in `Gromacs.grompp` with an explicit configurable parameter (defaulting safely) (`REF-016`).
- Defer network-triggering `ForceField.load("CHARMM36")` out of `Equilibration.__init__` so offline construction/deserialization never fails or hits the network (`REF-017`).
- Stream large `.gro` rewrites in `Gromacs.rename_residue` / `center_residues` (`REF-018`).
- **Exit gate:** `uv run pytest -v tests/shapes_unit_tests/project`, `uv run ruff check shapes/project`, `uv run pydoclint shapes/project`.

### Phase 3 — Unified I/O & CLI Script Consolidation (`scripts/`, `shapes/models/`, `shapes/ioports/`)
**Goal:** Eliminate duplicate I/O stacks and copy-pasted analysis scripts; standardize CLI hygiene.
- **Tickets:** `REF-019` through `REF-023`.
- Deduplicate `scripts/ana_solvent.py` and `scripts/ana_solution.py` (~450 lines of `read_mol_gro`/`read_mol_gro0`/`read_box_gro`/`write_out_gro`), removing the last 2 bare `except:` blocks and `ZeroDivisionError` (`REF-019`).
- Harden `scripts/_dlm_io.py` (stop swallowing `OSError`, remove `sys.exit`, guard `numframe == 0`), migrate `scripts/dlm_solvate.py`, and plan convergence onto `shapes/ioports/` (`REF-020`).
- Consolidate `shapes/models/topology.py` (`parse_itp_file`, `parse_psf_file`) onto `shapes/ioports/iotop.py` while keeping `models.topology` functions as thin compatibility wrappers (`REF-021`).
- Harden `scripts/ana_sans.py` (`atom.residue is None`, `--qgrid` validation, shared topology-mass helper with `shapes/project/species.py`, portable JSON output) (`REF-022`).
- Standardize `LogConfiguration` & script CLI entry points so `--help` never initializes file handlers or touches CWD (`REF-023`).
- **Exit gate:** All 42 CLI `--help` checks succeed cleanly with zero stray files created in CWD; `tests/analysis/` and NAMD/CG/unit tests pass.

### Phase 4 — Monolith Decomposition & Memory/Performance Optimization
**Goal:** Break down the largest monolithic functions (`340–742` lines) into cohesive, testable pure functions and eliminate unnecessary whole-trajectory RAM buffering.
- **Tickets:** `REF-024` through `REF-026`.
- Decompose `MolecularSystem.Densities` (742 L) and `radialDensities` (330 L) into shared grid/binning/NSLD helpers (`REF-024`).
- Decompose top legacy monoliths incrementally: `smiles.py` (`genBranch` 605 L, `getMolecule` 397 L, `getTopology` 338 L), `ana_trajectory.py` (`ana_traj` 500 L), `ana_lipid_tails.py` (`ana_lipid_order` 497 L, `main` 380 L), `iopdb.py`/`iogro.py` (`readInMols` 444/403 L), `protomolecule.py` (`setSmilesTopology` 395 L), `protoshape.py` (`makeBlebs` 362 L), `namd_setup_psf.py` (`write_psf` 343 L), and `dlm_*.py` `main()` functions (`REF-025`).
- Stream CG trajectory frames in `CoarseGrainer.coarse_grain_trajectory` and avoid double-pass full-file reads in `DLPHISTORYTrajectory._read_frames` (`REF-026`).
- **Exit gate:** Numerical equivalence against `bench/` and `tests/analysis/baseline/` within existing tolerances.

### Phase 5 — Test Coverage Expansion for Untested Core & Script Modules
**Goal:** Close zero-coverage blind spots across `shapes/ioports/` and `scripts/`.
- **Tickets:** `REF-027`.
- Add focused unit/characterization tests (using `tmp_path` and synthetic minimal fixtures) for the **6 untested `shapes/ioports/` modules** (`ioconfig`, `iodcd`, `iofield`, `iofiles`, `iogro`, `iohistory`) and **11 untested `scripts/*.py` modules** (`ana_sans`, `convert_aa2cg`, and all 9 `dlm_*.py` scripts).

### Phase 6 — Gradual Ruff & Docstring Uplift (`pyproject.toml` + ADR-0004) & Historical Path Disposition
**Goal:** Systematically burn down lint/docstring debt without disruptive repo-wide rewrites, and obtain explicit approval on historical unreachable paths.
- **Tickets:** `REF-028` and `REF-029`.
- Burn down `[tool.ruff.lint.per-file-ignores]` in `shapes/models`, `shapes/cgmap`, `tests/shapes_unit_tests`, then promote excluded directories in order of lowest debt first: `shapes/designs` (1,248) → `shapes/stage` (1,790) → `shapes/ioports` (2,214) → `shapes/basics` (3,271) → `scripts` (9,646), aligning docstrings with [0004-follow-best-coding-practice.md](0004-follow-best-coding-practice.md) and `pydoclint` (`REF-028`).
- Review and obtain explicit user approval on the 4 preserved historical/unreachable algorithmic paths per `AGENTS.md` (`REF-029`).

---

## Part 3 — Complete Issue Ticket Backlog with Suggested Solutions

---

### Phase 0 Tickets

#### `REF-001` — Fix Broken `uv run ruff check .` (`docs/**` vs `documentation/**`) & `pyproject.toml` Hygiene
- **Severity:** High (blocks local linting) | **Phase:** 0
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L9), [pyproject.toml](../../../pyproject.toml#L58-L59), [pyproject.toml](../../../pyproject.toml#L208), [pyproject.toml](../../../pyproject.toml#L218), [pyproject.toml](../../../pyproject.toml#L243), [pyproject.toml](../../../pyproject.toml#L279-L282), [pyproject.toml](../../../pyproject.toml#L301), [documentation/user_doc/conf.py](../../user_doc/conf.py)
- **Problem & Impact:** After docs moved to `documentation/`, `pyproject.toml` still excludes `"docs/**"` (`L218`, `L279`). Running `uv run ruff check .` locally fails with **81 errors** across `documentation/user_doc/conf.py`, `conf-markdown.py`, and `conf-org.py`. Additionally, `"DOC501"` is selected (`L208`) then immediately overridden by `"DOC"` in `ignore` (`L243`); `"ERA"` is ignored in `shapes/cgmap/**` (`L301`) though not selected; `[project.urls]` (`L58-59`) still points to GitLab; and line 9 spells `"Michael Seatom"` instead of `"Michael Seaton"`.
- **Suggested Solution:**
  1. Replace `"docs/**"` with `"documentation/**"` in `[tool.ruff.lint].exclude` (or clean `documentation/user_doc/conf.py` and keep `conf-markdown.py`/`conf-org.py` excluded, adding `"documentation/**"` to `per-file-ignores` with `["A001", "INP001", "T201"]` for Sphinx `copyright`).
  2. Remove the dead `"DOC501"` from `select` (since `pydoclint` owns `DOC` rules) and unused `"ERA"` from `shapes/cgmap/**` `per-file-ignores`.
  3. Confirm with maintainer whether `[project.urls]` should point to GitHub and fix `"Michael Seaton"` typo.
- **Verification:** `uv run ruff check .` exits `0` on a full checkout.

#### `REF-002` — Fix 13 `pydoclint` Violations in `shapes/project/`
- **Severity:** High (breaks documented `pydoclint` quality gate) | **Phase:** 0
- **Affected Files:** [analysis.py](../../../shapes/project/analysis.py#L291-L375), [analysis.py](../../../shapes/project/analysis.py#L764-L776), [item.py](../../../shapes/project/base/item.py#L73), [manager.py](../../../shapes/project/files/manager.py#L332), [staging.py](../../../shapes/project/files/staging.py#L272), [sample_model.py](../../../shapes/project/sample_model.py#L367), [species.py](../../../shapes/project/species.py#L61-L145), [structure.py](../../../shapes/project/structure.py#L70)
- **Problem & Impact:** `uv run pydoclint shapes/project` currently reports 13 errors: `DOC503`/`DOC501` where `except BaseException: ... raise` blocks exist (`analysis.py:291`, `staging.py:272`, `sample_model.py:367`, `structure.py:70`), `DOC105` on `SansCurve.plot` (`ax: "Axes | None" = None` vs `ax : Axes | None, default=None`), and `DOC502` where delegated helpers raise `ValueError` (`item.py:73`, `manager.py:332`, `species.py:61,85,101,125`).
- **Suggested Solution:**
  1. For `SansCurve.plot` (`analysis.py:764`), add `from __future__ import annotations` (or type-checking guard) so `ax: Axes | None = None` matches the NumPy docstring without string-quoting mismatch.
  2. For `BaseException` cleanup re-raises (`Equilibration.run`, `Job.call_in_child`, `SampleModel.assemble`, `Structure.assemble`), either document `BaseException` in `Raises` (matching `Job.run_program` at [staging.py:229](../../../shapes/project/files/staging.py#L229)) or set `skip-checking-raises = false` with `should-document-private-class-attributes = false` and add `BaseException` consistently.
  3. For `DOC502` on methods whose documented `ValueError` is raised by a helper (`species.py`, `item.py`, `manager.py`), either configure `allow-init-docstring` / `check-return-types` appropriately or move delegated raise notes to `Notes` (or add `# noqa: DOC502` with brief justification) so `pydoclint` passes cleanly and can be added to CI.
- **Verification:** `uv run pydoclint shapes/project` exits `0`; optionally add `uv run pydoclint shapes/project` to [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L246).

#### `REF-003` — Guard Optional `protein` Extra in `test_namd_prepare_protein.py` & Validate Paths Before Imports
- **Severity:** High (5 `pytest` failures on standard `uv sync`) | **Phase:** 0
- **Affected Files:** [namd_prepare_protein.py](../../../scripts/namd_prepare_protein.py#L125-L153), [test_namd_prepare_protein.py](../../../tests/shapes_unit_tests/test_namd_prepare_protein.py#L155-L245)
- **Problem & Impact:** Running `uv run pytest` without `--extra protein` fails 5 tests with `ModuleNotFoundError: No module named 'openmm'` / `'pdbfixer'`. In `prepare_protein()`, `from pdbfixer import PDBFixer` runs *before* checking `input_path == output_path`, `output_path.exists()`, and `not input_path.is_file()`.
- **Suggested Solution:**
  1. In [namd_prepare_protein.py](../../../scripts/namd_prepare_protein.py#L132-L152), move all `Path` validation (`input_path == output_path`, `output_path.exists()`, `not input_path.is_file()`) *above* `from pdbfixer import PDBFixer` / `from openmm.app import PDBFile`, and raise a clear `ImportError("Protein preparation requires the optional 'protein' extra: uv sync --extra protein")` if missing.
  2. In [test_namd_prepare_protein.py](../../../tests/shapes_unit_tests/test_namd_prepare_protein.py), guard the OpenMM/PDBFixer-dependent tests with `pytest.importorskip("openmm")` and `pytest.importorskip("pdbfixer")`, leaving `test_prepare_protein_rejects_input_overwrite` runnable even without the optional extra.
- **Verification:** `uv run pytest -q` passes with 0 failures both with `uv sync` (4 skipped) and with `uv sync --extra protein` (all 5 passed).

#### `REF-004` — Dynamically Cover All 42 CLI Entry Points in GitHub Actions & Retire Stale `.gitlab-ci.yml`
- **Severity:** Medium | **Phase:** 0
- **Affected Files:** [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L151-L202), [.gitlab-ci.yml](../../../.gitlab-ci.yml)
- **Problem & Impact:** `ci.yml` hardcodes 32 `CLI_TOOLS` (+ `shape` = 33), leaving **9** declared entry points completely unchecked by the heartbeat: `ana-lipid-tails`, `ana-sans`, `ana-trajectory`, `gmx-ana-gyration-pieces`, `gmx-ana-maxclust-for`, `gmx-posres-gro`, `namd-dspc-monolayer-groupdens`, `namd-prepare-protein`, and `namd-setup-from-apl`. Meanwhile `.gitlab-ci.yml` still lingers and drifts out of sync.
- **Suggested Solution:**
  1. In [.github/workflows/ci.yml](../../../.github/workflows/ci.yml#L154-L202), replace the hardcoded `CLI_TOOLS` array with a 3-line Python snippet using `tomllib` (`pyproject.toml` `[project.scripts]`) to iterate over every declared console script dynamically. (Note: `namd-prepare-protein --help` uses `argparse` before importing `pdbfixer`, so it works even without `--extra protein`.)
  2. Add `uv run pydoclint shapes/project` to the `pytest` job after `REF-002` lands.
  3. Confirm with maintainer whether `.gitlab-ci.yml` is still used by any GitLab mirror; if not, remove it in a separate commit.
- **Verification:** Run the exact Python loop locally against all 42 entry points; verify exit code `0`.

#### `REF-005` — Remove Developer-Specific Absolute Path Leaks in Committed Files (`AGENTS.md` Policy)
- **Severity:** High (release-blocking portability/privacy defect per `AGENTS.md`) | **Phase:** 0
- **Affected Files:** [scripts/dlm_atoms2beads.py](../../../scripts/dlm_atoms2beads.py#L86), [010_Gemini4_Hydrogen_Refactoring_plan.md](010_Gemini4_Hydrogen_Refactoring_plan.md), [example-dopc-etoh-gmx.rst](../../user_doc/example-dopc-etoh-gmx.rst), [example-lips-ves-gmx.rst](../../user_doc/example-lips-ves-gmx.rst), [DPD_SDS_Ball_Tutorial_1w.ipynb](../../../examples/DPD_SDS_Ball/DPD_SDS_Ball_Tutorial_1w.ipynb), [DPD_SDS_Ball_Tutorial_2w.ipynb](../../../examples/DPD_SDS_Ball/DPD_SDS_Ball_Tutorial_2w.ipynb), [GMX_DOPC_ETOH_Tutorial.ipynb](../../../examples/GMX_DOPC_ETOH/GMX_DOPC_ETOH_Tutorial.ipynb), [GMX_SDS_Ball_Tutorial_1w.ipynb](../../../examples/GMX_SDS_Ball/GMX_SDS_Ball_Tutorial_1w.ipynb)
- **Problem & Impact:** Tracked files contain real developer home directories and usernames (`/home/<user>` paths and Windows developer `file://` absolute paths). Note also that `documentation/010_Gemini4_Hydrogen_Refactoring_plan.md` (currently untracked) contains Windows absolute `file://` links and must be sanitized before any commit.
- **Suggested Solution:**
  1. Remove the commented developer `sys.path.insert` line (`/home/<user>/Codes/shapespyer`) in [dlm_atoms2beads.py:86](../../../scripts/dlm_atoms2beads.py#L86).
  2. Rewrite Windows absolute `file://` links in [010_Gemini4_Hydrogen_Refactoring_plan.md](010_Gemini4_Hydrogen_Refactoring_plan.md) to repository-relative paths.
  3. Replace developer `/home/<user>` paths in RST examples and tutorial `.ipynb` stored outputs/cells with generic placeholders (`/home/user` or `${SHAPESPYER_ROOT}`).
  4. Add a lightweight portability test scanning tracked source/doc/manifest files (excluding `audit/` historical reports and explicit synthetic test fixtures) for real user-path patterns.
- **Verification:** Re-run regex portability scan across `git ls-files`; 0 unapproved hits outside `audit/` and `test_baselines_portability.py`.

#### `REF-006` — Fix `scripts/bash_cli.py` Missing `gmx-run-for.bsh`, Dropped Exit Codes, and `sys.argv` Leakage
- **Severity:** High (broken CLI entry point & silent failure masking) | **Phase:** 0
- **Affected Files:** [scripts/bash_cli.py](../../../scripts/bash_cli.py#L11-L86), [pyproject.toml](../../../pyproject.toml#L90)
- **Problem & Impact:**
  1. `gmx-run-for` invokes `call_script("gmx-run-for.bsh", *args)`, but `scripts/gmx-run-for.bsh` **does not exist** (only 14 `.bsh` files exist in `scripts/`).
  2. All 15 wrapper functions (`L43-L86`) call `call_script(...)` without returning or passing the return code to `sys.exit(...)`, so failed bash runs exit with status `0`!
  3. `call_script` unconditionally prepends `sys.argv[1:]` *even when explicit `*args` are passed programmatically* (e.g., from notebooks or tests), leaking host process flags into the bash script.
- **Suggested Solution:**
  1. Verify whether `gmx-run-for` should map to an existing script (e.g., `gmx-equilibrate.bsh`), restore a missing `gmx-run-for.bsh`, or deprecate/remove the broken `[project.scripts]` entry (with user confirmation).
  2. Update `call_script(script_name, *args, argv=None, cwd=None)`: when `args` are explicitly supplied (or `argv` is provided), do **not** read `sys.argv[1:]`; only fall back to `sys.argv[1:]` when invoked as a console entry point with no explicit args.
  3. Add a helper `_run_entrypoint(script_name, *args)` that returns `call_script(...)` (so Python console scripts propagate non-zero exit codes via PEP 517 / `sys.exit(rc)`).
  4. Validate `Path(script_path).is_file()` before `Popen` and raise `FileNotFoundError` (or return non-zero with a clear error message).
- **Verification:** Expand [test_bash_cli.py](../../../tests/shapes_unit_tests/test_bash_cli.py) to verify every wrapper's target `.bsh` file exists on disk, non-zero exit codes propagate, and explicit `*args` do not inherit `sys.argv[1:]`.

---

### Phase 1 Tickets

#### `REF-007` — Break the `shapes.basics` ↔ `{stage, ioports, designs}` Circular Package Dependency
- **Severity:** High (core architectural defect) | **Phase:** 1
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py), [01_shapespyer_architecture_diagrams.md](../add/01_shapespyer_architecture_diagrams.md#L19)
- **Problem & Impact:** Static import-graph analysis confirms 3 bidirectional package cycles (`shapes.basics <-> shapes.stage`, `shapes.basics <-> shapes.ioports`, `shapes.basics <-> shapes.designs`), all caused by a single 2,375-line file: `shapes/basics/utils.py`. Because `basics` is the foundation layer (`defaults`, `globals`, `mendeleyev`, `options`, `input`, `functions`), hosting top-level workflow orchestrators (`Generator`, `ReaderHandler`, `WriterHandler`, `StructurePlacer`) inside `basics` makes lower-level layers impossible to import cleanly without risking circular import bugs.
- **Suggested Solution:**
  1. Extract `LogConfiguration` into `shapes/basics/logging_config.py` (pure stdlib, zero upward dependencies).
  2. Extract `ReaderHandler`, `WriterHandler`, `StructurePlacer`, and `Generator` into a dedicated higher-level subpackage `shapes/workflow/` (e.g., `shapes/workflow/io_handlers.py`, `shapes/workflow/placer.py`, `shapes/workflow/generator.py`) that depends unidirectionally on `basics`, `stage`, `ioports`, and `designs`.
  3. Keep thin backward-compatible re-exports (`from shapes.workflow.generator import Generator`, etc.) in `shapes/basics/utils.py` (or lazy `__getattr__`) so existing external callers, notebooks, and scripts continue working unchanged while internal packages (`scripts/`, `shapes/project/`) import from `shapes.workflow` and `shapes.basics.logging_config`.
  4. Update [01_shapespyer_architecture_diagrams.md](../add/01_shapespyer_architecture_diagrams.md) and [01_extending_shapes_basics_module.md](../smg/01_extending_shapes_basics_module.md).
- **Verification:** Add an import-graph DAG test asserting zero inter-subpackage cycles under `shapes/` (excluding the deprecated shim module) + `uv run pytest -v` + `bench/` acceptance tests.

#### `REF-008` — Remove Import-Time `np.set_printoptions(legacy="1.21")` Side Effect
- **Severity:** Medium | **Phase:** 1
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py#L51)
- **Problem & Impact:** Importing `shapes.basics.utils` globally mutates NumPy's print formatting for the entire Python process (affecting downstream users, Jupyter notebooks, and `pytest` assertions in unrelated code).
- **Suggested Solution:** Delete top-level `np.set_printoptions(legacy="1.21")`. Where legacy formatting is needed for exact string/benchmark output (if any), use `with np.printoptions(legacy="1.21"):` locally or explicit `f"{float(val):.4f}"` formatting.
- **Verification:** `uv run pytest -v` and `bench/` acceptance tests; verify `np.get_printoptions()["legacy"]` is unchanged after `import shapes.basics.utils`.

#### `REF-009` — Fix Remaining Scientific & State Bugs in `Generator.generate_densities` and `MolecularSystem.radialDensities`
- **Severity:** Critical (silent scientific corruption) | **Phase:** 1
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py#L1886-L2128), [shapes/basics/options.py](../../../shapes/basics/options.py#L1035-L1041), [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L1543-L1560)
- **Problem & Impact:**
  1. `utils.py:2042-2061`: Iterates `molsys.items[:-1]` (`N-1` sets) when last residue is `"TIP3"`, then divides `rcog_pbc` by `float(len(molsys.items))` (`N`, off-by-one!) — and hardcodes `"TIP3"` instead of solvent detection.
  2. `utils.py:2099, 2112`: `self.opts.density.names.remove("msys")` / `.remove("mset")` mutates options in-place (breaking repeated calls).
  3. `utils.py:2113-2123`: `for molset in molsys.items:` passes `clist=self.opts.molecule.resnames` (the entire system) on every iteration, recomputing full-system densities `N` times under per-species filenames!
  4. `utils.py:2127`: `self.writer_handler.dfout.replace(".gro", "_PBCmols.gro")` discards the returned string (output overwrites original filename).
  5. `options.py:1035-1041` + `utils.py:2102-2103`: `dens_range` returns `[rmax, 0.0, dbin]` for 1–2 inputs, making the 3-value order (`[rmax, rmin, dbin]` vs `[rmin, rmax, dbin]`) error-prone and undocumented.
  6. `protomolecularsystem.py:1544-1559`: `radialDensities` uses `aname[0]` (corrupting 2-letter elements like `Na`, `Cl`, `Ca`, `Mg`, `Br`) and initializes `halst.append([[elem, 1], np.zeros(nbins)])` with count `1` even when `ibin` is out of bounds (`not (-1 < ibin < nbins)`).
- **Suggested Solution:**
  1. In `generate_densities`: work on a local copy `density_names = list(self.opts.density.names)`; pass `clist=[molset.name]` in the `mset` loop; fix divisor to `len(molsys.items[:-1])` (guarding `> 0`); assign `self.writer_handler.dfout = self.writer_handler.dfout.replace(".gro", "_PBCmols.gro")`.
  2. Introduce a `DensityGrid(rmin: float, rmax: float, dbin: float)` helper/property on `ShapeOptions` that preserves 1/2-value CLI compatibility (`-r rmax` and `-r rmax,dbin`) while explicitly normalizing `rmin < rmax` for 3-value input.
  3. In `radialDensities`: resolve element symbols via `Chemistry.getElement(aname) or aname[0]`, and initialize new histogram entry counts to `0`, incrementing only when `0 <= ibin < nbins`.
- **Verification:** Add unit tests covering 1/2/3-value `dens_range`, `mset` per-species isolation, `TIP3` COG divisor, `dfout` suffix, 2-letter elements (`NA`, `CL`), and out-of-range atoms. Check `bench/` for any baseline impact before updating references.

#### `REF-010` — Fix `shapes/ioports/ioxyz.py` Read/Write Column Mismatch
- **Severity:** High (written XYZ files cannot be read back) | **Phase:** 1
- **Affected Files:** [shapes/ioports/ioxyz.py](../../../shapes/ioports/ioxyz.py#L46-L185)
- **Problem & Impact:** `write_mol_xyz` (`L173-L176`) writes 7 whitespace-separated columns (`atom x y z resid resname idx`), whereas `read_mol_xyz` (`L85`) rejects any line with `len(line.split()) != 4`. Round-tripping any ShapeSpyer-generated XYZ file fails.
- **Suggested Solution:**
  1. Update `read_mol_xyz` (`L85`) to accept `len(parts) >= 4` (standard 4-column XYZ and ShapeSpyer's 7-column extended XYZ), parsing `parts[0]` as atom name and `parts[1:4]` as coordinates (optionally exposing residue metadata when `len(parts) >= 7`).
  2. Add an optional `extended: bool = True` flag to `write_mol_xyz` so callers needing strict 4-column standard XYZ can opt in without breaking existing 7-column output.
- **Verification:** Unit test round-tripping both 4-column standard XYZ and `write_mol_xyz` 7-column output through `read_mol_xyz`.

#### `REF-011` — Clean Up `CoarseGrainer` Library Anti-Patterns (`sys.exit`, Silent File Writes, Input Mutation)
- **Severity:** High (crashes Python/Jupyter callers and silently mutates caller dicts/disk) | **Phase:** 1
- **Affected Files:** [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L82-L171), [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L294-L306), [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L701-L706), [scripts/convert_aa2cg.py](../../../scripts/convert_aa2cg.py)
- **Problem & Impact:**
  1. `CoarseGrainer.__init__` still contains the repository's **last 3 `sys.exit()` calls inside `shapes/`** (`L84`, `L105`, `L123`), terminating Jupyter kernels or embedding apps on bad file extensions.
  2. `__init__` silently writes `<fname>_cgmap.json` beside the input `.map` file (`L101`, `L117`) even in read-only directories or tests.
  3. `coarse_grain_trajectory` (`L169`) and `coarse_grain_structure` (`L299`) mutate the caller's `water_pars["dmax"] *= 10.0` in-place (calling twice scales by 100×!).
  4. Line 702 raises bare `Exception(...)` instead of `ValueError(...)`.
- **Suggested Solution:**
  1. Replace all 3 `sys.exit(...)` calls with `ValueError(...)` and catch `ValueError` in `scripts/convert_aa2cg.py:main()`.
  2. Add `save_map_json: bool = False` (or `map_json_out: str | Path | None = None`) parameter to `CoarseGrainer.__init__` (passing `save_map_json=True` from `convert_aa2cg.py` if CLI behavior relies on the side-file).
  3. Copy `water_pars = dict(water_pars)` before scaling `"dmax"`.
  4. Change `raise Exception(...)` (`L702`) to `raise ValueError(...)`.
- **Verification:** `uv run pytest -v tests/CG/` + new tests asserting `ValueError` on invalid extensions, immutability of caller `water_pars`, and zero `sys.exit` calls remaining anywhere in `shapes/`.

#### `REF-012` — Eliminate All 22 Remaining Mutable Default Arguments (`List`, `Vec3()`)
- **Severity:** Medium (hidden cross-call state corruption) | **Phase:** 1
- **Affected Files:** [protoatom.py:426](../../../shapes/stage/protoatom.py#L426), [protoatomset.py:835](../../../shapes/stage/protoatomset.py#L835), [protomolecularsystem.py:52,607,693,738,742,1438](../../../shapes/stage/protomolecularsystem.py#L52), [protomolecule.py:789](../../../shapes/stage/protomolecule.py#L789), [protomoleculeset.py:519,889,1387](../../../shapes/stage/protomoleculeset.py#L519), [ana_solution.py:115,251](../../../scripts/ana_solution.py#L115), [ana_solvent.py:103,239](../../../scripts/ana_solvent.py#L103)
- **Problem & Impact:** `Vec3` is a mutable `list` subclass (`Vec3()` defaults are shared across all calls if mutated), and 10 list defaults remain in `ana_solution.py`, `ana_solvent.py`, and `protomoleculeset.py:getRcomCls`.
- **Suggested Solution:** Replace every `= []` and `= Vec3()` default with `= None` and materialize a fresh `[]` or `Vec3()` inside the function body (`if rvec is None: rvec = Vec3()`).
- **Verification:** AST check confirms 0 mutable defaults across `shapes/` and `scripts/`; `uv run pytest -v` passes.

#### `REF-013` — Fix `iopdb.py` `altLoc` Handling & Protein-Mode Boundary
- **Severity:** Medium (PDB parsing edge cases) | **Phase:** 1
- **Affected Files:** [shapes/ioports/iopdb.py](../../../shapes/ioports/iopdb.py#L284-L340)
- **Problem & Impact:** In `readInMols`, PDB column 17 (`altLoc`) interacts with residue-name slicing (`L304-307`), and `mol_mode == "protein"` can group trailing `HETATM` solvent/ions into the protein molecule if `TER` / record-type boundaries aren't respected.
- **Suggested Solution:** Parse standard fixed-width PDB columns explicitly (`altLoc = line[16:17]`, `resname = line[17:20].strip()`, `chainID = line[21:22]`, `resSeq = line[22:26].strip()`), filter/warn on alternate conformations (`altLoc not in (" ", "A")`), and stop absorbing trailing solvent/ions in protein mode once a `TER` or solvent `HETATM` block begins (preserving existing protein-mode behavior tested by existing unit tests).
- **Verification:** Add targeted PDB characterization tests (alternate conformations, `TER` + `HOH`/`NA` trailing records) in `tests/shapes_unit_tests/test_ioports_characterization.py`.

---

### Phase 2 Tickets (`shapes/project/`)

#### `REF-014` — Tighten `BaseItem._import_class` to an Explicit Type/Module Registry
- **Severity:** High (deserialization hardening) | **Phase:** 2
- **Affected Files:** [shapes/project/base/item.py](../../../shapes/project/base/item.py#L129-L190)
- **Problem & Impact:** `_import_class` currently allows importing *any* attribute from `builtins` (including `eval`, `exec`, `__import__`) and *any* module under `shapes.*` (including legacy modules with import-time side effects like `shapes.basics.utils`). While `_deserialize_attr_value` later filters via `issubclass`, importing arbitrary modules already executes their top-level code, and `_import_class` itself returns non-`type` callables.
- **Suggested Solution:**
  1. Restrict `builtins` imports to an explicit `ALLOWED_BUILTINS = frozenset({"int", "float", "str", "bool", "list", "tuple", "set", "dict"})`.
  2. Restrict `shapes.*` imports to `shapes.project.*` and `shapes.basics.defaults` (for `Fill`/`Origin` Enums), or an explicit `BaseItem` subclass registry (`_REGISTRY: dict[tuple[str, str], type]`) populated via `__init_subclass__`.
  3. Assert `isinstance(obj, type)` and `issubclass(obj, (BaseItem, Enum, Path, int, float, str, bool, list, tuple, set, dict))` before returning.
- **Verification:** Extend [test_security_and_state.py](../../../tests/shapes_unit_tests/project/test_security_and_state.py) to assert `builtins.eval`, `builtins.open`, and arbitrary `shapes.basics.utils` imports are rejected by `_import_class`.

#### `REF-015` — Sanitize Host Absolute Paths in `Job.run_program` Saved Asset Logs
- **Severity:** High (`AGENTS.md` Portable committed artifacts) | **Phase:** 2
- **Affected Files:** [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L233-L270)
- **Problem & Impact:** Line 248 writes `f"$ {shlex.join(args)}\n"` directly into `self._log` (which is saved alongside asset files). Because `args` contains resolved host paths (including user home directories and scratch paths), persisted logs leak developer-specific absolute paths.
- **Suggested Solution:** Add a small `_sanitize_command_for_log(args, roots)` helper that keeps resolved paths for `subprocess.Popen(args, ...)` while writing sanitized paths (relative to `cwd` / `self._scratch` / project root, or `<SCRATCH>/...` / `<HOME>/...` placeholders, and bare executable basenames) to `self._log`.
- **Verification:** Unit test in `tests/shapes_unit_tests/project/` verifying `Job.run_program` passes resolved paths to `Popen` while `job.log` contains zero host home/root absolute path prefixes.

#### `REF-016` — Make `Gromacs.grompp` `-maxwarn` Configurable Instead of Hardcoded `"4"`
- **Severity:** Medium (silently masks genuine topology/parameter warnings) | **Phase:** 2
- **Affected Files:** [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L583-L629)
- **Problem & Impact:** Line 626 hardcodes `"-maxwarn", "4"` in `Gromacs.grompp`, silently accepting up to 4 GROMACS topology/force-field warnings (such as net-charge mismatch or thermostat-group issues) without visibility.
- **Suggested Solution:** Add `maxwarn: int = 4` (or `maxwarn: int = 0` after checking which warning count existing GROMACS equilibration stages actually produce and why) as a keyword parameter to `Gromacs.grompp`, log a clear warning whenever `maxwarn > 0`, and document the exact GROMACS warnings being tolerated.
- **Verification:** Update `test_staging.py` to test explicit `maxwarn` forwarding and default behavior.

#### `REF-017` — Defer `ForceField.load("CHARMM36")` Out of `Equilibration.__init__`
- **Severity:** Medium (unexpected network/library access during object construction) | **Phase:** 2
- **Affected Files:** [shapes/project/analysis.py](../../../shapes/project/analysis.py#L79-L120)
- **Problem & Impact:** `Equilibration.__init__` executes `self.force_field = force_field or ForceField.load("CHARMM36")` (`L114`). Instantiating `Equilibration()` in offline environments or unit tests without passing `force_field` triggers `Library` index sync / network calls.
- **Suggested Solution:** Store `self._force_field: ForceField | None = force_field` in `__init__` and resolve `ForceField.load("CHARMM36")` lazily on first access to the `force_field` property (or inside `run()`), keeping `to_dict()` / `from_dict()` deterministic and offline-safe.
- **Verification:** Unit test instantiating `Equilibration()` with `Library` mocked to raise on network access; verify construction succeeds and `run()` resolves the default force field only when executed.

#### `REF-018` — Stream Large `.gro` Rewrites in `Gromacs.rename_residue` & `center_residues`
- **Severity:** Low–Medium (memory efficiency on large solvated systems) | **Phase:** 2
- **Affected Files:** [shapes/project/files/staging.py](../../../shapes/project/files/staging.py#L668-L770)
- **Problem & Impact:** Large solvated biomolecular `.gro` files (hundreds of thousands of atoms) are materialized in memory as full line lists and rewritten in place without atomic temp-file replacement.
- **Suggested Solution:** Stream line-by-line from `gro` into a sibling temporary file (using `tempfile.NamedTemporaryFile(dir=gro.parent, delete=False)`) and atomically `os.replace` on success, preserving exact fixed-column `.gro` formatting.
- **Verification:** Existing `test_staging.py` tests + a test verifying original `.gro` is untouched if an exception occurs mid-write.

---

### Phase 3 Tickets (`scripts/`, `shapes/models/`, `shapes/ioports/`)

#### `REF-019` — Deduplicate `scripts/ana_solvent.py` & `scripts/ana_solution.py` and Remove Last Bare `except:` Blocks
- **Severity:** High (~450 lines duplicated + bare `except:` + `ZeroDivisionError`) | **Phase:** 3
- **Affected Files:** [scripts/ana_solvent.py](../../../scripts/ana_solvent.py#L103-L470), [scripts/ana_solution.py](../../../scripts/ana_solution.py#L115-L550)
- **Problem & Impact:** Both scripts still duplicate `read_mol_gro0`, `read_mol_gro` (493 lines), `read_box_gro`, and `write_out_gro`. `ana_solvent.py` still contains the repo's **last 2 bare `except:` blocks** (`L409`, `L445`), and its `finally:` block (`L418-419`) divides by `float(natmb)` and `float(len(bxyz))`, causing `ZeroDivisionError` when no non-solvent atoms exist. Both also call `sys.exit(4)` inside helper functions.
- **Suggested Solution:**
  1. Extract shared GRO solvent/solution reader/writer helpers into `scripts/_gro_solution_io.py` (or reuse `shapes/ioports/iogro.py` where formats align).
  2. Replace bare `except:` with specific `(OSError, ValueError, EOFError)` and raise exceptions from helpers, catching only at `main()`.
  3. Guard `natmb > 0` and `len(bxyz) > 0` before logging center-of-geometry norms.
  4. Replace `getopt` with `argparse` (preserving all existing short/long flags `-i`, `-o`, `-b`, `-s`, `-h`, etc.).
- **Verification:** Characterization tests comparing extracted helper outputs on synthetic GRO fixtures (including solvent-only GRO with `natmb == 0`) + `ana-solvent --help` and `ana-solution --help`.

#### `REF-020` — Harden `scripts/_dlm_io.py`, Migrate `scripts/dlm_solvate.py`, and Converge onto `shapes/ioports/`
- **Severity:** High (silent error swallowing, `sys.exit` in helper, incomplete deduplication) | **Phase:** 3
- **Affected Files:** [scripts/_dlm_io.py](../../../scripts/_dlm_io.py#L16-L195), [scripts/dlm_solvate.py](../../../scripts/dlm_solvate.py#L115-L350), [shapes/ioports/iohistory.py](../../../shapes/ioports/iohistory.py), [shapes/ioports/ioconfig.py](../../../shapes/ioports/ioconfig.py), [shapes/ioports/iofield.py](../../../shapes/ioports/iofield.py)
- **Problem & Impact:**
  1. `scripts/_dlm_io.py` swallows `OSError` in `read_export_prepare` (`L40-41`) and `read_history_prepare` (`L124-125`), returning zeroed tuples that crash later with cryptic `IndexError`/`ZeroDivisionError`.
  2. `read_history_prepare` (`L117`) calls `sys.exit(...)` directly, and `read_history_header` (`L174-176`) crashes on `numframe == 0`.
  3. `scripts/dlm_solvate.py` was left out of `247caf4a` and still contains its own copy-pasted `read_config` (`L115`) and `read_field` (`L225`).
  4. Long-term, `scripts/_dlm_io.py` duplicates `shapes/ioports/{ioconfig,iofield,iohistory}.py`.
- **Suggested Solution:**
  1. Short-term (Step A): Raise `FileNotFoundError`/`OSError`/`ValueError` from `_dlm_io.py` instead of swallowing errors or calling `sys.exit`, guard `numframe == 0`, and migrate `dlm_solvate.py` to `_dlm_io.py` (`read_config`, `read_field`).
  2. Medium-term (Step B): Expose lightweight binary `HISTORY`/`export`/`CONFIG`/`FIELD` frame-header readers in `shapes/ioports/` and turn `scripts/_dlm_io.py` into a thin adapter so there is only **one** DL_MESO I/O implementation to maintain.
- **Verification:** Add unit tests for `_dlm_io.py` (missing file → `FileNotFoundError`, bad magic → `ValueError`, 0-frame `HISTORY`, valid binary round-trip) and `dlm_solvate` config/field parsing.

#### `REF-021` — Consolidate `shapes/models/topology.py` onto `shapes/ioports/iotop.py`
- **Severity:** Medium (duplicate ITP/PSF parsers risk bug divergence) | **Phase:** 3
- **Affected Files:** [shapes/models/topology.py](../../../shapes/models/topology.py#L45-L340), [shapes/ioports/iotop.py](../../../shapes/ioports/iotop.py)
- **Problem & Impact:** `shapes/models/topology.py` maintains an entirely separate `parse_itp_file` and `parse_psf_file` implementation alongside `shapes/ioports/iotop.py`'s `ITPTopology` and `PSFTopology`. Any topology format fix (e.g., GROMACS `#ifdef` directives, CHARMM EXT PSF columns, multi-molecule ITPs) must be applied twice.
- **Suggested Solution:**
  1. Add `ITPTopology.from_string(content)` and `PSFTopology.from_string(content)` classmethods in `shapes/ioports/iotop.py` (sharing the same line-parser as `from_file`).
  2. Reimplement `parse_itp_file` and `parse_psf_file` in `shapes/models/topology.py` as thin compatibility wrappers converting `ITPTopology`/`PSFTopology` objects into the exact dictionary/model return structure expected by existing callers.
- **Verification:** Run all existing topology tests + new cross-consistency tests verifying `models.topology` and `ioports.iotop` return identical atoms, bonds, angles, and residues on real GROMACS `.itp` and NAMD `.psf` fixtures.

#### `REF-022` — Harden `scripts/ana_sans.py` & Unify Topology Mass Extraction with `shapes/project/species.py`
- **Severity:** Medium (crash on `residue=None`, fragile mass sentinel, duplicated logic) | **Phase:** 3
- **Affected Files:** [scripts/ana_sans.py](../../../scripts/ana_sans.py#L27-L143), [shapes/project/species.py](../../../shapes/project/species.py#L124-L160)
- **Problem & Impact:**
  1. `ana_sans.py:52` accesses `atom.residue["name"]` without checking `atom.residue is not None` (`TypeError` on malformed/minimal ITP lines).
  2. `ana_sans.py:28,57` detects missing masses via `MISSING_MASS = 1.0`, whereas `Species.masses` (`species.py:145`) checks the actual `[ atoms ]` column count (`len(fields) < 8`), which avoids false positives on virtual/CG beads with mass `1.0` and keeps ITP mass logic in one place.
  3. `--qgrid` (`L119`) and `--sld` (`L132`) lack validation (malformed input raises unhandled `ValueError`), and `record["settings"]` (`L138`) should be checked to ensure `args.inp` does not leak developer absolute paths into `<out>.json`.
- **Suggested Solution:**
  1. Extract a shared `read_itp_residue_masses(itp_path: Path, residue: str) -> tuple[float, ...]` helper (using column-count awareness in `ITPTopology` / `iotop.py` to distinguish omitted mass from explicit `1.0`) and use it in both `ana_sans.py` and `Species.masses`.
  2. Validate `--qgrid` (exactly 3 numbers, `0 < q_min < q_max`, `npoints >= 2`) and `--sld` via `parser.error(...)`.
  3. Sanitize any structure path recorded in `<out>.json` to basename/relative path if present.
- **Verification:** Add unit tests for `scripts/ana_sans.py` (currently 0 tests) covering valid runs (mocked or minimal `sinccity`), omitted mass column, `residue=None`, and invalid `--qgrid`.

#### `REF-023` — Prevent Eager Side Effects in `LogConfiguration` & Standardize Script `main(argv=None)`
- **Severity:** Medium (stray `.log` files & inconsistent CLI testability) | **Phase:** 3
- **Affected Files:** [shapes/basics/utils.py](../../../shapes/basics/utils.py#L2133-L2260), [scripts/ana_lipid_tails.py](../../../scripts/ana_lipid_tails.py#L1739), [scripts/namd_dspc_monolayer_groupdens.py](../../../scripts/namd_dspc_monolayer_groupdens.py#L258), `scripts/*.py`
- **Problem & Impact:** `LogConfiguration` is a process-wide singleton that clears handlers on `__main__` and enables `logging.captureWarnings(True)` globally on first instantiation; scripts calling `LogConfiguration()` before `parser.parse_args()` can initialize logging/files even on `--help`. Several scripts (e.g., `namd_dspc_monolayer_groupdens.py:258`) still define `def main():` without `argv: list[str] | None = None`, making in-process unit testing awkward.
- **Suggested Solution:**
  1. Ensure every script under `scripts/` accepts `main(argv: list[str] | None = None)` and calls `parser.parse_args(argv)` *before* initializing `LogConfiguration()` or opening output files.
  2. Add a `LogConfiguration.reset()` classmethod for clean test isolation and avoid mutating `logging.captureWarnings` unless explicitly requested.
- **Verification:** Add a parametrized `pytest` test running `main(["--help"])` (or subprocess `--help` in `tmp_path`) across scripts and asserting `list(tmp_path.iterdir()) == []` (zero stray files created).

---

### Phase 4 Tickets (Modularity & Performance)

#### `REF-024` — Decompose `MolecularSystem.Densities` (742 L) & `radialDensities` (330 L)
- **Severity:** Medium (highest-complexity file in `shapes/stage/`) | **Phase:** 4
- **Affected Files:** [shapes/stage/protomolecularsystem.py](../../../shapes/stage/protomolecularsystem.py#L693-L1768)
- **Problem & Impact:** `Densities` (742 lines) and `radialDensities` (330 lines) duplicate element-mass/CSL/SLD table setup, atom-group aggregation, histogram binning, normalization, and `.dat` file writing inside deeply nested loops.
- **Suggested Solution:** Extract cohesive internal helpers (or a `shapes/stage/_density_profiles.py` helper module):
  - `_resolve_scattering_tables(dlist)` (element mass, CSL, SLD lookup with validation)
  - `_bin_cartesian_densities(...)` / `_bin_radial_densities(...)` (pure NumPy vectorized binning)
  - `_write_density_table(path, grid, columns, header)` (single I/O writer using `with open(..., encoding="utf-8")`)
  Keep `MolecularSystem.Densities` and `radialDensities` signatures and output file formats 100% unchanged.
- **Verification:** Snapshot/regression tests comparing exact `.dat` outputs before and after refactor on multi-species systems + `bench/` acceptance suite.

#### `REF-025` — Incrementally Decompose Remaining Monolithic Functions (`>340` Lines)
- **Severity:** Medium (maintainability & Ruff `C901`/`PLR0915` blocker) | **Phase:** 4
- **Affected Files:**
  - [shapes/designs/smiles.py](../../../shapes/designs/smiles.py#L1895) (`getTopology` 338 L, `genBranch` 605 L, `getMolecule` 397 L)
  - [scripts/ana_trajectory.py](../../../scripts/ana_trajectory.py#L393) (`ana_traj` 500 L, `main` 379 L)
  - [scripts/ana_lipid_tails.py](../../../scripts/ana_lipid_tails.py#L1002) (`ana_lipid_order` 497 L, `main` 380 L)
  - [shapes/ioports/iopdb.py](../../../shapes/ioports/iopdb.py#L98) & [iogro.py](../../../shapes/ioports/iogro.py#L90) (`readInMols` 444/403 L, `readInMolsTot` 347 L)
  - [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L2363) (`setSmilesTopology` 395 L)
  - [shapes/designs/protoshape.py](../../../shapes/designs/protoshape.py#L1749) (`makeBlebs` 362 L) & [protolattice.py](../../../shapes/designs/protolattice.py#L96) (`make` 353 L)
  - [scripts/namd_setup_psf.py](../../../scripts/namd_setup_psf.py#L207) (`write_psf` 343 L)
  - `scripts/dlm_*.py` `main()` functions (350–470 L each)
- **Problem & Impact:** 71 functions exceed 150 lines (25 exceed 325 lines), mixing CLI argument parsing, file I/O, numerical computation, and logging in single blocks. This blocks unit testing of pure algorithms and blocks Ruff complexity uplift (`max-complexity = 18`, `max-statements = 80`).
- **Suggested Solution:** Split each module **one PR per module** (never in a single giant PR) along three clean seams:
  1. **Parse/Validate config** (`parse_args()` → typed `@dataclass` config)
  2. **Pure domain computation** (takes arrays/objects, returns results — no `print`/`sys.exit`/file opens)
  3. **I/O & CLI wrapper** (`main()` reads inputs, calls pure function, writes outputs)
  In `smiles.py`, isolate ring-closure, branch-geometry, and bond-angle placement into private methods while keeping `Smiles` public API identical.
- **Verification:** Per-module characterization tests written *before* splitting + `uv run pytest` + `tests/analysis/baseline/` & `bench/` verification.

#### `REF-026` — Stream CG Trajectory Writing & Eliminate Double-Pass Reads in `DLPHISTORYTrajectory`
- **Severity:** Medium (memory & I/O bottleneck on multi-GB trajectories) | **Phase:** 4
- **Affected Files:** [shapes/cgmap/coarse_grainer.py](../../../shapes/cgmap/coarse_grainer.py#L173-L240), [shapes/ioports/iotraj.py](../../../shapes/ioports/iotraj.py#L1057-L1200)
- **Problem & Impact:** `CoarseGrainer.coarse_grain_trajectory` appends every coarse-grained frame into `frames = []` in RAM before writing the output trajectory; `DLPHISTORYTrajectory._read_frames` reads large ASCII `HISTORY` files in two full passes.
- **Suggested Solution:**
  1. Add an incremental `write_frame(frame)` / context-manager streaming mode to `DCDTrajectory` (updating the DCD `nframes` header count on `__exit__`), and stream frames directly inside `CoarseGrainer.coarse_grain_trajectory` instead of accumulating all frames in RAM.
  2. Refactor `DLPHISTORYTrajectory._read_frames` to parse in a single streaming pass (accumulating frames via a generator or chunked list without re-scanning the file from byte 0).
- **Verification:** Compare byte/numerical equivalence of streamed vs. batch output on multi-frame DCD and DL_POLY `HISTORY` test trajectories.

---

### Phase 5 Tickets (Test Coverage)

#### `REF-027` — Close Zero-Coverage Gaps Across 6 `shapes/ioports/` Modules and 11 `scripts/` Modules
- **Severity:** Medium–High (regression risk on core file parsers and DL_MESO/CG/SANS CLIs) | **Phase:** 5
- **Affected Files:**
  - Untested `shapes/ioports/`: `ioconfig.py`, `iodcd.py`, `iofield.py`, `iofiles.py`, `iogro.py`, `iohistory.py`
  - Untested `scripts/`: `ana_sans.py`, `convert_aa2cg.py`, `dlm_ana_density.py`, `dlm_ana_gyration.py`, `dlm_ana_solvation.py`, `dlm_atoms2beads.py`, `dlm_equilibrate.py`, `dlm_production_run.py`, `dlm_solvate.py`, `dlm_visualise_dcd.py`, `dlm_visualise_vmd.py`
- **Problem & Impact:** 6 core I/O modules and 11 published console scripts have **zero** references anywhere under `tests/`, meaning regressions in binary/text DL_MESO/DL_POLY/DCD/GRO parsers or CLI argument handling go undetected until manual runs.
- **Suggested Solution:**
  1. Add `tests/shapes_unit_tests/ioports/` tests with tiny synthetic in-memory/`tmp_path` fixtures (2-frame DCD, 3-atom GRO, binary & ASCII DL_MESO/DL_POLY `CONFIG`/`FIELD`/`HISTORY`).
  2. Add CLI smoke + unit tests for `ana_sans`, `convert_aa2cg`, and the `dlm_*` scripts (mocking external `dpd.exe` / `vmd` binaries so tests run fast and offline without external MD engines).
  3. Add a lightweight `pytest` test invoking `tests/analysis/test_scripts/verify_baselines.py` (marked `@pytest.mark.baseline` if slow) so baseline verification stays exercised.
- **Verification:** `uv run pytest -v` passes with zero new skips on standard environments; `git grep` shows every `shapes/` and `scripts/` module covered by at least one unit test.

---

### Phase 6 Tickets (Gradual Uplift & Historical Path Governance)

#### `REF-028` — Execute Ordered Ruff & Docstring Uplift (`pyproject.toml` + ADR-0004)
- **Severity:** Low–Medium (long-term maintainability) | **Phase:** 6
- **Affected Files:** [pyproject.toml](../../../pyproject.toml#L213-L315), [0004-follow-best-coding-practice.md](0004-follow-best-coding-practice.md)
- **Problem & Impact:** Current lint debt in excluded packages totals **18,169** diagnostics (`designs`: 1,248; `stage`: 1,790; `ioports`: 2,214; `basics`: 3,271; `scripts`: 9,646), while `models`, `cgmap`, and `tests/shapes_unit_tests` still carry broad `per-file-ignores`.
- **Suggested Solution:** Follow the repository's gradual-adoption workflow strictly (**one subpackage per PR**, never repo-wide):
  1. **Burn down existing `per-file-ignores` first** (already out of `exclude`):
     - `shapes/basics/options.py` (only `PLR0915` remaining!)
     - `shapes/models/**` → `shapes/cgmap/**` → `tests/shapes_unit_tests/**`
  2. **Promote excluded subpackages in ascending debt order** (after Phases 1–4 decompose monoliths):
     - `shapes/designs/**` (1,248) → `shapes/stage/**` (1,790) → `shapes/ioports/**` (2,214) → `shapes/basics/*.py` (3,271) → `scripts/**` (9,646)
  3. Within each subpackage, remove ignores in 3 stages: (a) correctness/security (`F`, `B`, `BLE`, `S`, `PLE`, `PLW`), (b) formatting/imports (`I`, `E`, `W`, `UP`, `RUF`), (c) annotations & NumPy docstrings (`ANN`, `pydoclint`, `docformatter` 82-char wrap per ADR-0004).
- **Verification:** `uv run ruff check .`, `uv run pydoclint <uplifted-package>`, and `uv run pytest -v` after each subpackage PR.

#### `REF-029` — User Approval Decision on 4 Preserved Historical / Unreachable Algorithmic Paths (`AGENTS.md`)
- **Severity:** Low (governance / dead-code review) | **Phase:** 6 (requires explicit user approval before any deletion)
- **Affected Files:**
  - [shapes/designs/protolayer.py](../../../shapes/designs/protolayer.py#L392-L548): single-molecule placement `else:` branch in `create_monolayer` (unreachable because `frcs` is unconditionally pre-filled earlier in the method).
  - [shapes/designs/smiles.py](../../../shapes/designs/smiles.py#L1452-L1591): `_parseRings0` (unreferenced legacy ring parser).
  - [shapes/stage/protomolecule.py](../../../shapes/stage/protomolecule.py#L1005-L1536): `guessBondsFromDistances`, `guessBondsFromAtomNames`, `assignBonds` (referenced only in commented-out `Generator._guess_bonds`).
  - [shapes/stage/protomoleculeset.py](../../../shapes/stage/protomoleculeset.py#L583-L702): `imagesVecs3` (unreferenced predecessor of `imagesVec3`).
- **Problem & Impact:** Per `AGENTS.md`, self-consistent historical algorithmic paths must **not** be removed merely because they are unreachable without explicit user approval. All 4 remain intact at `HEAD`.
- **Suggested Solution:** Present a brief disposition table to the maintainers for each of the 4 paths to choose one of: **(a) Delete** (now superseded and preserved in git history), **(b) Wire up / document as public experimental API** (with unit tests), or **(c) Explicitly mark as archived/deprecated** with a docstring note so future audits do not re-flag them.
- **Verification:** Only execute removals after explicit user sign-off; run `uv run pytest -v` and `bench/` acceptance suite if any path is removed.

---

### Quick Summary of Ticket Priorities & Execution Order

| Phase | Tickets | Theme |
| :--- | :--- | :--- |
| **Phase 0** | `REF-001` – `REF-006` | Restore green `ruff`/`pydoclint`/`pytest`, fix `ci.yml` 9-CLI gap, remove tracked path leaks, fix `bash_cli.py` |
| **Phase 1** | `REF-007` – `REF-013` | Break `shapes.basics` circular dependency, fix `generate_densities`/`radialDensities`/`ioxyz`/`CoarseGrainer`/mutable defaults |
| **Phase 2** | `REF-014` – `REF-018` | Harden `shapes/project/` (`_import_class`, log path sanitization, `-maxwarn`, lazy `ForceField.load`, streaming `.gro`) |
| **Phase 3** | `REF-019` – `REF-023` | Deduplicate `ana_solvent`/`ana_solution`, harden `_dlm_io` + migrate `dlm_solvate`, unify `models.topology` → `iotop`, harden `ana_sans` & CLIs |
| **Phase 4** | `REF-024` – `REF-026` | Decompose `Densities` & top monoliths (`340–742` L), stream CG trajectories & single-pass `DLPHISTORYTrajectory` |
| **Phase 5** | `REF-027` | Close 0-coverage gaps across 6 `ioports` modules & 11 `scripts` |
| **Phase 6** | `REF-028` – `REF-029` | Ordered Ruff/ADR-0004 docstring uplift & approval decision on 4 historical paths |
