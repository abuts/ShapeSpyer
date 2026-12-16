# ShapeSpyer Codebase Audit & Refactoring Plan

> **Scope inspected:** `shapes/` (`basics`, `designs`, `stage`, `ioports`, `models`, `cgmap`, `project`), `scripts/`, `tests/` (`shapes_unit_tests`, `CG`, `analysis`), `pyproject.toml`, and `.gitlab-ci.yml`.
> **Verification note:** `uv`, `pytest`, and `ruff` are not installed in the current Windows shell environment, so findings are established from direct static source inspection and AST scans (`1,450` Python functions across `shapes/` and `scripts/`).

---

## Executive Summary

ShapeSpyer has two distinct codebases living side by side:

1. **Modern Ruff-enforced application layer (`shapes/project/`)** — Well-typed and tested, with targeted concurrency, deserialization/path-containment, and state-lifecycle bugs.
2. **Legacy core & CLI layer (`shapes/basics`, `shapes/designs`, `shapes/stage`, `shapes/ioports`, `shapes/models`, `shapes/cgmap`, `scripts/`)** — Excluded from Ruff (`pyproject.toml`), containing several **guaranteed runtime crashes**, **silent scientific/physics calculation bugs**, **heavy copy-paste duplication** (notably across 8 `dlm_*.py` scripts and `ana_solvent.py`/`ana_solution.py`), and **module-level side effects** (`random.seed`, `sys.exit`, unguarded file I/O).

---

## Part 1 — Verified Code Flaws by Severity

### 1. Critical Correctness & Scientific Integrity Bugs

| Area | Location | Flaw & Concrete Impact |
| :--- | :--- | :--- |
| **Vector math** | [protovector.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protovector.py#L324-L330) | `Vec3.vecProd` computes Z-component `x1*y2 - y1*x1` instead of `x1*y2 - y1*x2`, corrupting cross products. |
| **Alignment / chirality** | [protovector.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protovector.py#L393-L420) | `Vec3.getMatrixAligningTo` produces an inversion matrix (`det = -1`, flipping chirality) for antiparallel vectors and divides by zero on zero-norm vectors; `cosAngleFrom` (`L340-353`) lacks `[-1, 1]` clamping. |
| **Molecular alignment** | [protomolecule.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protomolecule.py#L708-L783) | `Molecule.alignBoneToOX` computes rotated coordinates `vec2` in its first loop (`L743-758`) without writing them back via `setRvec(...)`, leaving atoms unaligned (and `is_flatxz=True` uses a `det=-1` reflection and divides by zero on collinear atoms). |
| **AtomSet COM update** | [protoatomset.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protoatomset.py#L301-L351) | `AtomSet.addItem` / `popItem` mutate `self.mass` *before* weighting `self.rvec` by `self.mass`, corrupting incremental center-of-mass and dividing by zero when empty/last atom is popped. |
| **CG bead mass & COM** | [coarse_grainer.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/cgmap/coarse_grainer.py#L602-L685) | `_coarse_grain_molecule` sets `is_mass_itp = bead_mass > 1.0` and skips applying `bead_weights` whenever `.itp` bead mass `> 1.0`, then overwrites `bead_mass` with unweighted `bead_mol.getMass()`, corrupting shared-atom bead COMs and `.itp` masses. |
| **Element inference** | [namd_bilayer_calculate_ndens_sld.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/namd_bilayer_calculate_ndens_sld.py#L505-L518) | `infer_element` matches 2-letter elements before 1-letter elements against `Chemistry.ecsl`, misidentifying CHARMM protein/lipid atoms (`CA`, `CD`, `CE`, `HG1`, `OS`) as Calcium, Cadmium, Cerium, Mercury, Osmium instead of `C`, `H`, `O`, corrupting NSLD profiles. |
| **PSF angle parsing** | [topology.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/models/topology.py#L318-L322) | `parse_psf_file` computes `ip = it * 3` but indexes `parts[it]`, `parts[it+1]`, `parts[it+2]`, corrupting multi-angle PSF lines; `L269-277` drops all residues after the first. |
| **Bilayer / monolayer** | [protolayer.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/designs/protolayer.py#L305-L382) | `Layer.make` lacks an `if layer_type == 'bilayer':` guard around leaflet inversion and second `create_monolayer` call, turning `'monolayer'` requests into bilayers; `layer_type=None` raises `UnboundLocalError` on `mref`. |
| **Bilayer postprocessing** | [namd_bilayer_postprocessing.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/namd_bilayer_postprocessing.py#L68-L111) | Loops `for i in range(...)` but reads `list_atoms[0]` on every iteration, summing the first atom `N` times and ignoring all others; appends instead of overwriting `outfile` and `'tmp'`. |
| **Density & radial profiles** | [protomolecularsystem.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protomolecularsystem.py#L670-L1769), [utils.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/basics/utils.py#L2042-L2273) | `Generator.generate_densities` swaps `rmin`/`rmax` (`L2042, 2248`), mutates `Defaults.Density.NAMES` (`L2245, 2258`), discards `.replace(".gro", "_PBCmols.gro")` (`L2273`), and runs full-system densities `N` times; `radialDensities` (`L1551`) ignores `rmin` when binning and crashes on elements absent from `elems_csl` (`L1382, 1748`). |
| **Species ordering** | [utils.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/basics/utils.py#L974-L999) | `Generator.order_species` indexes `nonprotein_mols_in[l]` using `l = i` (CLI `resnames` index) instead of `j` (matched species index), picking wrong species or raising `IndexError`. |

---

### 2. Guaranteed Runtime Crashes & Broken Entry Points

- **`DCDFile` & `DCDTrajectory` & `HISTORYFile` broken paths**:
  - [iodcd.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iodcd.py#L130-L138): `logger` is never defined (`NameError` on instantiation because `__init__` calls `read_trajectory()`); header size hardcoded to `32` bytes (`L423-431`); cell angles `alpha`/`gamma` swapped and missing cosine-to-degree conversion (`L376-388`).
  - [iotraj.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iotraj.py#L155-L203): `Trajectory.from_file(fpath, mode)` passes `mode` into `DCDTrajectory.__init__(fpath, fpath_ref, mode)` (`L382-388`), crashing `_read_ref_config`; `len()` called on `int` properties (`L584-596`); `DLMHISTORYTrajectory.write` / `DLPHISTORYTrajectory.write` crash on `% 3 - 1 == -1` (`L1758, 2344`), missing `last_step` arg (`L1769`), `self._name` (`None`), `self._fiopath` typo (`L2364`), `np.zeros(n, 3)` (`L2432`), and missing `\n` (`L2397`).
  - [iohistory.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iohistory.py#L114-L346): checks raw `self._is_binary` (`None`) instead of `self.is_binary`, treating binary DL_MESO `HISTORY` files as text; assigns `cell_params.x` instead of `cell_params.c` (`L523`).
- **Topology & I/O parsers**:
  - [iotop.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iotop.py#L504-L528): `Topology.is_valid_atom` is `@staticmethod` with `self` as first parameter, so `Topology.atoms.setter` always raises `TypeError`; `ITPTopology._write_atoms` / `PSFTopology._write_atoms` crash when `TopAtom.residue` is `None`; `PSFTopology._write_atoms` overwrites non-empty `molecule` names with `"MAIN"` (`L1836-1837`).
  - [iofield.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iofield.py#L157-L335): missing `import numpy as np` (`NameError` at `L335`); `UnboundLocalError` on `startmol` when `close` or `molecules` block is absent.
  - [iopdb.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iopdb.py#L182-L290): infinite loops on empty files (`L182-184`) and non-`ATOM` records between header and first atom (`L284-290`); `altLoc` merged into `resnm` (`L306`); protein mode absorbs trailing solvent/ions (`L316-317`).
  - [ioxyz.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/ioxyz.py#L85-L176): `read_mol_xyz` requires 4 columns while `write_mol_xyz` writes 7 columns.
  - [martini_converter.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/cgmap/martini_converter.py#L107): `from_file` calls `cls(MartiniMapConverter().parse_map_str(...))` (`parse_map_str` returns `None`, `__init__` takes 0 args -> `TypeError`).
- **`shapes/basics/` & `shapes/designs/` crashes**:
  - [help.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/basics/help.py#L222): references commented-out `self.opt_gopt` / `self.GETOPT` (`AttributeError`).
  - [input.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/basics/input.py#L513-L525): `--nl` checks `len(args.nl)` (raw string length) instead of `len(nl)`; `--dbkinks` writes to `options.base.dbcis` instead of `options.smiles.dbcis`; protein flags nested under `if args.inp:` (`L293-358`).
  - [options.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/basics/options.py#L513-L1892): `ShapeOptions.__hash__` hashes unhashable `list`s (`TypeError`); `MoleculeOptions.fracs.setter` mutates input lists, skips length validation when `layers.quantity == 1`, and skips monolayer count checks; `OptionsSerDes.deserialize` mutates `Defaults.Shape.LAYERS` in place.
  - [protoshape.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/designs/protoshape.py#L1587-L2054): `Rod.make` / `Rod.makeBlebs` reference non-existent `self.frcl` and `self.dminis_blebs`.
  - [smiles.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/designs/smiles.py#L193-L3922): `smlFile.readInSmiles` crashes when `smlnames=None` or `"Box"` line missing; `Smiles.getTopology` fails to assign `_mol`/`_spc` on default `Smiles()` and rejects trivalent `P`/divalent `S`/iodine/bracketed ions; `genBranch` has `UnboundLocalError` on `vec1`.
  - [protomolecule.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protomolecule.py#L2469-L2982): `setSmilesTopology` increments `banums[baindx]` (last element) and crashes on 2-letter elements (`Cl1`, `Br1`) via `re.match(r"([A-Z]+)\d", ...).group()`.
- **CLI scripts & entry points**:
  - [pyproject.toml](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/pyproject.toml#L90) + [bash_cli.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/bash_cli.py#L11-L83): `gmx-run-for` points to `gmx_equilibrate`, while `gmx_run_for` calls missing `gmx-run-for.bsh`; `call_script` mutates `sys.argv[0]`, leaks process `sys.argv` flags, executes `.bsh` without `bash`, and discards exit codes.
  - [ana_solvent.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/ana_solvent.py#L23-L47) & [ana_solution.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/ana_solution.py#L24-L59): execute `sys.exit(1)` at **import time** if `len(sys.argv) < 2`, use `"h:"` in `getopt` (breaking `-h`), and crash without `-b` (`ana_solvent.py:563, 659`) or with `dinp != '.'` (`ana_solution.py:1013`).
  - [dlm_equilibrate.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/dlm_equilibrate.py#L792,L998) & [dlm_production_run.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/dlm_production_run.py#L929-L1119): `--restart` unpacks 4 values from a 5-tuple (`ValueError`), `not not os.path.isfile(...)` inverts the `HISTORY` existence check, and missing `--dlmeso` hits `"{0:s}}!".format(...)` (`ValueError`).

---

### 3. Security, Deserialization, Concurrency & Artifact Portability

- **Unsafe deserialization & path traversal in `shapes/project/`**:
  - [item.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/base/item.py#L100-L133,L334-L345): `BaseItem._import_class` imports arbitrary modules/classes from `ser_data.yaml` without an allowlist; `Path` deserialization does not enforce `.resolve().is_relative_to(root)`; `BaseItem.name` accepts `/`, `\`, `..`, which flows into `shutil.rmtree` (`library.py:554`) and `fork_assets` (`manager.py:611`).
  - [records.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/files/records.py#L91-L133) & [manager.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/files/manager.py#L663-L686): `prune_against_manifest` joins untrusted `manifest.yaml` entries without verifying containment inside `destination_dir`.
  - [library.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/files/library.py#L245-L254): passes remote `path["fname"]` unvalidated to `pooch.retrieve`.
- **Developer-specific absolute path leakage**:
  - [namd_setup_from_apl.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/namd_setup_from_apl.py#L100-L164,L433-L457,L719-L721): writes resolved `REPO_ROOT` absolute paths into `--help`, `run_setup.sh`, and `setup_manifest.json` (plus CRLF line endings on Windows in `write_executable`).
  - [staging.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/files/staging.py#L239): logs resolved host paths into saved asset `.log` files.
  - [verify_baselines.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/tests/analysis/test_scripts/verify_baselines.py#L39): `_assert_portable` compares `value[1:3] == ":\\\\"` (2-char slice vs 3-char string), silently failing to detect Windows drive paths.
- **Shell injection (`shell=True`) & bare `except:`**:
  - `shell=True` in [ana_solution.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/ana_solution.py#L1010-L1017), [dlm_equilibrate.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/dlm_equilibrate.py#L1020), [dlm_production_run.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/dlm_production_run.py#L1141).
  - Bare `except:` in [iohistory.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iohistory.py#L308), [iotraj.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iotraj.py#L189), [ana_solvent.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/ana_solvent.py#L414,L450).
- **Concurrency & lifecycle bugs in `shapes/project/`**:
  - [staging.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/files/staging.py#L183,L295-L305,L381-L416): `Job.cancel` checks `self.locked()` outside `self._lock` (can delete completed scratch outputs); `call_in_child` leaks `Pipe` FDs if `_stopping` is True; `atexit.register(self.cancel)` pins completed jobs in memory; `_child_main` misses `SystemExit`; `Job.run_program` drops trailing partial UTF-8 bytes; `Gromacs.grompp` hardcodes `"-maxwarn", "4"`.
  - [manager.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/files/manager.py#L778-L815): `AppFileManager.delete_dir` skips `directory.resolve()`, bypassing its in-use guard and cleanup.
  - [analysis.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/analysis.py#L114,L357-L360,L676): `Equilibration.__init__` triggers network `Library` sync whenever `force_field=None`; `Equilibration.run` appends `Stage` items before running; `SansCurve.data` returns 0-D scalars for 1-row curves.
  - [composition.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/composition.py#L72,L218-L224) & [layers.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/layers.py#L402,L521): `Composition.detach()` is never called on removal (observer leak), and `Layers.add`/`Lamellae.add` collide on `f"lr_{len(self)}"` after deletions.
  - [sample_model.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/sample_model.py#L111-L239,L368-L372) & [structure.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/project/structure.py#L81-L89): `assemble()` creates `Job` scratch/log state before `recipe()` validation; `SampleModel` assumes all `Buffer.components` are `Salt`.

---

### 4. Architectural, Maintainability & Performance Flaws

- **Massive copy-paste duplication**:
  - ~500+ lines of binary/text DL_MESO/DL_POLY I/O (`read_config`, `read_field`, `read_history_*`, `read_output_*`) duplicated across 8 `scripts/dlm_*.py` scripts despite `shapes/ioports/` existing.
  - ~300+ lines duplicated between [ana_solvent.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/ana_solvent.py) and [ana_solution.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/scripts/ana_solution.py).
  - Duplicated ITP/PSF parsing in [shapes/models/topology.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/models/topology.py) and [shapes/ioports/iotop.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/ioports/iotop.py).
  - Duplicated `Generator._gen_bilayer` / `_gen_monolayer` in [utils.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/basics/utils.py#L1472-L1718) and `estimate_protein_*` in [protolayer.py](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/designs/protolayer.py#L551-L721).
- **Oversized monolithic functions** (AST scan top lengths: `742` lines in `Densities`, `733` in `ana_traj`, `604` in `genBranch`, `400–497` in `ana_lipid_order`, `read_mol_gro`, `readInMols`, `dlm_*.main()`, `makeBlebs`, `radialDensities`).
- **Library anti-patterns**: `sys.exit()` in `shapes/` (`functions.py`, `coarse_grainer.py`, `protolattice.py`, `protoshape.py`), import-time `random.seed(127)` (`globals.py:59`) and `np.set_printoptions` (`utils.py:51`), `13` mutable default arguments (`list`/`dict`/`Vec3`) across `designs/`, `stage/`, and `scripts/`, and unclosed file handles across `dlm_*.py` and `ioports/`.
- **Performance bottlenecks**:
  - `iotraj.py` / `iohistory.py`: `HISTORY` text/binary detection reads the entire multi-GB trajectory file into RAM (`check_file.read()`); `DLPHISTORYTrajectory._read_frames` reads the whole file twice.
  - `protomoleculeset.py:849`: `findNeighboursKDT` invokes `tree.query_ball_point(..., workers=4)` inside a per-molecule loop instead of one batch query.
  - `coarse_grainer.py`: per-frame, per-molecule re-lookup of elements and atom-to-bead string matching instead of precompiled index/weight templates.
- **Test & CI gaps**:
  - 20 of 28 `scripts/*.py` modules (all `dlm_*.py`, `ana_solvent`, `ana_solution`, `ana_trajectory`, `ana_sans`, `convert_aa2cg`, `shape`, `smiles`, `densities`, `bash_cli`, etc.) have zero `pytest` coverage.
  - `tests/analysis/test_scripts/verify_baselines.py` is not collected by `pytest`; `.gitlab-ci.yml` misses 8 scripts in its `--help` heartbeat.
  - `tests/CG/tests/test_martini_converter.py:176-184` (`test_update_from_itp_missing_bead`) passes vacuously (`bead["name"] == "OS3"` never matches).

---

### 5. Historical / Unreachable Paths (Require Approval Before Deletion per `AGENTS.md`)

Do **not** delete these during refactoring without explicit user confirmation:
- [protolayer.py:501-548](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/designs/protolayer.py#L501-L548): single-molecule placement `else:` branch in `create_monolayer` (unreachable because `frcs` is pre-filled at `L466-467`).
- [smiles.py:1446-1591](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/designs/smiles.py#L1446-L1591): `_parseRings0` (unreferenced alternative ring parser).
- [protomolecule.py:1002-1536](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protomolecule.py#L1002-L1536): `guessBondsFromDistances`, `guessBondsFromAtomNames`, `assignBonds` (referenced only in commented `Generator._guess_bonds`).
- [protomoleculeset.py:583-702](file:///c:/Users/wkc26243/Documents/DEVELOPMENT/ShapeSpyer/shapes/stage/protomoleculeset.py#L583-L702): `imagesVecs3` (unreferenced predecessor of `imagesVec3`).

---

## Part 2 — Phased Refactoring & Improvement Plan

Each phase is scoped to remain independently reviewable, backward-compatible at CLI and file-format boundaries, and verifiable via `uv run pytest`, `ruff`, and `pydoclint`.

### Phase 0: Safety Net, Test Infrastructure & CI Guardrails
**Goal:** Establish automated regression detection before touching legacy code.
1. Fix `tests/analysis/test_scripts/verify_baselines.py:39` (`value[1:3] == ":\\\\"` -> `":\\"` / regex drive check) and add a thin `pytest` wrapper test (or mark slow/baseline tests cleanly) so portability & baseline verification can run under `pytest`.
2. Fix the vacuous assertion in `tests/CG/tests/test_martini_converter.py:176-184` and unclosed file handle in `tests/shapes_unit_tests/test_namd_solvate_output.py:56`.
3. Add characterization unit tests (with `tmp_path` and mocked binaries) for currently untested critical paths: `bash_cli`, `ana_solvent`/`ana_solution` CLI & import behavior, `iodcd`/`iohistory`/`iotraj`, `iotop`, `iofield`, `protovector`, `protoatomset`, and `dlm_*.py` shared readers.
4. Update `.gitlab-ci.yml` `shapes` heartbeat to cover all 42 `[project.scripts]` entries dynamically (avoiding drift and duplicate `ana-solvent` checks).
- **Exit gate:** Baseline `uv run pytest -v` passes with `--extra protein` and Ruff passes on all currently enforced paths.

### Phase 1: Security, Portability & Concurrency Hardening (`shapes/project/` + `scripts/`)
**Goal:** Eliminate path traversal, arbitrary import/deserialization, shell injection, local path leakage, and concurrency races.
1. **`shapes/project/` deserialization & containment**:
   - Add an explicit module/class allowlist in `BaseItem._import_class` (`item.py`).
   - Enforce `.resolve().is_relative_to(root)` in `BaseItem._deserialize_attr_value` (`Path`) and `records.py` / `manager.py` (`prune_against_manifest`, `scan_against_manifest`), plus `isinstance(..., list)` checks for sequence deserialization.
   - Validate `BaseItem.name` against path separators/traversal (`/` / `\` / `..`) and validate remote `fname` in `Index.ensure_asset_cached` (`library.py`).
2. **Artifact portability**:
   - Update `scripts/namd_setup_from_apl.py` to stop embedding resolved `REPO_ROOT` absolute paths in `--help`, `run_setup.sh`, and `setup_manifest.json` (use `${REPO_ROOT}` or repo-relative paths and `newline="\n"` for `.sh`), and fix Windows `os.path.relpath` separators in `scripts/namd_setup_equil.py`.
   - Sanitize `Job.run_program` logged command lines in `staging.py` so saved asset `.log` files do not leak developer home directories.
3. **Subprocess & concurrency safety**:
   - Replace `shell=True` calls in `scripts/ana_solution.py`, `scripts/dlm_equilibrate.py`, and `scripts/dlm_production_run.py` with `shlex.split` / list arguments (`shell=False`).
   - Fix `Job.cancel` lock race, `Pipe` leak in `call_in_child`, `atexit` reference retention, `decoder.decode(b"", final=True)`, and `SystemExit` handling in `staging.py`.
   - Fix `AppFileManager.delete_dir` path resolution (`manager.py`) and `Composition.detach()` on collection removal + unique naming in `Layers`/`Lamellae` (`composition.py`, `layers.py`), and validate `SampleModel.assemble`/`Structure.assemble` & `Equilibration.run` *before* mutating scratch/stages.
- **Exit gate:** `uv run pytest -v tests/shapes_unit_tests/project`, `uv run ruff check shapes/project tests/analysis`, `uv run pydoclint shapes/project`.

### Phase 2: Critical Domain, Math & File-I/O Bug Fixes (`shapes/stage/`, `shapes/ioports/`, `shapes/cgmap/`, `shapes/basics/`)
**Goal:** Fix verified silent physics/chemistry/geometry bugs and broken I/O parsers without altering established formats.
1. **`shapes/stage/` math & atom/molecule invariants**:
   - Fix `Vec3.vecProd` (`y1*x2`), `getMatrixAligningTo` antiparallel proper 180° rotation + zero-norm validation + `cosAngleFrom` clamping (`protovector.py`).
   - Fix `AtomSet.addItem`/`popItem` COM weighting (`protoatomset.py`) and `Molecule.alignBoneToOX` coordinate writeback + `setSmilesTopology` (`banums`, 2-letter elements) (`protomolecule.py`).
   - Fix `MolecularSystem.refreshScaled` box scaling, `radialDensities` `rmin` offset and `elems_csl` lookup, and `Generator.generate_densities` `rmin`/`rmax` swap and `Defaults` mutation.
2. **`shapes/ioports/` & `shapes/models/` unification and fixes**:
   - Fix `iodcd.py` (`logger`, header size, angle order/cosines), `iohistory.py` (`self.is_binary`, `cell_params.c`, clipped `arccos`), `iotraj.py` (`from_file` signature, `DLM`/`DLP` `write` bugs, `HISTORY` streaming 4 KB header probe instead of full-file read + explicit `OSError`/`UnicodeDecodeError` instead of bare `except:`), `iotop.py` (`is_valid_atom` `@staticmethod` bug, `residue=None` handling, `PSFTopology` molecule overwrite and `NTITLE`), `iofield.py` (`import numpy as np`, `startmol`), `iopdb.py` / `iogro.py` (fixed-column slicing, EOF guards, `altLoc`, protein-mode boundary), and `ioxyz.py` format consistency.
   - Consolidate `shapes/models/topology.py` parsing onto `shapes/ioports/iotop.py` (keeping `models.topology` public functions as thin compatibility wrappers) so `parse_itp_file`/`parse_psf_file` bugs are fixed once.
3. **`shapes/cgmap/`**:
   - Fix `MartiniMapConverter.from_file` `cls(...)` bug, `MoleculeMapper.get_bead_names` ordering, and `CoarseGrainer._coarse_grain_molecule` `.itp` weight/mass bug + typo attributes (`isElemCSL`, `isMassElem`) + caller `water_pars` mutation.
- **Exit gate:** Unit tests for `stage`, `ioports`, `models`, and `cgmap` (including expanded characterization tests) pass; verify `bench/` reference compatibility where applicable.

### Phase 3: Options, Designs & Library Hygiene (`shapes/basics/`, `shapes/designs/`)
**Goal:** Make core library modules safe for programmatic use (no `sys.exit`, no import-time RNG/config mutation, safe defaults).
1. Replace `sys.exit()` calls in `shapes/` (`functions.py`, `coarse_grainer.py`, `protolattice.py`, `protoshape.py`) with explicit `ValueError`/`RuntimeError` (catching cleanly at CLI `main()` boundaries).
2. Remove import-time `random.seed(127)` in `globals.py` and `np.set_printoptions` in `utils.py` (move deterministic seeding to explicit opt-in or caller configuration without breaking seeded tests).
3. Fix `shapes/basics/options.py`, `input.py`, `help.py`, `mendeleyev.py`: `--nl` length check, `--dbkinks` target, `fracs.setter` aliasing/validation, `ShapeOptions.__hash__`, `OptionsSerDes.deserialize` `Defaults` mutation, `help.show()`, and `Chemistry.etable['I']` + `@staticmethod Chemistry.getElement`.
4. Fix `shapes/designs/` (`protolayer.py` `'monolayer'` guard & `inv_vec`, `protoshape.py` `Rod` attributes, `protolattice.py` `nlat` ordering, `smiles.py` `Smiles.getTopology` & `smlFile.readInSmiles`), and eliminate all 13 mutable default arguments.
- **Exit gate:** `tests/shapes_unit_tests/basics`, `designs`, and `test_protoresidue`/`test_box_cell`/`test_cell`/`test_inp_pars_to_options` pass.

### Phase 4: `scripts/` Consolidation, Entry-Point Cleanup & Resource Unification
**Goal:** Eliminate ~4,000+ lines of copy-pasted script boilerplate, fix broken CLIs, and separate pure logic from CLI wrappers.
1. Fix `pyproject.toml` `gmx-run-for` / `scripts/bash_cli.py` (`sys.argv` isolation, `["bash", ...]`, returncode propagation, `gmx-run-for.bsh` resolution).
2. Remove import-time `sys.exit()` and stdout banners from `ana_solvent.py` and `ana_solution.py`; standardize `main(argv: list[str] | None = None)` across all scripts so `--help` never writes stray `.log` files in CWD; replace bare `open()` with `with open(..., encoding="utf-8")`.
3. Extract shared **DL_MESO / DL_POLY script I/O helper** (or route through fixed `shapes/ioports/`) to replace the 8× copy-pasted `read_config`/`read_field`/`read_history_*`/`read_output_*` functions across `dlm_*.py` and fix the `--restart` 5-tuple unpack and format typos in one place.
4. Extract shared **solution/solvent GRO analysis helper** between `ana_solvent.py` and `ana_solution.py` (fixing `-b` optional box, `ZeroDivisionError`, `dinp != '.'`, `IndexError` on `hwater`).
5. Route all NAMD resource lookups (`namd_setup_psf.py`, `namd_setup_equil.py`, `namd_setup_from_apl.py`) through a unified `scripts/namd_resources.py` resolver (covering `CWD`, packaged `scripts/resources/`, and repo `bench/NAMD/`).
6. Fix `namd_bilayer_postprocessing.py`, `namd_bilayer_calculate_ndens_sld.py`, `namd_solvate.py`, `convert_aa2cg.py`, `ana_trajectory.py`, and Windows `os.rename` collisions in `shape.py`/`smiles.py`/`densities.py`.
- **Exit gate:** All 42 `[project.scripts]` `--help` checks succeed, `tests/analysis/` & NAMD unit tests pass, and `tests/analysis/baseline/` verification passes without unapproved baseline changes.

### Phase 5: Performance & Modularity Refactors
**Goal:** Decompose oversized functions and eliminate inner-loop bottlenecks while keeping behavior identical.
1. Split `MolecularSystem.Densities` (742 lines) and `radialDensities` (355 lines) in `protomolecularsystem.py` into shared grid/binning/NSLD helpers; split `Generator._gen_bilayer`/`_gen_monolayer` (`utils.py`) and `ana_traj` (`ana_trajectory.py`).
2. Vectorize `MoleculeSet.findNeighboursKDT` (batch `query_ball_point`) and precompile per-residue atom-to-bead index/weight mappings in `CoarseGrainer.coarse_grain_trajectory`.
3. Streamline large file readers (`iohistory.py`, `iotraj.py`, `staging.py` `Gromacs.rename_residue`/`center_residues`) so they do not materialize whole trajectories/files unnecessarily.
- **Exit gate:** Benchmark/baseline outputs match reference baselines within numerical tolerance.

### Phase 6: Gradual Lint & Docstring Uplift (`pyproject.toml`)
**Goal:** Systematically shrink `[tool.ruff.lint] exclude` per `pyproject.toml` policy without noisy repo-wide rewrites.
1. Uplift directories in priority order as each earlier phase completes:
   1. `tests/CG/**` and `tests/shapes_unit_tests/**`
   2. `shapes/models/**` and `shapes/cgmap/**`
   3. `shapes/ioports/**`
   4. `shapes/basics/**` (remaining excluded files)
   5. `shapes/stage/**` and `shapes/designs/**`
   6. `scripts/**`
2. For each subpackage: move from `exclude` to `[tool.ruff.lint.per-file-ignores]`, resolve correctness/typing/docstring issues (`ruff`, `pydoclint` NumPy style, `docformatter` 82-char wrap), and burn down ignores category by category.
3. Also ask the user explicitly whether to remove or preserve the 4 historical/unreachable paths listed in Section 5.
