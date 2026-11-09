# Shapespyer — Project Context

Status: **initial draft, reconstructed from conversations; verify against repository**  
Baseline branch: `workshop-tutorials`  
Last updated: 2026-11-08

## Purpose
Shapespyer scientific workflows and workshop tutorials, including NAMD-based membrane and membrane-protein preparation. This document is a navigation aid, **not** a substitute for inspecting source code.

## Known implementation facts
- NAMD topology resources were committed at `scripts/resources/toppar/` in commit `0d2a988d` (`Bundle NAMD topology resources for installed workflows`). Files: `singlewat.pdb`, `top_all36_cgenff.rtf`, `top_all36_lipid.rtf`, `top_all36_prot.rtf`, `top_all36_water_ions.rtf`.
- Recent work included an installed-package NAMD resource resolver and a POPC tutorial; a prior commit was reported as `b7b46bec` (verify ordering and commit contents with Git).
- A protein-aware POPC solvation test of an installed wheel was reported successful, producing 76,720 atoms. Reproduce before treating as a regression guarantee.
- Workshop notebook work involves `01`, `02`, and planned `03` for a bacteriorhodopsin–POPC example. Confirm exact filenames.

## NAMD setup status (2026-11-07)
- Commit `dbba36f0` packages four CHARMM parameter resources and copies four topology plus four parameter files into `toppar/` beside a generated PSF.
- Commit `cfb2c0e6` updates `scripts/namd_setup_equil.py` to write config-relative PSF/PDB, parameter, restraint, output and restart paths.
- Optional `--protein-equil` generates a four-stage protein-containing workflow; default three-stage generation is preserved. Both generation modes were exercised, including `.conf` files under a separate `configs/` directory.
- **Not yet verified:** actual NAMD execution, force-field compatibility, clean installed-package behaviour for this updated workflow, and finished Tutorial 3 notebook.

## Source-of-truth policy
1. Check `git status`, branch, recent commits, relevant modules and tests before proposing edits.
2. Do not infer function signatures or paths from these notes. Read the actual code.
3. Distinguish **verified in current checkout**, **reported from earlier run**, and **planned**.
4. Keep documentation synchronized with merged changes and successful tests.

## Repository inspection checklist
```bash
git status --short --branch
git log -8 --oneline
find . -maxdepth 3 -iname '*ipynb' -o -iname '*test*'
```

## To verify
- Current package layout, build backend, entry points and installed resource resolution.
- Exact notebook names and location.
- Supported Python versions, optional dependencies and CI configuration.
- Commands for installing wheel and running workshop examples.


## Runtime validation update (2026-11-08)
- Local test environment: `/tmp/shapespyer_namd_test/`, with generated configs in `configs/` and PSF/PDB/toppar in parent directory; NAMD 2.14 MacOSX-x86_64-multicore invoked as `namd2`.
- Apo-bacteriorhodopsin/POPC test: 64,448 atoms. First 10,000-step minimisation completed and produced `configs/bacteriorhodopsin_POPC_solvated_min.coor` (~1.5 MB) and DCD. User inspected structure in VMD and reported it looks reasonable. This is not proof of convergence or force-field correctness.
- Parameter issue: original generated configs reference legacy `par_all27_prot_na.prm`. CHARMM36 water/ion stream was converted to `par_all36_water_ions.prm`; NBFIX entries for absent atom types caused a missing-vdW-type error. A **temporary test-only** pruned copy loaded and ran; bundled repository resource still needs a general fix and tests.
- First minimisation energies (kcal/mol): potential at step 9,000 −6,354.84, at 10,000 −16,428.18; VDW at 10,000 +59,274.58. Energies continue to decrease; convergence and equilibration unverified.
- `configs/min_continue.conf` verified with `bincoordinates bacteriorhodopsin_POPC_solvated_min.coor`, unique output prefix and `minimize 10000`; continuation started, outcome pending.
- Preserve Tutorial 3 uncommitted work. Do not mark temporary test changes as committed or installed-package validated.
## 2026-11-09 — Verified Tutorial 3 development state

**Branch:** `workshop-tutorials`  
**Latest confirmed code commit:** `e9f7b90e`

### Implemented functionality

- `namd-setup-equil` supports an optional four-stage protein-aware workflow: minimisation, equilibration 1, equilibration 2 and production.
- The original three-stage lipid-only workflow remains supported.
- Protein-aware minimisation and equilibration 1 restrain protein backbone and lipid phosphorus atoms.
- Equilibration 2 restrains lipid phosphorus atoms only.
- Production configurations have no positional restraints.
- The workshop-specific CHARMM36 water/ion parameter file is packaged at `scripts/resources/toppar/par_all36_water_ions_workshop.prm`.
- The original parameter resources are retained for compatibility.
- Generated protein-aware configurations use paths relative to their configuration directory.

### Validation evidence

- `bench/NAMD/tests.bsh` passed after the backward-compatibility changes.
- Protein-aware four-stage and default three-stage configuration generation passed.
- A 64,448-atom apo-bacteriorhodopsin–POPC system completed 20,000 minimisation steps and 111 ps of restrained equilibration in total.
- The 100 ps continuation completed at step 111,000 with no fatal NAMD error.
- VMD backbone RMSD and NAMD periodic cell dimensions were analysed.
- A second 100 ps equilibration was launched with protein backbone restraints released; completion remains unverified.

### Important implementation details

The standard generated restart chain uses the suffixes `_min`, `_equil`, `_equil2` and `_prod`. The `_100ps` suffixes used in the temporary validation workspace are manual test identifiers, not part of the standard generator.

The local validation workspace is `/tmp/shapespyer_namd_test/`. It is not a packaged workshop resource or a portable input path.

The workshop-specific water/ion parameter variant has been tested for the current POPC–apo-bacteriorhodopsin–TIP3–NaCl example. Its compatibility with arbitrary molecular systems has not been established.

### Current limitations

- The second equilibration stage is not yet validated.
- The reconstructed protein loop requires further structural assessment.
- Unrestrained production has not yet been tested.
- Tutorial 3 notebook execution and installed-package portability remain to be verified.

**Source-of-truth rule:** Inspect the current repository and generated configurations before changing code. These notes describe the last reported verified state and should not override newer Git history, source code or simulation logs.
