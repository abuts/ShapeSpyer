# Shapespyer — Project Context

Status: **initial draft, reconstructed from conversations; verify against repository**  
Baseline branch: `workshop-tutorials`  
Last updated: 2026-11-07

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
