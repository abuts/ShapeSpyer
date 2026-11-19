# Shapespyer — Project Context

Status: **initial draft, reconstructed from conversations; verify against repository**  
Baseline branch: `workshop-tutorials`  
Last updated: 2026-11-09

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


## 2026-11-09 — Tutorial 3 notebook development context
- Working directory: `examples/workshops/`; branch reported as `workshop-tutorials`.
- Notebook generator: `create_tutorial_03.py`; generated notebook: `03_Building_and_Preparing_a_Membrane_Protein_System.ipynb` (51 cells at last regeneration).
- Workshop input protein: `inputs/bacteriorhodopsin_protein.pdb`; notebook outputs: `outputs/tutorial_03/`. The `--prot` argument is resolved relative to the command's working directory, not the `--dio` input directory.
- Protein PDB extraction from Shapespyer requires attention to nonstandard residue-name alignment; the notebook generator currently realigns extracted protein records for PDBFixer. Four-character `POPC` is checked using tokenised residue names, not `line[17:20]`.
- Current notebook workflow tested: insertion of apo-bacteriorhodopsin into 200 POPC; PDBFixer reconstruction of `TSKAE` at `(0, 152)` (227 residues); protein preparation (3,575 atoms); combination with 26,800 POPC atoms; PSF generation; matching PDB/PSF counts (30,375).
- Existing independently validated **reference** solvated system: 64,448 atoms, 11,337 TIP3 waters, 31 SOD and 31 CLA; do not assume the new notebook's solvation section has reproduced it yet.
- Notebook cell 30 currently imports MDAnalysis; avoid adding it to core project dependencies. Rewrite essential checks using standard Python, then verify PDB/PSF ordering and peptide connectivity.
- Previously validated NAMD reference run: 20,000 minimisation steps and 111 ps restrained equilibration. Stage 2 completion, loop geometry and unrestrained production remain unverified.
- Reconcile reference restraint count (909 protein backbone atoms) with notebook text reportedly stating 907 before workshop release.
- Git hygiene: do not stage generated simulation outputs indiscriminately; user plans to push MD files only after Tutorial 3 is complete. Inspect checkout and `git status` before any repository edits.

## 2026-11-09 — Tutorial 3 production validation and workshop checkpoint

Tutorial 3 builds an apo-bacteriorhodopsin/POPC membrane system using
existing Shapespyer commands, including protein insertion, reconstruction
of missing residues 157–161, topology preparation, solvation, ionisation
and protein-aware NAMD configuration generation.

### Verified simulation workflow

The 64,448-atom reference system completed:
- 20,000 minimisation steps.
- 111 ps equilibration with protein backbone and lipid P restraints.
- 100 ps equilibration with lipid P restraints only.
- 100 ps unrestrained NPT production.

VMD analysis of 100 production frames, aligned on the protein backbone
to the first production frame, gave mean RMSDs of 1.051 Å for the
backbone and 2.137 Å for the reconstructed loop (residues 157–161).

These are short-run validation results, not evidence of equilibrium,
convergence or correct reconstructed-loop geometry.

### Notebook and reference data

- Generator: examples/workshops/create_tutorial_03.py
- Tutorial 3: 03_Building_and_Preparing_a_Membrane_Protein_System.ipynb
  (58 cells).
- Combined test notebook: Shapespyer_Workshop_Colab_Test.ipynb
  (114 cells, Tutorials 1–3).
- Four small reference datasets are stored in
  outputs/tutorial_03/reference/: three NAMD XST files and one RMSD DAT file.
- Section 10.1 plots projected simulation-cell area for the three stages.
- Section 10.2 plots protein backbone and reconstructed-loop RMSD.
- Colab setup downloads the input structures and reference datasets
  from the workshop-tutorials GitLab branch.

### Current status and next actions

Notebook structure and Colab setup syntax have been checked, but
complete notebook execution remains untested. Colab runtime allocation
was unavailable on 9 November 2026.

The workshop focuses on building and preparing systems. Production
analysis is deliberately brief and optional.

Next: update remaining progress/planning documentation, review and
commit the workshop changes, push the required reference files,
and perform end-to-end Colab testing when a runtime is available.

For detailed implementation history, consult tutorial_03_progress.md.
