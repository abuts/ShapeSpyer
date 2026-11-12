# Shapespyer — Progress and Issues

Status: **historical reports, not revalidated against current checkout**  
Updated: 2026-11-09

## Completed / reported
- **2026-11-04:** `workshop-tutorials` branch pipeline reported fixed.
- **2026-11-04:** Commit `0d2a988d` bundled five topology/water resource files under `scripts/resources/toppar/`.
- **2026-11-04:** User confirmed the pipeline was working after the resource fix.
- **2026-11-04:** Earlier local validation was reported as 871 tests passing, Ruff clean and NAMD regression passing. Preserve exact commands/logs when available.
- **2026-11-04:** Installed-wheel protein-aware POPC solvation was reported successful with 76,720 atoms (POPC 34,304; PROT 3,503; WT1 29,937; WT2 8,952; 12 CL; 12 NA). Check counts against artifacts.
- **2026-11-04:** Prior commit `b7b46bec` was associated with the NAMD resolver/POPC tutorial; inspect Git history for exact details.

## 2026-11-06 — Tutorial 3 solvation/ionisation validation
- Updated `scripts/namd_solvate.py`: water-count-based 0.15 M ion-pair calculation, distinct ion positions, single-pass neutralisation + salt, charged zero-salt handling, corrected PDB ion records/serials and CLI units.
- Reported **15 relevant Python tests passing** and **full `bench/NAMD/tests.bsh` passing** after updated reference solvated POPC PDB/PSF.
- Rebuilt and checked final apo-bacteriorhodopsin–200 POPC system: **64,448 PDB/PSF atoms**, 11,337 waters, 31 SOD, 31 CLA, net charge 0.0, 226/226 peptide bonds.
- **Superseded next action:** the optional protein-aware equilibration workflow has since been implemented and configuration generation tested (see 2026-11-07).
- Detailed commands, superseded results and scientific caveats: `examples/workshops/tutorial_03_progress.md` and `tutorial_03_plan.md` (when placed under `examples/workshops/`).

## 2026-11-07 — NAMD parameter packaging and configuration paths
- Commit `dbba36f0` (`Package NAMD parameter files with generated PSF systems`): `namd_setup_psf.py` copies four CHARMM topology files and four parameter files into `toppar/` next to generated PSF systems; added packaged parameter resources (`par_all27_prot_na.prm`, `par_all36_cgenff.prm`, `par_all36_lipid.prm`, `par_all36_prot.prm`). The current templates reference lipid, protein and protein/nucleic-acid parameter files; packaging CGenFF does not mean it is loaded by those templates.
- Commit `cfb2c0e6` (`Fix NAMD config paths relative to generated input files`): `namd_setup_equil.py` resolves PSF, PDB, CHARMM parameter, restraint, output and restart paths relative to each generated `.conf` directory.
- Optional `--protein-equil` produces minimisation → equilibration 1 → equilibration 2 → production; default mode remains minimisation → equilibration → production. In protein mode, minimisation/equilibration 1 restrain lipid phosphorus atoms and protein backbone; equilibration 2 restrains lipid phosphorus atoms; production is unrestrained.
- Tested successful three-stage and four-stage configuration generation using copied bacteriorhodopsin–POPC PSF/PDB under `/tmp/shapespyer_namd_test`, including four `.conf` files in a `configs/` subdirectory while inputs and `toppar/` remain in the parent. Inspected generated paths and restart chain; `python -m py_compile scripts/namd_setup_equil.py` and `git diff --check -- scripts/namd_setup_equil.py` passed before commit.
- These are **configuration-generation checks**, not actual NAMD minimisation/equilibration runs. Force-field compatibility and simulation stability have not yet been validated.

## In progress
- Workshop notebook revisions and bacteriorhodopsin–POPC example.

## Issues / verification tasks
- [ ] Verify commit history, current branch and whether commits were pushed.
- [ ] Record/reproduce complete installed-package tests and actual NAMD execution; configuration-generation checks are documented above.
- [ ] Check notebook dependencies, portability and expected outputs.
- [ ] Determine whether any unresolved CI or packaging issues remain.

## Session log template
### YYYY-MM-DD — Topic
**Branch / commit:**  
**Files changed:**  
**Implemented:**  
**Test commands and results:**  
**Known issues:**  
**Next action:**


## 2026-11-08 — CHARMM36 parameter investigation and first actual NAMD minimisation
**Environment:** Local NAMD 2.14; test workspace `/tmp/shapespyer_namd_test/`; no repository modifications established by this test.

**Parameter diagnosis:** Extracted NAMD-readable CHARMM36 water/ion `.prm` from `toppar_water_ions_namd.str`. Initial attempt failed with `DIDN'T FIND vdW PARAMETER FOR ATOM TYPE OC2D2` due to an NBFIX pair referencing a type not present in the loaded parameter files. Temporary test copy pruned irrelevant NBFIX pairs (POT CLA, SOD OCL, SOD OC2D2, SOD OG2D2); retained SOD CLA and SOD OC. The repository resource was not equivalently fixed.

**Completed:** NAMD minimisation of 64,448-atom bacteriorhodopsin–POPC system, 10,000 steps, ~1,635 seconds. Binary coordinates (~1.5 MB) and DCD written; normal end of program. VMD visual inspection reported reasonable structure. Initial step contained severe steric overlaps; potential energy fell from ~577,890 at step 1,000 to −16,428 at step 10,000. Final VDW +59,274.58; bond +19,358.92; angle +64,467.85 kcal/mol. Energy fell by ~10,073 kcal/mol in final 1,000 steps; **not converged**. Line-minimiser bracketing and conjugate-gradient restarts observed, without fatal errors.

**In progress:** Verified `configs/min_continue.conf` reads `bacteriorhodopsin_POPC_solvated_min.coor`, uses distinct `_min_continue` output name, and runs another 10,000 steps. NAMD continuation launched; results not yet available.

**Next:** Evaluate continuation energies and structural quality; implement and test general CHARMM36 water/ion parameter handling; update `namd_setup_psf.py` and relevant NAMD config templates/writer; validate actual equilibration/restarts; finish Tutorial 3 notebook.

## 2026-11-09 — CHARMM36 workshop parameter integration

- Added `par_all36_water_ions_workshop.prm`, a system-specific CHARMM36 water/ion parameter variant that omits five unused entries requiring incompatible or unavailable atom types. The original `par_all36_water_ions.prm` is retained.
- Updated the three workshop NAMD templates to load the workshop water/ion parameters instead of `par_all27_prot_na.prm`. Equilibration `consexp` is now 2.
- Extended `copy_forcefield_files()` to distribute the new resource without removing legacy CHARMM27 support.
- Verified Hatchling wheel contents: all four required CHARMM36 parameter resources present.
- Verified `copy_forcefield_files()` copies the new resource and existing parameter files.
- Verified protein-aware four-stage configuration generation, including protein + lipid restraints in equilibration 1 and lipid-only restraints in equilibration 2.
- Verified default three-stage configuration generation and lipid-only restraint-file behaviour.
- Tests used temporary directories and did not modify benchmark references or original simulation inputs.
- The NAMD minimisation was extended to 20,000 steps; an initial 11 ps restrained equilibration completed. A further 100 ps equilibration was launched; its result remains to be checked.
- Workshop template discovery currently depends on running `namd-setup-equil` from `examples/workshops/`.
- Remaining: verify 100 ps equilibration, test newly generated configurations with NAMD, review physical stability, and finish Tutorial 3.
## 2026-11-09 — NAMD configuration backward-compatibility fix

- Fixed a regression in `scripts/namd_setup_equil.py` introduced by configuration-relative path handling.
- Restored legacy output prefixes and original parameter-line formatting for the default three-stage lipid-only workflow.
- Preserved configuration-relative output and force-field paths for the optional `--protein-equil` four-stage workflow.
- Kept benchmark reference files unchanged.
- Validation: `bench/NAMD/tests.bsh` completed with no failures.
- Remaining: recheck final protein-aware configuration generation after this fix and verify the ongoing 100 ps NAMD equilibration.
## 2026-11-09 — Tutorial 3: NAMD runtime validation and equilibration

- Commit `e9f7b90e` integrated the CHARMM36 workshop parameters and fixed NAMD configuration backward compatibility.
- The complete `bench/NAMD/tests.bsh` suite passed with no failures.
- Protein-aware four-stage NAMD configuration generation was successfully rechecked after the compatibility fix.
- Completed 20,000 minimisation steps for the 64,448-atom apo-bacteriorhodopsin–POPC system.
- Completed an initial 11 ps restrained NPT equilibration followed by a further 100 ps at 300 K, using a 1 fs timestep.
- The 100 ps continuation completed normally at step 111,000. Final temperature was 300.53 K and potential energy was approximately −97,196 kcal/mol.
- Periodic cell analysis over 101 XST records showed an XY area increase from 7,945.72 to 8,233.50 Å² (+3.62%) and a box-height decrease from 77.18 to 73.50 Å.
- VMD backbone RMSD analysis over 100 DCD frames, aligned to the first frame, gave a mean of 0.367 Å and final value of 0.387 Å. The protein remained close to its starting conformation under harmonic backbone restraints.
- Equilibration stage 1 restrained 909 protein backbone atoms and 200 POPC phosphorus atoms, with restraint coefficients of 1.
- Equilibration stage 2 uses the standard lipid-only `.fix` file, releasing the protein backbone restraints while retaining the 200 POPC phosphorus restraints.
- A separate 100 ps stage-2 continuation was launched from the completed stage-1 restart at step 111,000, targeting step 211,000. Completion remains pending.
- The local test workspace initially lacked `par_all36_water_ions_workshop.prm`; the packaged resource was copied into its `toppar/` directory before restarting stage 2. This was a test-workspace issue, not a change to the standard generated restart naming.
- Remaining validation: assess stage-2 stability, reconstructed-loop geometry, membrane relaxation, unrestrained production, and end-to-end Tutorial 3 notebook execution.


## 2026-11-09 — Tutorial 3 notebook development (latest)
- Regenerated `examples/workshops/03_Building_and_Preparing_a_Membrane_Protein_System.ipynb` from `create_tutorial_03.py` (51 cells).
- Tested insertion of apo-bacteriorhodopsin into a 200-POPC bilayer, protein extraction and record realignment, `TSKAE` reconstruction, protein preparation (227 residues; 3,575 atoms), and combination with 26,800 POPC atoms.
- Generated the combined PSF and verified 30,375 atoms in both PDB and PSF. This does **not** yet establish atom ordering or peptide connectivity for the current notebook-generated pair.
- MDAnalysis import failed in the `uv run` environment; agreed not to add it to core dependencies. Essential validation will use standard Python.
- Existing reference-system solvation, NAMD minimisation and restrained equilibration results remain documented in `tutorial_03_progress.md`; they are separate from execution of the new notebook.
- Outstanding: notebook topology checks, solvation/configuration sections, reference trajectory analysis, restraint-count discrepancy (907 vs 909), clean-workshop run, stage-2/production scientific validation.
- Next action: finish notebook content, then perform final end-to-end validation. Do not indiscriminately commit or push MD output files.

## 2026-11-09 — Tutorial 3 checkpoint: equilibration and analysis

- Completed both protein-aware NAMD equilibration stages for the 64,448-atom apo-bacteriorhodopsin–POPC reference system.
- Completed 20,000 minimisation steps, 111 ps of equilibration stage 1 and 100 ps of equilibration stage 2.
- Launched a 100 ps unrestrained production test; completion and structural stability remain to be verified.
- Generated and tested Tutorial 3 Section 10.1, which analyses projected simulation-cell area from NAMD XST files using NumPy and Matplotlib.
- Observed approximately 3.6% area growth during equilibration 1, followed by smaller fluctuations during equilibration 2. This does not establish thermodynamic equilibrium.
- Confirmed 909 protein-backbone and 200 POPC phosphorus restraint atoms in the reference stage-1 setup.
- Deferred protein RMSD and reconstructed-loop analysis until production results are available.

**Next:** Complete Tutorial 3, validate the production trajectory, document reference-data provenance and perform an integrated notebook test before workshop release.

## 2026-11-09 — Tutorial 3 production and notebook checkpoint

### Completed
- Validated the 64,448-atom apo-bacteriorhodopsin/POPC reference system through 20,000 minimisation steps, 111 ps first-stage equilibration, 100 ps second-stage equilibration and 100 ps unrestrained NPT production.
- Analysed 100 production frames in VMD, aligning to the first production frame using the protein backbone.
- Measured mean backbone RMSD of 1.051 Å and reconstructed-loop (residues 157–161) RMSD of 2.137 Å.
- Added production XST and RMSD DAT files to the workshop reference directory, alongside the two equilibration XST files.
- Updated create_tutorial_03.py and regenerated the 58-cell Tutorial 3 notebook.
- Added membrane-area and protein/loop RMSD reference plots.
- Rebuilt the 114-cell combined Colab test notebook, preserving its setup cell and four reference-data downloads.
- Validated notebook structure, setup syntax and local reference-file availability.

### Outstanding
- Update the remaining Tutorial 3 planning and technical-decision documentation.
- Review Git status and diff; commit the intended changes without large MD trajectories or unrelated files.
- Push the workshop branch so Colab can retrieve the new reference data.
- Execute the combined notebook end-to-end in Colab once runtime allocation is restored.
- Treat the 100 ps production results as preliminary validation, not evidence of physical equilibration.

The workshop remains focused on system building and preparation.
Production analysis is a brief optional demonstration.
