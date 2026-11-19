# Tutorial 3 — Implementation plan and next actions

**Location in repository:** `examples/workshops/`. **Status:** updated 2026-11-09 (reference NAMD runs completed through restrained equilibration 1; notebook in progress). See `tutorial_03_progress.md` for validated results and exact commands.

## Goal

Produce a fully reproducible workshop notebook/tutorial for a POPC bilayer with inserted apo-bacteriorhodopsin, CHARMM36/NAMD preparation, solvation, minimisation, and equilibration. Prefer the **existing Shapespyer CLI** throughout; only extend it where a genuine capability is missing.

## Completed milestones

- [x] Insert bacteriorhodopsin into a 200-POPC bilayer using `shape`.
- [x] Identify 1C3W sequence deletion relative to UniProt P02945: `TSKAE` at 157–161.
- [x] Reconstruct missing residues on the inserted protein using PDBFixer.
- [x] Verify no close loop–POPC heavy-atom contacts (<3 Å).
- [x] Prepare reconstructed protein using `namd-prepare-protein` (227 residues; 3,575 atoms).
- [x] Merge with original POPC coordinates (30,375 atoms total).
- [x] Generate PSF using `namd-setup-psf`.
- [x] Verify all 226 consecutive protein peptide bonds are present.
- [x] Inspect `namd-solvate --help` to establish its real interface.

## Completed since initial plan (2026-11-06)

- [x] Correct `namd-solvate` salt-pair counts using initial TIP3 water count and molar concentration (`round(n_waters * saltconc / 55.5)`).
- [x] Fix distinct ion placement, combined salt/neutralisation, charged zero-salt handling, ion formatting and serial numbering; clarify CLI concentration units.
- [x] Pass 15 relevant Python tests and full `bench/NAMD/tests.bsh`; update the intentionally changed POPC solvated PDB/PSF benchmark references.
- [x] Regenerate protein-aware 0.15 M solvated bacteriorhodopsin–POPC PDB and PSF.
- [x] Validate 64,448 atoms in both PDB/PSF, 11,337 TIP3 waters, 31 SOD, 31 CLA, net PSF charge 0, unique/consecutive serials, and all 226 protein peptide bonds.

The older 64,532-atom / 10-pair output is **superseded**. See `tutorial_03_progress.md` sections 6–8 for exact commands and validation evidence.

## NAMD setup completed (2026-11-07)

- [x] Reuse and extend `namd-setup-equil` rather than creating a separate workflow. The opt-in `--protein-equil` mode generates four stages; default mode still generates three.
- [x] In protein mode, minimisation and equilibration 1 restrain lipid P atoms and protein backbone; equilibration 2 restrains lipid P atoms only; production has no positional restraints.
- [x] Copy CHARMM `.rtf` and `.prm` resources into `toppar/` beside generated PSF files (`dbba36f0`).
- [x] Generate paths relative to each NAMD configuration file (`cfb2c0e6`).
- [x] Test both three-stage and four-stage configuration generation, including configs in a subdirectory separate from PSF/PDB and `toppar/`. Verify the restart chain and restraint-file references.

## Next tasks (in order)

1. Run a short NAMD minimisation using the generated files; inspect parameter compatibility, initial energies and any runtime errors.
2. Run/check equilibration stages and restart chaining; examine repaired loop geometry, clashes, membrane properties and stability. **Not yet performed.**
3. Complete the reproducible Tutorial 3 notebook, replacing remaining inline steps with documented, verified instructions and precomputed longer-stage results as appropriate.
4. Validate the installed-package workflow and workshop runtime expectations.

## Remaining caveats

- Retinal is absent: this is **apo-bacteriorhodopsin**.
- Loop geometry is connected but not yet physically relaxed or validated by simulation.
- Ion concentration uses a water-count bulk-molarity approximation, not an independently measured accessible aqueous volume.
- Both configuration-generation paths have been tested; actual NAMD execution and broader regression tests remain pending.

## Resume point

**Next:** run the generated minimisation configuration and diagnose any NAMD/force-field issues before proceeding to equilibration. Continue one step at a time; do not treat successful configuration generation as proof of simulation stability.


## 2026-11-08 — Updated simulation-validation checklist
- [x] Run first 10,000 NAMD minimisation steps in a temporary test directory with a CHARMM36 water/ion test parameter subset.
- [x] Confirm binary coordinate output and visually inspect trajectory in VMD (appears reasonable).
- [ ] Complete second 10,000-step minimisation from first run's final `.coor` (launched; result pending).
- [ ] Evaluate whether energy/forces have sufficiently relaxed; inspect loop and protein–lipid contacts before equilibration.
- [ ] Resolve CHARMM36 water/ion NBFIX compatibility generally and integrate with packaged parameters, PSF resource copying and `.conf` templates/writer.
- [ ] Validate protein-aware equilibration stages and restarts, as well as lipid-only regression.
- [ ] Finish notebook with verified reproducible steps and workshop-appropriate precomputed data.

**Status correction:** First actual NAMD minimisation completed on 2026-11-08; statements above saying NAMD has not run are historical and superseded for minimisation only.

## 2026-11-09 — Updated milestones and remaining work

### Completed

- [x] Build the apo-bacteriorhodopsin–POPC system and reconstruct the missing `TSKAE` loop.
- [x] Generate and validate the combined PDB/PSF topology.
- [x] Solvate and ionise the system at nominal 0.15 M NaCl.
- [x] Implement the optional four-stage protein-aware NAMD workflow.
- [x] Integrate the workshop-specific CHARMM36 water/ion parameter file.
- [x] Validate protein-aware and default lipid-only configuration generation.
- [x] Pass the NAMD benchmark suite after the backward-compatibility fix.
- [x] Complete 20,000 minimisation steps.
- [x] Complete initial 11 ps restrained equilibration.
- [x] Complete an additional 100 ps restrained NPT equilibration.
- [x] Analyse the first-stage trajectory using VMD and NAMD XST data.
- [x] Launch a second 100 ps equilibration with protein backbone restraints released.

### Remaining

- [ ] Verify successful completion of equilibration stage 2.
- [ ] Analyse stage-2 protein backbone RMSD and membrane dimensions.
- [ ] Inspect reconstructed-loop geometry and protein–lipid contacts.
- [ ] Evaluate whether additional equilibration is needed before production.
- [ ] Validate an unrestrained NAMD production run.
- [ ] Complete Tutorial 3 notebook sections covering protein preparation, solvation, NAMD configuration and analysis.
- [ ] Verify notebook commands, paths, dependencies and output files in a clean environment.
- [ ] Decide which precomputed trajectories and analysis results to distribute for the workshop.
- [ ] Commit the completed tutorial, documentation and selected workshop assets without accidentally including temporary simulation outputs.

### Workshop delivery strategy

Participants should execute the structure-building and preparation workflow, with a short live minimisation demonstration where practical.

Longer equilibration and production simulations should be provided as precomputed reference results, accompanied by the exact input configuration, simulation conditions and provenance.

The tutorial must distinguish between successful NAMD execution, structural relaxation and evidence of physical equilibration. In particular, low protein RMSD under positional restraints must not be interpreted as evidence of unrestrained protein stability.

**Current status:** The first restrained equilibration stage is complete. The second equilibration stage is running. The reproducible notebook and unrestrained production validation remain unfinished.


## 2026-11-09 — Current notebook implementation and next priorities
**Notebook:** `03_Building_and_Preparing_a_Membrane_Protein_System.ipynb` (51 cells)  
**Generator:** `create_tutorial_03.py`  
**Working paths:** `examples/workshops/inputs/` and `examples/workshops/outputs/tutorial_03/`

### Tested in current notebook workflow
- [x] Insert protein into a POPC bilayer; extract and normalise protein PDB records.
- [x] Reconstruct `TSKAE` and verify the 227-residue sequence junction.
- [x] Prepare protein with `namd-prepare-protein` (3,575 atoms).
- [x] Combine protein and 200 POPC molecules (30,375 atoms).
- [x] Generate combined PSF; verify PDB and PSF atom counts match.

### Still to implement or verify
- [ ] Remove MDAnalysis from essential PSF/PDB checks; validate atom order and 226 peptide bonds for the new files.
- [ ] Complete and test notebook solvation, solvated PSF and NAMD configuration sections.
- [ ] Write reference trajectory analysis and visualisations.
- [ ] Reconcile 907 versus 909 restrained backbone atoms against generated `.fix` files.
- [ ] Check notebook prerequisites, Colab/installed-package portability and workshop runtime.
- [ ] Validate stage-2 completion, loop geometry, membrane relaxation and unrestrained production separately from notebook development.
- [ ] Complete final end-to-end notebook test and select precomputed reference assets with provenance.
- [ ] Commit finished tutorial/documentation without accidentally staging temporary MD files.

**Strategy:** Keep live NAMD execution short and supply documented precomputed longer trajectories. Do not add MDAnalysis as a core Shapespyer dependency solely for validation. Earlier statements that *no* NAMD run has occurred are historical and superseded by the completed reference-system minimisation and restrained equilibration.

## 2026-11-09 — Final workshop preparation checkpoint

### Completed
- Built and validated the 64,448-atom apo-bacteriorhodopsin/POPC reference system.
- Completed 20,000 NAMD minimisation steps.
- Completed 111 ps first-stage equilibration with protein backbone and lipid phosphorus restraints.
- Completed 100 ps second-stage equilibration with lipid phosphorus restraints only.
- Completed 100 ps unrestrained NPT production.
- Calculated protein backbone and reconstructed-loop RMSD from 100 production frames.
- Added four small reference datasets: three XST files and one RMSD DAT file.
- Updated the Tutorial 3 generator and regenerated the 58-cell notebook.
- Rebuilt the 114-cell combined Colab test notebook with reference-data downloads.
- Verified notebook structure, setup syntax and local reference-file availability.

### Remaining before workshop delivery
1. Update the project implementation plan and technical decisions.
2. Review Git changes and commit only intended workshop files.
3. Push the workshop-tutorials branch so Colab can download the reference data.
4. Run the combined notebook end-to-end in Colab when runtime access is restored.
5. Correct any issues discovered during notebook execution.

### Scope and scientific limitations
The workshop focuses on building and preparing molecular simulation systems.
Production analysis is an optional, brief demonstration.

The completed 100 ps production run demonstrates successful execution,
not physical equilibration, convergence or validation of the reconstructed
protein loop.

Do not add extensive trajectory analysis to the workshop notebook.
Discuss possible longer-term analyses orally.
