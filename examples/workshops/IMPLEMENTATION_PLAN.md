# Shapespyer — Implementation Plan

Status: **in progress; NAMD configuration generation implemented and tested; workshop tutorial incomplete**  
Updated: 2026-11-09

## Goal
Provide reproducible workshop tutorials that run with an installed Shapespyer package, including a membrane-protein workflow, with an appropriately short live demonstration.

## Planned steps
- [ ] Inspect the current `workshop-tutorials` branch and confirm the installed-package fixes are present.
- [ ] Review notebook `01` and adapt it for the workshop (exact file and scope to verify).
- [ ] Review notebook `02` and its prerequisites (exact file and scope to verify).
- [ ] Finish notebook `03` around apo-bacteriorhodopsin in POPC; protein insertion, loop reconstruction, solvation and PSF validation are complete, but simulation and reproducible notebook are not.
- [x] Extend existing `namd-setup-equil` / `.conf` templates with optional `--protein-equil` four-stage workflow: minimisation (lipid heads + protein backbone restrained); equilibration 1 (same restraints); equilibration 2 (lipid heads only); unrestrained production. Preserve the default three-stage workflow. Configuration generation tested for both modes; actual NAMD execution remains pending.
- [x] Package CHARMM parameter files alongside generated PSF systems (`dbba36f0`) and resolve paths relative to generated NAMD `.conf` files (`cfb2c0e6`).
- [ ] Include a short live NAMD minimisation, using precomputed equilibration and production results for longer stages.
- [ ] Validate all instructions in a clean environment / installed package.
- [ ] Document exact commands, inputs, outputs and runtime expectations.

## Acceptance criteria (proposed)
- Installation from documented source works in a clean environment.
- Notebooks run in sequence without undocumented local files or absolute paths.
- Bundled NAMD resources resolve from installed code.
- Membrane-protein example produces expected outputs and passes relevant checks.
- Workshop instructions distinguish live steps from precomputed data.

## Remaining validation
- [ ] Run NAMD minimisation/equilibration to check force-field compatibility, restart behaviour and physical stability.
- [ ] Verify clean installed-package execution and workshop notebook portability.

## Open design questions
- Exact notebook locations, workshop target platform(s), input structures and NAMD executable availability.
- Which simulation outputs should be shipped or linked, and their provenance.


## Update — 2026-11-08: NAMD runtime validation underway
- [x] Execute first 10,000-step NAMD 2.14 minimisation of the 64,448-atom apo-bacteriorhodopsin/POPC system using a **test-only** CHARMM36 water/ion parameter subset; output `.coor` and DCD generated.
- [x] Inspect initial/final energy trend and visually inspect trajectory in VMD (user reports geometry looks reasonable).
- [ ] Finish additional 10,000-step minimisation from final binary coordinates; evaluate energies and structural quality before equilibration.
- [ ] Establish generally valid CHARMM36 water/ion parameter handling, especially NBFIX entries whose atom types are not otherwise defined; replace legacy `par_all27_prot_na.prm` references where appropriate.
- [ ] Update `scripts/namd_setup_psf.py` packaged parameter list and all relevant `.conf` templates / writer logic; regression-test both lipid-only and protein-aware modes.
- [ ] Test actual equilibration and restart chaining; assess loop geometry and membrane stability.

**Correction to earlier status:** NAMD *minimisation* has now run successfully in a temporary test environment. Equilibration, full force-field compatibility, and production have **not** been validated.

## 2026-11-09 — Runtime validation and Tutorial 3 status

**Implementation status:** The protein-aware four-stage NAMD workflow is implemented, and configuration-generation tests have passed. CHARMM36 workshop parameter integration and backward compatibility were committed in `e9f7b90e`.

### Runtime validation

- [x] Complete 20,000 minimisation steps for the 64,448-atom apo-bacteriorhodopsin–POPC system.
- [x] Complete 11 ps initial restrained equilibration.
- [x] Complete an additional 100 ps restrained NPT equilibration.
- [x] Analyse protein backbone RMSD and periodic cell dimensions.
- [x] Launch 100 ps equilibration stage 2 with protein backbone restraints released.
- [ ] Confirm successful completion and analyse stage 2.
- [ ] Inspect the reconstructed loop after equilibration.
- [ ] Validate unrestrained production dynamics.

### Scientific observations

The completed 100 ps restrained equilibration showed a protein backbone RMSD of 0.367 Å on average and 0.387 Å in the final frame, after alignment to the first trajectory frame.

The periodic cell XY area increased by approximately 3.62%, indicating ongoing membrane relaxation.

These results establish that the restrained simulation completed successfully, but they do not establish full physical equilibration.

### Workshop readiness

- [ ] Complete and execute all Tutorial 3 notebook sections.
- [ ] Validate installation and resource resolution in a clean environment.
- [ ] Document exact input files, commands and expected outputs.
- [ ] Provide precomputed results for simulations too long to execute during the workshop.
- [ ] Confirm reproducibility of the complete protein–membrane workflow.

**Next development priority:** Finish the executable Tutorial 3 notebook while stage-2 equilibration runs. Avoid introducing new simulation functionality unless notebook validation identifies a genuine missing capability.


## 2026-11-09 — Notebook development status (latest; supersedes older pending-runtime wording above)
- [x] Generate Tutorial 3 notebook from `create_tutorial_03.py` (51 cells).
- [x] Exercise insertion, protein extraction/formatting, five-residue `TSKAE` reconstruction, protein preparation, POPC merge and combined PSF generation in the notebook workflow.
- [x] Confirm current combined PDB/PSF atom counts: 30,375 each.
- [ ] Replace MDAnalysis-dependent essential topology checks with standard Python; verify atom ordering and 226 peptide bonds for current notebook output.
- [ ] Complete and check notebook solvation and NAMD configuration sections; reference-system success is not proof of notebook execution.
- [ ] Develop reference trajectory analysis and workshop visualisations; reconcile 907 versus 909 backbone-restraint count.
- [ ] Confirm stage-2 NAMD completion, inspect loop geometry and membrane relaxation, and test unrestrained production.
- [ ] Verify notebook prerequisites, Colab support, portable inputs, clean installation, timings and precomputed trajectory provenance.
- [ ] Run final integrated notebook validation and carefully commit selected files only.

**Dependency policy:** MDAnalysis is optional for analysis; it should not be introduced as a core Shapespyer dependency for essential PDB/PSF validation. **Current priority:** finish notebook development before exhaustive end-to-end checks.

## 2026-11-09 — Tutorial 3 completion checkpoint

### Completed
- [x] Build and validate the 64,448-atom apo-bacteriorhodopsin–POPC reference system.
- [x] Implement and test the optional four-stage protein-aware NAMD configuration workflow.
- [x] Complete 20,000 minimisation steps.
- [x] Complete 111 ps of restrained equilibration stage 1.
- [x] Complete 100 ps of equilibration stage 2 with protein backbone restraints released.
- [x] Implement and test Section 10.1 membrane-area analysis using NAMD XST files.
- [x] Correct the reference protein-backbone restraint count to 909.

### Remaining
- [ ] Confirm completion of the 100 ps unrestrained production test.
- [ ] Analyse production protein-backbone RMSD and reconstructed-loop geometry.
- [ ] Complete Tutorial 3 analysis and interpretation sections.
- [ ] Regenerate and validate the complete notebook.
- [ ] Select and document portable reference datasets for workshop participants.
- [ ] Verify clean installed-package execution and workshop prerequisites.
- [ ] Review Git changes and create a focused checkpoint commit.
- [ ] Test Tutorial 3 end-to-end in Google Colab, verifying Shapespyer installation, dependencies, input/output paths, resource availability, and notebook execution in a clean environment.

**Workshop strategy:** Keep live NAMD execution short and provide precomputed longer simulations. Do not interpret short-term stability as proof of equilibration.

## 2026-11-09 — Tutorial 3 implementation checkpoint

### Implementation completed
- Apo-bacteriorhodopsin insertion into a 200-POPC bilayer.
- Reconstruction of missing protein residues 157–161.
- Combined PDB/PSF generation and peptide-connectivity checks.
- Solvation and ionisation of the 64,448-atom reference system.
- Protein-aware NAMD configuration generation.
- Successful execution of minimisation (20,000 steps),
  equilibration 1 (111 ps), equilibration 2 (100 ps),
  and unrestrained NPT production (100 ps).
- Reference membrane-area and protein/loop RMSD analysis.
- Generation of the 58-cell Tutorial 3 notebook.
- Assembly of the 114-cell combined Colab test notebook.
- Preparation of four small reference datasets for distribution.

### Remaining acceptance checks
- Review generated notebook code and Git changes.
- Commit and push the intended workshop files.
- Confirm that Colab downloads all required input and reference files.
- Execute Tutorials 1–3 end-to-end in Colab.
- Fix any problems identified during execution.

### Delivery scope
The workshop teaches molecular-system construction and preparation.
Reference simulation analysis is intentionally brief.

The 100 ps production test confirms successful execution but does not
establish equilibrium, convergence or reconstructed-loop accuracy.
