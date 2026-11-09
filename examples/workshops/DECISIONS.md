# Shapespyer — Technical Decisions

Status: **initial draft; verify rationale with repository history**  
Updated: 2026-11-09

## D-001 — Ship NAMD topology resources with workshop installation
**Observed implementation:** Commit `0d2a988d` added five files under `scripts/resources/toppar/`.  
**Rationale (inferred; verify):** Avoid dependence on resource files existing at developer-specific external paths when running installed workflows.  
**Evidence:** Commit title and reported successful pipeline run.  
**Follow-up:** Inspect resolver implementation and packaging manifest; record actual resource lookup mechanism.

## D-002 — Keep live workshop NAMD runs short
**Plan from prior discussion:** Show a short live minimisation, and provide precomputed equilibration/production outputs.  
**Rationale:** Keep the tutorial practical within workshop time limits.  
**Follow-up:** Confirm input files, timings, output provenance and execution environment.

## D-003 — Reuse existing NAMD setup with optional protein-aware equilibration
**Date:** 2026-11-07  
**Status:** implemented; runtime validation pending  
**Context:** Tutorial 3 requires a membrane-protein workflow without breaking lipid-only workshop examples.  
**Decision:** Extend `namd-setup-equil` with opt-in `--protein-equil` and a second equilibration stage. Restrain lipid P + protein backbone during minimisation and equilibration 1, lipid P only during equilibration 2, and neither in production. Retain default three-stage generation.  
**Consequences:** Existing templates and restart chaining are reused; four-stage generation verified, NAMD simulation not yet tested.  
**Verification / links:** `scripts/namd_setup_equil.py`; `examples/workshops/tutorial_03_progress.md`.

## D-004 — Bundle CHARMM parameters and resolve paths from each NAMD config
**Date:** 2026-11-07  
**Status:** implemented; runtime validation pending  
**Context:** NAMD resolves relative paths from the configuration directory, which can differ from the structure/parameter directory.  
**Decision:** Copy four `.rtf` and four `.prm` resources to `toppar/` beside the PSF and rewrite paths relative to each generated `.conf`.  
**Consequences:** Supports configurations in a subdirectory and restart chaining across stages; does not establish parameter-set physical compatibility.  
**Verification / links:** commits `dbba36f0`, `cfb2c0e6`; configuration-generation tests in `tutorial_03_progress.md`.

## Decision entry template
### D-XXX — Title
**Date:**  
**Status:** proposed / accepted / superseded  
**Context:**  
**Decision:**  
**Alternatives considered:**  
**Consequences:**  
**Verification / links:**


## D-005 — Test CHARMM36 water/ion parameters before replacing legacy parameters
**Date:** 2026-11-08  
**Status:** provisional; repository integration pending  
**Context:** Generated NAMD templates load `par_all27_prot_na.prm` alongside CHARMM36 lipid/protein files. A CHARMM36 water/ion stream was converted to a NAMD-readable `.prm` for local testing.  
**Observed test:** A test-only copy removed NBFIX entries referencing types unavailable in the loaded parameter set (`POT`, `OCL`, `OC2D2`, `OG2D2`), retaining `SOD CLA` and `SOD OC`. Without this pruning, NAMD reported missing vdW parameters for `OC2D2`. With it, the 10,000-step minimisation completed.  
**Decision pending:** Determine a robust general-purpose approach for NBFIX and parameter compatibility; do **not** assume the test-only pruning is safe for all future systems. Update the bundled resource, `namd_setup_psf.py` resource list, and NAMD templates/configuration generation only after validation.  
**Verification:** Local `/tmp/shapespyer_namd_test/` NAMD run; no repository change claimed.

## D-006 — Continue minimisation before equilibration
**Date:** 2026-11-08  
**Status:** provisional test workflow  
**Context:** First 10,000 minimisation steps completed; potential energy was still decreasing by ~10,073 kcal/mol between steps 9,000 and 10,000.  
**Action:** Create `configs/min_continue.conf` using final `*_min.coor` as `bincoordinates`, retaining original PDB as `coordinates`, setting a distinct `_min_continue` output prefix and `minimize 10000`.  
**Verification:** Continuation configuration settings checked; continuation launched, result pending.

## D-007 — Preserve original CHARMM parameters and introduce a workshop-specific variant

**Date:** 2026-11-09

**Status:** Implemented; configuration tests passed; further runtime validation pending.

**Context:** The original NAMD workshop templates mixed CHARMM36 lipid/protein parameters with CHARMM27 protein/nucleic-acid parameters. The extracted CHARMM36 water/ion resource contained NBFIX entries referencing atom types unavailable in the loaded parameter set, causing a NAMD startup failure.

**Decision:** Retain the original `par_all36_water_ions.prm` and `par_all27_prot_na.prm` resources. Introduce `par_all36_water_ions_workshop.prm`, matching the parameter variant used in successful local NAMD testing. Remove only the five unused entries identified during that investigation. Update workshop templates and the PSF resource-copying function without modifying benchmark templates.

**Scope:** Validated for the current POPC–apo-bacteriorhodopsin–TIP3–NaCl example; not a general replacement for the complete CHARMM36 water/ion parameter set.

**Verification:** Wheel packaging, resource copying, protein-aware four-stage generation and default three-stage generation passed on 2026-11-09. Further NAMD runtime validation is pending.

## D-008 — Use staged positional restraints for protein–membrane equilibration

**Date:** 2026-11-09

**Status:** Implemented; stage-1 runtime validated, stage-2 validation ongoing.

**Context:** Tutorial 3 introduces apo-bacteriorhodopsin into a POPC bilayer. The initial structure contains a reconstructed five-residue protein loop and newly assembled protein–lipid and solvent interactions. Releasing all positional restraints immediately could introduce large structural changes before the surrounding environment has relaxed.

**Decision:** Use the existing `namd-setup-equil --protein-equil` four-stage workflow:

1. Minimisation: restrain protein backbone and lipid phosphorus atoms.
2. Equilibration 1: retain protein backbone and lipid phosphorus restraints.
3. Equilibration 2: release protein backbone restraints while retaining lipid phosphorus restraints.
4. Production: remove positional restraints.

**Rationale:** This approach allows progressive relaxation of the protein and surrounding membrane while preserving a consistent NAMD restart chain.

**Validation:**

- 20,000 minimisation steps completed.
- Initial 11 ps restrained equilibration completed.
- Additional 100 ps restrained NPT equilibration completed at step 111,000.
- Protein backbone RMSD averaged 0.367 Å during the 100 ps continuation.
- Periodic cell XY area increased by 3.62%, indicating continued relaxation.
- A 100 ps second equilibration stage was launched with protein backbone restraints removed; its outcome remains pending.

**Scientific limitations:** Small backbone RMSD under positional restraints does not demonstrate unrestrained protein stability. Successful simulation execution does not establish that the reconstructed loop is physically realistic or that the membrane has reached equilibrium.

**Consequences:** Tutorial 3 will describe the staged protocol and provide precomputed longer simulations rather than requiring participants to complete all stages during the workshop.

**Follow-up:** Validate stage 2, assess protein-loop geometry and membrane relaxation, and test unrestrained production before presenting the workflow as fully validated.


## D-009 — Keep MDAnalysis optional for workshop validation
**Date:** 2026-11-09  
**Status:** accepted for Tutorial 3 development; notebook implementation pending  
**Context:** Notebook cell 30 imports MDAnalysis, which is absent from the current `uv run` environment. The package is not required for basic PSF/PDB structural checks.  
**Decision:** Do not add MDAnalysis to Shapespyer's core dependencies solely for Tutorial 3. Implement essential atom-count, atom-order and PSF peptide-connectivity checks with Python's standard library. Consider MDAnalysis only for optional trajectory analysis, with explicit workshop installation instructions if used.  
**Verification:** Combined PDB/PSF atom counts match at 30,375. Atom ordering and peptide connectivity have not yet been rerun for the current notebook-generated files.

## D-010 — Defer comprehensive notebook validation until notebook completion
**Date:** 2026-11-09  
**Status:** accepted workflow decision  
**Decision:** Validate new notebook sections incrementally as practical, complete the notebook including reference trajectory analysis, then run an integrated end-to-end workshop test. Do not mistake previously validated reference-system results for a successful current-notebook execution.

## D-011 — Use unrestrained production for protein stability assessment

**Date:** 2026-11-09
**Status:** Accepted

**Context:** Tutorial 3 includes staged equilibration of apo-bacteriorhodopsin in POPC. Protein backbone restraints during equilibration 1 artificially limit structural fluctuations.

**Decision:** Defer the main protein-backbone RMSD and reconstructed-loop stability analysis until the unrestrained production trajectory is available. Use equilibration trajectories primarily to assess initial relaxation and simulation behaviour.

**Rationale:** Unrestrained dynamics provide a more informative preliminary assessment of protein structural stability than restrained equilibration.

**Limitation:** A 100 ps production test can identify early instability but cannot establish long-term structural stability or thermodynamic convergence.

## D-012 — Provide precomputed reference data for workshop analysis

**Date:** 2026-11-09
**Status:** Accepted

**Decision:** Use portable reference datasets for Tutorial 3 analysis rather than requiring participants to complete lengthy NAMD simulations during the workshop.

**Implementation:** Section 10.1 reads NAMD XST files using NumPy and Matplotlib. Reference files are stored under `outputs/tutorial_03/reference/` during development.

**Release requirements:** Document simulation provenance, decide which reference files to distribute, and test notebook execution both locally and in Google Colab.

## D-013 — Keep Tutorial 3 focused on system building

**Date:** 2026-11-09

**Decision:** Tutorial 3 will focus on constructing and preparing an
apo-bacteriorhodopsin/POPC membrane system, rather than teaching
extensive molecular dynamics trajectory analysis.

**Implementation:**
- Demonstrate protein insertion, missing-residue reconstruction,
  PDB/PSF preparation, solvation, ionisation and NAMD configuration.
- Include two brief reference analyses: projected simulation-cell area
  and protein/reconstructed-loop RMSD.
- Distribute three small NAMD XST files and one RMSD DAT file.
- Do not distribute the approximately 74 MB production DCD trajectory.
- Discuss additional analyses and longer simulations orally.

**Rationale:** Workshop time is limited, and participants should
prioritise learning how to build and prepare molecular systems.
Precomputed reference data allows basic validation concepts to be
illustrated without waiting for production simulations.

**Scientific limitation:** Successful completion of 100 ps unrestrained
production does not establish equilibrium, convergence or accuracy
of the reconstructed loop.

**Outstanding:** Complete end-to-end testing of the combined notebook
in Google Colab when runtime access is available.
