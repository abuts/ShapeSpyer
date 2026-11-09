# Tutorial 3 — Bacteriorhodopsin in a POPC bilayer: implementation log

**Status:** updated 2026-11-09; reference NAMD minimisation and restrained equilibration completed; notebook under development. **Working branch:** `workshop-tutorials`. **Repository location for these notes:** `examples/workshops/`.

## Objective and scope

Build a reproducible Shapespyer workshop tutorial that inserts bacteriorhodopsin into a POPC bilayer, prepares a CHARMM36/NAMD-compatible system, generates a PSF, solvates/ionises, and minimises/equilibrates. This is presently an **apo-bacteriorhodopsin demonstration**: retinal has not been included or parameterised.

## Existing reusable commands (do not reimplement)

- `uv run shape`: bilayer construction and protein insertion.
- `uv run namd-prepare-protein`: PDBFixer-assisted protein preparation, hydrogens, CHARMM36 atom naming.
- `uv run namd-setup-psf`: CHARMM36 PSF generation.
- `uv run namd-solvate`: protein-aware water and ion addition; water-count-based ion concentration and neutralisation handling updated and validated on 2026-11-06.
- `uv run namd-setup-equil`: existing minimisation/equilibration/production setup from Tutorial 1, now extended with optional `--protein-equil` four-stage generation; actual NAMD runs are pending.

## Completed work, in order

### 1. Protein insertion into the POPC bilayer — completed

```bash
uv run shape -v \
  --dio=examples/NAMD_POPC_Bilayer/inp,examples/workshops/tutorial_03 \
  -i POPC.pdb -o bacteriorhodopsin_POPC -x .pdb -r POPC \
  -s bilayer --zsep 3.0 --nside 10 \
  --prot examples/workshops/bacteriorhodopsin_protein.pdb \
  --alpha 0 --theta 90 --prot-zshift 0.0 \
  --prot-lipid-ratio 0.005 --prot-footprint circle
```

Original inserted structure:
`examples/workshops/tutorial_03/bacteriorhodopsin_POPC_POPC_mi130-1719_mx0-0_bilayer_ns13_zs30A_prot1_alpha0_theta90_fpcircle.pdb`

200 POPC molecules, 26,800 POPC atoms. Protein was extracted to `bacteriorhodopsin_inserted.pdb` and converted to OpenMM-compatible formatting as `bacteriorhodopsin_inserted_openmm.pdb`.

### 2. Missing sequence identified and reconstructed — completed, requires physical relaxation

Original structure: PDB **1C3W**; reference sequence: UniProt **P02945**. Residues **157–161 (`TSKAE`)** are absent from the deposited sequence/coordinates between PHE156 and SER162. PDBFixer does **not** discover this automatically because these residues are not in the deposited SEQRES. A reference-sequence alignment was used to identify the deletion.

Reconstruction used PDBFixer on the **inserted** protein, explicitly adding `['THR','SER','LYS','ALA','GLU']` at `missingResidues[(0, 152)]`, then adding missing atoms. Output: `bacteriorhodopsin_loop_reconstructed.pdb` (227 residues). This insertion index applies to the specific input structure; it must not be hardcoded as a general rule.

Reconstructed peptide C–N distances (Å): 156–157 1.26; 157–158 1.36; 158–159 1.44; 159–160 1.35; 160–161 1.24; 161–162 1.37. Some require minimisation. Nonlocal protein heavy-atom clashes under 2 Å: zero in the earlier preliminary check. Loop-to-POPC check: **36 loop heavy atoms; 26,800 POPC atoms; minimum separation 5.38 Å; zero contacts below 2.0, 2.5, or 3.0 Å**. These checks do not establish that the loop is energetically realistic or free of local/internal clashes.

### 3. Protein preparation — completed

```bash
uv run namd-prepare-protein \
  -i examples/workshops/tutorial_03/bacteriorhodopsin_loop_reconstructed.pdb \
  -o examples/workshops/tutorial_03/bacteriorhodopsin_loop_prepared.pdb \
  --ph 7.0
```

Output reported `Missing residues: []`, `missing_heavy_atoms: []`, `missing_terminal_atoms: []`. Prepared protein: **227 residues, 3,575 atoms**. Residues 156–162 present and peptide C–N distances retained.

### 4. Combined protein–POPC PDB — completed

Preserved POPC coordinate records from the original Shapespyer output, combined them with the newly prepared protein records, and renumbered atom serials. Output:
`examples/workshops/tutorial_03/bacteriorhodopsin_POPC_loop_prepared.pdb`.

Counts: **26,800 POPC atoms + 3,575 protein atoms = 30,375 atoms**. This was an inline terminal script, not yet a reusable CLI/notebook step. The combined PDB must remain in exactly the atom order expected by its PSF.

### 5. PSF generation and validation — completed

```bash
uv run namd-setup-psf \
  -i examples/workshops/tutorial_03/bacteriorhodopsin_POPC_loop_prepared.pdb \
  -o examples/workshops/tutorial_03/bacteriorhodopsin_POPC_loop_prepared.psf
```

Reported completion without error. Independent PSF inspection:

| Metric | Verified value |
|---|---:|
| Total atoms | 30,375 |
| Protein residues, segment `PROT` | 227 |
| POPC residues | 200 |
| Total PSF bonds | 30,223 |
| Consecutive protein peptide bonds checked | 226 |
| Missing consecutive peptide bonds | **0** |
| Loop connections 156–157 through 161–162 | **all 6 connected** |

**Important:** This validates PSF connectivity, not force-field energies, protein stereochemistry, overall clashes, or stability.

### 6. Solvation and ionisation — corrected and validated (2026-11-06)

The first run (historical, **superseded**) produced 64,532 atoms with 11,379 TIP3 waters, 10 SOD and 10 CLA. It used an incorrect volume-based salt count and must **not** be treated as the current simulation input.

Implemented in `scripts/namd_solvate.py`:

- Calculate NaCl pairs from initial TIP3 water count: `round(n_waters * saltconc / 55.5)`, with `saltconc` in M. This is a water-count approximation of bulk molarity, not a geometric accessible-volume calculation.
- Select distinct water molecules for cations and anions (prevent overlapping ion coordinates).
- Add salt pairs and charge-neutralising counterions in one replacement pass, including zero-salt charged cases.
- Write CHARMM-compatible `SOD`/`CLA` records, maintain ion-name mappings and ensure consecutive, unique atom serials.
- Correct CLI help to specify molar concentration; current CLI supports monovalent chloride salts.

Validated 15 relevant Python tests (12 new ionisation tests and 3 existing output tests). The full `bench/NAMD/tests.bsh` suite **passed** after deliberately updating the solvated POPC PDB/PSF references to reflect corrected ion counts. For the lipid-only POPC benchmark, 4,840 initial waters at 0.15 M produce 13 NaCl pairs; zero-salt neutral POPC produces no ions. Charged neutralisation cases were also covered in unit tests. These are reported local test results, not a fresh CI run.

### 7. Final Tutorial 3 solvation and PSF — validated (2026-11-06)

```bash
uv run namd-solvate \
  --inp examples/workshops/tutorial_03/bacteriorhodopsin_POPC_loop_prepared.pdb,examples/workshops/tutorial_03/bacteriorhodopsin_POPC_loop_prepared.psf \
  --layer_type bilayer \
  --out examples/workshops/tutorial_03/bacteriorhodopsin_POPC_solvated.pdb \
  --zlayer 20.0 --cation NA --anion CL --saltconc 0.15

uv run namd-setup-psf \
  --inp examples/workshops/tutorial_03/bacteriorhodopsin_POPC_solvated.pdb \
  --out examples/workshops/tutorial_03/bacteriorhodopsin_POPC_solvated.psf
```

Protein-aware solvation log: lipid z-bounds −17.09 to 17.09 Å; protein-containing structure z-bounds −30.21 to 27.92 Å; bottom hydration −50.21 to −17.09 Å; top 17.09 to 47.92 Å; initial water targets 5,922 + 5,477 = **11,399**. Box dimensions **80.669 × 70.144 × 98.131 Å**. Ion placement: **31 NaCl pairs** at 0.150 M, initial net charge +0. Final 11,337 waters reflect replacement of 62 distinct water molecules.

| Verified property | Value |
|---|---:|
| Total PDB atoms | 64,448 |
| Total PSF atoms | 64,448 |
| Protein atoms / residues | 3,575 / 227 |
| POPC atoms / molecules | 26,800 / 200 |
| TIP3 waters | 11,337 |
| SOD / CLA ions | 31 / 31 |
| Net PSF charge | 0.0 |
| PSF total bonds | 64,234 |
| Protein peptide C–N bonds | 226 (expected 226) |
| Unique, consecutive PDB atom serials | True / True |

Independent PDB composition and PSF parsing confirmed these counts. Peptide C–N connectivity was checked directly in the `!NBOND` section. **This validates topology and composition, not minimised geometry, force-field energetics, periodic boundary behaviour or simulation stability.**

Final files: `examples/workshops/tutorial_03/bacteriorhodopsin_POPC_solvated.pdb` and `.psf`. The previous 64,532-atom outputs are superseded.

### 8. Protein-aware NAMD setup and portable configuration paths — implemented (2026-11-07)

The existing `namd-setup-equil` machinery was extended instead of introducing a separate NAMD workflow. With `--protein-equil`, it generates:

1. Minimisation: lipid phosphorus + protein backbone restraints (`*_lipid_protein.fix`).
2. Equilibration 1: lipid phosphorus + protein backbone restraints (`*_lipid_protein.fix`); restart from minimisation.
3. Equilibration 2: lipid phosphorus restraints (`*.fix`); restart from equilibration 1.
4. Production: no positional restraints; restart from equilibration 2.

Without `--protein-equil`, the original three-stage minimisation → equilibration → production workflow is retained. The restraint files are generated alongside the structure, not in the `.conf` directory.

**Commits:** `dbba36f0` packages four CHARMM `.prm` files and copies topology/parameter resources into `toppar/` alongside the generated PSF; `cfb2c0e6` makes generated configuration references relative to each `.conf` directory (PSF/PDB, `toppar/` parameters, restraint files, output prefixes and restart files).

**Local generation tests:** from the repository root, copied `bacteriorhodopsin_POPC_solvated.psf` and `.pdb` and four parameter files into `/tmp/shapespyer_namd_test/` (test files only; Tutorial 3 inputs were not modified). The following command successfully generated the protein-aware configs in a subdirectory:

```bash
PYTHONPATH=. conda run -n base python scripts/namd_setup_equil.py --struct /tmp/shapespyer_namd_test/bacteriorhodopsin_POPC_solvated --out_min /tmp/shapespyer_namd_test/configs/min.conf --out_equil /tmp/shapespyer_namd_test/configs/equil.conf --out_equil2 /tmp/shapespyer_namd_test/configs/equil2.conf --out_prod /tmp/shapespyer_namd_test/configs/prod_1.conf --protein-equil
```

Default three-stage generation was also tested without `--out_equil2` or `--protein-equil`. Inspection confirmed `../bacteriorhodopsin_POPC_solvated.psf` / `.pdb`, `../toppar/*.prm`, `../*.fix`, local output prefixes, and the min → equil → equil2 → prod restart chain. The Conda `conda-libmamba-solver` entry-point warnings were non-fatal. `python -m py_compile scripts/namd_setup_equil.py` and `git diff --check -- scripts/namd_setup_equil.py` passed before commit.

**Important limitation:** generation and path inspection passed; **NAMD itself has not yet been run** with these configurations. Check force-field compatibility (including the template's mixed parameter-file set), restart behaviour, loop relaxation and simulation stability before treating the system as physically validated. `par_all36_cgenff.prm` is packaged but not currently referenced by the inspected templates.

**Resume point:** execute a short NAMD minimisation with the generated configuration, then validate equilibration stages. Tutorial 3 notebook is still in progress and should not be finalised until the workflow has been exercised.

## Scientific limitations

- Retinal chromophore absent: apo-bacteriorhodopsin demonstration only.
- `TSKAE` sequence restoration inferred from UniProt comparison, not detected from PDB SEQRES by PDBFixer.
- Loop geometry needs minimisation and structural checks; connectivity alone is insufficient.


### 9. First NAMD minimisation and CHARMM36 water/ion parameter diagnosis — 2026-11-08

**Test workspace:** `/tmp/shapespyer_namd_test/`, with `configs/min.conf`, `configs/min_test.log`, PSF/PDB, and `toppar/`. NAMD 2.14 MacOSX-x86_64-multicore (`namd2`). This was a **local test**, not proof that the packaged CLI workflow is fixed.

The generated templates originally referenced `par_all27_prot_na.prm` with CHARMM36 lipid/protein parameters. A CHARMM36 water/ion stream (`~/Downloads/toppar_water_ions_namd.str`) was converted into NAMD `.prm` format with `ATOMS`, `BONDS`, `ANGLES`, `DIHEDRALS`, `IMPROPER`, `NONBONDED`, `NBFIX`, `END`. An initial load failed with `FATAL ERROR: DIDN'T FIND vdW PARAMETER FOR ATOM TYPE OC2D2`, from an NBFIX reference to an atom type absent in the loaded force-field set. For this specific test system (relevant atom types `SOD`, `CLA`, `OC`), the **test-only** copy of `par_all36_water_ions.prm` removed pairs `POT CLA`, `SOD OCL`, `SOD OC2D2`, `SOD OG2D2`, preserving `SOD CLA` and `SOD OC`. A general repository solution is still pending.

**Result:** 10,000 minimisation steps completed normally in ~1,635 s, writing `configs/bacteriorhodopsin_POPC_solvated_min.coor` (~1.5 MB) and `configs/bacteriorhodopsin_POPC_solvated_min.dcd`. User loaded the PSF, initial PDB and minimisation DCD into VMD; appearance reported reasonable, not a quantitative structural validation.

| Step | Potential (kcal/mol) | Bond | Angle | VDW |
|---:|---:|---:|---:|---:|
| 1,000 | 577889.93 | 96988.83 | 258794.07 | 294059.21 |
| 5,000 | 59983.23 | 30319.98 | 97462.40 | 83539.07 |
| 9,000 | -6354.84 | 20688.26 | 68887.50 | 62801.87 |
| 10,000 | -16428.18 | 19358.92 | 64467.85 | 59274.58 |

At step 0, very large steric overlaps caused energy output to be clipped at ~1e11. Energy continues to improve substantially (potential fell ~10,073 kcal/mol from steps 9,000 to 10,000); **minimisation is not demonstrably converged**. NAMD printed line-search brackets and conjugate-gradient restarts, but no fatal errors at completion.

**Continuation:** `configs/min_continue.conf` was created and verified with the original `coordinates` PDB, `bincoordinates bacteriorhodopsin_POPC_solvated_min.coor`, `outputName bacteriorhodopsin_POPC_solvated_min_continue`, and `minimize 10000`. Continuation was launched while these notes were updated; no outcome yet reported. Original run outputs preserved.

**Remaining:** finish/assess continuation; inspect geometry and relaxation; implement robust CHARMM36 water/ion packaging and update `scripts/namd_setup_psf.py` plus NAMD templates/config writer; validate equilibration/restarts and lipid-only regression; finish Tutorial 3 notebook.

**Correction:** Earlier statements that no actual NAMD run had been performed are superseded for *minimisation only*.

### 10. CHARMM36 workshop integration and configuration regression tests — 2026-11-09

Created `scripts/resources/toppar/par_all36_water_ions_workshop.prm`, preserving the original water/ion resource and removing the five unused problematic entries identified in the local NAMD investigation. Updated the workshop minimisation, equilibration and production templates to reference the workshop variant, and changed equilibration `consexp` from 1 to 2. Added the resource to `copy_forcefield_files()` without removing existing parameter resources.

**Verified:** The Hatchling wheel includes the required CHARMM36 parameter resources; the PSF setup copies the new parameter file; the protein-aware four-stage generator produces all configurations and the expected stage-specific restraint files; the default three-stage generator remains operational. Tests ran in temporary directories.

**Simulation progress:** A total of 20,000 minimisation steps and an initial 11 ps restrained equilibration were reported completed successfully. A subsequent 100 ps NPT equilibration was launched; completion and trajectory quality have not yet been verified.

**Limitations:** Configuration-generation tests do not establish physical simulation stability. The workshop-specific parameter file is not intended for arbitrary systems. Template discovery is dependent on the working directory; invoke `namd-setup-equil` from `examples/workshops/` for this tutorial.

**Next:** Inspect the 100 ps run, validate newly generated NAMD inputs at runtime, assess structural relaxation, and complete the notebook.

### 11. Completed restrained equilibration and stage-2 continuation — 2026-11-09

**System:** Apo-bacteriorhodopsin (227 residues) embedded in 200 POPC lipids, with 11,337 TIP3 waters, 31 SOD and 31 CLA ions; 64,448 atoms in total.

**NAMD runtime validation**

- Completed 20,000 minimisation steps.
- Completed an initial 11 ps restrained NPT equilibration and a further 100 ps continuation.
- The 100 ps continuation started at step 11,000 and finished normally at step 111,000.
- Simulation conditions: 300 K, 1 fs timestep, Langevin thermostat and piston, flexible periodic cell.
- Final temperature: 300.53 K.
- Final potential energy: −97,195.75 kcal/mol.
- Final periodic cell volume: 605,127.80 Å³.
- Wall-clock time for the 100 ps continuation: approximately 12.92 hours.

**Membrane dimensions**

The NAMD XST trajectory contained 101 records, sampled every 1,000 steps.

| Quantity | Result |
|---|---:|
| Initial XY area | 7,945.72 Å² |
| Final XY area | 8,233.50 Å² |
| Mean XY area | 8,142.59 Å² |
| XY area change | +3.62% |
| First 20 records, mean area | 8,033.93 Å² |
| Last 20 records, mean area | 8,212.36 Å² |
| Initial box height | 77.18 Å |
| Final box height | 73.50 Å |

The increasing XY area indicates ongoing cell relaxation. These measurements do not establish membrane equilibration.

**Protein backbone RMSD**

The 100-frame DCD trajectory was analysed in VMD, using 909 protein backbone atoms and fitting each frame to the first trajectory frame.

| Quantity | RMSD |
|---|---:|
| Mean | 0.367 Å |
| Final frame | 0.387 Å |
| First 20 frames, mean | 0.324 Å |
| Last 20 frames, mean | 0.381 Å |

The protein remained close to its starting structure during restrained equilibration. Because positional restraints were applied, this does not demonstrate unrestrained conformational stability.

**Restraint scheme**

- Equilibration 1: harmonic positional restraints on 909 protein backbone atoms and 200 POPC phosphorus atoms, with coefficient 1 in the PDB B-factor column.
- Equilibration 2: protein backbone restraints released; the 200 POPC phosphorus atoms remain restrained with coefficient 1.
- Water, ions, protein side chains and other lipid atoms are unrestrained.

**Equilibration 2**

A separate 100 ps continuation was launched from the completed first-stage restart files:

- Configuration: `/tmp/shapespyer_namd_test/configs/equil2_100ps.conf`
- Input restart prefix: `bacteriorhodopsin_POPC_solvated_equil_100ps`
- Output prefix: `bacteriorhodopsin_POPC_solvated_equil2_100ps`
- Initial timestep: 111,000
- Requested steps: 100,000
- Expected final timestep: 211,000

The local test workspace initially lacked `par_all36_water_ions_workshop.prm`, producing a parameter-file startup error. The file was copied from the committed Shapespyer resource directory and the simulation was relaunched.

The `_100ps` suffix is specific to the manual validation runs. The standard generated Shapespyer workflow correctly uses `_equil` → `_equil2` → `_prod` restart naming and does not require modification.

**Status:** Stage 2 launched; completion and physical stability not yet verified.

**Next:** Inspect stage-2 energies, box dimensions, protein backbone RMSD and reconstructed-loop geometry. Then assess readiness for unrestrained production and finish the reproducible workshop notebook.

### 12. Tutorial 3 notebook development — 2026-11-09

**Branch:** `workshop-tutorials`

**Notebook:** `03_Building_and_Preparing_a_Membrane_Protein_System.ipynb`

**Generator:** `create_tutorial_03.py`

The notebook has been regenerated successfully with 51 cells.

**Validated in the current notebook workflow:**

- Shapespyer protein insertion produced 200 POPC molecules and an inserted bacteriorhodopsin structure.
- Corrected extraction of protein atoms from the Shapespyer PDB format.
- Normalised protein PDB formatting for compatibility with PDBFixer.
- Reconstructed the five missing residues `TSKAE` at the expected PHE/SER junction.
- Confirmed 227 residues after reconstruction and verified the restored sequence junction.
- Ran `namd-prepare-protein --ph 7.0` successfully, with no missing residues or heavy atoms reported.
- Corrected POPC residue-name detection in the notebook generator.
- Combined 3,575 prepared protein atoms with 26,800 POPC atoms (200 lipids).
- Generated the combined PSF successfully.
- Verified matching PDB and PSF atom counts: 30,375 atoms.

**Dependency decision:**

MDAnalysis was unavailable in the active `uv run` environment. Rather than adding it to Shapespyer's core dependencies, we will use standard Python for essential PDB/PSF validation and consider MDAnalysis an optional workshop analysis dependency.

**Remaining notebook work:**

- Replace the MDAnalysis-dependent essential validation cells where practical.
- Verify atom ordering and peptide connectivity in the newly generated PDB/PSF.
- Complete notebook solvation and NAMD configuration checks.
- Develop the reference trajectory analysis section.
- Review workshop explanations, visualisations, prerequisites and Colab compatibility.
- Perform final end-to-end notebook validation.

**Scientific validation still outstanding:**

- Confirm completion and analyse NAMD equilibration stage 2.
- Assess reconstructed-loop geometry and membrane relaxation.
- Validate unrestrained production.

**Next priority:** Complete the notebook and reference trajectory analysis before performing the final integrated workshop test.


**Documentation reconciliation (2026-11-09):** Earlier sections record independently validated reference-system topology and NAMD runs. Section 12 reports tests of the newly generated notebook workflow; these are distinct validation scopes. The current notebook-generated combined PSF/PDB have matching atom counts, but their atom ordering and peptide connectivity remain to be checked. The 909-versus-907 backbone restraint count requires inspection of generated `.fix` files.

### 2026-11-09 — Equilibration completed; Tutorial 3 analysis started

- Completed 20,000 NAMD minimisation steps.
- Completed 111 ps of equilibration stage 1 (11 ps initial test plus 100 ps continuation), restraining protein backbone and POPC phosphorus atoms.
- Completed 100 ps of equilibration stage 2, releasing protein backbone restraints while retaining POPC phosphorus restraints. Final timestep: 211000.
- Started a separate 100 ps unrestrained NPT production test from the equilibration-2 restart files, with `firsttimestep 0`. Production completion remains unverified.
- Regenerated Tutorial 3 with 54 cells, including Section 10.1 for analysing NAMD `.xst` periodic-cell trajectories.
- Tested the membrane-area plot successfully in Jupyter using reference equilibration data.
- Equilibration 1 showed approximately 3.6% growth in projected cell area; equilibration 2 fluctuated around 8200–8250 Å² without the same pronounced upward trend.
- Corrected the documented protein-backbone restraint count to 909, giving 1109 restrained atoms including 200 POPC phosphorus atoms.
- Deferred protein structural-stability analysis until the unrestrained production trajectory is available.
- Remaining: complete production validation, analyse protein RMSD and reconstructed-loop geometry, finish notebook validation, and select portable reference datasets.

Scientific caution: successful short simulations and reduced area drift do not establish thermodynamic equilibration.

### 2026-11-09 — Completed production test and workshop reference analysis

**Reference system:** apo-bacteriorhodopsin (1C3W-derived, reconstructed
residues 157–161) embedded in 200 POPC lipids, solvated and ionised.
The prepared reference system contains 64,448 atoms.

**NAMD validation completed:**
- Minimisation: 20,000 steps.
- Equilibration 1: 111 ps, protein backbone and lipid phosphorus restrained.
- Equilibration 2: 100 ps, lipid phosphorus restrained only.
- Production: 100 ps, unrestrained NPT; completed successfully.

**Production RMSD analysis (VMD, 100 frames):**
- Frames aligned to the first production frame using protein backbone atoms.
- Protein backbone: mean 1.051 Å; maximum 1.328 Å; final 1.083 Å.
- Reconstructed loop (residues 157–161): mean 2.137 Å;
  maximum 3.539 Å; final 2.164 Å.
- These short-run measurements do not establish physical equilibration,
  validate the reconstructed loop geometry, or demonstrate convergence.

**Workshop reference data:**
- outputs/tutorial_03/reference/bacteriorhodopsin_POPC_solvated_equil_100ps.xst
- outputs/tutorial_03/reference/bacteriorhodopsin_POPC_solvated_equil2_100ps.xst
- outputs/tutorial_03/reference/bacteriorhodopsin_POPC_solvated_prod_100ps.xst
- outputs/tutorial_03/reference/bacteriorhodopsin_POPC_prod_100ps_rmsd.dat

**Notebook status:**
- create_tutorial_03.py generates the 58-cell Tutorial 3 notebook.
- Section 10.1 compares projected simulation-cell area across three stages.
- Section 10.2 plots backbone and reconstructed-loop RMSD.
- Shapespyer_Workshop_Colab_Test.ipynb combines Tutorials 1–3
  (114 cells), with Colab setup downloading all four reference datasets.
- Notebook structure and setup syntax checked; complete execution pending.
- Google Colab runtime allocation was unavailable during testing.

**Workshop scope:** Focus on building and preparing molecular systems.
Production analysis is a brief optional demonstration; further structural
and membrane analysis will be discussed orally.

**Next:** Update project-level documentation, review Git changes,
commit and push the reference files and notebook updates, then retest
the combined notebook in Colab when runtime access is restored.
