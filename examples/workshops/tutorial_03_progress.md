# Tutorial 3 — Bacteriorhodopsin in a POPC bilayer: implementation log

**Status:** 2026-11-07; NAMD setup generation complete, simulation/notebook incomplete. **Working branch:** `workshop-tutorials`. **Repository location for these notes:** `examples/workshops/`.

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
