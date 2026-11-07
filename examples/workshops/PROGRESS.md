# Shapespyer — Progress and Issues

Status: **historical reports, not revalidated against current checkout**  
Updated: 2026-11-07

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
