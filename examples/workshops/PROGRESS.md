# Shapespyer — Progress and Issues

Status: **historical reports, not revalidated against current checkout**  
Updated: 2026-11-05

## Completed / reported
- **2026-11-04:** `workshop-tutorials` branch pipeline reported fixed.
- **2026-11-04:** Commit `0d2a988d` bundled five topology/water resource files under `scripts/resources/toppar/`.
- **2026-11-04:** User confirmed the pipeline was working after the resource fix.
- **2026-11-04:** Earlier local validation was reported as 871 tests passing, Ruff clean and NAMD regression passing. Preserve exact commands/logs when available.
- **2026-11-04:** Installed-wheel protein-aware POPC solvation was reported successful with 76,720 atoms (POPC 34,304; PROT 3,503; WT1 29,937; WT2 8,952; 12 CL; 12 NA). Check counts against artifacts.
- **2026-11-04:** Prior commit `b7b46bec` was associated with the NAMD resolver/POPC tutorial; inspect Git history for exact details.

## In progress
- Workshop notebook revisions and bacteriorhodopsin–POPC example.

## Issues / verification tasks
- [ ] Verify commit history, current branch and whether commits were pushed.
- [ ] Record exact tests and commands used to validate installation and NAMD workflow.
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
