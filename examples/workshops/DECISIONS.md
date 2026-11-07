# Shapespyer — Technical Decisions

Status: **initial draft; verify rationale with repository history**  
Updated: 2026-11-07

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
