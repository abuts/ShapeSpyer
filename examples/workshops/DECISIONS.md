# Shapespyer — Technical Decisions

Status: **initial draft; verify rationale with repository history**  
Updated: 2026-11-05

## D-001 — Ship NAMD topology resources with workshop installation
**Observed implementation:** Commit `0d2a988d` added five files under `scripts/resources/toppar/`.  
**Rationale (inferred; verify):** Avoid dependence on resource files existing at developer-specific external paths when running installed workflows.  
**Evidence:** Commit title and reported successful pipeline run.  
**Follow-up:** Inspect resolver implementation and packaging manifest; record actual resource lookup mechanism.

## D-002 — Keep live workshop NAMD runs short
**Plan from prior discussion:** Show a short live minimisation, and provide precomputed equilibration/production outputs.  
**Rationale:** Keep the tutorial practical within workshop time limits.  
**Follow-up:** Confirm input files, timings, output provenance and execution environment.

## Decision entry template
### D-XXX — Title
**Date:**  
**Status:** proposed / accepted / superseded  
**Context:**  
**Decision:**  
**Alternatives considered:**  
**Consequences:**  
**Verification / links:**  
