# Shapespyer — Implementation Plan

Status: **draft; pending review against `workshop-tutorials`**  
Updated: 2026-11-05

## Goal
Provide reproducible workshop tutorials that run with an installed Shapespyer package, including a membrane-protein workflow, with an appropriately short live demonstration.

## Planned steps
- [ ] Inspect the current `workshop-tutorials` branch and confirm the installed-package fixes are present.
- [ ] Review notebook `01` and adapt it for the workshop (exact file and scope to verify).
- [ ] Review notebook `02` and its prerequisites (exact file and scope to verify).
- [ ] Prepare notebook `03` around bacteriorhodopsin in POPC.
- [ ] Include a short live NAMD minimisation, using precomputed equilibration and production results for longer stages.
- [ ] Validate all instructions in a clean environment / installed package.
- [ ] Document exact commands, inputs, outputs and runtime expectations.

## Acceptance criteria (proposed)
- Installation from documented source works in a clean environment.
- Notebooks run in sequence without undocumented local files or absolute paths.
- Bundled NAMD resources resolve from installed code.
- Membrane-protein example produces expected outputs and passes relevant checks.
- Workshop instructions distinguish live steps from precomputed data.

## Open design questions
- Exact notebook locations, workshop target platform(s), input structures and NAMD executable availability.
- Which simulation outputs should be shipped or linked, and their provenance.
