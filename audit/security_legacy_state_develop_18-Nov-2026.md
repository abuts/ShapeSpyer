# Security legacy state

Audit date: 2026-11-18

This document records the first static security audit baseline. It is an
immutable historical record under the repository working agreements. Later
audits belong in `audit/security_current_state.md` and must compare their
results with this baseline and, when present, the previous-state report.

## Outcome

No code indicating deliberate malware, credential theft, covert persistence,
reverse shells, obfuscated payloads, or unauthorized data exfiltration was
found.

The audit found security-relevant behavior and legacy safety defects described
below. These findings are not evidence of malicious intent.

## Scope and method

The read-only static audit covered 449 files and approximately 294,000 lines:

- 303 `shapes/**/*.py` files
- 25 top-level `scripts/*.py` files
- 14 top-level `scripts/*.bsh` files
- 33 Python files under `tests/`
- 74 Python, `.py3`, `.bsh`, and backup shell scripts under `bench/`

Ignored historical backups were included. There were 318 distinct content
hashes among the 449 files. The review used file inventory and content hashing,
Python AST inspection, targeted searches for dangerous execution and network
patterns, manual inspection of every security-relevant match, Unicode control
character checks, and non-executing shell syntax parsing. Repository scripts,
tests, downloaded code, and external simulation engines were not run.

## Findings

### Medium: shell-command injection in legacy analysis code

`scripts/ana_solution.py:1010` and `scripts/ana_solution.py:1017` construct `ls`
and `tail` commands from command-line-derived paths and execute them with
`shell=True`. A filename containing shell metacharacters could execute
additional commands, particularly in automation that processes untrusted file
names.

### Medium: shell-command injection through executable paths

`scripts/dlm_equilibrate.py:1020` and
`scripts/dlm_production_run.py:1141` resolve a user-provided DL_MESO executable
path, concatenate it into a command string, and invoke it with `shell=True`. An
existing executable whose path contains shell metacharacters could cause
unintended command execution.

### Medium/low: serialized YAML controls dynamic imports

`shapes/project/base/item.py:124` imports the module named in serialized project
or asset data. Deserialization call sites at lines 320 and 424 perform this
import before validating the resulting type. Loading an untrusted record could
therefore execute import-time code from a malicious module already available on
`sys.path`. YAML parsing itself uses `yaml.safe_load`, so Python-specific YAML
object construction is not enabled.

### Low exposure, high consequence: benchmark helper evaluates commands

`bench/NAMD/test_namd.bsh:58` executes `eval ${CMD}`, where `CMD` is its first
argument. The checked-in benchmark drivers supply fixed commands, but invoking
the helper with untrusted input provides arbitrary shell execution.

### Low: broad destructive benchmark cleanup

`bench/do_tests.bsh:107`, `bench/do_tests.bsh:228`, and
`bench/do_tests.bsh:236` perform recursive or globbed cleanup of backup, `inp`,
and `ref` paths. This is explicit benchmark-maintenance behavior, but an
incorrect working directory or `--dirs` argument could remove unintended test
data.

### Informational: intentional network access

`shapes/project/files/library.py:86` creates an HTTP downloader, and lines
94-103 retrieve an asset index. Asset files retrieved around lines 246-252 are
checked against hashes supplied by that index. The default endpoint is the
project's GitLab repository. This is expected application behavior, but the
index remains part of the trusted supply chain because it supplies the asset
URLs and hashes.

## Negative findings and context

- Application Python contained no suspicious `eval` or `exec`, pickle or
  marshal loading, socket creation, credential-file access, cron or service
  modification, SSH-key modification, or encoded-payload decoding.
- No suspicious Unicode bidirectional or zero-width control characters were
  found.
- External GROMACS, DL_MESO, NAMD, and bundled shell-script execution matched
  Shapespyer's documented simulation-workflow purpose.
- `shapes/cgmap/backup/backup_27-Jan-2025/convert_mapping_conflicts.py` was not
  valid Python because it retained Git conflict markers. It was reviewed as
  text and contained no suspicious execution behavior.

## Limitations

This was a static source audit, not a proof that malicious behavior is absent.
External dependencies, downloaded assets, simulation-engine binaries, runtime
inputs, and commands generated only during execution were outside its scope.
No audited source file was modified or executed during the audit.
