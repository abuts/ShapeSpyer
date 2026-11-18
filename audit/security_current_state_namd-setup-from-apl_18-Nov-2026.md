# Security current state

Audit date: 18-Nov-2026

Branch: `namd-setup-from-apl`

Commit: `010ed3e8`

Audit type: default `AUDIT` (Git-visible files only; Git-ignored files excluded)

## Outcome

No code indicating deliberate malware, credential theft, covert persistence,
reverse shells, obfuscated payloads, or unauthorized data exfiltration was
found.

The audit found one new medium-severity command-injection risk in branch-specific
code. All six findings recorded in the legacy audit remain present. These
findings are security defects or explicitly powerful development/workflow
features; they are not evidence of malicious intent.

## Scope and method

The read-only static audit covered 161 Git-visible files and 85,526 lines:

- 59 `shapes/**/*.py` files
- 29 top-level `scripts/*.py` files
- 14 top-level `scripts/*.bsh` files
- 41 Python files under `tests/`
- 18 Python, `.py3`, and `.bsh` scripts under `bench/`

Git-ignored files and backups were excluded under the default AUDIT rule. The
review used a Git-aware inventory, Python AST parsing, targeted searches for
dynamic execution, subprocess and network behavior, destructive operations,
unsafe imports/deserialization, encoded payloads, persistence, credential
access, and command injection. It also checked for hidden Unicode formatting
characters and statically parsed all 28 shell scripts with Bash; all Python and
shell sources parsed successfully.

Security-relevant matches and branch-specific source changes relative to the
current `develop` ref were reviewed manually. Repository scripts, tests,
downloaded code, and external simulation engines were not executed.

## New finding

### Medium: command injection in generated NAMD setup scripts

`scripts/namd_setup_from_apl.py` creates executable `run_setup.sh` files from
user and workflow inputs without shell-quoting the interpolated values:

- Lines 433-434 embed user-provided topology and template paths inside shell
  assignments without escaping embedded quotes or command substitutions.
- Line 482 emits a command assembled with plain `" ".join(argv)`. The argv
  contains the user-controlled template filename and residue name.
- Lines 491-503 interpolate solvation, ion, temperature, and step-count option
  strings directly into shell command lines.
- Lines 526-527 write the resulting text and mark it executable.

A crafted filename or option containing shell syntax can therefore execute
additional commands when the generated script is subsequently run. Generation
alone does not execute the payload. The exposure is primarily local CLI input
or untrusted workflow artifacts, but generated setup directories may be shared
and executed by another user or automated system.

This finding was not present in the legacy report because
`scripts/namd_setup_from_apl.py` is new on this branch.

## Unchanged legacy findings

### Medium: shell-command injection in legacy analysis code

`scripts/ana_solution.py:1010` and `scripts/ana_solution.py:1017` still build
`ls` and `tail` commands from command-line-derived paths and execute them with
`shell=True`. Filenames containing shell metacharacters can execute additional
commands.

### Medium: shell-command injection through executable paths

`scripts/dlm_equilibrate.py:1020` and
`scripts/dlm_production_run.py:1141` still concatenate a user-provided,
resolved DL_MESO executable path into a command string executed with
`shell=True`.

### Medium/low: serialized YAML controls dynamic imports

`shapes/project/base/item.py:124` still imports a module named by serialized
project or asset data. Deserialization call sites at lines 320 and 424 perform
the import before validating the resulting type. YAML is read with
`yaml.safe_load`, but an untrusted record can cause import-time execution of a
module already available on `sys.path`.

### Low exposure, high consequence: benchmark helper evaluates commands

`bench/NAMD/test_namd.bsh:58` still executes `eval ${CMD}`. Checked-in benchmark
drivers provide fixed commands, but direct invocation with an untrusted first
argument provides arbitrary shell execution.

### Low: broad destructive benchmark cleanup

`bench/do_tests.bsh:107`, `bench/do_tests.bsh:228`, and
`bench/do_tests.bsh:236` still perform recursive or globbed cleanup of backup,
`inp`, and `ref` paths. This is explicit benchmark-maintenance behavior, but an
incorrect working directory or `--dirs` argument can remove unintended test
data.

### Informational: intentional network access

`shapes/project/files/library.py:86` still creates an HTTP downloader. Lines
94-103 retrieve an asset index, and lines 246-252 download assets whose hashes
are supplied by that index. This is expected application behavior, but the
index is part of the trusted supply chain.

## Reviewed branch-specific behavior not raised as a finding

- `scripts/namd_setup_from_apl.py:575` removes a generated setup directory only
  when it already exists and the user supplied `--force`; its directory tag is
  derived from parsed numeric pressure/APL values under the selected output
  root.
- `scripts/namd_setup_from_apl.py:375-377` replaces fixed destinations inside a
  generated setup before linking or copying resources.
- The new NAMD resource resolution, protein preparation, density analysis, PSF
  comparison, and related tests contain no subprocess, network, persistence,
  credential-access, or dynamic-code-loading behavior identified by this audit.
- Existing `nohup` use in GROMACS analysis scripts launches documented local
  workflow commands and does not establish system persistence.

## Comparison with earlier security states

### Previous state

No stamped `security_previous_state_*.md` report exists, and there was no
earlier stamped current report to rotate before this audit.

### Legacy state

Compared with `security_legacy_state_develop_18-Nov-2026.md`:

- **New:** command injection in executable scripts generated by
  `namd_setup_from_apl.py`.
- **Unchanged:** all six legacy findings listed above.
- **Resolved:** none.
- **Malicious-code assessment:** unchanged; neither audit found evidence of
  malicious intent or an implanted payload.
- **Scope difference:** the legacy deep audit included 449 files and ignored
  historical backups, while this default audit included 161 Git-visible files
  and excluded all ignored files. Consequently, this report does not reassess
  ignored backup copies. It does cover new Git-visible NAMD scripts and tests on
  `namd-setup-from-apl` that were not part of the legacy branch state.

The legacy report did not record a commit hash, so comparison is based on its
documented findings and scope plus the current branch difference from
`develop`, rather than a byte-for-byte reconstruction of the original audit
tree.

## Negative findings

- No suspicious Python `eval` or `exec`, pickle or marshal loading, socket
  creation, credential-file access, cron or service modification, SSH-key
  modification, encoded-payload decoding, or Unicode bidirectional/zero-width
  concealment was found.
- No shell script used network-download tools, remote-shell tools, system
  service modification, credential locations, or encoded payload execution.
- All subprocess and process-management behavior outside the findings matched
  the repository's documented external-engine and test workflows.

## Limitations and integrity statement

This was a static source audit, not proof that malicious behavior is absent.
Git-ignored files, external dependencies, downloaded assets, simulation-engine
binaries, runtime inputs, and commands generated only during execution were
outside scope.

No audited source file was modified or executed. The only file created by this
AUDIT was this required report; no prior current report existed to rotate.
