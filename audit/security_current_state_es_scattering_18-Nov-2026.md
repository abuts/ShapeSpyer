# Security current state

Audit date: 18-Nov-2026

Branch: `es_scattering`

Commit: `87715d0c`

Audit type: default `AUDIT` (Git-visible files only; Git-ignored files excluded)

## Outcome

No code indicating deliberate malware, credential theft, covert persistence,
reverse shells, obfuscated payloads, or unauthorized data exfiltration was
found.

No new security finding was identified in this branch. The six findings in the
legacy audit remain present. No earlier `es_scattering` report exists for a
same-branch current/previous-state comparison.

## Scope and method

The read-only static audit covered 149 Git-visible files and 83,730 lines:

- 59 `shapes/**/*.py` files
- 26 top-level `scripts/*.py` files
- 14 top-level `scripts/*.bsh` files
- 33 Python files under `tests/`
- 17 Python, `.py3`, and `.bsh` scripts under `bench/`

Git-ignored files and backups were excluded under the default AUDIT rule. The
review used a Git-aware inventory, Python AST parsing, targeted searches for
dynamic execution, subprocess and network behavior, destructive operations,
unsafe imports/deserialization, encoded payloads, persistence, credential
access, and command injection. It checked for hidden Unicode formatting
characters and statically parsed all 28 shell scripts with Bash. All Python and
shell sources parsed successfully.

Security-relevant matches and branch-specific changes relative to `develop`
were manually reviewed. Repository scripts, tests, downloaded code, and
external simulation engines were not executed.

## Findings

### Medium: shell-command injection in legacy analysis code

`scripts/ana_solution.py:1010` and `scripts/ana_solution.py:1017` build `ls` and
`tail` commands from command-line-derived paths and execute them with
`shell=True`. Filenames containing shell metacharacters can execute additional
commands.

Status: unchanged from the legacy report.

### Medium: shell-command injection through executable paths

`scripts/dlm_equilibrate.py:1020` and
`scripts/dlm_production_run.py:1141` concatenate a user-provided, resolved
DL_MESO executable path into a command string executed with `shell=True`.

Status: unchanged from the legacy report.

### Medium/low: serialized YAML controls dynamic imports

`shapes/project/base/item.py:124` imports a module named by serialized project
or asset data. Deserialization call sites at lines 320 and 424 perform the
import before validating the resulting type. YAML is read with
`yaml.safe_load`, but an untrusted record can cause import-time execution of a
module already available on `sys.path`.

Status: unchanged from the legacy report.

### Low exposure, high consequence: benchmark helper evaluates commands

`bench/NAMD/test_namd.bsh:58` executes `eval ${CMD}`. Checked-in benchmark
drivers provide fixed commands, but direct invocation with an untrusted first
argument provides arbitrary shell execution.

Status: unchanged from the legacy report.

### Low: broad destructive benchmark cleanup

`bench/do_tests.bsh:107`, `bench/do_tests.bsh:228`, and
`bench/do_tests.bsh:236` perform recursive or globbed cleanup of backup, `inp`,
and `ref` paths. This is explicit benchmark-maintenance behavior, but an
incorrect working directory or `--dirs` argument can remove unintended test
data.

Status: unchanged from the legacy report.

### Informational: intentional network access

`shapes/project/files/library.py:86` creates an HTTP downloader. Lines 94-103
retrieve an asset index, and lines 246-252 download assets whose hashes are
supplied by that index. This is expected application behavior, but the index is
part of the trusted supply chain.

Status: unchanged from the legacy report.

## Reviewed branch-specific behavior not raised as a finding

- New `scripts/ana_sans.py` reads local structure/topology inputs, calls the
  installed SincCity API, and writes curve data and JSON. It contains no
  subprocess, network, dynamic-code-loading, credential-access, or destructive
  file behavior.
- New SANS support in `shapes/project/analysis.py` performs SincCity calculations
  in the existing managed multiprocessing child and writes fixed output names
  inside the job scratch directory.
- The updated `Job.call` in `shapes/project/files/staging.py:229` still passes a
  list of arguments to `subprocess.Popen` without `shell=True`. Its changes pipe
  and decode child output for progress display; they do not introduce command
  parsing by a shell.
- Existing `shutil.rmtree` calls in the file manager remain limited to managed
  scratch, project, or asset directories under the established explicit
  cleanup APIs.
- Existing `nohup` use in GROMACS analysis scripts launches documented local
  workflow commands and does not establish system persistence.

## Comparison with earlier security states

### Same-branch earlier state

No earlier current or previous report carrying the `es_scattering` branch stamp
exists. No cross-branch report is used as a comparison state.

### Legacy state

Compared with `security_legacy_state_develop_18-Nov-2026.md`:

- **New:** none on `es_scattering`.
- **Unchanged:** all six legacy findings.
- **Resolved:** none.
- **Malicious-code assessment:** unchanged; neither audit found evidence of
  malicious intent or an implanted payload.
- **Scope difference:** the legacy deep audit included 449 files and ignored
  historical backups. This default audit includes 149 Git-visible files and
  does not reassess ignored backup copies. It does assess the Git-visible
  scattering code that differs from `develop`.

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
- All subprocess, multiprocessing, and process-management behavior outside the
  findings matched the repository's documented external-engine, analysis, and
  test workflows.

## Limitations and integrity statement

This was a static source audit, not proof that malicious behavior is absent.
Git-ignored files, external dependencies including SincCity, downloaded assets,
simulation-engine binaries, runtime inputs, and runtime-only behavior were
outside scope.

No audited source file was modified or executed. No report rotation was
required because the exact `es_scattering` branch/date target did not already
exist. Reports for other branches were not used as comparison states.
