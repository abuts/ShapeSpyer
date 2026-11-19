# Security current state

Audit date: 19-Nov-2026

Branch: `namd-setup-from-apl`

Base commit: `010ed3e8`, merged locally with `origin/develop` at `37a76f46`
(staged, uncommitted at the time of this audit — no commit hash exists for
this exact combined tree). `37a76f46` already contains `dev_audit_ab`'s
`AGENTS.md` commit `6d2674ea`.

Audit type: default `AUDIT`, repository-wide, no folder-wise exclusions.
Covers tracked and untracked non-Git-ignored files. Archives were noted by
name only and not opened. This scope is broader than the previous
`namd-setup-from-apl` report, which stated "Git-visible files only" and did
not enumerate notebooks, CI/config files, or developer-path leakage; see
Comparison, below.

## Outcome

No code indicating deliberate malware, credential theft, covert
persistence, reverse shells, obfuscated payloads, or unauthorized data
exfiltration was found.

All seven findings from the legacy and previous branch reports remain
present and unchanged. Two new findings were identified: accidental
developer-path leakage in two committed log files. These findings are
security defects, legacy/dev-tooling behavior, or accidental information
disclosure; none are evidence of malicious intent.

## Scope and method

The read-only static audit covered the complete non-ignored worktree
(5,148 tracked files), applying the risk-bearing file-class filter from
`AGENTS.md` rather than inspecting every byte:

- Python under `scripts/`, `shapes/`, `tests/`: 78,699 lines
- Shell (`.bsh`) scripts: 6,606 lines
- 43 Jupyter notebooks, each inspected statically as JSON (cells, outputs,
  metadata, widget state) — none executed
- CI/build/manifest/config files: `.gitlab-ci.yml`, `pyproject.toml`,
  `uv.lock`, `assets/index.yml`, `.gitattributes`; two Sphinx-generated
  `Makefile`s; no `Dockerfile`, no `.pre-commit-config.yaml`
- 119 tracked HTML/active-content files (79 nbconvert exports under
  `examples/**`, remainder Sphinx-built docs under `docs/`); no standalone
  `.svg`/`.xml` with embedded script; no `.tex` using `\write18`
- 10 tracked archives under `examples/**` (`.tar.xz`/`.tgz`) — logged by
  name/size/hash only, not opened, per default-`AUDIT` scope
- Untracked, non-Git-ignored files: only the 5 files staged by this
  merge (`AGENTS.md` and four `audit/*.md` reports) — no stray risk-bearing
  untracked file was found
- Executable-permission sweep: 855 files carry the executable bit; all are
  text/script/data (verified with `file`), none is a compiled binary
  (ELF/Mach-O/PE)
- Duplicate CHARMM36 force-field files across `bench/NAMD/toppar/`,
  `scripts/resources/toppar/`, and `examples/workshops/toppar/` were
  content-hashed and treated as single items, not independent findings

Method: Git-aware file inventory (tracked + `git status --ignored` for
untracked), content hashing for duplicates, grep/manual review for dynamic
execution, subprocess/shell invocation, network access, persistence,
credential access, destructive operations, unsafe deserialization/imports,
command/path injection, and obfuscation; static JSON parsing of all
notebooks (`python3 -I`, `json.load` only, nothing imported or executed);
manual review of every security-relevant match; a dedicated grep sweep for
developer-specific absolute paths. No repository script, notebook, test, or
external simulation engine was executed.

## Findings unchanged from the legacy and previous branch reports

### Medium: shell-command injection in legacy analysis code

`scripts/ana_solution.py:1010` and `:1017` still build `ls`/`tail` commands
from CLI-derived paths and execute them with `shell=True`.

### Medium: shell-command injection through executable paths

`scripts/dlm_equilibrate.py:1020` and `scripts/dlm_production_run.py:1141`
still concatenate a user-provided DL_MESO executable path into a
`shell=True` command string.

### Medium/low: serialized YAML controls dynamic imports

`shapes/project/base/item.py:124` (`_import_class`, called from `:320` and
`:424`) still imports a module named by deserialized project/asset data
before the caller validates the resulting type. YAML itself is loaded
safely (`yaml.safe_load`/`yaml.safe_dump`, confirmed at `library.py:222`).

### Low exposure, high consequence: benchmark helper evaluates commands

`bench/NAMD/test_namd.bsh:58` still runs `eval ${CMD}` on an unquoted
`argv[1]`.

### Low: broad destructive benchmark cleanup

`bench/do_tests.bsh` (~L104-245) still performs recursive/globbed
cleanup and `mv`/`rm -r`/`cp -rf` across hardcoded `inp`/`ref`/`*-bkp`
directory names in its `--renew`/`--revert` branches. Operates on a static
directory list, not unvalidated external input — same assessment as
before.

### Informational: intentional network access

`shapes/project/files/library.py` still creates an HTTP downloader via
`pooch.retrieve(url=..., known_hash=..., ...)` (`:246-252`), fetching
assets listed in the hash-pinned `assets/index.yml` manifest. Expected,
by-design behavior.

### Medium: command injection in generated NAMD setup scripts

`scripts/namd_setup_from_apl.py` still generates executable `run_setup.sh`
files by interpolating user/workflow-supplied strings into shell command
text without quoting, then marks the result executable:

- `:433-434` resolve the toppar/template source paths from CLI args.
- `:436-509` (`run_script_lines`) interpolate `shape_cmd` (`:482`) and the
  `--zlayer`/`--cation`/`--anion`/`--saltconc` (`:488-493`) and
  `--temp`/`--steps_min`/`--steps_equil`/`--steps_prod`/`--constant_area`
  (`:499-507`) values directly into shell-script text.
- The relevant `argparse` definitions (`:136-162`) are all plain strings
  with no numeric type coercion, so nothing currently prevents a value
  such as `--cation 'NA; rm -rf /'` from landing verbatim in the generated
  script.
- `:515-528` (`write_executable`) writes the file and `chmod`s it to
  `0o755` at `:527` (shifted from `:524` in the prior report; same
  behavior).

Line numbers shifted slightly since the 18-Nov report following the merge
with `workshop-tutorials`/`develop`, but the defect is unchanged in
substance. No evidence of exploitation.

## New findings

### Low, informational: developer-specific absolute path leakage in committed logs

Two tracked files are committed command-output logs containing the
maintainer's local macOS home-directory path:

- `bench/NAMD/inp/shape.log:8,10,13,16,19` — a Python traceback naming
  `/Users/valerialosasso/shapespyer/scripts/shape.py`,
  `/Users/valerialosasso/shapespyer/shapes/basics/input.py`, and
  `/Users/valerialosasso/shapespyer/shapes/basics/options.py`.
- `examples/NAMD_Membrane_Proteins/single_protein/single_POPC-CHL1-PSM_mi130-70-123-329_mx0-0-0-0_frc34x33x33_bilayer_ns10_zs30A_prot1_alpha0_theta90_fpcircle.pdb.log:8,11,14`
  — the same traceback pattern.

Both predate this branch's own commits (confirmed absent from the
`origin/develop..namd-setup-from-apl` diff) and are an instance of the
"accidentally committed run log" pattern already seen elsewhere in this
project's history. Per `AGENTS.md`'s portable-artifacts policy, these
should be removed or regenerated before any public release. Not a security
vulnerability in the exploitable sense, but an information-disclosure and
portability defect.

**Lower-priority, same category:**

- `examples/workshops/toppar/top_all36_cgenff.rtf:13179` and its duplicate
  under `scripts/resources/toppar/` contain `/home/alex/param/general/...`
  inside an upstream CHARMM-distributed comment — third-party content, not
  this project's own path leakage.
- `docs/**/*.html` and `docs/_build/**` (tracked, Sphinx-built) contain
  extensive pre-existing `/home/user/...`, `/home/avb7119/...` strings:
  captured terminal output embedded in several GROMACS/DPD tutorial pages
  and the LaTeX/doctest build output. Pre-existing (not introduced by this
  branch) but still tracked and would ship with a public docs release.
- `tests/analysis/test_scripts/verify_baselines.py:36` asserts
  `"/Users/" not in value` — an existing guard against exactly this class
  of leak, not a leak itself. Worth noting as a precedent for how to guard
  against the two findings above.

## Reviewed, not a finding

- All 43 Jupyter notebooks: statically inspected cell-by-cell. Shell-like
  cells (`!mkdir`, `!rm`, `!gmx-ana-gyration`, `%cd`) are local
  GROMACS/DPD-tutorial cleanup conventions, not driven by untrusted input.
  The workshop notebooks' `urllib.request.urlretrieve` and
  `pip install git+https://gitlab.com/simnavi/shapespyer.git@...` calls
  use fixed, hardcoded URLs. No `%%bash`/`%%script` magics, no
  pickle/eval/exec/base64/socket, no suspicious stored outputs (all large
  outputs are ordinary embedded matplotlib PNG data). Every non-trivial
  URL across all 43 notebooks' source and stored output resolves to a
  legitimate reference host (gromacs.org, ks.uiuc.edu, cgmartini.nl,
  rdkit.org, openbabel.org, github.com/nglviewer, simnavi.gitlab.io,
  gitlab.com/simnavi/shapespyer).
- `.gitlab-ci.yml`: all secrets (`PYPI_TOKEN`, `CI_JOB_TOKEN`,
  `ACCESS_TOKEN`) are referenced as GitLab protected CI/CD variables, never
  hardcoded; the `versioning` job's push-back to `main` is gated by
  `$CI_COMMIT_BRANCH == $CI_DEFAULT_BRANCH` and bot-author exclusion; no
  curl-pipe-to-shell pattern anywhere.
- `pyproject.toml`, `uv.lock`: standard hatchling build and dependency
  list; no non-PyPI/non-GitLab source overrides; `[project.scripts]`
  entries all point at `scripts.*:main`.
- `.gitattributes`: one benign rule (`assets/** -text`); no custom
  merge/clean/smudge filters (the main gitattributes-based code-execution
  vector), confirmed absent.
- New scripts added on this branch — `namd_dspc_monolayer_groupdens.py`,
  `namd_prepare_protein.py`, `namd_resources.py`, `bash_cli.py`,
  `namd_setup_equil.py`, `namd_setup_psf.py`, `namd_solvate.py`, and all
  new `tests/shapes_unit_tests/test_namd_*.py` files — contain no
  `shell=True`, `eval`/`exec`/`os.system`, pickle, unsafe YAML loading, or
  network access. `bash_cli.py`'s `Popen` calls use list-form arguments,
  not `shell=True`.
- `examples/workshops/create_tutorial_0{1,2,3}.py` (new, generate the
  workshop notebooks programmatically): `subprocess.run`/`check_call` are
  list-form; `urlretrieve`/`pip install` targets are hardcoded constants,
  not derived from untrusted input.
- `shapes/designs/protolayer.py`: this branch's only change here is a
  single-line correctness fix (`if frcs is None:` -> `if not frcs:`), no
  security implication.
- No compiled binary (ELF/Mach-O/PE) found anywhere in the 855-file
  executable-permission sweep; the executable bit on most of those files
  is a spurious packaging/extraction artifact on data files, not a
  functional risk.

## Comparison with earlier security states

### Previous branch state

Compared with `audit/security_current_state_namd-setup-from-apl_18-Nov-2026.md`:

- **Unchanged:** all 6 legacy findings, plus the branch-specific
  `namd_setup_from_apl.py` command-injection finding (line numbers shifted
  slightly after the `workshop-tutorials`/`develop` merge; substance
  identical).
- **Resolved:** none.
- **New:** the two developer-path-leakage findings. These cannot be
  compared against the 18-Nov report as "introduced since then" — that
  report's stated scope did not include a path-leakage check at all, and
  the leaking files predate this branch. They are new *to this report*,
  not new *to the codebase*.
- **Audit-scope difference:** the 18-Nov report stated "Git-visible files
  only" and enumerated only `shapes/**/*.py`, top-level `scripts/*.py` and
  `*.bsh`, `tests/**/*.py`, and `bench/**` scripts — 161 files, 85,526
  lines. It did not mention Jupyter notebooks, CI/CD or build/manifest
  files, HTML/active-content files, untracked files, executable-bit
  sweeps, or developer-path leakage anywhere in its scope or findings.
  This audit added all of those categories, per `AGENTS.md`'s full
  risk-bearing-file-class definition, and found no new code-security
  defect in them beyond the two path-leak findings above.

### Legacy state

Compared with `audit/security_legacy_state_develop_18-Nov-2026.md`:

- **Unchanged:** all 6 findings from the legacy report.
- **New relative to legacy:** the `namd_setup_from_apl.py` command
  injection (branch-specific, already reported on 18-Nov) and the two
  path-leak findings (new to this report's expanded scope, not newly
  introduced code).
- **Resolved:** none.
- **Malicious-code assessment:** unchanged across all three reports;
  no evidence of malicious intent or an implanted payload in any of them.
- **Scope difference:** the legacy report covered 449 files/~294,000 lines
  including ignored historical backups (`shapes/**`, `scripts/*.py`,
  `scripts/*.bsh`, `tests/**`, `bench/**`), a different inclusion
  criterion than either branch report's exclusion of ignored files. This
  audit's non-ignored scope is not directly line-count-comparable to the
  legacy report for that reason, but every file class the legacy report
  covered was re-examined here, plus the new categories noted above.

## Negative findings

- No `eval`/`exec`/`os.system` found anywhere in this branch's own
  additions (only the pre-existing, already-reported `eval ${CMD}` in
  `test_namd.bsh`).
- No `pickle.loads` or unsafe `yaml.load` (`safe_load`/`safe_dump` only).
- No hardcoded credentials, API keys, or tokens in any script, config, or
  CI file.
- No cron/systemd/shell-rc/SSH-key modification anywhere in scope.
- No reads of `~/.aws`, `~/.ssh`, or bulk environment-variable dumping.
- No curl-pipe-to-shell pattern in `.gitlab-ci.yml` or any `.bsh` script.
- No base64/hex blobs decoding to code; no suspicious Unicode
  bidirectional or zero-width control characters.
- No untracked, non-Git-ignored risk-bearing file was found (the only
  untracked, non-ignored files present were the five merge-staged
  `AGENTS.md`/`audit/*.md` files themselves).

## Limitations and integrity statement

This was a static source audit, not proof that malicious behavior is
absent. Git-ignored files (`.venv/`, caches, etc.), the contents of the 10
tracked archives, external dependencies, downloaded assets,
simulation-engine binaries, runtime inputs, and commands generated only
during execution were outside scope. `uv.lock` was spot-checked for
non-standard source overrides rather than reviewed line by line, consistent
with its nature as a generated lockfile.

No audited file was modified or executed. The worktree's only pending
changes are the locally staged, uncommitted merge of `origin/develop`
(performed before this audit, as part of the task this audit was requested
alongside) and the write of this report file — the only file this AUDIT
itself created. No prior current report for this exact date existed to
rotate.
