# Security current state

Audit mode: `AUDIT`

Audit date: 18-Nov-2026

Branch: `dev_audit_ab`

Audited commit: `d523ab1bc27bf3fd57a4deee34a40325206833b2`

## Outcome

No code indicating deliberate malware, credential theft, covert persistence,
reverse shells, obfuscated payload execution, or unauthorized data
exfiltration was found.

The regular audit reproduced the security-relevant legacy defects and the
release-blocking portability/privacy defect identified during the same day's
deep review: developer-specific absolute paths occur in 239 tracked files.
These findings are not evidence of malicious intent.

## Scope and method

This was a repository-wide, read-only static `AUDIT`. It covered tracked and
untracked non-ignored, already-unpacked risk-bearing files without folder-wise
exclusions. Git-ignored files, `.git/`, and all archives were excluded, as
required for regular mode.

`git ls-files -co --exclude-standard` identified 6,145 tracked or eligible
untracked files. Of these, 1,565 unpacked files (41,513,663 bytes) met the
risk-bearing criteria. Overlapping classifications were:

- 175 source/code files;
- 1,062 manifests, configuration, build, package, automation, and workflow
  files;
- 215 executable-permission or shebang-bearing files, of which 206 carried an
  executable permission bit;
- 39 risk-bearing documentation files; and
- 146 active documents, including 42 Jupyter notebooks.

Eleven visible archives totaling 757,448,328 bytes were identified only so
that they could be excluded. Their headers, hashes, and contents were not
inspected in this regular mode. No Git-visible symlink, setuid/setgid file, or
native executable format was in scope.

All 1,565 in-scope files were hashed. There were 1,038 unique hashes and 330
duplicate-content groups comprising 857 files. Identical generated/reference
copies were not treated as independent evidence.

Static Python AST review covered 127 Python-family source files. Shell,
JavaScript, manifest/configuration, HTML/SVG/XML, LaTeX, secret/payload marker,
Unicode control, permissions, and executable-format checks were also
performed. Security-relevant matches were manually triaged against the
repository's documented simulation and documentation behavior.

The 42 in-scope notebooks were parsed as stored JSON without using a kernel.
The review included 1,225 code and Markdown cells, metadata and attachments,
and all 258 stored outputs (approximately 2.91 MB of serialized output). Stored
outputs contained no credential marker or active HTML/JavaScript indicator.

The renamed
`audit/security_legacy_deep_state_dev_audit_ab_18-Nov-2026.md` was preserved
unchanged and, as a non-ignored documentation file, was included in this
regular audit's static content review.

Ordinary simulation datasets, trajectories, numerical results, inert media,
and generated outputs were excluded unless their format, permissions, or
content made them risk-bearing. Stored notebook outputs were included under
the notebook-specific rule. A separate committed-artifact portability scan
covered tracked text artifacts regardless of that exclusion.

No repository script, binary, test, notebook, downloaded code, or external
simulation engine was executed. The audited worktree files were not edited.
This report is the audit's only worktree change.

## Findings

### Release-blocking: developer-specific absolute paths in committed artifacts

The portability scan found developer-specific absolute paths in 239 tracked
files: 150 under `bench/`, 61 under `examples/`, 26 under `docs/`, one under
`scripts/`, and one under `shapes/`. Five affected files are notebooks. The
matches expose home-directory user names, checkout locations, virtual
environment paths, and machine-specific executable paths.

Representative locations include:

- `bench/CG/ref/convert-aa2cg4-dmax3.5_SDS80_wM_3frames_dcd.log:1`;
- `bench/CONFIG-dlp/ref/CONFIG_CLI_CONFIG_NC15H34_smiles_az_DTA_ball_nmr64_lr15_cr11.94A_rev.log:27`;
- `examples/GMX_DOPC_ETOH/GMX_DOPC_ETOH_Tutorial.ipynb:153`;
- `examples/GMX_LIPS_VES/GMX_LIPS_VES_Tutorial.ipynb:667`;
- `examples/GMX_SDS_Ball/GMX_SDS_Ball_Tutorial_1w.ipynb:130`;
- `examples/NAMD_Membrane_Proteins/single_protein/single_POPC-CHL1-PSM_mi130-70-123-329_mx0-0-0-0_frc34x33x33_bilayer_ns10_zs30A_prot1_alpha0_theta90_fpcircle.pdb.log:8`;
- `scripts/dlm_atoms2beads.py:86`; and
- `shapes/project/structure.py:152`.

This violates the repository's portable-committed-artifact rule and is a
privacy and reproducibility defect, not malicious behavior.

### Medium: shell-command injection in legacy analysis code

`scripts/ana_solution.py:1010` and `scripts/ana_solution.py:1017` concatenate
command-line-derived paths into `ls` and `tail` strings and execute them with
`shell=True`. Shell metacharacters in an input filename can execute additional
commands.

### Medium: shell-command injection through executable paths

`scripts/dlm_equilibrate.py:1020` and
`scripts/dlm_production_run.py:1141` concatenate a user-provided DL_MESO
executable path into a command string and use `shell=True`. An existing path
containing shell metacharacters can cause unintended shell execution.

### Medium/low: serialized YAML controls dynamic imports

`shapes/project/base/item.py:124` imports a module named by serialized project
or asset data. YAML itself is read using `yaml.safe_load`, but importing an
attacker-selected module already present on `sys.path` can run its import-time
code before the resulting class is validated.

### Low exposure, high consequence: benchmark helper evaluates commands

`bench/NAMD/test_namd.bsh:58` executes `eval ${CMD}`, with `CMD` supplied by its
first argument. Checked-in callers use fixed commands, but direct invocation
with untrusted input provides arbitrary shell execution.

### Low: destructive cleanup commands

`bench/do_tests.bsh:107`, `bench/do_tests.bsh:228`, and
`bench/do_tests.bsh:236` perform recursive or globbed cleanup of benchmark
backup, `inp`, and `ref` paths. Five in-scope notebook code cells also contain
explicit `rm` commands over current-directory backup or analysis-output globs,
including cells in `examples/GMX_SDS_Ball/GMX_SDS_Ball_Tutorial_2w.ipynb` and
`examples/GMX_LIPS_VES/GMX_LIPS_VES_Tutorial.ipynb`. These are visible,
intentional maintenance/workflow steps, but a wrong working directory can
remove unintended data.

### Informational: intentional network and active-document behavior

`shapes/project/files/library.py` intentionally downloads an asset index and
assets. Asset hashes are supplied by the downloaded index, so that index and
endpoint remain trusted supply-chain inputs.

Thirty-five in-scope HTML/XML documents contain active scripting, and 35 load
external script resources, principally expected notebook-export RequireJS and
MathJax resources. Opening them in a browser can execute JavaScript and make
network requests. No suspicious injected payload was identified. No LaTeX
shell-escape primitive was found.

No live secret matching the reviewed private-key, AWS access-key, GitHub token,
environment-secret, or common API-key patterns was identified. No Unicode
bidirectional source concealment was found.

## Explicit archive exclusions

The following archives were outside regular `AUDIT` and received no header,
checksum, member-list, or content inspection in this invocation:

- `examples/GMX_LIPIDS_WORKFLOW/usr-ref.tar.xz`;
- `examples/DPD_SDS_Ball/jnbooks-new.tar.xz`;
- `examples/DPD_SDS_Ball/jnbooks-org.tar.xz`;
- `examples/DPD_SDS_Ball/ref-equil-prod.tar.xz`;
- `examples/GMX_DOPC_ETOH/ref-equil.tar.xz`;
- `examples/GMX_DOPC_ETOH/ref-out.tar.xz`;
- `examples/GMX_DPPC_Tails/ref-out.tgz`;
- `examples/GMX_LIPS_VES/ref-equil.tar.xz`;
- `examples/GMX_SDS_Ball/jnbooks-new.tar.xz`;
- `examples/GMX_SDS_Ball/jnbooks-org.tar.xz`; and
- `examples/GMX_SDS_Ball/ref-equil-ball.tar.xz`.

## Comparison with earlier state

There was no earlier `current` or `previous` report carrying the
`dev_audit_ab` branch stamp: the earlier deep report was intentionally renamed
to `security_legacy_deep_state_dev_audit_ab_18-Nov-2026.md`. Under the report
history rule, it is retained as a separate reference rather than used as a
formal current/previous comparison state. No report was rotated, no
cross-branch report was used, and this report is formally compared only with
`audit/security_legacy_state_develop_18-Nov-2026.md`.

- **Unchanged:** the two `shell=True` injection classes, serialized-data
  dynamic import, benchmark `eval`, broad benchmark cleanup, intentional asset
  download behavior, and the conclusion that no deliberate malicious code was
  identified.
- **Newly reported relative to the immutable legacy audit:**
  developer-specific absolute paths in 239 tracked artifacts. This check is
  required by the current rules but was not recorded in the legacy report.
- **Newly covered relative to the immutable legacy audit:** repository-wide
  Git-visible risk-bearing source, configuration, executable, active-document,
  and complete stored-notebook content. This is a scope expansion, not evidence
  of a branch regression.
- **Resolved:** none of the legacy findings was resolved in the audited state.
- **Not comparable in regular mode:** ignored dependencies and backups, opaque
  dependency binaries, and archive metadata/header observations are outside
  this invocation. The legacy audit's invalid Python backup with conflict
  markers is also ignored and therefore not part of the regular scope.

## Limitations

- Static review cannot prove the absence of behavior triggered only by runtime
  inputs, downloaded assets, external dependencies, or dynamically generated
  commands.
- Git-ignored risk-bearing files and backups were deliberately excluded.
- Archives were excluded completely. Their members may contain active or
  malicious files not visible to this audit.
- Notebooks were not executed and stored outputs were not regenerated.
- External resources referenced by HTML and application code were not fetched
  or independently authenticated.
