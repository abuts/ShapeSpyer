# Security current state

Audit date: 19-Nov-2026

Branch: `es_scattering`

Commit: `d5d07ffc` (merge of `develop` at `f6f0b404` into `es_scattering`)

Audit type: `AUDIT` (default scope: tracked and untracked non-ignored files;
Git-ignored files and archive contents excluded; `.git/` outside scope)

## Outcome

No code indicating deliberate malware, credential theft, covert persistence,
reverse shells, obfuscated payloads, or unauthorized data exfiltration was
found.

The six legacy findings remain present at the same locations. One new
command-injection finding reached this branch with the merge of `develop`.
The wider file classes that `AGENTS.md` now requires (notebooks, HTML and
JavaScript, LaTeX, pickled documentation, configuration, CI and committed
artifacts) add one portability and privacy finding and five informational
notes. None of these is evidence of malicious intent.

## Scope and method

The worktree holds 5,155 tracked files and no untracked non-ignored files.
Each file was classified by suffix, shebang and magic bytes. The risk-bearing
inventory is 1,516 files (1,050 distinct by SHA-256 content hash) and 735,122
lines:

- 143 Python files (137 distinct), including `shapes/`, `scripts/`, `tests/`,
  `bench/` and `examples/workshops/`
- 29 shell scripts (`*.bsh`)
- 44 Jupyter notebooks, inspected statically as JSON: code, Markdown and raw
  cells, magics, metadata, stored outputs and their MIME types, attachments
  and widget state
- 99 HTML, JavaScript, CSS and SVG files (75 distinct): 51 nbconvert exports,
  Sphinx-built pages and the Sphinx `_static` scripts
- 26 LaTeX files (`docs/_build/latex/*.tex`, `*.sty`, `*.cls`)
- 29 pickled Sphinx files (`docs/_build/doctrees/*.doctree`,
  `environment.pickle`), disassembled with `pickletools` without loading
- 21 NAMD/Tcl configuration files (`*.conf`, 15 distinct)
- 1,125 configuration, manifest and build files (696 distinct): YAML, JSON,
  TOML, GROMACS `.mdp`, `uv.lock`, `.gitlab-ci.yml`, `pyproject.toml`,
  `Makefile`s and Git attribute/ignore files

All 5,155 files except the archives, ordinary data included, were also
scanned for developer-specific absolute paths, credentials and private keys,
hidden Unicode controls (bidirectional, zero-width, line/paragraph
separators), and text addressed to automated tools. No file carries an
executable binary format (ELF, PE, Mach-O). 146 files carry the executable
bit: 29 shell, 24 Python, 21 configuration, 6 Tcl and 66 data files; on data
files the bit is a packaging artifact, not executable content.

Ten archives under `examples/**` were identified by size, SHA-256 and magic
bytes only. They were not listed, extracted or opened.

The review used a Git-aware inventory, content hashing, Python AST parsing,
targeted searches for dynamic execution, subprocess and shell invocation,
network access, persistence, credential access, encoded payloads, unsafe
deserialization and imports, destructive file operations and command or path
injection, manual review of every security-relevant match, and non-executing
Bash syntax parsing. All Python files parse. All shell scripts parse with
`bash -n`; `scripts/gmx-ana-solvation.bsh` needs `-O extglob`, since it
enables `extglob` before using it at line 493. Repository scripts, notebooks,
tests, downloaded code and external simulation engines were not executed.

## Findings

### Medium: shell-command injection in legacy analysis code

`scripts/ana_solution.py:1010` and `scripts/ana_solution.py:1017` build `ls`
and `tail` commands from command-line-derived paths and execute them with
`shell=True`. Filenames containing shell metacharacters can execute
additional commands.

Status: unchanged from the legacy and previous `es_scattering` reports.

### Medium: shell-command injection through executable paths

`scripts/dlm_equilibrate.py:1020` and `scripts/dlm_production_run.py:1141`
concatenate a user-provided, resolved DL_MESO executable path into a command
string executed with `shell=True`.

Status: unchanged.

### Medium/low: serialized YAML controls dynamic imports

`shapes/project/base/item.py:124` imports a module named by serialized project
or asset data; the deserialization call sites at lines 320 and 424 import
before validating the resulting type. YAML is read with `yaml.safe_load`
throughout, but an untrusted record can cause import-time execution of a
module already available on `sys.path`.

Status: unchanged.

### Low exposure, high consequence: benchmark helper evaluates commands

`bench/NAMD/test_namd.bsh:58` executes `eval ${CMD}`. The checked-in drivers
supply fixed commands; direct invocation with an untrusted first argument
gives arbitrary shell execution. The merged change to this file (lines 85-90,
`compare_psf.py` for `.psf` files) does not touch the `eval`.

Status: unchanged.

### Low: broad destructive benchmark cleanup

`bench/do_tests.bsh:107`, `bench/do_tests.bsh:228` and `bench/do_tests.bsh:236`
perform recursive or globbed cleanup of backup, `inp` and `ref` paths. An
incorrect working directory or `--dirs` argument can remove unintended test
data.

Status: unchanged.

### Informational: intentional network access

`shapes/project/files/library.py:86` creates an HTTP downloader;
`library.py:94-104` fetch the asset index and `library.py:246` downloads
assets with hashes supplied by that index. Expected behavior; the index is
part of the trusted supply chain.

Status: unchanged.

### Medium: command injection in generated NAMD setup scripts

`scripts/namd_setup_from_apl.py` writes `run_setup.sh` and `run_all.sh` and
makes them executable (`write_executable`, line 527). Values from the
command line and from the recommendations JSON are interpolated into shell
text without quoting:

- line 482: the `shape` command line, `" ".join(argv)`, unquoted;
- lines 456-457: `--toppar` and `--namd_templates` inside
  `"${TOPPAR:-...}"`, where `$(...)` and `` ` `` still expand;
- lines 485-507: file names and numeric options unquoted;
- lines 439-443: `record['pressure_mNm']`, `record['target_apl_A2']` and
  `record['strategy']` inside comment lines, where a newline in a JSON value
  ends the comment and starts a command.

Running a generated script built from crafted arguments or a crafted
recommendations file executes arbitrary commands. Quoting each value with
`shlex.quote`, and rejecting newlines in values placed in comments, would
remove this.

Status: new on `es_scattering` since the previous report; it arrived with
the merge of `develop`. Not present in the legacy report.

### Low (release-blocking under "Portable committed artifacts"): developer-specific absolute paths

294 committed files contain absolute paths. The developer-specific roots are
`/home/avb7119` (220 files), `/home/andrey` (39), `/home/srb73435` (5),
`/home/alex` (5), `/Users/valerialosasso` (3), `/home/saul-beck-stfc` (1) and
`/work4/scd` (6); they disclose usernames and worktree locations. By class:

- 226 data files: CLI reference logs in `bench/{SDS,PDB,CTA,CONFIG-dlp,FIELD-dlm,NAMD,CG}/ref/*.log`
  (`Working dir`/traceback lines), for example
  `bench/SDS/ref/CLI_SDS_SO4C12_smiles_az.gro.log`; `bench/NAMD/inp/shape.log`
  (traceback, `/Users/valerialosasso`); NAMD outputs
  `bench/NAMD/ref/runs/*.out` (`/work4/scd`); GROMACS `.xvg` headers in
  `examples/GMX_CTAB_Ball/**`, for example
  `examples/GMX_CTAB_Ball/CTAB16/equil05/eq0/CTA178-BRA178-wTIP3-eq0-CC-PBC-gro_GyrRXYZ-PCA.xvg:7`;
  PNG metadata in `docs/_build/html/_images/*.png` and `docs/images/*.png`;
  LaTeX `docs/_build/latex/*.fls`; logs and outputs under
  `examples/GMX_CG_Bilayer/`, `examples/NAMD_POPC_Bilayer/`,
  `examples/NAMD_Membrane_Proteins/` and `examples/DLF2GMX_DPPC/`; the
  CHARMM topology file `bench/NAMD/toppar/top_all36_cgenff.rtf` and its three
  copies (`/home/alex`)
- 5 notebooks, in stored outputs and one commented magic:
  `examples/GMX_DOPC_ETOH/GMX_DOPC_ETOH_Tutorial.ipynb:153,334,1005`,
  `examples/GMX_LIPS_VES/GMX_LIPS_VES_Tutorial.ipynb`,
  `examples/GMX_SDS_Ball/GMX_SDS_Ball_Tutorial_1w.ipynb`,
  `examples/DPD_SDS_Ball/DPD_SDS_Ball_Tutorial_1w.ipynb:139` and
  `DPD_SDS_Ball_Tutorial_2w.ipynb`
- 21 HTML exports and Sphinx pages carrying the same outputs, for example
  `examples/GMX_SDS_Ball/GMX_SDS_Ball_Tutorial_2w.html` (32 occurrences)
- 29 pickled doctrees and `environment.pickle` (Sphinx source paths), and
  `docs/_build/latex/shapespyer.tex`, `shapespyer2.tex`
- documentation sources `docs/example-dopc-etoh-gmx.rst:165,293,436` and
  `docs/example-lips-ves-gmx.rst`, with their `_sources` copies and
  `docs/_build/doctest/output.txt`
- `examples/GMX_CTAB_Ball/CTAB16/equil05/mdout.mdp:12`
- `scripts/dlm_atoms2beads.py:86` (commented `sys.path.insert`)

Not counted as developer-specific: `/home/user` and `/home/usr` in
installation examples, `/home/joe` and `/home/mary` in the GROMACS `mdout.mdp`
template comment, `/root/.local` in `.gitlab-ci.yml:63,127` (the CI image),
and the citations quoted inside other audit reports.

Status: new to this report; the previous `es_scattering` and legacy reports
did not scan for paths. Most files predate this branch.

### Informational: unpinned downloads in workshop material

`examples/workshops/create_tutorial_01.py:59-62` and the workshop notebooks
built from it install Shapespyer with `pip` from the mutable Git branch
`workshop-tutorials` when run in Google Colab. `create_tutorial_01.py:76` and
`create_tutorial_02.py:261,284,538`, with the matching notebook cells,
download input, parameter, template and reference files from raw GitLab URLs
on the same branch without hash checks. Whoever can push to that branch
controls what a workshop participant runs.

Status: new to this branch with the merge of `develop`.

### Informational: third-party scripts in nbconvert HTML exports

51 committed nbconvert HTML exports load `require.js` 2.1.10 and MathJax 2.7.7
from `cdnjs.cloudflare.com` (lines 6 and 7295) without Subresource Integrity
attributes. Opening an export in a browser runs whatever that CDN serves. This
is the stock nbconvert template.

Status: new to this report (file class not previously audited).

### Informational: Python-tagged YAML in committed example outputs

Seven generated option files carry `!!python/object/apply` and `!!python/tuple`
tags for NumPy values: five `configL_SDS-CTA_*.gro.yaml` in
`examples/GMX_SDS-CTAB_Mix/out/` and two `configS_SDS_*.yaml` in
`examples/GMX_SDS_Ball/usr-out/`. They come from `yaml.dump` in
`shapes/basics/options.py:1777`. Shapespyer reads YAML only with `safe_load`,
which refuses these tags, so they are inert in the package; another tool
loading them with an unsafe loader would construct the objects.

Status: new to this report.

### Informational: archive names that do not match their format

`examples/DPD_SDS_Ball/jnbooks-org.tar.xz` and
`examples/GMX_DPPC_Tails/ref-out.tgz` are uncompressed tar files (their first
bytes are a member name, not the xz or gzip magic). The other eight archives
carry the xz magic. No member was inspected.

Status: new to this report (archives were not inventoried before).

## Reviewed behavior not raised as a finding

- Branch-specific code relative to `develop` (`shapes/project/analysis.py`,
  `structure.py`, `layers.py`, `composition.py`, `species.py`,
  `files/manager.py`, `files/staging.py`, `base/asset.py`,
  `shapes/ioports/iotop.py`, `scripts/ana_sans.py` and their tests) contains
  no subprocess, network, dynamic-code, credential or new destructive
  behavior. `Job.call` (`shapes/project/files/staging.py:229`) passes an
  argument list to `subprocess.Popen` without a shell. SANS work runs
  SincCity in the managed child process with fixed output names in the job
  scratch.
- Code merged from `develop`: `scripts/namd_prepare_protein.py`,
  `namd_resources.py`, `namd_dspc_monolayer_groupdens.py`,
  `bench/NAMD/compare_psf.py` and the changed `namd_setup_equil.py`,
  `namd_setup_psf.py` and `namd_solvate.py` show no shell, network or
  dynamic-code behavior; `namd_solvate.py` removes only its own temporary
  and output files, and `namd_setup_from_apl.py:374-377,568-575` replaces a
  setup directory only when `--force` is given.
- `.gitlab-ci.yml` (changed only by `uv sync --extra protein`, line 154)
  references protected variables (`ACCESS_TOKEN`, `CI_JOB_TOKEN`,
  `PYPI_TOKEN`) without committing values; the release job embeds
  `ACCESS_TOKEN` in a remote URL (line 13) and two jobs use `:latest` images
  (lines 43, 252). These are CI hardening points, not repository content
  risks. `pyproject.toml` adds the optional `protein` extra (`pdbfixer`, pinned
  from PyPI in `uv.lock`) and three console entry points.
- Notebook shell magics are workflow commands (`shape`, `gmx`, `dlm-*`, `ls`,
  `cat`, `mkdir`) and cleanup of GROMACS backups (`!rm "#"*`, `!rm eq?/"#"*`,
  `!rm *dat *frm* ana-trajectory.log`); `examples/projects/basic_project.ipynb`
  removes only its own `DemoProj` folder. No notebook stores HTML or
  JavaScript output, attachments or widget state; stored outputs are plain
  text, PNG images and widget-view references.
- The pickled Sphinx files reference only `docutils`, `sphinx`, `pathlib`,
  `collections`, `builtins.set` and `builtins.dict`: a genuine Sphinx build
  with no execution gadgets. Sphinx would load them only during an
  incremental documentation build.
- Sphinx `_static` scripts are the stock files (`jquery.js`, `doctools.js`
  with its `new Function` plural rule, `sphinx_highlight.js` with a
  `javascript:` link, `searchtools.js`, the Read the Docs theme). LaTeX files
  contain no `\write18`, shell escape or `\openout`. Tcl configuration files
  contain no `exec`, pipes, `source` or sockets.
- `README.md` holds one zero-width space at the end of a sentence; it hides no
  content.
- Existing `shutil.rmtree` calls in the file manager remain limited to managed
  scratch, project and asset directories; `nohup` in GROMACS analysis scripts
  launches documented local commands.

## Comparison with earlier security states

### Same-branch earlier state

Compared with `audit/security_current_state_es_scattering_18-Nov-2026.md`
(commit `87715d0c`), the most recent report with the `es_scattering` stamp:

- **New:** the Medium command injection in generated NAMD setup scripts and
  the informational unpinned workshop downloads, both from the merge of
  `develop`.
- **New to this report through wider scope (not comparable):**
  developer-specific absolute paths, the nbconvert CDN scripts, the
  Python-tagged YAML outputs and the archive format mismatches. The earlier
  report did not audit those file classes, so whether they changed cannot be
  determined from it.
- **Unchanged:** all six legacy findings, at the same lines.
- **Resolved:** none.
- **Malicious-code assessment:** unchanged; neither report found evidence of
  malicious intent or an implanted payload.
- **Scope difference:** the earlier report covered 149 Git-visible Python and
  shell files (83,730 lines). This report covers 1,516 risk-bearing files
  (735,122 lines) across every class `AGENTS.md` defines, scans all 5,155
  files for paths, credentials and hidden characters, and identifies the
  archives superficially.

### Legacy state

Compared with `audit/security_legacy_state_develop_18-Nov-2026.md`:

- **New:** the generated-script command injection and the five path,
  download, CDN, YAML and archive items above.
- **Unchanged:** all six legacy findings.
- **Resolved:** none.
- **Scope difference:** the legacy audit was a deep audit of 449 Python and
  shell files, ignored backups included. This default audit excludes
  Git-ignored files and backups and does not reassess them, but covers
  notebooks, web, LaTeX, pickle, configuration, CI and data files that the
  legacy audit did not. The legacy report recorded no commit hash.

## Negative findings

- No `eval`, `exec` or `compile` on dynamic input, `os.system` or `os.popen`,
  pickle, marshal or shelve loading, unsafe `yaml.load`, socket creation,
  `ctypes`, encoded-payload decoding, `chmod` beyond the generated scripts and
  one permission test (`tests/shapes_unit_tests/project/files/test_config.py:57`),
  cron, service, shell-profile or SSH-key modification, or credential-store
  access in Python code.
- No shell script uses download tools, remote shells, `sudo`, system services,
  credential locations or encoded payloads.
- No committed private key, access token or password value.
- No executable binary, and no bidirectional or concealing Unicode control
  characters.
- No text addressed to automated tools to induce unsafe actions.

## Limitations and integrity statement

This was a static audit, not proof that malicious behavior is absent.
Git-ignored files (including `.venv/` and caches), the contents of the ten
archives, external dependencies including SincCity and pdbfixer, downloaded
assets, simulation-engine binaries, runtime inputs, runtime-only behavior and
the remote content behind the workshop URLs and CDN links were outside scope.
Binary simulation data (`.tpr`, `.trr`, `.xtc`, `.dcd`, `.edr`, `.cpt`) was
classified as data and scanned only for embedded paths.

No audited file was modified or executed. The scan helpers ran outside the
repository and only read files. No report rotation was required, because
`audit/security_current_state_es_scattering_19-Nov-2026.md` did not exist; the
write of this report is the only change in the worktree. Reports for other
branches were not used as comparison states.
