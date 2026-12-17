# Repository working agreements

## Scope and architecture

- Treat `shapespyer` as the application and workflow layer for constructing,
  preparing, running, and analysing soft-matter and biomolecular simulations.
- Preserve support for the established external simulation engines and their
  file formats. Do not change command-line behaviour, file naming, topology
  conventions, units, or generated workflow layout as incidental clean-up.
  Keep Shapespyer-specific aggregate design, workflow orchestration, and external-engine strictly integration within the shapespyer repository.
- When transferring established chemistry data or behaviour to another package,
  record provenance and retain compatibility tests, but avoid creating a
  reverse runtime dependency from the lower-level external package to `shapespyer`.

## Working with legacy and generated material

- Much of this repository contains established scripts, examples, notebooks,
  benchmark references, and generated documentation. Do not broadly modernize,
  reformat, relocate, or delete them outside the requested scope.
- Edit documentation sources rather than files under `docs/_build/` unless the
  task explicitly requests regenerated published documentation.
- Treat benchmark reference files as behavioural baselines. Update them only
  after explaining the behavioural difference and verifying that it is intended.
- Do not run external MD engines or overwrite example simulation artifacts
  unless the task explicitly requires it and the exact target is known.
- Do not remove a self-consistent historical algorithmic path merely because it
  is currently unreachable. Report its purpose and reachability and obtain user
  approval before deletion.

## Change discipline

- Assume any unrecognized repository change was introduced by the user.
  Preserve it and do not revert, overwrite, rename, stage, or delete it.
- Maintain backward compatibility for public scripts and console entry points
  unless an explicit migration is requested. Check both direct Python use and
  the entry points declared in `pyproject.toml` when changing their interfaces.
- Respect the existing gradual lint-adoption boundaries in `pyproject.toml`.
  Do not turn a focused change into a repository-wide lint rewrite.
- Keep units, atom ordering/naming, molecule counts, component fractions, and
  topology/configuration correspondence explicit at package and file-format
  boundaries.
- Update source documentation and relevant examples when user-facing behavior
  changes, while keeping generated HTML changes separate.

## Verification and commits

- Prefer `uv run pytest` for the relevant tests and `uv run ruff check` for code
  within Ruff's configured scope. Start with focused tests, then run the full
  practical suite before a final code-refactor commit when feasible.
- Treat workflows that require unavailable external executables or substantial
  simulation data separately from Python unit tests; report exactly what was
  and was not exercised.
- Do not commit unless explicitly requested. Split requested commits into
  logically coherent changes and follow the repository's established commit
  style.
- Stage only files in the requested change. Do not include generated
  documentation, simulation outputs, benchmark changes, notebooks, lockfiles,
  or other user work unless explicitly requested.

## Security audit

### AUDIT specification

- `AUDIT` is the shortcut/alias for the following user-requested task:

  > Audit the complete `shapespyer` worktree, without folder-wise exclusions,
  > for potentially malicious code, executable behavior, or other dangerous
  > active content. Inspect the risk-bearing file classes defined below. Do not
  > edit audited worktree files; only report the results.

- A default `AUDIT` covers tracked and untracked non-ignored files throughout
  the worktree, but only when they are an already-unpacked, non-archive
  risk-bearing file. Exclude files ignored by Git and exclude archives. The
  repository's `.git/` administration directory is not worktree content and is
  outside the audit.
- Risk-bearing files include source code and scripts in any language; files
  with executable permission or executable binary formats; manifests,
  configuration, build, packaging, automation, CI/CD and workflow files; HTML,
  JavaScript, SVG/XML with active content, LaTeX and similar documents capable
  of invoking commands or loading external content; Jupyter notebooks as
  limited below; and any other already-unpacked file whose format or content
  can directly encode commands, hooks, macros, active content, credentials, or
  an executable payload. Ordinary datasets, simulation results, media, and
  generated outputs are outside regular AUDIT unless they have one of those
  active or risk-bearing properties.
- `DEEP AUDIT` and `DEEP_AUDIT` are aliases for an expanded AUDIT that also
  includes Git-ignored risk-bearing worktree files and backups. Use the expanded
  scope when the user otherwise makes it clear that ignored files, backups
  generally, or particular ignored files must be included. Both modes remain
  repository-wide without folder-wise exclusions, and both exclude `.git/`.
- In addition, `DEEP AUDIT`/`DEEP_AUDIT` must identify archives and inspect only
  their file-level metadata, magic/header information, size and checksum for
  superficial indicators of risk. Do not request or generate an archive member
  listing, recursively inspect members, extract, mount, or unpack an archive
  unless the user explicitly requests that additional work for the particular
  audit. An archive is outside regular `AUDIT` even when Git-visible.
- Use content hashes to identify duplicate in-scope files without treating
  identical copies as independent evidence.
- Perform a read-only static audit. Inventory the exact in-scope files and the
  exclusions applied. Inspect source and script languages for dynamic
  execution, subprocess and shell invocation, network access, persistence,
  credential access, obfuscation, destructive file operations, unsafe
  deserialization/imports, and command or path injection.
- Inspect every part of each existing Jupyter notebook statically as JSON:
  code, Markdown and raw cells, magics, metadata, stored cell outputs, rich
  display data, attachments and widget state. Treat outputs already present in
  the notebook as auditable repository content, whether the user retained them
  for testing, ordinary work or the audit. Do not open or execute the notebook
  in a live kernel, and do not create, refresh or otherwise regenerate outputs
  as part of `AUDIT` or `DEEP AUDIT`.
- Inspect text and structured data for embedded commands or payloads, unsafe
  hooks, external downloads, secret or credential leakage, suspicious encoded
  content, and instructions that could cause an automated tool to perform an
  unsafe action. Inspect symlinks as links and do not traverse a target outside
  the repository.
- Inspect executable, binary, or otherwise non-text files statically using
  appropriate metadata, format, printable-string, import/symbol and checksum
  inspection where the available tools permit it. Never execute an audited file
  merely to identify or assess it.
- Manually review every security-relevant match and distinguish intended
  repository, simulation, documentation, and workflow behavior from
  vulnerabilities and evidence of malicious intent. Do not run repository
  scripts, notebooks, external simulation engines, or downloaded code as part
  of an ordinary static audit.
- Unpacking archives, inspecting archive members, executing notebooks, or
  generating notebook artifacts requires an explicit user request. Treat such
  work as a separately authorized, isolated dynamic/deep-analysis step and
  state its risks and limits before proceeding. Without that request, report
  only the potential risks observable from the permitted superficial archive
  inspection and static inspection of the notebook as stored; do not imply
  that archive members or runtime notebook behavior were cleared.
- The audited worktree must remain unchanged. The required audit-report
  rotation and report write described below are the only file changes made by
  AUDIT.

### When to offer or run AUDIT

- Every time the user requests that an AI agent push any branch to a remote,
  including a remote named `remote` or `origin`, ask whether to invoke `AUDIT`
  or skip it before running `git push`. Do not infer the answer from an earlier
  push request.
- Every time the user asks an AI agent to merge or rebase any branch or set of
  branches, ask whether to invoke `AUDIT` or skip it before performing the
  merge or rebase.
- Do not ask whether to run `AUDIT` merely because the user requests a commit.
- If a commit request or a prompt that assumes a pending commit contains the
  exact uppercase alias `AUDIT`, run the audit immediately before creating that
  commit.
- Treat `DEEP AUDIT` and `DEEP_AUDIT` as audit triggers under the same timing
  rules, but use the expanded Git-ignored-file scope defined above.
- If the user requests a security audit or security check in ordinary words,
  run `AUDIT`; when a commit is pending, run it immediately before the commit.
- A request to commit, merge, rebase, or push does not itself authorize any of
  those operations unless the repository's other working agreements and the
  user's request authorize it.

### Audit report history

- Preserve `audit/security_legacy_state_develop_18-Nov-2026.md` permanently.
  Never replace, update, rename, or remove it.
- For every new AUDIT, write the new report as
  `audit/security_current_state_<branch>_<day-month-year>.md`, using the branch
  checked out during the audit and the audit date. Format the date as
  `DD-Mon-YYYY`, for example `18-Nov-2026`.
- Keep the current report as one file even when a branch name contains `/`:
  replace `/` with `-` in the filename's `<branch>` stamp and record the exact,
  unmodified branch name and the mnemonic alias for the audit mode (`AUDIT` or `DEEP_AUDIT`) inside the report.
- Before writing a new current report, first compute its complete target file
  name, including the new report's branch and date stamps. Back up a report
  only when that exact target file already exists and would be overwritten.
- Back up that exact colliding report by renaming it so that only `current`
  becomes `previous`. Keep its branch and date stamps intact; for example,
  `security_current_state_develop_18-Nov-2026.md` becomes
  `security_previous_state_develop_18-Nov-2026.md`.
- Do not rename, rotate, or otherwise alter current reports bearing a different
  branch or date stamp. Multiple current reports for distinct branches or audit
  dates may coexist in `audit/`.
- Every current report must compare its findings only with earlier current or
  previous reports carrying the same branch stamp, plus
  `audit/security_legacy_state_develop_18-Nov-2026.md`. Use the most recent
  applicable same-branch report; when an exact target collision was rotated,
  that same-branch, same-date previous report is the immediate comparison.
- Never use a current or previous report from another branch as a comparison
  state. If no earlier report for the audited branch exists, say so and compare
  only with the legacy state. State which findings are new, resolved,
  unchanged, or cannot be compared, and identify any audit-scope differences.
- Report the files and patterns examined, limitations of the static audit, all
  security-relevant findings with severity and source locations, and whether
  there is evidence of malicious code. Confirm that audited source files were
  not modified or executed. 
- Also report any developer-specific absolute paths in committed manifests, 
  logs, fixtures, reference outputs, generated metadata, documentation, jupyter 
  notebooks or other publicly released files. This includes home directories, 
  usernames, worktree locations, virtual-environment paths, and machine-specific 
  tool paths. 

## Portable committed artifacts

- Never store developer-specific absolute paths in committed manifests, logs,
  fixtures, reference outputs, generated metadata, documentation, jupyter notebooks or other publicly released files. This includes home directories, usernames, worktree locations, virtual-environment paths, and machine-specific tool paths. 
- Runtime code may resolve absolute paths internally when required for reliable
  execution, but it must serialize a portable representation instead. Record
  repository-relative paths, a repository-relative working directory, generic
  executables such as `python`, or an explicit placeholder such as
  `${REPO_ROOT}`.
- Keep runtime command construction separate from manifest serialization. A
  subprocess may receive resolved absolute paths while its persisted manifest
  records the equivalent sanitized, reproducible command.
- Before committing generated or reference material, scan it for local path
  leakage such as `/home/`, `/Users/`, drive-qualified user directories,
  virtual-environment locations, usernames, and worktree names. Treat any such
  occurrence as a release-blocking portability and privacy defect unless the
  path is intentional, fictional example data.

## Cross-repository checks

- When Shapespyer consumes behavior, API(s) or data(sets) originating in external 
  packages or resources, test the actual sibling checkout or a clearly identified 
  released version and record which one was used against any previously recorded 
  version data if/where available.
- Do not assume that equal SMILES or topology labels guarantee equal atom order,
  names, stereochemistry, coordinates, or units. Verify the mapping explicitly.
- Keep cross-repository changes in separate commits per repository so each
  project remains independently reviewable and reversible.
