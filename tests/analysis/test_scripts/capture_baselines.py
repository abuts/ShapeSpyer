#!/usr/bin/env python3
# ruff: noqa: S404, S603, S607, T201  # Fixed local commands and CLI output.
"""Run analysis cases and compare their outputs with immutable references.

Each case lives in ``baseline/<case>``. Shared input files are stored once in
``baseline/inputs``; reference artifacts are stored in ``<case>/ref``; and a
new run writes directly into ``<case>``. Differences are reported and copied
to ``<case>/fails`` without modifying the reference artifacts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
BASELINE_ROOT = ROOT / "tests/analysis/baseline"
INPUT_ROOT = BASELINE_ROOT / "inputs"
REFERENCE_DIRECTORY = "ref"
FAIL_DIRECTORY = "fails"
NONCOMPARABLE_OUTPUTS = {
    "manifest.json",
    "ana-trajectory.log",
    "ana-lipid-tail-order.log",
    "ana-lipid-tails.log",
}


@dataclass(frozen=True)
class Case:
    """Portable definition of one analysis regression case."""

    kind: str
    trajectory: str
    reference: str
    script: str
    arguments: tuple[str, ...]
    extra_inputs: tuple[str, ...] = ()


def input_argument(filename: str) -> str:
    """Return an input path relative to a case working directory."""
    return (Path("..") / "inputs" / filename).as_posix()


SDS_DCD = "SDS80-NAT80-wTIP3_3frames.dcd"
SDS_GRO = "SDS80-NAT80-wTIP3.gro"
DPPC_DCD = "DPPC-wTIP3_3frames.dcd"
DPPC_PDB = "DPPC-wTIP3.pdb"
DPPC_MAP = "DPPC_martini_cgmap.json"
SDS_CG_DCD = "SDS80-wM_3frames_cg4.dcd"
SDS_CG_GRO = "SDS80-wM_3frames_cg4.gro"
SDS_MAP = "SDS-charm36-martini_cgmap.json"
DPPC_CG_DCD = "DPPC-CGW.dcd"
DPPC_CG_PDB = "DPPC-CGW.pdb"
POPC_ITP = "POPC.itp"
POPC_PSF = "POPC_single.psf"
POPC_MAP = "POPC_mapping.json"
POPC_PDB = "POPC-NA-CL-TIP3_bilayer.pdb"
POPC_DCD = "POPC-NA-CL-TIP3_bilayer_min.dcd"
DPPC_LPS_DCD = "DPPC_LPS_apl_sample_5frames.dcd"
DPPC_LPS_PDB = "DPPC_LPS_bilayer.pdb"
DPPC_LPS_ITP = "DPPC_LPS_bilayer.itp"
DPPC_LPS_PSF = "DPPC_LPS_bilayer.psf"

CASES = {
    "density_sds_micelle_no_water": Case(
        "density", SDS_DCD, SDS_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "-d", "nden,nsld", "-g", "0,8,0.2"),
    ),
    "density_sds_micelle_with_water": Case(
        "density", SDS_DCD, SDS_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "--wname", "TIP3", "-d", "nden,nsld",
         "-g", "0,8,0.2"),
    ),
    "density_dppc_bilayer_no_water": Case(
        "density", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-d", "nden,nsld", "-z", "0.1"),
    ),
    "density_dppc_bilayer_with_water": Case(
        "density", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--wname", "TIP3", "-d", "nden,nsld",
         "-z", "0.1"),
    ),
    "density_popc_bilayer_no_water": Case(
        "density", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "-d", "nden,nsld", "-z", "0.1"),
    ),
    "density_popc_bilayer_with_water": Case(
        "density", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "--wname", "TIP3", "-d", "nden,nsld",
         "-z", "0.1"),
    ),
    "subclusters_sds_micelle_no_water": Case(
        "subclusters", SDS_DCD, SDS_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "--snames", "SDS", "--dmax", "1.5,0.8"),
    ),
    "subclusters_sds_micelle_with_water": Case(
        "subclusters", SDS_DCD, SDS_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "--wname", "TIP3", "--snames", "SDS",
         "--dmax", "1.5,0.8"),
    ),
    "subclusters_dppc_bilayer_no_water": Case(
        "subclusters", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--snames", "DPPC", "--dmax", "1.5,0.8",
         "-z", "0.1"),
    ),
    "subclusters_dppc_bilayer_with_water": Case(
        "subclusters", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--wname", "TIP3", "--snames", "DPPC",
         "--dmax", "1.5,0.8", "-z", "0.1"),
    ),
    "subclusters_popc_bilayer_no_water": Case(
        "subclusters", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "--snames", "POPC", "--dmax", "1.5,0.8",
         "-z", "0.1"),
    ),
    "subclusters_popc_bilayer_with_water": Case(
        "subclusters", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "--wname", "TIP3", "--snames", "POPC",
         "--dmax", "1.5,0.8", "-z", "0.1"),
    ),
    "density_subclusters_sds_micelle_with_water": Case(
        "density_subclusters", SDS_DCD, SDS_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "--wname", "TIP3", "--snames", "SDS",
         "--dmax", "1.5,0.8", "-d", "nden,nsld", "-g", "0,8,0.2"),
    ),
    "density_subclusters_dppc_bilayer_with_water": Case(
        "density_subclusters", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--wname", "TIP3", "--snames", "DPPC",
         "--dmax", "1.5,0.8", "-d", "nden,nsld", "-z", "0.1"),
    ),
    "cgmap_dppc_bilayer_no_water": Case(
        "coarse_graining", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-c", "-j", input_argument(DPPC_MAP),
         "--snames", "DPPC", "--dmax", "1.5,0.8", "-o", "converted.dcd"),
        (DPPC_MAP,),
    ),
    "cgmap_dppc_bilayer_with_water": Case(
        "coarse_graining", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-c", "-j", input_argument(DPPC_MAP),
         "--wname", "TIP3,TIP3,WCG", "--wnmap", "4", "--wnmax", "4",
         "--wdmax", "0.47", "--snames", "DPPC", "--dmax", "1.5,0.8",
         "-o", "converted.dcd"),
        (DPPC_MAP,),
    ),
    "cgmap_popc_bilayer_no_water": Case(
        "coarse_graining", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "-c", "-j", input_argument(POPC_MAP),
         "--snames", "POPC", "--dmax", "1.5,0.8", "-z", "0.1",
         "-o", "converted.dcd"),
        (POPC_MAP,),
    ),
    "cgmap_popc_bilayer_with_water": Case(
        "coarse_graining", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "-c", "-j", input_argument(POPC_MAP),
         "--wname", "[TIP3,WCG,WM4]", "--wdmax", "0.36", "--snames", "POPC",
         "--dmax", "1.5,0.8", "-z", "0.1", "-o", "converted.dcd"),
        (POPC_MAP,),
    ),
    "cgmap_density_dppc_bilayer_no_water": Case(
        "coarse_graining", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-c", "-j", input_argument(DPPC_MAP),
         "-d", "nden,nsld", "-z", "0.1", "-o", "converted.dcd"),
        (DPPC_MAP,),
    ),
    "cgmap_density_dppc_bilayer_with_water": Case(
        "coarse_graining", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-c", "-j", input_argument(DPPC_MAP),
         "--wname", "[TIP3,WCG,WM4]", "--wdmax", "0.36", "-d", "nden,nsld",
         "-z", "0.1", "-o", "converted.dcd"),
        (DPPC_MAP,),
    ),
    "cg_density_sds_micelle_with_water": Case(
        "cg_density", SDS_CG_DCD, SDS_CG_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "-w", "TIP3", "-c", "-j", input_argument(SDS_MAP),
         "-d", "nden,nsld", "-g", "0,8,0.2"),
        (SDS_MAP,),
    ),
    "cg_density_dppc_bilayer_with_water": Case(
        "cg_density", DPPC_CG_DCD, DPPC_CG_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-w", "WCG", "-c", "-j",
         input_argument(DPPC_MAP), "-d", "nden,nsld", "-z", "0.1"),
        (DPPC_MAP,),
    ),
    "lipid_tail_order_popc_bilayer_whole_tail": Case(
        "lipid_tail_order", POPC_DCD, POPC_PDB, "ana_lipid_tails.py",
        ("--rnames", "POPC", "--head-atoms", "P", "--tail-atoms", "C218,C316",
         "--bilayer", "-o", "order"),
    ),
    "lipid_tail_order_popc_bilayer_per_carbon_no_top": Case(
        "lipid_tail_order", POPC_DCD, POPC_PDB, "ana_lipid_tails.py",
        ("--rnames", "POPC", "--tail-atoms", "C22-C23:C218,C32-C33:C316",
         "--bilayer", "-o", "order"),
    ),
    "lipid_tail_order_popc_bilayer_per_carbon_itp": Case(
        "lipid_tail_order", POPC_DCD, POPC_PDB, "ana_lipid_tails.py",
        ("--rnames", "POPC", "--tail-atoms", "C22:C218,C32:C316",
         "-t", input_argument(POPC_ITP), "--bilayer", "-o", "order"),
        (POPC_ITP,),
    ),
    "lipid_tail_order_popc_bilayer_per_carbon_psf": Case(
        "lipid_tail_order", POPC_DCD, POPC_PDB, "ana_lipid_tails.py",
        ("--rnames", "POPC", "--tail-atoms", "C22:C218,C32:C316",
         "-p", input_argument(POPC_PSF), "--bilayer", "-o", "order"),
        (POPC_PSF,),
    ),
    "lipid_tail_order_dppc_lps_bilayer_whole_tail": Case(
        "lipid_tail_order", DPPC_LPS_DCD, DPPC_LPS_PDB,
        "ana_lipid_tails.py",
        ("--rnames", "DPPC,ECLI", "--head-atoms", "P,OA6",
         "--tail-atoms", "C216,C316;C312,C512", "--bilayer", "-o", "order"),
    ),
    "lipid_tail_order_dppc_lps_bilayer_per_carbon_psf": Case(
        "lipid_tail_order", DPPC_LPS_DCD, DPPC_LPS_PDB,
        "ana_lipid_tails.py",
        ("--rnames", "DPPC,ECLI", "--tail-atoms",
         "C22:C216,C32:C316;C32:C312,C52:C512",
         "-p", input_argument(DPPC_LPS_PSF), "--bilayer", "-o", "order"),
        (DPPC_LPS_PSF,),
    ),
    "lipid_tail_order_dppc_lps_bilayer_per_carbon_itp": Case(
        "lipid_tail_order", DPPC_LPS_DCD, DPPC_LPS_PDB,
        "ana_lipid_tails.py",
        ("--rnames", "DPPC,ECLI", "--tail-atoms",
         "C22:C216,C32:C316;C32:C312,C52:C512",
         "-t", input_argument(DPPC_LPS_ITP), "--bilayer", "-o", "order"),
        (DPPC_LPS_ITP,),
    ),
    "lipid_tail_order_dppc_lps_bilayer_per_carbon_no_top": Case(
        "lipid_tail_order", DPPC_LPS_DCD, DPPC_LPS_PDB,
        "ana_lipid_tails.py",
        ("--rnames", "DPPC,ECLI", "--tail-atoms",
         ("C21:C22-C23:C216,C31:C32-C33:C316;"
          "C31:C32-C33:C312,C51:C53-C54:C512"),
         "--bilayer", "-o", "order"),
    ),
    "lipid_tail_order_dppc_lps_bilayer_per_carbon_dist_h": Case(
        "lipid_tail_order", DPPC_LPS_DCD, DPPC_LPS_PDB,
        "ana_lipid_tails.py",
        ("--rnames", "DPPC,ECLI", "--tail-atoms",
         ("C22-C23:C216,C32-C33:C316;"
          "C32-C33:C312,C52:C53-C54:C512"),
         "--dist_h", ".12", "--bilayer", "-o", "order"),
    ),
}


def sha256(path: Path) -> str:
    """Return the SHA-256 digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def case_directory(name: str) -> Path:
    """Return the flat working directory for a case."""
    return BASELINE_ROOT / name


def portable_command(name: str) -> list[str]:
    """Build the persisted command using only portable relative paths."""
    case = CASES[name]
    directory = case_directory(name)
    script = Path(os.path.relpath(ROOT / "scripts" / case.script, directory)).as_posix()
    return [
        "python",
        script,
        "-i",
        "input.dcd",
        "-r",
        input_argument(case.reference),
        *case.arguments,
    ]


def _input_filenames(case: Case) -> tuple[str, ...]:
    return (case.trajectory, case.reference, *case.extra_inputs)


def _artifact_records(directory: Path) -> dict[str, dict[str, int | str]]:
    return {
        path.name: {"size": path.stat().st_size, "sha256": sha256(path)}
        for path in sorted(directory.iterdir())
        if path.is_file() and not path.is_symlink() and path.name != "manifest.json"
    }


def clear_previous_run(directory: Path) -> None:
    """Remove only artifacts recorded by the preceding run."""
    failure_directory = directory / FAIL_DIRECTORY
    if failure_directory.exists():
        shutil.rmtree(failure_directory)
    manifest_path = directory / "manifest.json"
    if not manifest_path.exists():
        reference_manifest_path = directory / REFERENCE_DIRECTORY / "manifest.json"
        reference_manifest = json.loads(reference_manifest_path.read_text())
        known_outputs = set(reference_manifest.get("artifacts", {}))
        known_outputs.update(
            {"ana-trajectory.log", "ana-lipid-tail-order.log", "ana-lipid-tails.log"}
        )
        unexpected = [
            path for path in directory.iterdir()
            if path.name not in {REFERENCE_DIRECTORY, FAIL_DIRECTORY}
            and not (
                path.is_dir()
                and path.name.startswith(f"{REFERENCE_DIRECTORY}_")
            )
            and path.name not in known_outputs
        ]
        if unexpected:
            names = ", ".join(path.name for path in unexpected)
            message = f"unrecorded outputs in {directory}: {names}"
            raise FileExistsError(message)
        for filename in known_outputs:
            output = directory / filename
            if output.is_file() or output.is_symlink():
                output.unlink()
        return
    manifest = json.loads(manifest_path.read_text())
    for filename in manifest.get("artifacts", {}):
        artifact = directory / filename
        if artifact.is_file() or artifact.is_symlink():
            artifact.unlink()
    manifest_path.unlink()


def _comparable_files(directory: Path) -> dict[str, Path]:
    return {
        path.name: path
        for path in directory.iterdir()
        if path.is_file()
        and not path.is_symlink()
        and path.name not in NONCOMPARABLE_OUTPUTS
    }


def compare_outputs(
    name: str, *, update_failures: bool = True
) -> list[dict[str, object]]:
    """Compare outputs, optionally refreshing the materialized failures."""
    directory = case_directory(name)
    reference_directory = directory / REFERENCE_DIRECTORY
    failure_directory = directory / FAIL_DIRECTORY
    if update_failures and failure_directory.exists():
        shutil.rmtree(failure_directory)

    expected = _comparable_files(reference_directory)
    current = _comparable_files(directory)
    failures: list[dict[str, object]] = []
    for filename in sorted(expected.keys() | current.keys()):
        expected_path = expected.get(filename)
        current_path = current.get(filename)
        if expected_path is None:
            reason = "unexpected output"
        elif current_path is None:
            reason = "missing output"
        elif sha256(expected_path) != sha256(current_path):
            reason = "content mismatch"
        else:
            continue
        failure = {"file": filename, "reason": reason}
        if expected_path is not None:
            failure["reference_sha256"] = sha256(expected_path)
        if current_path is not None:
            failure["current_sha256"] = sha256(current_path)
        failures.append(failure)

    if failures and update_failures:
        failure_directory.mkdir()
        for failure in failures:
            filename = str(failure["file"])
            current_path = current.get(filename)
            if current_path is not None:
                shutil.copy2(current_path, failure_directory / filename)
            else:
                shutil.copy2(
                    expected[filename],
                    failure_directory / f"{filename}.missing-current.ref",
                )
        report = {"case": name, "failures": failures}
        (failure_directory / "report.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n"
        )
    if failures:
        for failure in failures:
            print(f"FAIL {name}: {failure['file']} ({failure['reason']})")
    else:
        print(f"PASS {name}: all comparable outputs match")
    return failures


def capture(name: str) -> int:
    """Run a case in its flat directory and compare it with its reference."""
    case = CASES[name]
    directory = case_directory(name)
    reference_directory = directory / REFERENCE_DIRECTORY
    if not reference_directory.is_dir():
        raise FileNotFoundError(reference_directory)
    for filename in _input_filenames(case):
        path = INPUT_ROOT / filename
        if not path.is_file() or path.is_symlink():
            raise FileNotFoundError(path)

    directory.mkdir(parents=True, exist_ok=True)
    clear_previous_run(directory)
    command = portable_command(name)
    runtime_command = [sys.executable, *command[1:]]
    staged_trajectory = directory / "input.dcd"
    if staged_trajectory.exists() or staged_trajectory.is_symlink():
        message = f"refusing to replace staged trajectory {staged_trajectory}"
        raise FileExistsError(message)
    staged_trajectory.hardlink_to(INPUT_ROOT / case.trajectory)
    print(f"Running {name} in {directory}", flush=True)
    try:
        result = subprocess.run(
            runtime_command,
            cwd=directory,
            text=True,
            capture_output=True,
            check=False,
        )
    finally:
        staged_trajectory.unlink()
    (directory / "stdout.txt").write_text(result.stdout)
    (directory / "stderr.txt").write_text(result.stderr)

    git_head = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=True,
    ).stdout.strip()
    source_paths = (
        ROOT / "scripts" / case.script,
        ROOT / "shapes/stage/protomolecularsystem.py",
    )
    manifest = {
        "case": name,
        "analysis_kind": case.kind,
        "git_head": git_head,
        "working_directory": ".",
        "reference_directory": REFERENCE_DIRECTORY,
        "trajectory_staging": {
            "path": "input.dcd",
            "source": input_argument(case.trajectory),
            "method": "temporary hard link",
        },
        "command": command,
        "input_files": {
            input_argument(filename): sha256(INPUT_ROOT / filename)
            for filename in _input_filenames(case)
        },
        "source_files": {
            os.path.relpath(path, directory): sha256(path) for path in source_paths
        },
        "returncode": result.returncode,
        "artifacts": _artifact_records(directory),
    }
    (directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    failures = compare_outputs(name)
    print(
        f"{name}: exit {result.returncode}, "
        f"{len(manifest['artifacts'])} artifacts, {len(failures)} differences"
    )
    return result.returncode or bool(failures)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="?", choices=tuple(CASES))
    parser.add_argument("--all", action="store_true", help="run every registered case")
    parser.add_argument("--list", action="store_true", help="list registered cases")
    args = parser.parse_args()
    if args.list:
        print("\n".join(CASES))
        return 0
    if args.all:
        results = [capture(name) for name in CASES]
        return int(any(results))
    if args.case is None:
        parser.error("select one case, --all, or --list")
    return capture(args.case)


if __name__ == "__main__":
    sys.exit(main())
