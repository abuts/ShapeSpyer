#!/usr/bin/env python3
# ruff: noqa: S404, S603, S607, T201  # Fixed local commands and CLI progress output.
"""Capture isolated pre-refactor trajectory-analysis reference outputs.

Run from the worktree with ``uv run python``. Each case creates a fresh
``baseline/<kind>/ref/<case>`` directory and never overwrites an existing one.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
BASELINE_ROOT = ROOT / "tests/analysis/baseline"


@dataclass(frozen=True)
class Case:
    kind: str
    trajectory: str
    reference: str
    script: str
    arguments: tuple[str, ...]
    extra_inputs: tuple[str, ...] = ()
    topology_link: tuple[str, str] | None = None


SDS_DCD = "bench/CG/inp/SDS80-NAT80-wTIP3_3frames.dcd"
SDS_GRO = "bench/CG/inp/SDS80-NAT80-wTIP3.gro"
DPPC_DCD = "bench/CG/inp/DPPC-wTIP3_3frames.dcd"
DPPC_PDB = "bench/CG/inp/DPPC-wTIP3.pdb"
DPPC_MAP = "bench/CG/inp/DPPC_martini_cgmap.json"
SDS_CG_DCD = "bench/CG/ref/SDS80-wM_3frames_cg4.dcd"
SDS_CG_GRO = "bench/CG/ref/SDS80-wM_3frames_cg4.gro"
SDS_MAP = "bench/CG/inp/SDS-charm36-martini_cgmap.json"
DPPC_CG_DCD = (
    "tests/analysis/baseline/coarse_graining/ref/"
    "cgmap_density_dppc_bilayer_with_water/converted.dcd"
)
DPPC_CG_PDB = (
    "tests/analysis/baseline/coarse_graining/ref/"
    "cgmap_density_dppc_bilayer_with_water/input_frm0_org.pdb"
)
POPC_ITP = "assets/components/lipids/POPC/POPC_DLF.itp"
POPC_MAP = "examples/API_TRJ_TOP_CG/out/mapping.json"
POPC_DCD = "bench/NAMD/ref/runs/POPC-NA-CL-TIP3_bilayer_min.dcd"
POPC_PDB = "bench/NAMD/inp/POPC-NA-CL-TIP3_bilayer.pdb"

CASES = {
    "density_sds_micelle_no_water": Case("density", SDS_DCD, SDS_GRO,
        "ana_trajectory.py", ("--rnames", "SDS", "-d", "nden,nsld",
                              "-g", "0,8,0.2")),
    "density_sds_micelle_with_water": Case("density", SDS_DCD, SDS_GRO,
        "ana_trajectory.py", ("--rnames", "SDS", "--wname", "TIP3",
                              "-d", "nden,nsld", "-g", "0,8,0.2")),
    "density_dppc_bilayer_no_water": Case("density", DPPC_DCD, DPPC_PDB,
        "ana_trajectory.py", ("--rnames", "DPPC", "-d", "nden,nsld",
                              "-z", "0.1")),
    "density_dppc_bilayer_with_water": Case("density", DPPC_DCD, DPPC_PDB,
        "ana_trajectory.py", ("--rnames", "DPPC", "--wname", "TIP3",
                              "-d", "nden,nsld", "-z", "0.1")),
    "density_popc_bilayer_no_water": Case("density", POPC_DCD, POPC_PDB,
        "ana_trajectory.py", ("--rnames", "POPC", "-d", "nden,nsld",
                              "-z", "0.1")),
    "density_popc_bilayer_with_water": Case(
        "density", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "--wname", "TIP3", "-d", "nden,nsld",
         "-z", "0.1")),
    "subclusters_sds_micelle_no_water": Case("subclusters", SDS_DCD, SDS_GRO,
        "ana_trajectory.py", ("--rnames", "SDS", "--snames", "SDS",
                              "--dmax", "1.5,0.8")),
    "subclusters_sds_micelle_with_water": Case("subclusters", SDS_DCD, SDS_GRO,
        "ana_trajectory.py", ("--rnames", "SDS", "--wname", "TIP3",
                              "--snames", "SDS", "--dmax", "1.5,0.8")),
    "subclusters_dppc_bilayer_no_water": Case(
        "subclusters", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--snames", "DPPC", "--dmax", "1.5,0.8",
         "-z", "0.1")),
    "subclusters_dppc_bilayer_with_water": Case(
        "subclusters", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--wname", "TIP3", "--snames", "DPPC",
         "--dmax", "1.5,0.8", "-z", "0.1")),
    "subclusters_popc_bilayer_no_water": Case(
        "subclusters", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "--snames", "POPC", "--dmax", "1.5,0.8",
         "-z", "0.1")),
    "subclusters_popc_bilayer_with_water": Case(
        "subclusters", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "--wname", "TIP3", "--snames", "POPC",
         "--dmax", "1.5,0.8", "-z", "0.1")),
    "density_subclusters_sds_micelle_with_water": Case(
        "density_subclusters", SDS_DCD, SDS_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "--wname", "TIP3", "--snames", "SDS",
         "--dmax", "1.5,0.8", "-d", "nden,nsld", "-g", "0,8,0.2")),
    "density_subclusters_dppc_bilayer_with_water": Case(
        "density_subclusters", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "--wname", "TIP3", "--snames", "DPPC",
         "--dmax", "1.5,0.8", "-d", "nden,nsld", "-z", "0.1")),
    "cgmap_dppc_bilayer_no_water": Case("coarse_graining", DPPC_DCD, DPPC_PDB,
        "ana_trajectory.py", ("--rnames", "DPPC", "-c", "-j",
                              str(ROOT / DPPC_MAP), "--snames", "DPPC",
                              "--dmax", "1.5,0.8", "-o", "converted.dcd"),
        (DPPC_MAP,)),
    "cgmap_dppc_bilayer_with_water": Case("coarse_graining", DPPC_DCD, DPPC_PDB,
        "ana_trajectory.py", ("--rnames", "DPPC", "-c", "-j",
                              str(ROOT / DPPC_MAP), "--wname", "TIP3,TIP3,WCG",
                              "--wnmap", "4", "--wnmax", "4", "--wdmax",
                              "0.47", "--snames", "DPPC", "--dmax",
                              "1.5,0.8", "-o", "converted.dcd"), (DPPC_MAP,)),
    "cgmap_popc_bilayer_no_water": Case(
        "coarse_graining", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "-c", "-j", str(ROOT / POPC_MAP),
         "--snames", "POPC", "--dmax", "1.5,0.8", "-z", "0.1",
         "-o", "converted.dcd"), (POPC_MAP,)),
    "cgmap_popc_bilayer_with_water": Case(
        "coarse_graining", POPC_DCD, POPC_PDB, "ana_trajectory.py",
        ("--rnames", "POPC", "-c", "-j", str(ROOT / POPC_MAP),
         "--wname", "[TIP3,WCG,WM4]", "--wdmax", "0.36",
         "--snames", "POPC", "--dmax", "1.5,0.8", "-z", "0.1",
         "-o", "converted.dcd"), (POPC_MAP,)),
    "cgmap_density_dppc_bilayer_no_water": Case(
        "coarse_graining", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-c", "-j", str(ROOT / DPPC_MAP),
         "-d", "nden,nsld", "-z", "0.1", "-o", "converted.dcd"),
        (DPPC_MAP,)),
    "cgmap_density_dppc_bilayer_with_water": Case(
        "coarse_graining", DPPC_DCD, DPPC_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-c", "-j", str(ROOT / DPPC_MAP),
         "--wname", "[TIP3,WCG,WM4]", "--wdmax", "0.36",
         "-d", "nden,nsld", "-z", "0.1", "-o", "converted.dcd"),
        (DPPC_MAP,)),
    "cg_density_sds_micelle_with_water": Case(
        "cg_density", SDS_CG_DCD, SDS_CG_GRO, "ana_trajectory.py",
        ("--rnames", "SDS", "-w", "TIP3", "-c", "-j",
         str(ROOT / SDS_MAP), "-d", "nden,nsld", "-g", "0,8,0.2"),
        (SDS_MAP,)),
    "cg_density_dppc_bilayer_with_water": Case(
        "cg_density", DPPC_CG_DCD, DPPC_CG_PDB, "ana_trajectory.py",
        ("--rnames", "DPPC", "-w", "WCG", "-c", "-j",
         str(ROOT / DPPC_MAP), "-d", "nden,nsld", "-z", "0.1"),
        (DPPC_MAP,)),
    "lipid_tail_order_popc_bilayer_whole_tail": Case("lipid_tail_order", POPC_DCD, POPC_PDB,
        "ana_lipid_tails.py", ("--rnames", "POPC", "--head-atoms", "P",
                               "--tail-atoms", "C218,C316", "--bilayer",
                               "-o", "order")),
    "lipid_tail_order_popc_bilayer_per_carbon": Case("lipid_tail_order", POPC_DCD, POPC_PDB,
        "ana_lipid_tails.py", ("--rnames", "POPC", "--tail-atoms",
                               "C22:C218,C32:C316", "-t", "POPC.itp",
                               "--bilayer", "-o", "order"),
        (POPC_ITP,), ("POPC.itp", POPC_ITP)),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def capture(name: str) -> int:
    case = CASES[name]
    output_dir = BASELINE_ROOT / case.kind / "ref" / name
    if output_dir.exists():
        message = f"Refusing to overwrite existing {output_dir}"
        raise FileExistsError(message)
    inputs = (case.trajectory, case.reference, *case.extra_inputs)
    for relative in inputs:
        if not (ROOT / relative).is_file():
            raise FileNotFoundError(ROOT / relative)

    output_dir.mkdir(parents=True)
    (output_dir / "input.dcd").symlink_to(
        os.path.relpath(ROOT / case.trajectory, output_dir)
    )
    if case.topology_link is not None:
        link_name, source = case.topology_link
        (output_dir / link_name).symlink_to(
            os.path.relpath(ROOT / source, output_dir)
        )
    command = [sys.executable, str(ROOT / "scripts" / case.script),
               "-i", "input.dcd", "-r", str(ROOT / case.reference),
               *case.arguments]
    print(f"Capturing {name} in {output_dir}", flush=True)
    result = subprocess.run(command, cwd=output_dir, text=True,
                            capture_output=True, check=False)
    (output_dir / "stdout.txt").write_text(result.stdout)
    (output_dir / "stderr.txt").write_text(result.stderr)

    git_head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                              text=True, capture_output=True,
                              check=True).stdout.strip()
    artifacts = {
        path.name: {"size": path.stat().st_size, "sha256": sha256(path)}
        for path in sorted(output_dir.iterdir())
        if path.is_file() and not path.is_symlink()
    }
    manifest = {
        "case": name, "analysis_kind": case.kind, "git_head": git_head,
        "command": command,
        "input_files": {relative: sha256(ROOT / relative) for relative in inputs},
        "source_files": {
            relative: sha256(ROOT / relative)
            for relative in (
                f"scripts/{case.script}",
                "shapes/stage/protomolecularsystem.py",
            )
        },
        "returncode": result.returncode, "artifacts": artifacts,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    print(f"{name}: exit {result.returncode}, {len(artifacts)} artifacts")
    return result.returncode


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="?", choices=tuple(CASES))
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if args.list:
        print("\n".join(CASES))
        return 0
    if args.case is None:
        parser.error("select one case or use --list")
    return capture(args.case)


if __name__ == "__main__":
    sys.exit(main())
