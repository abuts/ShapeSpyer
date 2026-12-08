#!/usr/bin/env python3
# ruff: noqa: T201  # Standalone CLI reports each validated case.
"""Verify portable baseline manifests, artifacts, and scientific content."""

from __future__ import annotations

import argparse
import json
from itertools import pairwise
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pathlib import Path

from capture_baselines import (
    BASELINE_ROOT,
    CASES,
    INPUT_ROOT,
    REFERENCE_DIRECTORY,
    clear_previous_run,
    compare_outputs,
    portable_command,
    sha256,
)


def assert_portable(value: object, context: str) -> None:
    """Reject serialized paths that expose a developer's environment."""
    if isinstance(value, dict):
        for key, item in value.items():
            assert_portable(key, context)
            assert_portable(item, context)
    elif isinstance(value, list):
        for item in value:
            assert_portable(item, context)
    elif isinstance(value, str):
        assert "/home/" not in value, context
        assert "/Users/" not in value, context
        assert not (
            len(value) > 2
            and value[0].isalpha()
            and value[1] == ":"
            and value[2] in {"\\", "/"}
        ), context


def resolve_within(base: Path, relative: str, boundary: Path) -> Path:
    """Resolve a manifest path and ensure it remains within its boundary."""
    resolved = (base / relative).resolve()
    assert resolved.is_relative_to(boundary.resolve()), relative
    return resolved


_assert_portable = assert_portable
_resolve_within = resolve_within


def lipid_profile_content(path: Path) -> list[str]:
    """Return atom-name and numerical rows, excluding route-specific notes."""
    return [
        line
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.startswith("# Atom names:") or (line and not line.startswith("#"))
    ]


def verify_combined_case(name: str, directory: Path, manifest: dict) -> None:
    """Check the legacy one-pass density and sub-cluster outputs."""
    command = manifest["command"]
    assert command[command.index("--wname") + 1] == "TIP3"
    species = "DPPC" if "dppc" in name else "SDS"
    prefix = "input_z" if species == "DPPC" else "input_"
    assert command[command.index("--snames") + 1] == species
    assert list(directory.glob(f"{prefix}nden_ATOM_O_TIP3_avr.dat"))
    assert list(directory.glob(f"{prefix}nsld_ATOM_O_TIP3_avr.dat"))
    assert list(directory.glob(f"*xcls_int_{species}_evol.dat"))
    assert list(directory.glob(f"*xcls_ext_{species}_evol.dat"))
    assert list(directory.glob(f"*hcls_int_{species}_avr.dat"))
    assert list(directory.glob(f"*hcls_ext_{species}_avr.dat"))
    if species == "DPPC":
        assert command[command.index("-z") + 1] == "0.1"
        assert "-g" not in command
    else:
        assert command[command.index("-g") + 1] == "0,8,0.2"
        assert "-z" not in command


def verify_density_case(name: str, directory: Path, manifest: dict) -> None:
    """Check pure density/SLD output for its species and geometry."""
    assert list(directory.glob("*nsld*")), name
    water_files = list(directory.glob("*TIP3*"))
    assert bool(water_files) == name.endswith("with_water"), name
    species = "DPPC" if "dppc" in name else "POPC" if "popc" in name else "SDS"
    prefix = "input_z" if "bilayer" in name else "input_"
    profile = directory / f"{prefix}nden_ATOM_C_{species}_avr.dat"
    assert any(".0000000" not in line for line in profile.read_text().splitlines())
    if "bilayer" in name:
        assert "-z" in manifest["command"]
        assert "-g" not in manifest["command"]


def verify_subcluster_case(name: str, directory: Path, manifest: dict) -> None:
    """Check pure sub-cluster outputs for their species and geometry."""
    species = "DPPC" if "dppc" in name else "POPC" if "popc" in name else "SDS"
    assert list(directory.glob(f"*xcls_int_{species}_evol.dat")), name
    assert list(directory.glob(f"*xcls_ext_{species}_evol.dat")), name
    if "bilayer" in name:
        command = manifest["command"]
        assert command[command.index("-z") + 1] == "0.1"


def verify_lipid_case(
    name: str, directory: Path, manifest: dict, data_files: list[Path]
) -> None:
    """Check whole-tail or per-carbon lipid outputs."""
    is_mixed_system = "dppc_lps" in name
    if "per_carbon" not in name:
        # Whole-tail output includes four combined files plus four per species.
        expected_files = 12 if is_mixed_system else 8
        assert len(data_files) == expected_files
        species = "DPPC" if is_mixed_system else "POPC"
        output = directory / f"order_{species}_outer_tail1_order.dat"
        assert "# frames   mean_order_tail1" in output.read_text()
        if is_mixed_system:
            command = manifest["command"]
            assert command[command.index("--head-atoms") + 1] == "P,OA6"
            assert command[command.index("--tail-atoms") + 1] == (
                "C216,C316;C312,C512"
            )
        return

    if name.endswith("_no_top"):
        assert "-t" not in manifest["command"]
        assert "-p" not in manifest["command"]
        assert "--dist_h" not in manifest["command"]
        if not is_mixed_system:
            index = manifest["command"].index("--tail-atoms")
            assert manifest["command"][index + 1] == (
                "C22-C23:C218,C32-C33:C316"
            )
    elif name.endswith("_dist_h"):
        assert "-t" not in manifest["command"]
        assert "-p" not in manifest["command"]
        assert "--dist_h" in manifest["command"]
        dist_h_index = manifest["command"].index("--dist_h")
        assert manifest["command"][dist_h_index + 1] == ".12"
    elif name.endswith("_itp"):
        expected_itp = (
            "DPPC_LPS_bilayer.itp" if is_mixed_system else "POPC.itp"
        )
        assert (INPUT_ROOT / expected_itp).is_file()
        assert "-t" in manifest["command"]
        itp = manifest["command"][manifest["command"].index("-t") + 1]
        assert itp == f"../inputs/{expected_itp}"
    else:
        assert "-p" in manifest["command"]
        psf = manifest["command"][manifest["command"].index("-p") + 1]
        expected_psf = (
            "../inputs/DPPC_LPS_bilayer.psf"
            if is_mixed_system
            else "../inputs/POPC_single.psf"
        )
        assert psf == expected_psf
    if is_mixed_system:
        command = manifest["command"]
        assert command[command.index("--rnames") + 1] == "DPPC,ECLI"
        expected_tail_specs = {
            "lipid_tail_order_dppc_lps_bilayer_per_carbon_psf": (
                "C22:C216,C32:C316;C32:C312,C52:C512"
            ),
            "lipid_tail_order_dppc_lps_bilayer_per_carbon_itp": (
                "C22:C216,C32:C316;C32:C312,C52:C512"
            ),
            "lipid_tail_order_dppc_lps_bilayer_per_carbon_no_top": (
                "C21:C22-C23:C216,C31:C32-C33:C316;"
                "C31:C32-C33:C312,C51:C53-C54:C512"
            ),
            "lipid_tail_order_dppc_lps_bilayer_per_carbon_dist_h": (
                "C22-C23:C216,C32-C33:C316;"
                "C32-C33:C312,C52:C53-C54:C512"
            ),
        }
        assert command[command.index("--tail-atoms") + 1] == expected_tail_specs[name]
        expected_files = 8
        expected_frames = 5
    else:
        expected_files = 4
        expected_frames = 10
    for suffix in ("scc", "sch"):
        files = list(directory.glob(f"*_{suffix}_order.dat"))
        assert len(files) == expected_files, (name, suffix)
        for path in files:
            data = path.read_text()
            assert f"# frames_included {expected_frames}" in data, path
            if not is_mixed_system:
                assert "      1000" in data, path
    if not is_mixed_system and name.endswith(("_no_top", "_psf")):
        itp_directory = (
            BASELINE_ROOT / "lipid_tail_order_popc_bilayer_per_carbon_itp" / "ref"
        )
        for path in directory.glob("order_*_order.dat"):
            reference = itp_directory / path.name
            assert lipid_profile_content(path) == lipid_profile_content(reference), path
    if is_mixed_system and name.endswith("_itp"):
        psf_directory = (
            BASELINE_ROOT
            / "lipid_tail_order_dppc_lps_bilayer_per_carbon_psf"
            / "ref"
        )
        for path in directory.glob("order_*_order.dat"):
            reference = psf_directory / path.name
            assert lipid_profile_content(path) == lipid_profile_content(reference), path


def _verify_manifest_paths(name: str, case_directory: Path, manifest: dict) -> None:
    """Validate manifest portability and all recorded source/input digests."""
    assert manifest["command"] == portable_command(name)
    assert manifest["working_directory"] == "."
    assert manifest["reference_directory"] == REFERENCE_DIRECTORY
    staging = manifest["trajectory_staging"]
    assert staging == {
        "path": "input.dcd",
        "source": f"../inputs/{CASES[name].trajectory}",
        "method": "temporary hard link",
    }
    _assert_portable(manifest, name)
    for relative, digest in manifest["input_files"].items():
        path = _resolve_within(case_directory, relative, INPUT_ROOT)
        assert path.is_file(), (name, relative)
        assert not path.is_symlink(), (name, relative)
        assert sha256(path) == digest, (name, relative)
    for relative, digest in manifest.get("source_files", {}).items():
        path = (case_directory / relative).resolve()
        assert path.is_file(), (name, relative)
        assert len(digest) == 64, (name, relative)
        assert all(character in "0123456789abcdef" for character in digest), (
            name,
            relative,
        )


def _verify_artifacts(name: str, directory: Path, manifest: dict) -> None:
    """Validate all artifact sizes and checksums recorded by a manifest."""
    for filename, record in manifest["artifacts"].items():
        artifact = directory / filename
        assert artifact.is_file(), (name, filename)
        assert not artifact.is_symlink(), (name, filename)
        assert artifact.stat().st_size == record["size"], (name, filename)
        assert sha256(artifact) == record["sha256"], (name, filename)


def verify_case(name: str) -> None:
    """Verify one immutable reference and any current rerun beside it."""
    case = CASES[name]
    case_directory = BASELINE_ROOT / name
    directory = case_directory / REFERENCE_DIRECTORY
    manifest = json.loads((directory / "manifest.json").read_text())
    assert manifest["case"] == name
    assert manifest["analysis_kind"] == case.kind
    assert manifest["returncode"] == 0, name
    _verify_manifest_paths(name, case_directory, manifest)
    _verify_artifacts(name, directory, manifest)
    assert not (directory / "stderr.txt").read_text(), name

    if "-d" in case.arguments:
        assert case.arguments[case.arguments.index("-d") + 1] == "nden,nsld"
        index = manifest["command"].index("-d")
        assert manifest["command"][index + 1] == "nden,nsld"

    data_files = list(directory.glob("*.dat"))
    assert data_files, name
    if case.kind == "density":
        verify_density_case(name, directory, manifest)
    elif case.kind == "subclusters":
        verify_subcluster_case(name, directory, manifest)
    elif case.kind == "density_subclusters":
        verify_combined_case(name, directory, manifest)
    elif case.kind == "coarse_graining":
        assert (directory / "converted.dcd").stat().st_size > 1000
        pdb = (directory / "converted.pdb").read_text()
        assert ("WCG" in pdb) == name.endswith("with_water"), name
        if name.startswith("cgmap_popc_bilayer_"):
            assert " D2A POPC" in pdb, name
            assert (" WM4  WCG" in pdb) == name.endswith("with_water"), name
        if name.startswith("cgmap_density_"):
            command = manifest["command"]
            assert command[command.index("-z") + 1] == "0.1"
            assert "-g" not in command
            density_files = list(directory.glob("input_znden*avr.dat"))
            assert density_files, name
            assert list(directory.glob("input_znsld*avr.dat")), name
            z_grid = [
                float(line.split()[0])
                for line in density_files[0].read_text().splitlines()
            ]
            assert min(z_grid) < 0 < max(z_grid), name
            assert all(
                abs(right - left - 0.1) < 1e-6
                for left, right in pairwise(z_grid)
            ), name
            assert any(
                any(
                    float(line.split()[1]) > 0
                    for line in path.read_text().splitlines()
                    if line.strip() and not line.startswith("#")
                )
                for path in density_files
            ), name
        if name == "cgmap_density_dppc_bilayer_with_water":
            command = manifest["command"]
            assert command[command.index("--wname") + 1] == "[TIP3,WCG,WM4]"
            assert command[command.index("--wdmax") + 1] == "0.36"
            assert list(directory.glob("input_znden_ATOM_WM4*WCG*avr.dat")), name
            assert list(directory.glob("input_znsld_ATOM_WM4*WCG*avr.dat")), name
    elif case.kind == "cg_density":
        command = manifest["command"]
        assert "-c" in command
        assert "-j" in command
        assert "-o" not in command
        assert not list(directory.glob("converted.*")), name
        if name == "cg_density_sds_micelle_with_water":
            assert command[command.index("-w") + 1] == "TIP3"
            assert "-g" in command
            assert "-z" not in command
            assert list(directory.glob("input_nden_ATOM_WCG_TIP3_avr.dat")), name
            assert list(directory.glob("input_nsld_ATOM_WCG_TIP3_avr.dat")), name
        else:
            assert command[command.index("-w") + 1] == "WCG"
            assert "-z" in command
            assert "-g" not in command
            assert list(directory.glob("input_znden_ATOM_WM4_WCG_avr.dat")), name
            assert list(directory.glob("input_znsld_ATOM_WM4_WCG_avr.dat")), name
    elif case.kind == "lipid_tail_order":
        verify_lipid_case(name, directory, manifest, data_files)

    current_manifest_path = case_directory / "manifest.json"
    if current_manifest_path.exists():
        current_manifest = json.loads(current_manifest_path.read_text())
        _verify_manifest_paths(name, case_directory, current_manifest)
        _verify_artifacts(name, case_directory, current_manifest)
        assert current_manifest["returncode"] == 0, name
        assert not compare_outputs(name, update_failures=False), name


def clean_current_run(name: str) -> None:
    """Remove a case's current-run artifacts and stale failure records."""
    directory = BASELINE_ROOT / name
    clear_previous_run(directory)


def main() -> int:
    """Verify all registered cases and optionally clean passing reruns."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--clean",
        action="store_true",
        help=(
            "after every case passes, remove current-run artifacts and stale "
            "fails directories while preserving ref and inputs"
        ),
    )
    args = parser.parse_args()
    failures: list[str] = []
    for name in CASES:
        try:
            verify_case(name)
        except (AssertionError, IndexError, KeyError, OSError, TypeError, ValueError) as error:
            detail = str(error) or type(error).__name__
            failures.append(name)
            print(f"FAILED {name}: {detail}")
            continue
        print(f"OK {name}")

    if args.clean and failures:
        print("CLEANUP SKIPPED: one or more baseline cases failed verification")
    elif args.clean:
        for name in CASES:
            clean_current_run(name)
            print(f"CLEANED {name}")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
