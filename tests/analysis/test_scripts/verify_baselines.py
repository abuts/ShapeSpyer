#!/usr/bin/env python3
# ruff: noqa: T201  # Standalone CLI reports each validated case.
"""Check integrity and basic scientific content of captured reference outputs."""

from __future__ import annotations

import json
from itertools import pairwise

from capture_baselines import BASELINE_ROOT, CASES, ROOT, sha256


def verify_combined_case(name, directory, manifest) -> None:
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


def verify_density_case(name, directory, manifest) -> None:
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


def verify_subcluster_case(name, directory, manifest) -> None:
    """Check pure sub-cluster outputs for their species and geometry."""
    species = "DPPC" if "dppc" in name else "POPC" if "popc" in name else "SDS"
    assert list(directory.glob(f"*xcls_int_{species}_evol.dat")), name
    assert list(directory.glob(f"*xcls_ext_{species}_evol.dat")), name
    if "bilayer" in name:
        command = manifest["command"]
        assert command[command.index("-z") + 1] == "0.1"


def verify_case(name: str) -> None:
    case = CASES[name]
    directory = BASELINE_ROOT / case.kind / "ref" / name
    manifest = json.loads((directory / "manifest.json").read_text())
    assert manifest["case"] == name
    assert manifest["analysis_kind"] == case.kind
    assert manifest["returncode"] == 0, name
    if "-d" in case.arguments:
        assert case.arguments[case.arguments.index("-d") + 1] == "nden,nsld"
        assert manifest["command"][manifest["command"].index("-d") + 1] == "nden,nsld"
    assert (directory / "input.dcd").resolve() == ROOT / case.trajectory
    for relative, digest in manifest["input_files"].items():
        assert sha256(ROOT / relative) == digest, (name, relative)
    for relative, digest in manifest.get("source_files", {}).items():
        assert (ROOT / relative).is_file(), (name, relative)
        assert len(digest) == 64, (name, relative)
        assert all(character in "0123456789abcdef" for character in digest), \
            (name, relative)
    for filename, record in manifest["artifacts"].items():
        artifact = directory / filename
        assert artifact.stat().st_size == record["size"], (name, filename)
        assert sha256(artifact) == record["sha256"], (name, filename)
    assert not (directory / "stderr.txt").read_text(), name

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
            assert manifest["command"][manifest["command"].index("-z") + 1] == "0.1"
            assert "-g" not in manifest["command"]
            density_files = list(directory.glob("input_znden*avr.dat"))
            assert density_files, name
            assert list(directory.glob("input_znsld*avr.dat")), name
            z_grid = [float(line.split()[0]) for line in density_files[0].read_text().splitlines()]
            assert min(z_grid) < 0 < max(z_grid), name
            assert all(abs(right - left - 0.1) < 1e-6 for left, right in
                       pairwise(z_grid)), name
            assert any(
                any(float(line.split()[1]) > 0 for line in path.read_text().splitlines()
                    if line.strip() and not line.startswith("#"))
                for path in density_files
            ), name
        if name == "cgmap_density_dppc_bilayer_with_water":
            assert manifest["command"][manifest["command"].index("--wname") + 1] == \
                "[TIP3,WCG,WM4]"
            assert manifest["command"][manifest["command"].index("--wdmax") + 1] == \
                "0.36"
            assert list(directory.glob("input_znden_ATOM_WM4*WCG*avr.dat")), name
            assert list(directory.glob("input_znsld_ATOM_WM4*WCG*avr.dat")), name
    elif case.kind == "cg_density":
        assert "-c" in manifest["command"]
        assert "-j" in manifest["command"]
        assert "-o" not in manifest["command"]
        assert not list(directory.glob("converted.*")), name
        if name == "cg_density_sds_micelle_with_water":
            assert manifest["command"][manifest["command"].index("-w") + 1] == "TIP3"
            assert "-g" in manifest["command"]
            assert "-z" not in manifest["command"]
            assert list(directory.glob("input_nden_ATOM_WCG_TIP3_avr.dat")), name
            assert list(directory.glob("input_nsld_ATOM_WCG_TIP3_avr.dat")), name
        else:
            assert manifest["command"][manifest["command"].index("-w") + 1] == "WCG"
            assert "-z" in manifest["command"]
            assert "-g" not in manifest["command"]
            assert list(directory.glob("input_znden_ATOM_WM4_WCG_avr.dat")), name
            assert list(directory.glob("input_znsld_ATOM_WM4_WCG_avr.dat")), name
    elif name == "lipid_tail_order_popc_bilayer_per_carbon":
        assert (directory / "POPC.itp").resolve().is_file()
        for suffix in ("scc", "sch"):
            files = list(directory.glob(f"*_{suffix}_order.dat"))
            assert len(files) == 4, (name, suffix)
            for path in files:
                data = path.read_text()
                assert "# frames_included 10" in data, path
                assert "      1000" in data, path
    elif name == "lipid_tail_order_popc_bilayer_whole_tail":
        assert len(data_files) == 8
        assert "# frames   mean_order_tail1" in (
            directory / "order_POPC_outer_tail1_order.dat"
        ).read_text()


def main() -> None:
    for name in CASES:
        verify_case(name)
        print(f"OK {name}")


if __name__ == "__main__":
    main()
