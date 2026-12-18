"""Tests for baseline manifest portability and verification helpers."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

_TEST_SCRIPTS_DIR = Path(__file__).resolve().parent / "test_scripts"
if str(_TEST_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_TEST_SCRIPTS_DIR))

from capture_baselines import (  # noqa: E402
    BASELINE_ROOT,
    CASES,
    INPUT_ROOT,
    REFERENCE_DIRECTORY,
    portable_command,
)
from verify_baselines import assert_portable, resolve_within  # noqa: E402


@pytest.mark.parametrize(
    "bad_value",
    [
        "/home/alice/ShapeSpyer",
        "/Users/alice/ShapeSpyer",
        r"C:\Users\alice\ShapeSpyer",
        "D:/work/ShapeSpyer",
        {"nested": [r"C:\Temp\out.dat"]},
    ],
)
def test_assert_portable_rejects_local_paths(bad_value: object) -> None:
    """Reject Unix and Windows absolute developer paths in baseline manifests."""
    with pytest.raises(AssertionError):
        assert_portable(bad_value, "portability-check")


@pytest.mark.parametrize("case_name", sorted(CASES))
def test_baseline_reference_manifest_is_portable(case_name: str) -> None:
    """Verify every baseline reference manifest is valid, portable, and complete."""
    case = CASES[case_name]
    case_dir = BASELINE_ROOT / case_name
    ref_dir = case_dir / REFERENCE_DIRECTORY
    manifest_path = ref_dir / "manifest.json"
    assert manifest_path.is_file(), case_name

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["case"] == case_name
    assert manifest["analysis_kind"] == case.kind
    assert manifest["returncode"] == 0, case_name
    assert manifest["command"] == portable_command(case_name), case_name
    assert manifest["working_directory"] == "."
    assert manifest["reference_directory"] == REFERENCE_DIRECTORY
    assert_portable(manifest, case_name)

    for relative in manifest["input_files"]:
        resolved = resolve_within(case_dir, relative, INPUT_ROOT)
        assert resolved.is_file(), (case_name, relative)

    for filename in manifest["artifacts"]:
        assert (ref_dir / filename).is_file(), (case_name, filename)
