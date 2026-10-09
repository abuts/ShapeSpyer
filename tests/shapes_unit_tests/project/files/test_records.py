from pathlib import Path

import pytest
import yaml

from shapes.project.files.records import (
    read_manifest,
    read_ser_data,
    scan_against_manifest,
    write_manifest,
)


def _write_saved_dir(destination_dir, *names):
    """Write empty files, a record and their manifest into a directory, as a save does."""
    files = [destination_dir / name for name in names]
    for path in files:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("", encoding="utf-8")
    (destination_dir / "ser_data.yaml").write_text("", encoding="utf-8")
    write_manifest(destination_dir, files)


class TestWriteManifest:
    """Tests for write_manifest."""

    def test_no_files_lists_record_and_manifest(self, tmp_path):
        write_manifest(tmp_path, [])

        manifest = yaml.safe_load((tmp_path / "manifest.yaml").read_text(encoding="utf-8"))
        assert manifest == {"dirs": [], "files": ["manifest.yaml", "ser_data.yaml"]}

    def test_nested_files_list_every_directory_above_them(self, tmp_path):
        files = [tmp_path / "Ion" / "abc" / "x.itp", tmp_path / "top.itp"]

        write_manifest(tmp_path, files)

        manifest = yaml.safe_load((tmp_path / "manifest.yaml").read_text(encoding="utf-8"))
        assert manifest == {
            "dirs": ["Ion", "Ion/abc"],
            "files": ["Ion/abc/x.itp", "manifest.yaml", "ser_data.yaml", "top.itp"],
        }


class TestScanAgainstManifest:
    """Tests for scan_against_manifest."""

    def test_no_manifest_reports_nothing(self, tmp_path):
        (tmp_path / "stray.txt").write_text("", encoding="utf-8")

        assert scan_against_manifest(tmp_path) == ((), ())

    def test_matching_directory_reports_nothing(self, tmp_path):
        _write_saved_dir(tmp_path, "Ion/abc/x.itp", "top.itp")

        assert scan_against_manifest(tmp_path) == ((), ())

    def test_stray_files_reported(self, tmp_path):
        _write_saved_dir(tmp_path, "Ion/abc/x.itp")
        (tmp_path / "notes.txt").write_text("", encoding="utf-8")
        (tmp_path / "Ion" / "abc" / "x.itp.bak").write_text("", encoding="utf-8")

        unexpected_dirs, unexpected_files = scan_against_manifest(tmp_path)

        assert unexpected_dirs == ()
        assert set(unexpected_files) == {
            tmp_path / "notes.txt",
            tmp_path / "Ion" / "abc" / "x.itp.bak",
        }

    def test_stray_directory_reported_without_its_contents(self, tmp_path):
        _write_saved_dir(tmp_path, "Ion/abc/x.itp")
        stray_dir = tmp_path / "Ion" / "old"
        stray_dir.mkdir()
        (stray_dir / "y.itp").write_text("", encoding="utf-8")

        assert scan_against_manifest(tmp_path) == ((stray_dir,), ())


class TestReadManifest:
    """Tests for read_manifest."""

    def test_lists_files_relative_to_the_directory(self, tmp_path):
        _write_saved_dir(tmp_path, "Ion/abc/x.itp", "top.itp")

        assert read_manifest(tmp_path) == {
            Path("Ion/abc/x.itp"),
            Path("manifest.yaml"),
            Path("ser_data.yaml"),
            Path("top.itp"),
        }

    def test_no_manifest_gives_nothing(self, tmp_path):
        (tmp_path / "stray.txt").write_text("", encoding="utf-8")

        assert read_manifest(tmp_path) == frozenset()


class TestReadSerData:
    """Tests for read_ser_data."""

    def test_record_that_is_a_directory_raises(self, tmp_path):
        (tmp_path / "ser_data.yaml").mkdir()

        with pytest.raises(ValueError, match="was not found"):
            read_ser_data(tmp_path)
