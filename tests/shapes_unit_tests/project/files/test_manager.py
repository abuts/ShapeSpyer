from pathlib import Path

import pytest

from shapes.project.base import BaseAsset
from shapes.project.files import AppFileManager
from shapes.project.files.records import read_manifest, write_manifest


class TestAppFileManager:
    """Tests for AppFileManager class"""

    def test_singleton_pattern(self, fresh_file_manager: AppFileManager):
        """Test that AppFileManager implements singleton pattern"""
        fm2 = AppFileManager()

        assert fresh_file_manager is fm2

    def test_config_read_from_given_file(
        self, fresh_file_manager: AppFileManager, config_file: Path
    ):
        """Test that the manager keeps the config read from the file it was given"""
        assert fresh_file_manager.config.file == config_file.resolve()


class TestAppFileManagerPlaceAssetFile:
    """Tests for AppFileManager.place_asset_file"""

    def test_placed_file_replaces_the_old_one_in_place(self, fresh_file_manager: AppFileManager):
        """Test that placing again overwrites the file at the same path, registered once"""
        asset = BaseAsset(name="TestAsset")
        scratch = fresh_file_manager.locate_asset_dir(asset) / "assembly.tmp"
        scratch.mkdir()
        (scratch / "out.gro").write_text("first")
        first = fresh_file_manager.place_asset_file(asset, scratch / "out.gro", Path("TestAsset.gro"))
        (scratch / "out.gro").write_text("second")

        second = fresh_file_manager.place_asset_file(asset, scratch / "out.gro", Path("TestAsset.gro"))

        assert second == first
        assert second.read_text() == "second"
        assert asset.paths == (second,)
        assert not (scratch / "out.gro").exists()


class TestAppFileManagerDiscardAssetPaths:
    """Tests for AppFileManager.discard_asset_paths"""

    def test_stale_file_in_temp_is_dropped_and_deleted(self, fresh_file_manager: AppFileManager):
        """Test that a stale file no saved record names leaves the registry and the disk"""
        asset = BaseAsset(name="TestAsset")
        stale = fresh_file_manager.locate_asset_dir(asset) / "old.gro"
        stale.write_text("old output")
        asset.paths = [stale]

        fresh_file_manager.discard_asset_paths(asset, [stale])

        assert asset.paths == ()
        assert not stale.exists()

    def test_stale_file_a_manifest_lists_is_dropped_but_kept(
        self, fresh_file_manager: AppFileManager, tmp_path: Path
    ):
        """Test that a stale file a saved record still names stays on disk for it"""
        asset = BaseAsset(name="TestAsset")
        saved_dir = (tmp_path / "saved").resolve()
        fresh_file_manager.bind_assets([asset], saved_dir)
        stale = fresh_file_manager.locate_asset_dir(asset) / "old.gro"
        stale.write_text("old output")
        write_manifest(saved_dir, [stale])
        asset.paths = [stale]

        fresh_file_manager.discard_asset_paths(asset, [stale])

        assert asset.paths == ()
        assert stale.read_text() == "old output"

    def test_stale_file_outside_the_working_directory_is_dropped_but_kept(
        self, fresh_file_manager: AppFileManager, tmp_path: Path
    ):
        """Test that a file the asset only points at is never deleted, only dropped"""
        asset = BaseAsset(name="TestAsset")
        external = tmp_path / "user_data.gro"
        external.write_text("the user's own")
        asset.paths = [external]

        fresh_file_manager.discard_asset_paths(asset, [external])

        assert asset.paths == ()
        assert external.read_text() == "the user's own"

    def test_stale_file_another_asset_holds_is_dropped_but_kept(
        self, fresh_file_manager: AppFileManager
    ):
        """Test that a stale file another asset still holds stays on disk for it"""
        asset = BaseAsset(name="TestAsset")
        shared = fresh_file_manager.locate_asset_dir(asset) / "old.gro"
        shared.write_text("old output")
        asset.paths = [shared]
        BaseAsset(name="OtherAsset", paths=[shared])

        fresh_file_manager.discard_asset_paths(asset, [shared])

        assert asset.paths == ()
        assert shared.read_text() == "old output"


class TestAppFileManagerReplaceOutputs:
    """Tests for AppFileManager.replace_outputs"""

    def test_output_replaces_a_file_under_an_old_name(self, fresh_file_manager: AppFileManager):
        """Test that the output takes the asset's name and a .gro under an old name goes

        The log, of another suffix, stays.
        """
        asset = BaseAsset(name="TestAsset")
        working_dir = fresh_file_manager.locate_asset_dir(asset)
        old = working_dir / "OldName.gro"
        old.write_text("old output")
        asset.paths = [old]
        log = fresh_file_manager.make_log_file(asset, "assembly.log")
        scratch = working_dir / "assembly.tmp"
        scratch.mkdir()
        (scratch / "structure.gro").write_text("new output")

        fresh_file_manager.replace_outputs(asset, {".gro": scratch / "structure.gro"})

        assert set(asset.paths) == {working_dir / "TestAsset.gro", log}
        assert (working_dir / "TestAsset.gro").read_text() == "new output"
        assert not old.exists()

    def test_none_drops_the_files_of_that_suffix_alone(self, fresh_file_manager: AppFileManager):
        """Test that a suffix mapped to None drops the asset's files of that suffix alone

        A model assembled with nothing added drops its earlier .top this way.
        """
        asset = BaseAsset(name="TestAsset")
        working_dir = fresh_file_manager.locate_asset_dir(asset)
        gro, top = working_dir / "TestAsset.gro", working_dir / "TestAsset.top"
        gro.write_text("coordinates")
        top.write_text("[ system ]")
        asset.paths = [gro, top]

        fresh_file_manager.replace_outputs(asset, {".top": None})

        assert asset.paths == (gro,)
        assert not top.exists()


class TestAppFileManagerMakeLogFile:
    """Tests for AppFileManager.make_log_file"""

    def test_earlier_log_is_emptied_and_held_once(self, fresh_file_manager: AppFileManager):
        """Test that a second run's log starts empty at the same path, registered once"""
        asset = BaseAsset(name="TestAsset")
        first = fresh_file_manager.make_log_file(asset, "TestAsset-assembly.log")
        first.write_text("first run")

        second = fresh_file_manager.make_log_file(asset, "TestAsset-assembly.log")

        assert second == first
        assert second.read_text() == ""
        assert asset.paths == (second,)


class TestAppFileManagerPruneAgainstManifest:
    """Tests for AppFileManager.prune_against_manifest"""

    def test_dropped_files_and_the_directories_they_empty_are_deleted(
        self, fresh_file_manager: AppFileManager, tmp_path: Path
    ):
        """Test that files the latest save dropped go, with the directories they empty"""
        saved_dir = tmp_path / "saved"
        files = [saved_dir / name for name in ("keep.gro", "eq0/a.gro", "eq0/b.gro", "old/x/y.gro")]
        for path in files:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("")
        write_manifest(saved_dir, files)
        previous = read_manifest(saved_dir)
        write_manifest(saved_dir, [saved_dir / "keep.gro", saved_dir / "eq0" / "a.gro"])

        fresh_file_manager.prune_against_manifest(saved_dir, previous)

        left = sorted(path.relative_to(saved_dir).as_posix() for path in saved_dir.rglob("*"))
        assert left == ["eq0", "eq0/a.gro", "keep.gro", "manifest.yaml"]

    def test_without_a_manifest_nothing_is_deleted(
        self, fresh_file_manager: AppFileManager, tmp_path: Path
    ):
        """Test that a directory whose manifest is gone keeps every file"""
        saved_dir = tmp_path / "saved"
        saved_dir.mkdir()
        dropped = saved_dir / "a.gro"
        dropped.write_text("")
        write_manifest(saved_dir, [dropped])
        previous = read_manifest(saved_dir)
        (saved_dir / "manifest.yaml").unlink()

        fresh_file_manager.prune_against_manifest(saved_dir, previous)

        assert dropped.is_file()

    def test_dropped_file_an_asset_holds_is_kept_and_listed_again(
        self, fresh_file_manager: AppFileManager, tmp_path: Path
    ):
        """Test that a dropped file a live asset holds stays, listed for a later save"""
        saved_dir = (tmp_path / "saved").resolve()
        held = saved_dir / "Ion" / "NAT-1" / "NAT.itp"
        held.parent.mkdir(parents=True)
        held.write_text("")
        write_manifest(saved_dir, [held])
        previous = read_manifest(saved_dir)
        write_manifest(saved_dir, [])
        ion = BaseAsset(name="LiveIon", paths=[held])

        fresh_file_manager.prune_against_manifest(saved_dir, previous)

        assert held.is_file()
        assert ion.paths == (held,)
        assert Path("Ion/NAT-1/NAT.itp") in read_manifest(saved_dir)
