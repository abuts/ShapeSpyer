import shutil
import threading
import time
from pathlib import Path
from typing import Any

import pytest
import yaml

from shapes.project.files.library import Library
from shapes.project.base import BaseAsset
from shapes.project.species import Component, Ion
from shapes.project.files import AppFileManager
from shapes.project.files.staging import Job


class TestBaseAsset:
    def test_serialization_roundtrip(self):
        obj = BaseAsset(name="TestBaseAsset")
        ser = obj.to_dict()
        restored = BaseAsset.from_dict(ser)

        # BaseAsset._attr_param_map: name (scalar), paths (empty collection).
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)

    def test_str_lists_attributes_under_class_and_name(self):
        """str() gives "ClassName(name)" and then one "- parameter: value" line per attribute.

        The attributes come from _attr_param_map in its order and are written under
        their parameter names, the same ones repr() and to_dict() use. No paths are
        set, so the output doesn't depend on the platform's path repr.
        """
        asset = BaseAsset(name="TestBaseAsset")

        assert str(asset) == (
            "BaseAsset(TestBaseAsset) with\n"
            "- paths: ()\n"
            "- name: TestBaseAsset"
        )


class TestBaseAssetPaths:
    """The files an asset holds, registered where they lie.

    Ion is used throughout: it adds nothing to BaseAsset beyond its class name, so
    only name and paths are in play.
    """

    def test_assigning_replaces_the_files_held(self, tmp_path: Path):
        """Assignment replaces what the asset holds rather than adding to it.

        A path held before and named again stays, a path held before and not
        named is dropped, and a path not held before is taken in.
        """
        ion = Ion(name="TestIon")
        kept = tmp_path / "kept.itp"
        dropped = tmp_path / "dropped.itp"
        added = tmp_path / "added.itp"
        for path in (kept, dropped, added):
            path.write_text("placeholder")
        ion.paths = [dropped, kept]

        ion.paths = [kept, added]

        assert set(ion.paths) == {kept, added}

    def test_failed_assignment_leaves_the_files_held_unchanged(self, tmp_path: Path):
        """An assignment naming a missing file is refused as a whole.

        Every path is checked before any is taken in, so the valid path named
        alongside the missing one is not added, and nothing held is dropped.
        """
        ion = Ion(name="TestIon")
        held = tmp_path / "held.itp"
        offered = tmp_path / "offered.itp"
        for path in (held, offered):
            path.write_text("placeholder")
        ion.paths = [held]

        with pytest.raises(ValueError, match="doesn't exist"):
            ion.paths = [offered, tmp_path / "missing.itp"]

        assert set(ion.paths) == {held}

    def test_assigning_a_directory_is_refused(self, tmp_path: Path):
        """Only files can be held: a directory is refused and changes nothing.

        The directory exists, so it gets past the existence check and has to be
        stopped by the file check that follows it.
        """
        ion = Ion(name="TestIon")
        held = tmp_path / "held.itp"
        held.write_text("placeholder")
        ion.paths = [held]
        directory = tmp_path / "a_directory"
        directory.mkdir()

        with pytest.raises(ValueError, match="is not a file"):
            ion.paths = [directory]

        assert set(ion.paths) == {held}

    def test_assigning_nothing_clears_the_files_held(self, tmp_path: Path):
        """An empty assignment drops every path held, leaving the files on disk.

        The asset only ever registered the files where they lie, so letting go of
        them must not touch them: another asset may hold the same ones.
        """
        ion = Ion(name="TestIon")
        first = tmp_path / "first.itp"
        second = tmp_path / "second.itp"
        for path in (first, second):
            path.write_text("placeholder")
        ion.paths = [first, second]

        ion.paths = []

        assert ion.paths == ()
        assert first.is_file()
        assert second.is_file()

    def test_one_file_named_twice_is_held_once(self, tmp_path: Path):
        """A file named more than once, however it is spelled, is held once.

        Paths are resolved before they are compared, so an exact repeat and a
        spelling that detours through another directory both land on one entry.
        """
        ion = Ion(name="TestIon")
        itp = tmp_path / "TestIon.itp"
        itp.write_text("placeholder")
        (tmp_path / "sub").mkdir()
        roundabout = tmp_path / "sub" / ".." / "TestIon.itp"

        ion.paths = [itp, itp, roundabout]

        assert ion.paths == (itp,)

    def test_paths_given_as_strings_read_back_as_paths(self, tmp_path: Path):
        """A path may arrive as a string, as the setter's signature allows.

        A path picked in a file dialog or read out of a record is a string, so
        the setter converts it on the way in and the getter hands back a Path.
        """
        ion = Ion(name="TestIon")
        itp = tmp_path / "TestIon.itp"
        itp.write_text("placeholder")

        ion.paths = [str(itp)]

        assert ion.paths == (itp,)
        assert isinstance(ion.paths[0], Path)

    @pytest.mark.parametrize("single", [str, Path])
    def test_a_single_path_is_refused(self, tmp_path: Path, single: type):
        """A lone path is refused rather than taken apart character by character.

        A string is itself an iterable of strings, so without the guard each of its
        characters would be resolved as a path of its own and the assignment would
        fail on a file nobody named. The file here exists, so the refusal can only
        come from the shape of the value, and what is held stays as it was.
        """
        ion = Ion(name="TestIon")
        itp = tmp_path / "TestIon.itp"
        itp.write_text("placeholder")
        ion.paths = [itp]

        with pytest.raises(TypeError, match="not a single one"):
            ion.paths = single(itp)

        assert set(ion.paths) == {itp}

    def test_paths_given_to_the_constructor_are_held(self, tmp_path: Path):
        """Files handed to the constructor are held from the start.

        The constructor hands them to the paths setter, so they are registered
        where they lie just as an assignment would, with nothing copied in.
        """
        itp = tmp_path / "TestIon.itp"
        itp.write_text("placeholder")

        ion = Ion(name="TestIon", paths=[itp])

        assert ion.paths == (itp,)
        assert not any(AppFileManager().locate_asset_dir(ion).iterdir())

    def test_assets_sharing_a_file_hold_it_independently(self, tmp_path: Path):
        """Any number of assets may hold one file, each keeping its own list.

        The manager tracks paths per asset, so one asset letting go of a shared
        file, or taking in another, leaves the other asset's paths as they were.
        """
        shared = tmp_path / "shared.itp"
        other = tmp_path / "other.itp"
        for path in (shared, other):
            path.write_text("placeholder")
        first = Ion(name="FirstIon", paths=[shared])
        second = Ion(name="SecondIon", paths=[shared])

        first.paths = [other]

        assert second.paths == (shared,)
        assert first.paths == (other,)

    def test_file_deleted_on_disk_is_still_reported(self, tmp_path: Path):
        """A file removed behind the manager's back keeps its path on the asset.

        Paths are handed back as they were registered, not checked against the
        filesystem, so the stale path is reported until the asset is given new
        files, which it still accepts.
        """
        ion = Ion(name="TestIon")
        deleted = tmp_path / "deleted.itp"
        replacement = tmp_path / "replacement.itp"
        for path in (deleted, replacement):
            path.write_text("placeholder")
        ion.paths = [deleted]
        deleted.unlink()

        assert ion.paths == (deleted,)

        ion.paths = [replacement]

        assert ion.paths == (replacement,)

    def test_removing_an_unregistered_file_leaves_the_rest_of_the_call_intact(
        self, tmp_path: Path
    ):
        """A path the asset never held is skipped, not fatal.

        The registered path named alongside it is still removed, and the one not
        named is still held.
        """
        ion = Ion(name="TestIon")
        held = tmp_path / "held.itp"
        dropped = tmp_path / "dropped.itp"
        never_held = tmp_path / "never_held.itp"
        for path in (held, dropped, never_held):
            path.write_text("placeholder")
        ion.paths = [held, dropped]

        ion.remove_files([never_held, dropped])

        assert set(ion.paths) == {held}

    @pytest.mark.parametrize("single", [str, Path])
    def test_removing_a_single_path_is_refused(self, tmp_path: Path, single: type):
        """A lone path is refused rather than taken apart character by character.

        Without the guard a string would be split into one-character paths, none of
        them held, so the call would only log warnings and silently remove nothing.
        The path named is held, so the refusal can only come from the shape of the
        value, and the file stays held.
        """
        ion = Ion(name="TestIon")
        held = tmp_path / "held.itp"
        held.write_text("placeholder")
        ion.paths = [held]

        with pytest.raises(TypeError, match="not a single one"):
            ion.remove_files(single(held))

        assert set(ion.paths) == {held}


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetAddNewFiles:
    """Tests for BaseAsset.add_new_files.

    Ion is used throughout: it adds nothing to BaseAsset beyond its class name, so
    only name and paths are in play. The AppFileManager singleton is torn down and
    rebuilt around every test so each starts with an empty working area.
    """

    def test_adding_keeps_the_files_already_held(self, tmp_path: Path):
        """New files are held alongside the existing ones rather than replacing them.

        This is the difference from assigning paths: nothing held before the call
        is dropped.
        """
        held = tmp_path / "held.itp"
        added = tmp_path / "added.gro"
        for path in (held, added):
            path.write_text("placeholder")
        ion = Ion(name="TestIon")
        ion.paths = [held]

        ion.add_new_files([added])

        assert set(ion.paths) == {held, added}

    def test_added_file_is_held_where_it_lies(self, tmp_path: Path):
        """Adding registers the file at its own location and copies nothing.

        Forking into the asset directory is left to fork_files_to_asset_dir, so the
        asset holds the original path and its working directory stays empty.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")

        ion.add_new_files([source])

        assert ion.paths == (source,)
        assert not any(AppFileManager().locate_asset_dir(ion).iterdir())

    def test_missing_file_refuses_the_whole_call(self, tmp_path: Path):
        """A missing file offered next to a valid one stops the call before anything is added.

        Every path is checked before any is registered, so the valid file is not
        taken in and the files held before the call are unchanged.
        """
        held = tmp_path / "held.itp"
        offered = tmp_path / "offered.gro"
        missing = tmp_path / "missing.gro"
        for path in (held, offered):
            path.write_text("placeholder")
        ion = Ion(name="TestIon")
        ion.paths = [held]

        with pytest.raises(ValueError, match="doesn't exist"):
            ion.add_new_files([offered, missing])

        assert set(ion.paths) == {held}

    def test_directory_is_refused(self, tmp_path: Path):
        """A directory offered as a file raises and leaves the files held unchanged.

        Only files can be held, so an existing path that is a directory is
        rejected just as a missing one is.
        """
        held = tmp_path / "held.itp"
        held.write_text("placeholder")
        directory = tmp_path / "topologies"
        directory.mkdir()
        ion = Ion(name="TestIon")
        ion.paths = [held]

        with pytest.raises(ValueError, match="is not a file"):
            ion.add_new_files([directory])

        assert set(ion.paths) == {held}

    def test_file_already_held_is_not_duplicated(self, tmp_path: Path):
        """Adding a file the asset already holds keeps a single entry for it.

        The repeat is only logged, so the call succeeds and the asset still holds
        the file once.
        """
        held = tmp_path / "held.itp"
        held.write_text("placeholder")
        ion = Ion(name="TestIon")
        ion.paths = [held]

        ion.add_new_files([held])

        assert ion.paths == (held,)

    def test_one_file_named_twice_is_held_once(self, tmp_path: Path):
        """A file named twice in one call ends up with a single entry.

        The duplicate check runs against the registry as it fills, so the second
        mention finds the first one already registered.
        """
        offered = tmp_path / "offered.itp"
        offered.write_text("placeholder")
        ion = Ion(name="TestIon")

        ion.add_new_files([offered, offered])

        assert ion.paths == (offered,)

    def test_file_given_as_string_reads_back_as_path(self, tmp_path: Path):
        """A file may be offered as a string, as the signature allows.

        A path picked in a file dialog is a string, so add_new_files converts it on
        the way in and the getter hands back a Path.
        """
        offered = tmp_path / "offered.itp"
        offered.write_text("placeholder")
        ion = Ion(name="TestIon")

        ion.add_new_files([str(offered)])

        assert ion.paths == (offered,)
        assert isinstance(ion.paths[0], Path)

    @pytest.mark.parametrize("single", [str, Path])
    def test_a_single_path_is_refused(self, tmp_path: Path, single: type):
        """A lone path is refused rather than taken apart character by character.

        A string is itself an iterable of strings, so without the guard each of its
        characters would be resolved as a path of its own. The offered file exists,
        so the refusal can only come from the shape of the value, and nothing is
        added to what is held.
        """
        held = tmp_path / "held.itp"
        offered = tmp_path / "offered.gro"
        for path in (held, offered):
            path.write_text("placeholder")
        ion = Ion(name="TestIon")
        ion.paths = [held]

        with pytest.raises(TypeError, match="not a single one"):
            ion.add_new_files(single(offered))

        assert set(ion.paths) == {held}

    def test_adding_nothing_leaves_the_files_held_unchanged(self, tmp_path: Path):
        """An empty collection is accepted and adds nothing.

        Unlike assigning an empty collection to paths, which clears what is held,
        adding nothing is a no-op.
        """
        held = tmp_path / "held.itp"
        held.write_text("placeholder")
        ion = Ion(name="TestIon")
        ion.paths = [held]

        ion.add_new_files([])

        assert ion.paths == (held,)


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetSaveLoad:
    """Integration tests for BaseAsset.save and BaseAsset.load.

    Ion is used as the concrete subclass because it adds no fields beyond name
    and paths, keeping the roundtrip logic simple. Component is used where nesting
    matters: its counter_ion is the one asset-valued attribute in the package, so it
    is how an asset saved along with its parent can be observed. The AppFileManager
    singleton is torn down and rebuilt around every test so each test starts with an
    empty asset library.
    """

    def _ion_with_file(
        self, tmp_path: Path, name: str = "TestIon", *, in_asset_dir: bool = False
    ) -> Ion:
        """Create an Ion that has a real .itp file staged in the manager.

        The file is placed outside the working area by default, or inside the
        asset's own directory when *in_asset_dir* is set. The manager is reached
        through its singleton constructor, which returns the instance the autouse
        fixture built for this test.
        """
        ion = Ion(name=name)
        source_dir = AppFileManager().locate_asset_dir(ion) if in_asset_dir else tmp_path
        itp = source_dir / f"{name}.itp"
        itp.write_text("placeholder")
        ion.paths = [itp]
        return ion

    def _component_with_counter_ion(self, tmp_path: Path) -> tuple[Component, Ion]:
        """Create a Component holding one file, whose counter ion holds its own.

        The ion is handed back alongside the component: it is the object the
        component holds, and reaching it through the attribute would leave tests
        narrowing an optional on every access.
        """
        ion = self._ion_with_file(tmp_path, "CounterIon")
        itp = tmp_path / "TestComponent.itp"
        itp.write_text("component topology")
        component = Component(name="TestComponent", counter_ion=ion)
        component.paths = [itp]
        return component, ion

    # --- load ---

    def test_load_raises_for_missing_asset(self):
        with pytest.raises(LookupError):
            Ion.load("NonExistentIon")

    def test_load_alongside_saved_asset(self, tmp_path: Path):
        """An asset loads while the object it was saved from is still alive.

        Any number of objects may point at the same files, so the loaded asset takes
        the library paths recorded for it, the saved one keeps the files it came in
        with, and both stay usable.
        """
        ion = self._ion_with_file(tmp_path)
        ion.save()

        loaded = Ion.load(ion.name)

        lib_dir = tmp_path / "app" / "LocalAssets" / "Ion" / "TestIon"
        assert loaded is not ion
        assert set(loaded.paths) == {lib_dir / "TestIon.itp"}
        assert set(ion.paths) == {tmp_path / "TestIon.itp"}

    def test_load_builds_asset_from_record_without_serialized_state(
        self, tmp_path: Path, offline_library: Library
    ):
        """A record holding only a name and paths loads through the initializer.

        Records written by hand, and those cached from the remote index, carry no
        ser_data to rebuild from, so load hands the recorded fields straight to the
        class. The files are held where the record names them, not copied.
        """
        itp = tmp_path / "TestIon.itp"
        itp.write_text("ion topology")
        offline_library.local_index["Ion"] = [{"name": "TestIon", "paths": [str(itp)]}]

        loaded = Ion.load("TestIon")

        assert loaded.name == "TestIon"
        assert loaded.paths == (itp,)

    # --- save ---

    @pytest.mark.parametrize("in_asset_dir", [False, True])
    def test_save_restores_paths(self, tmp_path: Path, *, in_asset_dir: bool):
        """Saving to the library leaves the asset on the files it came in with.

        The fork retargets the asset onto the library copies so that to_dict()
        serializes those, and save() puts the original paths back afterwards. It
        holds wherever the files started: a library save always forks, so there is
        never a moved file that the restore could fail to find.
        """
        ion = self._ion_with_file(tmp_path, in_asset_dir=in_asset_dir)
        paths_before_save = set(ion.paths)

        ion.save()

        assert set(ion.paths) == paths_before_save

    @pytest.mark.parametrize("in_asset_dir", [False, True])
    def test_save_forks_files_leaving_sources_in_place(self, tmp_path: Path, *, in_asset_dir: bool):
        """The library gets its own copy; the file the asset came in with is untouched.

        Other objects may hold the same source path, so a library save copies
        rather than moves, wherever the file started.
        """
        ion = self._ion_with_file(tmp_path, in_asset_dir=in_asset_dir)
        source = next(iter(ion.paths))

        ion.save()

        lib_file = Library().entry_dir("Ion", ion.name) / f"{ion.name}.itp"
        assert lib_file.is_file()
        assert lib_file != source
        assert source.read_text() == "placeholder"
        assert lib_file.read_text() == "placeholder"

    def test_save_restores_nested_asset_paths(self, tmp_path: Path):
        """The restore covers every asset the fork walked, not only the one saved.

        A nested asset is forked into the same library directory so it travels with
        its parent, which retargets it onto library paths for the duration of the
        serialization; it has to be handed back its own files just as the parent is.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        component_paths_before_save = set(component.paths)
        ion_paths_before_save = set(counter_ion.paths)

        component.save()

        assert set(component.paths) == component_paths_before_save
        assert set(counter_ion.paths) == ion_paths_before_save

    def test_failed_save_restores_paths(self, tmp_path: Path):
        """A refused save leaves every asset, nested ones included, on its own files.

        The library directory is seeded with a file colliding with the component's
        own, the way an earlier interrupted save leaves an entry half populated. The
        whole tree is checked before anything is copied, so the counter ion, whose
        destination is free, is not put onto a library copy either.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        lib_dir = Library().entry_dir("Component", component.name)
        lib_dir.mkdir(parents=True)
        (lib_dir / f"{component.name}.itp").write_text("half written entry")
        component_paths_before_save = set(component.paths)
        ion_paths_before_save = set(counter_ion.paths)

        with pytest.raises(ValueError, match="is not empty"):
            component.save()

        assert set(component.paths) == component_paths_before_save
        assert set(counter_ion.paths) == ion_paths_before_save

    def test_save_registers_asset_in_library(self, tmp_path: Path):
        """A saved asset is listed in the library under its class name."""
        ion = self._ion_with_file(tmp_path)

        ion.save()

        assert Library().available_assets == {"Ion": [ion.name]}

    def test_save_without_files_records_the_asset(self):
        """An asset holding no files is saved and loads back all the same.

        Its state is still worth keeping, so the save is not refused for lack of
        files: the library records it with an empty list of paths.
        """
        ion = Ion(name="TestIon")

        ion.save()

        loaded = Ion.load("TestIon")
        assert loaded.name == "TestIon"
        assert loaded.paths == ()

    def test_save_duplicate_raises_value_error(self, tmp_path: Path):
        """A second save under the same name is refused and changes nothing.

        The name is checked before anything is copied, so the entry saved first keeps
        its files, even though the source has changed since.
        """
        ion = self._ion_with_file(tmp_path)
        ion.save()
        source = next(iter(ion.paths))
        source.write_text("edited after the first save")

        with pytest.raises(ValueError, match="already present"):
            ion.save()

        lib_dir = tmp_path / "app" / "LocalAssets" / "Ion" / "TestIon"
        assert (lib_dir / "TestIon.itp").read_text() == "placeholder"
        assert Library().available_assets == {"Ion": [ion.name]}

    def test_save_duplicate_without_files_raises_value_error(self, tmp_path: Path):
        """A name held in the library is refused even with no files to fork.

        With nothing to copy there is no file collision to refuse over, so the refusal
        comes from the name check. It runs before anything is written, so the record
        already there survives intact rather than being replaced by this one.
        """
        ion = self._ion_with_file(tmp_path)
        ion.save()
        namesake = Ion(name=ion.name)

        with pytest.raises(ValueError, match="already present"):
            namesake.save()

        record = Library().get_entry("Ion", ion.name)
        serialized_paths = [entry["data"] for entry in record["ser_data"]["data"]["paths"]["data"]]
        assert serialized_paths == ["TestIon.itp"]

    def test_save_duplicate_with_free_destinations_copies_nothing(self, tmp_path: Path):
        """A refused save leaves no stray file in the entry it collided with.

        The namesake's file lands on a name the library entry does not hold, so no
        file collision would stop the copy; the name check has to refuse the save
        before anything reaches the library directory.
        """
        ion = self._ion_with_file(tmp_path)
        ion.save()
        gro = tmp_path / "TestIon.gro"
        gro.write_text("namesake structure")
        namesake = Ion(name=ion.name, paths=[gro])

        with pytest.raises(ValueError, match="already present"):
            namesake.save()

        lib_dir = tmp_path / "app" / "LocalAssets" / "Ion" / "TestIon"
        assert {path.name for path in lib_dir.iterdir()} == {
            "TestIon.itp", "ser_data.yaml", "manifest.yaml"
        }

    def test_save_overwrite_does_not_raise(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)
        ion.save()

        ion.save(overwrite=True)

    def test_save_raises_when_two_files_would_share_a_name(self, tmp_path: Path):
        """Files sharing a name, from different directories, stop the save.

        The save keeps each file's own name, so two files named alike map onto one
        path in the library directory. Running both copies would leave a single file
        whose content depended on iteration order, so the asset keeps both of its own.
        """
        first = tmp_path / "first" / "topol.itp"
        second = tmp_path / "second" / "topol.itp"
        first.parent.mkdir()
        second.parent.mkdir()
        first.write_text("first topology")
        second.write_text("second topology")
        ion = Ion(name="TestIon")
        ion.paths = [first, second]

        with pytest.raises(ValueError):
            ion.save()

        assert {path.read_text() for path in ion.paths} == {"first topology", "second topology"}

    def test_save_serializes_library_paths(self, tmp_path: Path):
        """The record beside the files describes the library copies, not the sources.

        The asset is put onto its library files before to_dict() runs and handed back
        its own afterwards, so what a later load() reads is the library layout even
        though the saved object never left the files it came in with. The paths are
        written relative to the directory holding them, so the entry survives the
        library being moved and load() resolves them against the record's own dir.
        """
        ion = self._ion_with_file(tmp_path)

        ion.save()

        lib_dir = tmp_path / "app" / "LocalAssets" / "Ion" / "TestIon"
        assert (lib_dir / "ser_data.yaml").is_file()
        record = Library().get_entry("Ion", ion.name)
        serialized_paths = [entry["data"] for entry in record["ser_data"]["data"]["paths"]["data"]]
        assert serialized_paths == ["TestIon.itp"]

    def test_save_serializes_nested_library_paths(self, tmp_path: Path):
        """A nested asset's record describes library copies too, below the parent's dir.

        The counter ion is forked into Ion/<full_name>/ under the directory of the
        asset the save started from, so that it travels with its parent, and it is
        serialized from there while the parent is. The subdirectory is its own, so
        its files never collide with the parent's or with another asset's of the
        same name.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)

        component.save()

        lib_dir = tmp_path / "app" / "LocalAssets" / "Component" / "TestComponent"
        assert (lib_dir / "Ion" / counter_ion.full_name / "CounterIon.itp").is_file()
        record = Library().get_entry("Component", component.name)
        component_paths = [
            entry["data"] for entry in record["ser_data"]["data"]["paths"]["data"]
        ]
        ion_paths = [
            entry["data"]
            for entry in record["ser_data"]["data"]["counter_ion"]["data"]["paths"]["data"]
        ]
        assert component_paths == ["TestComponent.itp"]
        assert ion_paths == [f"Ion/{counter_ion.full_name}/CounterIon.itp"]

    def test_save_keeps_nested_assets_sharing_a_name_apart(self, tmp_path: Path):
        """Nested assets sharing a name are saved side by side, each with its own files.

        Two ions named alike, holding files named alike, are still distinct objects,
        such as a counter ion and a salt ion both loaded as NA. Each gets
        Ion/<full_name>/ of its own below the library directory, so neither file is
        lost to the other and the save is not refused over a clash.
        """
        first_source = tmp_path / "first" / "NA.itp"
        second_source = tmp_path / "second" / "NA.itp"
        first_source.parent.mkdir()
        second_source.parent.mkdir()
        first_source.write_text("first topology")
        second_source.write_text("second topology")
        first_ion = Ion(name="NA", paths=[first_source])
        second_ion = Ion(name="NA", paths=[second_source])
        pair = _IonPair(name="TestPair", first=first_ion, second=second_ion)

        pair.save()

        lib_dir = Library().entry_dir("_IonPair", pair.name)
        first_copy = lib_dir / "Ion" / first_ion.full_name / "NA.itp"
        second_copy = lib_dir / "Ion" / second_ion.full_name / "NA.itp"
        assert first_copy.read_text() == "first topology"
        assert second_copy.read_text() == "second topology"

    # --- save + load roundtrip ---

    def test_roundtrip_restores_serialized_attributes(self, tmp_path: Path):
        """A loaded asset carries the state its record was written with.

        Component is built with values that are none of the defaults, so an attribute
        dropped on the way through the record cannot pass by coincidence.
        """
        itp = tmp_path / "TestComponent.itp"
        itp.write_text("component topology")
        component = Component(
            name="TestComponent",
            mint=3,
            mext=7,
            counter_ion=self._ion_with_file(tmp_path, "CounterIon"),
        )
        component.paths = [itp]
        component.save()

        loaded = Component.load("TestComponent")

        assert loaded.name == "TestComponent"
        assert loaded.full_name != component.full_name
        assert loaded.mint == 3
        assert loaded.mext == 7
        assert loaded.counter_ion is not None
        assert loaded.counter_ion.name == "CounterIon"

    def test_roundtrip_gives_library_files(self, tmp_path: Path):
        """A loaded asset and its nested one hold the library copies, contents intact.

        The nested asset's file comes back from the subdirectory below the parent's
        library directory it was forked into on save. That subdirectory is named after
        the saved object, and the loaded one reaches it through the record alone,
        though it carries a new uid of its own.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        component.save()

        loaded = Component.load(component.name)

        lib_dir = tmp_path / "app" / "LocalAssets" / "Component" / "TestComponent"
        assert {path.name: path.read_text() for path in loaded.paths} == {
            "TestComponent.itp": "component topology"
        }
        assert loaded.counter_ion is not None
        assert {path.name: path.read_text() for path in loaded.counter_ion.paths} == {
            "CounterIon.itp": "placeholder"
        }
        assert set(loaded.counter_ion.paths) == {
            lib_dir / "Ion" / counter_ion.full_name / "CounterIon.itp"
        }

    def test_resave_of_loaded_asset_keeps_nested_files_in_place(self, tmp_path: Path):
        """Saving a loaded asset back over its entry leaves its nested files where they are.

        The loaded counter ion carries a new uid, so a fresh copy would land in a
        second Ion/<full_name>/ directory and strand the first. Its file already lies
        under the library directory, though, so the save keeps it there and the record
        goes on naming the same path.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        component.save()
        loaded = Component.load(component.name)

        loaded.save(overwrite=True)

        lib_dir = tmp_path / "app" / "LocalAssets" / "Component" / "TestComponent"
        assert [path.name for path in (lib_dir / "Ion").iterdir()] == [counter_ion.full_name]
        record = Library().get_entry("Component", component.name)
        ion_paths = [
            entry["data"]
            for entry in record["ser_data"]["data"]["counter_ion"]["data"]["paths"]["data"]
        ]
        assert ion_paths == [f"Ion/{counter_ion.full_name}/CounterIon.itp"]


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetForkFilesToAssetDir:
    """Tests for BaseAsset.fork_files_to_asset_dir.

    Ion is used throughout: it holds files and nothing else, so the fork is
    exercised with the least other state in the way. The AppFileManager singleton
    is torn down and rebuilt around every test so each starts with an empty
    working area.
    """

    def test_fork_copies_external_file_into_asset_dir(self, tmp_path: Path):
        """A file registered from outside the asset's directory is copied in.

        fork_files_to_asset_dir is meant to run before a file is edited in place, so
        the asset has to end up on a copy inside its own directory rather than on the
        external source, wherever that source was.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]

        ion.fork_files_to_asset_dir()

        asset_dir = AppFileManager().locate_asset_dir(ion)
        assert set(ion.paths) == {asset_dir / "raw_data.itp"}
        assert (asset_dir / "raw_data.itp").read_text() == "ion topology"

    def test_fork_leaves_source_file_untouched(self, tmp_path: Path):
        """The external file the asset came in with is still there after a fork.

        Other objects may hold the same source path, so a fork copies rather than
        moves, exactly as save() and export_to() do.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]

        ion.fork_files_to_asset_dir()

        assert source.is_file()
        assert source.read_text() == "ion topology"

    def test_fork_is_a_no_op_when_file_already_matches_target_name(self):
        """A file already staged under its expected name in the asset dir is left alone.

        _compose_and_validate_orders skips a pair whose destination equals its source,
        so nothing is copied and the registered path does not change.
        """
        ion = Ion(name="TestIon")
        asset_dir = AppFileManager().locate_asset_dir(ion)
        staged = asset_dir / "TestIon.itp"
        staged.write_text("ion topology")
        ion.paths = [staged]

        ion.fork_files_to_asset_dir()

        assert ion.paths == (staged,)
        assert staged.read_text() == "ion topology"

    def test_fork_raises_when_two_files_would_share_a_name(self, tmp_path: Path):
        """Files sharing a name, from different directories, stop the fork before anything is copied.

        The fork keeps each file's own name, so two files named alike map onto one
        path. The clash is found while the destinations are composed, so the asset
        keeps both of its files and the asset directory stays empty.
        """
        first = tmp_path / "first" / "topol.itp"
        second = tmp_path / "second" / "topol.itp"
        first.parent.mkdir()
        second.parent.mkdir()
        first.write_text("first topology")
        second.write_text("second topology")
        ion = Ion(name="TestIon")
        ion.paths = [first, second]

        with pytest.raises(ValueError):
            ion.fork_files_to_asset_dir()

        assert set(ion.paths) == {first, second}
        assert not any(AppFileManager().locate_asset_dir(ion).iterdir())

    def test_fork_raises_when_target_name_taken_by_unrelated_file(self, tmp_path: Path):
        """A destination already occupied by a foreign file stops the fork.

        Without overwrite the refusal surfaces as FileExistsError rather than the
        ValueError save() and export_to() translate it into. Nothing is copied and
        the occupying file keeps its content.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]
        occupied = AppFileManager().locate_asset_dir(ion) / "raw_data.itp"
        occupied.write_text("left by something else")

        with pytest.raises(FileExistsError):
            ion.fork_files_to_asset_dir()

        assert set(ion.paths) == {source}
        assert occupied.read_text() == "left by something else"

    def test_fork_with_overwrite_replaces_file_at_target_name(self, tmp_path: Path):
        """With overwrite, a file already at the destination is replaced by the fork.

        The asset ends up on the copy in its directory, holding the source's content
        rather than what was there before, and the source itself is left untouched.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]
        occupied = AppFileManager().locate_asset_dir(ion) / "raw_data.itp"
        occupied.write_text("left by something else")

        ion.fork_files_to_asset_dir(overwrite=True)

        assert ion.paths == (occupied,)
        assert occupied.read_text() == "ion topology"
        assert source.read_text() == "ion topology"


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetNestedAssets:
    """Tests for BaseAsset.nested_assets.

    The AppFileManager singleton is torn down and rebuilt around every test so each
    starts with an empty working area.
    """

    def test_component_reports_its_counter_ion(self):
        """An asset held in a serialized attribute is listed as nested.

        counter_ion is the one asset attribute a Component carries, so it is the
        only entry, returned as the same object rather than a copy.
        """
        ion = Ion(name="TestIon")
        component = Component(name="TestComponent", counter_ion=ion)

        nested = component.nested_assets()

        assert len(nested) == 1
        assert nested[0] is ion

    def test_ion_reports_no_nested_assets(self):
        """An asset whose serialized attributes hold no assets lists nothing.

        An ion carries only its name and paths, neither of them an asset.
        """
        ion = Ion(name="TestIon")

        assert ion.nested_assets() == []


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetName:
    """Tests for BaseAsset.name.

    Ion is the concrete subclass throughout: it adds no fields beyond name and
    paths, so a rename is observable on the file manager with no other state in
    the way. The AppFileManager singleton is torn down and rebuilt around every
    test so each starts with an empty working area.
    """

    def test_name_returns_given_name(self):
        ion = Ion(name="TestIon")

        assert ion.name == "TestIon"

    def test_name_falls_back_to_a_generated_one(self):
        """An asset given no name of its own still reports one: its identifier."""
        ion = Ion()

        assert isinstance(ion.name, str)
        assert ion.name

    def test_unnamed_asset_directory_is_not_named_after_the_name_fallback(self):
        """The name fallback and the directory fallback disagree by design.

        name reads back as the asset's identifier, while the working directory is
        named from full_name, whose own fallback is "Unnamed-<ClassName>".
        """
        ion = Ion()

        asset_dir = AppFileManager().locate_asset_dir(ion)

        assert asset_dir.name == ion.full_name
        assert asset_dir.name.startswith("Unnamed-Ion-")
        assert not asset_dir.name.startswith(ion.name)

    def test_setting_name_reads_back(self):
        """Assigning a name makes the getter report it, leaving the identifier alone.

        The identifier is what ties the asset to its directory across renames: the
        directory is <name>-<identifier>, so a rename moves only the name half of
        full_name, and a regenerated identifier would strand the asset's files under
        the old directory.
        """
        ion = Ion(name="TestIon")
        identifier = ion.full_name.removeprefix("TestIon-")

        ion.name = "RenamedIon"

        assert ion.name == "RenamedIon"
        assert ion.full_name == f"RenamedIon-{identifier}"

    def test_setting_name_renames_the_asset_directory(self):
        """The working directory follows the asset's new name.

        The directory is located before the rename so that it exists to be moved,
        which is also what the manager does for an asset whose files it already
        holds.
        """
        ion = Ion(name="TestIon")
        old_dir = AppFileManager().locate_asset_dir(ion)

        ion.name = "RenamedIon"

        assert not old_dir.exists()
        assert ion.full_name.startswith("RenamedIon-")
        assert (old_dir.parent / ion.full_name).is_dir()

    def test_renamed_asset_directory_stays_registered(self):
        """The manager keeps pointing at the renamed directory.

        Without the re-registration the next lookup would fall through to the
        name-derived default and silently create a second directory, leaving the
        asset's files behind in the first.
        """
        ion = Ion(name="TestIon")
        old_dir = AppFileManager().locate_asset_dir(ion)

        ion.name = "RenamedIon"

        new_dir = AppFileManager().locate_asset_dir(ion)

        assert new_dir == old_dir.parent / ion.full_name
        assert list(old_dir.parent.iterdir()) == [new_dir]

    def _ion_with_file(
        self, tmp_path: Path, name: str = "TestIon", *, in_asset_dir: bool = False
    ) -> Ion:
        """Create an Ion that has a real .itp file staged in the manager.

        The file is placed outside the working area by default, or inside the
        asset's own directory when *in_asset_dir* is set — the two sides of the
        rename's path remapping.
        """
        ion = Ion(name=name)
        source_dir = AppFileManager().locate_asset_dir(ion) if in_asset_dir else tmp_path
        itp = source_dir / f"{name}.itp"
        itp.write_text("placeholder")
        ion.paths = [itp]
        return ion

    def test_renaming_leaves_external_files_alone(self, tmp_path: Path):
        """Files registered from outside the working area survive untouched.

        The paths setter registers external files where they lie rather than
        copying them in, so a rename has nothing to move for them: they are not
        under the asset directory, and the remapping must pass them through.
        """
        ion = self._ion_with_file(tmp_path)
        paths_before = set(ion.paths)

        ion.name = "RenamedIon"

        assert set(ion.paths) == paths_before
        assert all(path.is_file() for path in ion.paths)

    def test_renaming_moves_files_held_inside_the_asset_directory(self, tmp_path: Path):
        """Files staged inside the asset's own directory travel with it.

        The directory rename moves the files on disk, so the registered paths
        have to be rewritten to match; left as they were, they would point at a
        directory that no longer exists, and the asset would report as lost files
        that are in fact still there.
        """
        ion = self._ion_with_file(tmp_path, in_asset_dir=True)
        old_dir = AppFileManager().locate_asset_dir(ion)

        ion.name = "RenamedIon"

        new_dir = old_dir.parent / ion.full_name
        assert set(ion.paths) == {new_dir / "TestIon.itp"}
        assert ion.paths[0].read_text() == "placeholder"
        assert not (old_dir / "TestIon.itp").exists()

    def test_renaming_leaves_a_file_deleted_on_disk_at_its_registered_path(self):
        """A registered file gone from the asset directory is not carried along.

        Only files still in place move with the directory, so the stale path keeps
        the location it was registered at and still says where the file was lost,
        while the file beside it that is still there travels as usual.
        """
        ion = Ion(name="TestIon")
        old_dir = AppFileManager().locate_asset_dir(ion)
        kept = old_dir / "kept.itp"
        deleted = old_dir / "deleted.itp"
        for path in (kept, deleted):
            path.write_text("placeholder")
        ion.paths = [kept, deleted]
        deleted.unlink()

        ion.name = "RenamedIon"

        new_dir = old_dir.parent / ion.full_name
        assert set(ion.paths) == {new_dir / "kept.itp", deleted}

    def test_assigning_the_same_name_changes_nothing(self, tmp_path: Path):
        """Re-assigning the current name is a no-op, subscribers included.

        The asset holds a file in its own directory, so the no-op shows on all three
        counts: the directory stays where it is, the path is unchanged and nobody is
        notified.
        """
        ion = self._ion_with_file(tmp_path, in_asset_dir=True)
        asset_dir = AppFileManager().locate_asset_dir(ion)
        notifications = []
        ion.subscribe(lambda: notifications.append(ion.name))

        ion.name = "TestIon"

        assert AppFileManager().locate_asset_dir(ion) == asset_dir
        assert set(ion.paths) == {asset_dir / "TestIon.itp"}
        assert notifications == []

    def test_assigning_the_reported_fallback_name_is_a_no_op(self):
        """An unnamed asset assigned the name it already reports is left untouched.

        The guard compares against the reported name, which for an unnamed asset is
        its identifier, so the assignment stops there: the asset stays unnamed and
        keeps its "Unnamed-<ClassName>" directory rather than one named
        "<identifier>-<identifier>".
        """
        ion = Ion()
        old_dir = AppFileManager().locate_asset_dir(ion)
        old_full_name = ion.full_name
        fallback_name = ion.name
        notifications = []
        ion.subscribe(lambda: notifications.append(ion.name))

        ion.name = fallback_name

        assert ion.name == fallback_name
        assert ion.full_name == old_full_name
        assert ion.full_name.startswith("Unnamed-Ion-")
        assert old_dir.is_dir()
        assert notifications == []

    def test_subscriber_is_notified_after_the_rename(self):
        """A subscribed callback runs once, with the rename already complete.

        The callback takes no arguments, so the asset itself is what it reads.
        Both halves of the new state have to be in place by then: the name it
        reports and the directory the manager hands out for it.
        """
        ion = Ion(name="TestIon")
        seen = []
        ion.subscribe(
            lambda: seen.append((ion.name, AppFileManager().locate_asset_dir(ion).name))
        )

        ion.name = "RenamedIon"

        assert seen == [("RenamedIon", ion.full_name)]

    def test_all_subscribers_are_notified(self):
        """Every subscriber is notified, not just the first or the last."""
        ion = Ion(name="TestIon")
        calls = []
        for label in ("first", "second", "third"):
            ion.subscribe(lambda label=label: calls.append(label))

        ion.name = "RenamedIon"

        assert set(calls) == {"first", "second", "third"}

    def _block_rename_target(self, ion: Ion, new_name: str) -> Path:
        """Occupy the directory a rename to *new_name* would move the asset into.

        The manager rejects a destination that exists and is not empty, so the
        blocking directory is given a file. It is reached through the asset's own
        class directory — the parent of the directory the manager hands out —
        rather than by rebuilding the working-area path from the outside.
        """
        identifier = ion.full_name.removeprefix(f"{ion.name}-")
        target = AppFileManager().locate_asset_dir(ion).parent / f"{new_name}-{identifier}"
        target.mkdir(parents=True)
        (target / "occupied.itp").write_text("occupied")
        return target

    def test_failed_rename_notifies_nobody(self, tmp_path: Path):
        """A rename that raises leaves subscribers unaware of it.

        The notification loop sits after the manager call, so a failure never
        reaches it — subscribers are told about renames that happened, not about
        renames that were attempted.
        """
        ion = self._ion_with_file(tmp_path, in_asset_dir=True)
        self._block_rename_target(ion, "RenamedIon")
        notifications = []
        ion.subscribe(lambda: notifications.append(ion.name))

        with pytest.raises(ValueError):
            ion.name = "RenamedIon"

        assert notifications == []

    def test_failed_rename_rolls_back(self, tmp_path: Path):
        """A rejected rename leaves the asset exactly as it was.

        The manager refuses to move into an occupied directory; the setter puts
        the previous name back and re-raises with its own message, keeping the
        manager's rejection as the cause.
        """
        ion = self._ion_with_file(tmp_path, in_asset_dir=True)
        old_dir = AppFileManager().locate_asset_dir(ion)
        blocked = self._block_rename_target(ion, "RenamedIon")

        with pytest.raises(ValueError, match="Can't rename asset to RenamedIon") as exc_info:
            ion.name = "RenamedIon"

        assert isinstance(exc_info.value.__cause__, ValueError)
        assert ion.name == "TestIon"
        assert AppFileManager().locate_asset_dir(ion) == old_dir
        assert set(ion.paths) == {old_dir / "TestIon.itp"}
        assert set(blocked.iterdir()) == {blocked / "occupied.itp"}


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetImportFrom:
    """Integration tests for BaseAsset.import_from.

    The records imported here are library entries written by save(); records written
    by export_to() are imported in TestBaseAssetExportTo. Ion is used where only name
    and paths matter, Component where nesting or extra fields do. The AppFileManager
    singleton is torn down and rebuilt around every test so each starts with an empty
    asset library.
    """

    def _saved_ion(self, tmp_path: Path, name: str = "TestIon") -> tuple[Ion, Path]:
        """Save an Ion holding one .itp file and hand back its library directory.

        The source file is written outside the working area, so the library copy the
        record describes is a different file from the one the saved asset keeps.
        """
        ion = Ion(name=name)
        itp = tmp_path / f"{name}.itp"
        itp.write_text("placeholder")
        ion.paths = [itp]
        ion.save()
        return ion, tmp_path / "app" / "LocalAssets" / "Ion" / name

    def test_import_from_ser_data_file(self, tmp_path: Path):
        """A record read straight from its yaml file rebuilds the saved asset.

        The import is a second object over the same library files: it carries the
        saved asset's name and reads the library copy, while the saved asset keeps
        the source file it came in with.
        """
        ion, lib_dir = self._saved_ion(tmp_path)

        imported = Ion.import_from(lib_dir / "ser_data.yaml")

        assert imported is not ion
        assert imported.name == "TestIon"
        assert set(imported.paths) == {lib_dir / "TestIon.itp"}
        assert set(ion.paths) == {tmp_path / "TestIon.itp"}

    def test_import_from_directory(self, tmp_path: Path):
        """A library directory imports as readily as the record inside it.

        The directory is what a user has in hand; the record's file name is a detail
        of the library layout, so import_from looks ser_data.yaml up inside it and
        reads back the same asset the file form gives.
        """
        _, lib_dir = self._saved_ion(tmp_path)

        imported = Ion.import_from(lib_dir)

        assert imported.name == "TestIon"
        assert set(imported.paths) == {lib_dir / "TestIon.itp"}

    def test_import_from_accepts_str_path(self, tmp_path: Path):
        """The path may arrive as a string, as the signature allows.

        A path picked in a file dialog or read out of a config reaches import_from as
        a string, so it is converted before the file system is touched.
        """
        _, lib_dir = self._saved_ion(tmp_path)

        imported = Ion.import_from(str(lib_dir / "ser_data.yaml"))

        assert imported.name == "TestIon"

    def test_import_from_restores_serialized_attributes(self, tmp_path: Path):
        """An imported asset carries the state its record was written with.

        The component is built with values that are none of the defaults, so an
        attribute dropped on the way through the record cannot pass by coincidence.
        """
        itp = tmp_path / "TestComponent.itp"
        itp.write_text("component topology")
        component = Component(name="TestComponent", mint=3, mext=7)
        component.paths = [itp]
        component.save()
        lib_dir = tmp_path / "app" / "LocalAssets" / "Component" / "TestComponent"

        imported = Component.import_from(lib_dir)

        assert imported.name == "TestComponent"
        assert imported.mint == 3
        assert imported.mext == 7
        assert imported.counter_ion is None

    def test_import_from_restores_nested_asset(self, tmp_path: Path):
        """A nested asset comes back with its parent, on the files it was forked to.

        The counter ion is forked into Ion/<full_name>/ below the directory of the
        asset the save started from and serialized from there, so the import finds it
        under its parent rather than in a library directory of its own, and as its
        own object rather than the one the record was written from.
        """
        counter_ion = Ion(name="CounterIon")
        ion_itp = tmp_path / "CounterIon.itp"
        ion_itp.write_text("placeholder")
        counter_ion.paths = [ion_itp]
        itp = tmp_path / "TestComponent.itp"
        itp.write_text("component topology")
        component = Component(name="TestComponent", counter_ion=counter_ion)
        component.paths = [itp]
        component.save()
        lib_dir = tmp_path / "app" / "LocalAssets" / "Component" / "TestComponent"

        imported = Component.import_from(lib_dir)

        assert imported.counter_ion is not None
        assert imported.counter_ion is not counter_ion
        assert imported.counter_ion.name == "CounterIon"
        assert set(imported.counter_ion.paths) == {
            lib_dir / "Ion" / counter_ion.full_name / "CounterIon.itp"
        }
        assert set(imported.paths) == {lib_dir / "TestComponent.itp"}

    def test_import_from_points_at_source_files(self, tmp_path: Path):
        """An import reads the files where they lie; nothing is copied in.

        The imported asset holds the record's own files, contents and all, and no
        working directory is opened for it under Temp — the same contract load() has,
        so any number of assets may sit on one set of files without disturbing each
        other.
        """
        _, lib_dir = self._saved_ion(tmp_path)

        imported = Ion.import_from(lib_dir)

        assert {path.name: path.read_text() for path in imported.paths} == {
            "TestIon.itp": "placeholder"
        }
        assert set(imported.paths) == {lib_dir / "TestIon.itp"}
        assert not (tmp_path / "app" / "Temp" / "Ion" / imported.full_name).exists()

    def test_import_from_missing_file_raises(self, tmp_path: Path):
        """A record naming a file that is gone is refused, not half honoured.

        The paths the record carries reach the asset through its paths setter while
        from_dict builds it, and the manager takes in only files that exist, so an
        entry stripped of its files cannot yield an asset pointing at nothing.
        """
        _, lib_dir = self._saved_ion(tmp_path)
        (lib_dir / "TestIon.itp").unlink()

        with pytest.raises(ValueError, match="doesn't exist"):
            Ion.import_from(lib_dir)

    def test_import_from_relocated_directory(self, tmp_path: Path):
        """A library directory imports after being moved somewhere else entirely.

        The record names its files relative to the directory holding it, so what
        decides an import is where the record lies now, not where it was written.
        The original is removed, so nothing can be reached by its old location.
        """
        _, lib_dir = self._saved_ion(tmp_path)
        received_dir = tmp_path / "received" / "TestIon"
        shutil.copytree(lib_dir, received_dir)
        shutil.rmtree(lib_dir)

        imported = Ion.import_from(received_dir)

        assert imported.name == "TestIon"
        assert set(imported.paths) == {received_dir / "TestIon.itp"}

    def test_import_from_missing_path_raises(self, tmp_path: Path):
        """A path that is not there is refused before anything is read.

        Nothing about the asset is known yet at this point, so the refusal names the
        path the caller gave — the only thing that helps when an import is pointed at
        a directory that was never copied over.
        """
        with pytest.raises(ValueError, match="does not exist"):
            Ion.import_from(tmp_path / "not_copied_over")

    def test_import_from_directory_without_record_raises(self, tmp_path: Path):
        """A directory holding no record is refused, and the refusal names the file.

        A directory of loose asset files is what an import is most likely to be
        pointed at by mistake, so the message names the ser_data.yaml that was looked
        for rather than the directory that was given.
        """
        loose_files_dir = tmp_path / "loose_files"
        loose_files_dir.mkdir()
        (loose_files_dir / "TestIon.itp").write_text("placeholder")

        with pytest.raises(ValueError, match="ser_data.yaml"):
            Ion.import_from(loose_files_dir)

    def test_import_from_wrong_class_raises(self, tmp_path: Path):
        """A record is refused by a class it does not describe.

        Which class an import goes through is the caller's choice rather than the
        file's, so the record's own dtype is what decides: an Ion's record read as a
        Component is rejected instead of quietly building the wrong asset over its
        files.
        """
        _, lib_dir = self._saved_ion(tmp_path)

        with pytest.raises(ValueError, match="supposed to serialize"):
            Component.import_from(lib_dir)


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetExportTo:
    """Integration tests for BaseAsset.export_to.

    An export is the counterpart of import_from: it forks the asset's files, nested
    assets included, into a directory of the caller's choosing and writes the record
    beside them, leaving the library untouched. Ion is used where only name and paths
    matter, Component where nesting or extra fields do. The AppFileManager singleton
    is torn down and rebuilt around every test so each starts with an empty asset
    library.
    """

    def _component_with_counter_ion(self, tmp_path: Path) -> tuple[Component, Ion]:
        """Create a Component holding one file, whose counter ion holds its own.

        The sources are named after neither asset, so a file found under its source
        name was not renamed after its asset by the export. The ion is handed back
        alongside the component: it is the object the component holds, whose
        full_name names its export subdirectory, and reaching it through the
        attribute would leave tests narrowing an optional on every access.
        """
        ion_source = tmp_path / "ion_raw.itp"
        ion_source.write_text("ion topology")
        counter_ion = Ion(name="CounterIon")
        counter_ion.paths = [ion_source]
        component_source = tmp_path / "component_raw.itp"
        component_source.write_text("component topology")
        component = Component(name="TestComponent", counter_ion=counter_ion)
        component.paths = [component_source]
        return component, counter_ion

    def test_export_leaves_source_files_in_place(self, tmp_path: Path):
        """The files the asset came in with are still there after an export.

        An export is handed off and forgotten, while the asset goes on using its own
        files, so the export always copies and never takes the originals away.
        """
        source = tmp_path / "TestIon.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]

        ion.export_to(tmp_path / "exported")

        assert source.read_text() == "ion topology"

    def test_export_puts_nested_files_below_parent(self, tmp_path: Path):
        """A nested asset's files are exported into a subdirectory of the parent's.

        The export has to be self-contained, so the counter ion travels with the
        component rather than being left behind. It gets Ion/<full_name>/ of its own
        below the export directory, so its files never collide with the parent's or
        with another asset's of the same name.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_dir = tmp_path / "exported"

        component.export_to(export_dir)

        assert (export_dir / "component_raw.itp").read_text() == "component topology"
        nested_dir = export_dir / "Ion" / counter_ion.full_name
        assert (nested_dir / "ion_raw.itp").read_text() == "ion topology"

    def test_export_keeps_subdirectories_of_the_working_directory(self, tmp_path: Path):
        """A file in a subdirectory of the asset's working directory keeps it in the export.

        Equal names in different subdirectories, as two equilibration stages write
        them, land apart rather than colliding.
        """
        ion = Ion(name="TestIon")
        working_dir = AppFileManager().locate_asset_dir(ion)
        for stage in ("eq0", "eq1"):
            (working_dir / stage).mkdir()
            (working_dir / stage / "out.gro").write_text(stage)
        ion.paths = [working_dir / "eq0" / "out.gro", working_dir / "eq1" / "out.gro"]
        export_dir = tmp_path / "exported"

        ion.export_to(export_dir)

        assert (export_dir / "eq0" / "out.gro").read_text() == "eq0"
        assert (export_dir / "eq1" / "out.gro").read_text() == "eq1"

    def test_export_creates_missing_parent_directories(self, tmp_path: Path):
        """An export may name a directory several levels below anything that exists.

        The destination is picked by the user, typically as a new folder somewhere,
        so the export creates it along with any missing parents rather than asking
        for them to be made first.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]
        export_dir = tmp_path / "not" / "yet" / "there"

        ion.export_to(export_dir)

        assert (export_dir / "raw_data.itp").read_text() == "ion topology"

    def test_export_accepts_str_path(self, tmp_path: Path):
        """The destination may arrive as a string, as the signature allows.

        A folder picked in a file dialog or read out of a config reaches export_to
        as a string, so it is converted before the file system is touched.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]
        export_dir = tmp_path / "exported"

        ion.export_to(str(export_dir))

        assert (export_dir / "raw_data.itp").read_text() == "ion topology"

    def test_export_without_files_writes_record(self, tmp_path: Path):
        """An asset holding no files exports its record alone.

        Its state is still worth handing on, so the export is not refused for lack
        of files: the record is written into the export directory with an empty list
        of paths, beside the manifest every export writes, and nothing else is.
        """
        ion = Ion(name="TestIon")
        export_dir = tmp_path / "exported"

        ion.export_to(export_dir)

        assert {path.name for path in export_dir.iterdir()} == {"ser_data.yaml", "manifest.yaml"}
        with (export_dir / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        assert record["data"]["paths"]["data"] == []

    def test_export_overwrite_replaces_files_and_record(self, tmp_path: Path):
        """With overwrite, an export replaces what an earlier one left in its place.

        The destination already holds a file under the name of the asset's own and a
        record, the obstacles a plain export is refused over; overwrite lets the export
        write over both, so the directory ends up describing the asset as it is now.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]
        export_dir = tmp_path / "exported"
        export_dir.mkdir()
        (export_dir / "raw_data.itp").write_text("earlier topology")
        (export_dir / "ser_data.yaml").write_text("earlier export")

        ion.export_to(export_dir, overwrite=True)

        assert (export_dir / "raw_data.itp").read_text() == "ion topology"
        with (export_dir / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        assert record["dtype"] == "Ion"

    def test_export_serializes_relative_paths(self, tmp_path: Path):
        """The record beside the files names them relative to the export directory.

        The export is meant to be moved, shared and imported from wherever it ends
        up, so the record cannot hold absolute paths: it describes the exported
        copies by their names within the directory the record lies in.
        """
        source = tmp_path / "raw_data.itp"
        source.write_text("ion topology")
        ion = Ion(name="TestIon")
        ion.paths = [source]
        export_dir = tmp_path / "exported"

        ion.export_to(export_dir)

        with (export_dir / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        serialized_paths = [entry["data"] for entry in record["data"]["paths"]["data"]]
        assert serialized_paths == ["raw_data.itp"]

    def test_export_serializes_nested_relative_paths(self, tmp_path: Path):
        """A nested asset's record names its files relative to the export directory.

        The counter ion is exported into its own subdirectory below the export
        directory and serialized from there while the parent is, so its entry in the
        record describes the exported copy by its path within the export, not the
        source it came in with.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_dir = tmp_path / "exported"

        component.export_to(export_dir)

        with (export_dir / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        ion_paths = [
            entry["data"] for entry in record["data"]["counter_ion"]["data"]["paths"]["data"]
        ]
        assert ion_paths == [f"Ion/{counter_ion.full_name}/ion_raw.itp"]

    def test_export_keeps_files_already_in_export_dir(self, tmp_path: Path):
        """Files already lying under the export directory are kept where they lie.

        A user may export into the very directory the asset's files live in, a nested
        asset's included, in a layout of their own. Nothing is copied into
        Ion/<full_name>/ then, and the record names each file where it already is,
        relative to the export directory.
        """
        export_dir = tmp_path / "exported"
        ion_source = export_dir / "ions" / "ion_raw.itp"
        ion_source.parent.mkdir(parents=True)
        ion_source.write_text("ion topology")
        component_source = export_dir / "component_raw.itp"
        component_source.write_text("component topology")
        counter_ion = Ion(name="CounterIon", paths=[ion_source])
        component = Component(
            name="TestComponent", counter_ion=counter_ion, paths=[component_source]
        )

        component.export_to(export_dir)

        assert not (export_dir / "Ion").exists()
        with (export_dir / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        component_paths = [entry["data"] for entry in record["data"]["paths"]["data"]]
        ion_paths = [
            entry["data"] for entry in record["data"]["counter_ion"]["data"]["paths"]["data"]
        ]
        assert component_paths == ["component_raw.itp"]
        assert ion_paths == ["ions/ion_raw.itp"]

    def test_export_restores_paths(self, tmp_path: Path):
        """Every asset the export walked goes on holding its own files afterwards.

        The component and its counter ion are both put onto the exported copies so
        that the record describes them, and handed their own back once the record is
        written: the export is handed off and forgotten, so neither the asset it was
        called on nor the one nested in it may be left working on it.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)

        component.export_to(tmp_path / "exported")

        assert set(component.paths) == {tmp_path / "component_raw.itp"}
        assert set(counter_ion.paths) == {tmp_path / "ion_raw.itp"}

    def test_export_into_dir_holding_component_file_changes_nothing(self, tmp_path: Path):
        """An export refused over the component's own file writes nothing at all.

        The counter ion's destination is free, so an export checking one asset at a
        time would copy it before reaching the component. Checking the whole tree
        first leaves the destination as it was, the sources untouched and every
        asset on its own files.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_path = tmp_path / "exported"
        export_path.mkdir()
        (export_path / "component_raw.itp").write_text("already there")

        with pytest.raises(ValueError):
            component.export_to(export_path)

        assert set(component.paths) == {tmp_path / "component_raw.itp"}
        assert set(counter_ion.paths) == {tmp_path / "ion_raw.itp"}
        assert (tmp_path / "component_raw.itp").read_text() == "component topology"
        assert (tmp_path / "ion_raw.itp").read_text() == "ion topology"
        assert list(export_path.iterdir()) == [export_path / "component_raw.itp"]
        assert (export_path / "component_raw.itp").read_text() == "already there"

    def test_export_into_dir_holding_counter_ion_file_changes_nothing(self, tmp_path: Path):
        """An export refused over a nested asset's file writes nothing at all.

        The component's own destination is free, so the refusal comes from the
        counter ion alone; the export still has to check it before copying the
        component, leaving the destination as it was, the sources untouched and
        every asset on its own files.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_path = tmp_path / "exported"
        occupied = export_path / "Ion" / counter_ion.full_name / "ion_raw.itp"
        occupied.parent.mkdir(parents=True)
        occupied.write_text("already there")

        with pytest.raises(ValueError):
            component.export_to(export_path)

        assert set(component.paths) == {tmp_path / "component_raw.itp"}
        assert set(counter_ion.paths) == {tmp_path / "ion_raw.itp"}
        assert (tmp_path / "component_raw.itp").read_text() == "component topology"
        assert (tmp_path / "ion_raw.itp").read_text() == "ion topology"
        assert [path for path in export_path.rglob("*") if path.is_file()] == [occupied]
        assert occupied.read_text() == "already there"

    def test_export_into_dir_holding_record_changes_nothing(self, tmp_path: Path):
        """An export refused over an earlier record writes nothing at all.

        Every file the export would copy has a free destination, so the record is
        the only obstacle; it has to be checked before the files are forked, not
        when the record is about to be written, leaving the destination as it was,
        the sources untouched and every asset on its own files.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_path = tmp_path / "exported"
        export_path.mkdir()
        (export_path / "ser_data.yaml").write_text("earlier export")

        with pytest.raises(ValueError):
            component.export_to(export_path)

        assert set(component.paths) == {tmp_path / "component_raw.itp"}
        assert set(counter_ion.paths) == {tmp_path / "ion_raw.itp"}
        assert (tmp_path / "component_raw.itp").read_text() == "component topology"
        assert (tmp_path / "ion_raw.itp").read_text() == "ion topology"
        assert list(export_path.iterdir()) == [export_path / "ser_data.yaml"]
        assert (export_path / "ser_data.yaml").read_text() == "earlier export"

    def test_export_to_file_path_changes_nothing(self, tmp_path: Path):
        """An export pointed at a file is refused and leaves the file as it was.

        A file cannot hold the exported files and record, so the export is refused
        before anything is copied; the file keeps its content, the sources are
        untouched and every asset stays on its own files.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_path = tmp_path / "exported"
        export_path.write_text("not a directory")

        with pytest.raises(ValueError):
            component.export_to(export_path)

        assert set(component.paths) == {tmp_path / "component_raw.itp"}
        assert set(counter_ion.paths) == {tmp_path / "ion_raw.itp"}
        assert (tmp_path / "component_raw.itp").read_text() == "component topology"
        assert (tmp_path / "ion_raw.itp").read_text() == "ion topology"
        assert export_path.read_text() == "not a directory"

    def test_export_with_files_sharing_a_name_changes_nothing(self, tmp_path: Path):
        """An export whose files would land on one name is refused before anything exists.

        Every file keeps its own name, so two files named alike, from different
        directories, map onto the same destination. The clash is found while the
        destinations are composed, before the export directory is even created, so
        it is left missing, the sources untouched and every asset on its own files.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        extra = tmp_path / "extra" / "component_raw.itp"
        extra.parent.mkdir()
        extra.write_text("extra topology")
        component.paths = [*component.paths, extra]
        export_path = tmp_path / "exported"

        with pytest.raises(ValueError):
            component.export_to(export_path)

        assert set(component.paths) == {tmp_path / "component_raw.itp", extra}
        assert set(counter_ion.paths) == {tmp_path / "ion_raw.itp"}
        assert (tmp_path / "component_raw.itp").read_text() == "component topology"
        assert extra.read_text() == "extra topology"
        assert (tmp_path / "ion_raw.itp").read_text() == "ion topology"
        assert not export_path.exists()

    def test_export_import_restores_serialized_attributes(self, tmp_path: Path):
        """An asset imported from an export carries the state it was exported with.

        export_to and import_from are counterparts: the directory one writes is the
        one the other reads. The component is given values that are none of the
        defaults, and a counter ion, so an attribute dropped on the way through the
        record cannot pass by coincidence.
        """
        mint = 3
        mext = 7
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        component.mint = mint
        component.mext = mext
        export_dir = tmp_path / "exported"
        component.export_to(export_dir)

        imported = Component.import_from(export_dir)

        assert imported is not component
        assert imported.name == component.name
        assert imported.mint == mint
        assert imported.mext == mext
        assert imported.counter_ion is not None
        assert imported.counter_ion is not counter_ion
        assert imported.counter_ion.name == counter_ion.name

    def test_export_import_gives_exported_files(self, tmp_path: Path):
        """An asset imported from an export holds the exported copies, not the sources.

        The record names the copies relative to the export directory, so the import
        resolves them there: the component comes back on its file beside the record
        and the counter ion nested in it on its file in its own subdirectory, contents
        intact.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_dir = tmp_path / "exported"
        component.export_to(export_dir)

        imported = Component.import_from(export_dir)

        component_file = export_dir / "component_raw.itp"
        ion_file = export_dir / "Ion" / counter_ion.full_name / "ion_raw.itp"
        assert set(imported.paths) == {component_file}
        assert component_file.read_text() == "component topology"
        assert imported.counter_ion is not None
        assert set(imported.counter_ion.paths) == {ion_file}
        assert ion_file.read_text() == "ion topology"

    def test_export_import_after_relocating_directory(self, tmp_path: Path):
        """An export imports after being moved somewhere else entirely.

        An export is made to be handed on, so the record names its files relative
        to the directory holding it: what decides an import is where the record lies
        now, not where it was written. The original is removed, so nothing can be
        reached by its old location, and the nested counter ion has to follow the
        move as well as the component.
        """
        component, counter_ion = self._component_with_counter_ion(tmp_path)
        export_dir = tmp_path / "exported"
        component.export_to(export_dir)
        received_dir = tmp_path / "received" / "TestComponent"
        shutil.copytree(export_dir, received_dir)
        shutil.rmtree(export_dir)

        imported = Component.import_from(received_dir)

        assert set(imported.paths) == {received_dir / "component_raw.itp"}
        assert imported.counter_ion is not None
        assert set(imported.counter_ion.paths) == {
            received_dir / "Ion" / counter_ion.full_name / "ion_raw.itp"
        }


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetFilesLocked:
    """Tests for BaseAsset.files_locked and the file operations it refuses.

    The locked assets are stand-ins whose files_locked is always True, as for a run
    that never ends.
    """

    def test_plain_asset_is_not_locked(self):
        assert BaseAsset(name="TestBaseAsset").files_locked is False

    def test_save_refuses_a_locked_asset(self):
        asset = _LockedIon(name="TestLocked")

        with pytest.raises(RuntimeError, match="being written by a run"):
            asset.save()

        assert not Library().has_entry("_LockedIon", "TestLocked")

    def test_export_refuses_a_locked_asset(self, tmp_path: Path):
        asset = _LockedIon(name="TestLocked")
        export_dir = tmp_path / "export"

        with pytest.raises(RuntimeError, match="being written by a run"):
            asset.export_to(export_dir)

        assert not export_dir.exists()

    def test_save_refuses_a_locked_nested_asset(self):
        component = Component(name="TestComponent", counter_ion=_LockedIon(name="TestLocked"))

        with pytest.raises(RuntimeError, match="TestLocked"):
            component.save()

        assert not Library().has_entry("Component", "TestComponent")

    def test_fork_refuses_a_locked_asset(self, tmp_path: Path):
        source = tmp_path / "locked.itp"
        source.write_text("ion topology")
        ion = _LockedIon(name="TestLocked", paths=[source])

        with pytest.raises(RuntimeError, match="while a run is writing them"):
            ion.fork_files_to_asset_dir()

        assert ion.paths == (source,)
        assert not (AppFileManager().locate_asset_dir(ion) / "locked.itp").exists()

    def test_rename_refuses_a_locked_asset(self):
        ion = _LockedIon(name="TestLocked")
        asset_dir = AppFileManager().locate_asset_dir(ion)

        with pytest.raises(RuntimeError, match="while a run is writing its files"):
            ion.name = "Renamed"

        assert ion.name == "TestLocked"
        assert AppFileManager().locate_asset_dir(ion) == asset_dir


@pytest.mark.usefixtures("fresh_file_manager")
class TestBaseAssetJob:
    """Tests for BaseAsset.job and the lock it holds while it runs."""

    def test_live_job_locks_the_files_until_it_ends(self):
        """A rename is refused while the asset's job runs, and goes through once it ends."""
        asset = _WaitingAsset(name="TestRunning")
        release = threading.Event()
        asset.run(release)

        with pytest.raises(RuntimeError, match="while a run is writing its files"):
            asset.name = "Renamed"
        release.set()
        deadline = time.monotonic() + 10
        while asset.files_locked:
            assert time.monotonic() < deadline, "the job stayed locked after its work ended"
            time.sleep(0.01)
        asset.name = "Renamed"

        assert asset.name == "Renamed"
        assert asset.job is not None
        assert asset.job.error is None


class _IonPair(BaseAsset):
    """An asset holding two ions as attributes of its own, which may share a name."""

    def __init__(self, first: Ion | None = None, second: Ion | None = None, **kwargs: Any) -> None:
        super().__init__(**kwargs)
        self.first = first
        self.second = second


class _LockedIon(Ion):
    """An ion whose files a run is writing, for as long as it exists.

    An Ion, so it fits where the package nests assets: a component's counter ion.
    """

    @property
    def files_locked(self) -> bool:
        return True


class _WaitingAsset(BaseAsset):
    """An asset whose run, in the background, waits until the test releases it."""

    def run(self, release: threading.Event) -> None:
        def wait(job: Job) -> dict[str, Path | None]:
            release.wait(timeout=10)
            return {}

        self._job = Job(self, "run")
        self._job.start(wait, background=True)
