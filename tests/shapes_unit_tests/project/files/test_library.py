import hashlib
import os
import shutil
from datetime import UTC, datetime
from pathlib import Path

import pytest
import yaml
from requests.exceptions import ConnectionError as RequestsConnectionError

from shapes.project.analysis import Analysis, Equilibration, ForceField
from shapes.project.species import Buffer, Solvent
from shapes.project.files.library import Library, Index
from shapes.project.project import Project
from shapes.project.sample_model import SampleModel

INDEX_URL = "https://remote.test/index.yml"


class FakeRemote:
    """An in-memory remote that serves the index and asset files to Index.

    It is passed to Index as its downloader, so pooch still decides what to
    download and checks every hash; only the network transfer is replaced.
    """

    def __init__(self) -> None:
        self.files: dict[str, bytes] = {}
        self._index: dict[str, list[dict]] = {}

    def __call__(self, url: str, output_file: str, pooch: None) -> None:
        del pooch
        if url not in self.files:
            raise RequestsConnectionError(url)
        Path(output_file).write_bytes(self.files[url])

    def publish(
        self, asset_type: str, name: str, content: bytes, *, listed_content: bytes | None = None
    ) -> None:
        """Serve a one-file asset and list it in the remote index.

        listed_content, when given, is what the index hash is computed from, so the
        served file fails the hash check.
        """
        fname = f"{name}.gro"
        url = f"https://remote.test/{asset_type}/{name}/{fname}"
        digest = hashlib.sha256(content if listed_content is None else listed_content).hexdigest()
        records = [record for record in self._index.get(asset_type, []) if record["name"] != name]
        records.append({"name": name, "remote": [{"fname": fname, "url": url, "hash": digest}]})
        self._index[asset_type] = records
        self.files[url] = content
        self.files[INDEX_URL] = yaml.safe_dump(self._index).encode()


@pytest.fixture
def fake_remote() -> FakeRemote:
    return FakeRemote()


def open_library(fake_remote: FakeRemote, path: Path) -> Library:
    """Build an Library the way the app does on start, served by fake_remote.

    The singleton is dropped first, so every call opens the library afresh, as a new
    session would.
    """
    if hasattr(Library, "_instance"):
        del Library._instance
    remote_index = Index("remote_index.yml", path, url=INDEX_URL, downloader=fake_remote)
    return Library(remote_index=remote_index, path=path)


def add_user_entry(library: Library, asset_type: str, name: str) -> dict:
    """Add an entry holding no files, as BaseAsset.save does, and return its record.

    The record's "ser_data" marks the entry as saved by the user. It replaces an entry
    of the same name, a downloaded one included, as saving with overwrite=True does.
    """
    library.add_entry(asset_type, name, [], {}, overwrite=True)
    ser_data_file = library.entry_dir(asset_type, name) / "ser_data.yaml"
    return {"name": name, "paths": [], "ser_data": str(ser_data_file.resolve())}


def bare_project(name: str) -> Project:
    """A project holding no files, with every part injected instead of loaded."""
    return Project(
        name=name,
        sample_model=SampleModel(
            name=f"{name}Model",
            buffer=Buffer(name=f"{name}Buffer", solvent=Solvent(name=f"{name}Solvent")),
        ),
        analysis=Analysis(
            name=f"{name}Analysis",
            equilibration=Equilibration(force_field=ForceField(name=f"{name}Field")),
        ),
    )


class TestIndex:
    def test_init_loads_changed_remote_index(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)
        fake_remote.publish("Lipid", "POPC", b"popc")

        index = Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)

        assert [record["name"] for record in index.get("Lipid")] == ["DOPC", "POPC"]

    def test_init_offline_keeps_previous_remote_index(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)
        fake_remote.files.clear()

        index = Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)

        assert [record["name"] for record in index.get("Lipid")] == ["DOPC"]

    @pytest.mark.parametrize(
        "body",
        [b"<!DOCTYPE html>\n<html>\n<title>Sign in</title>\n</html>\n", b"key: [unclosed\n"],
        ids=["html_page", "broken_yaml"],
    )
    def test_init_non_index_fetch_keeps_previous_remote_index(self, fake_remote, tmp_path, body):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)
        fake_remote.files[INDEX_URL] = body

        index = Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)

        assert [record["name"] for record in index.get("Lipid")] == ["DOPC"]

    def test_init_missing_file_gives_empty_index(self, tmp_path):
        index = Index("missing.yml", tmp_path)

        assert list(index.items()) == []

    def test_getitem_returns_records_of_type(self, tmp_path):
        index = Index("index.yml", tmp_path)
        index["Lipid"] = [{"name": "DOPC", "paths": []}]
        index["Ion"] = [{"name": "NAT", "paths": []}]

        result = index["Lipid"]

        assert result == [{"name": "DOPC", "paths": []}]

    def test_getitem_unknown_type_raises(self, tmp_path):
        index = Index("missing.yml", tmp_path)

        with pytest.raises(KeyError, match="The asset type Lipid is not found in the index"):
            index["Lipid"]

    def test_ensure_asset_cached_returns_local_record(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        index = Index("remote_index.yml", tmp_path, url=INDEX_URL, downloader=fake_remote)
        (remote_record,) = index.get("Lipid")
        asset_dir = tmp_path / "Lipid" / "POPC"

        local_record = index.ensure_asset_cached(asset_dir, remote_record)

        assert local_record == {"name": "POPC", "paths": [asset_dir / "POPC.gro"]}
        assert "remote" in remote_record


class TestLibraryInit:
    """Tests for Library.__init__."""

    def test_init_unwritable_path_raises(self, tmp_path):
        blocker = tmp_path / "blocker"
        blocker.write_text("", encoding="utf-8")
        remote_index = Index("remote.yml", tmp_path)
        local_index = Index("local.yml", tmp_path)
        if hasattr(Library, "_instance"):
            del Library._instance

        with pytest.raises(PermissionError, match="Could not create the library directory"):
            Library(remote_index, local_index, blocker / "LocalAssets")


class TestLibraryGetEntry:
    """Tests for Library.get_entry."""

    def test_get_entry_offline_raises_for_never_downloaded_asset(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)
        fake_remote.files.clear()

        with pytest.raises(OSError, match="POPC is listed in the remote index"):
            assets.get_entry("Lipid", "POPC")

    def test_get_entry_raises_for_asset_failing_hash_check(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"served", listed_content=b"listed")
        assets = open_library(fake_remote, tmp_path)

        with pytest.raises(OSError, match="POPC is listed in the remote index"):
            assets.get_entry("Lipid", "POPC")

    def test_get_entry_unknown_name_raises(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)
        add_user_entry(assets, "Lipid", "DOPC")

        with pytest.raises(LookupError, match="INVALID was not found"):
            assets.get_entry("Lipid", "INVALID")

    def test_get_entry_missing_record_file_drops_ser_data(self, offline_library, tmp_path):
        missing_record_file = tmp_path / "ser_data.yaml"
        offline_library.local_index["Lipid"] = [
            {
                "name": "CUSTOM",
                "paths": [str(tmp_path / "custom.gro")],
                "ser_data": str(missing_record_file),
            }
        ]

        result = offline_library.get_entry("Lipid", "CUSTOM")

        assert result == {"name": "CUSTOM", "paths": [str(tmp_path / "custom.gro")]}


class TestLibraryAddEntry:
    """Tests for Library.add_entry."""

    def test_add_entry_writes_record_to_local_index_file(self, offline_library, tmp_path):
        source = tmp_path / "custom.gro"

        offline_library.add_entry("Lipid", "CUSTOM", [source], {})

        entry_dir = offline_library.entry_dir("Lipid", "CUSTOM")
        index_path = offline_library.local_index.full_path
        assert Index(index_path.name, index_path.parent).get("Lipid") == [
            {
                "name": "CUSTOM",
                "paths": [str(source.resolve())],
                "ser_data": str((entry_dir / "ser_data.yaml").resolve()),
            }
        ]

    def test_add_entry_does_not_share_paths(self, offline_library, tmp_path):
        paths = []
        offline_library.add_entry("Lipid", "CUSTOM", paths, {})
        paths.append(tmp_path / "custom.gro")

        assert offline_library.find("Lipid", name="CUSTOM")["paths"] == []

    def test_add_entry_taken_name_raises_and_keeps_entry(self, offline_library):
        offline_library.add_entry("Lipid", "CUSTOM", [], {"name": "first"})

        with pytest.raises(FileExistsError, match="already registered under Lipid"):
            offline_library.add_entry("Lipid", "CUSTOM", [], {"name": "second"})

        assert offline_library.get_entry("Lipid", "CUSTOM")["ser_data"] == {"name": "first"}

    def test_add_entry_overwrite_replaces_entry(self, offline_library, tmp_path):
        offline_library.add_entry("Lipid", "CUSTOM", [], {"name": "first"})
        source = tmp_path / "custom.gro"

        offline_library.add_entry("Lipid", "CUSTOM", [source], {"name": "second"}, overwrite=True)

        record = offline_library.get_entry("Lipid", "CUSTOM")
        assert record["paths"] == [str(source.resolve())]
        assert record["ser_data"] == {"name": "second"}
        assert offline_library.available_assets == {"Lipid": ["CUSTOM"]}


class TestLibraryDeleteEntry:
    """Tests for Library.delete_entry."""

    def test_delete_entry_removes_record(self, offline_library):
        offline_library.add_entry("Lipid", "DOPC", [], {})
        offline_library.add_entry("Lipid", "POPC", [], {})

        offline_library.delete_entry("Lipid", "DOPC")

        index_path = offline_library.local_index.full_path
        records = Index(index_path.name, index_path.parent).get("Lipid")
        assert [record["name"] for record in records] == ["POPC"]

    def test_delete_entry_removes_entry_directory(self, offline_library):
        offline_library.add_entry("Lipid", "DOPC", [], {})

        offline_library.delete_entry("Lipid", "DOPC")

        assert not offline_library.entry_dir("Lipid", "DOPC").exists()

    def test_delete_entry_unknown_name_raises(self, offline_library):
        offline_library.add_entry("Lipid", "DOPC", [], {})

        with pytest.raises(LookupError, match="INVALID was not found"):
            offline_library.delete_entry("Lipid", "INVALID")

    def test_delete_entry_unknown_name_with_directory_raises(self, offline_library):
        """A directory left by a failed save does not make its name an entry.

        Only a name one of the indexes lists can be deleted, so the files stay where
        they are.
        """
        leftover = offline_library.entry_dir("Lipid", "CUSTOM") / "custom.itp"
        leftover.parent.mkdir(parents=True)
        leftover.write_text("custom")

        with pytest.raises(LookupError, match="CUSTOM was not found"):
            offline_library.delete_entry("Lipid", "CUSTOM")

        assert leftover.is_file()

    def test_delete_entry_removes_directory_of_remote_only_entry(self, offline_library):
        """An interrupted download leaves files in the entry directory but no local record."""
        offline_library.remote_index["Lipid"] = [{"name": "POPC", "remote": []}]
        leftover = offline_library.entry_dir("Lipid", "POPC") / "POPC.gro"
        leftover.parent.mkdir(parents=True)
        leftover.write_text("popc")

        offline_library.delete_entry("Lipid", "POPC")

        assert not offline_library.entry_dir("Lipid", "POPC").exists()

    def test_delete_entry_repeated_on_remote_only_entry_returns_none(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)
        fake_remote.files.clear()
        assets.sync(all_remote=True)
        assets.delete_entry("Lipid", "POPC")

        result = assets.delete_entry("Lipid", "POPC")

        assert result is None


class TestLibrarySync:
    """Tests for Library.sync."""

    def test_sync_updates_downloaded_asset_changed_on_remote(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"old")
        downloaded = open_library(fake_remote, tmp_path).find("Lipid", name="DOPC")
        fake_remote.publish("Lipid", "DOPC", b"new")

        open_library(fake_remote, tmp_path).sync()

        assert Path(downloaded["paths"][0]).read_bytes() == b"new"

    def test_sync_downloads_missing_file_of_downloaded_asset(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"remote")
        assets = open_library(fake_remote, tmp_path)
        file_path = Path(assets.find("Lipid", name="DOPC")["paths"][0])
        file_path.unlink()

        assets.sync()

        assert file_path.read_bytes() == b"remote"

    def test_sync_keeps_user_saved_asset_replacing_download(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"old")
        assets = open_library(fake_remote, tmp_path)
        assets.find("Lipid", name="DOPC")
        user_asset = add_user_entry(assets, "Lipid", "DOPC")
        fake_remote.publish("Lipid", "DOPC", b"new")

        open_library(fake_remote, tmp_path).sync()

        assert open_library(fake_remote, tmp_path).find("Lipid", name="DOPC") == user_asset

    def test_sync_skips_never_downloaded_asset(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"remote")

        assets = open_library(fake_remote, tmp_path)
        assets.sync()

        assert assets.local_index.get("Lipid") == []

    def test_sync_all_remote_downloads_never_downloaded_asset(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"remote")

        assets = open_library(fake_remote, tmp_path)
        assets.sync(all_remote=True)

        (record,) = assets.local_index.get("Lipid")
        assert Path(record["paths"][0]).read_bytes() == b"remote"

    def test_sync_all_remote_keeps_user_saved_asset_never_downloaded(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"remote")
        assets = open_library(fake_remote, tmp_path)
        user_asset = add_user_entry(assets, "Lipid", "POPC")

        assets.sync(all_remote=True)

        assert assets.local_index.get("Lipid") == [user_asset]

    def test_sync_force_replaces_user_saved_asset_with_download(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"old")
        assets = open_library(fake_remote, tmp_path)
        assets.find("Lipid", name="DOPC")
        add_user_entry(assets, "Lipid", "DOPC")
        fake_remote.publish("Lipid", "DOPC", b"new")

        open_library(fake_remote, tmp_path).sync(force=True)

        record = open_library(fake_remote, tmp_path).find("Lipid", name="DOPC")
        assert "ser_data" not in record
        assert Path(record["paths"][0]).read_bytes() == b"new"

    def test_sync_force_replaces_user_saved_asset_never_downloaded(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"remote")
        assets = open_library(fake_remote, tmp_path)
        add_user_entry(assets, "Lipid", "POPC")

        assets.sync(force=True)

        (record,) = assets.local_index.get("Lipid")
        assert "ser_data" not in record
        assert Path(record["paths"][0]).read_bytes() == b"remote"

    def test_sync_all_remote_skips_asset_failing_hash_check(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"served", listed_content=b"listed")

        assets = open_library(fake_remote, tmp_path)
        assets.sync(all_remote=True)

        assert assets.local_index.get("Lipid") == []

    def test_sync_force_keeps_user_saved_asset_when_remote_fails_hash_check(
        self, fake_remote, tmp_path
    ):
        fake_remote.publish("Lipid", "POPC", b"served", listed_content=b"listed")
        assets = open_library(fake_remote, tmp_path)
        user_asset = add_user_entry(assets, "Lipid", "POPC")

        assets.sync(all_remote=True, force=True)

        assert assets.local_index.get("Lipid") == [user_asset]


class TestLibraryAvailableAssets:
    """Tests for Library.available_assets."""

    def test_available_assets(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        fake_remote.publish("Lipid", "POPC", b"popc")
        fake_remote.publish("Ion", "NAT", b"nat")
        assets = open_library(fake_remote, tmp_path)
        add_user_entry(assets, "Lipid", "CUSTOM")
        add_user_entry(assets, "Lipid", "DOPC")

        result = assets.available_assets

        assert result == {"Lipid": ["CUSTOM", "DOPC", "POPC"], "Ion": ["NAT"]}


@pytest.mark.usefixtures("fresh_file_manager")
class TestLibraryAvailableExamples:
    """Tests for Library.available_examples.

    An example is a directory in Examples/ holding a record, so each case writes the
    records by hand. The file manager singleton is torn down and rebuilt around every
    test, with its app directory at tmp_path / "app".
    """

    def test_examples_are_listed_by_name(self, tmp_path: Path):
        """The examples come in name order, whatever order the directory lists them in.

        They are created in an order that is neither sorted nor reversed, so a file
        system listing entries as they were created, or the other way round, can't
        give this order by itself.
        """
        examples_dir = tmp_path / "app" / "Examples"
        for name in ("Micelle", "Bilayer", "Vesicle"):
            (examples_dir / name).mkdir(parents=True)
            (examples_dir / name / "ser_data.yaml").write_text("", encoding="utf-8")

        listing = Library().available_examples

        assert listing == (
            examples_dir / "Bilayer", examples_dir / "Micelle", examples_dir / "Vesicle"
        )

    def test_entries_without_a_record_are_not_listed(self, tmp_path: Path):
        """Only a directory holding a record is an example; anything else in Examples/ is not."""
        examples_dir = tmp_path / "app" / "Examples"
        (examples_dir / "Bilayer").mkdir(parents=True)
        (examples_dir / "Bilayer" / "ser_data.yaml").write_text("", encoding="utf-8")
        (examples_dir / "Unfinished").mkdir()
        (examples_dir / "README.md").write_text("", encoding="utf-8")

        listing = Library().available_examples

        assert listing == (examples_dir / "Bilayer",)

    def test_missing_examples_directory_gives_no_examples(self):
        """An app directory without Examples/ has no examples, rather than an error."""
        listing = Library().available_examples

        assert listing == ()


@pytest.mark.usefixtures("fresh_file_manager")
class TestLibraryAvailableProjects:
    """Tests for Library.available_projects.

    The listing is made of saved projects, so each case is set up by saving them. The
    file manager singleton is torn down and rebuilt around every test.
    """

    def test_projects_are_listed_newest_first(self, tmp_path: Path):
        """A project is listed with its save time, the most recently saved one first.

        The record times are set by hand and against the order the saves happened in,
        so the listing can only come out this way by reading them.
        """
        first_dir = tmp_path / "first"
        second_dir = tmp_path / "second"
        bare_project("First").save_as(first_dir)
        bare_project("Second").save_as(second_dir)
        recent = datetime(2020, 1, 1, tzinfo=UTC)
        older = datetime(2010, 1, 1, tzinfo=UTC)
        os.utime(first_dir / "ser_data.yaml", (recent.timestamp(), recent.timestamp()))
        os.utime(second_dir / "ser_data.yaml", (older.timestamp(), older.timestamp()))

        listing = Library().available_projects

        assert listing == ((first_dir.resolve(), recent), (second_dir.resolve(), older))

    def test_a_project_whose_dir_is_gone_is_not_listed(self, tmp_path: Path):
        """A directory removed from outside leaves the listing on the next read.

        The index holds the directory a project was saved into, so its entry stays
        behind when the directory goes. Such an entry is skipped on every read, and
        the next write of the index drops it for good.
        """
        project_dir = tmp_path / "gone"
        bare_project("Gone").save_as(project_dir)
        assert project_dir.resolve() in [path for path, _ in Library().available_projects]

        shutil.rmtree(project_dir)

        assert Library().available_projects == ()


@pytest.mark.usefixtures("fresh_file_manager")
class TestLibraryCleanTemp:
    """Tests for Library.clean_temp.

    The file manager singleton is torn down and rebuilt around every test, with its
    Temp directory at tmp_path / "app" / "Temp". Assets are put onto files there with
    fork_files_to_asset_dir, as they are when their files are to be edited in place.
    """

    def test_temp_is_emptied(self, tmp_path: Path):
        """Working directories left from an earlier session go, and Temp stays."""
        temp_dir = tmp_path / "app" / "Temp"
        stale = temp_dir / "Solvent" / "Water-0123456789ab" / "water.itp"
        stale.parent.mkdir(parents=True)
        stale.write_text("from an earlier session", encoding="utf-8")

        Library().clean_temp()

        assert list(temp_dir.iterdir()) == []

    def test_refused_while_an_asset_holds_files_in_temp(self, tmp_path: Path):
        """An asset of this session working on a file in Temp stops the call, and keeps it."""
        source = tmp_path / "water.itp"
        source.write_text("water topology", encoding="utf-8")
        solvent = Solvent(name="Water", paths=[source])
        solvent.fork_files_to_asset_dir()
        (held,) = solvent.paths

        with pytest.raises(ValueError, match="in use by this session"):
            Library().clean_temp()

        assert held.is_file()

    def test_force_drops_the_paths_under_temp(self, tmp_path: Path):
        """With force, an asset loses its files in Temp and keeps the ones it holds elsewhere."""
        source = tmp_path / "water.itp"
        source.write_text("water topology", encoding="utf-8")
        solvent = Solvent(name="Water", paths=[source])
        solvent.fork_files_to_asset_dir()
        solvent.paths = [*solvent.paths, source]

        Library().clean_temp(force=True)

        assert solvent.paths == (source,)


@pytest.mark.usefixtures("fresh_file_manager")
class TestLibraryIndexProject:
    """Tests for Library.index_project.

    available_projects lists every project in the default projects directory whether
    it is indexed or not, so the projects here lie outside it, where only the index
    can make them show up. A project directory is one holding a record, written by
    hand.
    """

    def test_indexed_directory_is_listed(self, tmp_path: Path):
        project_dir = tmp_path / "elsewhere"
        project_dir.mkdir()
        (project_dir / "ser_data.yaml").write_text("", encoding="utf-8")

        Library().index_project(project_dir)

        assert [path for path, _ in Library().available_projects] == [project_dir]

    def test_replaced_directory_leaves_the_listing_but_not_the_disk(self, tmp_path: Path):
        old_dir = tmp_path / "old"
        new_dir = tmp_path / "new"
        for project_dir in (old_dir, new_dir):
            project_dir.mkdir()
            (project_dir / "ser_data.yaml").write_text("", encoding="utf-8")
        Library().index_project(old_dir)

        Library().index_project(new_dir, replaces=old_dir)

        assert [path for path, _ in Library().available_projects] == [new_dir]
        assert (old_dir / "ser_data.yaml").is_file()

    def test_directory_indexed_twice_is_listed_once(self, tmp_path: Path):
        project_dir = tmp_path / "elsewhere"
        project_dir.mkdir()
        (project_dir / "ser_data.yaml").write_text("", encoding="utf-8")
        Library().index_project(project_dir)

        Library().index_project(project_dir)

        assert [path for path, _ in Library().available_projects] == [project_dir]

    def test_path_is_resolved_before_it_is_recorded(self, tmp_path: Path):
        project_dir = tmp_path / "elsewhere"
        project_dir.mkdir()
        (project_dir / "ser_data.yaml").write_text("", encoding="utf-8")
        (tmp_path / "detour").mkdir()

        Library().index_project(tmp_path / "detour" / ".." / "elsewhere")

        assert [path for path, _ in Library().available_projects] == [project_dir]


@pytest.mark.usefixtures("fresh_file_manager")
class TestLibraryDeleteProject:
    """Tests for Library.delete_project.

    A project saved in an earlier session is written by hand: a directory in the
    default projects directory holding a record. Projects of this session are built
    and saved in the test, so the session knows they live in their directories.
    """

    def test_project_directory_is_deleted(self, tmp_path: Path):
        project_dir = tmp_path / "app" / "Projects" / "Earlier"
        project_dir.mkdir()
        (project_dir / "ser_data.yaml").write_text("", encoding="utf-8")

        Library().delete_project(project_dir)

        assert not project_dir.exists()

    def test_directory_that_is_not_a_project_is_refused(self, tmp_path: Path):
        data_dir = tmp_path / "data"
        data_dir.mkdir()
        (data_dir / "trajectory.xtc").write_text("simulation output", encoding="utf-8")

        with pytest.raises(ValueError, match="was not found"):
            Library().delete_project(data_dir)

        assert (data_dir / "trajectory.xtc").is_file()

    def test_project_of_this_session_is_refused(self, tmp_path: Path):
        project_dir = tmp_path / "current"
        bare_project("Current").save_as(project_dir)

        with pytest.raises(ValueError, match="in use by this session"):
            Library().delete_project(project_dir)

        assert (project_dir / "ser_data.yaml").is_file()

    def test_force_leaves_project_of_this_session_without_directory(self, tmp_path: Path):
        project = bare_project("Current")
        project_dir = tmp_path / "current"
        project.save_as(project_dir)

        Library().delete_project(project_dir, force=True)

        assert not project_dir.exists()
        with pytest.raises(LookupError, match="has no directory"):
            _ = project.path


class TestLibraryFindAll:
    """Tests for Library.find_all."""

    def test_find_all_no_kwargs(self, offline_library):
        with pytest.raises(ValueError, match="At least one search term is required"):
            offline_library.find_all("Lipid")

    def test_find_all_with_match(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)
        local_asset = add_user_entry(assets, "Lipid", "DOPC")
        add_user_entry(assets, "Lipid", "CUSTOM")
        fake_remote.files.clear()

        result = assets.find_all("Lipid", name="DOPC")

        assert result == [local_asset]

    def test_find_all_downloads_remote_only_match(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)

        (result,) = assets.find_all("Lipid", name="POPC")

        assert Path(result["paths"][0]).read_bytes() == b"popc"
        assert assets.local_index.get("Lipid") == [result]

    def test_find_all_leaves_out_match_failing_hash_check(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"served", listed_content=b"listed")
        assets = open_library(fake_remote, tmp_path)

        result = assets.find_all("Lipid", name="POPC")

        assert result == []
        assert assets.local_index.get("Lipid") == []

    def test_find_all_without_download_returns_remote_records(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)

        (result,) = assets.find_all("Lipid", name="POPC", download=False)

        assert "remote" in result
        assert assets.local_index.get("Lipid") == []


class TestLibraryFind:
    """Tests for Library.find."""

    def test_find_no_kwargs(self, offline_library):
        with pytest.raises(ValueError, match="At least one search term is required"):
            offline_library.find("Lipid")

    def test_find_with_match(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        assets = open_library(fake_remote, tmp_path)
        local_asset = add_user_entry(assets, "Lipid", "DOPC")
        fake_remote.files.clear()

        result = assets.find("Lipid", name="DOPC")

        assert result == local_asset

    def test_find_without_download_returns_remote_record(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)

        result = assets.find("Lipid", name="POPC", download=False)

        assert "remote" in result
        assert assets.local_index.get("Lipid") == []

    def test_find_downloads_missing_file_of_downloaded_asset(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "DOPC", b"dopc")
        assets = open_library(fake_remote, tmp_path)
        file_path = Path(assets.find("Lipid", name="DOPC")["paths"][0])
        file_path.unlink()

        result = assets.find("Lipid", name="DOPC")

        assert result["paths"] == [str(file_path)]
        assert file_path.read_bytes() == b"dopc"

    def test_find_returns_record_with_missing_files_not_on_remote(
        self, offline_library, tmp_path
    ):
        record = {"name": "DOPC", "paths": [str(tmp_path / "DOPC.gro")]}
        offline_library.local_index["Lipid"] = [record]

        result = offline_library.find("Lipid", name="DOPC")

        assert result == record

    def test_find_no_match(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"popc")
        assets = open_library(fake_remote, tmp_path)
        add_user_entry(assets, "Lipid", "DOPC")

        result = assets.find("Lipid", name="INVALID")

        assert result == {}

    def test_find_offline_returns_empty_for_never_downloaded_asset(self, fake_remote, tmp_path):
        fake_remote.publish("Lipid", "POPC", b"remote")
        assets = open_library(fake_remote, tmp_path)
        fake_remote.files.clear()

        result = assets.find("Lipid", name="POPC")

        assert result == {}
