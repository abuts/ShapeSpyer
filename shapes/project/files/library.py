"""The library: what the application keeps on disk, as its user sees it.

``Index`` reads, writes and fetches an index of asset records and caches their files.
``Library`` joins a remote and a local ``Index`` to find, download, record and delete
assets; it also lists and deletes saved projects, lists examples and cleans Temp.

Examples
--------
Read a local index, or fetch a remote one first, and save a change:

>>> idx = Index("assets.yml", "/var/cache/myapp")
>>> idx = Index("assets.yml", "/tmp", url="https://example.com/assets.yml")
>>> idx["Lipid"] = [record1, record2]
>>> idx.save()

Cache the files of a remote asset record locally:

>>> cached = idx.ensure_asset_cached(Path("/tmp/assets"), asset_record)
"""

import logging
from _collections_abc import dict_items
from collections.abc import Callable, Iterable, Mapping
from copy import deepcopy
from datetime import datetime
from operator import itemgetter
from pathlib import Path
from typing import Any, Self, TypeAlias

import pooch
import yaml
from requests.exceptions import RequestException

from shapes.project.files.manager import AppFileManager
from shapes.project.files.records import (
    SER_DATA_FILE_NAME,
    last_saved,
    read_ser_data,
    write_ser_data,
)

logger = logging.getLogger("__main__")


AssetRecord: TypeAlias = dict[str, Any]

PROJECT_INDEX_FILE_NAME = "proj_index.yml"


class Index:
    """On-disk and in-memory index of asset records.

    Each asset type, the name of its class, maps to a list of records, each with a
    ``name`` and either the ``url``, ``fname`` and ``hash`` of every remote file
    under ``remote`` or the local files under ``paths``. A YAML file holds it.
    """

    def __init__(
        self,
        file_name: str | Path,
        path: str | Path,
        url: str | None = None,
        downloader: Callable[..., Any] | None = None,
    ) -> None:
        """Read the index file, fetching it from *url* first when one is given.

        With *url*, the download replaces the file unless it fails or is not an index,
        such as a captive portal's HTML page; the earlier copy is then read. A missing
        file leaves the index empty. Each fallback logs a warning.

        Parameters
        ----------
        file_name : str | Path
            Filename of the YAML index file.
        path : str | Path
            Directory where the index file is stored; created if missing when *url* is
            given.
        url : str | None, default=None
            Remote URL of an index file; when provided the file is fetched and cached
            locally before reading.
        downloader : Callable[..., Any] | None, default=None
            Pooch downloader used for the index file and the asset files. None takes
            ``pooch.HTTPDownloader``.

        Raises
        ------
        ValueError
            If the existing index file is not valid YAML.
        TypeError
            If the existing index file holds a non-mapping value.
        """
        self._index: dict[str, list[AssetRecord]] = {}
        self._downloader: Callable[..., Any] = (
            downloader if downloader is not None else pooch.HTTPDownloader()
        )

        self.full_path = Path(path) / file_name
        self.full_path = self.full_path.resolve()
        if url is not None:
            self.full_path.parent.mkdir(parents=True, exist_ok=True)
            download_path = self.full_path.with_name(self.full_path.name + ".part")
            try:
                self._downloader(url, str(download_path), None)
            except RequestException:
                download_path.unlink(missing_ok=True)
                logger.warning("Remote assets index could not be fetched, using local index")
            else:
                if self._is_index_file(download_path):
                    download_path.replace(self.full_path)
                else:
                    download_path.unlink()
                    logger.warning(
                        f"The file fetched from {url} is not an assets index, using local index"
                    )

        try:
            with self.full_path.open("r", encoding="utf-8") as fstream:
                index = yaml.safe_load(fstream)
        except FileNotFoundError:
            logger.warning(f"Index file {self.full_path} not found, using empty index")
        except (yaml.YAMLError, UnicodeDecodeError) as err:
            err_msg = f"Index file {self.full_path} is not valid YAML"
            raise ValueError(err_msg) from err
        else:
            if index is not None:
                if not isinstance(index, dict):
                    err_msg = (
                        f"Index file {self.full_path} holds a {type(index).__name__},"
                        " a mapping is expected"
                    )
                    raise TypeError(err_msg)
                self._index = index

    @staticmethod
    def _is_index_file(path: Path) -> bool:
        """Tell whether a file holds an asset index.

        An index maps each asset type to a list of records, each a dict with a str
        ``name``. An empty file, one that is not UTF-8 YAML, or YAML of any other shape,
        such as the HTML page of a captive portal, does not hold one.

        Parameters
        ----------
        path : Path
            The file to check.

        Returns
        -------
        bool
            True if the file holds an index.
        """
        try:
            with path.open("r", encoding="utf-8") as fstream:
                index = yaml.safe_load(fstream)
        except (yaml.YAMLError, UnicodeDecodeError):
            return False
        return isinstance(index, dict) and all(
            isinstance(records, list)
            and all(
                isinstance(record, dict) and isinstance(record.get("name"), str)
                for record in records
            )
            for records in index.values()
        )

    def __getitem__(self, name: str) -> list[AssetRecord]:
        """Get a list of asset records for the given asset type name.

        Parameters
        ----------
        name : str
            The name of the asset type.

        Returns
        -------
        list[AssetRecord]
            A list of asset records matching the given type name.

        Raises
        ------
        KeyError
            If the asset type is not found in the index.
        """
        try:
            records = self._index[name]
        except KeyError as ke:
            err_msg = f"The asset type {name} is not found in the index."
            raise KeyError(err_msg) from ke
        return records

    def __setitem__(self, name: str, value: list[AssetRecord]) -> None:
        """Set a list of asset records for the given asset type name.

        Parameters
        ----------
        name : str
            The name of the asset type.
        value : list[AssetRecord]
            A list of asset records matching the given type name.
        """
        self._index[name] = value

    def get(
        self, name: str, default: list[AssetRecord] | None = None
    ) -> list[AssetRecord]:
        """Get the records of an asset type, or a fallback if the type is absent.

        The stored list itself is returned, not a copy, so changing it changes the index.

        Parameters
        ----------
        name : str
            The name of the asset type.
        default : list[AssetRecord] | None, default=None
            Returned when the type is absent; None stands for a new empty list.

        Returns
        -------
        list[AssetRecord]
            The records stored for the type, or the fallback.
        """
        if default is None:
            default = []
        return self._index.get(name, default)

    def items(self) -> dict_items:
        """Pair each asset type with its records.

        Returns
        -------
        dict_items
            A live view of the asset types and their lists of records.
        """
        return self._index.items()

    def save(self) -> None:
        """Write the index to its YAML file, overwriting any existing content."""
        with self.full_path.open("w", encoding="utf-8") as fstream:
            yaml.safe_dump(self._index, fstream)

    def ensure_asset_cached(self, asset_dir: Path, asset: AssetRecord) -> AssetRecord:
        """Ensure the files of a remote asset record are cached in a directory.

        Each file under ``remote`` is kept if it matches its ``hash``, else downloaded
        again; a download that does not match either leaves the cached file untouched
        and makes pooch raise ``ValueError``.

        Parameters
        ----------
        asset_dir : Path
            Directory the files are cached in.
        asset : AssetRecord
            A remote asset record, whose ``remote`` list gives each file's ``url``,
            ``hash`` and ``fname``.

        Returns
        -------
        AssetRecord
            A copy of the record, its ``remote`` replaced by the cached ``paths``.
        Raises
        ------
        ValueError
            If a remote ``fname`` is absolute or escapes *asset_dir*.
        """
        new_paths: list[Path] = []
        resolved_dir = asset_dir.resolve()
        for path in asset["remote"]:
            fname = Path(path["fname"])
            if fname.is_absolute() or not (resolved_dir / fname).resolve().is_relative_to(
                resolved_dir
            ):
                err_msg = f"Remote asset filename {path['fname']!r} escapes {asset_dir}"
                raise ValueError(err_msg)
            pooch.retrieve(
                url=path["url"],
                known_hash=path["hash"],
                fname=path["fname"],
                path=asset_dir,
                downloader=self._downloader,
            )
            new_paths.append(asset_dir / fname)

        new_local_item = deepcopy(asset)
        del new_local_item["remote"]
        new_local_item["paths"] = new_paths
        return new_local_item


class Library:
    """Manage and query what the application keeps on disk: assets and projects.

    A singleton over two ``Index`` instances: ``remote_index``, what is available
    remotely, and ``local_index``, what was downloaded or saved by the user. An
    entry is an asset either one lists, with its files in its entry directory.
    """

    def __init__(
        self,
        remote_index: Index | None = None,
        local_index: Index | None = None,
        path: str | Path | None = None,
    ) -> None:
        """Initialize the library in its directory, with its two indexes, once.

        Each index not given is read from the library directory, created if missing: the
        remote one fetched first from the config's ``index_url``, then all remote assets
        downloaded, the local one saved so its file exists. Later calls return at once
        and ignore their arguments.

        Parameters
        ----------
        remote_index : Index | None, default=None
            Remote index to use instead of fetching one; nothing is synced then.
        local_index : Index | None, default=None
            Local index to use instead of the one in the library directory.
        path : str | Path | None, default=None
            Library directory, holding the index files and the downloaded assets. None
            takes ``LocalAssets/`` in the file manager's ``app_path``.

        Raises
        ------
        PermissionError
            If the library directory cannot be created.
        """
        if hasattr(self, "_initialized") and self._initialized:
            return

        if path is not None:
            self.path = Path(path)
        else:
            self.path = AppFileManager().app_path / "LocalAssets"
        try:
            self.path.mkdir(parents=True, exist_ok=True)
        except OSError as err:
            err_msg = (
                f"Could not create the library directory {self.path}. Set a writable"
                " app_path with Config and save it."
            )
            raise PermissionError(err_msg) from err

        if remote_index is not None:
            self.remote_index: Index = remote_index
        else:
            self.remote_index = Index(
                file_name="remote_index.yml",
                path=self.path,
                url=AppFileManager().config.index_url,
            )

        if local_index is not None:
            self.local_index: Index = local_index
        else:
            self.local_index = Index(file_name="local_index.yml", path=self.path)
            self.local_index.save()

        if remote_index is None:
            self.sync(all_remote=True)

        self._initialized = True

    def __new__(cls, *args: Any, **kwargs: Any) -> Self:
        """Return the one instance of the class, creating it on the first call.

        Parameters
        ----------
        *args : Any
            Ignored here; they are the arguments of ``__init__``.
        **kwargs : Any
            Ignored here; they are the arguments of ``__init__``.

        Returns
        -------
        Self
            The single Library instance.
        """
        if not hasattr(cls, "_instance"):
            cls._instance = super().__new__(cls)
        del args
        del kwargs
        return cls._instance

    def entry_dir(self, asset_type: str, name: str) -> Path:
        """Compose the directory of a library entry, whether or not it exists.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        name : str
            The name of the asset.

        Returns
        -------
        Path
            ``<asset_type>/<name>/`` in the library directory.

        Raises
        ------
        ValueError
            If *asset_type* or *name* traverses outside the library directory.
        """
        base = self.path.resolve()
        target = (base / asset_type / name).resolve()
        if Path(asset_type).is_absolute() or Path(name).is_absolute() or not target.is_relative_to(
            base
        ):
            err_msg = f"Invalid library entry path for {asset_type!r} / {name!r}"
            raise ValueError(err_msg)
        return self.path / asset_type / name

    def has_entry(self, asset_type: str, name: str) -> bool:
        """Tell whether a name is taken in the library.

        Both indexes are searched without fetching anything, so a remote entry not
        downloaded yet counts.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        name : str
            The name to look up.

        Returns
        -------
        bool
            True if either index lists an entry of this type and name.
        """
        return bool(self.find(asset_type, download=False, name=name))

    def get_entry(self, asset_type: str, name: str) -> AssetRecord:
        """Look up an entry, fetching it from the remote if needed.

        The local index is searched first, then the remote one, downloading a remote
        entry and registering it locally. A ``ser_data.yaml`` the entry points to is
        read in, with the directory it lies in for its relative paths.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        name : str
            The name of the entry.

        Returns
        -------
        AssetRecord
            A copy of the index record. If its record file exists, ``ser_data`` holds
            the loaded record and ``ser_root`` the directory holding it; if the file is
            missing, an error is logged and ``ser_data`` is dropped, leaving at least
            ``name`` and ``paths``.

        Raises
        ------
        LookupError
            If neither index lists the entry.
        OSError
            If the remote index lists the entry, but its files could not be downloaded or
            did not match their hash.
        """
        meta_data = self.find(asset_type, name=name)
        if not meta_data:
            if self.has_entry(asset_type, name):
                err_msg = (
                    f"Asset with the name {name} is listed in the remote index, but its files"
                    " could not be downloaded or did not match their hash. The logged warning"
                    " gives the cause."
                )
                raise OSError(err_msg)
            err_msg = f"Asset with the name {name} was not found in the asset library."
            raise LookupError(err_msg)
        asset_data = deepcopy(meta_data)

        if "ser_data" in asset_data:
            path = Path(asset_data["ser_data"])
            if path.is_file():
                asset_data["ser_data"] = read_ser_data(path)
                asset_data["ser_root"] = path.parent
            else:
                err_msg = f"Could not find serialized {asset_type} {name} data file."
                logger.error(err_msg)
                del asset_data["ser_data"]

        return asset_data

    def add_entry(
        self,
        asset_type: str,
        name: str,
        paths: Iterable[Path],
        ser_data: Mapping[str, Any],
        *,
        overwrite: bool = False,
    ) -> None:
        """Record an entry saved by the user in the library.

        *ser_data* is written as ``ser_data.yaml`` into the entry directory, created if
        missing, and ``local_index`` records it with *paths*, which may be empty. No
        files are copied here: ``BaseAsset.save`` forks them there first.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        name : str
            The name of the entry.
        paths : Iterable[Path]
            The files the entry holds.
        ser_data : Mapping[str, Any]
            Full serialized state of the asset, as produced by ``to_dict()``.
        overwrite : bool, default=False
            Replace an entry of the same name.

        Raises
        ------
        FileExistsError
            If the name is taken in the library, by a local or a remote entry alike,
            and *overwrite* is False. Raised before anything is written, so the entry
            already there keeps its record.
        """
        if not overwrite and self.has_entry(asset_type, name):
            err_msg = (
                f"An asset named {name} is already registered under {asset_type}."
                " Pass overwrite=True to replace it."
            )
            raise FileExistsError(err_msg)

        entry_dir = self.entry_dir(asset_type, name)
        entry_dir.mkdir(exist_ok=True, parents=True)
        write_ser_data(entry_dir, ser_data)

        record = {
            "name": name,
            "paths": list(paths),
            "ser_data": entry_dir / SER_DATA_FILE_NAME,
        }

        self._add_local_record(asset_type, record)

    def _add_local_record(self, asset_type: str, record: AssetRecord) -> None:
        """Add a record to ``local_index``, replacing any of the same name.

        The record's ``paths`` and ``ser_data`` become absolute path strings in place,
        changing the caller's dict too. The new record goes last and ``local_index`` is
        saved. Callers decide whether a record of the same name may be replaced.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        record : AssetRecord
            The record to add; it must have a ``name``.
        """
        records = [
            item for item in self.local_index.get(asset_type) if item["name"] != record["name"]
        ]

        if "paths" in record:
            record["paths"] = [str(Path(path).resolve()) for path in record["paths"]]

        if "ser_data" in record:
            record["ser_data"] = str(Path(record["ser_data"]).resolve())

        records.append(record)
        self.local_index[asset_type] = records
        self.local_index.save()

    def delete_entry(self, asset_type: str, name: str, *, force: bool = False) -> None:
        """Delete what the library stores for an entry.

        Its entry directory goes, and its record leaves ``local_index``; a remote-only
        entry with no directory is left alone with a warning. While assets of this
        session hold files there, the deletion is refused unless *force* is set.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        name : str
            The name of the entry to delete.
        force : bool, default=False
            Delete the entry even though assets of this session hold its files,
            leaving them without those files.

        Raises
        ------
        LookupError
            If neither index lists the entry, even if a directory is left under its name.
        """
        meta_data = self.find(asset_type, name=name, download=False)
        if not meta_data:
            err_msg = f"Asset with the name {name} was not found."
            raise LookupError(err_msg)
        entry_dir = self.entry_dir(asset_type, name)
        if "paths" not in meta_data and not entry_dir.exists():
            logger.warning(f"Asset {name} is not stored locally, nothing to delete.")
            return

        AppFileManager().delete_dir(entry_dir, force=force)
        self._remove_local_record(asset_type, name)

    def _remove_local_record(self, asset_type: str, name: str) -> None:
        """Remove a record from ``local_index``; the files it names stay on disk.

        ``local_index`` is saved either way. If no record has the name, none is removed,
        but the asset type gets an empty entry if it had none.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        name : str
            The name of the record to remove.
        """
        records = [item for item in self.local_index.get(asset_type) if item["name"] != name]
        self.local_index[asset_type] = records
        self.local_index.save()

    @property
    def available_assets(self) -> dict[str, list[str]]:
        """The names of every asset available, local or remote, by asset type.

        Local names come first, in ``local_index`` order; remote names not held locally
        are appended after them, even if not cached yet. Nothing is downloaded.

        Returns
        -------
        dict[str, list[str]]
            Each asset type mapped to its asset names, a remote name held locally too
            listed once.
        """
        joint_index = {}

        for key, vals in self.local_index.items():
            joint_index[key] = [item["name"] for item in vals]

        for key, vals in self.remote_index.items():
            joined_names = joint_index.get(key, [])
            remote_items = [
                item["name"] for item in vals if item["name"] not in joined_names
            ]
            joined_names += remote_items
            joint_index[key] = joined_names

        return joint_index

    @property
    def available_examples(self) -> tuple[Path, ...]:
        """The directories of the example projects.

        An example is a prefilled project shipped in ``Examples/`` in the file manager's
        ``app_path``, a directory holding a record. It stays out of the project index,
        and loading it gives a new project of the user's own.

        Returns
        -------
        tuple[Path, ...]
            The directories, resolved, in the order of their names; none when there is
            no ``Examples/``.
        """
        examples_dir = AppFileManager().app_path / "Examples"
        if not examples_dir.is_dir():
            return ()
        return tuple(
            item.resolve()
            for item in sorted(examples_dir.iterdir())
            if (item / SER_DATA_FILE_NAME).is_file()
        )

    @property
    def available_projects(self) -> tuple[tuple[Path, datetime], ...]:
        """The directories of all saved projects, each with its last save time.

        A project is available when it was saved: its directory is in the index file,
        or it lies in the default projects directory and holds a record. Projects that
        were never saved are not listed, having no directory of their own yet.

        Returns
        -------
        tuple[tuple[Path, datetime], ...]
            One resolved directory and its save time per project, most recently saved
            first. A directory that holds no record is left out, whether it was indexed
            or found in the default projects directory.
        """
        project_dirs = [Path(item).resolve() for item in self._read_project_index()]

        projects_path = AppFileManager().projects_path
        if projects_path.is_dir():
            for item in sorted(projects_path.iterdir()):
                resolved = item.resolve()
                if resolved not in project_dirs:
                    project_dirs.append(resolved)

        saved_times = ((item, last_saved(item)) for item in project_dirs)
        projects = [(item, saved) for item, saved in saved_times if saved is not None]
        projects.sort(key=itemgetter(1), reverse=True)
        return tuple(projects)

    @staticmethod
    def clean_temp(*, force: bool = False) -> None:
        """Delete the Temp directory and start it afresh.

        Temp holds the working directories of assets bound to no project, and may bloat.
        While assets of this session hold files there, the call is refused unless
        *force* is set; other sessions go unseen.

        Parameters
        ----------
        force : bool, default=False
            Delete Temp even though assets of this session hold files in it; they drop
            those paths and fall back to fresh working directories.
        """
        manager = AppFileManager()
        manager.delete_dir(manager.temp_path, force=force)
        manager.temp_path.mkdir()

    def index_project(self, path: Path, replaces: Path | None = None) -> None:
        """Record a project directory in the project index.

        Only the index changes, nothing on disk. *replaces* is dropped and *path* goes
        last, so the index holds one entry per project, most recently saved last.

        Parameters
        ----------
        path : Path
            The project directory, resolved before it is recorded.
        replaces : Path | None, default=None
            The directory the project had before, if any.
        """
        path = path.resolve()
        dropped = {str(path)} if replaces is None else {str(path), str(replaces)}
        project_index = [item for item in self._read_project_index() if item not in dropped]
        self._write_project_index([*project_index, str(path)])

    def delete_project(self, path: Path | str, *, force: bool = False) -> None:
        """Delete a project directory and drop it from the project index.

        Only the directory goes: files taken in from elsewhere were copied in on a save,
        so their originals stay. A directory this session uses, for a project or files
        of its assets, is refused unless *force* is set; other sessions go unseen.

        Parameters
        ----------
        path : Path | str
            The project directory, as ``available_projects`` lists it.
        force : bool, default=False
            Delete the directory even though this session uses it: its project is left
            without a directory, and assets drop the paths into it and fall back to
            fresh working directories.

        Raises
        ------
        ValueError
            If the path is not one of the available projects, or this session uses it
            and *force* is False. Nothing is deleted then.
        """
        project_dir = Path(path).resolve()
        if project_dir not in [item for item, _ in self.available_projects]:
            err_msg = f"Requested project path to delete `{project_dir}` was not found"
            raise ValueError(err_msg)
        AppFileManager().delete_dir(project_dir, force=force)

        project_index = self._read_project_index()
        self._write_project_index([item for item in project_index if item != str(project_dir)])

    @staticmethod
    def _read_project_index() -> list[str]:
        """Read the project index file, skipping directories that hold no record.

        A directory deleted by hand leaves its entry behind; such an entry is dropped
        here, so it is gone from the file as soon as the index is written back.

        Returns
        -------
        list[str]
            The recorded directories that still hold a record, in the order the file
            holds them, or an empty list when the file is missing or empty.
        """
        index_path = AppFileManager().projects_path / PROJECT_INDEX_FILE_NAME
        if not index_path.is_file():
            return []
        with index_path.open("r", encoding="utf-8") as fstream:
            raw_index = yaml.safe_load(fstream)
        if raw_index is None:
            return []
        if not isinstance(raw_index, list):
            logger.warning(f"Project index {index_path} is not a list; ignoring it")
            return []
        return [item for item in raw_index if (Path(item) / SER_DATA_FILE_NAME).is_file()]

    @staticmethod
    def _write_project_index(project_index: Iterable[str]) -> None:
        """Write the project index file, replacing what it held.

        Directories that hold no record are left out, so every write of the index
        clears the entries of projects whose directories are gone.

        Parameters
        ----------
        project_index : Iterable[str]
            The directories to record, in the order they are to be kept in.
        """
        recorded = [item for item in project_index if (Path(item) / SER_DATA_FILE_NAME).is_file()]
        index_path = AppFileManager().projects_path / PROJECT_INDEX_FILE_NAME
        with index_path.open("w", encoding="utf-8") as fstream:
            yaml.dump(recorded, fstream)

    def _retrieve_remote(self, asset_type: str, asset: AssetRecord) -> AssetRecord:
        """Cache a remote asset's files and register it in ``local_index``.

        The files under the record's ``remote`` go into its entry directory, and the new
        record replaces any local one of the same name, even one saved by the user. A
        failed download or hash check logs a warning and registers nothing.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        asset : AssetRecord
            A record from ``remote_index``.

        Returns
        -------
        AssetRecord
            The record now held in ``local_index``, or an empty dict if the asset could
            not be retrieved.
        """
        asset_dir = self.entry_dir(asset_type, asset["name"])
        try:
            new_local_item = self.remote_index.ensure_asset_cached(asset_dir, asset)
        except (ValueError, RequestException) as err:
            logger.warning(f"Skipping {asset_type} asset {asset['name']}: {err}")
            return {}
        self._add_local_record(asset_type, new_local_item)

        return new_local_item

    def _ensure_local_files(self, asset_type: str, record: AssetRecord) -> AssetRecord:
        """Ensure a downloaded local asset still has its files on disk.

        A record saved by the user, or one with all its files present, is returned as
        it is. Otherwise the asset is retrieved from the remote index again.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        record : AssetRecord
            A record from ``local_index``.

        Returns
        -------
        AssetRecord
            The local asset record, with its files downloaded again when possible.
        """
        if "ser_data" in record or all(Path(path).is_file() for path in record["paths"]):
            return record
        remote_record = next(
            (item for item in self.remote_index.get(asset_type) if item["name"] == record["name"]),
            None,
        )
        if remote_record is None:
            return record
        return self._retrieve_remote(asset_type, remote_record) or record

    def sync(self, *, all_remote: bool = False, force: bool = False) -> None:
        """Update the local copies of remote assets to the remote index.

        The remote index is the one fetched with the library, not fetched again. Only
        missing files, or ones whose hash differs, are downloaded; an asset whose files
        cannot be retrieved is skipped with a warning.

        Parameters
        ----------
        all_remote : bool, default=False
            Whether to also download remote assets that have no local record.
        force : bool, default=False
            Whether to also sync assets saved by the user, whose records have a
            ``ser_data`` key; the remote records replace theirs.
        """
        for asset_type, remote_items in self.remote_index.items():
            local_items = {item["name"]: item for item in self.local_index.get(asset_type)}
            for remote_item in remote_items:
                local_item = local_items.get(remote_item["name"])
                if local_item is None and not all_remote:
                    continue
                if local_item is not None and "ser_data" in local_item and not force:
                    continue
                self._retrieve_remote(asset_type, remote_item)

    def find_all(
        self, asset_type: str, *, download: bool = True, **kwargs: Any
    ) -> list[AssetRecord]:
        """Find every asset of a type whose record has all the given metadata.

        Local matches come first, then the remote ones whose name no local match has; a
        local record of that name failing the filter does not hold one back. With
        *download*, remote matches are cached and registered, or left out if they fail.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        download : bool, default=True
            Whether files may be fetched: a local match missing files is retrieved again
            when possible. When False, every match is returned as its index holds it:
            remote records carry their ``remote`` file list instead of ``paths``, and
            nothing is cached or registered. Use it for lookups that must not have side
            effects.
        **kwargs : Any
            Metadata keys and values that a matching asset record must have; at least
            one is required.

        Returns
        -------
        list[AssetRecord]
            Copies of the matching records, possibly none.

        Raises
        ------
        ValueError
            If no search keywords are provided.
        """
        if not kwargs:
            err_msg = "At least one search term is required"
            raise ValueError(err_msg)

        remote_items = self.remote_index.get(asset_type)
        local_items = self.local_index.get(asset_type)

        matching_remote = []
        matching_local = []

        for local_item in local_items:
            for key, value in kwargs.items():
                if local_item.get(key) != value:
                    break
            else:
                matching_local.append(local_item)

        matching_local_names = {item["name"] for item in matching_local}

        for remote_item in remote_items:
            for key, value in kwargs.items():
                if remote_item.get(key) != value:
                    break
            else:
                if remote_item["name"] not in matching_local_names:
                    matching_remote.append(remote_item)

        if download:
            matching_local = [
                self._ensure_local_files(asset_type, local_item) for local_item in matching_local
            ]
            matching_local.extend(
                self._retrieve_remote(asset_type, remote_item) for remote_item in matching_remote
            )
            return deepcopy([record for record in matching_local if record])

        matching_local.extend(matching_remote)
        return deepcopy(matching_local)

    def find(self, asset_type: str, *, download: bool = True, **kwargs: Any) -> AssetRecord:
        """Find the first asset of a type whose record has all the given metadata.

        ``local_index`` is searched first, then the remote index. With *download*, a
        remote match is cached and registered in ``local_index``, replacing any local
        record of the same name.

        Parameters
        ----------
        asset_type : str
            The name of the asset type.
        download : bool, default=True
            Whether files may be fetched: a local match missing files is retrieved again
            when possible. When False, the match is returned as its index holds it: a
            remote record carries its ``remote`` file list instead of ``paths``, and
            nothing is cached or registered. Use it for lookups that must not have side
            effects.
        **kwargs : Any
            Metadata keys and values that the matching asset record must have; at least
            one is required.

        Returns
        -------
        AssetRecord
            A copy of the matching record, or an empty dict if there is no match or a
            remote match cannot be retrieved.

        Raises
        ------
        ValueError
            If no search keywords are provided.
        """
        if not kwargs:
            err_msg = "At least one search term is required"
            raise ValueError(err_msg)

        remote_items = self.remote_index.get(asset_type)
        local_items = self.local_index.get(asset_type)

        for local_item in local_items:
            for key, value in kwargs.items():
                if local_item.get(key) != value:
                    break
            else:
                if not download:
                    return deepcopy(local_item)
                return deepcopy(self._ensure_local_files(asset_type, local_item))

        for remote_item in remote_items:
            for key, value in kwargs.items():
                if remote_item.get(key) != value:
                    break
            else:
                if not download:
                    return deepcopy(remote_item)
                return deepcopy(self._retrieve_remote(asset_type, remote_item))
        return {}
