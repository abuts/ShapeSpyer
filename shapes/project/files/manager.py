"""File management for assets and projects: what they hold and where they live.

``AppFileManager``, a singleton, registers the files each asset holds, the
directory each asset works in and the directory each project lives in, and
forks, binds, renames and deletes those directories.
"""

import errno
import logging
import shutil
from collections.abc import Iterable
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Protocol, Self

from shapes.project.files.config import Config
from shapes.project.files.records import (
    MANIFEST_FILE_NAME,
    SER_DATA_FILE_NAME,
    read_manifest,
    scan_against_manifest,
    write_manifest,
)

logger = logging.getLogger("__main__")


class NamedAsset(Protocol):
    """What the file manager keys its registry by: an asset or a project."""

    @property
    def name(self) -> str:
        """The name the user knows it by."""

    @property
    def full_name(self) -> str:
        """The name made unique with the uid, naming its directories."""


class AppFileManager:
    """The one keeper of the application's files: assets and projects.

    A singleton, so the whole application shares one registry of the files each
    asset holds, its working directory and the directory each project lives in.
    An asset works in ``Temp/<ClassName>/<full_name>/`` until a project binds it.
    """

    def __init__(self, config_file: Path | None = None) -> None:
        """Set up the application directories, once.

        The directories come from the config: its ``projects_path``, and ``Temp/`` under
        its ``app_path``, each created if missing. Being a singleton, only the first call
        does anything; later calls return at once and ignore their arguments.

        Parameters
        ----------
        config_file : Path | None, default=None
            The config file to read the directories from. None takes the one ``Config``
            looks up, or the default directories when there is none.

        Raises
        ------
        PermissionError
            If a directory cannot be created, such as one in a read-only home
            directory.
        """
        if hasattr(self, "_initialized") and self._initialized:
            return

        config = Config(config_file)
        self._config = config
        self._app_path = config.app_path
        self._default_proj_path = config.projects_path
        self._items_root = self._app_path / "Temp"
        for directory in (
            self._default_proj_path,
            self._items_root,
        ):
            try:
                directory.mkdir(exist_ok=True, parents=True)
            except OSError as err:
                source = config.file if config.file is not None else "the defaults"
                err_msg = (
                    f"Could not create {directory}, taken from {source}. Set writable"
                    " directories with Config and save it."
                )
                raise PermissionError(err_msg) from err

        self.assets_paths: dict[NamedAsset, list[Path]] = {}
        self._assets_roots: dict[NamedAsset, Path] = {}
        self._projects_roots: dict[NamedAsset, Path] = {}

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
            The single AppFileManager instance.
        """
        if not hasattr(cls, "_instance"):
            cls._instance = super().__new__(cls)
        del args
        del kwargs
        return cls._instance

    def locate_asset_dir(self, asset: NamedAsset) -> Path:
        """Locate an asset's working directory, creating it if missing.

        An asset bound to no directory yet gets ``Temp/<ClassName>/<full_name>/``,
        which stays its working directory from then on.

        Parameters
        ----------
        asset : NamedAsset
            The asset to look up.

        Returns
        -------
        Path
            The asset's working directory.
        """
        asset_class_name = type(asset).__name__
        if asset in self._assets_roots:
            asset_dir = self._assets_roots[asset]
        else:
            asset_dir = self._items_root / asset_class_name / asset.full_name
            self._assets_roots[asset] = asset_dir

        asset_dir.mkdir(exist_ok=True, parents=True)
        return asset_dir

    def locate_asset_paths(self, asset: NamedAsset) -> list[Path]:
        """Locate the files an asset holds.

        Parameters
        ----------
        asset : NamedAsset
            The asset to look up.

        Returns
        -------
        list[Path]
            The registered list itself, not a copy, so changing it changes the
            registry; empty for an asset not seen before.
        """
        return self.assets_paths.setdefault(asset, [])

    @property
    def config(self) -> Config:
        """Settings the file manager was set up from.

        Its directories apply from the next session, its ``gmx_executable`` at once.

        Returns
        -------
        Config
            The config read on construction.
        """
        return self._config

    @property
    def app_path(self) -> Path:
        """Directory the application stores its files in, as the config gave it.

        Returns
        -------
        Path
            The application directory, resolved.
        """
        return self._app_path

    @property
    def projects_path(self) -> Path:
        """Directory new projects are saved in by default, as the config gave it.

        Returns
        -------
        Path
            The projects directory, resolved.
        """
        return self._default_proj_path

    @property
    def temp_path(self) -> Path:
        """Directory the assets bound to no project work in.

        Returns
        -------
        Path
            ``Temp/`` in the application directory, resolved.
        """
        return self._items_root

    def add_asset_paths(self, asset: NamedAsset, new_paths: Iterable[Path]) -> None:
        """Add files to those an asset holds.

        The paths are resolved, and one already held is logged and kept once. Every
        path is checked before any is added, so a refused call registers nothing.

        Parameters
        ----------
        asset : NamedAsset
            The asset to add the files to.
        new_paths : Iterable[Path]
            The files to add.

        Raises
        ------
        ValueError
            If a path does not exist or is not a file.
        """
        old_paths = self.locate_asset_paths(asset)
        new_resolved_paths = [path.resolve() for path in new_paths]
        for path in new_resolved_paths:
            if not path.exists():
                err_msg = f"Path {path} doesn't exist and couldn't be added to {asset.name}"
                raise ValueError(err_msg)
            if not path.is_file():
                err_msg = f"Path {path} is not a file and couldn't be added to {asset.name}"
                raise ValueError(err_msg)
            if path in old_paths:
                logger.info(f"Path {path} was requested to be added to {asset.name}"
                               " but was already present")
        for path in new_resolved_paths:
            if path not in old_paths:
                old_paths.append(path)

    def remove_asset_paths(self, asset: NamedAsset, paths: Iterable[Path]) -> None:
        """Remove files from those an asset holds, leaving them on disk.

        The paths are resolved; one the asset does not hold is skipped with a warning.

        Parameters
        ----------
        asset : NamedAsset
            The asset to remove the files from.
        paths : Iterable[Path]
            The files to remove.
        """
        old_paths = self.locate_asset_paths(asset)
        resolved_paths = [path.resolve() for path in paths]
        for path in resolved_paths:
            if path not in old_paths:
                logger.warning(f"Path {path} was to be removed from {asset.name} but was not "
                               "registered there, nothing will be done.")
                continue
            old_paths.remove(path)

    def place_asset_file(self, asset: NamedAsset, source: Path, destination: Path) -> Path:
        """Move a file into an asset's working directory and register it there.

        The file replaces any file at *destination*, so a saved record naming that
        path finds the new one. Directories on the way are created.

        Parameters
        ----------
        asset : NamedAsset
            The asset taking the file.
        source : Path
            The file to move.
        destination : Path
            Where it goes, relative to the asset's working directory.

        Returns
        -------
        Path
            The file's new path, as registered.

        Raises
        ------
        ValueError
            If *source* is not a file, or *destination* is absolute or leads out of the
            working directory.
        """
        if not source.is_file():
            err_msg = f"Can't place {source} into {asset.name}, it is not a file"
            raise ValueError(err_msg)
        if destination.is_absolute() or ".." in destination.parts:
            err_msg = (
                f"Can't place a file at {destination}, a path inside the working"
                f" directory of {asset.name} is expected"
            )
            raise ValueError(err_msg)
        target = self.locate_asset_dir(asset) / destination
        target.parent.mkdir(parents=True, exist_ok=True)
        self.move_file(source, target)
        target = target.resolve()
        if target not in self.locate_asset_paths(asset):
            self.add_asset_paths(asset, [target])
        return target

    @staticmethod
    def move_file(source: Path, target: Path) -> None:
        """Move a file, replacing any file at the target, onto another disk too.

        On one disk the file is renamed in one step. Onto another, it is copied over
        the target and the source is deleted.

        Parameters
        ----------
        source : Path
            The file to move.
        target : Path
            Where it goes, in a directory that exists.

        Raises
        ------
        OSError
            If the file can't be moved, such as onto a file another program holds
            open on Windows; *source* is then left where it was.
        """
        try:
            source.replace(target)
        except OSError as err:
            if err.errno != errno.EXDEV:
                raise
            # another disk: no atomic replace, so copy over the old file
            shutil.copyfile(source, target)
            source.unlink()

    @staticmethod
    def is_location_taken(path: Path) -> bool:
        """Tell whether a path already holds something: a file, or a directory with entries.

        Parameters
        ----------
        path : Path
            The path to check.

        Returns
        -------
        bool
            True for a file or a directory that isn't empty; False for an empty
            directory or a path that doesn't exist.

        Raises
        ------
        OSError
            If the directory can't be read.
        """
        return path.is_file() or (path.is_dir() and any(path.iterdir()))

    def discard_asset_paths(self, asset: NamedAsset, paths: Iterable[Path]) -> None:
        """Drop stale files from an asset, deleting those nothing else needs.

        Each file is unregistered. One in the asset's working directory is deleted as
        well, unless another asset holds it, or the manifest of the nearest saved
        directory above it lists it, for the next save to delete.

        Parameters
        ----------
        asset : NamedAsset
            The asset holding the files.
        paths : Iterable[Path]
            The files to drop.
        """
        asset_dir = self.locate_asset_dir(asset)
        resolved_paths = [path.resolve() for path in paths]
        self.remove_asset_paths(asset, resolved_paths)
        held = {path for paths in self.assets_paths.values() for path in paths}
        for path in resolved_paths:
            if not path.is_relative_to(asset_dir) or path in held:
                continue
            manifest_dir = next(
                (parent for parent in path.parents if (parent / MANIFEST_FILE_NAME).is_file()),
                None,
            )
            listed = manifest_dir is not None and (
                path.relative_to(manifest_dir) in read_manifest(manifest_dir)
            )
            if listed:
                continue
            try:
                path.unlink(missing_ok=True)
            except OSError as err:
                logger.warning(f"Could not delete {path}, which {asset.name} dropped: {err}")

    def replace_outputs(self, asset: NamedAsset, outputs: dict[str, Path | None]) -> None:
        """Make a run's outputs the files of their suffixes that an asset holds.

        Each output is placed as ``<name><suffix>`` in the asset's working directory, and
        the asset's other files of that suffix are discarded. A suffix mapped to None
        only discards.

        Parameters
        ----------
        asset : NamedAsset
            The asset the run wrote for.
        outputs : dict[str, Path | None]
            Each output by its suffix, such as ``".gro"``; None where the run made none.
        """
        placed = [
            self.place_asset_file(asset, path, Path(f"{asset.name}{suffix}"))
            for suffix, path in outputs.items()
            if path is not None
        ]
        stale = [
            path for path in self.locate_asset_paths(asset)
            if path.suffix in outputs and path not in placed
        ]
        self.discard_asset_paths(asset, stale)

    def make_scratch_dir(self, asset: NamedAsset, name: str) -> Path:
        """Create an empty run directory inside an asset's working directory.

        A directory an earlier run left there is emptied first. Nothing in it is
        registered: the run's outputs are moved out with ``place_asset_file``.

        Parameters
        ----------
        asset : NamedAsset
            The asset whose working directory holds the scratch directory.
        name : str
            The scratch directory's name, such as ``assembly.tmp``.

        Returns
        -------
        Path
            The empty scratch directory.
        """
        scratch = self.locate_asset_dir(asset) / name
        if scratch.exists():
            shutil.rmtree(scratch)
        scratch.mkdir()
        return scratch

    def make_log_file(self, asset: NamedAsset, name: str) -> Path:
        """Create an empty, registered log in an asset's working directory.

        An earlier log of that name is emptied in place, so a saved record naming it
        still finds it.

        Parameters
        ----------
        asset : NamedAsset
            The asset whose run writes the log.
        name : str
            The log's file name, such as ``<name>-assembly.log``.

        Returns
        -------
        Path
            The empty log, as registered.
        """
        log = self.locate_asset_dir(asset) / name
        log.write_text("", encoding="utf-8")
        log = log.resolve()
        if log not in self.locate_asset_paths(asset):
            self.add_asset_paths(asset, [log])
        return log

    def swap_asset_paths(self, asset: NamedAsset, new_paths: Iterable[Path]) -> None:
        """Replace the files an asset holds with others.

        Files held in both keep their place in the list. A new path that is missing
        or not a file refuses the call before anything changes.

        Parameters
        ----------
        asset : NamedAsset
            The asset whose files are replaced.
        new_paths : Iterable[Path]
            The files the asset is to hold.
        """
        new_paths = [path.resolve() for path in new_paths]
        old_paths = tuple(
            path for path in self.locate_asset_paths(asset) if path not in new_paths
        )
        self.add_asset_paths(asset, new_paths)
        self.remove_asset_paths(asset, old_paths)

    @staticmethod
    def _compose_and_validate_orders(
            old_paths: Iterable[Path],
            new_paths: Iterable[Path],
            *,
            overwrite: bool = False
        ) -> list[tuple[Path, Path]]:
        """Pair files with their destinations and check that each can be copied.

        A pair whose destination is its source, or the same file under another path,
        is dropped, as there is nothing to copy.

        Parameters
        ----------
        old_paths : Iterable[Path]
            The source files.
        new_paths : Iterable[Path]
            Their destinations, in the same order.
        overwrite : bool, default=False
            Allow a destination that already exists.

        Returns
        -------
        list[tuple[Path, Path]]
            Each source still to copy with its destination.

        Raises
        ------
        ValueError
            If several sources share a destination, or a source is missing or not a
            file.
        FileExistsError
            If a destination already exists and *overwrite* is False.
        """
        new_paths = list(new_paths)
        collisions = sorted({str(path) for path in new_paths if new_paths.count(path) > 1})
        if collisions:
            err_msg = f"Several files held would be stored under the same name: {collisions}"
            raise ValueError(err_msg)
        orders = []
        for full_path, new_full_path in zip(old_paths, new_paths, strict=True):
            if new_full_path == full_path and not overwrite:
                continue
            if new_full_path.exists() and new_full_path.samefile(full_path):
                continue

            if not full_path.exists():
                err_msg = f"Provided `{full_path}` to move does not exist."
                raise ValueError(err_msg)
            if not full_path.is_file():
                err_msg = f"Provided `{full_path}` to move is not a file."
                raise ValueError(err_msg)
            if new_full_path.exists() and not overwrite:
                err_msg = f"Path `{new_full_path}` already exists"
                raise FileExistsError(err_msg)
            orders.append((full_path, new_full_path))
        return orders

    def fork_assets(
        self,
        root_asset: NamedAsset | None,
        nested_assets: Iterable[NamedAsset] | None = None,
        destination_dir: Path | None = None,
        *,
        overwrite: bool = False,
        bind_to_root: bool = False,
        manifest: bool = False,
    ) -> None:
        """Fork an asset and those nested in it into a directory tree.

        Every destination is validated before anything is copied, then each asset holds
        its copies. A file under *destination_dir* stays where it lies, one in the
        asset's working directory keeps its path below it, any other goes in flat.

        Parameters
        ----------
        root_asset : NamedAsset | None
            The asset whose files go into *destination_dir* itself. None forks the
            nested assets alone, for a root that holds no files of its own.
        nested_assets : Iterable[NamedAsset] | None, default=None
            The assets nested in the root, each forked into ``<ClassName>/<full_name>/``
            below *destination_dir*, or into the directory there it already works in.
            An asset listed more than once, or the root listed among them, is forked
            once. None forks the root alone.
        destination_dir : Path | None, default=None
            Root of the tree; created, with its parents, if missing. None takes the root
            asset's working directory, and is refused when there is no root asset.
        overwrite : bool, default=False
            Replace an earlier record and files already at the destination.
        bind_to_root : bool, default=False
            Make each asset's directory in this tree its working directory, the one it
            renames, and forks its files into, from now on. Without it, the assets keep
            the working directories they had, as a snapshot needs.
        manifest : bool, default=False
            Write the tree's ``manifest.yaml`` and log what it does not expect, as a
            save does.

        Raises
        ------
        ValueError
            If *destination_dir* is a file, or missing while *root_asset* is None, a
            source is missing or not a file, or several files would be stored under the
            same path.
        FileExistsError
            If *destination_dir* holds a record, or a destination is already taken, and
            *overwrite* is False.
        """
        if nested_assets is None:
            nested_assets = ()
        if destination_dir is None:
            if root_asset is None:
                err_msg = "A destination_dir is needed when there is no root asset"
                raise ValueError(err_msg)
            destination_dir = self.locate_asset_dir(root_asset)
        if destination_dir.is_file():
            err_msg = f"Provided path {destination_dir} can't be used as a directory"
            raise ValueError(err_msg)
        record_path = destination_dir / SER_DATA_FILE_NAME
        if record_path.exists() and not overwrite:
            err_msg = f"Path `{record_path}` already exists"
            raise FileExistsError(err_msg)
        destination_dir = destination_dir.resolve()

        asset_dirs: dict[NamedAsset, Path] = (
            {} if root_asset is None else {root_asset: destination_dir}
        )
        for asset in nested_assets:
            class_dir = destination_dir / type(asset).__name__
            working_dir = self._assets_roots.get(asset)
            if working_dir is None or working_dir.parent != class_dir:
                working_dir = class_dir / asset.full_name
            asset_dirs.setdefault(asset, working_dir)

        planned: list[tuple[NamedAsset, list[Path], list[Path]]] = []
        for asset, asset_dir in asset_dirs.items():
            old_paths = list(self.locate_asset_paths(asset))
            working_dir = self._assets_roots.get(asset)
            new_paths = []
            for old_path in old_paths:
                if old_path.is_relative_to(destination_dir):
                    # a file saved under this tree earlier stays where it lies
                    new_paths.append(old_path)
                elif working_dir is not None and old_path.is_relative_to(working_dir):
                    new_paths.append(asset_dir / old_path.relative_to(working_dir))
                else:
                    new_paths.append(asset_dir / old_path.name)
            planned.append((asset, old_paths, new_paths))

        orders = self._compose_and_validate_orders(
            [path for _, old_paths, _ in planned for path in old_paths],
            [path for _, _, new_paths in planned for path in new_paths],
            overwrite=overwrite,
        )

        destination_dir.mkdir(parents=True, exist_ok=True)
        for full_path, new_full_path in orders:
            new_full_path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(full_path, new_full_path)
        forked_paths: list[Path] = []
        for asset, _, new_paths in planned:
            self.swap_asset_paths(asset, new_paths)
            forked_paths.extend(new_paths)
        if bind_to_root:
            self._assets_roots.update(asset_dirs)
        if manifest:
            write_manifest(destination_dir, forked_paths)
            scan_against_manifest(destination_dir)

    def prune_against_manifest(self, destination_dir: Path, previous: frozenset[Path]) -> None:
        """Delete the files an earlier save placed and the latest save dropped.

        The directories they leave empty go too. A dropped file an asset of this session
        still holds is kept and listed in the manifest again, for a later save to delete.
        A directory without a manifest is left alone, as is a file that can't be deleted.

        Parameters
        ----------
        destination_dir : Path
            Directory holding the current manifest.
        previous : frozenset[Path]
            The files the earlier manifest listed, as ``read_manifest`` gave them.

        Raises
        ------
        ValueError
            If a manifest entry escapes *destination_dir*.
        """
        destination_dir = destination_dir.resolve()
        if not (destination_dir / MANIFEST_FILE_NAME).is_file():
            return
        current = read_manifest(destination_dir)
        held = {path for paths in self.assets_paths.values() for path in paths}
        dropped = sorted(previous - current)
        kept = [relative for relative in dropped if destination_dir / relative in held]
        if kept:
            write_manifest(
                destination_dir, [destination_dir / relative for relative in current.union(kept)]
            )
        deleted = [relative for relative in dropped if relative not in kept]
        for relative in deleted:
            path = (destination_dir / relative).resolve()
            if not path.is_relative_to(destination_dir):
                err_msg = f"Manifest entry {relative!r} escapes {destination_dir}"
                raise ValueError(err_msg)
            try:
                path.unlink(missing_ok=True)
            except OSError as err:
                logger.warning(f"Could not delete {path}, which the last save dropped: {err}")
        for relative in deleted:
            for parent in relative.parents[:-1]:
                directory = (destination_dir / parent).resolve()
                if not directory.is_relative_to(destination_dir):
                    err_msg = f"Manifest entry {relative!r} escapes {destination_dir}"
                    raise ValueError(err_msg)
                if not directory.is_dir() or any(directory.iterdir()):
                    break
                directory.rmdir()

    def bind_assets(self, assets: Iterable[NamedAsset], destination_dir: Path) -> None:
        """Bind assets to their directories in a saved tree, writing nothing.

        Each asset goes on working in the ``<ClassName>/<dir>/`` below *destination_dir*
        its files lie in, at any depth, whose name its fresh uid no longer matches. An
        asset holding no file there gets ``<ClassName>/<full_name>/``, made on first use.

        Parameters
        ----------
        assets : Iterable[NamedAsset]
            The assets to bind.
        destination_dir : Path
            Root of the tree.
        """
        destination_dir = destination_dir.resolve()
        for asset in assets:
            class_dir = destination_dir / type(asset).__name__
            saved_dirs = sorted(
                parent
                for path in self.locate_asset_paths(asset)
                for parent in path.parents
                if parent.parent == class_dir
            )
            self._assets_roots[asset] = (
                saved_dirs[0] if saved_dirs else class_dir / asset.full_name
            )

    def rename_asset_dir(self, asset: NamedAsset) -> None:
        """Move an asset's working directory over to the asset's current name.

        A directory inside a project is copied, the old one left for the saved record,
        which still names its files, until the next save deletes it.
        Any other directory, such as one in Temp, is renamed.

        Parameters
        ----------
        asset : NamedAsset
            The asset just renamed.

        Raises
        ------
        ValueError
            If a directory that is not empty already has the new name.
        """
        asset_dir = self.locate_asset_dir(asset)
        new_path = asset_dir.parent / asset.full_name
        if new_path == asset_dir:
            return
        if new_path.exists():
            if any(new_path.iterdir()):
                err_msg = f"Cannot move to new dir {new_path}, it is not empty"
                raise ValueError(err_msg)
            new_path.rmdir()

        old_paths = self.locate_asset_paths(asset)
        # a stale path is kept
        renamed_paths = [
            new_path / path.relative_to(asset_dir)
            if path.is_relative_to(asset_dir) and path.is_file()
            else path
            for path in old_paths
        ]

        if any(asset_dir.is_relative_to(path) for path in self._projects_roots.values()):
            # a saved record may still name the old files, they stay until the next save
            shutil.copytree(asset_dir, new_path)
        else:
            asset_dir.rename(new_path)
        self._assets_roots[asset] = new_path
        self.assets_paths[asset] = renamed_paths

    @staticmethod
    def files_info(paths: Iterable[Path]) -> tuple[tuple[Path, int, datetime], ...]:
        """Read the size and last modification time of files.

        Parameters
        ----------
        paths : Iterable[Path]
            The files to read, kept in the given order.

        Returns
        -------
        tuple[tuple[Path, int, datetime], ...]
            Each path with its size in bytes and modification time in UTC.
        """
        return tuple(
            (path, (stat := path.stat()).st_size, datetime.fromtimestamp(stat.st_mtime, tz=UTC))
            for path in paths
        )

    def delete_dir(self, directory: Path, *, force: bool = False) -> None:
        """Delete a directory, refusing while this session uses it.

        A directory is in use while an asset of this session holds a file under it,
        or a project of this session lives in or under it. Other sessions go unseen,
        so this catches a mistake rather than guaranteeing nothing is in use.

        Parameters
        ----------
        directory : Path
            The directory to delete, resolved; a missing one is only forgotten.
        force : bool, default=False
            Delete it even though this session uses it: those assets drop the paths
            under it and fall back to fresh working directories, and those projects are
            left without a directory.

        Raises
        ------
        ValueError
            If this session uses the directory and *force* is False. Nothing is
            deleted then.
        """
        directory = directory.resolve()
        if not force:
            assets = sorted(asset.name for asset in self._assets_holding_under(directory))
            projects = sorted(
                proj.name for proj, path in self._projects_roots.items()
                if path.is_relative_to(directory)
            )
            if assets or projects:
                err_msg = (
                    f"{directory} is in use by this session, assets: {assets}, projects:"
                    f" {projects}. Pass force=True to delete it anyway"
                )
                raise ValueError(err_msg)

        if directory.exists():
            shutil.rmtree(directory)
        self._forget_dir(directory)

    def _assets_holding_under(self, directory: Path) -> list[NamedAsset]:
        """List the assets of this session holding files under a directory.

        Parameters
        ----------
        directory : Path
            The directory to look under, resolved.

        Returns
        -------
        list[NamedAsset]
            The assets holding at least one file under *directory*.
        """
        return [
            asset for asset, paths in self.assets_paths.items()
            if any(path.is_relative_to(directory) for path in paths)
        ]

    def _forget_dir(self, directory: Path) -> None:
        """Forget every path, working and project directory under a directory.

        Meant for a directory that was just deleted: the assets keep the files they
        hold elsewhere and fall back to fresh working directories, and the projects
        living there are left without a directory.

        Parameters
        ----------
        directory : Path
            The deleted directory, resolved.
        """
        for paths in self.assets_paths.values():
            paths[:] = [path for path in paths if not path.is_relative_to(directory)]
        for asset in [
            asset for asset, path in self._assets_roots.items()
            if path.is_relative_to(directory)
        ]:
            del self._assets_roots[asset]
        for proj in [
            proj for proj, path in self._projects_roots.items()
            if path.is_relative_to(directory)
        ]:
            del self._projects_roots[proj]

    def locate_project_path(self, proj: NamedAsset) -> Path:
        """Locate the directory a project lives in, whether or not it exists yet.

        Parameters
        ----------
        proj : NamedAsset
            The project to look up.

        Returns
        -------
        Path
            The directory registered for the project.

        Raises
        ------
        LookupError
            If the project has no directory, its own having been deleted with
            ``delete_dir(force=True)``, as by ``Library.delete_project(force=True)``.
        """
        if proj not in self._projects_roots:
            err_msg = f"Project {proj.name} has no directory, it was deleted"
            raise LookupError(err_msg)
        return self._projects_roots[proj]

    def register_project(self, proj: NamedAsset, path: Path | None = None) -> Path | None:
        """Set the directory a project lives in, without creating it.

        The directory appears on the first save into it. Registering the project
        again replaces its directory.

        Parameters
        ----------
        proj : NamedAsset
            The project to register.
        path : Path | None, default=None
            Its directory. None takes ``<full_name>`` in the projects directory.

        Returns
        -------
        Path | None
            The directory the project had before, or None when it had none.
        """
        if path is None:
            path = self._default_proj_path / proj.full_name
        old_path = self._projects_roots.get(proj)
        self._projects_roots[proj] = path.resolve()
        return old_path
