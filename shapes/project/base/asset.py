"""The base class of every item that owns a set of files."""
import logging
from collections import deque
from collections.abc import Iterable
from datetime import datetime
from pathlib import Path
from typing import Any, Self

from shapes.project.base.collection import BaseCollection
from shapes.project.base.item import BaseItem, validate_item_name
from shapes.project.files import AppFileManager
from shapes.project.files.library import Library
from shapes.project.files.records import read_manifest, read_ser_data, write_ser_data
from shapes.project.files.staging import Job

logger = logging.getLogger("__main__")


class BaseAsset(BaseItem):
    """An item that owns a set of files.

    Its files save to and load from the local library, and export to and import
    from anywhere.
    """

    def __init__(
        self,
        paths: list[str | Path] | tuple[str | Path, ...] | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the asset and take in its files.

        Parameters
        ----------
        paths : list[str | Path] | tuple[str | Path, ...] | None, default=None
            Files to hold for the asset, registered where they lie.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)

        self._manager = AppFileManager()
        self._manager.assets_paths[self] = []
        self._job: Job | None = None

        if paths is not None:
            self.paths = paths

    def __str__(self) -> str:
        """Return the asset and its attributes.

        Returns
        -------
        str
            ``ClassName(name) with`` and one ``- param: value`` line per attribute, a
            collection shown as its own string; ``ClassName(name)`` alone without any.
        """
        attrs = {param: getattr(self, attr) for attr, param in self._attr_param_map.items()}
        attrs = [
            attr_value if isinstance(attr_value, BaseCollection) else f"{attr_name}: {attr_value}"
            for attr_name, attr_value in attrs.items()
        ]
        attrs = "\n- ".join(map(str, attrs))
        attrs_msg = f" with\n- {attrs}" if attrs else ""
        return f"{self.__class__.__name__}({self.name}){attrs_msg}"

    @property
    def name(self) -> str:
        """Name of the asset.

        Returns
        -------
        str
            The name given to the asset, or its uid if none was.
        """
        return self._name if self._name is not None else self._uid

    @name.setter
    def name(self, value: str) -> None:
        """Rename the asset and notify subscribers.

        Parameters
        ----------
        value : str
            The new name.

        Raises
        ------
        RuntimeError
            If a run is writing the asset's files.
        ValueError
            If the new working directory is not empty, or the old one could not be
            moved or copied there; the old name is kept.
        """
        validate_item_name(value)
        if value == self.name:
            return
        if self.files_locked:
            err_msg = f"Can't rename {self.name} to {value} while a run is writing its files"
            raise RuntimeError(err_msg)
        old_value = self._name
        self._name = value
        try:
            self._manager.rename_asset_dir(self)
        except (ValueError, OSError) as err:
            self._name = old_value
            err_msg = f"Can't rename asset to {value}"
            raise ValueError(err_msg) from err
        self._notify_changed()

    @property
    def paths(self) -> tuple[Path, ...]:
        """The files for this asset.

        Paths are not checked against the disk. Direct modifications of files are not
        represented.

        Returns
        -------
        tuple[Path, ...]
            The registered paths, in the order they were added; a file replaced in
            place keeps its place.
        """
        return tuple(self._manager.locate_asset_paths(self))

    @paths.setter
    def paths(self, value: Iterable[str | Path]) -> None:
        """Replace the set of files held for this asset.

        The files are registered where they lie. Old paths are dropped.

        Parameters
        ----------
        value : Iterable[str | Path]
            The files to hold for this asset.

        Raises
        ------
        TypeError
            If a single path is given instead of a collection of them.
        """
        if isinstance(value, (str, Path)):
            err_msg = f"paths takes a collection of paths, not a single one: {value!r}"
            raise TypeError(err_msg)
        new_paths = list(map(Path, value))
        self._manager.swap_asset_paths(self, new_paths)

    @property
    def paths_info(self) -> tuple[tuple[Path, int, datetime], ...]:
        """The files for this asset, with their size and last modification time.

        Read from the disk on every access, in the order of ``paths``.

        Returns
        -------
        tuple[tuple[Path, int, datetime], ...]
            Each registered path with its size in bytes and modification time in UTC.
        """
        return self._manager.files_info(self.paths)

    def file_with_suffix(self, suffix: str) -> Path | None:
        """Find the one held file of a suffix.

        Parameters
        ----------
        suffix : str
            The suffix, such as ``".itp"``.

        Returns
        -------
        Path | None
            The file, or None if the asset holds none of that suffix.

        Raises
        ------
        ValueError
            If the asset holds several, naming them.
        """
        found = [path for path in self.paths if path.suffix == suffix]
        if len(found) > 1:
            names = ", ".join(path.name for path in found)
            err_msg = f"{self.name} holds several {suffix} files ({names}); keep one"
            raise ValueError(err_msg)
        return found[0] if found else None

    @property
    def job(self) -> Job | None:
        """The asset's last job, kept after it ends.

        Returns
        -------
        Job | None
            The job its last run started, such as ``assemble``: read its ``error`` and
            ``log``, or ``cancel`` it. None before any run.
        """
        return self._job

    @property
    def files_locked(self) -> bool:
        """Whether a run is writing the asset's files, so they mustn't be moved.

        True while the asset's job runs in the background; the first read after it ends
        takes the job's outputs in. While True, ``save``, ``export_to``,
        ``fork_files_to_asset_dir`` and renaming refuse.

        Returns
        -------
        bool
            True while the asset's job is live; False without one.
        """
        return self._job is not None and self._job.locked()

    def check_files_unlocked(self) -> None:
        """Refuse if a run is writing the files of this asset or one nested in it.

        Reading ``files_locked`` takes in runs that have ended, so a caller checks
        before it records any paths.

        Raises
        ------
        RuntimeError
            If the files of any of them are locked, naming each such asset.
        """
        locked = [asset.name for asset in self.collect_nested_paths() if asset.files_locked]
        if locked:
            err_msg = (
                f"Files of {', '.join(locked)} are being written by a run; wait for it to"
                " end or cancel it"
            )
            raise RuntimeError(err_msg)

    def add_new_files(self, paths: Iterable[str | Path]) -> None:
        """Take in more files, keeping the ones already held.

        The files are registered where they lie.

        Parameters
        ----------
        paths : Iterable[str | Path]
            The files to add.

        Raises
        ------
        TypeError
            If a single path is given instead of a collection of them.
        """
        if isinstance(paths, (str, Path)):
            err_msg = f"add_new_files takes a collection of paths, not a single one: {paths!r}"
            raise TypeError(err_msg)
        paths_to_add = list(map(Path, paths))
        self._manager.add_asset_paths(self, paths_to_add)

    def remove_files(self, paths: Iterable[str | Path]) -> None:
        """Drop the given files from the registry, the files stay on disk.

        Parameters
        ----------
        paths : Iterable[str | Path]
            The files to drop.

        Raises
        ------
        TypeError
            If a single path is given instead of a collection of them.
        """
        if isinstance(paths, (str, Path)):
            err_msg = f"remove_files takes a collection of paths, not a single one: {paths!r}"
            raise TypeError(err_msg)
        paths_to_remove = list(map(Path, paths))
        self._manager.remove_asset_paths(self, paths_to_remove)

    @classmethod
    def load(cls, name: str) -> Self:
        """Instantiate an asset from its library record.

        A remote-only asset is downloaded into the library first.

        Parameters
        ----------
        name : str
            Name of the asset, as registered in the library.

        Returns
        -------
        Self
            An initialized instance of the calling class.
        """
        library = Library()
        item_metadata = library.get_entry(cls.__name__, name)
        if "ser_data" in item_metadata:
            return cls.from_dict(ser_data=item_metadata["ser_data"],
                                 root=item_metadata["ser_root"])
        return cls(**item_metadata)

    def save(self, *, overwrite: bool = False) -> None:
        """Save the asset and its serialized state to the local asset library.

        The asset's files are copied into ``LocalAssets/<ClassName>/<name>/`` beside a
        ``ser_data.yaml`` record for ``load``, those of each nested asset into
        ``<ClassName>/<full_name>/`` below it. The asset stays on its original files.

        Parameters
        ----------
        overwrite : bool, default=False
            Replace an existing library entry of the same name, deleting the files it
            held that this save doesn't.

        Raises
        ------
        ValueError
            If *overwrite* is False and the name is taken in the library or its library
            directory is not empty, if a held file is missing on disk, or if several
            files would be stored under the same name.
        """
        library = Library()
        asset_type = type(self).__name__
        if not overwrite and library.has_entry(asset_type, self.name):
            err_msg = f"Asset with the name {self.name} is already present. Use overwrite=True"
            raise ValueError(err_msg)
        self.check_files_unlocked()
        original_paths = self.collect_nested_paths()
        lib_dir = library.entry_dir(asset_type, self.name)
        previous = read_manifest(lib_dir)
        try:
            self._manager.fork_assets(
                self, original_paths, lib_dir, overwrite=overwrite, manifest=True
            )
            library.add_entry(
                asset_type,
                self.name,
                self.paths,
                self.to_dict(root=lib_dir),
                overwrite=overwrite,
            )
            self._manager.prune_against_manifest(lib_dir, previous)
        except FileExistsError as err:
            err_msg = (
                f"Asset with the name {self.name} is not in the library, but its directory"
                f" {lib_dir} is not empty. Use overwrite=True"
            )
            raise ValueError(err_msg) from err
        finally:
            for asset, asset_paths in original_paths.items():
                try:
                    asset.paths = asset_paths
                except ValueError as restore_err:
                    logger.warning(
                        f"Could not restore paths for {asset.name}: {restore_err}"
                    )

    def export_to(self, export_path: Path | str, *, overwrite: bool = False) -> None:
        """Export the asset, nested assets included, to a selected directory.

        The asset's files land in the directory itself, those of each nested asset in
        ``<ClassName>/<full_name>/`` below it. The record keeps relative paths, so
        ``import_from`` works wherever the directory ends up.

        Parameters
        ----------
        export_path : Path | str
            Destination directory; created, with its parents, if missing.
        overwrite : bool, default=False
            Replace an earlier export in the same directory, deleting the files it held
            that this export doesn't.

        Raises
        ------
        ValueError
            If *overwrite* is False and the directory already holds a record or a file
            under the same name, if it is a file, if a held file is missing on disk, or
            if several files would be stored under the same name. A refused export
            writes nothing.
        """
        export_path = Path(export_path)
        self.check_files_unlocked()
        original_paths = self.collect_nested_paths()
        previous = read_manifest(export_path)
        try:
            self._manager.fork_assets(
                self, original_paths, export_path, overwrite=overwrite, manifest=True
            )
            write_ser_data(export_path, self.to_dict(root=export_path))
            self._manager.prune_against_manifest(export_path, previous)
        except FileExistsError as err:
            err_msg = (
                f"Can't export {self.name} to {export_path}, it already holds an earlier"
                " export. Use overwrite=True"
            )
            raise ValueError(err_msg) from err
        finally:
            for asset, asset_paths in original_paths.items():
                try:
                    asset.paths = asset_paths
                except ValueError as restore_err:
                    logger.warning(
                        f"Could not restore paths for {asset.name}: {restore_err}"
                    )

    @classmethod
    def import_from(cls, import_path: Path | str) -> Self:
        """Instantiate an asset from an on-disk record.

        Paths in the record are read relative to the directory holding it.

        Parameters
        ----------
        import_path : Path | str
            A record file, or a directory holding the record file.

        Returns
        -------
        Self
            An initialized instance of the calling class.
        """
        import_path = Path(import_path)
        import_dir = import_path if import_path.is_dir() else import_path.parent
        ser_data = read_ser_data(import_path)
        return cls.from_dict(ser_data=ser_data, root=import_dir)

    def fork_files_to_asset_dir(self, *, overwrite: bool = False) -> None:
        """Copy the asset's files into its working directory, to be edited there.

        The asset is put onto the copies and the originals are left untouched. Files
        already in place are skipped, and nested assets are not forked.

        Parameters
        ----------
        overwrite : bool, default=False
            Replace files already at the destination.

        Raises
        ------
        RuntimeError
            If a run is writing the asset's files.
        """
        if self.files_locked:
            err_msg = f"Can't fork the files of {self.name} while a run is writing them"
            raise RuntimeError(err_msg)
        self._manager.fork_assets(self, overwrite=overwrite)

    def nested_assets(self) -> list["BaseAsset"]:
        """List the assets this one holds directly among its attributes.

        Returns
        -------
        list[BaseAsset]
            The asset attributes, with asset collections expanded into their members.
        """
        nested: list[BaseAsset] = []
        for attr_name in self._attr_param_map:
            attr_value = getattr(self, attr_name)
            if isinstance(attr_value, BaseCollection):
                assets = [item for item in attr_value if isinstance(item, BaseAsset)]
                nested.extend(assets)
            elif isinstance(attr_value, BaseAsset):
                nested.append(attr_value)
        return nested

    def collect_nested_paths(self) -> dict["BaseAsset", tuple[Path, ...]]:
        """Map the asset and every asset nested in it to the paths each holds now.

        Nesting is followed to any depth, and an asset held in several places is listed
        once.

        Returns
        -------
        dict[BaseAsset, tuple[Path, ...]]
            This asset first, then all the nested assets.
        """
        original_paths: dict[BaseAsset, tuple[Path, ...]] = {self: self.paths}
        pending: deque[BaseAsset] = deque([self])
        while pending:
            for nested_asset in pending.popleft().nested_assets():
                if nested_asset not in original_paths:
                    original_paths[nested_asset] = nested_asset.paths
                    pending.append(nested_asset)
        return original_paths
