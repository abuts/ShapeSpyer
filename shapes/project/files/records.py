"""Records and manifests, the two files every save writes into its directory."""

import logging
from collections.abc import Iterable, Mapping
from datetime import UTC, datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any

import yaml

if TYPE_CHECKING:
    from shapes.project.base.item import SerializedObj

logger = logging.getLogger("__main__")

SER_DATA_FILE_NAME = "ser_data.yaml"
MANIFEST_FILE_NAME = "manifest.yaml"


def write_ser_data(destination_dir: Path, ser_data: Mapping[str, Any]) -> None:
    """Write the serialized record of an asset or a project into a directory.

    The counterpart of ``read_ser_data``, written as ``ser_data.yaml``. Whether
    an earlier record may be replaced is decided before the files are forked, so
    the record is written unconditionally.

    Parameters
    ----------
    destination_dir : Path
        Directory the record is written into; it must exist.
    ser_data : Mapping[str, Any]
        Full serialized state of the asset or project, as produced by
        ``to_dict()``.
    """
    with (destination_dir / SER_DATA_FILE_NAME).open("w", encoding="utf-8") as fstream:
        yaml.dump(ser_data, fstream)


def write_manifest(destination_dir: Path, files: Iterable[Path]) -> None:
    """Write the files and directories a save expects into its ``manifest.yaml``.

    Listed are the files the save placed or kept there, the record, the manifest
    itself and every directory leading to them, relative to *destination_dir*.
    Anything else found there later was not put there by the save.

    Parameters
    ----------
    destination_dir : Path
        Directory the manifest is written into; it must exist.
    files : Iterable[Path]
        The files the save expects, each lying under *destination_dir*.
    """
    relative_files = {path.relative_to(destination_dir) for path in files}
    relative_files |= {Path(SER_DATA_FILE_NAME), Path(MANIFEST_FILE_NAME)}
    relative_dirs = {
        parent for path in relative_files for parent in path.parents
    } - {Path()}
    manifest = {
        "dirs": sorted(path.as_posix() for path in relative_dirs),
        "files": sorted(path.as_posix() for path in relative_files),
    }
    with (destination_dir / MANIFEST_FILE_NAME).open("w", encoding="utf-8") as fstream:
        yaml.dump(manifest, fstream)


def _resolve_within_dir(base_dir: Path, relative: str | Path) -> Path:
    """Resolve a manifest entry and ensure it does not escape *base_dir*.

    Parameters
    ----------
    base_dir : Path
        Boundary directory the entry must stay within.
    relative : str | Path
        Manifest-recorded relative path.

    Returns
    -------
    Path
        The resolved path inside *base_dir*.

    Raises
    ------
    ValueError
        If *relative* is absolute or resolves outside *base_dir*.
    """
    rel_path = Path(relative)
    if rel_path.is_absolute():
        err_msg = f"Manifest entry {relative!r} must be relative to {base_dir}"
        raise ValueError(err_msg)
    resolved_base = base_dir.resolve()
    resolved_target = (resolved_base / rel_path).resolve()
    if not resolved_target.is_relative_to(resolved_base):
        err_msg = f"Manifest entry {relative!r} escapes {base_dir}"
        raise ValueError(err_msg)
    return resolved_target


def scan_against_manifest(
        destination_dir: Path,
    ) -> tuple[tuple[Path, ...], tuple[Path, ...]]:
    """Find what lies in a saved directory beyond what its manifest expects.

    The tree is walked down through the expected directories only. A directory
    missing from the manifest is logged once and not entered, a file missing
    from it is logged on its own. Nothing is deleted.

    Parameters
    ----------
    destination_dir : Path
        Directory holding the manifest.

    Returns
    -------
    tuple[tuple[Path, ...], tuple[Path, ...]]
        The unexpected directories and the unexpected files, or two empty tuples
        when the directory holds no manifest.
    """
    manifest_path = destination_dir / MANIFEST_FILE_NAME
    if not manifest_path.is_file():
        return (), ()
    with manifest_path.open("r", encoding="utf-8") as fstream:
        manifest = yaml.safe_load(fstream) or {}
    expected_dirs = {
        _resolve_within_dir(destination_dir, item) for item in manifest.get("dirs", [])
    }
    expected_files = {
        _resolve_within_dir(destination_dir, item) for item in manifest.get("files", [])
    }

    unexpected_dirs: list[Path] = []
    unexpected_files: list[Path] = []
    pending = [destination_dir]
    while pending:
        for path in sorted(pending.pop().iterdir()):
            if path.is_dir():
                if path in expected_dirs:
                    pending.append(path)
                else:
                    # its contents are covered by this one entry
                    unexpected_dirs.append(path)
                    logger.info(
                        f"Directory {path} is not in the manifest of {destination_dir}"
                    )
            elif path not in expected_files:
                unexpected_files.append(path)
                logger.info(f"File {path} is not in the manifest of {destination_dir}")
    return tuple(unexpected_dirs), tuple(unexpected_files)


def read_manifest(destination_dir: Path) -> frozenset[Path]:
    """Read the files a save placed or kept in a directory, from its manifest.

    Parameters
    ----------
    destination_dir : Path
        Directory that may hold a manifest.

    Returns
    -------
    frozenset[Path]
        The files the manifest lists, relative to *destination_dir*, the record and
        the manifest among them; empty when the directory holds no manifest.
    """
    manifest_path = destination_dir / MANIFEST_FILE_NAME
    if not manifest_path.is_file():
        return frozenset()
    with manifest_path.open("r", encoding="utf-8") as fstream:
        manifest = yaml.safe_load(fstream) or {}
    resolved_base = destination_dir.resolve()
    return frozenset(
        _resolve_within_dir(resolved_base, item).relative_to(resolved_base)
        for item in manifest.get("files", [])
    )


def last_saved(project_dir: Path) -> datetime | None:
    """Read the time a project directory was last saved into.

    Every save rewrites the record file and nothing else touches it, so its
    modification time is the time of the last save; keeping it there rather than
    in the record means only a save can set it.

    Parameters
    ----------
    project_dir : Path
        Directory of the project.

    Returns
    -------
    datetime | None
        The time of the last save, in UTC, or None when the directory holds no
        record: the project was never saved there, or the directory is gone.
    """
    record_path = project_dir / SER_DATA_FILE_NAME
    if not record_path.is_file():
        return None
    return datetime.fromtimestamp(record_path.stat().st_mtime, tz=UTC)


def read_ser_data(path: Path) -> "SerializedObj":
    """Read the serialized record of an asset or a project from a directory.

    The counterpart of ``write_ser_data``. Callers pass the directory holding the
    record; the record file itself is accepted too.

    Parameters
    ----------
    path : Path
        A directory holding a ``ser_data.yaml``, or that file itself.

    Returns
    -------
    SerializedObj
        The record as it was written, with the paths under the directory it lies
        in still relative to it.

    Raises
    ------
    ValueError
        If the path does not exist, or the directory holds no record file.
    """
    if not path.exists():
        err_msg = f"The path {path} that was provided to read a record from does not exist."
        raise ValueError(err_msg)
    if path.is_file():
        expected_file = path
    else:
        expected_file = path / SER_DATA_FILE_NAME
        if not expected_file.exists() or not expected_file.is_file():
            err_msg = f"The default serialized data file was not found at {expected_file}"
            raise ValueError(err_msg)

    with expected_file.open("r", encoding="utf-8") as fstream:
        return yaml.safe_load(fstream)
