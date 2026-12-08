"""Locate topology and template resources used by NAMD utilities."""

from pathlib import Path


def find_namd_resource(filename, topology_dir=None):
    """Return the path to a NAMD resource or raise FileNotFoundError."""
    filename = Path(filename)

    if filename.is_absolute():
        if filename.is_file():
            return filename
        raise FileNotFoundError(f"NAMD resource not found: {filename}")

    if topology_dir is not None:
        path = Path(topology_dir) / filename
        if path.is_file():
            return path.resolve()
        raise FileNotFoundError(
            f"NAMD resource '{filename}' not found in "
            f"topology directory '{topology_dir}'."
        )

    candidates = [
        Path.cwd() / "toppar" / filename,
        Path(__file__).resolve().parent / "resources" / "toppar" / filename,
        Path(__file__).resolve().parent.parent
        / "bench" / "NAMD" / "toppar" / filename,
    ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()

    raise FileNotFoundError(
        f"Cannot find NAMD resource '{filename}'. "
        "Provide a topology directory or install the required resources."
    )


def find_toppar_dir(topology_dir=None):
    """Return the directory containing CHARMM36/NAMD force-field resources."""
    if topology_dir is not None:
        path = Path(topology_dir).resolve()
        if path.is_dir():
            return path
        raise FileNotFoundError(f"NAMD toppar directory not found: {topology_dir}")

    candidates = [
        Path.cwd() / "toppar",
        Path(__file__).resolve().parent / "resources" / "toppar",
        Path(__file__).resolve().parent.parent / "bench" / "NAMD" / "toppar",
    ]
    for candidate in candidates:
        if candidate.is_dir():
            return candidate.resolve()

    raise FileNotFoundError(
        "Cannot find NAMD 'toppar' resource directory. "
        "Provide a topology directory or install the required resources."
    )
