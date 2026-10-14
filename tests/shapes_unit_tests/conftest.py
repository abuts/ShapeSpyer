"""Suite-wide isolation of the AppFileManager and Library singletons.

BaseAsset.__init__ constructs AppFileManager(), so merely creating a Solvent or a
Component reaches for the singleton, and whoever builds it first decides where it
points: __new__ returns the existing instance and __init__ early-returns on
_initialized, so any later arguments are ignored. Library works the same way. Left
unguarded, the first construction in a run is the default one, which is the user's
own config and data directories plus a Library.sync(all_remote=True) over the
network.

The fixtures below build one offline manager and library per session and make them
the live singletons at the start of every test, whatever ran before. Tests needing
their own app directory or library stay free to delete a singleton and rebuild it:
the guard restores the session ones for the test that follows.
"""
from collections.abc import Iterator
from pathlib import Path

import pytest

from shapes.project.files import AppFileManager
from shapes.project.files.library import Index, Library


@pytest.fixture
def offline_library(tmp_path: Path) -> Library:
    """A Library with both indices empty and no remote to download from.

    Network-safety contract:
    - Neither Index is constructed with a url=, so pooch is never called to fetch
      an index file.
    - Both indices are injected into Library, bypassing the default constructor
      branch that creates a remote Index with a hardcoded URL.
    - The remote index starts empty (no yaml file on disk), so find() and find_all()
      never reach the _retrieve_remote branch that would trigger a pooch download.
    - With its remote index injected, it never syncs on construction.

    Its entries go to tmp_path / "app" / "LocalAssets", where the default library
    would put them under the config_file fixture. The live library is replaced by it,
    so Library() returns it for the rest of the test.
    """
    if hasattr(Library, "_instance"):
        del Library._instance
    idx_path = tmp_path / "indices"
    idx_path.mkdir()
    return Library(
        Index(file_name="remote.yaml", path=idx_path),
        Index(file_name="local.yaml", path=idx_path),
        tmp_path / "app" / "LocalAssets",
    )


@pytest.fixture
def config_file(tmp_path: Path) -> Path:
    """A config file putting the app directory at tmp_path / "app".

    Handed to AppFileManager, it keeps the manager off the user's own config file
    and the platformdirs default directories, whatever the config file holds. Its
    GROMACS program, tmp_path / "no-gmx", doesn't exist, so no test can run gmx.
    """
    config_file = tmp_path / "config.yaml"
    config_file.write_text(
        f"app_path: app\ngmx_executable: {tmp_path / 'no-gmx'}\n", encoding="utf-8"
    )
    return config_file


@pytest.fixture
def fresh_file_manager(config_file: Path, offline_library: Library) -> Iterator[AppFileManager]:
    """A fresh AppFileManager in tmp_path / "app", with the offline library live.

    The manager singleton is dropped before the test, so the test gets one of its own
    on the config_file fixture, and again after it; the guard restores the session
    manager for the test that follows. The network-safety contract lives on the
    offline_library fixture.
    """
    del offline_library  # requested for building it, which makes it the live library
    if hasattr(AppFileManager, "_instance"):
        del AppFileManager._instance
    yield AppFileManager(config_file)
    if hasattr(AppFileManager, "_instance"):
        del AppFileManager._instance


@pytest.fixture(scope="session")
def offline_session_config_file(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A config file putting the session's app directory in a session temp directory.

    Neither the user's config file nor the platformdirs default directories are used.
    Its GROMACS program, no-gmx beside it, doesn't exist, so no test can run gmx.
    """
    config_file = tmp_path_factory.mktemp("config") / "config.yaml"
    config_file.write_text(
        f"app_path: app\ngmx_executable: {config_file.parent / 'no-gmx'}\n",
        encoding="utf-8",
    )
    return config_file


@pytest.fixture(scope="session")
def offline_session_library(
    tmp_path_factory: pytest.TempPathFactory, offline_session_config_file: Path
) -> Library:
    """An empty library in the session's app directory, with no remote to download from.

    Network-safety contract:
    - Both indices are constructed without a url=, so pooch is never called to fetch
      an index file.
    - The indices are injected into Library, bypassing the default constructor
      branch that creates a remote Index with a hardcoded URL, and with it the sync
      on construction.
    - Because the remote Index starts empty (no yaml file on disk), find() and
      find_all() never reach the _retrieve_remote branch that would trigger a
      pooch download.
    """
    if hasattr(Library, "_instance"):
        del Library._instance
    idx_path = tmp_path_factory.mktemp("indices")
    remote = Index(file_name="remote.yaml", path=idx_path)
    local = Index(file_name="local.yaml", path=idx_path)
    return Library(remote, local, offline_session_config_file.parent / "app" / "LocalAssets")


@pytest.fixture(scope="session")
def offline_app_file_manager(offline_session_config_file: Path) -> AppFileManager:
    """An AppFileManager on the session's config file."""
    if hasattr(AppFileManager, "_instance"):
        del AppFileManager._instance
    return AppFileManager(offline_session_config_file)


@pytest.fixture(autouse=True)
def _isolate_app_file_manager(
    offline_app_file_manager: AppFileManager, offline_session_library: Library
) -> None:
    """Point the singletons at the offline manager and library before every test.

    A test or fixture that builds its own manager or library leaves behind either
    its own instance or, if it deletes the attribute on teardown, none at all, so
    the singletons are re-pointed per test rather than once per session. _instance
    is written directly because neither class offers a public way to reset it; the
    existing fixtures delete the same attribute.
    """
    AppFileManager._instance = offline_app_file_manager
    Library._instance = offline_session_library
