"""Settings kept between sessions: the app's directories, its GROMACS program and index.

The settings live in a YAML file: ``config.yaml`` in the per-user config directory,
else ``shapespyer.yaml`` beside the installation, for a read-only or missing home
directory. With no file found, the defaults apply.
"""

import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import platformdirs
import yaml

APP_NAME = "Shapespyer"
APP_AUTHOR = "SimNavi"


def _is_readable_file(path: Path) -> bool:
    """Tell whether a file exists and may be opened for reading.

    Parameters
    ----------
    path : Path
        The file to check.

    Returns
    -------
    bool
        False when the file is missing or its permissions forbid reading it, or its
        directory is not accessible or mounted.
    """
    try:
        if not path.is_file():
            return False
        with path.open("rb"):
            pass
    except OSError:
        return False
    return True


def _is_dir(path: Path) -> bool:
    """Tell whether a directory exists and its parent may be looked into.

    Parameters
    ----------
    path : Path
        The path to check.

    Returns
    -------
    bool
        False when the path is missing or not a directory, or its parent is not
        accessible or mounted.
    """
    try:
        return path.is_dir()
    except OSError:
        return False


class Config:
    """Application directories, GROMACS program and asset index, kept in a config file.

    The settings are read on construction and written back by ``save``; one left
    out of the file takes its default. The file manager reads the directories and
    the library the index URL once, so they change from the next session; the
    GROMACS program, at once.
    """

    def __init__(self, file: Path | None = None) -> None:
        """Read the settings from a config file, looking it up when none is given.

        The lookup takes the first readable of ``config.yaml`` in the per-user config
        directory, e.g. ``~/.config/Shapespyer`` on Linux, and ``shapespyer.yaml``
        beside the installation. A file that cannot be read holds no settings.

        Parameters
        ----------
        file : Path | None, default=None
            The config file to use instead of looking one up, ``~`` expanded; it may
            not exist yet.

        Raises
        ------
        IsADirectoryError
            If *file* is a directory.
        ValueError
            If the config file is not valid YAML, such as one not encoded in UTF-8.
        TypeError
            If the config file holds something other than a mapping of settings, such
            as a list.
        """
        if file is None:
            file = next((path for path in self._candidates() if _is_readable_file(path)), None)
        else:
            file = file.expanduser()
            if _is_dir(file):
                err_msg = f"Config file {file} is a directory, a file is expected"
                raise IsADirectoryError(err_msg)
        self._file = file.resolve() if file is not None else None

        self._settings: dict[str, Any] = {}
        if self._file is not None and _is_readable_file(self._file):
            with self._file.open("r", encoding="utf-8") as fstream:
                try:
                    settings = yaml.safe_load(fstream) or {}
                except (yaml.YAMLError, UnicodeDecodeError) as err:
                    err_msg = f"Config file {self._file} is not valid YAML"
                    raise ValueError(err_msg) from err
            if not isinstance(settings, dict):
                err_msg = (
                    f"Config file {self._file} holds a {type(settings).__name__},"
                    " a mapping of settings is expected"
                )
                raise TypeError(err_msg)
            self._settings = settings
        self._gmx_check: tuple[str, str | None, str | None, bool | None] | None = None

    @staticmethod
    def _candidates() -> tuple[Path, Path]:
        """List the config files looked up, in order, whether or not they exist.

        Returns
        -------
        tuple[Path, Path]
            The user config file, then the one beside the installation: in the
            directory of a frozen application's executable, or in the Python
            environment it is installed into.
        """
        user_dir = platformdirs.user_config_dir(APP_NAME, APP_AUTHOR, roaming=True)
        install_dir = (
            Path(sys.executable).parent if getattr(sys, "frozen", False) else Path(sys.prefix)
        )
        return Path(user_dir) / "config.yaml", install_dir / "shapespyer.yaml"

    @property
    def file(self) -> Path | None:
        """Config file the settings were read from and are saved to.

        Returns
        -------
        Path | None
            The file, resolved, or None when none was given or found; ``save`` then
            picks one.
        """
        return self._file

    def _get_dir(self, key: str) -> Path | None:
        """Read a directory setting, resolving a relative one.

        A relative path is taken against the config file's directory, or against the
        working directory when there is no file.

        Parameters
        ----------
        key : str
            The setting to read.

        Returns
        -------
        Path | None
            The directory, resolved, or None when the setting is not set.

        Raises
        ------
        TypeError
            If the setting is not a path, such as a number.
        """
        value = self._settings.get(key)
        if value is None:
            return None
        if not isinstance(value, str):
            err_msg = (
                f"Setting {key} in config file {self._file} is {value!r}, a directory"
                " path is expected; quote it if YAML read the path as a number or boolean"
            )
            raise TypeError(err_msg)
        path = Path(value).expanduser()
        if not path.is_absolute() and self._file is not None:
            path = self._file.parent / path
        return path.resolve()

    def _set_dir(self, key: str, path: Path | str | None) -> None:
        """Set a directory setting, or drop it for None, so its default applies.

        Parameters
        ----------
        key : str
            The setting to set.
        path : Path | str | None
            The directory, a relative one read against the working directory.
        """
        if path is None:
            self._settings.pop(key, None)
        else:
            self._settings[key] = str(Path(path).expanduser().resolve())

    @property
    def app_path(self) -> Path:
        """Directory the application stores its files in.

        Set it to a directory, or to None to go back to the default.

        Returns
        -------
        Path
            The directory set, or the per-user data directory, e.g.
            ``~/.local/share/Shapespyer`` on Linux; resolved, it may not exist yet.
        """
        app_path = self._get_dir("app_path")
        if app_path is not None:
            return app_path
        user_dir = platformdirs.user_data_dir(APP_NAME, APP_AUTHOR, roaming=True)
        return Path(user_dir).resolve()

    @app_path.setter
    def app_path(self, path: Path | str | None) -> None:
        self._set_dir("app_path", path)

    @property
    def projects_path(self) -> Path:
        """Directory new projects are saved in by default.

        Set it to a directory, or to None to go back to the default, which follows
        ``app_path``.

        Returns
        -------
        Path
            The directory set, or ``Projects/`` in ``app_path``; resolved, it may not
            exist yet.
        """
        projects_path = self._get_dir("projects_path")
        if projects_path is not None:
            return projects_path
        return self.app_path / "Projects"

    @projects_path.setter
    def projects_path(self, path: Path | str | None) -> None:
        self._set_dir("projects_path", path)

    @property
    def index_url(self) -> str:
        """URL of the asset library's remote index, fetched when the library starts.

        Set it to a URL, or to None to go back to the default. The library reads it once,
        so a change applies from the next session.

        Returns
        -------
        str
            The URL set, or the index on the ``main`` branch of the Shapespyer repository.

        Raises
        ------
        TypeError
            If the setting is not a string, such as a number.
        """
        url = self._settings.get("index_url")
        if url is None:
            return "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/index.yml"
        if not isinstance(url, str):
            err_msg = (
                f"Setting index_url in config file {self._file} is {url!r}, a URL is"
                " expected"
            )
            raise TypeError(err_msg)
        return url

    @index_url.setter
    def index_url(self, url: str | None) -> None:
        if url is None:
            self._settings.pop("index_url", None)
        else:
            self._settings["index_url"] = url

    @property
    def gmx_executable(self) -> str:
        """GROMACS program that sample-model assembly and equilibration run.

        Set it to a program name, looked up on ``PATH``, or to a path, or to None to go
        back to the default.

        Returns
        -------
        str
            The program set, ``~`` expanded, or ``gmx``.

        Raises
        ------
        TypeError
            If the setting is not a string, such as a number.
        """
        program = self._settings.get("gmx_executable")
        if program is None:
            return "gmx"
        if not isinstance(program, str):
            err_msg = (
                f"Setting gmx_executable in config file {self._file} is {program!r}, a"
                " program name or path is expected"
            )
            raise TypeError(err_msg)
        return str(Path(program).expanduser())

    @gmx_executable.setter
    def gmx_executable(self, program: Path | str | None) -> None:
        if program is None:
            self._settings.pop("gmx_executable", None)
        else:
            self._settings["gmx_executable"] = str(program)

    def _check_gmx(self) -> tuple[str | None, str | None, bool | None]:
        """Run the GROMACS program with ``--version``, once per program set.

        Returns
        -------
        tuple[str | None, str | None, bool | None]
            The version the program reports, or None; why it is None, or None when the
            program works; and whether it is a thread-MPI build, None when it can't run.
        """
        program = self.gmx_executable
        if self._gmx_check is not None and self._gmx_check[0] == program:
            return self._gmx_check[1:]
        version: str | None = None
        problem: str | None = None
        thread_mpi: bool | None = None
        resolved = shutil.which(program)
        if resolved is None:
            problem = f"{program} not found"
        else:
            try:
                result = subprocess.run(
                    [resolved, "--version"],
                    capture_output=True,
                    text=True,
                    errors="replace",
                    timeout=30,
                    check=True,
                )
            except (OSError, subprocess.SubprocessError) as err:
                problem = f"{program} --version failed: {err}"
            else:
                lines = (result.stdout + result.stderr).splitlines()
                version = next(
                    (
                        line.split(":", 1)[1].strip()
                        for line in lines
                        if line.strip().startswith("GROMACS version:")
                    ),
                    None,
                )
                if version is None:
                    problem = f"{program} --version reported no GROMACS version"
                else:
                    thread_mpi = any(
                        line.split(":", 1)[1].strip() == "thread_mpi"
                        for line in lines
                        if line.strip().startswith("MPI library:")
                    )
        self._gmx_check = (program, version, problem, thread_mpi)
        return version, problem, thread_mpi

    @property
    def gmx_version(self) -> str | None:
        """Version of GROMACS that ``gmx_executable`` runs.

        Worked out on the first read by running the program with ``--version``, and
        kept until ``gmx_executable`` changes.

        Returns
        -------
        str | None
            The version the program reports, or None when it can't be run;
            ``gmx_problem`` then says why.
        """
        return self._check_gmx()[0]

    @property
    def gmx_problem(self) -> str | None:
        """Reason the GROMACS program can't be run.

        Returns
        -------
        str | None
            Why ``gmx_version`` is None, such as the program not being found, or None
            when it works.
        """
        return self._check_gmx()[1]

    @property
    def gmx_thread_mpi(self) -> bool | None:
        """Whether the GROMACS program is a thread-MPI build.

        Read from the ``MPI library:`` line of ``--version``, along with ``gmx_version``.
        A thread-MPI build sets its thread count with ``mdrun -nt``; an MPI build, such
        as ``gmx_mpi``, with ``-ntomp``.

        Returns
        -------
        bool | None
            True for ``thread_mpi``, False for any other library, or None when the
            program can't be run.
        """
        return self._check_gmx()[2]

    def save(self) -> None:
        """Write the settings to the config file, creating it if missing.

        The settings that are set are written with any other keys the file held, in
        its order; comments are lost. With no file, the first of the two files looked
        up that can be written becomes the file.

        Raises
        ------
        PermissionError
            If the file cannot be written, or with no file, neither of the two can.
        """
        targets = (self._file,) if self._file is not None else self._candidates()
        last_err: OSError | None = None
        for target in targets:
            try:
                target.parent.mkdir(parents=True, exist_ok=True)
                with target.open("w", encoding="utf-8") as fstream:
                    yaml.safe_dump(self._settings, fstream, sort_keys=False)
            except OSError as err:
                last_err = err
                continue
            self._file = target.resolve()
            return
        names = ", ".join(str(target) for target in targets)
        err_msg = f"Could not write the config to any of: {names}"
        raise PermissionError(err_msg) from last_err
