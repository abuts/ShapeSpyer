"""Top-level container of the project package.

Defines Project, which holds a sample model together with its analysis and ties the
two to a directory on disk: it saves them there, loads them back from wherever that
directory has been moved, and reports when it was last written.
"""

from datetime import datetime
from pathlib import Path
from typing import Any, Self

from shapes.project.analysis import Analysis
from shapes.project.base import BaseAsset, BaseItem
from shapes.project.files import AppFileManager
from shapes.project.files.library import Library
from shapes.project.files.records import (
    last_saved,
    read_manifest,
    read_ser_data,
    write_ser_data,
)
from shapes.project.sample_model import SampleModel


class Project(BaseItem):
    """A sample model, its analysis, and the directory the two are saved in.

    Saving forks the files of every asset into that directory and writes a record
    beside them, so the directory can be moved and loaded back from anywhere. An
    example is a prefilled project that loads as a new project of the user's own.
    """

    def __init__(
            self,
            title: str = "",
            description: str = "",
            sample_model: SampleModel | None = None,
            analysis: Analysis | None = None,
            path: str | Path | None = None,
            *,
            is_example: bool = False,
            **kwargs: Any,
        ) -> None:
        """Initialize a Project and register the directory it is to be saved in.

        Parameters
        ----------
        title : str, default=""
            Title of the project.
        description : str, default=""
            Free-form description of the project.
        sample_model : SampleModel | None, default=None
            Model to work on; taken from *analysis*, or built empty, when omitted.
        analysis : Analysis | None, default=None
            Analysis of that model; a default one is built when omitted.
        path : str | Path | None, default=None
            Directory to save into; defaults to ``Projects/<full_name>``.
        is_example : bool, default=False
            True to build an example, which is never written back to.
        **kwargs : Any
            Keyword arguments of the base class, such as the name.
        """
        super().__init__(**kwargs)
        self.title: str = title
        self.description: str = description
        self.is_example: bool = is_example

        self._manager = AppFileManager()
        self._manager.register_project(self, Path(path) if path is not None else None)

        if sample_model is None and analysis is not None:
            sample_model = analysis.sample_model
        self.sample_model = sample_model or SampleModel()
        self.analysis = analysis or Analysis(self.sample_model)

    @classmethod
    def load(cls, path: str | Path) -> Self:
        """Load a saved project from its directory.

        Paths in the record are read relative to the directory, so the project loads
        wherever that directory has been moved, and takes it over as its own, in the
        project index too. Its assets go on working in their directories there, as
        after the save that wrote it.

        An example is opened as a new project instead: it drops the flag and keeps the
        directory registered at construction, so nothing is written back to it.

        Parameters
        ----------
        path : str | Path
            The project directory, or the record file inside it.

        Returns
        -------
        Self
            The project, working on the files in its directory.
        """
        path = Path(path)
        project_dir = path if path.is_dir() else path.parent
        project = cls.from_dict(ser_data=read_ser_data(path), root=project_dir)
        if project.is_example:
            project.is_example = False
        else:
            manager = AppFileManager()
            old_dir = manager.register_project(project, project_dir)
            manager.bind_assets(project.collect_nested_paths(), project_dir)
            Library().index_project(project_dir, replaces=old_dir)
        return project

    def save(self) -> None:
        """Save the project into its own directory.

        Assets added since the last save are forked in, the record is rewritten,
        and files the last save placed that no asset holds now are deleted. The
        first save creates the directory and records it in the project index.
        """
        self.save_as(self.path, overwrite=True)

    def save_as(self, path: str | Path, *, overwrite: bool = False) -> None:
        """Save the project into a directory and go on working there.

        The sample model and the analysis, nested assets included, are forked below
        *path* all or nothing and the project goes on with the copies, files already
        under the directory staying where they lie.

        The record is written with relative paths, and the directory takes the
        project's place in the index; an example is registered but stays out of it.
        The previous directory is left on disk untouched.

        Parameters
        ----------
        path : str | Path
            Directory to save into; created, with its parents, if missing.
        overwrite : bool, default=False
            Replace a project saved in *path* and files in the way, deleting the files
            that project held and this save doesn't.

        Raises
        ------
        ValueError
            If *path* already holds a saved project or a taken destination and
            *overwrite* is False, if it is a file, a held file is missing, or several
            files would be stored under the same path.
        """
        project_dir = Path(path)
        self.sample_model.check_files_unlocked()
        self.analysis.check_files_unlocked()
        nested = self.collect_nested_paths()
        previous = read_manifest(project_dir)
        try:
            self._manager.fork_assets(
                None, nested, project_dir, overwrite=overwrite, bind_to_root=True, manifest=True
            )
        except FileExistsError as err:
            err_msg = (
                f"Can't save project {self.name} to {project_dir}, it already holds a"
                " saved project or a file in the way. Use overwrite=True"
            )
            raise ValueError(err_msg) from err
        write_ser_data(project_dir, self.to_dict(root=project_dir))
        self._manager.prune_against_manifest(project_dir, previous)
        old_dir = self._manager.register_project(self, project_dir)
        if not self.is_example:
            Library().index_project(project_dir, replaces=old_dir)

    def collect_nested_paths(self) -> dict[BaseAsset, tuple[Path, ...]]:
        """Map every asset of the project to the paths each holds now.

        The sample model's assets and the analysis's, nested ones included, each
        listed once.

        Returns
        -------
        dict[BaseAsset, tuple[Path, ...]]
            The sample model and the assets in it first, then the analysis's.
        """
        return {
            **self.sample_model.collect_nested_paths(),
            **self.analysis.collect_nested_paths(),
        }

    @property
    def modified(self) -> datetime | None:
        """Time the project was last saved.

        Read from the record in the project's directory, so it changes only when the
        project is saved. Files written into the directory afterwards do not move it.

        Returns
        -------
        datetime | None
            The time of the last save, in UTC, or None if there was none yet.
        """
        return last_saved(self.path)

    @property
    def summary(self) -> "Summary":
        """Report over the project and its results. Not implemented yet.

        Returns
        -------
        Summary
            The report of the project.
        """
        return Summary(self)

    @property
    def path(self) -> Path:
        """Directory the project lives in.

        Returns
        -------
        Path
            The registered directory; it may not exist before the first save.
        """
        return self._manager.locate_project_path(self)


class Summary:
    def __init__(self, project: Project) -> None:
        del project
        raise NotImplementedError

    def show_report(self) -> None:
        raise NotImplementedError
