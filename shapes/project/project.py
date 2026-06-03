from pathlib import Path
from typing import Any, Self

from .analysis import Analysis
from .core import BaseAsset, BaseAssetCollection, BaseItem, SerializedObj
from .files import ProjectFileManager
from .sample_model import SampleModel


class Project(BaseItem):
    def __init__(
            self,
            title: str = "",
            description: str = "",
            sample_model: SampleModel | None = None,
            analysis: Analysis | None = None,
            path: str | Path | None = None,
            **kwargs: Any,
        ) -> None:
        super().__init__(**kwargs)
        self.title: str = title
        self.description: str = description

        self._manager = ProjectFileManager(path)

        self.sample_model = sample_model or SampleModel()
        self.analysis = analysis or Analysis(self.sample_model)

    def __setattr__(self, name: str, value: Any) -> None:
        if (
            name != "_manager"
            and hasattr(self, "_manager")
            and (isinstance(value, (BaseAsset, BaseAssetCollection)))
        ):
            value.change_manager(self._manager)
        return object.__setattr__(self, name, value)

    @classmethod
    def load(cls, path: str | Path) -> Self:
        """Load a project by its path and initialize an instance with the project's
        metadata.

        Parameters
        ----------
        path : str | Path
            The path to the project to load.

        Returns
        -------
        Self
            An instance of the class initialized with the loaded project's metadata.
        """
        metadata = SerializedObj(**ProjectFileManager.load_project(Path(path)))
        return cls.from_dict(ser_data=metadata)

    def save(self) -> None:
        self._manager.save_project(self.to_dict())

    def save_as(self, path: str | Path) -> None:
        self.save()
        self._manager.move_all(path)

    @property
    def summary(self) -> "Summary":
        return Summary(self)

    @property
    def path(self) -> Path:
        return self._manager.project_path


class Summary:
    def __init__(self, project: Project) -> None:
        del project
        raise NotImplementedError

    def show_report(self) -> None:
        raise NotImplementedError
