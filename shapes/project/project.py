from pathlib import Path

from shapes.project.analysis import Analysis
from shapes.project.files import ProjectFileManager
from shapes.project.sample_model import SampleModel
from shapes.project.core import BaseAsset


class Project(BaseAsset):
    def __init__(self, path: str | Path | None = None):
        super().__init__()
        self.title: str = ""
        self.description: str = ""

        self._manager = ProjectFileManager(path)

        self.sample_model = SampleModel()
        self.analysis = Analysis(sample_model=self.sample_model)

    def save(self):
        raise NotImplementedError("Can't be implemented without serialization")

    def save_as(self, path: str | Path):
        raise NotImplementedError("Can't be implemented without serialization")
        self._manager.move_all(path)

    @property
    def summary(self):
        return Summary(self)

    @property
    def path(self):
        return self._manager._items_root


class Summary:
    def __init__(self, project):
        raise NotImplementedError

    def show_report(self):
        raise NotImplementedError
