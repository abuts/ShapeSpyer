import sys
from typing import Any

from scripts.bash_cli import call_script
from shapes.project.core import BaseAsset
from shapes.project.files import ProjectFileManager
from shapes.project.sample_model import SampleModel


class AnalysisConfiguration(BaseAsset): ...


class ForceField(BaseAsset): ...


class Analysis(BaseAsset):
    def __init__(
            self,
            sample_model: SampleModel | None = None,
            force_field: ForceField | None = None,
            configuration: AnalysisConfiguration | None = None,
            steps: int = 6,
            **kwargs: Any,
        ) -> None:
        super().__init__(**kwargs)

        self.configuration = configuration or AnalysisConfiguration()
        self.force_field = force_field or ForceField.load("CHARMM36")
        self.steps = steps

        self.sample_model = sample_model

    def equilibrate(self, sample_model_name: str | None = None) -> None:
        if sample_model_name is not None:
            sample_name = sample_model_name
        elif self.sample_model is not None:
            sample_name = self.sample_model.name
        else:
            err_msg = "A valid Sample Model (name) was not provided"
            raise ValueError(err_msg)
        cwd = None
        if sys.platform.startswith("win"):
            err_msg = "The script is not available on Windows"
            raise RuntimeError(err_msg)
        if isinstance(self._manager, ProjectFileManager):
            cwd = self._manager.stage_equilibration(sample_name)
        else:
            err_msg = "Can't run analysis without being assigned to a project"
            raise TypeError(err_msg)

        args = (sample_name, str(0), str(self.steps), str(8), "eq")

        call_script("gmx-equilibrate.bsh", *args, cwd=cwd)
