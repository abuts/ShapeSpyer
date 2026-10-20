import filecmp
import re
from functools import partial
from pathlib import Path
from typing import Any

from typeguard import typechecked

from shapes.project.base import BaseAsset
from shapes.project.base.collection import BaseCollection
from shapes.project.files.staging import Gromacs, Job, stage_equilibration
from shapes.project.sample_model import SampleModel


class AnalysisConfiguration(BaseAsset): ...


class Stage(BaseAsset):
    """One stage of an equilibration: the files ``gmx`` wrote for it.

    Its equilibration names it ``eq<k>`` and publishes the files into its working
    directory while the run goes on, so it keeps that name.
    """

    @BaseAsset.name.setter
    def name(self, value: str) -> None:
        """Refuse a new name: a run may be publishing into the stage's directory.

        Parameters
        ----------
        value : str
            The new name.

        Raises
        ------
        ValueError
            If *value* differs from the stage's name.
        """
        if value != self.name:
            err_msg = f"Stage {self.name} is named by its equilibration and can't be renamed"
            raise ValueError(err_msg)


class ForceField(BaseAsset): ...


class Equilibration(BaseAsset):
    """A staged GROMACS equilibration of a sample model.

    Stage k runs the configuration's ``equil<k>.mdp`` from the previous stage's final
    ``.gro``, or from the model's for stage 0. Each finished stage is an asset.
    """

    def __init__(
            self,
            force_field: ForceField | None = None,
            configuration: AnalysisConfiguration | None = None,
            stages: BaseCollection[Stage] | None = None,
            first_stage: int = 0,
            last_stage: int | None = None,
            threads: int | None = None,
            *,
            restrain_to_box_center: bool = False,
            **kwargs: Any,
        ) -> None:
        """Initialize the equilibration with its inputs, stages and run settings.

        Parameters
        ----------
        force_field : ForceField | None, default=None
            The force field of the topologies. None loads CHARMM36 from the library.
        configuration : AnalysisConfiguration | None, default=None
            Holds each stage's ``equil<k>.mdp``. None takes an empty one.
        stages : BaseCollection[Stage] | None, default=None
            The stages run so far, ``stages[k]`` being stage k. None starts without any.
        first_stage : int, default=0
            The first stage to run.
        last_stage : int | None, default=None
            The last stage to run. None takes the configuration's last.
        threads : int | None, default=None
            Threads for ``mdrun``. None lets it use the cores it may run on.
        restrain_to_box_center : bool, default=False
            Anchor the position restraints of the structure's components at the box
            centre, instead of at their atoms' starting positions.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.force_field = force_field or ForceField.load("CHARMM36")
        self.configuration = configuration or AnalysisConfiguration()
        self.stages = BaseCollection(uniques=True) if stages is None else stages
        self.first_stage = first_stage
        self.last_stage = last_stage
        self.threads = threads
        self.restrain_to_box_center = restrain_to_box_center

    @property
    def first_stage(self) -> int:
        """The first stage the next run starts with.

        Returns
        -------
        int
            Its index, 0 or more.
        """
        return self._first_stage

    @first_stage.setter
    @typechecked
    def first_stage(self, value: int) -> None:
        """Set the first stage the next run starts with.

        Parameters
        ----------
        value : int
            Its index, 0 or more.

        Raises
        ------
        ValueError
            If *value* is negative.
        """
        if value < 0:
            err_msg = f"Stages are numbered from 0, got {value} for the first stage"
            raise ValueError(err_msg)
        self._first_stage = value

    @property
    def last_stage(self) -> int | None:
        """The last stage the next run ends with.

        Returns
        -------
        int | None
            Its index, 0 or more, or None for the configuration's last.
        """
        return self._last_stage

    @last_stage.setter
    @typechecked
    def last_stage(self, value: int | None) -> None:
        """Set the last stage the next run ends with.

        Parameters
        ----------
        value : int | None
            Its index, 0 or more, or None for the configuration's last.

        Raises
        ------
        ValueError
            If *value* is negative.
        """
        if value is not None and value < 0:
            err_msg = f"Stages are numbered from 0, got {value} for the last stage"
            raise ValueError(err_msg)
        self._last_stage = value

    @property
    def threads(self) -> int | None:
        """Threads ``mdrun`` runs on.

        Returns
        -------
        int | None
            The count, 1 or more, or None to let ``mdrun`` use the cores it may run on.
        """
        return self._threads

    @threads.setter
    @typechecked
    def threads(self, value: int | None) -> None:
        """Set the threads ``mdrun`` runs on.

        Parameters
        ----------
        value : int | None
            The count, 1 or more, or None to let ``mdrun`` use the cores it may run on.

        Raises
        ------
        ValueError
            If *value* is below 1.
        """
        if value is not None and value < 1:
            err_msg = f"mdrun needs at least one thread, got {value}"
            raise ValueError(err_msg)
        self._threads = value

    @property
    def stages(self) -> BaseCollection[Stage]:
        """The stages run so far, ``stages[k]`` being stage k.

        A stage holds its files once it has finished. Reading this first registers the
        stages a background run has finished since the last status read.

        Returns
        -------
        BaseCollection[Stage]
            The stages, numbered from 0 without gaps.
        """
        if self._job is not None:
            self._job.locked()
        return self._stages

    @stages.setter
    def stages(self, value: BaseCollection[Stage]) -> None:
        self._stages = value

    @property
    def stage(self) -> int | None:
        """The stage a background run is on now.

        Returns
        -------
        int | None
            Its index, or None without a live run.
        """
        if self._job is None or not self._job.locked():
            return None
        return self._job.step

    def run(self, sample_model: SampleModel, *, background: bool = False) -> None:
        """Run the stages from ``first_stage`` to ``last_stage`` on a model.

        Each stage that finishes is published to ``stages[k]``, replacing an earlier
        run's files. Watch a background run with ``files_locked`` and ``stage``.

        Parameters
        ----------
        sample_model : SampleModel
            The model, holding its ``.gro`` and ``.top``.
        background : bool, default=False
            Run in a daemon thread and return at once, instead of blocking.

        Raises
        ------
        ValueError
            If the model holds no ``.gro`` and ``.top``, the force field no ``.itp``,
            or ``gmx`` can't be used.
        """
        self.check_files_unlocked()
        sample_model.check_files_unlocked()
        name = sample_model.name
        model_files = [
            path for path in sample_model.paths if path.name in {f"{name}.gro", f"{name}.top"}
        ]
        if len(model_files) != 2:
            err_msg = f"{name} holds no assembled .gro and .top; assemble it with a buffer first"
            raise ValueError(err_msg)
        force_field = next(
            (path for path in self.force_field.paths if path.suffix == ".itp"), None
        )
        if force_field is None:
            err_msg = f"Force field {self.force_field.name} holds no .itp"
            raise ValueError(err_msg)
        parameters, start = self._stage_inputs(sample_model)
        config = self._manager.config
        if config.gmx_problem is not None:
            err_msg = f"Can't equilibrate without GROMACS: {config.gmx_problem}"
            raise ValueError(err_msg)
        stage_equilibration(
            self,
            model_files if self.first_stage == 0 else [],
            sample_model.topology_files(),
            force_field,
        )
        self._job = Job(self, "equilibration")
        runs = []
        for k, mdp in parameters.items():
            if k == len(self._stages):
                self._stages.append(Stage(name=f"eq{k}"))
            runs.append((k, mdp, self._job.add_part(self._stages[k])))
        directory = self._manager.locate_asset_dir(self)
        components = [component.name for component in sample_model.structure.components]
        work = partial(
            Equilibration._run_stages,
            gmx=config.gmx_executable,
            thread_mpi=bool(config.gmx_thread_mpi),
            name=name,
            runs=runs,
            top=directory / f"{name}.top",
            start=start or directory / f"{name}.gro",
            center=components if self.restrain_to_box_center else [],
            threads=self.threads,
        )
        self._job.start(work, background=background)

    def _stage_inputs(self, sample_model: SampleModel) -> tuple[dict[int, Path], Path | None]:
        """Find each stage's ``.mdp``, and the ``.gro`` the run starts from.

        Parameters
        ----------
        sample_model : SampleModel
            The model the stages run on.

        Returns
        -------
        tuple[dict[int, Path], Path | None]
            Each stage's ``.mdp`` by its index, in order, and the previous stage's final
            ``.gro``; None for a run from stage 0, which starts from the model's copy.

        Raises
        ------
        ValueError
            If no stage is in the range, a stage's ``.mdp`` is missing, or a run from a
            later stage has no finished previous stage or a model assembled again since.
        """
        found = {
            int(match.group(1)): path
            for path in self.configuration.paths
            if (match := re.fullmatch(r"equil(\d+)\.mdp", path.name))
        }
        first = self.first_stage
        last = max(found, default=-1) if self.last_stage is None else self.last_stage
        if last < first:
            err_msg = f"No stages to run from {first} to {last}; check the configuration"
            raise ValueError(err_msg)
        missing = [f"equil{k}.mdp" for k in range(first, last + 1) if k not in found]
        if missing:
            err_msg = f"The configuration holds no {', '.join(missing)}"
            raise ValueError(err_msg)
        parameters = {k: found[k] for k in range(first, last + 1)}
        if first == 0:
            return parameters, None
        name = sample_model.name
        previous = f"{name}-eq{first - 1}.gro"
        stages = self.stages
        held = stages[first - 1].paths if first <= len(stages) else ()
        start = next((path for path in held if path.name == previous), None)
        if start is None:
            err_msg = f"Stage {first - 1} hasn't finished, so stage {first} can't start"
            raise ValueError(err_msg)
        model_top = next(path for path in sample_model.paths if path.name == f"{name}.top")
        copied_top = next((path for path in self.paths if path.name == f"{name}.top"), None)
        if copied_top is None or not filecmp.cmp(model_top, copied_top, shallow=False):
            err_msg = f"{name} was assembled again since stage 0 ran; run from stage 0"
            raise ValueError(err_msg)
        return parameters, start

    @staticmethod
    def _run_stages(
        job: Job,
        *,
        gmx: str,
        thread_mpi: bool,
        name: str,
        runs: list[tuple[int, Path, Path]],
        top: Path,
        start: Path,
        center: list[str],
        threads: int | None,
    ) -> dict[str, Path | None]:
        """Run each stage in the job's scratch, publishing it once finished.

        Parameters
        ----------
        job : Job
            The equilibration's job.
        gmx : str
            The GROMACS program.
        thread_mpi : bool
            Whether the program is a thread-MPI build.
        name : str
            The model's name, which the stages' files take.
        runs : list[tuple[int, Path, Path]]
            Each stage's index, ``.mdp`` and directory, in order.
        top : Path
            The copied ``.top``, beside the ``toppar/`` it includes.
        start : Path
            The ``.gro`` the first stage starts from.
        center : list[str]
            Residues whose restraints are anchored at the box centre; empty for none.
        threads : int | None
            Threads for ``mdrun``; None lets it choose.

        Returns
        -------
        dict[str, Path | None]
            No outputs of the equilibration's own: the stages hold them.
        """
        gromacs = Gromacs(job, gmx)
        for k, mdp, directory in runs:
            job.step = k
            deffnm = job.scratch / f"eq{k}" / f"{name}-eq{k}"
            gromacs.grompp(mdp, start, top, deffnm, center)
            gromacs.mdrun(deffnm, threads, thread_mpi=thread_mpi)
            job.publish(deffnm.parent, directory)
            start = directory / f"{deffnm.name}.gro"
        return {}


class Analysis(BaseAsset):
    """A sample model and its equilibration."""

    def __init__(
            self,
            sample_model: SampleModel | None = None,
            equilibration: Equilibration | None = None,
            **kwargs: Any,
        ) -> None:
        """Initialize the analysis with its model and equilibration.

        Parameters
        ----------
        sample_model : SampleModel | None, default=None
            The model analysed.
        equilibration : Equilibration | None, default=None
            The model's equilibration. None builds one with the library's CHARMM36.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.sample_model = sample_model
        self.equilibration = equilibration or Equilibration()
