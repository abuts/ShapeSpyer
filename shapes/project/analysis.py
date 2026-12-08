import filecmp
import json
import re
import sys
import time
from collections.abc import Sequence
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import sinccity
from tqdm import tqdm
from typeguard import typechecked

from shapes.project.base import BaseAsset
from shapes.project.base.collection import BaseCollection
from shapes.project.files.staging import Gromacs, Job, stage_equilibration
from shapes.project.sample_model import SampleModel

if TYPE_CHECKING:
    from matplotlib.axes import Axes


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

    @property
    def final_structure(self) -> Path | None:
        """The ``.gro`` the stage ended with: the one ending in ``-<stage name>.gro``.

        This leaves out the ``-posres.gro`` a stage holds when its restraints are
        anchored at the box centre.

        Returns
        -------
        Path | None
            The final ``.gro``, or None while the stage holds none.
        """
        return next((path for path in self.paths if path.name.endswith(f"-{self.name}.gro")), None)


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
        self._sample_model: SampleModel | None = None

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

    @property
    def progress(self) -> int | None:
        """How far ``mdrun`` is through the stage a background run is on now.

        Read from the job's ``console``: the step in ``mdrun``'s progress row, which
        also says when the stage will finish, over the steps it prints at its start.

        Returns
        -------
        int | None
            The percentage, 0 to 100; None without a live run, while ``grompp``
            prepares a stage, before the first progress row, or for an energy
            minimisation or a run without a step limit, which print no such count.
        """
        if self.stage is None:
            return None
        total = step = None
        for row in self._job.console:
            if row.startswith("$ "):
                total = step = None
            elif found := re.match(r"(\d+) steps,", row):
                total = int(found.group(1))
            elif found := re.match(r"step (\d+)", row):
                step = int(found.group(1))
        if not total or step is None:
            return None
        return 100 * step // total

    def set_sample_model(self, sample_model: SampleModel | None) -> None:
        """Link the sample model the equilibration runs on.

        The equilibration's owner, an analysis, calls this with its project's model.
        The model is linked, not owned: it isn't saved with the equilibration, and its
        owner links it again on load.

        Parameters
        ----------
        sample_model : SampleModel | None
            The model, holding its ``.gro`` and ``.top`` once assembled; None unlinks.
        """
        self._sample_model = sample_model

    def run(
            self,
            *,
            background: bool = False,
            monitor_progress: bool = False,
        ) -> None:
        """Run the stages from ``first_stage`` to ``last_stage`` on the linked model.

        Each stage that finishes is published to ``stages[k]``, replacing an earlier
        run's files. Watch a background run with ``files_locked``, ``stage`` and
        ``progress``.

        Parameters
        ----------
        background : bool, default=False
            Run in a daemon thread and return at once, instead of blocking.
        monitor_progress : bool, default=False
            Show a progress bar in the Jupyter cell and return once the run has ended,
            whatever *background* says. An interrupt of the cell cancels the run.

        Raises
        ------
        ValueError
            If no model is linked, or it holds no ``.gro`` and ``.top``, or several of
            either, the force field no ``.itp``, or ``gmx`` can't be used; also if
            *monitor_progress* is set outside a Jupyter notebook.
        """
        if monitor_progress:
            try:
                shell = get_ipython().__class__.__name__
            except NameError:
                shell = None
            if shell != "ZMQInteractiveShell":
                err_msg = "monitor_progress shows a Jupyter widget, so it needs a notebook"
                raise ValueError(err_msg)
        self.check_files_unlocked()
        sample_model = self._sample_model
        if sample_model is None:
            err_msg = f"{self.name} has no sample model; give it one with set_sample_model"
            raise ValueError(err_msg)
        sample_model.check_files_unlocked()
        name = sample_model.name
        model_gro = sample_model.file_with_suffix(".gro")
        model_top = sample_model.file_with_suffix(".top")
        if model_gro is None or model_top is None:
            err_msg = f"{name} holds no assembled .gro and .top; assemble it with a buffer first"
            raise ValueError(err_msg)
        force_field = self.force_field.file_with_suffix(".itp")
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
            [model_gro, model_top] if self.first_stage == 0 else [],
            sample_model.topology_files(),
            force_field,
        )
        self._job = Job(self, "equilibration")
        runs = []
        initial_stage_count = len(self._stages)
        for k, mdp in parameters.items():
            if k == len(self._stages):
                self._stages.append(Stage(name=f"eq{k}"))
            runs.append((k, mdp, self._job.add_part(self._stages[k])))
        components = [component.name for component in sample_model.structure.components]
        work = partial(
            Equilibration._run_stages,
            gmx=config.gmx_executable,
            thread_mpi=bool(config.gmx_thread_mpi),
            name=name,
            runs=runs,
            # the copies stage_equilibration made, or kept for a run from a later stage
            top=self.file_with_suffix(".top"),
            start=start or self.file_with_suffix(".gro"),
            center=components if self.restrain_to_box_center else [],
            threads=self.threads,
        )
        try:
            self._job.start(work, background=background or monitor_progress)
        except BaseException:
            del self._stages[initial_stage_count:]
            raise
        if monitor_progress:
            self._monitor_progress(max(parameters))

    def _monitor_progress(self, last: int) -> None:
        """Show a background run's progress in a text bar until it ends.

        Boxes stand for the configuration's stages: ``·`` for one outside this run,
        ``▰`` for a finished one and ``▱`` for one to come, the running one flashing.
        The bar and its times are the running stage's own, from ``progress``, and
        start over with each stage. It is one line on stdout, redrawn in place, so it
        takes the colours of the cell or terminal. A cancelled or failed run leaves it
        where it stopped, its filled part drawn with X.

        Parameters
        ----------
        last : int
            The run's last stage.

        Raises
        ------
        RuntimeError
            If the run failed, with the job's error as the message.
        KeyboardInterrupt
            If the cell is interrupted, once the run is cancelled.
        """
        first = self.first_stage
        count = 1 + max(
            int(found.group(1))
            for path in self.configuration.paths
            if (found := re.fullmatch(r"equil(\d+)\.mdp", path.name))
        )
        bar = tqdm(
            total=100,
            bar_format="{desc} {percentage:3.0f}%|{bar}| [{elapsed}<{remaining}]",
            file=sys.stdout,
            ncols=100,
        )
        k, current = first, "▱"
        try:
            while self.files_locked:
                stage = self.stage
                if stage is not None and stage != k:
                    # Each stage gets its own percentage and times
                    bar.reset()
                    k = stage
                # The running stage's box flashes
                current = "▰" if current == "▱" else "▱"
                bar.n = self.progress or 0
                bar.set_description(
                    f"{'·' * first}{'▰' * (k - first)}{current}"
                    f"{'▱' * (last - k)}{'·' * (count - last - 1)} eq{k}",
                    refresh=False,
                )
                bar.refresh()
                time.sleep(1)
            if self._job.error is None:
                bar.n = bar.total
        except KeyboardInterrupt:
            self._job.cancel()
            raise
        finally:
            if bar.n == bar.total:
                k, current = last, "▰"
            else:
                # The filled part turns to X, as the widget bar turned red
                bar.ascii = " X"
                current = "▱"
            bar.set_description(
                f"{'·' * first}{'▰' * (k - first)}{current}"
                f"{'▱' * (last - k)}{'·' * (count - last - 1)} eq{k}",
                refresh=False,
            )
            bar.close()
        if self._job.error is not None:
            raise RuntimeError(self._job.error)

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
        stages = self.stages
        start = stages[first - 1].final_structure if first <= len(stages) else None
        if start is None:
            err_msg = f"Stage {first - 1} hasn't finished, so stage {first} can't start"
            raise ValueError(err_msg)
        model_top = sample_model.file_with_suffix(".top")
        copied_top = self.file_with_suffix(".top")
        if copied_top is None or not filecmp.cmp(model_top, copied_top, shallow=False):
            err_msg = (
                f"{sample_model.name} was assembled again since stage 0 ran; run from stage 0"
            )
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


@dataclass
class DataSet1D:
    """A curve as plain arrays, like ``easyreflectometry.data.DataSet1D``.

    Attributes
    ----------
    name : str
        The curve's name.
    x : np.ndarray
        The x values.
    y : np.ndarray
        The y values, one per x.
    x_label : str, default="q (Å⁻¹)"
        The x axis label.
    y_label : str, default="I(q) (cm⁻¹)"
        The y axis label.
    """

    name: str
    x: np.ndarray
    y: np.ndarray
    x_label: str = "q (Å⁻¹)"
    y_label: str = "I(q) (cm⁻¹)"


class SansCurve(BaseAsset):
    """The SANS curve I(q) of a sample model's aggregate, from the model or a stage.

    SincCity computes it from the source's ``.gro`` in the job's child process. The
    aggregate is the model's structure components, whose elements come from their
    topology masses. The curve is kept as the asset's ``<name>.dat``, with
    ``<name>.json`` beside it: SincCity's settings record, its notes and the
    mass-weighted radius of gyration. The files stay with the project, so a loaded
    project shows the curve without computing it again.
    """

    # The settings a new curve takes, for callers that show them before one exists
    DEFAULT_Q_MIN: float = 0.002
    DEFAULT_Q_MAX: float = 0.2
    DEFAULT_Q_POINTS: int = 256
    DEFAULT_SOLVENT_SLD: float = -0.56
    DEFAULT_SIZE_SPREAD: float = 0.25
    DEFAULT_KERNEL: str = "auto"

    def __init__(
            self,
            source: SampleModel | Stage | None = None,
            *,
            q_min: float = DEFAULT_Q_MIN,
            q_max: float = DEFAULT_Q_MAX,
            q_points: int = DEFAULT_Q_POINTS,
            q_log: bool = True,
            solvent_sld: float = DEFAULT_SOLVENT_SLD,
            deuterated: Sequence[str] = (),
            size_spread: float = DEFAULT_SIZE_SPREAD,
            scale: float = 1.0,
            background: float = 0.0,
            kernel: str = DEFAULT_KERNEL,
            **kwargs: Any,
        ) -> None:
        """Initialize the curve with its source and settings.

        Parameters
        ----------
        source : SampleModel | Stage | None, default=None
            What the curve is computed from: a sample model, or a finished stage of its
            equilibration.
        q_min : float, default=DEFAULT_Q_MIN
            The smallest q, in Å⁻¹.
        q_max : float, default=DEFAULT_Q_MAX
            The largest q, in Å⁻¹.
        q_points : int, default=DEFAULT_Q_POINTS
            The number of q values.
        q_log : bool, default=True
            Space the q values evenly on a log scale, instead of a linear one.
        solvent_sld : float, default=DEFAULT_SOLVENT_SLD
            The SLD of the solvent, in 10⁻⁶ Å⁻², buffer salts included: -0.56 for H2O,
            6.36 for D2O.
        deuterated : Sequence[str], default=()
            The components whose hydrogen is deuterium.
        size_spread : float, default=DEFAULT_SIZE_SPREAD
            Relative standard deviation of the aggregate's size, a Gaussian over 35
            sizes within ±3 standard deviations; 0 computes a single size.
        scale : float, default=1.0
            Multiplies the curve: the aggregates' volume fraction.
        background : float, default=0.0
            A flat background, in cm⁻¹.
        kernel : str, default=DEFAULT_KERNEL
            How SincCity sums the Debye formula. ``"auto"`` takes the histogram for
            atoms: exact to about 1e-4 for any shape, about 2 s for 11,000 atoms and
            growing with the square of their number, about 3 min for 100,000 and 50 min
            for 400,000. ``"average"`` (⟨A⟩²) takes about 1 s at any size, but is exact
            only for spherically symmetric aggregates. ``"pairs"`` sums every pair at
            every q, exact to the last digit, about 25 s for 8,000 atoms.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.source = source
        self.q_min = q_min
        self.q_max = q_max
        self.q_points = q_points
        self.q_log = q_log
        self.solvent_sld = solvent_sld
        self.deuterated = tuple(deuterated)
        self.size_spread = size_spread
        self.scale = scale
        self.background = background
        self.kernel = kernel

    @property
    def data(self) -> DataSet1D | None:
        """The curve the last calculation wrote.

        Returns
        -------
        DataSet1D | None
            q and I read from the asset's ``.dat``, or None before a calculation.
        """
        dat = self._output(".dat")
        if dat is None:
            return None
        loaded = np.loadtxt(dat, delimiter=",", ndmin=2)
        return DataSet1D(self.name, loaded[:, 0], loaded[:, 1])

    @property
    def notes(self) -> tuple[str, ...]:
        """What SincCity noted while reading and calculating, such as guessed elements.

        Returns
        -------
        tuple[str, ...]
            The notes of the last calculation; empty before one.
        """
        record = self._record()
        return tuple(record["notes"]) if record else ()

    @property
    def rg(self) -> float | None:
        """The radius of gyration of the aggregate, weighted by mass.

        Returns
        -------
        float | None
            Rg in Å from the last calculation, or None before one.
        """
        record = self._record()
        return record["rg"] if record else None

    def calculate(self, sample_model: SampleModel, *, background: bool = False) -> None:
        """Compute the curve from the source into the asset's ``.dat`` and ``.json``.

        The aggregate is the model's structure components. A model source is read from
        its ``.gro``, a stage source from its ``final_structure``. The job
        logs to ``scattering.log`` and works in ``scattering.tmp/``; SincCity runs in
        its child process. In the background, read ``files_locked`` until False, then
        ``job.error``; ``job.cancel()`` stops it.

        Parameters
        ----------
        sample_model : SampleModel
            The model of the source: its components make the aggregate and give the
            masses.
        background : bool, default=False
            Run in the background and return at once, instead of blocking.

        Raises
        ------
        ValueError
            If the curve has no source, the source holds no such ``.gro``, or a
            component's topology can't give its masses.
        """
        self.check_files_unlocked()
        if self.source is None:
            err_msg = f"{self.name} has no source to compute from"
            raise ValueError(err_msg)
        if isinstance(self.source, Stage):
            gro = self.source.final_structure
        else:
            gro = self.source.file_with_suffix(".gro")
        if gro is None:
            err_msg = f"{self.source.name} holds no .gro; assemble or equilibrate first"
            raise ValueError(err_msg)
        components = sample_model.structure.components
        masses = {
            component.name: component_masses
            for component in components
            if (component_masses := component.masses) is not None
        }
        self._job = Job(self, "scattering")
        work = partial(
            SansCurve._compute,
            structure=gro,
            residues=[component.name for component in components],
            masses=masses,
            q_grid=(self.q_min, self.q_max, self.q_points, "log" if self.q_log else "linear"),
            params={
                "sld_solvent": self.solvent_sld,
                "deuterated": list(self.deuterated),
                "size_pd": self.size_spread,
                "scale": self.scale,
                "background": self.background,
                "kernel": self.kernel,
            },
        )
        self._job.start(work, background=background)

    def plot(self, ax: "Axes | None" = None) -> "Axes":
        """Draw the curve as log-log I(q).

        Parameters
        ----------
        ax : Axes | None, default=None
            The axes to draw on, to overlay curves. None draws on new ones.

        Returns
        -------
        Axes
            The axes drawn on.

        Raises
        ------
        ValueError
            If the curve was not calculated yet.
        """
        # pyplot is imported here, not at the top: importing it costs about a quarter of
        # a second, which every import of shapes.project would pay, the app included,
        # while only notebooks plot
        import matplotlib.pyplot as plt  # noqa: PLC0415

        data = self.data
        if data is None:
            err_msg = f"{self.name} has no curve yet; calculate it first"
            raise ValueError(err_msg)
        if ax is None:
            _, ax = plt.subplots()
        ax.loglog(data.x, data.y, label=data.name)
        ax.set_xlabel(data.x_label)
        ax.set_ylabel(data.y_label)
        ax.legend()
        return ax

    def _output(self, suffix: str) -> Path | None:
        """The asset's file of a suffix, ``.dat`` or ``.json``; None before a calculation."""
        return next((path for path in self.paths if path.suffix == suffix), None)

    def _record(self) -> dict[str, Any] | None:
        """The ``.json`` of the last calculation, read; None before one."""
        path = self._output(".json")
        return json.loads(path.read_text(encoding="utf-8")) if path else None

    @staticmethod
    def _compute(job: Job, **arguments: Any) -> dict[str, Path | None]:
        """Run SincCity in the job's child, writing the curve's files into the scratch.

        Parameters
        ----------
        job : Job
            The curve's job.
        **arguments : Any
            The keyword arguments of ``_sinccity_curve``, but the scratch.

        Returns
        -------
        dict[str, Path | None]
            The ``.dat`` and ``.json`` in the scratch.
        """
        job.call_in_child(_sinccity_curve, scratch=job.scratch, **arguments)
        return {".dat": job.scratch / "curve.dat", ".json": job.scratch / "curve.json"}


def _sinccity_curve(
        scratch: Path,
        structure: Path,
        residues: list[str],
        masses: dict[str, tuple[float, ...]],
        q_grid: tuple[float, float, int, str],
        params: dict[str, Any],
    ) -> None:
    """Compute a curve with SincCity and write it into a directory.

    Plain values go in and files come out, so it runs as it is in a child process.

    Parameters
    ----------
    scratch : Path
        The directory to write ``curve.dat`` and ``curve.json`` into.
    structure : Path
        The ``.gro`` to read.
    residues : list[str]
        The residue names of the aggregate.
    masses : dict[str, tuple[float, ...]]
        The topology masses of each residue name that has them.
    q_grid : tuple[float, float, int, str]
        The smallest and largest q in Å⁻¹, their number, and ``"log"`` or ``"linear"``.
    params : dict[str, Any]
        The keyword arguments of SincCity's ``set_params``.
    """
    calculator = sinccity.GenericScatteringCalculator()
    calculator.load_structure(structure, residues=residues, masses=masses)
    q_min, q_max, q_points, spacing = q_grid
    calculator.set_q_grid(q_min, q_max, q_points, spacing=spacing)
    calculator.set_params(**params)
    profile = calculator.calculate()
    profile.save_csv(scratch / "curve.dat")
    record = {
        "settings": calculator.get_settings(),
        "notes": list(profile.notes),
        "rg": calculator.structure.radius_of_gyration("mass").value,
    }
    (scratch / "curve.json").write_text(json.dumps(record, indent=2), encoding="utf-8")


class Analysis(BaseAsset):
    """An equilibration of a sample model, and SANS curves of the model and its stages.

    The model is linked, not owned: the project that owns it links it with
    ``set_sample_model``, and the analysis passes it on to its equilibration.
    """

    def __init__(
            self,
            sample_model: SampleModel | None = None,
            equilibration: Equilibration | None = None,
            sans: BaseCollection[SansCurve] | None = None,
            **kwargs: Any,
        ) -> None:
        """Initialize the analysis with its equilibration, SANS curves and linked model.

        Parameters
        ----------
        sample_model : SampleModel | None, default=None
            The model to link, as ``set_sample_model`` does. A project links its own,
            so this serves an analysis built without one, and older records, which
            saved the model here.
        equilibration : Equilibration | None, default=None
            The equilibration, linked to the model. None builds one with the
            library's CHARMM36.
        sans : BaseCollection[SansCurve] | None, default=None
            The SANS curves, unique by name. None starts without any.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self._sample_model = sample_model
        self.equilibration = equilibration or Equilibration()
        self.sans = BaseCollection(uniques=True) if sans is None else sans

    @property
    def equilibration(self) -> Equilibration:
        """The equilibration of the linked model.

        Returns
        -------
        Equilibration
            The equilibration, linked to the analysis's model.
        """
        return self._equilibration

    @equilibration.setter
    def equilibration(self, value: Equilibration) -> None:
        """Replace the equilibration, linking it to the analysis's model.

        The equilibration it replaces keeps its link.

        Parameters
        ----------
        value : Equilibration
            The new equilibration.
        """
        value.set_sample_model(self._sample_model)
        self._equilibration = value

    def set_sample_model(self, sample_model: SampleModel | None) -> None:
        """Link the sample model the analysis works on, and pass it to the equilibration.

        Parameters
        ----------
        sample_model : SampleModel | None
            The model; None unlinks.
        """
        self._sample_model = sample_model
        self.equilibration.set_sample_model(sample_model)
