"""Jobs and GROMACS commands that write sample-model and equilibration files."""

import atexit
import codecs
import contextlib
import logging
import multiprocessing
import os
import shlex
import shutil
import subprocess
import threading
from collections.abc import Callable, Collection, Iterable, Mapping
from multiprocessing.connection import Connection, wait
from pathlib import Path
from typing import TYPE_CHECKING, Any

import psutil

from shapes.project.files.manager import AppFileManager, NamedAsset

if TYPE_CHECKING:
    from multiprocessing.process import BaseProcess

logger = logging.getLogger("__main__")


class Job:
    """One run that writes an asset's files: its scratch, its log and its work.

    The work runs in the caller, or in a daemon thread in the background. Its
    outputs are taken in, in the caller's thread, once it has ended.
    """

    def __init__(self, asset: NamedAsset, name: str) -> None:
        """Make the job's scratch and log in the asset's working directory.

        Parameters
        ----------
        asset : NamedAsset
            The asset whose files the job writes.
        name : str
            The job's name, such as ``assembly``: the scratch is ``<name>.tmp/``, the log
            ``<name>.log``.
        """
        manager = AppFileManager()
        self._asset = asset
        self._scratch = manager.make_scratch_dir(asset, f"{name}.tmp")
        self._log = manager.make_log_file(asset, f"{name}.log")
        self._background = False
        self._thread: threading.Thread | None = None
        self._outputs: dict[str, Path | None] = {}
        self._error: str | None = None
        self._ended = False
        self._lock = threading.Lock()
        self._stopping = False
        self._process: subprocess.Popen | BaseProcess | None = None
        self._parts: dict[Path, NamedAsset] = {}
        self._published: list[tuple[Path, list[Path]]] = []
        self._step: Any = None
        self._console: list[str] = []
        self._console_row = ""

    @property
    def scratch(self) -> Path:
        """The directory the work writes into, removed after the take-in.

        Returns
        -------
        Path
            ``<name>.tmp/`` in the asset's working directory.
        """
        return self._scratch

    @property
    def log(self) -> Path:
        """The job's log: the commands run, their output and the error, if any.

        Returns
        -------
        Path
            ``<name>.log`` in the asset's working directory, registered on the asset.
        """
        return self._log

    @property
    def console(self) -> list[str]:
        """The output of the programs run so far, as a console shows it.

        Each row keeps only its text after its last carriage return, so a progress row
        that a program rewrites that way, as ``mdrun -v`` does, is one row with its
        latest update. It fills while a program runs; the log keeps the output as
        written.

        Returns
        -------
        list[str]
            Each program's command line as ``$ <command>``, then its output; the row
            still being written comes last.
        """
        with self._lock:
            row = self._console_row.rstrip("\r")
            return [*self._console, row] if row else list(self._console)

    @property
    def error(self) -> str | None:
        """Why the job didn't finish.

        Returns
        -------
        str | None
            The message of the work's exception, ``"Cancelled"`` after ``cancel``, or
            None if the job succeeded or still runs.
        """
        return self._error

    @property
    def step(self) -> Any:
        """What the work is on now, such as the index of a stage.

        The work sets it as it goes, for a status read in the caller's thread.

        Returns
        -------
        Any
            The value the work set last, or None before it set one.
        """
        return self._step

    @step.setter
    def step(self, value: Any) -> None:
        self._step = value

    def add_part(self, asset: NamedAsset) -> Path:
        """Let the work hand finished files to another asset, before ``start``.

        Files the work publishes into the returned directory become the asset's at the
        next ``locked`` read, such as a stage's while later stages still run.

        Parameters
        ----------
        asset : NamedAsset
            The asset taking the files.

        Returns
        -------
        Path
            The asset's working directory, for ``publish``.
        """
        directory = AppFileManager().locate_asset_dir(asset)
        self._parts[directory] = asset
        return directory

    def start(
        self,
        work: Callable[["Job"], dict[str, Path | None]],
        *,
        background: bool = False,
    ) -> None:
        """Run the work, then take in the outputs it returns.

        Blocking, the outputs are taken in as soon as the work returns, and what it
        published is registered even if it fails. In the background, the first
        ``locked`` read after it ends takes them in.

        Parameters
        ----------
        work : Callable[[Job], dict[str, Path | None]]
            Writes into ``scratch`` and returns the outputs by suffix, as
            ``AppFileManager.replace_outputs`` takes them.
        background : bool, default=False
            Run the work in a daemon thread and return at once, instead of blocking.

        Raises
        ------
        BaseException
            Whatever a blocking work raised, once recorded as ``error``.
        """
        self._background = background
        if background:
            self._thread = threading.Thread(target=self._work_in_thread, args=(work,), daemon=True)
            self._thread.start()
            atexit.register(self.cancel)
            return
        try:
            self._outputs = work(self)
        except BaseException as err:
            self._error = str(err) or type(err).__name__
            raise
        finally:
            self._ended = True
            self._register_published()
        self._take_in()

    def _append_console_text(self, text: str) -> None:
        """Append decoded program output to console rows under the job lock."""
        with self._lock:
            *done, row = (self._console_row + text).split("\n")
            self._console.extend(line.rstrip("\r").rpartition("\r")[2] for line in done)
            # A console shows only the text after the last \r; a trailing one
            # stays, as it may begin a \r\n
            self._console_row = row[row.rfind("\r", 0, len(row) - 1) + 1:]

    def run_program(
        self,
        *command: str | Path,
        cwd: Path | None = None,
        env: Mapping[str, str] | None = None,
    ) -> None:
        """Run a program, appending its command line and output to the log and console.

        The output is read through a pipe as the program writes it, in the thread that
        runs the work, so ``console`` shows it while the program runs. The program gets
        no input. A ``cancel`` kills it, and refuses any program after.

        Parameters
        ----------
        *command : str | Path
            The program and its arguments.
        cwd : Path | None, default=None
            The directory to run in. None takes ``scratch``.
        env : Mapping[str, str] | None, default=None
            Variables set on top of the caller's environment.

        Raises
        ------
        RuntimeError
            If the job was cancelled, or the program exits with a non-zero code.
        BaseException
            Whatever interrupts the wait, such as ``KeyboardInterrupt``, once the program
            is killed.
        """
        args = [str(part) for part in command]
        with self._lock:
            if self._stopping:
                err_msg = f"Cancelled before {shlex.join(args)}"
                raise RuntimeError(err_msg)
            process = subprocess.Popen(
                args,
                cwd=self._scratch if cwd is None else cwd,
                env={**os.environ, **(env or {})},
                stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
            )
            self._process = process
        decoder = codecs.getincrementaldecoder("utf-8")(errors="replace")
        data = f"$ {shlex.join(args)}\n".encode()
        try:
            with self._log.open("ab") as log:
                while data:
                    log.write(data)
                    log.flush()
                    self._append_console_text(decoder.decode(data))
                    data = process.stdout.read1(65536)
            tail_text = decoder.decode(b"", final=True)
            if tail_text:
                self._append_console_text(tail_text)
            code = process.wait()
        except BaseException:
            self._kill_family(process.pid)
            process.wait()
            raise
        finally:
            process.stdout.close()
            with self._lock:
                self._process = None
        if code != 0:
            err_msg = f"{shlex.join(args)} exited with code {code}, see {self._log}"
            raise RuntimeError(err_msg)

    def call_in_child(self, function: Callable[..., Any], /, **kwargs: Any) -> Any:
        """Call a Python function, in a process of its own in the background.

        Blocking, the function runs in the caller. In the background, a ``spawn`` child
        runs it, logging into the log, and sends its return value back; a ``cancel``
        kills the child.

        Parameters
        ----------
        function : Callable[..., Any]
            A module-level function or static method, which pickles by name.
        **kwargs : Any
            Its keyword arguments, all picklable.

        Returns
        -------
        Any
            What the function returned.

        Raises
        ------
        RuntimeError
            If the job was cancelled, or the function failed in the child.
        """
        if not self._background:
            return function(**kwargs)
        context = multiprocessing.get_context("spawn")
        with self._lock:
            if self._stopping:
                err_msg = f"Cancelled before {function.__qualname__}"
                raise RuntimeError(err_msg)
            receiver, sender = context.Pipe(duplex=False)
            try:
                child = context.Process(
                    target=Job._child_main, args=(sender, self._log, function, kwargs)
                )
                child.start()
            except BaseException:
                sender.close()
                receiver.close()
                raise
            self._process = child
        sender.close()
        try:
            # Windows: a child killed before it unpickled the sender leaves the parent a
            # copy of its write end, so recv alone would never see EOF
            wait([receiver, child.sentinel])
            succeeded, value = receiver.recv() if wait([receiver], 0) else (False, None)
        except EOFError:
            succeeded, value = False, None
        finally:
            receiver.close()
            child.join()
            with self._lock:
                self._process = None
        if not succeeded:
            err_msg = value or f"{function.__qualname__} ended with exit code {child.exitcode}"
            raise RuntimeError(err_msg)
        return value

    def publish(self, source: Path, destination: Path) -> None:
        """Move a finished part of the work into a part's directory.

        Each file of *source* replaces any file of its name there. The next ``locked``
        read registers them on the part, which from then on holds only these.

        Parameters
        ----------
        source : Path
            A directory in ``scratch`` holding the finished files.
        destination : Path
            A directory ``add_part`` returned.

        Raises
        ------
        ValueError
            If *destination* is not a part's directory.
        """
        if destination not in self._parts:
            err_msg = f"Can't publish into {destination}, no part of the job was added there"
            raise ValueError(err_msg)
        moved = []
        for path in sorted(source.iterdir()):
            if path.is_file():
                target = destination / path.name
                AppFileManager.move_file(path, target)
                moved.append(target)
        with self._lock:
            self._published.append((destination, moved))

    def locked(self) -> bool:
        """Tell whether the work still runs, taking it in once it has ended.

        Each read first registers what the work has published. A take-in that fails,
        such as on a file another program holds open on Windows, is recorded as
        ``error``, and the scratch is kept.

        Returns
        -------
        bool
            True while a background work runs; False for a blocking or unstarted job.
        """
        if self._thread is None:
            return False
        alive = self._thread.is_alive()
        self._register_published()
        if alive:
            return True
        with self._lock:
            if self._ended or self._stopping:
                return False
            self._ended = True
        atexit.unregister(self.cancel)
        if self._error is None:
            try:
                self._take_in()
            except (OSError, ValueError) as err:
                self._error = f"The outputs couldn't be taken in: {err}"
        return False

    def cancel(self) -> None:
        """Stop a background work together with the program or child it runs.

        The scratch goes; the log, the asset's earlier files and what the work has
        published stay. Without a live work, nothing happens.
        """
        with self._lock:
            if self._ended or self._thread is None or not self._thread.is_alive():
                return
            self._stopping = True
            process = self._process
        if process is not None and process.pid is not None:
            self._kill_family(process.pid)
        self._thread.join()
        with self._lock:
            if self._ended:
                return
            self._ended = True
            self._error = "Cancelled"
        atexit.unregister(self.cancel)
        self._register_published()
        AppFileManager().delete_dir(self._scratch)

    def _work_in_thread(self, work: Callable[["Job"], dict[str, Path | None]]) -> None:
        """Run the work in the background thread, keeping its outputs or error.

        A failure is logged with its traceback, unless ``cancel`` caused it.

        Parameters
        ----------
        work : Callable[[Job], dict[str, Path | None]]
            The work given to ``start``.
        """
        try:
            self._outputs = work(self)
        except Exception as err:
            self._error = str(err) or type(err).__name__
            if not self._stopping:
                logger.exception(f"The job writing {self._log.parent} failed")

    def _register_published(self) -> None:
        """Register on their parts the files the work has published since.

        Runs in the caller's thread. A part then holds only its latest files:
        those of an earlier publication that the new one lacks are discarded.
        """
        with self._lock:
            published, self._published = self._published, []
        manager = AppFileManager()
        for destination, paths in published:
            part = self._parts[destination]
            new = [path.resolve() for path in paths]
            held = list(manager.locate_asset_paths(part))
            manager.add_asset_paths(part, [path for path in new if path not in held])
            manager.discard_asset_paths(part, [path for path in held if path not in new])

    def _take_in(self) -> None:
        """Make the work's outputs the asset's files and remove the scratch."""
        manager = AppFileManager()
        manager.replace_outputs(self._asset, self._outputs)
        manager.delete_dir(self._scratch)

    @staticmethod
    def _child_main(
        sender: Connection,
        log: Path,
        function: Callable[..., Any],
        kwargs: dict[str, Any],
    ) -> None:
        """Run a function in the ``spawn`` child, sending back its result.

        Parameters
        ----------
        sender : Connection
            The pipe end the result goes back through.
        log : Path
            The job's log, which the child's logging goes to.
        function : Callable[..., Any]
            The function to call.
        kwargs : dict[str, Any]
            Its keyword arguments.
        """
        logging.basicConfig(
            filename=log,
            encoding="utf-8",
            level=logging.INFO,
            format="%(asctime)s %(levelname)s %(name)s: %(message)s",
        )
        try:
            result = (True, function(**kwargs))
        except (Exception, SystemExit) as err:
            logger.exception(f"{function.__qualname__} failed")
            result = (False, str(err) or type(err).__name__)
        sender.send(result)
        sender.close()

    @staticmethod
    def _kill_family(pid: int) -> None:
        """Kill a process and its descendants, then wait for the descendants.

        The process is suspended first, so it starts nothing new meanwhile. It is left
        for its parent to reap with ``join`` or ``wait``, which then reads its exit code.

        Parameters
        ----------
        pid : int
            The process to kill with its descendants, a child of the calling process.
        """
        try:
            top = psutil.Process(pid)
            top.suspend()
            descendants = top.children(recursive=True)
        except psutil.NoSuchProcess:
            return
        for process in [*descendants, top]:
            with contextlib.suppress(psutil.NoSuchProcess):
                process.kill()
        psutil.wait_procs(descendants)


class Gromacs:
    """GROMACS commands run through a job: logged, cancellable, no backups."""

    def __init__(self, job: Job, program: str) -> None:
        """Bind the commands to a job and a GROMACS program.

        Parameters
        ----------
        job : Job
            The job the commands run in, logging into its log.
        program : str
            The GROMACS program, such as ``Config.gmx_executable``.
        """
        self._job = job
        self._program = program

    def insert_molecules(self, gro: Path, seed: Path, count: int, output: Path) -> None:
        """Insert copies of a molecule into a ``.gro``, failing on a shortfall.

        ``gmx insert-molecules`` places the copies at random free spots and appends them
        after the molecules already there. It places fewer than asked in a crowded box.

        Parameters
        ----------
        gro : Path
            The ``.gro`` file to insert into; it is left unchanged.
        seed : Path
            The ``.gro`` file of one copy to insert.
        count : int
            How many copies to insert.
        output : Path
            The ``.gro`` file to write.

        Raises
        ------
        RuntimeError
            If fewer than *count* copies were inserted.
        """
        self._run("insert-molecules", "-f", gro, "-ci", seed, "-nmol", str(count), "-o", output)
        added = (self._atom_count(output) - self._atom_count(gro)) // self._atom_count(seed)
        if added < count:
            err_msg = (
                f"Only {added} of {count} {seed.stem} fit into the box of {gro.name}; "
                "lower the salt concentration or enlarge the box"
            )
            raise RuntimeError(err_msg)

    def solvate(self, gro: Path, output: Path) -> tuple[str, int]:
        """Fill the box of a ``.gro`` file with TIP3 water.

        ``gmx solvate`` appends SPC-named water from GROMACS's ``spc216.gro`` after the
        molecules already there; it is then renamed to TIP3's residue and atom names.

        Parameters
        ----------
        gro : Path
            The ``.gro`` file to fill; it is left unchanged.
        output : Path
            The ``.gro`` file to write.

        Returns
        -------
        tuple[str, int]
            The water's residue name and the molecules added, a ``[ molecules ]`` entry.
        """
        self._run("solvate", "-cp", gro, "-cs", "spc216.gro", "-o", output)
        self.rename_residue(output, "SOL", "TIP3", {"OW": "OH2", "HW1": "H1", "HW2": "H2"})
        # spc216.gro holds 3-atom water
        return "TIP3", (self._atom_count(output) - self._atom_count(gro)) // 3

    def grompp(
        self,
        mdp: Path,
        start: Path,
        top: Path,
        deffnm: Path,
        center: Collection[str] = (),
    ) -> None:
        """Prepare a run's input with ``gmx grompp``.

        The ``.mdp`` is copied to ``<deffnm>.mdp``. Position restraints are anchored at
        the atoms in *start*, or for the *center* residues at the box centre.

        Parameters
        ----------
        mdp : Path
            The run parameters.
        start : Path
            The ``.gro`` file the run starts from.
        top : Path
            The system topology; ``grompp`` runs from its directory, which holds the
            ``toppar/`` it includes.
        deffnm : Path
            The run's files without their suffix, in a directory made if missing:
            ``<deffnm>.tpr``, ``<deffnm>-mdout.mdp`` and the copies.
        center : Collection[str], default=()
            Residues whose restraints are anchored at the box centre, through
            ``<deffnm>-posres.gro``; empty anchors every restraint at its atom.
        """
        deffnm.parent.mkdir(parents=True, exist_ok=True)
        run_mdp = deffnm.with_name(f"{deffnm.name}.mdp")
        shutil.copyfile(mdp, run_mdp)
        reference = start
        if center:
            reference = deffnm.with_name(f"{deffnm.name}-posres.gro")
            self.center_residues(start, center, reference)
        self._run(
            "grompp",
            "-f", run_mdp,
            "-c", start,
            "-r", reference,
            "-p", top,
            "-o", deffnm.with_name(f"{deffnm.name}.tpr"),
            "-po", deffnm.with_name(f"{deffnm.name}-mdout.mdp"),
            "-maxwarn", "4",
            cwd=top.parent,
        )

    def mdrun(
        self,
        deffnm: Path,
        threads: int | None = None,
        *,
        thread_mpi: bool = True,
    ) -> None:
        """Run a prepared input with ``gmx mdrun``.

        It runs from the directory of *deffnm*, so every file it writes stays there.
        Without the final ``<deffnm>.gro`` the run counts as failed.

        Parameters
        ----------
        deffnm : Path
            The run's files without their suffix, as given to ``grompp``.
        threads : int | None, default=None
            The number of threads to run on. None lets ``mdrun`` use the cores it may
            run on.
        thread_mpi : bool, default=True
            Whether the program is a thread-MPI build, which takes *threads* as ``-nt``;
            an MPI build takes them as ``-ntomp``.

        Raises
        ------
        RuntimeError
            If ``<deffnm>.gro`` wasn't written.
        """
        if threads is None:
            thread_args: tuple[str, ...] = ()
        else:
            thread_args = ("-nt" if thread_mpi else "-ntomp", str(threads))
        self._run("mdrun", "-v", "-deffnm", deffnm, *thread_args, cwd=deffnm.parent)
        final = deffnm.with_name(f"{deffnm.name}.gro")
        if not final.is_file():
            err_msg = f"gmx mdrun wrote no {final.name}, see {self._job.log}"
            raise RuntimeError(err_msg)

    @staticmethod
    def rename_residue(gro: Path, old: str, new: str, atom_names: dict[str, str]) -> None:
        """Rename a residue and its atoms in a ``.gro`` file, in place.

        Only the atoms of residue *old* change. The fixed columns are kept, so the new
        names must fit in five characters.

        Parameters
        ----------
        gro : Path
            The ``.gro`` file to rewrite.
        old : str
            The residue name to replace.
        new : str
            The new residue name.
        atom_names : dict[str, str]
            New atom names by old name; atoms not listed keep theirs.

        Raises
        ------
        ValueError
            If *new* or any target atom name exceeds 5 characters.
        """
        if len(new) > 5:
            err_msg = f"Residue name {new!r} exceeds 5 characters for .gro format"
            raise ValueError(err_msg)
        lines = gro.read_text(encoding="utf-8").splitlines(keepends=True)
        for index in range(2, 2 + int(lines[1])):
            line = lines[index]
            if line[5:10].strip() != old:
                continue
            atom = line[10:15].strip()
            new_atom = atom_names.get(atom, atom)
            if len(new_atom) > 5:
                err_msg = f"Atom name {new_atom!r} exceeds 5 characters for .gro format"
                raise ValueError(err_msg)
            lines[index] = f"{line[:5]}{new:<5}{new_atom:>5}{line[15:]}"
        gro.write_text("".join(lines), encoding="utf-8")

    @staticmethod
    def center_residues(gro: Path, residues: Collection[str], output: Path) -> None:
        """Copy a ``.gro`` file, moving the given residues to the box centre.

        Every atom of those residues is placed at half the box lengths, an anchor for
        position restraints; other atoms, and any velocities, are kept.

        Parameters
        ----------
        gro : Path
            The ``.gro`` file to copy; it is left unchanged.
        residues : Collection[str]
            The names of the residues to move.
        output : Path
            The ``.gro`` file to write.
        """
        lines = gro.read_text(encoding="utf-8").splitlines(keepends=True)
        count = int(lines[1])
        box = lines[2 + count].split()[:3]
        center = "".join(f"{float(length) / 2:8.3f}" for length in box)
        for index in range(2, 2 + count):
            line = lines[index]
            if line[5:10].strip() in residues:
                lines[index] = f"{line[:20]}{center}{line[44:]}"
        output.write_text("".join(lines), encoding="utf-8")

    def _run(self, *args: str | Path, cwd: Path | None = None) -> None:
        """Run one GROMACS command, without backups.

        Parameters
        ----------
        *args : str | Path
            The subcommand and its arguments.
        cwd : Path | None, default=None
            The directory to run in. None takes the job's scratch.
        """
        self._job.run_program(self._program, *args, cwd=cwd, env={"GMX_MAXBACKUP": "-1"})

    @staticmethod
    def _atom_count(gro: Path) -> int:
        """Read the number of atoms in a ``.gro`` file, from its second line.

        Parameters
        ----------
        gro : Path
            The ``.gro`` file to read.

        Returns
        -------
        int
            The atom count.
        """
        with gro.open(encoding="utf-8") as stream:
            stream.readline()
            return int(stream.readline())


def write_topology(
        path: Path,
        itp_names: Iterable[str],
        molecules: Iterable[tuple[str, int]],
        system: str,
    ) -> None:
    """Write a system ``.top`` from ``.itp`` file names and molecule counts.

    The force field and each ``.itp`` are included from ``toppar/`` beside the file,
    where the equilibration copies them. ``[ molecules ]`` lists the counts in order.

    Parameters
    ----------
    path : Path
        The ``.top`` file to write.
    itp_names : Iterable[str]
        The ``.itp`` file names, each once, included after ``forcefield.itp``.
    molecules : Iterable[tuple[str, int]]
        Molecule type names and counts, in the order the ``.gro`` holds them.
    system : str
        The title of the system.
    """
    lines = [
        "; Generated by Shapespyer",
        '#include "toppar/forcefield.itp"',
        *(f'#include "toppar/{name}"' for name in itp_names),
        "",
        "[ system ]",
        system,
        "",
        "[ molecules ]",
        *(f"{name:<5} {count}" for name, count in molecules),
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def stage_equilibration(
        equilibration: NamedAsset,
        model_files: Collection[Path],
        itp_files: Iterable[Path],
        force_field: Path,
    ) -> None:
    """Copy an equilibration's inputs into its working directory, registered.

    The ``.itp`` files go into ``toppar/``, the force field as ``forcefield.itp``; the
    model's files beside it. Earlier copies these don't replace are discarded.

    Parameters
    ----------
    equilibration : NamedAsset
        The equilibration whose working directory takes the copies.
    model_files : Collection[Path]
        The model's ``.gro`` and ``.top``, for a run from stage 0. Empty keeps the
        earlier copies, which later stages start from.
    itp_files : Iterable[Path]
        The topologies the model's ``.top`` includes, copied under their names.
    force_field : Path
        The force field's ``.itp``.
    """
    manager = AppFileManager()
    directory = manager.locate_asset_dir(equilibration).resolve()
    toppar = directory / "toppar"
    toppar.mkdir(exist_ok=True)
    copies = [
        *((path, toppar / path.name) for path in itp_files),
        (force_field, toppar / "forcefield.itp"),
        *((path, directory / path.name) for path in model_files),
    ]
    for source, target in copies:
        shutil.copyfile(source, target)
    new = [target for _, target in copies]
    held = list(manager.locate_asset_paths(equilibration))
    manager.add_asset_paths(equilibration, [path for path in new if path not in held])
    stale = [
        path for path in held
        if path not in new and (
            path.parent == toppar
            or (model_files and path.parent == directory and path.suffix in {".gro", ".top"})
        )
    ]
    manager.discard_asset_paths(equilibration, stale)
