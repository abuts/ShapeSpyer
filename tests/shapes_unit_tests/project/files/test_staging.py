import sys
import threading
import time
from pathlib import Path

import psutil
import pytest

from shapes.project.base import BaseAsset
from shapes.project.files import AppFileManager
from shapes.project.files.staging import Gromacs, Job, stage_equilibration, write_topology


@pytest.mark.usefixtures("fresh_file_manager")
class TestJob:
    """Tests for Job, with works that start no child and run no gmx."""

    @staticmethod
    def _write_gro(job: Job) -> dict[str, Path | None]:
        """A work writing one .gro into the scratch."""
        output = job.scratch / "structure.gro"
        output.write_text("coordinates")
        return {".gro": output}

    def test_blocking_work_is_taken_in(self):
        """The output becomes the asset's <name>.gro beside the log, and the scratch goes."""
        asset = BaseAsset(name="TestAsset")
        job = Job(asset, "assembly")

        job.start(self._write_gro)

        working_dir = AppFileManager().locate_asset_dir(asset)
        assert asset.paths == (working_dir / "TestAsset.gro", job.log)
        assert not job.scratch.exists()
        assert job.error is None
        assert not job.locked()

    def test_failing_blocking_work_keeps_the_scratch(self):
        """The work's exception is raised and kept as the error; nothing is taken in."""
        asset = BaseAsset(name="TestAsset")
        job = Job(asset, "assembly")

        def fail(job: Job) -> dict[str, Path | None]:
            self._write_gro(job)
            err_msg = "the generator broke"
            raise ValueError(err_msg)

        with pytest.raises(ValueError, match="the generator broke"):
            job.start(fail)

        assert job.error == "the generator broke"
        assert (job.scratch / "structure.gro").is_file()
        assert asset.paths == (job.log,)

    def test_background_work_is_locked_until_taken_in(self):
        """While the work runs the job is locked; the first read after it ends takes it in."""
        asset = BaseAsset(name="TestAsset")
        job = Job(asset, "assembly")
        release = threading.Event()

        def wait_then_write(job: Job) -> dict[str, Path | None]:
            release.wait(timeout=10)
            return self._write_gro(job)

        job.start(wait_then_write, background=True)
        locked_while_running = job.locked()
        release.set()
        deadline = time.monotonic() + 10
        while job.locked():
            assert time.monotonic() < deadline, "the job stayed locked after its work ended"
            time.sleep(0.01)

        working_dir = AppFileManager().locate_asset_dir(asset)
        assert locked_while_running
        assert asset.paths == (working_dir / "TestAsset.gro", job.log)
        assert not job.scratch.exists()

    def test_cancel_kills_the_running_program(self, tmp_path: Path):
        """Cancelling stops the program at once and refuses another; the scratch goes."""
        asset = BaseAsset(name="TestAsset")
        job = Job(asset, "assembly")
        pid_file = tmp_path / "pid"
        program = (
            "import os, pathlib, sys, time; "
            "pathlib.Path(sys.argv[1]).write_text(str(os.getpid())); time.sleep(60)"
        )

        def sleep(job: Job) -> dict[str, Path | None]:
            job.run_program(sys.executable, "-c", program, pid_file)
            return {}

        job.start(sleep, background=True)
        deadline = time.monotonic() + 10
        while not pid_file.is_file() or not pid_file.read_text():
            assert time.monotonic() < deadline, "the program never started"
            time.sleep(0.01)

        job.cancel()

        assert job.error == "Cancelled"
        assert not job.locked()
        assert not job.scratch.exists()
        assert asset.paths == (job.log,)
        assert not psutil.pid_exists(int(pid_file.read_text()))
        with pytest.raises(RuntimeError, match="Cancelled before"):
            job.run_program(sys.executable, "-c", "pass")

    def test_failing_program_is_the_error(self):
        """A program's non-zero exit ends a background work and becomes the job's error.

        Nothing is taken in, and the scratch is kept.
        """
        asset = BaseAsset(name="TestAsset")
        job = Job(asset, "assembly")

        def exit_with_3(job: Job) -> dict[str, Path | None]:
            job.run_program(sys.executable, "-c", "raise SystemExit(3)")
            return self._write_gro(job)

        job.start(exit_with_3, background=True)
        deadline = time.monotonic() + 10
        while job.locked():
            assert time.monotonic() < deadline, "the job stayed locked after its work ended"
            time.sleep(0.01)

        assert job.error is not None
        assert "exited with code 3" in job.error
        assert job.scratch.is_dir()
        assert asset.paths == (job.log,)


@pytest.mark.usefixtures("fresh_file_manager")
class TestJobPublish:
    """Tests for Job.add_part and Job.publish, with works that run no gmx."""

    def test_published_part_is_registered_while_the_work_runs(self):
        """The next locked() read gives the part its published files; the job stays locked."""
        asset = BaseAsset(name="TestAsset")
        part = BaseAsset(name="TestPart")
        job = Job(asset, "equilibration")
        destination = job.add_part(part)
        published = threading.Event()
        release = threading.Event()

        def publish_then_wait(job: Job) -> dict[str, Path | None]:
            finished = job.scratch / "eq0"
            finished.mkdir()
            (finished / "eq0.gro").write_text("coordinates")
            job.publish(finished, destination)
            published.set()
            release.wait(timeout=10)
            return {}

        job.start(publish_then_wait, background=True)
        assert published.wait(timeout=10), "the work never published"
        locked_after_publishing = job.locked()
        part_paths_while_running = part.paths
        release.set()
        deadline = time.monotonic() + 10
        while job.locked():
            assert time.monotonic() < deadline, "the job stayed locked after its work ended"
            time.sleep(0.01)

        assert locked_after_publishing
        assert part_paths_while_running == (destination / "eq0.gro",)
        assert asset.paths == (job.log,)
        assert not job.scratch.exists()

    def test_republished_part_replaces_its_files_and_drops_the_leftover(self):
        """A second publication replaces the files in place; one only the first had goes."""
        asset = BaseAsset(name="TestAsset")
        part = BaseAsset(name="TestPart")

        def run(version: str, names: list[str]) -> Path:
            job = Job(asset, "equilibration")
            destination = job.add_part(part)

            def write_and_publish(job: Job) -> dict[str, Path | None]:
                finished = job.scratch / "eq0"
                finished.mkdir()
                for name in names:
                    (finished / name).write_text(version)
                job.publish(finished, destination)
                return {}

            job.start(write_and_publish)
            return destination

        run("first", ["eq0.gro", "eq0.xtc"])
        destination = run("second", ["eq0.gro"])

        assert part.paths == (destination / "eq0.gro",)
        assert (destination / "eq0.gro").read_text() == "second"
        assert not (destination / "eq0.xtc").exists()

    def test_cancel_keeps_the_published_part(self):
        """A part published before the cancel keeps its files; the scratch goes."""
        asset = BaseAsset(name="TestAsset")
        part = BaseAsset(name="TestPart")
        job = Job(asset, "equilibration")
        destination = job.add_part(part)
        published = threading.Event()

        def publish_then_run(job: Job) -> dict[str, Path | None]:
            finished = job.scratch / "eq0"
            finished.mkdir()
            (finished / "eq0.gro").write_text("coordinates")
            job.publish(finished, destination)
            published.set()
            job.run_program(sys.executable, "-c", "import time; time.sleep(60)")
            return {}

        job.start(publish_then_run, background=True)
        assert published.wait(timeout=10), "the work never published"

        job.cancel()

        assert job.error == "Cancelled"
        assert part.paths == (destination / "eq0.gro",)
        assert (destination / "eq0.gro").is_file()
        assert not job.scratch.exists()


class TestGromacsRenameResidue:
    """Tests for Gromacs.rename_residue."""

    def test_renames_only_that_residue_keeping_columns(self, tmp_path):
        gro = tmp_path / "model.gro"
        gro.write_text(
            "\n".join([
                "SDS in water",
                "5",
                "    1SDS     S1    1   0.000   0.000   0.000",
                "    2SOL     OW    2   1.000   1.000   1.000",
                "    2SOL    HW1    3   1.100   1.000   1.000",
                "    2SOL    HW2    4   0.900   1.000   1.000",
                "    3NA      NA    5   2.000   2.000   2.000",
                "   5.00000   5.00000   5.00000",
                "",
            ]),
            encoding="utf-8",
        )

        Gromacs.rename_residue(gro, "SOL", "TIP3", {"OW": "OH2", "HW1": "H1", "HW2": "H2"})

        assert gro.read_text(encoding="utf-8") == "\n".join([
            "SDS in water",
            "5",
            "    1SDS     S1    1   0.000   0.000   0.000",
            "    2TIP3   OH2    2   1.000   1.000   1.000",
            "    2TIP3    H1    3   1.100   1.000   1.000",
            "    2TIP3    H2    4   0.900   1.000   1.000",
            "    3NA      NA    5   2.000   2.000   2.000",
            "   5.00000   5.00000   5.00000",
            "",
        ])


class TestGromacsCenterResidues:
    """Tests for Gromacs.center_residues."""

    def test_moves_only_those_residues_to_half_the_box(self, tmp_path):
        """Their atoms sit at half the box lengths, velocities kept; the input stays."""
        lines = [
            "SDS with NAT in water",
            "6",
            "    1SDS     S1    1   0.100   0.200   0.300  0.0100  0.0200  0.0300",
            "    1SDS     C1    2   0.400   0.500   0.600  0.0100  0.0200  0.0300",
            "    2NAT    NAT    3   1.000   1.000   1.000  0.0100  0.0200  0.0300",
            "    3TIP3   OH2    4   2.000   2.000   2.000  0.0100  0.0200  0.0300",
            "    3TIP3    H1    5   2.100   2.000   2.000  0.0100  0.0200  0.0300",
            "    3TIP3    H2    6   1.900   2.000   2.000  0.0100  0.0200  0.0300",
            "   4.00000   6.00000   8.00000",
            "",
        ]
        gro = tmp_path / "model.gro"
        gro.write_text("\n".join(lines), encoding="utf-8")
        output = tmp_path / "model-posres.gro"

        Gromacs.center_residues(gro, {"SDS"}, output)

        assert output.read_text(encoding="utf-8") == "\n".join([
            "SDS with NAT in water",
            "6",
            "    1SDS     S1    1   2.000   3.000   4.000  0.0100  0.0200  0.0300",
            "    1SDS     C1    2   2.000   3.000   4.000  0.0100  0.0200  0.0300",
            "    2NAT    NAT    3   1.000   1.000   1.000  0.0100  0.0200  0.0300",
            "    3TIP3   OH2    4   2.000   2.000   2.000  0.0100  0.0200  0.0300",
            "    3TIP3    H1    5   2.100   2.000   2.000  0.0100  0.0200  0.0300",
            "    3TIP3    H2    6   1.900   2.000   2.000  0.0100  0.0200  0.0300",
            "   4.00000   6.00000   8.00000",
            "",
        ])
        assert gro.read_text(encoding="utf-8") == "\n".join(lines)


@pytest.mark.usefixtures("fresh_file_manager")
class TestStageEquilibration:
    """Tests for stage_equilibration."""

    def test_lays_out_and_registers_the_copies(self, tmp_path):
        """The model's files go beside, the topologies into toppar/, all registered."""
        for name in ["Model.gro", "Model.top", "SDS.itp", "NAT.itp", "CHARMM36.itp"]:
            (tmp_path / name).write_text(name)
        equilibration = BaseAsset(name="TestEquilibration")
        working_dir = AppFileManager().locate_asset_dir(equilibration)

        stage_equilibration(
            equilibration,
            model_files=[tmp_path / "Model.gro", tmp_path / "Model.top"],
            itp_files=[tmp_path / "SDS.itp", tmp_path / "NAT.itp"],
            force_field=tmp_path / "CHARMM36.itp",
        )

        assert equilibration.paths == (
            working_dir / "Model.gro",
            working_dir / "Model.top",
            working_dir / "toppar" / "NAT.itp",
            working_dir / "toppar" / "SDS.itp",
            working_dir / "toppar" / "forcefield.itp",
        )
        assert (working_dir / "toppar" / "forcefield.itp").read_text() == "CHARMM36.itp"
        assert (tmp_path / "Model.top").is_file()

    def test_rerun_drops_the_earlier_copies_it_lacks(self, tmp_path):
        """A renamed model's files and an unused topology go; a later stage keeps the model's."""
        for name in ["Old.gro", "Old.top", "Model.gro", "Model.top", "NAT.itp", "TIP3.itp",
                     "CHARMM36.itp"]:
            (tmp_path / name).write_text(name)
        equilibration = BaseAsset(name="TestEquilibration")
        working_dir = AppFileManager().locate_asset_dir(equilibration)
        force_field = tmp_path / "CHARMM36.itp"

        stage_equilibration(
            equilibration, [tmp_path / "Old.gro", tmp_path / "Old.top"], [tmp_path / "NAT.itp"],
            force_field,
        )
        stage_equilibration(
            equilibration, [tmp_path / "Model.gro", tmp_path / "Model.top"],
            [tmp_path / "TIP3.itp"], force_field,
        )
        stage_equilibration(equilibration, [], [tmp_path / "TIP3.itp"], force_field)

        assert equilibration.paths == (
            working_dir / "Model.gro",
            working_dir / "Model.top",
            working_dir / "toppar" / "TIP3.itp",
            working_dir / "toppar" / "forcefield.itp",
        )
        assert not (working_dir / "Old.gro").exists()
        assert not (working_dir / "toppar" / "NAT.itp").exists()


class TestWriteTopology:
    """Tests for write_topology."""

    def test_includes_and_molecules_in_order(self, tmp_path):
        top = tmp_path / "model.top"

        write_topology(
            top,
            itp_names=["SDS.itp", "NAT.itp", "TIP3.itp"],
            molecules=[("SDS", 60), ("NAT", 60), ("TIP3", 5000)],
            system="micelle",
        )

        assert top.read_text(encoding="utf-8") == "\n".join([
            "; Generated by Shapespyer",
            '#include "toppar/forcefield.itp"',
            '#include "toppar/SDS.itp"',
            '#include "toppar/NAT.itp"',
            '#include "toppar/TIP3.itp"',
            "",
            "[ system ]",
            "micelle",
            "",
            "[ molecules ]",
            "SDS   60",
            "NAT   60",
            "TIP3  5000",
            "",
        ])
