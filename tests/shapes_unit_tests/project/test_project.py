import os
import shutil
from datetime import UTC, datetime
from pathlib import Path

import pytest
import yaml

from shapes.project.analysis import Analysis, Equilibration, ForceField
from shapes.project.files import AppFileManager
from shapes.project.files.library import Library
from shapes.project.species import Buffer, Component, Solvent
from shapes.project.files.records import last_saved
from shapes.project.project import Project
from shapes.project.sample_model import SampleModel


def _available_dirs() -> list[Path]:
    """The directories of the available projects, without their save times."""
    return [path for path, _ in Library().available_projects]


class TestProject:
    def test_serialization_roundtrip(self):
        # Project, SampleModel, and Analysis all load assets from the library on default
        # construction, so faux dependencies are injected to isolate this roundtrip.
        obj = Project(
            name="TestProject",
            sample_model=SampleModel(
                name="FauxSampleModel",
                buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")),
            ),
            analysis=Analysis(
                name="FauxAnalysis",
                equilibration=Equilibration(force_field=ForceField(name="FauxForceField")),
            ),
            is_example=True,
        )
        ser = obj.to_dict()
        restored = Project.from_dict(ser)

        # Project._attr_param_map: name, title, description, is_example (scalars);
        # sample_model, analysis (BaseItems -> compare their scalar attr: name).
        assert restored.name == obj.name
        assert restored.title == obj.title
        assert restored.description == obj.description
        assert restored.is_example is True
        assert restored.sample_model.name == obj.sample_model.name
        assert restored.analysis.name == obj.analysis.name
        # The links aren't saved: the restored project links its model again
        assert restored.analysis._sample_model is restored.sample_model
        assert restored.analysis.equilibration._sample_model is restored.sample_model

    @staticmethod
    def _project() -> Project:
        """A project of faux parts, to keep the library out."""
        return Project(
            name="TestProject",
            sample_model=SampleModel(
                buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent"))
            ),
            analysis=Analysis(
                equilibration=Equilibration(force_field=ForceField(name="FauxForceField"))
            ),
        )

    def test_new_sample_model_reaches_the_analysis_and_equilibration(self):
        project = self._project()
        model = SampleModel(buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")))

        project.sample_model = model

        assert project.analysis._sample_model is model
        assert project.analysis.equilibration._sample_model is model

    def test_new_analysis_is_linked_to_the_model(self):
        project = self._project()
        analysis = Analysis(
            equilibration=Equilibration(force_field=ForceField(name="FauxForceField"))
        )

        project.analysis = analysis

        assert analysis._sample_model is project.sample_model
        assert analysis.equilibration._sample_model is project.sample_model


@pytest.mark.usefixtures("fresh_file_manager")
class TestProjectSave:
    """Tests for Project.save.

    The AppFileManager singleton is torn down and rebuilt around every test so each
    starts with an empty working area. Project, SampleModel and Analysis all reach for
    the library on default construction, so every part is injected instead.
    """

    def _project_with_files(self, tmp_path: Path) -> Project:
        """A project whose sample model, solvent and force field each hold one file.

        The sources lie outside any project directory and are named after neither
        their asset nor their class, so a file found in a project directory was put
        there by the save.
        """
        model_file = tmp_path / "model_raw.gro"
        model_file.write_text("sample model")
        solvent_file = tmp_path / "solvent_raw.itp"
        solvent_file.write_text("solvent topology")
        force_field_file = tmp_path / "force_field_raw.itp"
        force_field_file.write_text("force field")
        sample_model = SampleModel(
            name="TestSampleModel",
            buffer=Buffer(
                name="TestBuffer", solvent=Solvent(name="TestSolvent", paths=[solvent_file])
            ),
            paths=[model_file],
        )
        analysis = Analysis(
            name="TestAnalysis",
            sample_model=sample_model,
            equilibration=Equilibration(
                force_field=ForceField(name="TestForceField", paths=[force_field_file])
            ),
        )
        return Project(name="TestProject", sample_model=sample_model, analysis=analysis)

    def test_save_forks_files_into_the_project_dir(self, tmp_path: Path):
        """A saved project holds its record and a copy of every asset's files.

        A project keeps no files of its own, so its directory holds the record beside
        one subdirectory per asset, each named after the asset's class and full name.
        The sample model and the analysis are nested the same way, the project itself
        being the root of the tree.
        """
        project = self._project_with_files(tmp_path)
        sample_model = project.sample_model
        force_field = project.analysis.equilibration.force_field

        project.save()

        project_dir = tmp_path / "app" / "Projects" / project.full_name
        model_copy = project_dir / "SampleModel" / sample_model.full_name / "model_raw.gro"
        force_field_copy = (
            project_dir / "ForceField" / force_field.full_name / "force_field_raw.itp"
        )
        assert (project_dir / "ser_data.yaml").is_file()
        assert model_copy.read_text() == "sample model"
        assert force_field_copy.read_text() == "force field"

    def test_save_serializes_relative_paths(self, tmp_path: Path):
        """The record names the files by their place within the project directory.

        A project directory is meant to be moved and opened from wherever it ends up,
        so the record cannot hold absolute paths: every asset is serialized while it
        sits on its copy, and the copies are described relative to the directory the
        record lies in.
        """
        project = self._project_with_files(tmp_path)
        sample_model_dir = project.sample_model.full_name

        project.save()

        with (project.path / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        model_paths = [
            entry["data"]
            for entry in record["data"]["sample_model"]["data"]["paths"]["data"]
        ]
        assert model_paths == [f"SampleModel/{sample_model_dir}/model_raw.gro"]

    def test_save_puts_the_project_on_its_own_copies(self, tmp_path: Path):
        """The project works in its directory afterwards, the sources left as they were.

        A save forks rather than moves, so the files the assets came in with stay where
        they are for whoever else holds them, while the project goes on with the copies
        in its own directory.
        """
        project = self._project_with_files(tmp_path)
        source = tmp_path / "model_raw.gro"

        project.save()

        model_copy = (
            project.path / "SampleModel" / project.sample_model.full_name / "model_raw.gro"
        )
        assert set(project.sample_model.paths) == {model_copy}
        assert source.read_text() == "sample model"

    def test_save_keeps_subdirectories_of_a_working_directory(self, tmp_path: Path):
        """A file in a subdirectory of an asset's working directory keeps it when saved.

        The sample model works in Temp until the first save, which forks it into its
        directory in the project along with its subdirectories.
        """
        project = self._project_with_files(tmp_path)
        sample_model = project.sample_model
        stage_dir = AppFileManager().locate_asset_dir(sample_model) / "eq0"
        stage_dir.mkdir()
        (stage_dir / "out.gro").write_text("stage 0")
        sample_model.add_new_files([stage_dir / "out.gro"])

        project.save()

        stage_copy = project.path / "SampleModel" / sample_model.full_name / "eq0" / "out.gro"
        assert stage_copy.read_text() == "stage 0"
        assert stage_copy in sample_model.paths

    def test_next_save_deletes_a_file_the_model_dropped(self, tmp_path: Path):
        """A stale output kept on disk for the saved record goes with the next save.

        Discarding it leaves it in place while the saved record names it; the save whose
        record no longer does deletes it.
        """
        project = self._project_with_files(tmp_path)
        project.save()
        sample_model = project.sample_model
        stale = project.path / "SampleModel" / sample_model.full_name / "model_raw.gro"
        AppFileManager().discard_asset_paths(sample_model, [stale])
        assert stale.is_file()

        project.save()

        assert not stale.exists()

    def test_save_keeps_the_files_of_a_model_taken_out(self, tmp_path: Path):
        """A sample model replaced in the project keeps its files after the next save.

        The model and its solvent are still held in this session, so the save that no
        longer names their files leaves them on disk for whoever goes on with the model.
        """
        project = self._project_with_files(tmp_path)
        project.save()
        old_model = project.sample_model
        old_paths = old_model.collect_nested_paths()
        new_model = SampleModel(name="NewSampleModel")
        project.sample_model = new_model

        project.save()

        assert all(path.is_file() for paths in old_paths.values() for path in paths)
        assert old_model.collect_nested_paths() == old_paths

    def test_second_save_keeps_files_and_forks_what_was_added(self, tmp_path: Path):
        """Saving again copies only what is not in the project directory yet.

        The assets already saved hold files under the directory, so they are left
        where they lie instead of being copied into a second directory of their own.
        A component added since the last save comes from outside and is forked in.
        """
        project = self._project_with_files(tmp_path)
        project.save()
        model_copy = (
            project.path / "SampleModel" / project.sample_model.full_name / "model_raw.gro"
        )
        component_file = tmp_path / "component_raw.itp"
        component_file.write_text("component topology")
        component = Component(name="TestComponent", paths=[component_file])
        project.sample_model.structure.components.append(component)

        project.save()

        component_copy = (
            project.path / "Component" / component.full_name / "component_raw.itp"
        )
        assert set(project.sample_model.paths) == {model_copy}
        assert component_copy.read_text() == "component topology"

    def test_save_uses_the_directory_given_at_construction(self, tmp_path: Path):
        """A project built with a directory of its own is saved into it.

        Without one it would land in the default projects directory, so the record
        turning up in the given directory is what tells the two apart. The directory
        is created by the save, having only been registered until then.
        """
        project_dir = tmp_path / "custom"
        project = self._project_at(project_dir)

        project.save()

        assert project.path == project_dir
        assert (project_dir / "ser_data.yaml").is_file()

    def _project_at(self, path: Path) -> Project:
        """A project holding no files, built for a directory, with every part injected."""
        return Project(
            name="TestProject",
            path=path,
            sample_model=SampleModel(
                name="TestSampleModel",
                buffer=Buffer(name="TestBuffer", solvent=Solvent(name="TestSolvent")),
            ),
            analysis=Analysis(
                name="TestAnalysis",
                equilibration=Equilibration(force_field=ForceField(name="TestForceField")),
            ),
        )

    @pytest.mark.parametrize("taken", ["dir_with_a_file", "file"])
    def test_init_refuses_a_path_that_holds_something(self, tmp_path: Path, taken: str):
        """A new project is never built over something already on disk.

        A directory holding a file of the user's, or a file in the place of the
        directory, is refused, and what is there stays as it was.
        """
        path = tmp_path / "custom"
        if taken == "file":
            kept = path
        else:
            path.mkdir()
            kept = path / "notes.txt"
        kept.write_text("user notes")

        with pytest.raises(ValueError, match="isn't empty"):
            self._project_at(path)

        assert kept.read_text() == "user notes"

    def test_init_accepts_an_empty_existing_dir(self, tmp_path: Path):
        """An empty directory counts as new: the project is built there and saves into it."""
        project_dir = tmp_path / "custom"
        project_dir.mkdir()
        project = self._project_at(project_dir)

        project.save()

        assert (project_dir / "ser_data.yaml").is_file()

    def test_modified_is_none_until_the_project_is_saved(self, tmp_path: Path):
        """A project reports when it was last saved, and nothing before its first save.

        The time is read from the record, and only a save writes one, so a project
        that has never been saved has no time to report although it already holds a
        directory of its own.
        """
        project = self._project_with_files(tmp_path)

        assert project.modified is None

        project.save()

        saved_at = project.modified
        assert saved_at is not None
        assert (datetime.now(UTC) - saved_at).total_seconds() < 60


@pytest.mark.usefixtures("fresh_file_manager")
class TestProjectSaveAs:
    """Tests for Project.save_as.

    The AppFileManager singleton is torn down and rebuilt around every test so each
    starts with an empty working area. Project, SampleModel and Analysis all reach for
    the library on default construction, so every part is injected instead.
    """

    def _project_with_files(self, tmp_path: Path) -> Project:
        """A project whose sample model, solvent and force field each hold one file.

        The sources lie outside any project directory and are named after neither
        their asset nor their class, so a file found in a project directory was put
        there by the save.
        """
        model_file = tmp_path / "model_raw.gro"
        model_file.write_text("sample model")
        solvent_file = tmp_path / "solvent_raw.itp"
        solvent_file.write_text("solvent topology")
        force_field_file = tmp_path / "force_field_raw.itp"
        force_field_file.write_text("force field")
        sample_model = SampleModel(
            name="TestSampleModel",
            buffer=Buffer(
                name="TestBuffer", solvent=Solvent(name="TestSolvent", paths=[solvent_file])
            ),
            paths=[model_file],
        )
        analysis = Analysis(
            name="TestAnalysis",
            sample_model=sample_model,
            equilibration=Equilibration(
                force_field=ForceField(name="TestForceField", paths=[force_field_file])
            ),
        )
        return Project(name="TestProject", sample_model=sample_model, analysis=analysis)

    def test_save_as_moves_the_project_to_the_new_dir(self, tmp_path: Path):
        """The project is saved into the given directory and goes on working there.

        Save As is where the project moves onto its copies for good: its directory is
        the new one from then on, so a later save writes there rather than where it
        was saved before.
        """
        project = self._project_with_files(tmp_path)
        target_dir = tmp_path / "elsewhere"

        project.save_as(target_dir)

        model_copy = (
            target_dir / "SampleModel" / project.sample_model.full_name / "model_raw.gro"
        )
        assert project.path == target_dir
        assert set(project.sample_model.paths) == {model_copy}
        assert model_copy.read_text() == "sample model"

    def test_save_as_leaves_the_previous_dir_untouched(self, tmp_path: Path):
        """What an earlier save wrote stays on disk, record and files alike.

        Save As copies rather than moves, so the directory left behind is a project of
        its own that still loads; nothing is deleted on the user's behalf.
        """
        project = self._project_with_files(tmp_path)
        project.save()
        first_dir = project.path
        model_copy = (
            first_dir / "SampleModel" / project.sample_model.full_name / "model_raw.gro"
        )

        project.save_as(tmp_path / "elsewhere")

        assert (first_dir / "ser_data.yaml").is_file()
        assert model_copy.read_text() == "sample model"

    def test_save_as_replaces_the_project_in_the_index(self, tmp_path: Path):
        """The index follows the project to its new directory, keeping one entry for it.

        Both directories lie outside the default projects directory, where a project
        is found by its record rather than by the index, so what the index holds is
        what is seen here.
        """
        project = self._project_with_files(tmp_path)
        first_dir = tmp_path / "first"
        second_dir = tmp_path / "second"
        project.save_as(first_dir)

        project.save_as(second_dir)

        assert second_dir.resolve() in _available_dirs()
        assert first_dir.resolve() not in _available_dirs()

    def test_save_as_into_dir_holding_a_project_is_refused(self, tmp_path: Path):
        """A directory that already holds a saved project is not written over.

        The record left by the earlier save is the obstacle, whichever project wrote
        it, so saving the same project there a second time is refused just as another
        project would be.
        """
        project = self._project_with_files(tmp_path)
        target_dir = tmp_path / "elsewhere"
        project.save_as(target_dir)

        with pytest.raises(ValueError):
            project.save_as(target_dir)

    def test_save_as_refuses_a_dir_holding_foreign_files(self, tmp_path: Path):
        """A directory holding files of the user's is not saved into without overwrite.

        The refusal comes from a FileExistsError, which tells a caller it may offer to
        overwrite, and leaves the files there and the project in its directory.
        """
        project = self._project_with_files(tmp_path)
        first_dir = project.path
        target_dir = tmp_path / "elsewhere"
        target_dir.mkdir()
        notes = target_dir / "notes.txt"
        notes.write_text("user notes")

        with pytest.raises(ValueError, match="isn't empty") as excinfo:
            project.save_as(target_dir)

        assert isinstance(excinfo.value.__cause__, FileExistsError)
        assert notes.read_text() == "user notes"
        assert project.path == first_dir

    def test_save_as_refuses_a_locked_sample_model(self, tmp_path: Path):
        """A sample model whose files a run is writing keeps the project from saving.

        The check comes before any fork, so the target directory is never created.
        """
        sample_model = _LockedSampleModel(name="TestSampleModel")
        analysis = Analysis(
            name="TestAnalysis",
            sample_model=sample_model,
            equilibration=Equilibration(force_field=ForceField(name="TestForceField")),
        )
        project = Project(name="TestProject", sample_model=sample_model, analysis=analysis)
        target_dir = tmp_path / "elsewhere"

        with pytest.raises(RuntimeError, match="TestSampleModel"):
            project.save_as(target_dir)

        assert not target_dir.exists()

    def test_save_as_with_overwrite_replaces_a_saved_project(self, tmp_path: Path):
        """With overwrite, the directory ends up describing the project as it is now.

        The record is rewritten, so what loads from the directory afterwards carries
        the state the project was saved with the second time.
        """
        project = self._project_with_files(tmp_path)
        target_dir = tmp_path / "elsewhere"
        project.save_as(target_dir)
        project.title = "renamed"

        project.save_as(target_dir, overwrite=True)

        assert Project.load(target_dir).title == "renamed"

    def test_modified_follows_the_project_into_its_new_dir(self, tmp_path: Path):
        """The time a project reports is the one of the directory it works in now.

        save_as leaves the previous directory untouched, so its record keeps the time
        of the earlier save while the project goes on reporting the new one. The first
        record's time is set back by hand, so the two are told apart by more than how
        fast the saves run.
        """
        project = self._project_with_files(tmp_path)
        first_dir = tmp_path / "first"
        second_dir = tmp_path / "second"
        project.save_as(first_dir)
        old_time = datetime(2000, 1, 1, tzinfo=UTC)
        os.utime(first_dir / "ser_data.yaml", (old_time.timestamp(), old_time.timestamp()))

        project.save_as(second_dir)

        saved_at = project.modified
        assert saved_at is not None
        assert (datetime.now(UTC) - saved_at).total_seconds() < 60
        assert last_saved(first_dir) == old_time


@pytest.mark.usefixtures("fresh_file_manager")
class TestProjectLoad:
    """Tests for Project.load.

    The AppFileManager singleton is torn down and rebuilt around every test so each
    starts with an empty working area. Project, SampleModel and Analysis all reach for
    the library on default construction, so every part is injected instead.
    """

    def _project_with_files(self, tmp_path: Path, *, is_example: bool = False) -> Project:
        """A project whose sample model, solvent and force field each hold one file.

        The sources lie outside any project directory and are named after neither
        their asset nor their class, so a file found in a project directory was put
        there by the save. *is_example* builds the prefilled kind instead.
        """
        model_file = tmp_path / "model_raw.gro"
        model_file.write_text("sample model")
        solvent_file = tmp_path / "solvent_raw.itp"
        solvent_file.write_text("solvent topology")
        force_field_file = tmp_path / "force_field_raw.itp"
        force_field_file.write_text("force field")
        sample_model = SampleModel(
            name="TestSampleModel",
            buffer=Buffer(
                name="TestBuffer", solvent=Solvent(name="TestSolvent", paths=[solvent_file])
            ),
            paths=[model_file],
        )
        analysis = Analysis(
            name="TestAnalysis",
            sample_model=sample_model,
            equilibration=Equilibration(
                force_field=ForceField(name="TestForceField", paths=[force_field_file])
            ),
        )
        return Project(
            name="TestProject",
            sample_model=sample_model,
            analysis=analysis,
            is_example=is_example,
        )

    def test_load_of_an_example_gives_a_new_project(self, tmp_path: Path):
        """An example opens as a project of the user's own, not as itself.

        The record says it is an example, so the loaded project keeps the directory it
        was registered with when it was built instead of adopting the example's, and
        carries the flag no longer. The example stays out of the user's projects, so
        what the application offers as a starting point is never one of them.
        """
        example_dir = tmp_path / "examples" / "Demo"
        example = self._project_with_files(tmp_path, is_example=True)
        example.save_as(example_dir)

        loaded = Project.load(example_dir)

        assert loaded.is_example is False
        assert loaded.path != example_dir
        assert example_dir.resolve() not in _available_dirs()

    def test_changes_to_a_loaded_example_never_reach_it(self, tmp_path: Path):
        """What the user does with an opened example is saved away from the example.

        The loaded project is given a new title and an asset the example never had,
        then saved. Its own directory takes both, while the example keeps the record
        it was shipped with, the flag included, and gains no files, so it goes on
        being offered as the same starting point.
        """
        example_dir = tmp_path / "examples" / "Demo"
        example = self._project_with_files(tmp_path, is_example=True)
        example.title = "Example title"
        example.save_as(example_dir)
        loaded = Project.load(example_dir)
        component_file = tmp_path / "component_raw.itp"
        component_file.write_text("component topology")
        component = Component(name="TestComponent", paths=[component_file])
        loaded.title = "Changed by the user"
        loaded.sample_model.structure.components.append(component)

        loaded.save()

        own_copy = loaded.path / "Component" / component.full_name / "component_raw.itp"
        assert own_copy.read_text() == "component topology"
        assert not (example_dir / "Component").exists()
        with (example_dir / "ser_data.yaml").open("r", encoding="utf-8") as fstream:
            record = yaml.safe_load(fstream)
        assert record["data"]["title"]["data"] == "Example title"
        assert record["data"]["is_example"]["data"] is True

    def test_load_after_relocating_the_project_dir(self, tmp_path: Path):
        """A project loads from wherever its directory has been moved to.

        The record names every file relative to the directory holding it, so what
        decides a load is where the record lies now, not where it was written. The
        directory saved into is removed, so nothing can be reached by its old
        location, and the assets nested below the sample model and the analysis have
        to follow the move as well as they do.
        """
        project = self._project_with_files(tmp_path)
        sample_model_dir = project.sample_model.full_name
        force_field_dir = project.analysis.equilibration.force_field.full_name
        saved_dir = tmp_path / "saved"
        project.save_as(saved_dir)
        received_dir = tmp_path / "received" / "TestProject"
        shutil.copytree(saved_dir, received_dir)
        shutil.rmtree(saved_dir)

        loaded = Project.load(received_dir)

        model_copy = received_dir / "SampleModel" / sample_model_dir / "model_raw.gro"
        force_field_copy = (
            received_dir / "ForceField" / force_field_dir / "force_field_raw.itp"
        )
        assert set(loaded.sample_model.paths) == {model_copy}
        assert set(loaded.analysis.equilibration.force_field.paths) == {force_field_copy}
        assert model_copy.read_text() == "sample model"
        assert force_field_copy.read_text() == "force field"

    def test_load_restores_serialized_attributes(self, tmp_path: Path):
        """A loaded project carries the state its record was written with.

        The project is given values that are none of the defaults, so an attribute
        dropped on the way through the record cannot pass by coincidence. The loaded
        project is its own object, with a uid of its own.
        """
        project = self._project_with_files(tmp_path)
        project.title = "Test title"
        project.description = "Test description"
        target_dir = tmp_path / "saved"
        project.save_as(target_dir)

        loaded = Project.load(target_dir)

        assert loaded is not project
        assert loaded.name == "TestProject"
        assert loaded.full_name != project.full_name
        assert loaded.title == "Test title"
        assert loaded.description == "Test description"
        assert loaded.sample_model.name == "TestSampleModel"
        assert loaded.analysis.name == "TestAnalysis"

    def test_load_gives_one_sample_model_to_project_analysis_and_equilibration(
        self, tmp_path: Path
    ):
        """The sample model the analysis and its equilibration link is the project's own.

        Only the project saves the model; the load links it again, so the analysis
        and its equilibration don't work on a copy the project never sees changed.
        """
        project = self._project_with_files(tmp_path)
        target_dir = tmp_path / "saved"
        project.save_as(target_dir)

        loaded = Project.load(target_dir)

        assert loaded.analysis._sample_model is loaded.sample_model
        assert loaded.analysis.equilibration._sample_model is loaded.sample_model

    def test_load_registers_the_directory_it_came_from(self, tmp_path: Path):
        """A loaded project lives in the directory it was loaded from.

        Building the project registers a default directory it never used, which the
        load has to replace, or a later save would write somewhere else entirely. The
        directory is recorded among the available projects too.
        """
        project = self._project_with_files(tmp_path)
        target_dir = tmp_path / "saved"
        project.save_as(target_dir)

        loaded = Project.load(target_dir)

        assert loaded.path == target_dir
        assert target_dir.resolve() in _available_dirs()

    def test_loaded_project_edits_files_in_place(self, tmp_path: Path):
        """A loaded project goes on working in the directories its assets were saved in.

        The loaded solvent has a uid of its own, so its full name no longer matches the
        directory holding its file. Forking it for an in-place edit still finds the
        file where it lies, even after the project is saved again, instead of copying
        it to Temp or to a directory under the new name.
        """
        project = self._project_with_files(tmp_path)
        target_dir = tmp_path / "saved"
        project.save_as(target_dir)
        loaded = Project.load(target_dir)
        solvent = loaded.sample_model.buffer.solvent
        held = solvent.paths

        loaded.save()
        solvent.fork_files_to_asset_dir()

        assert solvent.paths == held

    def test_load_binds_an_asset_whose_files_lie_only_in_a_subdirectory(self, tmp_path: Path):
        """An asset whose files all lie in a subdirectory goes on working where it was saved.

        The loaded sample model has a fresh uid, so only where its files lie tells which
        directory in the project is its own.
        """
        sample_model = SampleModel(name="TestSampleModel")
        stage_dir = AppFileManager().locate_asset_dir(sample_model) / "eq0"
        stage_dir.mkdir()
        (stage_dir / "out.gro").write_text("stage 0")
        sample_model.paths = [stage_dir / "out.gro"]
        analysis = Analysis(
            name="TestAnalysis",
            sample_model=sample_model,
            equilibration=Equilibration(force_field=ForceField(name="TestForceField")),
        )
        project = Project(name="TestProject", sample_model=sample_model, analysis=analysis)
        target_dir = tmp_path / "saved"
        project.save_as(target_dir)

        loaded = Project.load(target_dir)

        saved_dir = target_dir.resolve() / "SampleModel" / sample_model.full_name
        assert AppFileManager().locate_asset_dir(loaded.sample_model) == saved_dir

    def test_load_raises_for_a_directory_without_a_record(self, tmp_path: Path):
        """A directory holding no record is not a project.

        The record is what a load reads, so its absence is reported rather than left
        to surface as a half-built project.
        """
        empty_dir = tmp_path / "empty"
        empty_dir.mkdir()

        with pytest.raises(ValueError):
            Project.load(empty_dir)


class _LockedSampleModel(SampleModel):
    """A sample model whose files a run is writing, for as long as it exists."""

    @property
    def files_locked(self) -> bool:
        return True
