import pytest

from shapes.project.analysis import (
    Analysis, AnalysisConfiguration, Equilibration, ForceField, Stage,
)
from shapes.project.base.collection import BaseCollection
from shapes.project.files import AppFileManager
from shapes.project.species import Buffer, Solvent
from shapes.project.sample_model import SampleModel


class TestAnalysis:
    def test_serialization_roundtrip(self):
        # Analysis loads real assets from the library on default construction, so faux
        # dependencies (an equilibration with a faux force field, and a sample model
        # with a faux solvent) are injected to keep this roundtrip free of library
        # side-effects.
        obj = Analysis(
            name="TestAnalysis",
            equilibration=Equilibration(
                name="FauxEquilibration", force_field=ForceField(name="FauxForceField")
            ),
            sample_model=SampleModel(
                name="FauxSampleModel",
                buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")),
            ),
        )
        ser = obj.to_dict()
        restored = Analysis.from_dict(ser)

        # Analysis._attr_param_map serializes:
        #   name -> scalar
        #   paths -> empty collection (compare length)
        #   equilibration, sample_model -> BaseItems (compare name)
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)
        assert restored.equilibration.name == obj.equilibration.name
        assert restored.sample_model.name == obj.sample_model.name


class TestEquilibration:
    def test_serialization_roundtrip(self, tmp_path):
        # A faux force field keeps the library out; the stage holds a real file.
        gro = tmp_path / "Model-eq0.gro"
        gro.write_text("coordinates")
        obj = Equilibration(
            name="TestEquilibration",
            force_field=ForceField(name="FauxForceField"),
            stages=BaseCollection([Stage(name="eq0", paths=[gro])], uniques=True),
            first_stage=1,
            last_stage=3,
            threads=4,
            restrain_to_box_center=True,
        )
        ser = obj.to_dict()
        restored = Equilibration.from_dict(ser)

        # Equilibration._attr_param_map serializes:
        #   name, first_stage, last_stage, threads, restrain_to_box_center -> scalars
        #   force_field, configuration -> BaseItems (compare name, or the class)
        #   stages -> BaseCollection of Stage (compare names and the stage's file)
        #   paths -> empty collection
        assert restored.name == "TestEquilibration"
        assert restored.force_field.name == "FauxForceField"
        assert type(restored.configuration) is AnalysisConfiguration
        assert [stage.name for stage in restored.stages] == ["eq0"]
        assert restored.stages[0].paths == (gro,)
        assert restored.first_stage == 1
        assert restored.last_stage == 3
        assert restored.threads == 4
        assert restored.restrain_to_box_center is True
        assert restored.paths == ()

    def test_stage_is_none_without_a_run(self):
        equilibration = Equilibration(
            name="TestEquilibration", force_field=ForceField(name="FauxForceField")
        )

        assert equilibration.stage is None


@pytest.mark.usefixtures("fresh_file_manager")
class TestEquilibrationRun:
    """Tests for Equilibration.run refusing before anything is copied or started.

    The conftest points gmx at a missing file, so no stage ever runs.
    """

    @staticmethod
    def _model(tmp_path, *names: str) -> SampleModel:
        """A model holding hand-written files of the given names."""
        for name in names:
            (tmp_path / name).write_text(name)
        return SampleModel(
            name="Model",
            buffer=Buffer(name="TestBuffer", solvent=Solvent(name="FauxSolvent")),
            paths=[tmp_path / name for name in names],
        )

    @staticmethod
    def _equilibration(tmp_path, *mdp_names: str, **settings) -> Equilibration:
        """An equilibration with a hand-written force field and .mdp files."""
        force_field = tmp_path / "CHARMM36.itp"
        force_field.write_text("force field")
        for name in mdp_names:
            (tmp_path / name).write_text(name)
        return Equilibration(
            name="TestEquilibration",
            force_field=ForceField(name="TestForceField", paths=[force_field]),
            configuration=AnalysisConfiguration(paths=[tmp_path / name for name in mdp_names]),
            **settings,
        )

    def test_model_without_its_files_is_refused(self, tmp_path):
        """An unassembled model holds no .gro and .top to start from."""
        model = self._model(tmp_path)
        equilibration = self._equilibration(tmp_path, "equil0.mdp")

        with pytest.raises(ValueError, match="holds no assembled .gro and .top"):
            equilibration.run(model)

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []

    def test_missing_mdp_is_refused(self, tmp_path):
        """A gap among the configuration's stages names the missing .mdp, before any copy."""
        model = self._model(tmp_path, "Model.gro", "Model.top")
        equilibration = self._equilibration(tmp_path, "equil0.mdp", "equil2.mdp")

        with pytest.raises(ValueError, match="holds no equil1.mdp"):
            equilibration.run(model)

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []

    def test_later_stage_without_a_finished_previous_one_is_refused(self, tmp_path):
        """Stage 1 starts from stage 0's final .gro, which no stage holds yet."""
        model = self._model(tmp_path, "Model.gro", "Model.top")
        equilibration = self._equilibration(
            tmp_path, "equil0.mdp", "equil1.mdp", first_stage=1
        )

        with pytest.raises(ValueError, match="Stage 0 hasn't finished"):
            equilibration.run(model)

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []


class TestStage:
    """Tests for Stage."""

    def test_rename_is_refused(self):
        stage = Stage(name="eq0")

        with pytest.raises(ValueError, match="can't be renamed"):
            stage.name = "eq1"

        assert stage.name == "eq0"

    def test_serialization_roundtrip(self, tmp_path):
        gro = tmp_path / "Model-eq0.gro"
        gro.write_text("coordinates")
        obj = Stage(name="eq0", paths=[gro])
        ser = obj.to_dict()
        restored = Stage.from_dict(ser)

        # Stage._attr_param_map: name (through __init__, not the refusing setter) and
        # paths.
        assert restored.name == "eq0"
        assert restored.paths == obj.paths == (gro,)
