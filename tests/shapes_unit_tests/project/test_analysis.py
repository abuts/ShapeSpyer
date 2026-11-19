import json
import time
from types import SimpleNamespace
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pytest
import sinccity

from shapes.project.analysis import (
    Analysis, AnalysisConfiguration, Equilibration, ForceField, SansCurve, Stage,
)
from shapes.project.base.collection import BaseCollection
from shapes.project.files import AppFileManager
from shapes.project.project import Project
from shapes.project.species import Buffer, Component, Solvent
from shapes.project.sample_model import SampleModel
from shapes.project.structure import BallStructure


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
        #   equilibration -> BaseItem (compare name)
        # The linked sample model is the project's to save, so it comes back unlinked
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)
        assert restored.equilibration.name == obj.equilibration.name
        assert restored._sample_model is None

    @staticmethod
    def _analysis(**kwargs) -> Analysis:
        """An analysis whose equilibration has a faux force field, to keep the library out."""
        return Analysis(
            name="TestAnalysis",
            equilibration=Equilibration(force_field=ForceField(name="FauxForceField")),
            **kwargs,
        )

    def test_init_links_the_model_to_the_equilibration(self):
        model = SampleModel(buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")))

        analysis = self._analysis(sample_model=model)

        assert analysis._sample_model is model
        assert analysis.equilibration._sample_model is model

    def test_set_sample_model_reaches_the_equilibration(self):
        analysis = self._analysis()
        model = SampleModel(buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")))

        analysis.set_sample_model(model)

        assert analysis._sample_model is model
        assert analysis.equilibration._sample_model is model

    def test_new_equilibration_is_linked_to_the_model(self):
        model = SampleModel(buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")))
        analysis = self._analysis(sample_model=model)
        equilibration = Equilibration(force_field=ForceField(name="FauxForceField"))

        analysis.equilibration = equilibration

        assert equilibration._sample_model is model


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

    @pytest.mark.parametrize(
        ("rows", "expected"),
        [
            (["starting mdrun 'small'", "25000 steps,     25.0 ps.", "step 0"], 0),
            (
                ["25000 steps,     25.0 ps.", "step 5000, will finish Wed Nov  4 16:38:06 2026"],
                20,
            ),
            (["25000 steps,     25.0 ps.", "step 24750, remaining wall clock time:     3 s"], 99),
            (["25000 steps,     25.0 ps.", "step 25000", "$ gmx grompp -f equil2.mdp"], None),
            (["   Number of steps    =         5000", "Step=   12, Dmax= 7.4e-02 nm"], None),
            (["-1 steps, infinite ps.", "step 500"], None),
        ],
        ids=[
            "first step", "will finish", "remaining time", "next grompp", "minimisation",
            "no limit",
        ],
    )
    def test_progress_reads_the_running_stage(self, rows, expected):
        """The step of mdrun's progress row over the steps it printed at its start."""
        equilibration = Equilibration(
            name="TestEquilibration", force_field=ForceField(name="FauxForceField")
        )
        equilibration._job = SimpleNamespace(
            console=["$ gmx mdrun -v", *rows], step=1, locked=lambda: True
        )

        assert equilibration.progress == expected

    def test_progress_is_none_without_a_run(self):
        equilibration = Equilibration(
            name="TestEquilibration", force_field=ForceField(name="FauxForceField")
        )

        assert equilibration.progress is None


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
    def _equilibration(
        tmp_path, *mdp_names: str, model: SampleModel | None = None, **settings
    ) -> Equilibration:
        """An equilibration with a hand-written force field and .mdp files, linked to
        *model*.
        """
        force_field = tmp_path / "CHARMM36.itp"
        force_field.write_text("force field")
        for name in mdp_names:
            (tmp_path / name).write_text(name)
        equilibration = Equilibration(
            name="TestEquilibration",
            force_field=ForceField(name="TestForceField", paths=[force_field]),
            configuration=AnalysisConfiguration(paths=[tmp_path / name for name in mdp_names]),
            **settings,
        )
        equilibration.set_sample_model(model)
        return equilibration

    def test_run_without_a_linked_model_is_refused(self, tmp_path):
        """With no model linked there is nothing to start from, so nothing is copied."""
        equilibration = self._equilibration(tmp_path, "equil0.mdp")

        with pytest.raises(ValueError, match="has no sample model"):
            equilibration.run()

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []

    def test_model_without_its_files_is_refused(self, tmp_path):
        """An unassembled model holds no .gro and .top to start from."""
        model = self._model(tmp_path)
        equilibration = self._equilibration(tmp_path, "equil0.mdp", model=model)

        with pytest.raises(ValueError, match="holds no assembled .gro and .top"):
            equilibration.run()

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []

    def test_missing_mdp_is_refused(self, tmp_path):
        """A gap among the configuration's stages names the missing .mdp, before any copy."""
        model = self._model(tmp_path, "Model.gro", "Model.top")
        equilibration = self._equilibration(tmp_path, "equil0.mdp", "equil2.mdp", model=model)

        with pytest.raises(ValueError, match="holds no equil1.mdp"):
            equilibration.run()

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []

    def test_later_stage_without_a_finished_previous_one_is_refused(self, tmp_path):
        """Stage 1 starts from stage 0's final .gro, which no stage holds yet."""
        model = self._model(tmp_path, "Model.gro", "Model.top")
        equilibration = self._equilibration(
            tmp_path, "equil0.mdp", "equil1.mdp", model=model, first_stage=1
        )

        with pytest.raises(ValueError, match="Stage 0 hasn't finished"):
            equilibration.run()

        assert equilibration.paths == ()
        assert len(equilibration.stages) == 0
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []

    def test_model_files_named_otherwise_are_found(self, tmp_path):
        """A model reloaded under a new uid name finds its files, named by the old one."""
        model = self._model(tmp_path, "Old.gro", "Old.top")
        equilibration = self._equilibration(tmp_path, "equil0.mdp", "equil2.mdp", model=model)

        # Past the model's files, the next check refuses
        with pytest.raises(ValueError, match="holds no equil1.mdp"):
            equilibration.run()

    def test_later_stage_finds_its_inputs_named_otherwise(self, tmp_path):
        """Stage 1 starts from stage 0's final .gro, not its posres reference, and checks
        the copied .top, whatever model name they were written under.
        """
        model = self._model(tmp_path, "Old.gro", "Old.top")
        copied_top = tmp_path / "copies" / "Old.top"
        copied_top.parent.mkdir()
        copied_top.write_text("Old.top")
        reference = tmp_path / "Old-eq0-posres.gro"
        final = tmp_path / "Old-eq0.gro"
        for path in (reference, final):
            path.write_text(path.name)
        equilibration = self._equilibration(
            tmp_path, "equil0.mdp", "equil1.mdp", model=model, first_stage=1,
            stages=BaseCollection([Stage(name="eq0", paths=[reference, final])], uniques=True),
            paths=[copied_top],
        )

        # Past the stage inputs, the missing gmx refuses
        with pytest.raises(ValueError, match="Can't equilibrate without GROMACS"):
            equilibration.run()

    def test_monitor_progress_is_refused_outside_jupyter(self, tmp_path):
        """The progress widget needs a Jupyter kernel; nothing is copied without one."""
        model = self._model(tmp_path, "Model.gro", "Model.top")
        equilibration = self._equilibration(tmp_path, "equil0.mdp", model=model)

        with pytest.raises(ValueError, match="needs a notebook"):
            equilibration.run(monitor_progress=True)

        assert equilibration.paths == ()
        assert list(AppFileManager().locate_asset_dir(equilibration).iterdir()) == []


class TestStage:
    """Tests for Stage."""

    def test_rename_is_refused(self):
        stage = Stage(name="eq0")

        with pytest.raises(ValueError, match="can't be renamed"):
            stage.name = "eq1"

        assert stage.name == "eq0"

    def test_final_structure_leaves_out_the_posres_reference(self, tmp_path):
        reference = tmp_path / "Old-eq0-posres.gro"
        final = tmp_path / "Old-eq0.gro"
        for path in (reference, final):
            path.write_text(path.name)

        assert Stage(name="eq0", paths=[reference, final]).final_structure == final
        assert Stage(name="eq1").final_structure is None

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


@pytest.fixture
def sans_model(tmp_path):
    """A model of two SUR molecules with a water, and a stage where they moved apart.

    SUR.itp gives the masses of SUR's atoms. The water is not one of the model's
    components, so it is left out of the aggregate.
    """
    topology = tmp_path / "SUR.itp"
    topology.write_text(
        "[ moleculetype ]\n"
        "SUR     3\n"
        "\n"
        "[ atoms ]\n"
        "   1    CT      1      SUR    CA     1  -0.300  12.011\n"
        "   2    HC      1      SUR   HA1     1   0.150   1.008\n"
        "   3    HC      1      SUR   HA2     1   0.150   1.008\n"
    )
    structure = BallStructure(name="TestBall")
    structure.components.append(Component(name="SUR", paths=[topology]))

    def gro(path, shift):
        path.write_text(
            "SUR\n"
            "    9\n"
            "    1SUR     CA    1   1.000   1.000   1.000\n"
            "    1SUR    HA1    2   1.109   1.000   1.000\n"
            "    1SUR    HA2    3   1.000   1.109   1.000\n"
            f"    2SUR     CA    4   {1.5 + shift:.3f}   1.000   1.000\n"
            f"    2SUR    HA1    5   {1.609 + shift:.3f}   1.000   1.000\n"
            f"    2SUR    HA2    6   {1.5 + shift:.3f}   1.109   1.000\n"
            "    3TIP3   OH2    7   0.300   0.300   0.300\n"
            "    3TIP3    H1    8   0.396   0.300   0.300\n"
            "    3TIP3    H2    9   0.300   0.396   0.300\n"
            "   3.00000   3.00000   3.00000\n"
        )
        return path

    model = SampleModel(
        name="Model",
        structure=structure,
        buffer=Buffer(name="TestBuffer", solvent=Solvent(name="FauxSolvent")),
        paths=[gro(tmp_path / "Model.gro", 0.0)],
    )
    stage = Stage(name="eq0", paths=[gro(tmp_path / "Model-eq0.gro", 0.5)])
    return model, stage


class TestSansCurve:
    """Tests for SansCurve: the wiring to SincCity, whose own tests check the physics."""

    MASSES = {"SUR": [12.011, 1.008, 1.008]}

    @staticmethod
    def _record(curve: SansCurve) -> dict[str, Any]:
        record = next(path for path in curve.paths if path.suffix == ".json")
        return json.loads(record.read_text(encoding="utf-8"))

    def test_stage_curve_is_what_sinccity_gives(self, sans_model):
        """The stage's .gro, the SUR residues and SUR.itp's masses go to SincCity.

        The curve lands in a .dat named after the curve, read back by data; the notes
        and the mass-weighted Rg come from the .json beside it.
        """
        model, stage = sans_model
        curve = SansCurve(stage, name="eq0", q_points=16)

        curve.calculate(model)

        calculator = sinccity.GenericScatteringCalculator()
        calculator.load_structure(stage.paths[0], residues=["SUR"], masses=self.MASSES)
        calculator.set_q_grid(0.002, 0.2, 16)
        calculator.set_params(sld_solvent=-0.56, size_pd=0.25)
        expected = calculator.calculate()
        dat = next(path for path in curve.paths if path.suffix == ".dat")
        assert dat.name == "eq0.dat"
        np.testing.assert_allclose(curve.data.x, expected.q, rtol=1e-12)
        np.testing.assert_allclose(curve.data.y, expected.intensity, rtol=1e-12)
        assert curve.notes == expected.notes
        assert curve.rg == pytest.approx(
            calculator.structure.radius_of_gyration("mass").value
        )

    def test_model_curve_reads_the_model_gro(self, sans_model):
        model, _ = sans_model
        curve = SansCurve(model, name="model", q_points=16)

        curve.calculate(model)

        assert self._record(curve)["settings"]["basename"] == "Model.gro"

    def test_settings_reach_sinccity(self, sans_model):
        """Each setting arrives as SincCity's own; the solvent SLD unchanged, in 1e-6/Å²."""
        model, stage = sans_model
        curve = SansCurve(
            stage, name="eq0", q_min=0.01, q_max=0.5, q_points=8, q_log=False,
            solvent_sld=6.36, deuterated=["SUR"], size_spread=0.1, scale=2.0,
            background=0.1, kernel="average",
        )

        curve.calculate(model)

        settings = self._record(curve)["settings"]
        params = settings["params"]
        assert settings["q_grid"] == {
            "qmin": 0.01, "qmax": 0.5, "npoints": 8, "spacing": "linear",
        }
        assert (
            params["sld_solvent"], params["deuterated"], params["size_pd"],
            params["scale"], params["background"], params["kernel"],
        ) == (6.36, ["SUR"], 0.1, 2.0, 0.1, "average")
        assert settings["reader_options"]["residues"] == ["SUR"]
        assert settings["reader_options"]["masses"] == self.MASSES

    def test_background_run_gives_the_same_curve(self, sans_model):
        """SincCity runs in a spawn child; the job takes its files in once it ends."""
        model, stage = sans_model
        blocking = SansCurve(stage, name="blocking", q_points=16)
        blocking.calculate(model)
        curve = SansCurve(stage, name="eq0", q_points=16)

        curve.calculate(model, background=True)
        deadline = time.monotonic() + 60
        while curve.files_locked and time.monotonic() < deadline:
            time.sleep(0.1)

        assert curve.job.error is None
        np.testing.assert_allclose(curve.data.y, blocking.data.y, rtol=1e-12)

    def test_serialization_roundtrip(self, sans_model):
        model, stage = sans_model
        curve = SansCurve(
            stage, name="eq0", q_points=16, deuterated=["SUR"], size_spread=0.1,
            kernel="average",
        )
        curve.calculate(model)

        restored = SansCurve.from_dict(curve.to_dict())

        # SansCurve.__init__ takes these as parameters, with paths and name from BaseAsset
        assert restored.name == "eq0"
        assert restored.source.name == "eq0"
        assert restored.deuterated == ("SUR",)
        assert (restored.q_points, restored.size_spread, restored.kernel) == (
            16, 0.1, "average",
        )
        assert restored.paths == curve.paths
        np.testing.assert_allclose(restored.data.y, curve.data.y)

    def test_plot_draws_log_log(self, sans_model):
        model, stage = sans_model
        curves = [SansCurve(stage, name="eq0", q_points=16), SansCurve(model, name="model")]
        for curve in curves:
            curve.calculate(model)

        ax = curves[0].plot()
        curves[1].plot(ax)

        assert len(ax.get_lines()) == 2
        assert (ax.get_xscale(), ax.get_yscale()) == ("log", "log")
        plt.close(ax.figure)

    def test_nothing_before_calculate(self, sans_model):
        _, stage = sans_model
        curve = SansCurve(stage, name="eq0")

        assert (curve.data, curve.notes, curve.rg) == (None, (), None)
        with pytest.raises(ValueError, match="calculate it first"):
            curve.plot()

    @pytest.mark.parametrize("case", ["no source", "no .gro"])
    def test_rejects(self, sans_model, case):
        model, _ = sans_model
        curve = {
            "no source": SansCurve(name="x"),
            "no .gro": SansCurve(Stage(name="eq1"), name="x"),
        }[case]

        with pytest.raises(ValueError, match="no source|holds no"):
            curve.calculate(model)


class TestAnalysisSans:
    def test_serialization_roundtrip_relinks_the_sources(self, sans_model):
        """The curves come back pointing at the restored model and stage, not at copies."""
        model, stage = sans_model
        equilibration = Equilibration(
            name="TestEquilibration",
            force_field=ForceField(name="FauxForceField"),
            stages=BaseCollection([stage], uniques=True),
        )
        analysis = Analysis(name="TestAnalysis", equilibration=equilibration)
        analysis.sans.append(SansCurve(model, name="Model", q_points=16))
        analysis.sans.append(SansCurve(stage, name="eq0", deuterated=["SUR"]))
        # The project saves the model, which the analysis only links
        project = Project(name="TestProject", sample_model=model, analysis=analysis)

        restored = Project.from_dict(project.to_dict())

        sans = restored.analysis.sans
        assert [curve.name for curve in sans] == ["Model", "eq0"]
        assert sans[0].source is restored.sample_model
        assert sans[1].source is restored.analysis.equilibration.stages[0]
        assert (sans[0].q_points, sans[1].deuterated) == (16, ("SUR",))
