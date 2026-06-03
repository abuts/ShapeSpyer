from shapes.project.analysis import Analysis, ForceField
from shapes.project.core.assets import Solvent
from shapes.project.project import Project
from shapes.project.sample_model import SampleModel


class TestProject:
    def test_serialization_roundtrip(self):
        # Project, SampleModel, and Analysis all load assets from the library on default
        # construction, so faux dependencies are injected to isolate this roundtrip.
        obj = Project(
            sample_model=SampleModel(solvent=Solvent(name="FauxSolvent")),
            analysis=Analysis(force_field=ForceField(name="FauxForceField")),
        )
        ser = obj.to_dict()
        restored = Project.from_dict(ser)

        # Project._attr_param_map: name, title, description (scalars);
        # sample_model, analysis (BaseItems -> compare their scalar attr: name).
        assert restored.name == obj.name
        assert restored.title == obj.title
        assert restored.description == obj.description
        assert restored.sample_model.name == obj.sample_model.name
        assert restored.analysis.name == obj.analysis.name
