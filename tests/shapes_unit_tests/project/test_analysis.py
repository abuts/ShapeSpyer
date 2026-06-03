from shapes.project.analysis import Analysis, ForceField
from shapes.project.core.assets import Solvent
from shapes.project.sample_model import SampleModel


class TestAnalysis:
    def test_serialization_roundtrip(self):
        # Analysis loads real assets from the library on default construction, so faux
        # dependencies (force field, and a sample model with a faux solvent) are injected
        # to keep this roundtrip free of library side-effects.
        obj = Analysis(
            force_field=ForceField(name="FauxForceField"),
            sample_model=SampleModel(name="FauxSampleModel", solvent=Solvent(name="FauxSolvent")),
        )
        ser = obj.to_dict()
        restored = Analysis.from_dict(ser)

        # Analysis._attr_param_map serializes:
        #   name, steps -> scalars
        #   paths -> empty collection (compare length)
        #   configuration, force_field, sample_model -> BaseItems (compare scalar attr: name)
        assert restored.name == obj.name
        assert restored.steps == obj.steps
        assert len(restored.paths) == len(obj.paths)
        assert restored.configuration.name == obj.configuration.name
        assert restored.force_field.name == obj.force_field.name
        assert restored.sample_model.name == obj.sample_model.name
