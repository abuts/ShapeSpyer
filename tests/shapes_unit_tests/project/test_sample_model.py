from shapes.project.core import Ions
from shapes.project.core.assets import Solvent
from shapes.project.sample_model import SampleModel
from shapes.project.structure import Structure


class TestSampleModel:
    def test_serialization_roundtrip(self):
        # A faux solvent, structure, and ions are injected so every nested BaseItem
        # dependency is controlled and the roundtrip stays offline (SampleModel loads a
        # real solvent by default).
        obj = SampleModel(
            solvent=Solvent(name="FauxSolvent"),
            structure=Structure(name="FauxStructure"),
            ions=Ions(length_limit=2),
        )
        ser = obj.to_dict()
        restored = SampleModel.from_dict(ser)

        # SampleModel._attr_param_map serializes:
        #   name -> scalar
        #   paths -> empty collection (compare length)
        #   solvent, structure, ions -> BaseItems (compare their scalar attrs)
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)
        assert restored.solvent.name == obj.solvent.name
        assert restored.structure.name == obj.structure.name
        assert restored.ions.name == obj.ions.name
        assert restored.ions.length_limit == obj.ions.length_limit
