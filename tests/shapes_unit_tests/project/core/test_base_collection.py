from shapes.project.core import BaseCollection


class TestBaseCollection:
    def test_serialization_roundtrip(self):
        obj = BaseCollection()
        ser = obj.to_dict()
        restored = BaseCollection.from_dict(ser)

        # _attr_param_map serializes: name (scalar), length_limit (scalar),
        # _items (collection, empty by default -> compare length only).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert len(restored.names) == len(obj.names)
