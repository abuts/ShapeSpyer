import pytest

from shapes.project.core import BaseItem
from shapes.project.core.base_item import SerializedObj
from shapes.project.core import BaseCollection
from shapes.project.core import BaseAssetCollection
from shapes.project.core import BaseAsset
from shapes.project.core import Fractions
from shapes.project.layers import Lamella
from shapes.project.layers import Lamellae
from shapes.project.layers import Layer
from shapes.project.layers import Layers
from shapes.project.core import Component
from shapes.project.core import Components
from shapes.project.core import Ions
from shapes.project.analysis import Analysis
from shapes.project.project import Project
from shapes.project.sample_model import SampleModel
from shapes.project.structure import Structure
from shapes.project.structure import DiscreteStructure
from shapes.project.structure import RingStructure
from shapes.project.structure import BallStructure
from shapes.project.structure import VesicleStructure
from shapes.project.structure import RodStructure
from shapes.project.structure import BilayerStructure
from shapes.project.structure import MonolayerStructure
from shapes.project.structure import LatticeStructure


class ShallowItem(BaseItem):
    def __init__(
            self, 
            inner_attribute="inner", 
            read_write_attribute="read_write",
            name="shallow_item"
        ):
        super().__init__(name=name)
        self.inner_attribute = inner_attribute
        self._private_attribute = 42
        self.read_write_attribute = read_write_attribute

    @property
    def readonly_attribute(self):
        return self._private_attribute

    @property
    def read_write_attribute(self):
        return self._rw_attr

    @read_write_attribute.setter
    def read_write_attribute(self, value):
        self._rw_attr = value

    def random_method(self):
        return


@pytest.fixture
def shallow_item():
    return ShallowItem()


@pytest.fixture
def shallow_dict():
    return {
        "dtype": "ShallowItem", 
        "module": __name__, 
        "data": {
            "inner_attribute": {
                "dtype": "str", "data": "inner", "module": "builtins"
            },
            "read_write_attribute": {
                "dtype": "str", "data": "read_write", "module": "builtins"
            },
            "name": {
                "dtype": "str", "data": "shallow_item", "module": "builtins"
            }
        }
    }


class CustomPublicAttrsItem(ShallowItem):
    @property
    def _attr_param_map(self):
        return {f"name": "name", "read_write_attribute": "custom_attr"}


@pytest.fixture
def custom_public_attrs_item():
    return CustomPublicAttrsItem()


class SequenceItem(BaseItem):
    def __init__(
            self, 
            list_attribute=None, 
            tuple_attribute=None, 
            dict_attribute=None, 
            name="sequence_item"
        ):
        super().__init__(name=name)
        if list_attribute is None:
            self.list_attribute = ["list", "attribute", 15]
        else:
            self.list_attribute = list_attribute
        if tuple_attribute is None:
            self.tuple_attribute = ("tuple", "attribute", 20)
        else:
            self.tuple_attribute = tuple_attribute
        if dict_attribute is None:
            self.dict_attribute = {"dict": "attribute", "other": 42}
        else:
            self.dict_attribute = dict_attribute


@pytest.fixture
def sequence_item():
    return SequenceItem()


class NestedItem(BaseItem):
    def __init__(self, nested_attribute=None, name="nested_item"):
        super().__init__(name=name)
        self.nested_attribute = nested_attribute if nested_attribute else ShallowItem()


@pytest.fixture
def nested_item():
    return NestedItem()


class NestedSequenceItem(BaseItem):
    def __init__(self, nested_list_attribute=None, name="nested_sequence_item"):
        super().__init__(name=name)
        if nested_list_attribute is None:
            self.nested_list_attribute = [ShallowItem()]
        else:
            self.nested_list_attribute = nested_list_attribute


@pytest.fixture
def nested_sequence_item():
    return NestedSequenceItem()


class TestBaseItem:
    """Tests for BaseItem class"""

    def test_to_dict_shallow(self, shallow_item, shallow_dict):
        actual = shallow_item.to_dict(skip_id=True)
        
        expected = shallow_dict

        assert actual == expected

    def test_to_dict_sequence(self, sequence_item):
        actual = sequence_item.to_dict(skip_id=True)
        expected = {
            "module": __name__, 
            "dtype": "SequenceItem", 
            "data": {
                "list_attribute": {
                    "dtype": "list", 
                    "data": [
                        {"dtype": "str", "data": "list", "module": "builtins"}, 
                        {"dtype": "str", "data": "attribute", "module": "builtins"}, 
                        {"dtype": "int", "data": 15, "module": "builtins"} 
                    ], 
                    "module": "builtins"
                }, 
                "tuple_attribute": {
                    "dtype": "tuple", 
                    "data": [
                        {"dtype": "str", "data": "tuple", "module": "builtins"}, 
                        {"dtype": "str", "data": "attribute", "module": "builtins"}, 
                        {"dtype": "int", "data": 20, "module": "builtins"} 
                    ], 
                    "module": "builtins"
                }, 
                "dict_attribute": {
                    "dtype": "dict", 
                    "data": {
                        "dict": {"dtype": "str", "data": "attribute", "module": "builtins"}, 
                        "other": {"dtype": "int", "data": 42, "module": "builtins"}
                    }, 
                    "module": "builtins"
                }, 
                "name": {
                    "dtype": "str", "data": "sequence_item", "module": "builtins"
                }
            }
        }

        assert actual == expected

    def test_to_dict_nested(self, nested_item, shallow_dict):
        actual = nested_item.to_dict(skip_id=True)
        expected = {
            "dtype": "NestedItem", 
            "module": __name__, 
            "data": {
                "nested_attribute": shallow_dict,
                "name": {
                    "dtype": "str", "data": "nested_item", "module": "builtins"
                }
            }
        }

        assert actual == expected

    def test_to_dict_sequence_nested(self, nested_sequence_item, shallow_dict):
        actual = nested_sequence_item.to_dict(skip_id=True)
        expected = {
            "dtype": "NestedSequenceItem", 
            "module": __name__, 
            "data": {
                "nested_list_attribute": {
                    "dtype": "list", "data": [shallow_dict], "module": "builtins"
                },
                "name": {
                    "dtype": "str", "data": "nested_sequence_item", "module": "builtins"
                }
            }
        }

        assert actual == expected

    @pytest.mark.parametrize(
        "dtype,data,module,expected",
        [
            ("int", "42", "builtins", 42),
            ("bool", "True", "builtins", True),
            ("float", "42.1", "builtins", 42.1),
            ("str", "42", "builtins", "42"),
        ]
    )
    def test_from_dict_builtins(self, dtype, data, module, expected):
        actual = BaseItem._deserialize_attr_value(
            {"dtype": dtype, "module": module, "data": data}
        )

        assert actual == expected 

    @pytest.mark.parametrize(
        "dtype,data,expected",
        [
            ("int", "42", 42),
            ("bool", "True", True),
            ("float", "42.1", 42.1),
            ("str", "42", "42"),
        ]
    )
    def test_from_dict_builtins_fallback(self, dtype, data, expected):
        actual = BaseItem._deserialize_attr_value({"dtype": dtype, "data": data})

        assert actual == expected

    def test_from_dict_shallow(self, shallow_item):
        actual = ShallowItem.from_dict({
            "dtype": "ShallowItem", 
            "module": __name__,
            "id": 1234,
            "data": {
                "inner_attribute": {
                    "dtype": "str", "data": "inner", "module": "builtins"
                },
                "read_write_attribute": {
                    "dtype": "str", "data": "read_write", "module": "builtins"
                },
                "name": {
                    "dtype": "str", "data": "shallow_item", "module": "builtins"
                }
            }
        })
        
        assert actual == shallow_item

    def test_from_dict_sequence(self, sequence_item):
        actual = SequenceItem.from_dict({
            "module": __name__, 
            "dtype": "SequenceItem", 
            "id": 1234,
            "data": {
                "list_attribute": {
                    "dtype": "list", 
                    "data": [
                        {"dtype": "str", "data": "list", "module": "builtins"}, 
                        {"dtype": "str", "data": "attribute", "module": "builtins"}, 
                        {"dtype": "int", "data": 15, "module": "builtins"} 
                    ], 
                    "module": "builtins"
                }, 
                "tuple_attribute": {
                    "dtype": "tuple", 
                    "data": [
                        {"dtype": "str", "data": "tuple", "module": "builtins"}, 
                        {"dtype": "str", "data": "attribute", "module": "builtins"}, 
                        {"dtype": "int", "data": 20, "module": "builtins"} 
                    ], 
                    "module": "builtins"
                }, 
                "dict_attribute": {
                    "dtype": "dict", 
                    "data": {
                        "dict": {"dtype": "str", "data": "attribute", "module": "builtins"}, 
                        "other": {"dtype": "int", "data": 42, "module": "builtins"}
                    }, 
                    "module": "builtins"
                }, 
                "name": {
                    "dtype": "str", "data": "sequence_item", "module": "builtins"
                }
            }
        })
        
        assert actual == sequence_item

    def test_from_dict_nested(self, nested_item):
        actual = NestedItem.from_dict({
            "dtype": "NestedItem", 
            "module": __name__, 
            "id": 1234,
            "data": {
                "nested_attribute": {
                    "dtype": "ShallowItem", 
                    "module": __name__,
                    "id": 12345,
                    "data": {
                        "inner_attribute": {
                            "dtype": "str", "data": "inner", "module": "builtins"
                        },
                        "read_write_attribute": {
                            "dtype": "str", "data": "read_write", "module": "builtins"
                        },
                        "name": {
                            "dtype": "str", "data": "shallow_item", "module": "builtins"
                        }
                    }
                },
                "name": {
                    "dtype": "str", "data": "nested_item", "module": "builtins"
                }
            }
        })
        
        assert actual == nested_item

    def test_from_dict_nested_sequence(self, nested_sequence_item):
        actual = NestedSequenceItem.from_dict({
            "dtype": "NestedSequenceItem", 
            "module": __name__, 
            "id": 123,
            "data": {
                "nested_list_attribute": {
                    "dtype": "list", "data": [
                        {
                            "dtype": "ShallowItem", 
                            "module": __name__, 
                            "id": 1234,
                            "data": {
                                "inner_attribute": {
                                    "dtype": "str", "data": "inner", "module": "builtins"
                                },
                                "read_write_attribute": {
                                    "dtype": "str", "data": "read_write", "module": "builtins"
                                },
                                "name": {
                                    "dtype": "str", "data": "shallow_item", "module": "builtins"
                                }
                            }
                        }
                    ], "module": "builtins"
                },
                "name": {
                    "dtype": "str", "data": "nested_sequence_item", "module": "builtins"
                }
            }
        })
        
        assert actual == nested_sequence_item

    def test_from_dict_cyclic(self):
        cyclic_dict: SerializedObj = {
            "dtype": "ShallowItem", 
            "module": __name__, 
            "id": 123,
            "data": {
                "inner_attribute": {
                    "dtype": "ShallowItem", 
                    "module": __name__, 
                    "id": 123,
                    "data": {
                        "inner_attribute": {
                            "dtype": "str", "data": "inner", "module": "builtins"
                        },
                        "name": {
                            "dtype": "str", "data": "shallow_item", "module": "builtins"
                        }
                    }
                },
                "name": {
                    "dtype": "str", "data": "shallow_item", "module": "builtins"
                }
            }
        }
        with pytest.raises(ValueError):
            ShallowItem.from_dict(cyclic_dict)

    def test_from_dict_unique_reference(self):
        references_dict: SerializedObj = {
            "dtype": "ShallowItem", 
            "module": __name__, 
            "id": 123,
            "data": {
                "inner_attribute": {
                    "dtype": "ShallowItem", 
                    "module": __name__, 
                    "id": 1234,
                    "data": {
                        "inner_attribute": {
                            "dtype": "str", "data": "inner", "module": "builtins"
                        },
                        "name": {
                            "dtype": "str", "data": "shallow_item", "module": "builtins"
                        }
                    }
                },
                "read_write_attribute": {
                    "dtype": "ShallowItem", 
                    "module": __name__, 
                    "id": 1234,
                    "data": {
                        "inner_attribute": {
                            "dtype": "str", "data": "inner", "module": "builtins"
                        },
                        "name": {
                            "dtype": "str", "data": "shallow_item", "module": "builtins"
                        }
                    }
                },
                "name": {
                    "dtype": "str", "data": "shallow_item", "module": "builtins"
                }
            }
        }
        actual = ShallowItem.from_dict(references_dict)
        assert actual.inner_attribute is actual.read_write_attribute

    def test_to_dict_custom_public_attrs(self, custom_public_attrs_item):
        actual = custom_public_attrs_item.to_dict(skip_id=True)
        
        expected = {
            "dtype": "CustomPublicAttrsItem", 
            "module": __name__, 
            "data": {
                "name": {
                    "dtype": "str", "data": "shallow_item", "module": "builtins"
                },
                "custom_attr": {
                    "dtype": "str", "data": "read_write", "module": "builtins"
                }
            }
        }

        assert actual == expected

    @pytest.mark.parametrize(
        "child_cls",
        [
            BaseCollection,
            BaseAssetCollection,
            BaseAsset,
            Component,
            Components,
            Ions,
            Analysis,
            Project,
            SampleModel,
            Structure,
            DiscreteStructure,
            RingStructure,
            BallStructure,
            VesicleStructure,
            RodStructure,
            BilayerStructure,
            MonolayerStructure,
            LatticeStructure,
        ]
    )
    def test_children_implementation(self, child_cls):
        obj = child_cls()
        ser = obj.to_dict(skip_id=True)
        assert child_cls.from_dict(ser) == obj

    @pytest.mark.parametrize(
        "child_cls",
        [
            Fractions,
            Lamella,
            Lamellae,
            Layer,
            Layers,
        ]
    )
    def test_components_based_children_implementation(self, child_cls):
        obj = child_cls(components=Components())
        ser = obj.to_dict(skip_id=True)
        assert child_cls.from_dict(ser) == obj