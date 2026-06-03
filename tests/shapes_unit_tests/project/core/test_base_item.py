import pytest

from shapes.project.core import BaseItem
from shapes.project.core.base_item import SerializedObj


def _without_ids(value):
    """Recursively drop the volatile in-memory ``id`` so to_dict output can be
    compared against fixed expected dicts."""
    if isinstance(value, dict):
        return {key: _without_ids(val) for key, val in value.items() if key != "id"}
    if isinstance(value, list):
        return [_without_ids(item) for item in value]
    return value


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
    def test_to_dict_shallow(self, shallow_item, shallow_dict):
        actual = _without_ids(shallow_item.to_dict())

        expected = shallow_dict

        assert actual == expected

    def test_to_dict_sequence(self, sequence_item):
        actual = _without_ids(sequence_item.to_dict())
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
        actual = _without_ids(nested_item.to_dict())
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
        actual = _without_ids(nested_sequence_item.to_dict())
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
            "id": "1234",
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

        assert actual.name == shallow_item.name
        assert actual.inner_attribute == shallow_item.inner_attribute
        assert actual.read_write_attribute == shallow_item.read_write_attribute

    def test_from_dict_sequence(self, sequence_item):
        actual = SequenceItem.from_dict({
            "module": __name__,
            "dtype": "SequenceItem",
            "id": "1234",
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

        assert actual.name == sequence_item.name
        assert actual.list_attribute == sequence_item.list_attribute
        assert actual.tuple_attribute == sequence_item.tuple_attribute
        assert actual.dict_attribute == sequence_item.dict_attribute

    def test_from_dict_nested(self, nested_item):
        actual = NestedItem.from_dict({
            "dtype": "NestedItem",
            "module": __name__,
            "id": "1234",
            "data": {
                "nested_attribute": {
                    "dtype": "ShallowItem",
                    "module": __name__,
                    "id": "12345",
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

        actual_nested = actual.nested_attribute
        expected_nested = nested_item.nested_attribute
        assert actual.name == nested_item.name
        assert actual_nested.name == expected_nested.name
        assert actual_nested.inner_attribute == expected_nested.inner_attribute
        assert actual_nested.read_write_attribute == expected_nested.read_write_attribute

    def test_from_dict_nested_sequence(self, nested_sequence_item):
        actual = NestedSequenceItem.from_dict({
            "dtype": "NestedSequenceItem",
            "module": __name__,
            "id": "123",
            "data": {
                "nested_list_attribute": {
                    "dtype": "list", "data": [
                        {
                            "dtype": "ShallowItem",
                            "module": __name__,
                            "id": "1234",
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

        actual_nested = actual.nested_list_attribute[0]
        expected_nested = nested_sequence_item.nested_list_attribute[0]
        assert actual.name == nested_sequence_item.name
        assert len(actual.nested_list_attribute) == len(nested_sequence_item.nested_list_attribute)
        assert actual_nested.name == expected_nested.name
        assert actual_nested.inner_attribute == expected_nested.inner_attribute
        assert actual_nested.read_write_attribute == expected_nested.read_write_attribute

    def test_from_dict_cyclic(self):
        cyclic_dict: SerializedObj = {
            "dtype": "ShallowItem",
            "module": __name__,
            "id": "123",
            "data": {
                "inner_attribute": {
                    "dtype": "ShallowItem",
                    "module": __name__,
                    "id": "123",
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
            "id": "123",
            "data": {
                "inner_attribute": {
                    "dtype": "ShallowItem",
                    "module": __name__,
                    "id": "1234",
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
                    "id": "1234",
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
        actual = _without_ids(custom_public_attrs_item.to_dict())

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

    def test_init_warns_on_unexpected_kwargs(self):
        with pytest.warns(UserWarning, match="some attributes were not assigned"):
            BaseItem(name="warned_item", unexpected="value")

    def test_init_warning_reports_name_and_kwargs(self):
        with pytest.warns(UserWarning) as record:
            BaseItem(name="warned_item", unexpected="value", extra=42)

        assert len(record) == 1
        message = str(record[0].message)
        assert "warned_item" in message
        assert "unexpected" in message
        assert "value" in message
        assert "extra" in message

    def test_init_warns_but_still_initializes(self):
        with pytest.warns(UserWarning):
            item = BaseItem(name="warned_item", unexpected="value")

        assert item.name == "warned_item"

    def test_init_does_not_warn_without_kwargs(self, recwarn):
        BaseItem(name="clean_item")

        assert len(recwarn) == 0

    def test_str(self, shallow_item):
        assert str(shallow_item) == "ShallowItem(shallow_item)"

    def test_repr(self, shallow_item):
        expected = (
            f"{__name__}.ShallowItem("
            "inner_attribute=inner, name=shallow_item, read_write_attribute=read_write)"
        )

        assert repr(shallow_item) == expected

    def test_repr_custom_attr_param_map(self, custom_public_attrs_item):
        expected = (
            f"{__name__}.CustomPublicAttrsItem("
            "name=shallow_item, custom_attr=read_write)"
        )

        assert repr(custom_public_attrs_item) == expected
