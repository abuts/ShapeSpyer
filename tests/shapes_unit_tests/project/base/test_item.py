from enum import Enum
from pathlib import Path

import pytest

from shapes.project.base import BaseItem
from shapes.project.base.item import SerializedObj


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
            name="shallow_item",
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
        return {"name": "name", "read_write_attribute": "custom_attr"}


@pytest.fixture
def custom_public_attrs_item():
    return CustomPublicAttrsItem()


class SequenceItem(BaseItem):
    def __init__(
            self,
            list_attribute=None,
            tuple_attribute=None,
            dict_attribute=None,
            name="sequence_item",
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


class ScalarEnum(Enum):
    ONE = 1


class PayloadItem(BaseItem):
    def __init__(self, payload=None, name="payload_item"):
        super().__init__(name=name)
        self.payload = payload

    @property
    def _attr_param_map(self):
        return {"payload": "payload"}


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

    @pytest.mark.parametrize(
        "dtype,module,expected_error,expected_message",
        [
            ("BaseItem", "no_such_module", ImportError, "Could not import module"),
            ("NoSuchClass", BaseItem.__module__, ValueError, "not found in module"),
        ]
    )
    def test_from_dict_raises_when_class_cannot_be_imported(
        self, dtype, module, expected_error, expected_message
    ):
        with pytest.raises(expected_error, match=expected_message):
            BaseItem.from_dict({"dtype": dtype, "module": module, "data": {}})

    def test_from_dict_raises_on_class_mismatch(self, shallow_item):
        with pytest.raises(ValueError, match="ShallowItem class, but was passed to BaseItem"):
            BaseItem.from_dict(shallow_item.to_dict())

    def test_from_dict_raises_on_non_dict_data(self):
        ser_data = {"dtype": "ShallowItem", "module": __name__, "data": "not a dict"}

        with pytest.raises(TypeError, match="Expected dict, got"):
            ShallowItem.from_dict(ser_data)

    def test_from_dict_none_value(self):
        item = PayloadItem(payload=None)

        actual = PayloadItem.from_dict(item.to_dict())

        assert actual.payload is None

    @pytest.mark.parametrize(
        "dtype,module",
        [
            ("Path", "pathlib"),
            ("PosixPath", "pathlib._local"),
            ("WindowsPath", "pathlib"),
        ]
    )
    def test_from_dict_reads_any_pathlib_type_as_path(self, dtype, module):
        item = PayloadItem.from_dict({
            "dtype": "PayloadItem",
            "module": __name__,
            "data": {"payload": {"dtype": dtype, "data": "some/path", "module": module}}
        })

        assert item.payload == Path("some/path")

    def test_from_dict_resolves_relative_path_against_root(self, tmp_path):
        item = PayloadItem.from_dict({
            "dtype": "PayloadItem",
            "module": __name__,
            "data": {
                "payload": {"dtype": "Path", "data": "structures/ring.gro", "module": "pathlib"}
            }
        }, tmp_path)

        assert item.payload == tmp_path / "structures" / "ring.gro"

    def test_root_relative_payload_reloads_under_a_new_root(self, tmp_path):
        original_root = tmp_path / "project"
        moved_root = tmp_path / "moved"
        item = PayloadItem(payload=original_root / "structures" / "ring.gro")

        ser_data = item.to_dict(original_root)

        assert PayloadItem.from_dict(ser_data, moved_root).payload == (
            moved_root / "structures" / "ring.gro"
        )

    def test_from_dict_reads_enum(self):
        item = PayloadItem.from_dict({
            "dtype": "PayloadItem",
            "module": __name__,
            "data": {"payload": {"dtype": "ScalarEnum", "data": 1, "module": __name__}}
        })

        assert item.payload is ScalarEnum.ONE

    def test_from_dict_raises_on_unknown_enum_value(self):
        ser_data = {
            "dtype": "PayloadItem",
            "module": __name__,
            "data": {"payload": {"dtype": "ScalarEnum", "data": 99, "module": __name__}}
        }

        with pytest.raises(ValueError, match="attr_dtype ScalarEnum"):
            PayloadItem.from_dict(ser_data)

    @pytest.mark.parametrize(
        "dtype,module,data,expected_message",
        [
            ("Path", "pathlib", 42, "Expected serialized str value"),
            ("dict", "builtins", 42, "Expected serialized dict value"),
            ("str", "builtins", [], "Expected int or float or str value"),
            ("object", "builtins", 1, "Unexpected dtype"),
        ]
    )
    def test_from_dict_raises_on_unreadable_payload(self, dtype, module, data, expected_message):
        ser_data = {
            "dtype": "PayloadItem",
            "module": __name__,
            "data": {"payload": {"dtype": dtype, "data": data, "module": module}}
        }

        with pytest.raises(TypeError, match=expected_message):
            PayloadItem.from_dict(ser_data)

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

    def test_to_dict_serializes_enum(self):
        item = PayloadItem(payload=ScalarEnum.ONE)

        actual = item.to_dict()["data"]["payload"]

        assert actual == {"dtype": "ScalarEnum", "data": 1, "module": __name__}

    def test_to_dict_serializes_path(self, tmp_path):
        item = PayloadItem(payload=tmp_path / "structures" / "ring.gro")

        actual = item.to_dict()["data"]["payload"]

        assert actual == {
            "dtype": "Path",
            "data": (tmp_path / "structures" / "ring.gro").as_posix(),
            "module": "pathlib",
        }
        assert Path(actual["data"]).is_absolute()

    def test_to_dict_serializes_path_relative_to_root(self, tmp_path):
        item = PayloadItem(payload=tmp_path / "structures" / "ring.gro")

        actual = item.to_dict(tmp_path)["data"]["payload"]

        assert actual == {"dtype": "Path", "data": "structures/ring.gro", "module": "pathlib"}

    def test_to_dict_raises_on_path_outside_root(self, tmp_path):
        item = PayloadItem(payload=tmp_path / "structures" / "ring.gro")

        with pytest.raises(ValueError, match="Failed to serialize payload") as excinfo:
            item.to_dict(tmp_path / "other")

        assert "lies outside the serialization root" in str(excinfo.value.__cause__)

    def test_to_dict_applies_root_to_nested_and_sequence_paths(self, tmp_path):
        item = NestedItem(
            nested_attribute=PayloadItem(payload=[tmp_path / "structures" / "ring.gro"])
        )

        actual = item.to_dict(tmp_path)["data"]["nested_attribute"]["data"]["payload"]

        assert actual["data"] == [
            {"dtype": "Path", "data": "structures/ring.gro", "module": "pathlib"}
        ]

    def test_to_dict_raises_on_attribute_missing_from_object(self):
        class MissingAttrItem(BaseItem):
            @property
            def _attr_param_map(self):
                return {"nope": "nope"}

        item = MissingAttrItem(name="missing_item")

        with pytest.raises(KeyError, match="does not have the attribute 'nope'"):
            item.to_dict()

    def test_to_dict_raises_when_attribute_access_fails(self):
        class UnavailableAttrItem(BaseItem):
            @property
            def unavailable_attribute(self):
                raise AttributeError("not available")

            @property
            def _attr_param_map(self):
                return {"unavailable_attribute": "unavailable_attribute"}

        item = UnavailableAttrItem(name="unavailable_item")

        with pytest.raises(KeyError, match="unavailable_attribute"):
            item.to_dict()

    def test_to_dict_leaves_read_only_properties_unread(self):
        class FailingReadOnlyItem(BaseItem):
            @property
            def failing_attribute(self):
                raise ValueError("not readable")

        item = FailingReadOnlyItem(name="failing_item")

        ser = item.to_dict()

        assert "failing_attribute" not in ser["data"]

    @pytest.mark.parametrize(
        "payload,expected_cause",
        [
            (complex(1, 2), ValueError),
            ({(1, 2): "value"}, TypeError),
            (Enum("NonScalarEnum", [("ORIGIN", (0, 0))]).ORIGIN, TypeError),
        ]
    )
    def test_to_dict_wraps_serialization_errors(self, payload, expected_cause):
        item = PayloadItem(payload=payload)

        with pytest.raises(ValueError, match="Failed to serialize payload") as excinfo:
            item.to_dict()

        assert isinstance(excinfo.value.__cause__, expected_cause)

    def test_to_dict_raises_on_duplicate_parameter_name(self):
        class CollidingParamsItem(BaseItem):
            def __init__(self, name="colliding_item"):
                super().__init__(name=name)
                self.first_attribute = "first"
                self.second_attribute = "second"

            @property
            def _attr_param_map(self):
                return {"first_attribute": "same", "second_attribute": "same"}

        item = CollidingParamsItem()

        with pytest.raises(KeyError, match="parameter 'same'"):
            item.to_dict()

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

    def test_name_falls_back_to_generated_identifier(self):
        """An item given no name still has one: the identifier generated for it."""
        item = BaseItem()

        assert isinstance(item.name, str)
        assert item.name

    def test_name_is_kept_when_given(self):
        item = BaseItem(name="named_item")

        assert item.name == "named_item"

    def test_name_setter_replaces_the_fallback(self):
        item = BaseItem()

        item.name = "renamed_item"

        assert item.name == "renamed_item"

    def test_str(self, shallow_item):
        assert str(shallow_item) == "ShallowItem(shallow_item)"

    def test_repr(self, shallow_item):
        expected = (
            "ShallowItem("
            "inner_attribute=inner, read_write_attribute=read_write, "
            "name=shallow_item)"
        )

        assert repr(shallow_item) == expected

    def test_repr_custom_attr_param_map(self, custom_public_attrs_item):
        expected = (
            "CustomPublicAttrsItem("
            "name=shallow_item, custom_attr=read_write)"
        )

        assert repr(custom_public_attrs_item) == expected

    def test_subscriber_is_notified_after_the_rename(self):
        item = BaseItem(name="old")
        notifications = []
        item.subscribe(lambda: notifications.append(item.name))

        item.name = "new"
        item.name = "new"

        assert notifications == ["new"]

    def test_failing_subscriber_does_not_stop_the_others(self):
        item = BaseItem(name="old")
        notifications = []

        def reject():
            raise ValueError

        item.subscribe(reject)
        item.subscribe(lambda: notifications.append(item.name))

        with pytest.raises(ValueError):
            item.name = "new"

        assert notifications == ["new"]
