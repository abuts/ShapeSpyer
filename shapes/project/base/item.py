"""Foundational item class of the project package.

Defines ``BaseItem``, which gives every item a name and a uid and turns it into a
plain dictionary and back, following the attribute map each subclass declares;
``SerializedObj`` is the form of that dictionary.
"""

import logging
import sys
import uuid
import warnings
from collections.abc import Callable
from enum import Enum
from pathlib import Path
from typing import Any, NotRequired, Self, TypedDict

logger = logging.getLogger("__main__")


class SerializedObj(TypedDict):
    """Serialized form of a single value: what it is, plus its payload.

    Attributes
    ----------
    dtype : str
        Class name of the serialized value.
    data : Any
        Payload: a scalar or None as-is, a list of ``SerializedObj`` for list, tuple
        and set, a dict of ``SerializedObj`` for dict, and a mapping of parameter names
        to ``SerializedObj`` for ``BaseItem``.
    module : NotRequired[str]
        Module defining ``dtype``. Read back as ``"builtins"`` when absent.
    id : NotRequired[str | None]
        uid of the serialized ``BaseItem``, used to relink shared references and to
        detect cycles on read. Absent for other values.
    """

    dtype: str
    data: Any
    module: NotRequired[str]
    id: NotRequired[str | None]


def validate_item_name(name: str) -> None:
    """Ensure an item name cannot traverse directories or inject path separators.

    Parameters
    ----------
    name : str
        Candidate item name.

    Raises
    ------
    ValueError
        If *name* contains path separators, null bytes, or traversal segments.
    """
    if "\x00" in name or "/" in name or "\\" in name:
        err_msg = f"Invalid item name {name!r}: path separators and null bytes are not allowed"
        raise ValueError(err_msg)
    if name in {".", ".."} or ".." in Path(name).parts:
        err_msg = f"Invalid item name {name!r}: traversal segments are not allowed"
        raise ValueError(err_msg)


class BaseItem:
    """Base class for the items of the project package.

    Gives an item a name, a uid and dictionary (de)serialization. The attributes
    listed by ``_attr_param_map`` are serialized, shown in the repr and passed to
    the initializer on the way back; subclasses override it to add their own.
    """

    def __init__(self, name: str | None = None, **kwargs: Any) -> None:
        """Initialize the item with its name and a fresh uid.

        Subclasses are expected to forward everything they do not consume through
        ``**kwargs``.

        Parameters
        ----------
        name : str | None, default=None
            Name of the item. None leaves it unnamed, the uid generated here standing in.
        **kwargs : Any
            Keyword arguments no class in the hierarchy consumed. Any left over are
            reported in one UserWarning, since they were assigned to nothing.
        Raises
        ------
        ValueError
            If *name* contains path separators, null bytes, or traversal segments.
        """
        super().__init__()
        if name is not None:
            validate_item_name(name)

        self._name = name
        self._uid = f"{str(uuid.uuid4())[-12:]}"
        self._observers: list[Callable] = []
        if kwargs:
            err_msg = (
                f"While initializing {self._name} some attributes were not assigned: {kwargs}"
            )
            warnings.warn(err_msg, stacklevel=2)

    def __str__(self) -> str:
        """Return a short, human-readable representation of the item.

        Returns
        -------
        str
            The class name and the item name, as ``ClassName(name)``.
        """
        return f"{self.__class__.__name__}({self.name})"

    def __repr__(self) -> str:
        """Return a representation of the item with its attributes.

        Returns
        -------
        str
            The class name followed by the ``_attr_param_map`` attributes, as
            ``ClassName(param=value, ...)``.
        """
        attrs = ", ".join(
            f"{param}={getattr(self, attr)}" for attr, param in self._attr_param_map.items()
        )
        return f"{type(self).__name__}({attrs})"

    @staticmethod
    def _import_class(
        class_name: str,
        module_name: str,
        *,
        caller_module: str | None = None,
    ) -> type:
        """Dynamically import an allowlisted class from a module.

        Parameters
        ----------
        class_name : str
            The name of the class to import.
        module_name : str
            The name of the module from which to import the class.
        caller_module : str | None, default=None
            Optional module name of the calling ``BaseItem`` subclass, permitted when
            deserializing test-local subclasses.

        Returns
        -------
        type
            The imported class.

        Raises
        ------
        ImportError
            If *module_name* is not allowlisted or cannot be imported.
        ValueError
            If the module defines no *class_name*.
        """
        in_tests = module_name.startswith("tests.")
        if not in_tests:
            target_mod = sys.modules.get(module_name)
            target_file = getattr(target_mod, "__file__", None)
            if target_file is not None:
                tests_root = (Path(__file__).resolve().parents[3] / "tests").resolve()
                in_tests = Path(target_file).resolve().is_relative_to(tests_root)

        allowed = (
            module_name in {"builtins", "pathlib"}
            or module_name.startswith(("pathlib.", "shapes."))
            or (
                in_tests
                and caller_module is not None
                and caller_module in {module_name, BaseItem.__module__}
            )
        )
        if not allowed:
            err_msg = f"Could not import module {module_name}: module is not allowlisted"
            raise ImportError(err_msg)

        try:
            module = __import__(module_name, globals(), locals(), [class_name], 0)
        except ImportError as e:
            err_msg = f"Could not import module {module_name}"
            raise ImportError(err_msg) from e

        if not hasattr(module, class_name):
            err_msg = f"Class {class_name} not found in module {module_name}."
            raise ValueError(err_msg)

        return getattr(module, class_name)

    def _serialize_attr_value(self, attr_value: Any, root: Path | None = None) -> SerializedObj:
        """Serialize a single attribute value.

        An item goes through its ``to_dict``, an Enum keeps its value, a Path its posix
        string as a plain ``pathlib.Path``, and a list, tuple, set or dict its members;
        str, int, float and None stay as they are. Any other type is rejected.

        Parameters
        ----------
        attr_value : Any
            The attribute value to serialize.
        root : Path | None, default=None
            Directory the serialized paths are written relative to. None writes them as
            they are.

        Returns
        -------
        SerializedObj
            The serialized value, carrying the type information needed to read it back.

        Raises
        ------
        TypeError
            If a dict key is not a str, int or float, or an Enum value is not a scalar.
        ValueError
            If *attr_value* is of an unsupported type, or a Path lies outside *root*.
        """
        attr_type = type(attr_value).__name__
        attr_module = type(attr_value).__module__

        if isinstance(attr_value, BaseItem):
            return attr_value.to_dict(root)

        elif isinstance(attr_value, Enum):
            enum_value = attr_value.value
            if enum_value is not None and not isinstance(enum_value, (str, int, float)):
                err_msg = (
                    f"Can't serialize {attr_type} with a non-scalar value: "
                    f"{type(enum_value).__name__}"
                )
                raise TypeError(err_msg)
            ser_data = enum_value

        elif isinstance(attr_value, Path):
            attr_type = "Path"
            attr_module = "pathlib"
            if root is None:
                ser_data = attr_value.as_posix()
            elif attr_value.is_relative_to(root):
                ser_data = attr_value.relative_to(root).as_posix()
            else:
                err_msg = (
                    f"Path {attr_value} lies outside the serialization root {root} "
                    "and can't be stored relative to it"
                )
                raise ValueError(err_msg)

        elif isinstance(attr_value, (list, tuple, set)):
            ser_data = [self._serialize_attr_value(item, root) for item in attr_value]

        elif isinstance(attr_value, dict):
            for key in attr_value.keys():
                if not isinstance(key, (str, int, float)):
                    err_msg = f"Can't serialize dict with atypical keys: {type(key).__name__}"
                    raise TypeError(err_msg)
            ser_data = {
                key: self._serialize_attr_value(val, root) for key, val in attr_value.items()
            }
        elif isinstance(attr_value, (str, int, float)) or attr_value is None:
            ser_data = attr_value
        else:
            err_msg = f"Unexpected type {type(attr_value).__name__} to serialize"
            raise ValueError(err_msg)

        attr_dict: SerializedObj = {"dtype": attr_type, "data": ser_data}
        attr_dict["module"] = attr_module

        return attr_dict

    def to_dict(self, root: Path | None = None) -> SerializedObj:
        """Serialize the object into a dictionary.

        Each attribute listed by ``_attr_param_map`` goes under its parameter name, next
        to the module, class and uid of the object; the uid lets ``from_dict`` rebuild a
        shared object once. A cycle between items recurses until the stack runs out.

        Parameters
        ----------
        root : Path | None, default=None
            Directory the serialized paths are written relative to. None writes them as
            they are.

        Returns
        -------
        SerializedObj
            The serialized object.

        Raises
        ------
        KeyError
            If an attribute listed by ``_attr_param_map`` is missing on the object, or
            several attributes are mapped to the same parameter name.
        ValueError
            If an attribute value cannot be serialized, or a Path attribute lies
            outside *root*.
        """
        root = root.resolve() if root is not None else None

        obj_data: dict[str, Any] = {}
        ser_data: SerializedObj = {
            "module": type(self).__module__,
            "dtype": type(self).__name__,
            "data": obj_data,
            "id": self._uid,
        }

        for attr_name, parameter in self._attr_param_map.items():
            if not hasattr(self, attr_name):
                err_msg = (
                    f"Object '{self}' does not have the attribute '{attr_name}' "
                    "which was listed for serialization"
                )
                raise KeyError(err_msg)

            if parameter in obj_data:
                err_msg = (
                    f"Object '{self}' maps several attributes to the parameter "
                    f"'{parameter}', which would overwrite an already serialized value"
                )
                raise KeyError(err_msg)

            attr_value = getattr(self, attr_name)
            try:
                attr_dict = self._serialize_attr_value(attr_value, root)
            except (TypeError, ValueError) as e:
                err_msg = f"Failed to serialize {attr_name} in {self}"
                raise ValueError(err_msg) from e

            obj_data[parameter] = attr_dict

        return ser_data

    @classmethod
    def _deserialize_attr_value(
        cls,
        attr_value: SerializedObj,
        root: Path | None = None,
        obj_map: dict[str, Any] | None = None,
    ) -> Any:
        """Deserialize a single attribute value.

        The inverse of ``_serialize_attr_value``, led by ``dtype`` and ``module``. Items
        go through ``from_dict`` with *obj_map*, so shared references come back as one
        object; any pathlib type comes back as a plain Path, loadable on any system.

        Parameters
        ----------
        attr_value : SerializedObj
            The serialized attribute value, with its type information and data.
        root : Path | None, default=None
            Directory the serialized relative paths are read against. None reads them
            as they are.
        obj_map : dict[str, Any] | None, default=None
            Maps the uid of an already deserialized ``BaseItem`` to that object. Passed
            down so shared references resolve to the same instance and cycles are caught.

        Returns
        -------
        Any
            The deserialized attribute value.

        Raises
        ------
        TypeError
            If the data does not match the type named by ``dtype``, or that type is not
            supported.
        ValueError
            If the data is not a valid value of the Enum named by ``dtype``, or a
            serialized ``Path`` is absolute or escapes *root*.
        """
        attr_dtype = str(attr_value["dtype"])
        if attr_dtype == "NoneType":
            return None
        attr_module = str(attr_value.get("module", "builtins"))
        if attr_module.split(".", maxsplit=1)[0] == "pathlib":
            attr_module, attr_dtype = "pathlib", "Path"
        attr_cls = cls._import_class(attr_dtype, attr_module, caller_module=cls.__module__)
        attr_data = attr_value["data"]

        if issubclass(attr_cls, BaseItem):
            deser_value = attr_cls.from_dict(attr_value, root, obj_map)

        elif issubclass(attr_cls, Enum):
            try:
                enum_val = attr_cls(attr_data)
            except ValueError as ve:
                err_msg = f"Expected serialized value for attr_dtype {attr_dtype} is not accepted"
                raise ValueError(err_msg) from ve
            deser_value = enum_val

        elif issubclass(attr_cls, Path):
            if not isinstance(attr_data, str):
                err_msg = f"Expected serialized str value for attr_dtype {attr_dtype}"
                raise TypeError(err_msg)
            deser_value = attr_cls(attr_data)
            if root is not None:
                if deser_value.is_absolute():
                    err_msg = (
                        f"Serialized path {attr_data!r} must be relative when root is set"
                    )
                    raise ValueError(err_msg)
                resolved_root = root.resolve()
                resolved_path = (resolved_root / deser_value).resolve()
                if not resolved_path.is_relative_to(resolved_root):
                    err_msg = f"Serialized path {attr_data!r} escapes root {root}"
                    raise ValueError(err_msg)
                deser_value = root / deser_value

        elif issubclass(attr_cls, (list, tuple, set)):
            if not isinstance(attr_data, list):
                err_msg = f"Expected serialized list value for attr_dtype {attr_dtype}"
                raise TypeError(err_msg)
            deser_value = attr_cls(
                cls._deserialize_attr_value(item, root, obj_map) for item in attr_data
            )

        elif issubclass(attr_cls, dict):
            if not isinstance(attr_data, dict):
                err_msg = f"Expected serialized dict value for attr_dtype {attr_dtype}"
                raise TypeError(err_msg)
            deser_value = {
                key: cls._deserialize_attr_value(val, root, obj_map)
                for key, val in attr_data.items()
            }

        elif issubclass(attr_cls, (int, float, str)):
            if not isinstance(attr_data, (int, float, str)):
                err_msg = f"Expected int or float or str value for attr_dtype {attr_dtype}"
                raise TypeError(err_msg)
            deser_value = attr_cls(attr_data)

        else:
            err_msg = f"Unexpected dtype {attr_cls} for attribute {attr_value}"
            raise TypeError(err_msg)

        return deser_value

    @classmethod
    def from_dict(
        cls,
        ser_data: SerializedObj,
        root: Path | None = None,
        obj_map: dict[str, Any] | None = None,
    ) -> Self:
        """Deserialize an object from its dictionary representation.

        Each ``data`` entry is deserialized and passed to ``__init__`` as a keyword
        argument. The uid under ``id`` goes into *obj_map* first, so a second reference
        to it yields the same object, and one met while it is being built is a cycle.

        Parameters
        ----------
        ser_data : SerializedObj
            The serialized object, as produced by ``to_dict``.
        root : Path | None, default=None
            Directory the serialized relative paths are read against. None reads them
            as they are.
        obj_map : dict[str, Any] | None, default=None
            Maps the uid of an already deserialized ``BaseItem`` to that object. None
            starts a new map.

        Returns
        -------
        Self
            The deserialized object.

        Raises
        ------
        ValueError
            If *ser_data* describes a class other than ``cls``, or contains a cycle.
        TypeError
            If the ``data`` entry of *ser_data* is not a dict.
        """
        if obj_map is None:
            obj_map = {}
        root = root.resolve() if root is not None else None

        serialize_id = ser_data.get("id")
        if serialize_id is not None:
            if serialize_id in obj_map:
                deser_obj = obj_map[serialize_id]
                if deser_obj is None:
                    err_msg = (
                        f"Found a cyclic dependency in ser_data. Object {deser_obj} "
                        f"multiple in {ser_data}"
                    )
                    raise ValueError(err_msg)
                return deser_obj
            obj_map[serialize_id] = None

        dtype = str(ser_data["dtype"])
        module = str(ser_data.get("module", "builtins"))

        deser_cls = cls._import_class(dtype, module, caller_module=cls.__module__)
        if deser_cls != cls:
            err_msg = (
                f"Provided data is supposed to serialize {dtype} class, but was passed"
                f" to {cls.__name__}. Pick the fitting class or use other data"
            )
            raise ValueError(err_msg)

        data: dict[str, SerializedObj] = ser_data["data"]
        if not isinstance(data, dict):
            err_msg = f"Unexpected data composition. Expected dict, got {type(data)}"
            raise TypeError(err_msg)

        kwargs = {}
        for attr_name, attr_value in data.items():
            kwargs[attr_name] = cls._deserialize_attr_value(attr_value, root, obj_map)

        deser_obj = cls(**kwargs)
        if serialize_id is not None:
            obj_map[serialize_id] = deser_obj

        return deser_obj

    @property
    def name(self) -> str:
        """Name of the item.

        Returns
        -------
        str
            The name of the item, or its uid if no name was set.
        """
        return self._name if self._name is not None else self._uid

    @name.setter
    def name(self, value: str) -> None:
        """Rename the item and notify subscribers.

        Parameters
        ----------
        value : str
            The new name of the item.
        """
        validate_item_name(value)
        if value == self.name:
            return
        self._name = value
        self._notify_changed()

    def subscribe(self, callback: Callable) -> None:
        """Register a callback to run whenever the item changes.

        A rename is a change for every item; subclasses such as ``BaseCollection`` add
        their own.

        Parameters
        ----------
        callback : Callable
            Called without arguments once the change is in place.
        """
        self._observers.append(callback)

    def unsubscribe(self, callback: Callable) -> None:
        """Stop running a callback registered with ``subscribe``.

        Callbacks are matched by equality, so a bound method can be passed again as
        ``obj.method``; a lambda or partial must be the same object that was subscribed.

        Parameters
        ----------
        callback : Callable
            A callback previously passed to ``subscribe``.
        """
        self._observers.remove(callback)

    def _notify_changed(self) -> None:
        """Run every subscribed callback, once a change is in place.

        A failing callback does not stop the ones after it, so every subscriber
        hears of the change; the first error is raised once all of them have run.
        """
        errors: list[Exception] = []
        for callback in self._observers:
            try:
                callback()
            except Exception as err:  # noqa: BLE001
                errors.append(err)
        if errors:
            raise errors[0]

    @property
    def full_name(self) -> str:
        """Name made unique with the uid, used for directory names.

        Returns
        -------
        str
            ``<name>-<uid>``, with ``Unnamed-<ClassName>`` for an item with no name.
        """
        name = self._name or f"Unnamed-{type(self).__name__}"
        return f"{name}-{self._uid}"

    @property
    def _attr_param_map(self) -> dict[str, str]:
        """Attribute names mapped to their initializer parameter names.

        The base mapping takes the public instance attributes and the properties with a
        setter, leaving other class attributes unread, and ``name`` from ``_name``, so an
        unnamed item stays unnamed. Subclasses usually update what ``super()`` returns.

        Returns
        -------
        dict[str, str]
            Each attribute to serialize mapped to the parameter name it goes by in the
            serialized output, the repr and the initializer call.
        """
        attrs = {}
        for attr_name in dir(self):
            if attr_name.startswith("_"):
                continue
            if hasattr(type(self), attr_name):
                class_attr = getattr(type(self), attr_name)
                if not isinstance(class_attr, property) or class_attr.fset is None:
                    continue
            try:
                attr_value = getattr(self, attr_name)
            except NotImplementedError:
                continue
            if callable(attr_value):
                continue
            attrs[attr_name] = attr_name
        # overwrite uid fallback
        attrs.pop("name", None)
        attrs["_name"] = "name"
        return attrs
