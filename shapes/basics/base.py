"""Module contains base classes (parent classes) for other subpackages.

It is intended for `shapes.basics.options` and `shapes.project` subpackages. The intent 
behind isolating base classes into a separate module is to simplify understanding and 
working with the other subpackages since it contains all the entities that are not
relevant for developers who just work with just `options`.
"""

import logging
from abc import ABC, abstractmethod
from collections import defaultdict
from enum import Enum
from typing import Any, Hashable, Union

logger = logging.getLogger("__main__")


class Listener(ABC):
    """Interface to use to be registered as a `ValidatedAttrs` listener.

    Derive from this class and implement the `update` method. If passed to 
    `ValidatedAttrs.add_listener` call, the `update` method will be called upon 
    `ValidatedAttrs` attributes auto-updates or validation fails.
    """

    @abstractmethod
    def update(
        self,
        o: "ValidatedAttrs",
        name: str,
        error: Union[Exception, None] = None,
    ) -> None:
        """Called to send notifications from `ValidatedAttrs`

        Called if `ValidatedAttrs` has a new attribute in an invalid state or if the 
        actual value of an attribute is different from what was passed to it due to 
        auto-update during validation.

        Parameters
        ----------
        o : ValidatedAttrs
            Object, which called the update method.
        name : str
            `o` attribute, which was autoupdated or failed its validation.
        error : Exception, optional
            Outlines what failed during validation of a dependent attribute (usually a 
            `ValueError`). If error is `None`, then `name` did not fail validation, but 
            was autoupdated.
        """
        pass


class SerializableBase:
    """A base class that allows serialization and deserialization in derived classes.
    """
    _TO_SERIALIZE: list[str]
    _DEFAULTS: Any

    def __hash__(self):
        """Hashing mehtod override for general use."""
        hashing_info = {str(type(self)),}
        if hasattr(self, "_TO_SERIALIZE") and isinstance(self._TO_SERIALIZE, list):
            for attr_name in self._TO_SERIALIZE:
                if hasattr(self, attr_name): 
                    if isinstance(getattr(self, attr_name), type(self)):
                        hashing_info.add(str(type(getattr(self, attr_name))))
                    elif isinstance(getattr(self, attr_name), Hashable):
                        hashing_info.add(getattr(self, attr_name))
        return hash(frozenset(hashing_info))
    
    def __eq__(self, other: Any) -> bool:
        """Comparison method override for general use."""
        return isinstance(other, type(self)) and hash(self) == hash(other)

    def to_dict(self, recursion_check=None, include_defaults=False) -> dict[Any, Any]:
        """Serializes the object.

        Parameters
        ----------
        recursion_check : set, optional
            Used internally to serialize nested objects only once, by default None
        include_defaults : bool
            Used to check if default values should be serialized

        Returns
        -------
        dict
            Serialized data.

        Raises
        ------
        KeyError
            if an attribute listed in `_TO_SERIALIZE` is not an attribute of self.
        """
        if recursion_check is None:
            recursion_check = set()
            recursion_check.add(self)

        data = {}
        for attr_name in self._TO_SERIALIZE:
            default = None
            if hasattr(self, "_DEFAULTS") and hasattr(self._DEFAULTS, attr_name.upper()):
                default = getattr(self._DEFAULTS, attr_name.upper())

            if not hasattr(self, attr_name):
                raise KeyError(
                    f"Object '{self}' does not have the attribute '{attr_name}' "
                    "which was listed for serialization"
                )

            attr_value = getattr(self, attr_name)
            if (isinstance(attr_value, Enum) 
                and (default != attr_value or include_defaults)):
                data[attr_name] = attr_value.name
                continue
            if isinstance(attr_value, SerializableBase):
                if attr_value in recursion_check:
                    continue
                recursion_check.add(attr_value)
                attr_value = attr_value.to_dict(recursion_check, include_defaults)
                if attr_value == [] or attr_value == {}:
                    continue
            if default != attr_value or include_defaults:
                data[attr_name] = attr_value
        return data

    def _flatten(self, data: dict, flat_data: defaultdict) -> None:
        """Flattens the serialized data structure.

        Traverses serialized data for nested serializable objects and maps them to the 
        object. Expectation is that the objects themselves are already created and
        connected, and the user only needs to deserialize everything else.

        Parameters
        ----------
        data : dict
            Serialized (possibly nested) data.
        flat_data : defaultdict
            A map of object reference and relevent serialized data.
        """
        for key, value in data.items():
            if (
                hasattr(self, key)
                and isinstance(getattr(self, key), SerializableBase)
                and isinstance(value, dict)
            ):
                getattr(self, key)._flatten(value, flat_data)
            else:
                flat_data[self][key] = value

    def _set_value_from_dict(self, attr_name: str, attr_value: Any) -> None:
        """Checks attribute names before assigning during deserialization.

        Parameters
        ----------
        attr_name : str
            Attribute name.
        attr_value : Any
            Attribute value.

        Raises
        ------
        KeyError
            If self does not have an attribute with the specified name.
        KeyError
            If self does not have the attribute name in `_TO_SERIALIZE`.
        """
        if not hasattr(self, attr_name):
            raise KeyError(
                f"Object '{self}' does not have the attribute '{attr_name}' "
                "which was provided for deserialization"
            )
        if attr_name not in self._TO_SERIALIZE:
            raise KeyError(
                f"Object '{self}' does not list the attribute '{attr_name}' "
                "as serializable."
            )
        current_attr_value = getattr(self, attr_name)
        if isinstance(current_attr_value, Enum):
            attr_value = type(current_attr_value)[attr_value]

        setattr(self, attr_name, attr_value)

    def from_dict(self, data: dict) -> None:
        """Method do deserialize data to the object.

        Parameters
        ----------
        data : dict
            Serialized data.
        """
        flat_data = defaultdict(dict)
        self._flatten(data, flat_data)

        for obj, attrs in flat_data.items():
            for attr_name, attr_value in attrs.items():
                obj._set_value_from_dict(attr_name, attr_value)


class ValidatedAttrs(SerializableBase):
    """A parent for `*Options` classes to support validation functionality.

    Inherit from this class to create properties with interdependent validations (within 
    respective setters), which raise ValueError in case of a failed validation. The 
    notification method should be called from `*Options` classes property setters to 
    notify listeners in case of an autoupdate (if the value which was passed to the 
    setter is different from the value which was assigned).

    Attributes
    ----------
    _invalid_attributes : dict[str, ValueError]
        A map between the name of an attribute that raised an exception during
        validation and the exception itself.
    _validation_listeners : set[Listener]
        Listeners that get an `update` call for implicit changes
        or failed validations of attributes.
    _validator : Validator, optional
        A common validator that maps dependencies between attributes.
    """

    def __init__(self) -> None:
        """Constructor method to instantiate default values for class attrs."""
        self._invalid_attributes: dict[str, Exception] = dict()
        self._validation_listeners: set[Listener] = set()
        self._validator: Union[None, Validator] = None

    def __setattr__(self, name: str, value: Any) -> None:
        """Override setattr to trigger validation of dependent attributes.

        Makes sure to trigger validations of dependent attributes in case if the prime 
        attribute is changed (prime attribute is whatever the setattr was called for). 
        Cleans the changed attribute or property from `_invalid_attributes`.

        Parameters
        ----------
        name : str
            An attribute name.
        value : Any
            A new attribute value.
        """

        if hasattr(self, "_invalid_attributes"):
            self._invalid_attributes.pop(name, None)

        prev_value = getattr(self, name) if hasattr(self, name) else None

        object.__setattr__(self, name, value)

        new_value = getattr(self, name)
        if new_value != value:
            self._notify_updated_attributes(name)

        if (
            hasattr(self, "_validator")
            and hasattr(self, "_invalid_attributes")
            and self._validator is not None
            and (new_value != prev_value or value is None)
        ):
            self._validator.validate_dependencies(self, name)

    def add_validator(self, val: "Validator") -> None:
        """Add a reference to call to validate dependent attributes.

        Parameters
        ----------
        val : Validator
            A common validator that maps dependencies between attributes.
        """
        self._validator = val

    def register_invalid_attributes(self, name: str, error: Exception) -> None:
        """Register properties that have failed validation.

        An exception (usually a `ValueError`) is raised when a property checks it's 
        value against another (prime) property with an invalid value to set. If you set 
        it directly, the exception is raised to the user who tries to set it. But if it 
        happens during validations from `__setattr__`, the invalid property state is 
        registered in the `_invalid_attributes`.

        Parameters
        ----------
        name : str
            A property name.
        error : Exception
            An exception, raised from a property setter.
        """
        self._invalid_attributes[name] = error
        for listener in self._validation_listeners:
            listener.update(self, name, error)

    def _notify_updated_attributes(self, name: str) -> None:
        """Notify listeners of an autoupdate of a property.

        Call this method when the actual value being set is different from what was 
        passed to the property setter.

        Parameters
        ----------
        name : str
            A name of a property which was auto-updated.
        """
        for listener in self._validation_listeners:
            listener.update(self, name)

    def add_listener(self, listener: Listener) -> None:
        """Adds a class derived from `Listener` to the set of listeners

        The listeners which were passed to this method get an update in case of a failed 
        property validation or a property autoupdate.

        Parameters
        ----------
        listener : Listener
            An instance of a class that implemented the `Listener` interface.
        """
        self._validation_listeners.add(listener)

    @property
    def invalid_attributes(self) -> dict[str, Exception]:
        """A map of properties which are currently in an invalid state.

        Provides a map between a property name to their respective exception (usually 
        `ValueError`) raised from the property setter and caught in `Validator` 
        dependencies validations.

        Returns
        -------
        dict[str, ValueError]
            A copy of a map of property names and their respective exceptions.
        """
        return self._invalid_attributes.copy()

    def _validated_assign(
        self, obj: Any, attr_name: str, flat_data: dict[Any, dict[str, str]]
    ) -> None:
        """A method that assigns the value to the (potentially dependent) attribute.

        Parameters
        ----------
        obj : Any
            Holder of the attribute that has to be assigned.
        attr_name : str
            Name of the attribute that has to be assigned.
        flat_data : dict
            a map of object reference and serialized data from `flatten` method.
        """
        if self._validator is not None:
            primes = self._validator.get_primes(obj, attr_name)
            for prime_ref, prime_attr_name in primes:
                self._validated_assign(prime_ref, prime_attr_name, flat_data)
        obj._set_value_from_dict(attr_name, flat_data[obj][attr_name])

    def from_dict(self, data: dict) -> None:
        """Override the `from_dict` method of SerializableBase.

        Ensures that each prime object and prime attribute are assigned before any of
        their dependents.

        Parameters
        ----------
        data : dict
            Serialized data. Must match the list of attributes in `_TO_SERIALIZE`
        """
        flat_data = defaultdict(dict)
        self._flatten(data, flat_data)

        for obj, attrs in flat_data.items():
            for attr_name in attrs:
                self._validated_assign(obj, attr_name, flat_data)


class Validator:
    """Triggers validations of dependent properties across multiple objects.

    By holding references to multiple objects and holding a map of prime and dependent 
    properties, it is able to call setattrs of dependent properties after a change was 
    made to a prime attribute. Would not work if there are dependencies between 
    different objects of the same type.

    Attributes
    ----------
    _dependency_map : dict[str, set[str]]
        Maps the name of a prime attribute (stored as class_name.attr) and
        a set of properties names, which values depend on prime's value.
    _object_refs : dict[str, Any]
        Maps the name of a class which holds dependent properties and the
        reference to it.
    """

    def __init__(self) -> None:
        """Constructor method to instantiate default values for class attrs."""
        self._dependency_map: dict[str, set[str]] = defaultdict(set)
        self._object_refs: dict[str, Any] = {}

    def _check_cyclic(self, key: str, path: list[str], visited: set[str]) -> bool:
        """Recursive DFS to check if `_dependency_map` contains cycles.

        Parameters
        ----------
        key : str
            Name of a prime attribute
        path : list[str]
            Names of attributes that the algorithm walked through.
        visited : set[str]
            Indicates if the attribute name was walked through.

        Returns
        -------
        bool
            True if contains a cyclic dependency.
        """
        if key in visited:
            return False

        path.append(key)
        visited.add(key)

        vals = self._dependency_map[key]
        if len(vals) == 0:
            return False

        for val in vals:
            if val in path:
                return True
            if self._check_cyclic(val, path, visited):
                return True

        return False

    def set_dependency(
        self,
        prime_attr_name: str,
        dependent_attr_name: str,
        prime_object: ValidatedAttrs,
        dependent_object: Any = None,
    ) -> None:
        """Register a dependency between attributes of different objects.

        If any classes property's (dependent) value is checked agains a `ValidatedAttrs` 
        attribute (prime), register that dependency via this method to trigger 
        validation upon change of the prime attribute.

        Parameters
        ----------
        prime_attr_name : str
            Name of the attribute/property that has attributes, dependent
            on its value.
        dependent_attr_name : str
            Name of the attribute/property dependent on the `prime_attr_name`
            value.
        prime_object : ValidatedAttrs
            Reference to the object that contains `prime_attr_name` attribute.
        dependent_object : Any, optional
            Reference to the object that contains `dependent_attr_name` property. If 
            None, replaced with prime_object ref. By default None.

        Raises
        ------
        ValueError
            If a new prime:dependent pair creates a cyclic dependency.
        """
        if dependent_object is None:
            dependent_object = prime_object
        key = f"{type(prime_object).__name__}.{prime_attr_name}"
        val = f"{type(dependent_object).__name__}.{dependent_attr_name}"

        self._dependency_map[key].add(val)
        if self._check_cyclic(key, [], set()):
            raise ValueError(
                f"The dependency pair {key}:{val} creates a cycle in a "
                "dependency graph, which may freeze the application."
            )
        prime_object.add_validator(self)

        self._object_refs[type(dependent_object).__name__] = dependent_object
        self._object_refs[type(prime_object).__name__] = prime_object

    def validate_dependencies(
        self, prime_object: ValidatedAttrs, prime_attr_name: str
    ) -> None:
        """Triggers any dependencies registered for the prime attribute.

        Parameters
        ----------
        prime_object : ValidatedAttrs
            Reference to the object with the `prime_attr_name` attribute.
        prime_attr_name : str
            Name of the prime attribute.

        Raises
        ------
        Exception
            Propagates and exception from dependent attributes' setattr if it does not 
            belong to a `ValidatedAttrs` class.
        """
        key = f"{type(prime_object).__name__}.{prime_attr_name}"
        dependent = self._dependency_map[key]
        for dep_attr in dependent:
            obj_name, attr_name = dep_attr.split(".")
            if obj_name not in self._object_refs:
                logger.debug(f"Could not find {obj_name} among references")
                continue
            dependent_object = self._object_refs[obj_name]
            try:
                setattr(
                    dependent_object,
                    attr_name,
                    getattr(dependent_object, attr_name),
                )
            except Exception as e:
                if isinstance(dependent_object, ValidatedAttrs):
                    dependent_object.register_invalid_attributes(attr_name, e)
                else:
                    raise e

    def get_primes(self, obj: Any, attr_name: str) -> list[tuple[Any, str]]:
        """Method to find prime attributes for a provided dependent attribute.

        Parameters
        ----------
        obj : Any
            A reference to the object holding a dependent attribute.
        attr_name : str
            Dependent attribute name.

        Returns
        -------
        list[tuple[Any, str]]
            pairs, containing a reference to a prime object and the prime attribute.
        """

        value = f"{type(obj).__name__}.{attr_name}"
        prime_keys = set()
        for prime, children in self._dependency_map.items():
            for child in children:
                if child == value:
                    prime_keys.add(prime)
        primes = []
        for prime_key in prime_keys:
            prime_type_name, prime_attr_name = prime_key.split(".")
            prime_ref = self._object_refs[prime_type_name]
            primes.append((prime_ref, prime_attr_name))
        return primes
