from abc import ABC, abstractmethod
from collections import defaultdict
from typing import Any


class Listener(ABC):
    """Abstract class that. Inherited classes may be registered as a listener
    in the :class:`shapes.basics.options.ValidatedAttrs` to get updates about 
    invalid_attributes
    """
    @abstractmethod
    def update(self, name: str, error: Exception) -> None:
        """Method to be called, if attribute validation in 
        :class:`shapes.basics.options.ValidatedAttrs` fails. Only called if
        :class:`shapes.basics.options.ValidatedAttrs` has new attribute in an
        illegal state
        """
        pass


class ValidatedAttrs:
    """Inherit from this class to create properties with interdependent 
    validations (within respective setters), which raise ValueError in case
    of failed validation

    :param _dependency_map: maps dependencies between properties with parent
    property as a key and set of children properties as a value
    :type _dependency_map: dict[str, set[str]]
    :param _invalid_attributes: property within ValidatedAttrs
    which currently are in an illegal state. Maps the property name to a
    respective ValueError from validation code in a property setter
    :type _invalid_attributes: dict[str, ValueError]
    :param _validation_listeners: a set of classes to get updates in case of
    failed validation, derived from :class:`shapes.basics.options.Listener`
    :type _validation_listeners: set[:class:`shapes.basics.options.Listener`]
    
    """
    def __init__(self) -> None:
        """Constructor method
        """
        self._dependency_map: dict[str, set[str]] = defaultdict(set)
        self._invalid_attributes: dict[str, ValueError] = dict()
        self._validation_listeners: set[Listener] = set()

    def __setattr__(self, name: str, value: Any) -> None:
        """Override setattr method to clean the changed attribute or property from 
        ``_invalid_attributes`` and to call validations for dependent 
        properties listed in ``_dependency_map`` 

        :param name: attribute or property name
        :type name: str
        :param value: new attribute or property value
        :type value: Any
        """
        if hasattr(self, "_invalid_attributes"):
            self._invalid_attributes.pop(name, None)
        prev_value = getattr(self, name) if hasattr(self, name) else None
        object.__setattr__(self, name, value)
        if value != prev_value or value is None:
            if hasattr(self, "_dependency_map") and hasattr(
                self, "_invalid_attributes"
            ):
                self.__validate_dependent_attrs(name)

    def __validate_dependent_attrs(self, parent: str) -> None:
        """Revalidate current values of dependent properties and register 
        failed validations

        :param parent: property, on which other properties may be dependent
        :type parent: str
        """
        for dependent in self._dependency_map.get(parent, set()):
            try:
                setattr(self, dependent, getattr(self, dependent))
            except ValueError as ve:
                self._register_invalid_attributes(dependent, ve)

    def _register_dependency(self, parent: str, *dependents: str) -> None:
        """Register an internal (one-to-many) dependency between properties

        :param parent: a property, on which other properties may be dependent
        :type parent: str
        :param dependents: positional parameter for all the properties which 
        depend on the ``parent`` properties
        :type dependents: str
        """
        self._dependency_map[parent].update(dependents)
        self.__validate_dependent_attrs(parent)

    def _register_invalid_attributes(self, name: str, error: ValueError) -> None:
        """Register properties that have failed validation upon their parent
        modification

        :param name: property name
        :type name: str
        :param error: a ValueError exception, raised from a property setter
        :type error: ValueError
        """
        self._invalid_attributes[name] = error
        for listener in self._validation_listeners:
            listener.update(name, error)

    def add_listener(self, listener: Listener) -> None:
        """Adds a class derived from :class:`shapes.basics.options.Listener`
        to the set of listeners, which get an update in case of a failed
        property validation

        :param listener: a :class:`shapes.basics.options.Listener` class
        :type listener: :class:`shapes.basics.options.Listener`
        """
        self._validation_listeners.add(listener)

    @property
    def invalid_attributes(self) -> dict[str, ValueError]:
        """A map of properties which are currently in an invalid state and
        their respective ``ValueError`` exception from property setter

        :return: A map of property names and a corresponding exceptions
        :rtype: dict[str, ValueError]
        """
        return self._invalid_attributes.copy()
