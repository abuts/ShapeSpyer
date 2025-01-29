from abc import ABC, abstractmethod
from collections import defaultdict
from enum import Enum, auto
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

    :param _dependency_map: maps dependencies between properties with prime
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
        """Constructor method"""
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

    def __validate_dependent_attrs(self, prime: str) -> None:
        """Revalidate current values of dependent properties and register
        failed validations

        :param prime: property, on which other properties may be dependent
        :type prime: str
        """
        for dependent in self._dependency_map.get(prime, set()):
            try:
                setattr(self, dependent, getattr(self, dependent))
            except ValueError as ve:
                self._register_invalid_attributes(dependent, ve)

    def _register_dependency(self, prime: str, *dependents: str) -> None:
        """Register an internal (one-to-many) dependency between properties

        :param prime: a property, on which other properties may be dependent
        :type prime: str
        :param dependents: positional parameter for all the properties which
        depend on the ``prime`` properties
        :type dependents: str
        """
        self._dependency_map[prime].update(dependents)
        self.__validate_dependent_attrs(prime)

    def _register_invalid_attributes(self, name: str, error: ValueError) -> None:
        """Register properties that have failed validation upon their prime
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


class ShapeName(Enum):
    """For internal use in :class:`shapes.basics.options.Shape` class."""

    ring = auto()
    rod = auto()
    ball = auto()
    balp = auto()
    ves = auto()
    vesp = auto()
    lat = auto()
    lat2 = auto()
    lat3 = auto()
    smiles = auto()
    waves = auto()
    bilayer = auto()
    dens = auto()
    mix = auto()


class Shape:
    """This class is dedicated for shape logic checks. The shapes are listed in
    a :class:`shapes.basics.options.ShapeName` class.
    """

    # TODO expand with `band` ShapeName
    def __init__(self, name: str | ShapeName | None = None) -> None:
        """_summary_

        :param name: _description_, defaults to None
        :type name: str | ShapeName | None, optional
        """
        self.name = name if name is not None else ShapeName.ring

    @property
    def name(self) -> ShapeName:
        """Getter for a shape name

        :return: One of the allowed shapes
        :rtype: ShapeName
        """
        return self.__name

    @name.setter
    def name(self, value: ShapeName | str) -> None:
        """Setter for a shape name

        :param value: value to set the shape name
        :type value: ShapeName | str
        :raises ValueError: if provided string cannot be mapped to a valid
        :class:`shapes.basics.options.ShapeName`
        """
        if isinstance(value, str):
            try:
                value = ShapeName[value]
            except KeyError:
                raise ValueError(f"Input value {value} is not a valid Shape")
        self.__name = value

    def __repr__(self) -> str:
        return f"<{self.__class__.__name__}:{self.name}>"

    @property
    def is_ball(self) -> bool:
        return self.name is ShapeName.ball or self.name is ShapeName.balp

    @property
    def is_vesicle(self) -> bool:
        return self.name is ShapeName.ves or self.name is ShapeName.vesp

    @property
    def can_have_fracs(self) -> bool:
        return self.name not in (
            ShapeName.smiles,
            ShapeName.mix,
            ShapeName.lat,
            ShapeName.lat2,
            ShapeName.lat3,
            ShapeName.bilayer,
        )

    @property
    def is_spherical(self) -> bool:
        return self.is_ball or self.is_vesicle

    @property
    def is_partially_spherical(self) -> bool:
        return (
            self.is_spherical
            or self.name is ShapeName.ring
            or self.name is ShapeName.rod
        )

    @property
    def is_smiles(self) -> bool:
        return self.name is ShapeName.smiles

    @property
    def is_bilayer(self) -> bool:
        return self.name is ShapeName.bilayer

    @property
    def is_pinned(self) -> bool:
        return self.name in (
            ShapeName.balp,
            ShapeName.vesp,
            ShapeName.lat2,
            ShapeName.waves,
            ShapeName.smiles,
        )

    @property
    def is_lattice(self) -> bool:
        return (
            self.name is ShapeName.lat
            or self.name is ShapeName.lat2
            or self.name is ShapeName.lat3
        )

    @property
    def is_dens(self) -> bool:
        return self.name is ShapeName.dens

    @property
    def is_backboned(self) -> bool:
        return not (self.name is ShapeName.mix or self.is_lattice)

    @property
    def is_waves(self) -> bool:
        return self.name is ShapeName.waves

    @property
    def is_rod(self) -> bool:
        return self.name is ShapeName.rod

    @property
    def is_ring_or_mix_or_smiles(self) -> bool:
        return (
            self.name is ShapeName.ring
            or self.name is ShapeName.mix
            or self.name is ShapeName.smiles
        )

    @property
    def ishape(self) -> int:
        """deprecated"""
        ishape_map = {
            ShapeName.rod: 2,
            ShapeName.ball: 3,
            ShapeName.balp: -3,
            ShapeName.ring: 1,
            ShapeName.mix: 4,
            ShapeName.ves: 5,
            ShapeName.vesp: -5,
            ShapeName.lat: 6,
            ShapeName.lat2: -6,
            ShapeName.lat3: 7,
            ShapeName.waves: -2,
            ShapeName.smiles: -1,
            ShapeName.bilayer: 8,
        }

        return ishape_map[self.name]
