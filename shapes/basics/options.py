from abc import ABC, abstractmethod
from collections import defaultdict
from typing import Any, Dict, List, Tuple, Union

import numpy as np

from shapes.basics.defaults import Defaults, Fill, ShapeName
from shapes.basics.globals import TINY
from shapes.basics.input import InputParser


class Listener(ABC):
    """Abstract class that. Inherited classes may be registered as a listener
    in the :class:`shapes.basics.options.ValidatedAttrs` to get updates about
    invalid_attributes
    """

    @abstractmethod
    def update(self, name: str, error: Union[Exception, None] = None) -> None:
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
        failed validations. Using it outside __setattr__ may cause infinite
        recursion.

        :param prime: a property or a method, on which other properties
        may be dependent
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

    def _register_invalid_attributes(
        self, name: str, error: ValueError
    ) -> None:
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

    def _notify_updated_attributes(self, name: str) -> None:
        for listener in self._validation_listeners:
            listener.update(name)

    def add_listener(self, listener: Listener) -> None:
        """Adds a class derived from :class:`shapes.basics.options.Listener`
        to the set of listeners, which get an update in case of a failed
        property validation

        :param listener: a :class:`shapes.basics.options.Listener` class
        :type listener: :class:`shapes.basics.options.Listener`
        """
        self._validation_listeners.add(listener)

    @property
    def invalid_attributes(self) -> Dict[str, ValueError]:
        """A map of properties which are currently in an invalid state and
        their respective ``ValueError`` exception from property setter

        :return: A map of property names and a corresponding exceptions
        :rtype: dict[str, ValueError]
        """
        return self._invalid_attributes.copy()


class Shape:
    """This class is dedicated for shape logic checks. The shapes are listed in
    a :class:`shapes.basics.options.ShapeName` class.
    """

    def __init__(self, name: Union[str, ShapeName, None] = None) -> None:
        """_summary_

        :param name: _description_, defaults to None
        :type name: str | ShapeName | None, optional
        """
        self.name = name if name is not None else ShapeName.RING

    @property
    def name(self) -> ShapeName:
        """Getter for a shape name

        :return: One of the allowed shapes
        :rtype: ShapeName
        """
        return self.__name

    @name.setter
    def name(self, value: Union[ShapeName, str]) -> None:
        """Setter for a shape name

        :param value: value to set the shape name
        :type value: ShapeName | str
        :raises ValueError: if provided string cannot be mapped to a valid
        ShapeName
        """
        if isinstance(value, str):
            try:
                value = ShapeName[value.upper()]
            except KeyError:
                raise ValueError(f"Input value {value} is not a valid Shape")
        self.__name = value

    def __repr__(self) -> str:
        return f"<{self.__class__.__name__}:{self.name}>"

    @property
    def is_ball(self) -> bool:
        return self.name is ShapeName.BALL or self.name is ShapeName.BALP

    @property
    def is_vesicle(self) -> bool:
        return self.name is ShapeName.VES or self.name is ShapeName.VESP

    @property
    def can_have_fracs(self) -> bool:
        return self.name not in (
            ShapeName.SMILES,
            ShapeName.MIX,
            ShapeName.LAT,
            ShapeName.LAT2,
            ShapeName.LAT3,
            ShapeName.BILAYER,
        )

    @property
    def is_spherical(self) -> bool:
        return self.is_ball or self.is_vesicle

    @property
    def is_partially_spherical(self) -> bool:
        return (
            self.is_spherical
            or self.name is ShapeName.RING
            or self.name is ShapeName.ROD
        )

    @property
    def is_smiles(self) -> bool:
        return self.name is ShapeName.SMILES

    @property
    def is_bilayer(self) -> bool:
        return self.name is ShapeName.BILAYER

    @property
    def is_pinned(self) -> bool:
        return self.name in (
            ShapeName.BALP,
            ShapeName.VESP,
            ShapeName.LAT2,
            ShapeName.WAVES,
            ShapeName.SMILES,
        )

    @property
    def is_lattice(self) -> bool:
        return (
            self.name is ShapeName.LAT
            or self.name is ShapeName.LAT2
            or self.name is ShapeName.LAT3
        )

    @property
    def is_dens(self) -> bool:
        return self.name is ShapeName.DENS

    @property
    def is_backboned(self) -> bool:
        return not (self.name is ShapeName.MIX or self.is_lattice)

    @property
    def is_waves(self) -> bool:
        return self.name is ShapeName.WAVES

    @property
    def is_rod(self) -> bool:
        return self.name is ShapeName.ROD

    @property
    def is_ring_or_mix_or_smiles(self) -> bool:
        return (
            self.name is ShapeName.RING
            or self.name is ShapeName.MIX
            or self.name is ShapeName.SMILES
        )

    @property
    def ishape(self) -> int:
        """deprecated"""
        ishape_map = {
            ShapeName.ROD: 2,
            ShapeName.BALL: 3,
            ShapeName.BALP: -3,
            ShapeName.RING: 1,
            ShapeName.MIX: 4,
            ShapeName.VES: 5,
            ShapeName.VESP: -5,
            ShapeName.LAT: 6,
            ShapeName.LAT2: -6,
            ShapeName.LAT3: 7,
            ShapeName.WAVES: -2,
            ShapeName.SMILES: -1,
            ShapeName.BILAYER: 8,
        }

        return ishape_map[self.name]


class ShapeOptions(ValidatedAttrs):
    MINIMUM_NMOLS = 10
    MINIMUM_LRING = 3

    def __init__(self) -> None:
        super().__init__()
        self.__shape = Shape()
        self.__dmin = Defaults.Other.MIN_DIST
        self.__cavr = Defaults.Shape.CAVR
        self.__fill = Defaults.Shape.FILL
        self.__random = Defaults.Flags.RANDOM
        self.__layers: Tuple[Union[int, float], ...] = Defaults.Shape.LAYERS

        self.alpha: float = Defaults.Angle.ALPHA
        self.theta: float = Defaults.Angle.THETA
        self.rev: bool = Defaults.Flags.REV
        self.fxz: bool = Defaults.Flags.FXZ

        self._register_dependency(
            "shape", "dmin", "cavr", "random", "layers", "fill"
        )
        self._register_dependency("fill", "cavr")
        self._register_dependency("dmin", "cavr")

    def set_from_input(self, input_parser: InputParser):
        self.alpha = input_parser.getAlpha()
        self.theta = input_parser.getTheta()
        self.dmin = input_parser.getMinDist()
        self.cavr = input_parser.getShapeRadius()
        self.fill = input_parser.getShapeFill()
        self.fxz = input_parser.getFlagFxz()
        self.rev = input_parser.getFlagRev()
        self.random = input_parser.getFlagRandom()
        self.layers = input_parser.getShapeLayers()
        try:
            self.lring = input_parser.getShapeLring()
        except ValueError as ve:
            print(
                "Couldn't set Lring value from input parser due to "
                "selected input values. ",
                ve,
            )
        try:
            self.nmols = input_parser.getShapeNmols()
        except ValueError as ve:
            print(
                "Couldn't set Nmols value from input parser due to "
                "selected input values. ",
                ve,
            )

    @property
    def shape(self) -> Shape:
        return self.__shape

    @shape.setter
    def shape(self, value: Shape) -> None:
        if self.layers[0] == 2 and value.is_ball:
            value.name = ShapeName.VES
            print(
                f"Requested number of layers {self.layers[0]} > 1 "
                "for 'ball' shape -> reset to 'ves' (vesicle) shape!.."
            )
            self._notify_updated_attributes("shape")
        self.__shape = value

    @property
    def dmin(self) -> float:
        return self.__dmin

    @dmin.setter
    def dmin(self, value: float) -> None:
        if self.shape.is_waves:
            self.__dmin = 0.7
            self._notify_updated_attributes("dmin")
        else:
            self.__dmin = value

    @property
    def cavr(self) -> float:
        return self.__cavr

    @cavr.setter
    def cavr(self, value: float) -> None:
        update = False
        if self.fill is Fill.FIBO and value < self.dmin:
            value = self.dmin
            print(
                f"Input cavity radius {self.cavr} < dmin {self.dmin} nm for FIBO Fill - reset to dmin!\n"
            )
            update = True
        elif (
            self.fill is Fill.RINGS or self.fill is Fill.RINGS0
        ) and value < 0.5 * self.dmin:
            value = 0.5 * self.dmin
            print(
                f"Input cavity radius {self.cavr} < 0.5 dmin {self.dmin} nm for RINGS / RINGS0 Fill - reset to 0.5dmin!\n"
            )
            update = True

        if self.__cavr != value:
            self.__cavr = value
        if update:
            self._notify_updated_attributes("cavr")
            if self.fill is Fill.RINGS or self.fill is Fill.RINGS0:
                self._notify_updated_attributes("lring")
            if self.fill is Fill.FIBO:
                self._notify_updated_attributes("nmols")

    @property
    def fill(self) -> Fill:
        return self.__fill

    @fill.setter
    def fill(self, value: Union[str, Fill]) -> None:
        if isinstance(value, str):
            value = Fill[value.upper()]
        if (self.shape.is_vesicle or self.shape.is_ball) and value not in (
            Fill.RINGS,
            Fill.RINGS0,
            Fill.FIBO,
        ):
            message = f"Unsupported option '--fill={value}' "
            print(message)
            raise ValueError(message)
        if value != self.__fill:
            self.__fill = value
            self._notify_updated_attributes("lring")
            self._notify_updated_attributes("nmols")

    @property
    def nmols(self) -> int:
        if self.fill is not Fill.FIBO:
            return 0
        return int(TINY + 3.04 * np.pi * self.cavr**2 / self.dmin**2)

    @nmols.setter
    def nmols(self, value: int) -> None:
        if value < self.MINIMUM_NMOLS:
            raise ValueError(
                f"Nmols cannot be less than {self.MINIMUM_NMOLS} due to Dmin / Cavr constraints!"
            )

        if self.fill is not Fill.FIBO:
            raise ValueError(
                "Nmols cannot be set for Fill values other than FIBO"
            )

        if not self.shape.is_partially_spherical:
            raise ValueError(
                "Nmols can only be set for a spherical or a partially spherical shape"
            )

        new_cavr = np.sqrt(self.dmin**2 * value / (3.04 * np.pi))
        if self.cavr != new_cavr:
            self.cavr = new_cavr
            self._notify_updated_attributes("cavr")

    @property
    def lring(self) -> int:
        if self.fill is not Fill.RINGS and self.fill is not Fill.RINGS0:
            return 0
        return int(TINY + self.cavr * 2 * np.pi / self.dmin)

    @lring.setter
    def lring(self, value: int) -> None:
        if value < self.MINIMUM_LRING:
            raise ValueError(
                f"Lring cannot be less than {self.MINIMUM_LRING} due to Dmin / Cavr constraints!"
            )

        if self.fill is not Fill.RINGS and self.fill is not Fill.RINGS0:
            raise ValueError(
                "Lring cannot be set for Fill values other than Rings or Rings0"
            )

        if not self.shape.is_partially_spherical:
            raise ValueError(
                "Lring can only be set for a spherical or a partially spherical shape"
            )

        new_cavr = self.dmin * value / (2 * np.pi)
        if self.cavr != new_cavr:
            self.cavr = new_cavr
            self._notify_updated_attributes("cavr")

    @property
    def pin(self) -> bool:
        return self.shape.is_partially_spherical and self.shape.is_pinned

    @property
    def random(self) -> bool:
        return self.__random

    @random.setter
    def random(self, value: bool) -> None:
        if not self.shape.can_have_fracs:
            self.__random = False
            self._notify_updated_attributes("random")
        else:
            self.__random = value

    @property
    def layers(self) -> Tuple[Union[int, float], ...]:
        return self.__layers

    @layers.setter
    def layers(self, value: Union[int, List, Tuple]) -> None:
        new_vals: List[Union[int, float]] = list(Defaults.Shape.LAYERS)
        if isinstance(value, int):
            if value < 0:
                raise ValueError("Layers property cannot have negative input")
            new_vals[0] = value
        elif isinstance(value, list) or isinstance(value, tuple):
            for idx, val in enumerate(value):
                if val < 0:
                    raise ValueError(
                        "Layers property cannot have negative input"
                    )
                new_vals[idx] = val
                if idx == 2:
                    break

        if new_vals[0] > 1 and not (
            self.shape.is_vesicle and not self.shape.is_pinned
        ):
            new_vals[0] = 1
            self._notify_updated_attributes("layers")
        elif (
            new_vals[0] <= 1
            and self.shape.is_vesicle
            and not self.shape.is_pinned
        ):
            new_vals[0] = 2
            self._notify_updated_attributes("layers")

        self.__layers = tuple(new_vals)
