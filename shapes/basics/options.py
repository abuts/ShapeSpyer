from abc import ABC, abstractmethod
from collections import defaultdict

from typing import Any, Union, Dict

from shapes.basics.defaults import ShapeName, Defaults, Fill
from shapes.basics.input import InputParser
from shapes.basics.globals import TINY, TwoPi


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

    # TODO expand with `band` ShapeName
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
    def __init__(self) -> None:
        super().__init__()
        self.shape = Shape()
        self.dmin = Defaults.Other.MIN_DIST
        self.cavr = Defaults.Shape.CAVR
        self.fill = Defaults.Shape.FILL
        self.nmols = Defaults.Shape.NMOLS
        self.lring = Defaults.Shape.LRING

        self._register_dependency("shape", "dmin", "lring")
        self._register_dependency("fill", "lring")
        self._register_dependency("dmin", "cavr", "lring")
        self._register_dependency("cavr", "lring")


    def set_from_input(self, input_parser: InputParser):
        self.alpha = input_parser.getAlpha()
        self.theta = input_parser.getTheta()
        self.dmin = input_parser.getMinDist()
        self.cavr = input_parser.getShapeRadius()
        self.fill = input_parser.getShapeFill()
        self.nmols = input_parser.getShapeNmols()
        self.lring = input_parser.getShapeLring()

    @property
    def shape(self) -> Shape:
        return self.__shape
    
    @shape.setter
    def shape(self, value: Shape) -> None:
        self.__shape = value
        self._check_empty_structure()

    @property
    def alpha(self) -> float:
        return self.__alpha

    @alpha.setter
    def alpha(self, value: float):
        self.__alpha = value

        if -TINY < value < TINY:
            self.__alpha = Defaults.Angle.ALPHA
            self._notify_updated_attributes("alpha")

    @property
    def theta(self) -> float:
        return self.__theta

    @theta.setter
    def theta(self, value: float):
        self.__theta = value

        if -TINY < value < TINY:
            self.__theta = Defaults.Angle.THETA
            self._notify_updated_attributes("theta")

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
        if value < self.dmin:
            self.__cavr = self.dmin
            print(f"Input cavity radius {self.cavr} < dmin {self.dmin} nm - reset to dmin!\n")
            self._notify_updated_attributes("cavr")
        else:
            self.__cavr = value     
        self._check_empty_structure() 

    @property
    def fill(self) -> Fill:
        return self.__fill
    
    @fill.setter
    def fill(self, value: Union[str, Fill]) -> None:
        if isinstance(value, str):
            value = Fill[value]
        self.__fill = value
        self._check_empty_structure()

    @property
    def nmols(self) -> int:
        return self.__nmols
    
    @nmols.setter
    def nmols(self, value: int) -> None:
        self.__nmols = value
        self._check_empty_structure()

    @property
    def lring(self) -> int:
        return self.__lring
    
    @lring.setter
    def lring(self, value: int) -> None:
        # TODO why check value > 0? Are negative values ok?
        if self.shape.is_spherical and self.fill is Fill.FIBO and value > 0:
            self.__lring = 0
            self._notify_updated_attributes("lring")
        
        else:
            self.__lring = value
        # TODO why check value > 1? If it's 1 it should'be reset to 
        # (in case of tests) 7? it's tested for ==lring anyway later
        if (
            self.shape.is_partially_spherical 
            and (self.fill is Fill.RINGS or self.fill is Fill.RINGS0) 
            and  value > 1
        ):
            lring = int(TINY + self.cavr * TwoPi / self.dmin) 
            if value != lring:
                print(
                    "WARNING! resetting molecule number for the largest ring "
                    f"(equator) {value} -> {lring} - due to Dmin / Rmin "
                    "constraints!"
                )
                self.__lring = lring
            
                self._notify_updated_attributes("lring")
        elif (
            self.shape.is_partially_spherical 
            and (self.fill is Fill.RINGS or self.fill is Fill.RINGS0) 
        ):
            self.__lring = max(abs(value), 1)
            self._notify_updated_attributes("lring")
        # TODO check if unnecessary, considering the action is the same
        elif not self.shape.is_partially_spherical :
            self.__lring = max(abs(value), 1)
            self._notify_updated_attributes("lring")

        self._check_empty_structure()

    def _check_empty_structure(self) -> None:
        message = None
        if (self.shape.is_spherical 
            and self.fill is Fill.FIBO 
            and self.nmols < 1 
            and self.cavr < (self.dmin + TINY)
        ):
            message = (
                f"Requested number of molecules "
                    f"'--nmols={self.nmols}' < 1 "
                    f"for '--shape={self.shape}' with '--fill={self.fill}' "
                    f"and '--cavr={self.cavr}' (empty structure)"
                    f"- FULL STOP!!!\n"
            )
            print(message)
            raise ValueError(message)
        if (self.shape.is_spherical
              and (self.fill is Fill.RINGS or self.fill is Fill.RINGS0)
              and self.lring < 1
              and self.cavr < (self.dmin + TINY)
        ):
            message = (
                f"Requested number of molecules on equatorial ring "
                 f"'--lring={self.lring}' < 1 "
                 f"for '--shape={self.shape}' with '--fill={self.fill}' "
                 f"and '--cavr={self.cavr}' (empty structure)"
                 f"- FULL STOP!!!\n"
            )
            print(message)
            raise ValueError(message)
        if (self.shape.is_spherical
              and self.nmols + self.lring < 1
              and self.cavr < self.dmin + TINY
        ):
            message = (
                f"Requested number of molecules "
                 f"'--nmols={self.nmols}' and '--lring={self.lring}' < 1 "
                 f"for '--shape={self.shape}' "
                 f"and '--cavr={self.cavr}' (empty structure)"
                 f"- FULL STOP!!!\n"
            )
            print(message)
            raise ValueError(message)
        
# def generate_shape(options: ShapeOptions, mols_in, mols_out):
#     # TODO extract to shapegenerator?
#     if options.shape.is_ring_or_mix_or_smiles:
#         Ring(
#             rint=options.cavr, 
#             dmin=options.dmin, 
#             ovec=Vec3(), 
#             mols_inp=mols_in, 
#             mols_out=mols_out
#         ).makeNew(
#             alpha=options.alpha,
#             theta=options.theta,
#             nmols=options.lring,
#             frcs=inpFracs,
#             is_flatxz=inpPars.getFlagFxz(),
#             is_invert=inpPars.getFlagRev(),
#         )

#     print(
#         f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}\n"
#     )  ###
#     print(
#         f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n"
#     )