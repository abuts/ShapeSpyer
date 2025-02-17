import logging
import os
from abc import ABC, abstractmethod
from collections import defaultdict
from dataclasses import dataclass
from typing import Any, Dict, List, Tuple, Union

import numpy as np
import yaml

from shapes.basics.defaults import (
    VALIDATED_OPTIONS_FILE_NAME,
    Defaults,
    Fill,
    ResNM,
    ShapeName,
    ShapeOrigin,
)
from shapes.basics.globals import TINY
from shapes.basics.input import InputParser

logger = logging.getLogger(__name__)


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
    of a failed validation

    Attributes
    ----------
    _dependency_map: dict[str, set[str]]
        a map between prime properties and their dependent properties
    _invalid_attributes: dict[str, ValueError]
        a map between a name of an attribute that raised an exception during
        validation and the exception itself
    _validation_listeners: set[Listener]
        a list of listeners, which get an ``update`` call for implicit changes
        or failed validations of attributes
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

        Parameters
        ----------
        name : str
            attribute or property name
        value : Any
            new attribute or property value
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

        Parameters
        ----------
        prime : str
            a property or a method, on which other properties may be dependent
        """

        for dependent in self._dependency_map.get(prime, set()):
            try:
                setattr(self, dependent, getattr(self, dependent))
            except ValueError as ve:
                self._register_invalid_attributes(dependent, ve)

    def _register_dependency(self, prime: str, *dependents: str) -> None:
        """Register an internal (one-to-many) dependency between properties

        Parameters
        ----------
        prime : str
            a property, on which other properties may be dependent
        *depebdebts : str
            positional parameter for all the properties which depend on the
            ``prime`` properties
        """

        self._dependency_map[prime].update(dependents)
        self.__validate_dependent_attrs(prime)

    def _register_invalid_attributes(
        self, name: str, error: ValueError
    ) -> None:
        """Register properties that have failed validation upon their prime
        modification

        Parameters
        ----------
        name : str
            property name
        error : ValueError
            exception, raised from a property setter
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

        Parameters
        ----------
        listener : Listener
            a ``shapes.basics.options.Listener`` instance
        """
        self._validation_listeners.add(listener)

    @property
    def invalid_attributes(self) -> Dict[str, ValueError]:
        """A map of properties which are currently in an invalid state and
        their respective ``ValueError`` exception from property setter

        Returns
        -------
        Dict[str, ValueError]
            A map of property names and a corresponding exceptions
        """
        return self._invalid_attributes.copy()


class Shape:
    """This class is dedicated for shape logic checks. The shapes are listed in
    a ``shapes.basics.options.ShapeName`` class.
    """

    def __init__(self, name: Union[str, ShapeName, None] = None) -> None:
        """Constructor method"""
        self.name = name if name is not None else ShapeName.RING

    @property
    def name(self) -> ShapeName:
        """Getter for a shape name

        Returns
        -------
        ShapeName
            One of the allowed shapes
        """

        return self.__name

    @name.setter
    def name(self, value: Union[ShapeName, str]) -> None:
        """Setter for a shape name which changes the logic check properties of
        ``Shape``

        Parameters
        ----------
        value : Union[ShapeName, str]
            the shape name

        Raises
        ------
        ValueError
            if provided string cannot be mapped to a valid ShapeName
        """

        if isinstance(value, str):
            try:
                value = ShapeName[value.upper()]
            except KeyError:
                raise ValueError(f"Input value {value} is not a valid Shape")
        self.__name = value

    def __repr__(self) -> str:
        return f"<{self.__class__.__name__}:{self.name}>"

    def __str__(self) -> str:
        return self.name.name

    @property
    def is_ball(self) -> bool:
        """Check if the shape is `ball` or `balp`

        Returns
        -------
        bool
            Is shape `ball` or `balp`
        """
        return self.name is ShapeName.BALL or self.name is ShapeName.BALP

    @property
    def is_vesicle(self) -> bool:
        """Check if the shape is `ves` or `vesp`

        Returns
        -------
        bool
            Is shape `ves` or `vesp`
        """
        return self.name is ShapeName.VES or self.name is ShapeName.VESP

    @property
    def can_have_fracs(self) -> bool:
        """Check if the shape may have fracs. Not true for `smiles`, `mix`,
        `lat`, `lat2`, `lat3`, `bilayer`

        Returns
        -------
        bool
            Is shape not `smiles`, `mix`, `lat`, `lat2`, `lat3`, `bilayer`
        """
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
        """Check if the shape is `ball`, `balp`, `ves` or `vesp`

        Returns
        -------
        bool
            Is shape `ball`, `balp`, `ves` or `vesp`
        """
        return self.is_ball or self.is_vesicle

    @property
    def is_partially_spherical(self) -> bool:
        """Check if the shape is `ball`, `balp`, `ves`, `vesp`, `ring` or `rod`

        Returns
        -------
        bool
            Is shape `ball`, `balp`, `ves`, `vesp`, `ring` or `rod`
        """
        return (
            self.is_spherical
            or self.name is ShapeName.RING
            or self.name is ShapeName.ROD
        )

    @property
    def is_smiles(self) -> bool:
        """Check if the shape is `smiles`

        Returns
        -------
        bool
            Is shape `smiles`
        """
        return self.name is ShapeName.SMILES

    @property
    def is_bilayer(self) -> bool:
        """Check if the shape is `bilayer`

        Returns
        -------
        bool
            Is shape `bilayer`
        """
        return self.name is ShapeName.BILAYER

    @property
    def is_pinned(self) -> bool:
        """Check if the shape contains pins like in `balp`, `vesp`, `lat2`,
        `waves` or `smiles`

        Returns
        -------
        bool
            Is shape `balp`, `vesp`, `lat2`, `waves` or `smiles`
        """
        return self.name in (
            ShapeName.BALP,
            ShapeName.VESP,
            ShapeName.LAT2,
            ShapeName.WAVES,
            ShapeName.SMILES,
        )

    @property
    def is_lattice(self) -> bool:
        """Check if the shape is `lat`, `lat2` or `lat3`

        Returns
        -------
        bool
            Is shape `lat`, `lat2` or `lat3`
        """
        return (
            self.name is ShapeName.LAT
            or self.name is ShapeName.LAT2
            or self.name is ShapeName.LAT3
        )

    @property
    def is_dens(self) -> bool:
        """Check if the shape is `dens`

        Returns
        -------
        bool
            Is shape `dens`
        """
        return self.name is ShapeName.DENS

    @property
    def is_backboned(self) -> bool:
        """Check if the shape is `lat`, `lat2`, `lat3` or `mix`

        Returns
        -------
        bool
            Is shape `lat`, `lat2`, `lat3` or `mix`
        """
        return not (self.name is ShapeName.MIX or self.is_lattice)

    @property
    def is_waves(self) -> bool:
        """Check if the shape is `waves`

        Returns
        -------
        bool
            Is shape `waves`
        """
        return self.name is ShapeName.WAVES

    @property
    def is_rod(self) -> bool:
        """Check if the shape is `rod`

        Returns
        -------
        bool
            Is shape `rod`
        """
        return self.name is ShapeName.ROD

    @property
    def is_ring_or_mix_or_smiles(self) -> bool:
        """Check if the shape is `ring`, `mix` or `smiles`

        Returns
        -------
        bool
            Is shape `ring`, `mix` or `smiles`
        """
        return (
            self.name is ShapeName.RING
            or self.name is ShapeName.MIX
            or self.name is ShapeName.SMILES
        )

    @property
    def ishape(self) -> int:
        """Deprecated. Used for backwards compatability"""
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
    """Conatainer for options for shapes generation. Contains dependencies
    between properties and triggers revalidation when `prime` property is
    modified. Also notifies Listener instances of implicit changes if they
    were registered for updates

    Attributes
    ----------
    MINIMUM_NMOLS : int
        the lower bound of the number of molecules for the fibo fill
    MINIMUM_LRING : int
        the lower bound of the number of molecules for the rings fill
    alpha : float
        initial azimuth angle (in XY plane), for molecules on the 'equator'
        ring (0,...,360)
    theta : float
        initial altitude angle (w.r.t. OZ axis), for molecules on the 'equator'
        ring (0,...,180)
    shape : Shape
        geometrical shape to create
    dmin : float
        minimum distance between 'bone' atoms in the generated structure
    cavr : float
        radius of internal cavity in the centre of the generated structure
    fill : Fill
        type of molecules' placement for filling in the shape
    nmols : int
        number of molecules in the (inner) ball for 'ball' or 'ves' structures
    lring : int
        number of molecules in the largest ring within the output structure
    pin : bool
        create a 'pinned-through' ball or vesicle, i.e. with holes on its sides
    random : bool
        a flag for random population of molecular species in a multicomponent
        structure (the only option for now)
    layers : Tuple[Union[int, float]
        number of (mono-)layers in the output 'ves' structure and scaling
        factors for dmin and layer radii
    turns : int
        number of full turns in a 'rod', i.e. stack of rings, or a band spiral
    nstep : int
        Number of layer steps per turn in a pitched band (ad hoc, do not use!)
    origin : ShapeOrigin
        either COG, COM or COB (center of bounding box) is placed at the origin
    offset : tuple
        offset (shift) for the structure's origin
    nside : int
        number of molecules on the side of a bilayer
    zsep : float
        Z distance between lipid heads
    slv_buff : float
        solvation buffer size around the generated structure
    nlatt : int
        3D lattice number, i.e. same number of nodes in each dimension on a
        cubic 3D lattice
    nlatx : int
        lattice number in X, i.e. number of nodes in X dimension on a
        rectangular 3D lattice
    nlaty : int
        lattice number in Y, i.e. number of nodes in Y dimension on a
        rectangular 3D lattice
    nlatz : int
        lattice number in Z, i.e. number of nodes in Z dimension on a
        rectangular 3D lattice
    ldpd : float
        DPD length scale of input/output configuration files in nm; only needed
        for DL_MESO
    fxz : bool
        use 'XZ-flattened' initial molecule orientation to minimise its 'spread'
        along Y axis
    rev : bool
        reverse 'internal' <-> 'external' atom indexing in each of the
        picked-up molecules
    wav : bool
        Reserved (to be defined)
    alignz : bool
        Align initial molecule configuration along Z axis (only valid with
        'smiles' input for shape)
    smiles : bool
        Flag for using SMILES string from input file (set ON with the option
        'shape=smiles')
    inpbox : bool
        Flag for box dimensions or a cell matrix read from a separate input
        file 'shape.box'
    density : str
        List of molecule names to pick up from input {ALL/ANY/SDS,CTAB/etc}
    """

    MINIMUM_NMOLS = 10
    MINIMUM_LRING = 3

    def __init__(self) -> None:
        """Constructor method"""
        super().__init__()
        self.__shape = Shape()
        self.__dmin = Defaults.Other.MIN_DIST
        self.__cavr = Defaults.Shape.CAVR
        self.__fill = Defaults.Shape.FILL
        self.__random = Defaults.Flags.RANDOM
        self.__layers: Tuple[Union[int, float], ...] = Defaults.Shape.LAYERS
        self.__turns: int = Defaults.Shape.TURNS
        self.__nstep: int = Defaults.Shape.NSTEP

        self.alpha: float = Defaults.Angle.ALPHA
        self.theta: float = Defaults.Angle.THETA
        self.origin: ShapeOrigin = Defaults.Shape.ORIGIN
        self.offset: tuple = Defaults.Shape.OFFSET
        self.nside: int = Defaults.Membrane.NSIDE
        self.slv_buff: float = Defaults.Other.SLV_BUFF
        self.zsep: float = Defaults.Other.ZSEP
        self.nlatt: int = Defaults.Other.NLATT
        self.nlatx: int = Defaults.Other.NLATX
        self.nlaty: int = Defaults.Other.NLATY
        self.nlatz: int = Defaults.Other.NLATZ
        self.ldpd: float = Defaults.Other.LDPD
        self.fxz: bool = Defaults.Flags.FXZ
        self.rev: bool = Defaults.Flags.REV
        self.wav: bool = Defaults.Flags.WAV
        self.alignz: bool = Defaults.Flags.ALLIGNZ
        self.smiles: bool = Defaults.Flags.SMILES
        self.inpbox: bool = Defaults.Flags.INPBOX
        self.density: str = Defaults.Density.NAMES

        self._register_dependency(
            "shape", "dmin", "cavr", "random", "layers", "fill"
        )
        self._register_dependency("fill", "cavr")
        self._register_dependency("dmin", "cavr")

    def set_from_input(self, input_parser: InputParser):
        """Temporary method to take in parameters from ``InputParser``. After
        serialization is removed from it, ``InputParser`` should set
        ``ShapeOptions`` properties directly.

        Parameters
        ----------
        input_parser : InputParser
            the InputParser instance
        """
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
            logger.error(
                "Couldn't set Lring value from input parser due to "
                "selected input values. "
            )
            logger.exception(ve)
        try:
            self.nmols = input_parser.getShapeNmols()
        except ValueError as ve:
            logger.error(
                "Couldn't set Nmols value from input parser due to "
                "selected input values. ",
            )
            logger.exception(ve)

    @property
    def shape(self) -> Shape:
        """Shape property

        Returns
        -------
        Shape
            Shape instance
        """
        return self.__shape

    @shape.setter
    def shape(self, value: Shape) -> None:
        """Shape property setter. Ball shape defaults to vesicle if layers is
        set to 2

        Parameters
        ----------
        value : Shape
            New Shape instance
        """
        if self.layers[0] == 2 and value.is_ball:
            value.name = ShapeName.VES
            logger.info(
                f"Requested number of layers {self.layers[0]} > 1 "
                "for 'ball' shape -> reset to 'ves' (vesicle) shape!.."
            )
            self._notify_updated_attributes("shape")
        self.__shape = value

    @property
    def dmin(self) -> float:
        """Minimum distance between 'bone' atoms in the generated structure

        Returns
        -------
        float
            minimum distance between 'bone' atoms in the generated structure
        """
        return self.__dmin

    @dmin.setter
    def dmin(self, value: float) -> None:
        """Setter for minimum distance between 'bone' atoms in the generated structure.
        Resets to 0.7 if shape is waves.

        Parameters
        ----------
        value : float
            minimum distance between 'bone' atoms in the generated structure
        """
        if self.shape.is_waves:
            self.__dmin = 0.7
            self._notify_updated_attributes("dmin")
        else:
            self.__dmin = value

    @property
    def cavr(self) -> float:
        """Radius of internal cavity in the centre of the generated structure

        Returns
        -------
        float
            radius of internal cavity in the centre of the generated structure
        """
        return self.__cavr

    @cavr.setter
    def cavr(self, value: float) -> None:
        """Setter for the radius of internal cavity in the centre of the generated
        structure. Can't be less than ``dmin`` for FIBO fill and 0.5``dmin`` for
        RINGS/RINGS0 fill. ``Lring`` and ``nmols`` properties are calculated
        based on this value.

        Parameters
        ----------
        value : float
            radius of internal cavity in the centre of the generated structure
        """
        update = False
        if self.fill is Fill.FIBO and value < self.dmin:
            value = self.dmin
            logger.info(
                f"Input cavity radius {self.cavr} < dmin {self.dmin} nm for FIBO Fill - reset to dmin!\n"
            )
            update = True
        elif (
            self.fill is Fill.RINGS or self.fill is Fill.RINGS0
        ) and value < 0.5 * self.dmin:
            value = 0.5 * self.dmin
            logger.info(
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
        """Type of molecules' placement for filling in the ``shape`` {rings*/area/fibo/mesh}

        Returns
        -------
        Fill
            type of molecules' placement for filling in the ``shape`` {rings*/area/fibo/mesh}
        """
        return self.__fill

    @fill.setter
    def fill(self, value: Union[str, Fill]) -> None:
        """Type of molecules' placement for filling in the shape {rings*/area/fibo/mesh}

        Parameters
        ----------
        value : Union[str, Fill]
            Fill instance or a corresponding name

        Raises
        ------
        ValueError
            Raises exception if the shape is specified to be a vesicle or a ball,
            but the fill value to set is not fibo or rings*
        """
        if isinstance(value, str):
            value = Fill[value.upper()]
        if self.shape.is_spherical and value not in (
            Fill.RINGS,
            Fill.RINGS0,
            Fill.FIBO,
        ):
            raise ValueError(f"Unsupported option '--fill={value}' ")
        if value != self.__fill:
            self.__fill = value
            self._notify_updated_attributes("lring")
            self._notify_updated_attributes("nmols")

    @property
    def nmols(self) -> int:
        """Number of molecules in the (inner) ball for 'ball' or 'ves' structures.
        Is supposed to be used with ``FIBO`` ``fill``, defaults to 0 otherwise.

        Returns
        -------
        int
            Number of molecules in the (inner) ball for 'ball' or 'ves' structures.
        """
        if self.fill is not Fill.FIBO:
            return 0
        return int(TINY + 3.04 * np.pi * self.cavr**2 / self.dmin**2)

    @nmols.setter
    def nmols(self, value: int) -> None:
        """Number of molecules in the (inner) ball for 'ball' or 'ves' structures.

        Parameters
        ----------
        value : int
            Number of molecules in the (inner) ball for 'ball' or 'ves' structures.

        Raises
        ------
        ValueError
            Raised if the number specified is less than required by ``dmin``/``cavr``
            (see formula in the getter and assume ``cavr`` can'be less than ``dmin``)
        ValueError
            Raised if ``Fill`` is not correct to use with ``nmols``
        ValueError
            Raised if ``Shape`` is not correct to use with ``nmols``
        """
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
        """Number of molecules in the largest ring within the output structure.
        Is supposed to be used with ``RINGS``* ``Fill``, resets to 0 otherwise.

        Returns
        -------
        int
            Number of molecules in the largest ring within the output structure.
        """
        if self.fill is not Fill.RINGS and self.fill is not Fill.RINGS0:
            return 0
        return int(TINY + self.cavr * 2 * np.pi / self.dmin)

    @lring.setter
    def lring(self, value: int) -> None:
        """Number of molecules in the largest ring within the output structure.

        Parameters
        ----------
        value : int
            Number of molecules in the largest ring within the output structure.

        Raises
        ------
        ValueError
            Raised if the number specified is less than required by ``dmin``/``cavr``
            (see formula in the getter and assume ``cavr`` can'be less than ``dmin``)
        ValueError
            Raised if ``Fill`` is not correct to use with ``lring``
        ValueError
            Raised if ``Shape`` is not correct to use with ``lring``
        """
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
        """Flag to create a 'pinned-through' ball or vesicle, i.e. with holes
        on its sides (ad hoc)

        Returns
        -------
        bool
            Is a shape marked to be a 'pinned-through' ball or vesicle,
            i.e. with holes on its sides (ad hoc)
        """
        return self.shape.is_partially_spherical and self.shape.is_pinned

    @property
    def random(self) -> bool:
        """Flag for random population of molecular species in a multicomponent
        structure (the only option for now)

        Returns
        -------
        bool
            Flag for random population of molecular species in a multicomponent
            structure (the only option for now)
        """
        return self.__random

    @random.setter
    def random(self, value: bool) -> None:
        """Flag for random population of molecular species in a multicomponent
        structure (the only option for now)

        Parameters
        ----------
        value : bool
            Flag for random population of molecular species in a multicomponent
            structure (the only option for now)
        """
        if not self.shape.can_have_fracs:
            self.__random = False
            self._notify_updated_attributes("random")
        else:
            self.__random = value

    @property
    def layers(self) -> Tuple[Union[int, float], ...]:
        """Number of (mono-)layers in the output ``ves`` structure and scaling
        factors for ``dmin`` and ``layer radii``

        Returns
        -------
        Tuple[Union[int, float], ...]
            number of (mono-)layers in the output 'ves' structure and scaling
            factors for dmin and layer radii {1*}
        """
        return self.__layers

    @layers.setter
    def layers(self, value: Union[int, List, Tuple]) -> None:
        """number of (mono-)``layer``s in the output 'ves' structure and scaling
        factors for dmin and ``layer ``radii {1*}

        Parameters
        ----------
        value : Union[int, List, Tuple]
            int to set only the number of`` layer``s, iterable to set possibly
            other values in the following order: number of ``layer``s, scaling factor
            for ``dmin``, scaling factor for ``cavr``


        Raises
        ------
        ValueError
            Raised if int input is negative
        ValueError
            Raised if iterable input has negative values
        """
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

    @property
    def turns(self) -> int:
        return self.__turns

    @turns.setter
    def turns(self, value: int):
        if value < 0:
            raise ValueError("Turns can't be less than 0")
        self.__turns = value

    @property
    def nstep(self) -> int:
        return self.__nstep


@dataclass
class InputOutputOptions:
    input_path: str
    input_file_name: str
    input_file_base_name: str
    input_file_extension: str
    input_box: tuple
    input_flag_is_base: bool
    output_path: str
    output_file_name: str
    output_file_base_name: str
    output_file_extension: str
    output_flag_is_base: bool


@dataclass
class MoleculeOptions:
    resnm: ResNM
    names: tuple
    mint: tuple
    mext: tuple
    fracs: tuple
    molids: tuple
    molid: int
    npick: int


class OptionsSerDes:
    @staticmethod
    def _write_file(options: Dict, file_name: str) -> None:
        if os.path.isfile(file_name):
            logger.warning(f"dump Yaml file {file_name} exists, overwriting!")

        with open(file_name, "w", encoding="utf-8") as fstream:
            yaml.dump(options, fstream, default_flow_style=False)

    @staticmethod
    def _serialize(
        shape_options: ShapeOptions,
        io_options: InputOutputOptions,
        mol_options: MoleculeOptions,
    ) -> Dict:
        return {
            "input": {
                "path": io_options.input_path,
                "file": io_options.input_file_name,
                "base": io_options.input_file_base_name,
                "ext": io_options.input_file_extension,
                "box": io_options.input_box,
                "isbase": io_options.input_flag_is_base,
            },
            "output": {
                "path": io_options.output_path,
                "file": io_options.output_file_name,
                "base": io_options.output_file_base_name,
                "ext": io_options.output_file_extension,
                "isbase": io_options.output_flag_is_base,
            },
            "molecule": {
                "resnm": mol_options.resnm.name,
                "names": list(mol_options.names),
                "mint": list(mol_options.mint),
                "mext": list(mol_options.mext),
                "fracs": list(mol_options.fracs),
                "molids": list(mol_options.molids),
                "molid": mol_options.molid,
                "npick": mol_options.npick,
            },
            "shape": {
                "type": str(shape_options.shape),
                "radius": shape_options.cavr,
                "lring": shape_options.lring,
                "turns": shape_options.turns,
                "nmols": shape_options.nmols,
                "layers": list(shape_options.layers),
                "nstep": shape_options.nstep,
                "fill": shape_options.fill,
                "origin": shape_options.origin,
                "offset": list(shape_options.offset),
            },
            "angle": {
                "alpha": shape_options.alpha,
                "theta": shape_options.theta,
            },
            "membrane": {
                "nside": shape_options.nside,
                "zsep": shape_options.zsep,
            },
            "other": {
                "minDist": shape_options.dmin,
                "slvBuff": shape_options.slv_buff,
                "nlatt": shape_options.nlatt,
                "nlatx": shape_options.nlatx,
                "nlaty": shape_options.nlaty,
                "nlatz": shape_options.nlatz,
                "ldpd": shape_options.ldpd,
            },
            "flags": {
                "fxz": shape_options.fxz,
                "rev": shape_options.rev,
                "pin": shape_options.pin,
                "wav": shape_options.wav,
                "alignz": shape_options.alignz,
                "smiles": shape_options.smiles,
                "inpbox": shape_options.inpbox,
                "random": shape_options.random,
            },
            "density": {"names": shape_options.density},
        }

    @classmethod
    def dump_validated_yaml(
        cls,
        shape_options: ShapeOptions,
        io_options: InputOutputOptions,
        mol_options: MoleculeOptions,
        file_name: str = VALIDATED_OPTIONS_FILE_NAME,
    ) -> None:
        options = cls._serialize(shape_options, io_options, mol_options)
        cls._write_file(options, file_name)

    @staticmethod
    def _read_file(file_name: str) -> Dict:
        with open(file_name, "r") as fstream:
            saved_options = yaml.safe_load(fstream)
        return saved_options

    @staticmethod
    def _deserealize(
        options: Dict,
    ) -> Tuple[ShapeOptions, InputOutputOptions, MoleculeOptions]:
        shape_options = ShapeOptions(**options)
        io_options = InputOutputOptions(**options)
        mol_options = MoleculeOptions(**options)

        return shape_options, io_options, mol_options

    @classmethod
    def read_validated_yaml(
        cls, file_name: str = VALIDATED_OPTIONS_FILE_NAME
    ) -> Tuple[ShapeOptions, InputOutputOptions, MoleculeOptions]:
        saved_options = cls._read_file(file_name)
        return cls._deserealize(saved_options)
