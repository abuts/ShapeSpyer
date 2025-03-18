import logging
import os
from abc import ABC, abstractmethod
from collections import defaultdict
from collections.abc import Collection
from dataclasses import dataclass, field
from typing import Any, Dict, List, Tuple, Union, cast

import numpy as np
import yaml

from shapes.basics.defaults import (
    CONFIG_BASE,
    FIELD_BASE,
    INPUT_EXTENTIONS,
    OUTPUT_EXTENTIONS,
    SDLM,
    SDLP,
    SSML,
    VALIDATED_OPTIONS_FILE_NAME,
    Defaults,
    Fill,
    ShapeName,
    ShapeOrigin,
)
from shapes.basics.defaults import SerDesKeys as sdk
from shapes.basics.globals import TINY

logger = logging.getLogger("__main__")


class Listener(ABC):
    """Abstract class that. Inherited classes may be registered as a listener
    in the :class:`shapes.basics.options.ValidatedAttrs` to get updates about
    invalid_attributes
    """

    @abstractmethod
    def update(self, o: object, name: str, error: Union[Exception, None] = None) -> None:
        """Method to be called, if attribute validation in
        :class:`shapes.basics.options.ValidatedAttrs` fails. Called if
        :class:`shapes.basics.options.ValidatedAttrs` has a new attribute in an
        illegal state or if an attribute is updated during validation.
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
            listener.update(self, name, error)

    def _notify_updated_attributes(self, name: str) -> None:
        for listener in self._validation_listeners:
            listener.update(self, name)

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


class ShapeType:
    """This class is dedicated for shape logic checks. The shapes are listed in
    a ``shapes.basics.options.ShapeName`` class.
    """

    def __init__(self, name: Union[str, ShapeName, None] = None) -> None:
        """Constructor method"""

        self.name = name if name is not None else ShapeName.RING

    def __eq__(self, other: Any) -> bool:
        """Comparison mehtod override"""
        if other is None:
            return False
        if not isinstance(other, type(self)):
            return False
        return cast(bool, vars(self) == vars(other))

    def __hash__(self):
        """Hashing mehtod override"""
        return hash(vars(self).values())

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
        """Representation mehtod override"""
        return f"<{self.__class__.__name__}:{self.name}>"

    def __str__(self) -> str:
        """String mehtod override"""
        return self.name.name.lower()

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
    def is_ring(self) -> bool:
        """Check if the shape is `ring`

        Returns
        -------
        bool
            Is shape `ring`
        """
        return self.name is ShapeName.RING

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
    shape : ShapeType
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
    layers : List
        number of (mono-)layers in the output 'ves' structure and scaling
        factors for dmin and layer radii
    turns : int
        number of full turns in a 'rod', i.e. stack of rings, or a band spiral
    nstep : int
        Number of layer steps per turn in a pitched band (ad hoc, do not use!)
    origin : ShapeOrigin
        either COG, COM or COB (center of bounding box) is placed at the origin
    offset : List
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
        self.__shape = ShapeType()
        self.__dmin = Defaults.Other.MIN_DIST
        self.__fill = Defaults.Shape.FILL
        self.__nstep: int = Defaults.Shape.NSTEP
        self.__layers: List[Union[int, float]] = Defaults.Shape.LAYERS
        self.__cavr: List[float] = [Defaults.Shape.CAVR]
        self.__density_names = Defaults.Density.NAMES
        self.__turns = Defaults.Shape.TURNS

        self.origin = Defaults.Shape.ORIGIN
        self.__offset = Defaults.Shape.OFFSET

        self.alpha: float = Defaults.Angle.ALPHA
        self.theta: float = Defaults.Angle.THETA

        self.nside: int = Defaults.Membrane.NSIDE
        self.zsep: float = Defaults.Membrane.ZSEP

        self.slv_buff: float = Defaults.Other.SLV_BUFF
        self.nlatx: int = Defaults.Other.NLATX
        self.nlaty: int = Defaults.Other.NLATY
        self.nlatz: int = Defaults.Other.NLATZ
        self.ldpd: float = Defaults.Other.LDPD

        self.fxz: bool = Defaults.Flags.FXZ
        self.rev: bool = Defaults.Flags.REV
        self.wav: bool = Defaults.Flags.WAV
        self.alignz: bool = Defaults.Flags.ALIGNZ
        self.inpbox: bool = Defaults.Flags.INPBOX
        self.__random = Defaults.Flags.RANDOM

        self._register_dependency(
            "type", "dmin", "cavr", "random", "layers", "fill"
        )
        self._register_dependency("layers", "type")
        self._register_dependency("fill", "cavr")
        self._register_dependency("dmin", "cavr")

    @property
    def type(self) -> ShapeType:
        """Shape type property.

        Returns
        -------
        ShapeType
            ShapeType instance
        """
        return self.__shape

    @type.setter
    def type(self, value: Union[ShapeType, str]) -> None:
        """Shape type property setter. Ball shape defaults to vesicle if layers is
        set to 2

        Parameters
        ----------
        value : ShapeType
            New ShapeType instance
        """
        if isinstance(value, str):
            value = ShapeType(value)
        if self.layers[0] == 2 and value.is_ball:
            value.name = ShapeName.VES
            logger.info(
                f"Requested number of layers {self.layers[0]} > 1 "
                "for 'ball' shape -> reset to 'ves' (vesicle) shape!.."
            )
            self._notify_updated_attributes("type")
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
        if self.type.is_waves:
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
        return self.__cavr[0]

    @cavr.setter
    def cavr(
        self, value: Union[float, List[float], Tuple[float, ...]]
    ) -> None:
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
        if isinstance(value, list) or isinstance(value, tuple):
            first_value = value[0]
        else:
            first_value = value

        if self.fill is Fill.FIBO and first_value < self.dmin:
            first_value = self.dmin
            logger.info(
                f"Input cavity radius {self.cavr} < dmin {self.dmin} nm for "
                "FIBO Fill - reset to dmin!"
            )
            update = True
        elif (
            self.fill is Fill.RINGS or self.fill is Fill.RINGS0
        ) and first_value < 0.5 * self.dmin:
            first_value = 0.5 * self.dmin
            logger.info(
                f"Input cavity radius {self.cavr} < 0.5 dmin {self.dmin} nm "
                "for RINGS / RINGS0 Fill - reset to 0.5dmin!"
            )
            update = True

        if isinstance(value, list) or isinstance(value, tuple):
            self.__cavr = list(value[:3])
        if self.__cavr[0] != first_value:
            self.__cavr[0] = first_value

        if update:
            self._notify_updated_attributes("cavr")
            if self.fill is Fill.RINGS or self.fill is Fill.RINGS0:
                self._notify_updated_attributes("lring")
            if self.fill is Fill.FIBO:
                self._notify_updated_attributes("nmols")

    @property
    def fill(self) -> Fill:
        """Type of molecules' placement for filling in the ``type`` {rings*/area/fibo/mesh}

        Returns
        -------
        Fill
            type of molecules' placement for filling in the ``type`` {rings*/area/fibo/mesh}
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
        if self.type.is_spherical and value not in (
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

        if not self.type.is_partially_spherical:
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
        return int(0.5 + TINY + self.cavr * 2 * np.pi / self.dmin)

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

        if not self.type.is_partially_spherical:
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
        return self.type.is_partially_spherical and self.type.is_pinned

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
        if not self.type.can_have_fracs:
            self.__random = False
            self._notify_updated_attributes("random")
        else:
            self.__random = value

    @property
    def layers(self) -> List[Union[int, float]]:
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
    def layers(self, value: Union[int, Collection]) -> None:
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
        else:
            for idx, val in enumerate(value):
                if val < 0:
                    raise ValueError(
                        "Layers property cannot have negative input"
                    )
                new_vals[idx] = val
                if idx == 2:
                    break

        if new_vals[0] > 1 and not (
            self.type.is_vesicle and not self.type.is_pinned
        ):
            new_vals[0] = 1
            self._notify_updated_attributes("layers")
        elif (
            new_vals[0] <= 1
            and self.type.is_vesicle
            and not self.type.is_pinned
        ):
            new_vals[0] = 2
            self._notify_updated_attributes("layers")

        new_vals[0] = int(new_vals[0])

        self.__layers = list(new_vals)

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

    @property
    def density_names(self) -> List[str]:
        return self.__density_names

    @density_names.setter
    def density_names(self, value: Union[List[str], str]):
        if isinstance(value, str):
            value = [value]
        self.__density_names = value

    @property
    def dens_range(self) -> List[float]:
        if len(self.__cavr) > 2:
            return self.__cavr[:3]
        elif len(self.__cavr) == 2:
            return [self.__cavr[0], 0.0, self.__cavr[1]]
        else:
            return [self.__cavr[0], 0.0, 0.1]

    @property
    def offset(self) -> List[float]:
        return self.__offset

    @offset.setter
    def offset(self, value: List[float]) -> None:
        if value:
            while len(value) < 3:
                value.append(0.0)
        self.__offset: List[float] = value[:3]

    @property
    def abs_slv_buff(self) -> float:
        return abs(self.slv_buff)


class MoleculeOptions:
    """Class dedicated to storing options from molecule info parsing"""

    def __init__(self) -> None:
        self.names: List[str] = [Defaults.Molecule.RESNM]
        self.mint: List[int] = []
        self.mext: List[int] = []
        self.fracs: List[List[float]] = []
        self.molids: List[int] = [Defaults.Molecule.MOLID]
        self.npick: int = Defaults.Molecule.NPICK
        self.sfrc = None
        self.norm_fracs = None
        self.msurf = None
        self.setname = None
        self.dbkinks: List[str] = [] # list of elements that can produce 'kinks' due to double bounds
        #dbkinks = ['C'] #  ['C','O','P'] # ['C','O','P']

    @property
    def molid(self) -> int:
        if not self.molids:
            raise RuntimeError(
                "MoleculeOptions.molids is empty, no molid to return"
            )
        return self.molids[0]

    @molid.setter
    def molid(self, value: int) -> None:
        if self.molids:
            self.molids[0] = value
        else:
            self.molids.append(value)

    @property
    def resnm(self) -> str:
        if not self.names:
            raise RuntimeError(
                "MoleculeOptions.names is empty, no resnm to return"
            )
        return self.names[0]

    @resnm.setter
    def resnm(self, value: str):
        if self.names:
            self.names[0] = value
        else:
            self.names.append(value)

    def validate(self, shape_options: ShapeOptions):
        if self.npick != len(self.names) or self.npick != len(self.molids):
            mpick = max(len(self.names), len(self.molids))
            logger.info(
                f"Number of requested unique molecules ({self.npick}) =/= "
                f"number of given molecule names ({len(self.names)}) or "
                f"number of given molecule indices ({len(self.molids)}) - "
                f"setting it to {mpick}"
            )
            self.npick = mpick

        if (
            not shape_options.type.is_lattice
            and len(self.names) == 0
            and len(self.molids) == 0
        ):
            raise ValueError("Either molids or rnames have to be specified")

        if not shape_options.type.can_have_fracs:
            self.fracs = []

        sfrc = ""
        fmax = 0
        # AB: get a copy of the input for fractions as it's going to be adjusted below!
        inpFracs: List[List[float]] = []

        for frcs in self.fracs:
            inpFracs.append(frcs.copy())
        msurf = len(inpFracs)
        logger.info(f"Species' fractions from input = {self.fracs}")
        if msurf > shape_options.layers[0]:
            raise ValueError(
                f"Number of fraction sets {msurf} > {shape_options.layers[0]} "
                f"number of (mono-)layers"
            )

        elif msurf > 0:
            fmax = max([len(frcs) for frcs in self.fracs])
            if fmax > self.npick:
                raise ValueError(
                    f"Max number of species' fractions ({fmax}) > "
                    f"number of species to be picked ({self.npick})"
                )

            fmin = min([len(frcs) for frcs in self.fracs])
            if fmin > 0:
                for frcs in inpFracs:
                    fsum = 0
                    for frc in frcs:
                        fsum += frc
                    sfrc1 = "-"
                    for i in range(0, len(frcs)):
                        frcs[i] /= fsum
                        sfrc += sfrc1 + str(int(frcs[i] * 100.0))
                        sfrc1 = "x"
                    for i in range(1, len(frcs)):
                        frcs[i] = frcs[i - 1] + frcs[i]
                sfrc = sfrc[1:]
                logger.info(
                    f"Species' fractions from input = {inpFracs} / "
                    f"{[sum(frcs) for frcs in inpFracs]} -> '{sfrc}'"
                )
            else:
                raise ValueError(
                    f"Min number of species' fractions ({fmin}) < 2 "
                    f"does not make sense for random placement ({self.npick})"
                )

        else:
            msurf = 1
            print(
                f"Number of layers to generate msurf = {msurf} "
                f"{len(self.fracs)} -> {self.fracs} ..."
            )

        setname: str = ""
        unique: List[str] = []
        for rnm in self.names:
            if rnm not in unique:
                setname += rnm + "-"
                unique.append(rnm)
        rnames = setname[:-1]
        self.resnm = setname[:-1]
        self.names = unique

        print(
            f"names suffix = '{self.resnm}' =?= '{rnames}' (rnames) "
            f" based on unique names '{self.names}' ..."
        )

        self.msurf = msurf
        self.sfrc = sfrc
        self.norm_fracs = inpFracs
        self.setname = setname


@dataclass
class InputOptions:
    """Class dedicated to storing options for input handling"""

    path: str = Defaults.Input.PATH
    file: str = Defaults.Input.FILE
    base: Union[str, None] = Defaults.Input.BASE
    ext: Union[str, None] = Defaults.Input.EXT
    box: Union[str, None] = Defaults.Input.BOX
    is_base: bool = Defaults.Input.IS_BASE
    smiles: bool = Defaults.Flags.SMILES
    rems_inp: List = field(default_factory=list)

    @property
    def full_path(self):
        return f"{self.path}/{self.file}"

    def validate(self, shape_options: ShapeOptions):
        iext = self.file[-4:]
        if self.file[:6] != CONFIG_BASE and self.file[:5] != FIELD_BASE:
            logger.debug(f"Input file extension: '{iext}'")
        if (
            (iext not in INPUT_EXTENTIONS)
            and self.file[:6] != CONFIG_BASE
            and self.file[:5] != FIELD_BASE
        ):
            if iext[1] == ".":
                message = (
                    f"Unsupported input extension: '{iext}' [.xyz/.pdb/.gro; "
                    "optional .dlp/.dlm for DL_POLY/DL_MESO {CONFIG_BASE}/{FIELD_BASE}]"
                )
            else:
                message = (
                    f"Unsupported input file-name: '{self.file}' [no extension"
                    " => DL_POLY/DL_MESO '{CONFIG_BASE}', DL_MESO '{FIELD_BASE}']"
                )
            raise ValueError(message)
        # else :
        #   print(f"Using input file: '"+finp+"'\n")

        if iext == SSML:
            if shape_options.type.is_smiles:
                self.smiles = True
            else:
                raise ValueError(
                    f"Unsupported input file-name: '{self.file}' for shape "
                    f"'{shape_options.type}' - try '-i smiles.sml -s smiles' ...\n"
                )

        if not os.path.isdir(self.path):
            raise RuntimeError(f"Directory not found: '{self.path}'")

        if not os.path.isfile(self.full_path):
            raise RuntimeError(f"input file not found: '{self.full_path}'")


class OutputOptions:
    """Class dedicated to storing options for output handling"""

    def __init__(self) -> None:
        """Constructor method"""
        self.path: str = Defaults.Output.PATH
        self.file: Union[str, None] = Defaults.Output.FILE
        self.base: str = Defaults.Output.BASE
        self.ext: str = Defaults.Output.EXT
        self.is_base: bool = Defaults.Output.IS_BASE

    @property
    def full_path(self):
        return f"{self.path}/{self.file}"

    def validate(self) -> None:
        """Check the correctness of the values stored in the `OutputOptions`

        Raises
        ------
        ValueError
            if file != base + ext
        ValueError
            flag is_base is wrong for the current values of base and file
        """
        if self.ext not in OUTPUT_EXTENTIONS:
            raise ValueError(
                f"Unsupported output file extension: '{self.ext}'"
            )

        elif self.file and len(self.file) > 4:
            self.base = self.file[:-4]
            self.ext = self.file[-4:].lower()

        elif len(self.base) > 0:
            self.is_base = True

        else:
            raise ValueError(
                f"Inconsistent input for output file name base and/or "
                f"extension: '{self.file}' =?= '{self.base}' + '{self.ext}'"
            )

        if len(self.base) > 4:
            if self.base[-4:] in OUTPUT_EXTENTIONS and self.is_base:
                raise ValueError(
                    f"Inconsistent input for output file name base"
                    f" and extension: '{self.base}' + '{self.ext}'"
                )

        if not os.path.isdir(self.path):
            raise RuntimeError(f"Directory not found: '{self.path}'")

    def construct_output_name(
        self, s_opts: ShapeOptions, m_opts: MoleculeOptions
    ) -> None:
        logger.debug(
            "The state of OutputOptions before constructing the output name: "
            f"{vars(self)}"
        )
        logger.info(f"Initial user-provided output name = {self.file}")

        oext: str = ""

        if isinstance(self.file, str):
            if len(self.file) > 4:
                # MS: if directly calling file CONFIG or starts as such, assume it is DL_POLY or DL_MESO
                if self.file[:6] == "CONFIG":
                    logger.info(
                        f"User-provided output file name '{self.file}' => DL_POLY/DL_MESO format"
                    )
                    # MS: 'dummy' extension added here to avoid full file name construction below
                    #     but distinguishing between DL_POLY/DL_MESO based on any specified DPD length unit
                    oext = SDLP if s_opts.ldpd == 0.1 else SDLM
                    self.base = self.file
                else:
                    oext = self.file[-4:]
                    logger.info(
                        f"User-provided output file name '{self.file}' => extension '{oext}'\n"
                    )
                    self.base = self.file[:-4]
                if oext not in OUTPUT_EXTENTIONS:
                    raise ValueError(
                        f"Unsupported output file extension '{oext}'"
                    )
                self.ext = oext
        else:
            if self.ext == SDLP or self.ext == SDLM:
                logger.info(
                    "User did not provide the output file name - will construct it as 'CONFIG_' + 'base name'"
                )
                fout = "CONFIG_" + str(self.base)

            else:
                logger.info(
                    "User did not provide the output file name - will construct it as 'base name' + 'extension'"
                )
                fout = str(self.base + self.ext)
            self.file = fout

        if (
            len(oext) < 4
        ):  # the extension was provided by user separately => construct the full file name ...
            if len(self.base) > 0:
                logger.info(
                    f"User-provided output file name base "
                    f"'{self.base}' (given separately)"
                )
                if len(self.ext) > 0 and self.ext[0] == ".":
                    if self.ext == SDLP or self.ext == SDLM:
                        logger.info(
                            f"User-provided output file extension "
                            f"'{self.ext}' (given separately: will append 'CONFIG_' to beginning of file name)"
                        )
                    else:
                        logger.info(
                            f"User-provided output file extension "
                            f"'{self.ext}' (given separately or by default)"
                        )
                else:
                    raise ValueError(
                        f"Unsupported output file extension '{self.ext}'"
                    )
            else:
                raise ValueError(
                    f"Unsupported output file extension '{self.ext}'"
                )

            if len(self.ext) > 0 and (self.ext not in OUTPUT_EXTENTIONS):
                raise ValueError(
                    f"Unsupported output extension: '{self.ext}' [.xyz/.pdb/.gro; optional .dlp/.dlm for DL_POLY/DL_MESO CONFIG]\n"
                )
            # else :
            #   print(f"{sname}::main(): Using output file: '"+fout+"' (extension: '"+oext+"')\n")

            # AB: add unique solute (residue) names as a suffix to the output file name

            self.base = self.base + "_" + m_opts.resnm

            if len(m_opts.mint) > 0:
                smint = ""
                for m in m_opts.mint:
                    smint += str(m) + "-"
                smint = smint[:-1]
                self.base = self.base + "_mi" + smint
            if len(m_opts.mext) > 0:
                smext = ""
                for m in m_opts.mext:
                    smext += str(m) + "-"
                smext = smext[:-1]
                self.base = self.base + "_mx" + smext

            if m_opts.fracs:
                self.base += f"_frc{m_opts.sfrc}"
            if s_opts.random:
                self.base = self.base + "_rnd"

            # AB: add unique solute (residue) names as a suffix to the output file name
            self.base += f"_{s_opts.type}"

            # AB: commenting this out because npick should be deprecated as an input parameter
            # AB: npick is now determined from the lengths of input lists, so is still used 'internally'
            # if m_opts.npick > 1:
            #     #if npick != len(mint):
            #     #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
            #     #          f"number of 'bone' internal indices ({len(mint)})")
            #     #    sys.exit(1)
            #     #if npick != len(mext):
            #     #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
            #     #          f"number of 'bone' external indices ({len(mext)})")
            #     #    sys.exit(1)
            #     if abs(ishape) > 5:
            #         self.base = self.base + '_np' + str(m_opts.npick) + '_lat' + str(s_opts.nlatx) + 'x' + str(s_opts.nlaty) + 'x' + str(s_opts.nlatz))
            #     elif ishape in {-1,-2}:
            #         self.base = self.base + '_np' + str(m_opts.npick))
            #     else:
            #         self.base = self.base + '_np' + str(m_opts.npick) + '_lr' + str(s_opts.lring))
            # elif ishape in {-1,-2}:

            if s_opts.type.is_smiles or s_opts.type.is_waves:
                pass
            elif s_opts.type.is_bilayer:
                self.base = (
                    self.base
                    + "_ns"
                    + str(s_opts.nside)
                    + "_zsep"
                    + str(int(s_opts.zsep))
                )
            elif s_opts.type.is_lattice:
                self.base = (
                    self.base
                    + "_lat"
                    + str(s_opts.nlatx)
                    + "x"
                    + str(s_opts.nlaty)
                    + "x"
                    + str(s_opts.nlatz)
                )
            elif s_opts.lring + s_opts.nmols > 1:
                if s_opts.lring > 1:
                    self.base = self.base + "_lr" + str(s_opts.lring)
                if s_opts.layers[0] > 2:
                    self.base = self.base + "_ml" + str(s_opts.layers[0])
                elif not s_opts.type.is_vesicle and s_opts.layers[0] > 1:
                    self.base = self.base + "_ml" + str(s_opts.layers[0])
            else:
                rm = round(s_opts.cavr * 10.0, 2)
                srm = "{:<5}".format(rm).strip().rstrip("0")
                if srm[-1:] == ".":
                    srm = srm[:-1]
                self.base = self.base + "_cr" + srm + "A"

            if s_opts.turns == -1:
                s_opts.turns = 1

            if abs(s_opts.turns) > 1:  # non-default TURNS (for a 'rod')
                self.base = self.base + "_nt" + str(s_opts.turns)
            # AB: deprecated - ?
            # if s_opts.turns > 1:
            #     self.base = self.base + '_ndte' + str(s_opts.turns)
            # elif s_opts.turns < -1:
            #     self.base = self.base + '_ndto' + str(abs(s_opts.turns))
            #     s_opts.nstep = 0

            # if s_opts.nstep > 0:
            #     self.base = self.base + '_nstu' + str(s_opts.nstep)
            # elif s_opts.nstep < 0:
            #     self.base = self.base + '_nstd' + str(abs(s_opts.nstep))

            if s_opts.alpha > TINY:  # non-default LEFT
                self.base = self.base + "_azml" + str(s_opts.alpha)
            elif s_opts.alpha < -TINY:  # non-default RIGHT
                self.base = self.base + "_azmr" + str(abs(s_opts.alpha))

            if s_opts.theta > TINY:  # non-default UP
                self.base = self.base + "_altu" + str(s_opts.theta)
            elif s_opts.theta < -TINY:  # non-default DOWN
                self.base = self.base + "_altd" + str(abs(s_opts.theta))

            if s_opts.fxz:
                self.base = self.base + "_fxz"
            if s_opts.rev:
                self.base = self.base + "_rev"
            if s_opts.pin:
                self.base = self.base + "_pin"

            if s_opts.alignz:  # aligning along OZ
                self.base = self.base + "_az"

            if s_opts.origin is not ShapeOrigin.COG:  # non-default origin
                self.base = self.base + "_" + s_opts.origin.name.lower()

            if len(s_opts.offset) > 1:
                logger.info(f"Required origin offset = {s_opts.offset}\n")
                soff = ""
                for val in s_opts.offset:
                    sval = "{:<5}".format(val).strip().rstrip("0")
                    soff += sval + "-"
                soff = soff[:-1]
                self.base = self.base + "_off"

            # if s_opts.dmin != 0.5:  # non-default s_opts.dmin
            if abs(s_opts.dmin - 0.5) > TINY:  # non-default s_opts.dmin
                dm = s_opts.dmin
                if dm < 1.0:
                    dm *= 10.0
                sdm = "{:<5}".format(dm).strip().rstrip("0")
                if sdm[-1:] == ".":
                    sdm = sdm[:-1]
                self.base = self.base + "_dm" + sdm + "A"

            # if s_opts.slv_buff != 1.0:  # non-default s_opts.abs_slv_buff
            #    sb = s_opts.slv_buff * 10.0
            if (
                abs(s_opts.abs_slv_buff - 1.0) > TINY
            ):  # non-default s_opts.abs_slv_buff
                sb = s_opts.abs_slv_buff * 10.0
                sbf = "{:<5}".format(sb).strip().rstrip("0")
                if sbf[-1:] == ".":
                    sbf = sbf[:-1]
                self.base = self.base + "_sb" + sbf + "A"

            # MS: add 'CONFIG_' to beginning of output file name if for DL_POLY/DL_MESO (don't use extension in filename)
            if self.ext == SDLP or self.ext == SDLM:
                if self.base[:6] != "CONFIG":
                    self.base = "CONFIG_" + str(self.base)
                fout = str(self.base)
            else:
                fout = str(self.base + self.ext)
                if len(self.ext) < 1:
                    self.ext = fout[-4:]
                    if "." not in self.ext:
                        self.ext = ""

            logger.info(f"base name = '{self.base}' => '{fout}' (fout) ...")

            if self.file != self.base + self.ext:
                # if self.file != 'config_out.gro':
                #     logger.info(f"user-provided output file name = '{self.file}'")
                # else:
                # MS: omit file extension if .dlp or .dlm is selected and add 'CONFIG_' to beginning instead
                if self.ext == SDLP or self.ext == SDLM:
                    self.file = self.base
                else:
                    self.file = self.base + self.ext
                logger.info(f"input-based output file name = '{self.file}'")


class Options:
    """A container for other *Options classes"""

    def __init__(
        self,
        shape: Union[None, ShapeOptions] = None,
        mol: Union[None, MoleculeOptions] = None,
        inp: Union[None, InputOptions] = None,
        out: Union[None, OutputOptions] = None,
    ) -> None:
        self.shape = ShapeOptions() if shape is None else shape
        self.molecule = MoleculeOptions() if mol is None else mol
        self.input = InputOptions() if inp is None else inp
        self.output = OutputOptions() if out is None else out

    def validate(self):
        self.input.validate(self.shape)
        self.output.validate()
        self.molecule.validate(self.shape)
        


class OptionsSerDes:
    """Serialize and deserialize options objects"""

    @staticmethod
    def _serialize(
        shape_options: ShapeOptions,
        input_options: InputOptions,
        output_options: OutputOptions,
        mol_options: MoleculeOptions,
    ) -> Dict[str, Any]:
        """Serialize options objects

        Parameters
        ----------
        shape_options : ShapeOptions
            shape options
        input_options : InputOptions
            input options
        output_options : OutputOptions
            output options
        mol_options : MoleculeOptions
            molecule options

        Returns
        -------
        Dict
            Serealized data from options objects
        """
        return {
            sdk.INPUT: {
                sdk.Input.PATH: input_options.path,
                sdk.Input.FILE: input_options.file,
                sdk.Input.BASE: input_options.base,
                sdk.Input.EXT: input_options.ext,
                sdk.Input.BOX: input_options.box,
                sdk.Input.IS_BASE: input_options.is_base,
            },
            sdk.OUTPUT: {
                sdk.Output.PATH: output_options.path,
                sdk.Output.FILE: output_options.file,
                sdk.Output.BASE: output_options.base,
                sdk.Output.EXT: output_options.ext,
                sdk.Output.IS_BASE: output_options.is_base,
            },
            sdk.MOLECULE: {
                sdk.Molecule.RESNM: mol_options.resnm,
                sdk.Molecule.NAMES: mol_options.names,
                sdk.Molecule.MINT: mol_options.mint,
                sdk.Molecule.MEXT: mol_options.mext,
                sdk.Molecule.FRACS: mol_options.fracs,
                sdk.Molecule.MOLIDS: mol_options.molids,
                sdk.Molecule.MOLID: mol_options.molid,
                sdk.Molecule.NPICK: mol_options.npick,
            },
            sdk.SHAPE: {
                sdk.Shape.TYPE: str(shape_options.type).lower(),
                sdk.Shape.CAVR: shape_options.cavr,
                sdk.Shape.LRING: shape_options.lring,
                sdk.Shape.TURNS: shape_options.turns,
                sdk.Shape.NMOLS: shape_options.nmols,
                sdk.Shape.LAYERS: list(map(int, shape_options.layers)),
                sdk.Shape.NSTEP: shape_options.nstep,
                sdk.Shape.FILL: shape_options.fill.name.lower(),
                sdk.Shape.ORIGIN: shape_options.origin.name.lower(),
                sdk.Shape.OFFSET: shape_options.offset,
            },
            sdk.ANGLE: {
                sdk.Angle.ALPHA: shape_options.alpha,
                sdk.Angle.THETA: shape_options.theta,
            },
            sdk.MEMBRANE: {
                sdk.Membrane.NSIDE: shape_options.nside,
                sdk.Membrane.ZSEP: int(shape_options.zsep),
            },
            sdk.OTHER: {
                sdk.Other.MIN_DIST: shape_options.dmin,
                sdk.Other.SLV_BUFF: shape_options.slv_buff,
                sdk.Other.NLATT: shape_options.nlatx
                if (
                    shape_options.nlatx
                    == shape_options.nlaty
                    == shape_options.nlatz
                )
                else Defaults.Other.NLATT,
                sdk.Other.NLATX: shape_options.nlatx,
                sdk.Other.NLATY: shape_options.nlaty,
                sdk.Other.NLATZ: shape_options.nlatz,
                sdk.Other.LDPD: shape_options.ldpd,
            },
            sdk.FLAGS: {
                sdk.Flags.FXZ: shape_options.fxz,
                sdk.Flags.REV: shape_options.rev,
                sdk.Flags.PIN: shape_options.pin,
                sdk.Flags.WAV: shape_options.wav,
                sdk.Flags.ALIGNZ: shape_options.alignz,
                sdk.Flags.SMILES: input_options.smiles,
                sdk.Flags.INPBOX: shape_options.inpbox,
                sdk.Flags.RANDOM: shape_options.random,
            },
            sdk.DENSITY: {sdk.Density.NAMES: shape_options.density_names},
        }

    @classmethod
    def dump_validated_yaml(
        cls,
        opts: Options,
        file_name: str = VALIDATED_OPTIONS_FILE_NAME,
    ) -> None:
        """Serialize and dump into a yaml file options objects data

        Parameters
        ----------
        shape_options : ShapeOptions
            shape options
        input_options : InputOptions
            input options
        output_options : OutputOptions
            output options
        mol_options : MoleculeOptions
            molecule options
        file_name : str, optional
            yaml file name, by default VALIDATED_OPTIONS_FILE_NAME
        """
        options = cls._serialize(
            opts.shape, opts.input, opts.output, opts.molecule
        )

        if os.path.isfile(file_name):
            logger.warning(f"dump Yaml file {file_name} exists, overwriting!")

        with open(file_name, "w", encoding="utf-8") as fstream:
            yaml.dump(options, fstream, default_flow_style=False)

    @classmethod
    def _deserialize(
        cls,
        options: Dict[str, Any],
    ) -> Options:
        """Deserialize a dict into different options objects

        Parameters
        ----------
        options : Dict
            a dict with data for options that corresponds to the yaml structure

        Returns
        -------
        Options
            a container for options objects
        """
        input = options.get(sdk.INPUT, {})
        input_options = InputOptions(
            path=input.get(sdk.Input.PATH),
            file=input.get(sdk.Input.FILE),
            base=input.get(sdk.Input.BASE),
            ext=input.get(sdk.Input.EXT),
            box=input.get(sdk.Input.BOX),
            is_base=input.get(sdk.Input.IS_BASE),
        )

        output = options.get(sdk.OUTPUT, {})
        output_options = OutputOptions()
        output_options.path = output.get(sdk.Input.PATH)
        output_options.file = output.get(sdk.Input.FILE)
        output_options.base = output.get(sdk.Input.BASE)
        output_options.ext = output.get(sdk.Input.EXT)
        output_options.is_base = output.get(sdk.Input.IS_BASE)

        molecule: Dict[str, Any] = options.get(sdk.MOLECULE, {})
        mol_options = MoleculeOptions()
        mol_options.names = molecule.get(
            sdk.Molecule.NAMES, [Defaults.Molecule.RESNM]
        )
        mol_options.mint = molecule.get(
            sdk.Molecule.MINT, Defaults.Molecule.MINT
        )
        mol_options.mext = molecule.get(
            sdk.Molecule.MEXT, Defaults.Molecule.MEXT
        )
        mol_options.fracs = molecule.get(
            sdk.Molecule.FRACS, Defaults.Molecule.FRACS
        )
        mol_options.molids = molecule.get(
            sdk.Molecule.MOLIDS, [Defaults.Molecule.MOLID]
        )
        mol_options.npick = molecule.get(
            sdk.Molecule.NPICK, Defaults.Molecule.NPICK
        )

        shape_options = ShapeOptions()
        shape = options.get(sdk.SHAPE, {})
        if shape.get(sdk.Shape.TYPE):
            shape_options.type = ShapeType(shape.get(sdk.Shape.TYPE))
        shape_options.cavr = shape.get(sdk.Shape.CAVR, Defaults.Shape.CAVR)
        shape_options.turns = shape.get(sdk.Shape.TURNS, Defaults.Shape.TURNS)
        layers = shape.get(sdk.Shape.LAYERS, Defaults.Shape.LAYERS)
        layers[1] = float(layers[1])
        layers[2] = float(layers[2])
        shape_options.layers = layers
        if shape.get(sdk.Shape.FILL):
            shape_options.fill = Fill[shape.get(sdk.Shape.FILL).upper()]
        if shape.get(sdk.Shape.ORIGIN):
            shape_options.origin = ShapeOrigin[
                shape.get(sdk.Shape.ORIGIN).upper()
            ]
        shape_options.offset = shape.get(
            sdk.Shape.OFFSET, Defaults.Shape.OFFSET
        )

        angle = options.get(sdk.ANGLE, {})
        shape_options.alpha = angle.get(sdk.Angle.ALPHA, Defaults.Angle.ALPHA)
        shape_options.theta = angle.get(sdk.Angle.THETA, Defaults.Angle.THETA)

        membrane = options.get(sdk.MEMBRANE, {})
        shape_options.nside = membrane.get(
            sdk.Membrane.NSIDE, Defaults.Membrane.NSIDE
        )
        shape_options.zsep = float(
            membrane.get(sdk.Membrane.ZSEP, Defaults.Membrane.ZSEP)
        )

        other = options.get(sdk.OTHER, {})
        shape_options.dmin = other.get(
            sdk.Other.MIN_DIST, Defaults.Other.MIN_DIST
        )
        shape_options.slv_buff = other.get(
            sdk.Other.SLV_BUFF, Defaults.Other.SLV_BUFF
        )
        if (nl := other.get(sdk.Other.NLATT, Defaults.Other.NLATT)) > 0:
            shape_options.nlatx = nl
            shape_options.nlaty = nl
            shape_options.nlatz = nl
        else:
            shape_options.nlatx = other.get(
                sdk.Other.NLATX, Defaults.Other.NLATX
            )
            shape_options.nlaty = other.get(
                sdk.Other.NLATY, Defaults.Other.NLATY
            )
            shape_options.nlatz = other.get(
                sdk.Other.NLATZ, Defaults.Other.NLATZ
            )
        shape_options.ldpd = other.get(sdk.Other.LDPD, Defaults.Other.LDPD)

        flags = options.get(sdk.FLAGS, {})
        shape_options.fxz = flags.get(sdk.Flags.FXZ, Defaults.Flags.FXZ)
        shape_options.rev = flags.get(sdk.Flags.REV, Defaults.Flags.REV)
        shape_options.wav = flags.get(sdk.Flags.WAV, Defaults.Flags.WAV)
        shape_options.alignz = flags.get(
            sdk.Flags.ALIGNZ, Defaults.Flags.ALIGNZ
        )
        input_options.smiles = flags.get(
            sdk.Flags.SMILES, Defaults.Flags.SMILES
        )
        shape_options.inpbox = flags.get(
            sdk.Flags.INPBOX, Defaults.Flags.INPBOX
        )
        shape_options.random = flags.get(
            sdk.Flags.RANDOM, Defaults.Flags.RANDOM
        )

        density = options.get(sdk.DENSITY, {})

        shape_options.density_names = density.get(
            sdk.Density.NAMES, Defaults.Density.NAMES
        )

        return Options(
            shape_options, mol_options, input_options, output_options
        )

    @classmethod
    def read_validated_yaml(
        cls, file_name: str = VALIDATED_OPTIONS_FILE_NAME
    ) -> Options:
        """Create options objects from a yaml file data

        Parameters
        ----------
        file_name : str, optional
            yaml file name, by default VALIDATED_OPTIONS_FILE_NAME

        Returns
        -------
        Options
            A container for options objects
        """
        with open(file_name, "r") as fstream:
            saved_options = yaml.safe_load(fstream)
        return cls._deserialize(saved_options)
