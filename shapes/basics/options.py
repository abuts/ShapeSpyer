"""
.. module:: options
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: module contains classes for handling user-specified options.

.. moduleauthor:: Dr Ales Kutsepau <ales.kutsepau[@]dtu.dk>

Storing options used for shapes generation.

The module contains `*Options` classes (such as `ShapeOptions`, `InputOptions`,
etc.) that contain user input for generation. Each property validates its own
value inside its setter (raising `ValueError` on invalid input). Some setters
also derive related attributes (e.g. setting `nmols` recomputes `rmin`).

Cross-attribute consistency is established once, at assembly time, by the
consumers that populate the options in dependency order:
`shapes.basics.input.InputParser.parseCLI`, `OptionsSerDes.deserialize`, and the
`shapes.project` package. There is no automatic re-validation cascade between
attributes - callers are responsible for assigning attributes in an order where
each prime attribute is set before the attributes that depend on it.

Notes
-----
`Options` is a container for all other `*Options` classes.

`OptionsSerDes` is used to read and write `*Options` from/to a yaml file.

.. testsetup:: *

   from shapes.basics.options import Options, OptionsSerDes

Example
-------
>>> opts = Options()

Creates an `*Options` container with default options values.

>>> opts = OptionsSerDes.read_validated_yaml()

Creates an `*Options` container with values specified in a yaml file.
"""

# This software is provided under The Modified BSD-3-Clause License
# (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root
# directory of the library.

import logging
import os
from enum import Enum
from typing import Any

import numpy as np
import yaml

from shapes.basics.defaults import (
    CONFIG_BASE,
    FIELD_BASE,
    INPUT_EXTENSIONS,
    OUTPUT_EXTENSIONS,
    SDLM,
    SDLP,
    SGRO,
    SPDB,
    SSML,
    SXYZ,
    VALIDATED_OPTIONS_FILE_NAME,
    Defaults,
    Fill,
    Origin,
)
from shapes.basics.defaults import SerDesKeys as Keys
from shapes.basics.globals import TINY

logger = logging.getLogger("__main__")


class Layers:
    """Contains properties for multi-layered structures generation.

    This class is intended as a transitioning point between a list-version
    of shape.layers property and more complicated layer creation logic.

    Attributes
    ----------
    quantity: int
        The amount of layers to generate for the Vesicle shape.
    dmin_scaling: float
        A coefficient for the scaling factor for the dmin shape property.
    rmin_scaling: float
        A coefficient for the scaling factor for the rmin shape property.
    """

    def __init__(self, *args: float) -> None:
        """Initializes attributes of the instance.

        Takes in a list of values, of which up to 3 are used for the layers
        definition: quantity, dmin_scaling and rmin_scaling. If any are
        missing, the default values are used. Any values after the first 3 are
        ignored.

        Raises
        ------
        ValueError
            If any of the first 3 provided values are negative.
        """
        vals: list[float] = Defaults.Shape.LAYERS.copy()
        for idx, arg in enumerate(args):
            if idx > 0:
                if float(arg) < 0.0 and abs(float(arg) + 1.0) > TINY:
                    err_msg = "Layers cannot have negative input"
                    raise ValueError(err_msg)
                else:
                    logger.info(f"NOTE: Initial Layers[{idx}] (scale) -> {float(arg)}")
                    vals[idx] = float(arg)
                    if idx == 2:
                        break
            else:
                logger.info(f"NOTE: Initial Layers[{idx}] (count) -> {int(arg)}")
                vals[idx] = int(arg)

        self.quantity: int = int(vals[0])
        self.dmin_scaling: float = float(vals[1])
        self.rmin_scaling: float = float(vals[2])

    def __eq__(self, other: object) -> bool:
        """Compares the instances of the `Layers` class.

        Parameters
        ----------
        other : object
            An instance of another class.

        Returns
        -------
        bool
            True if the other instance is `Layers` and its attributes are equal.
        """
        if not isinstance(other, Layers):
            return False
        else:
            return (
                self.quantity == other.quantity
                and self.dmin_scaling == other.dmin_scaling
                and self.rmin_scaling == other.rmin_scaling
            )

    def __hash__(self) -> int:
        """Hashing method override."""
        return hash((self.quantity, self.dmin_scaling, self.rmin_scaling))

    def __repr__(self) -> str:
        return f"[{self.quantity}, {self.dmin_scaling}, {self.rmin_scaling}]"

    @property
    def as_list(self) -> list[float | int]:
        """Provides `Layers` attributes as a list for compatibility.

        Returns
        -------
        List[int | float]
            Quantity, dmin_scaling and rmin_scaling.
        """
        return [self.quantity, self.dmin_scaling, self.rmin_scaling]


class ShapeType(Enum):
    """Dedicated for shape attributes checks based on the shape type.

    Attributes
    ----------
    name : str
        Name of the shape type.
    value : int
        Numerical value of the shape type.
    is_ball : bool
        Is shape type `ball` or `balp`.
    is_vesicle : bool
        Is shape type `ves` or `vesp`.
    can_have_fracs : bool
        Is shape type not `smiles`, `mix`, `lcub`, `lbcc`, `lfcc`, `lhcp`, `bilayer`, `monolayer`.
    is_spherical : bool
        Is shape type `ball`, `balp`, `ves` or `vesp`.
    is_partially_spherical : bool
        Is shape type `ball`, `balp`, `ves`, `vesp`, `ring` or `rod`.
    is_bilayer : bool
        Is shape type `bilayer`.
    is_monolayer : bool
        Is shape type `monolayer`.
    is_lattice : bool
        Is shape type `lcub`, `lbcc`, `lfcc` or `lhcp`.
    is_backboned : bool
        Is shape type not in {{`lcub`, `lbcc`, `lfcc`, `lhcp` or `mix`}}.
    is_waves : bool
        Is shape type `waves`.
    is_rod : bool
        Is shape type `rod`.
    is_ring : bool
        Is shape type `ring`.
    is_dbell : bool
        Is shape type `dbell`.
    is_blebs : bool
        Is shape type `blebs`.
    ishape : bool
        Numeric value for the shape type.
    """

    SMILES = 0
    RING = 1
    ROD = 2
    BALL = 3
    BALP = -3
    VES = 5
    VESP = -5
    LCUB = 6
    LBCC = -6
    LFCC = 7
    LHCP = -7
    WAVES = -2
    BILAYER = 8
    MONOLAYER = -8
    MIX = 4
    BLEBS = 9
    DBELL = -9

    def __eq__(self, other: object) -> bool:
        """Compares the instances of the `ShapeType` class.

        Parameters
        ----------
        other : object
            Instance of another class.

        Returns
        -------
        bool
            True off the other instance is `ShapeType` and their `name`
            attributes are equal.
        """
        if other is None:
            return False
        if not isinstance(other, type(self)):
            return False
        return self.name == other.name

    def __hash__(self) -> int:
        """Hashing method override."""
        return hash(str(self.name) + str(self.value))

    def __str__(self) -> str:
        """String method override."""
        return self.name.lower()

    @property
    def is_smiles(self) -> bool:
        """Check if the shape type is `ball` or `balp`.

        Returns
        -------
        bool
            Is shape type `smiles`.
        """
        return self.name == "SMILES"

    @property
    def is_ball(self) -> bool:
        """Check if the shape type is `ball` or `balp`.

        Returns
        -------
        bool
            Is shape type `ball` or `balp`.
        """
        return self.name in {"BALL", "BALP"}

    @property
    def is_vesicle(self) -> bool:
        """Check if the shape type is `ves` or `vesp`.

        Returns
        -------
        bool
            Is shape type `ves` or `vesp`.
        """
        return self.name in {"VES", "VESP"}

    @property
    def can_have_fracs(self) -> bool:
        """Check if the shape type may have fracs.

        Returns
        -------
        bool
            Is shape type not `mix`, `lat`, `lat2`, `lat3`,
            `bilayer` or `monolayer`.
        """
        return self.name not in {"SMILES", "MIX", "LCUB", "LBCC", "LFCC", "LHCP"}

    @property
    def is_spherical(self) -> bool:
        """Check if the shape type is `ball`, `balp`, `ves` or `vesp`.

        Returns
        -------
        bool
            Is shape type `ball`, `balp`, `ves` or `vesp`.
        """
        return self.is_ball or self.is_vesicle

    @property
    def is_partially_spherical(self) -> bool:
        """Check if the shape type is spherical or uses rings.

        Returns
        -------
        bool
            Is shape type `ball`, `balp`, `ves`, `vesp`, `ring` or `rod`.
        """
        return self.is_spherical or self.name in {"RING", "ROD"}

    @property
    def is_bilayer(self) -> bool:
        """Check if the shape type is `bilayer`.

        Returns
        -------
        bool
            Is shape type `bilayer`.
        """
        return self.name == "BILAYER"

    @property
    def is_monolayer(self) -> bool:
        """Check if the shape type is `monolayer`.

        Returns
        -------
        bool
            Is shape type `monolayer`.
        """
        return self.name == "MONOLAYER"

    @property
    def is_lattice(self) -> bool:
        """Check if the shape type is `lcub`, `lbcc`, `lfcc` or `lhcp`.

        Returns
        -------
        bool
            Is shape type `lcub`, `lbcc`, `lfcc` or `lhcp`.
        """
        return self.name in {"LCUB", "LBCC", "LFCC", "LHCP"}

    @property
    def is_backboned(self) -> bool:
        """Check if the shape type is not `lcub`, `lbcc`, `lfcc`, `lhcp` or `mix`.

        Returns
        -------
        bool
            Is shape type not in {{`lcub`, `lbcc`, `lfcc`, `lhcp` or `mix`}}.
        """
        return not (self.name == "MIX" or self.is_lattice)

    @property
    def is_waves(self) -> bool:
        """Check if the shape type is `waves`.

        Returns
        -------
        bool
            Is shape type `waves`.
        """
        return self.name == "WAVES"

    @property
    def is_rod(self) -> bool:
        """Check if the shape type is `rod`.

        Returns
        -------
        bool
            Is shape type `rod`.
        """
        return self.name == "ROD"

    @property
    def is_ring(self) -> bool:
        """Check if the shape type is `ring`.

        Returns
        -------
        bool
            Is shape type `ring`.
        """
        return self.name == "RING"

    @property
    def is_dbell(self) -> bool:
        """Check if the shape type is `dbell`.

        Returns
        -------
        bool
            Is shape type `dbell`.
        """
        return self.name == "DBELL"

    @property
    def is_blebs(self) -> bool:
        """Check if the shape type is `blebs`.

        Returns
        -------
        bool
            Is shape type `blebs`.
        """
        return self.name == "BLEBS"

    @property
    def ishape(self) -> int:
        """Numerical value of the shape type.

        Used for backwards compatibility.

        Returns
        -------
        int
            Numerical value of the shape type.
        """

        return self.value


class ShapeOptions:
    """Container for options related to the shape generation.

    Attributes
    ----------
    MINIMUM_NMOLS : int
        The lower bound of the number of molecules for the fibo fill.
    MINIMUM_LRING : int
        The lower bound of the number of molecules for the rings fill.
    type : ShapeType
        Geometrical shape type to create.
    dmin : float
        Minimum distance between 'bone' atoms in the generated structure.
    rmin : float
        Radius of internal cavity in the centre of the generated structure.
    fill : Fill
        Type of molecules' placement for filling in the shape.
    nmols : int
        Number of molecules in the (inner) ball for 'ball' or 'ves' structures.
    lring : int
        Number of molecules in the largest ring within the output structure.
    layers : Layers
        Number of (mono-)layers in the output 'ves' structure and scaling
        factors for dmin and layer radii.
    turns : int
        Number of full turns in a 'rod', i.e. stack of rings, or a band spiral
    offset : list
        Offset (shift) for the structure's origin.
    slv_buff : float
        Solvation buffer size around the generated structure.
    ldpd : float
        DPD length scale of input/output configuration files in nm; only needed
        for DL_MESO.
    density_names : list[str]
        A list of molecule names to pick up from input {ALL/ANY/SDS,CTAB/etc}.
    dens_range : list[float]
        A list of radii to pick up for the density workflow.
    """

    MINIMUM_NMOLS = 10
    MINIMUM_LRING = 3

    def __init__(self) -> None:
        """Constructor method"""
        self._stype: ShapeType = ShapeType[Defaults.Shape.STYPE]
        self._dmin: list[float] = [Defaults.Shape.DMIN]
        self._fill: Fill = Defaults.Shape.FILL
        self._layers: Layers = Layers()
        self._rmin: list[float] = [Defaults.Shape.RMIN]
        self._turns: int = Defaults.Shape.TURNS
        self._nmols: list[int] = [Defaults.Shape.NMOLS]

    def __eq__(self, other: object) -> bool:
        """Compares the instances of the `ShapeOptions` class.

        Parameters
        ----------
        other : object
            An instance of another class.

        Returns
        -------
        bool
            True if the other instance is `ShapeOptions` and their attributes
            are equal.
        """
        if not isinstance(other, ShapeOptions):
            return False
        return (
            self.stype == other.stype
            and self.dmin_list == other.dmin_list
            and self.fill == other.fill
            and self.layers == other.layers
            and self.rmin_list == other.rmin_list
            and self.turns == other.turns
            and self.nmols == other.nmols
        )

    def __hash__(self) -> int:
        """Hashing method override."""
        return hash((
            self.stype,
            tuple(self.dmin_list) if isinstance(self.dmin_list, list) else self.dmin_list,
            self.fill,
            tuple(self.layers) if isinstance(self.layers, list) else self.layers,
            tuple(self.rmin_list) if isinstance(self.rmin_list, list) else self.rmin_list,
            self.turns,
            tuple(self.nmols) if isinstance(self.nmols, list) else self.nmols,
        ))

    @property
    def stype(self) -> ShapeType:
        """Shape type property.

        Returns
        -------
        ShapeType
            ShapeType instance.
        """
        return self._stype

    @stype.setter
    def stype(self, value: ShapeType | str) -> None:
        """Shape type property setter.

        Geometrical shape to create such as
        {ring*/rod/ball/ves/lat/lat2/lat3/smiles/dens}

        Parameters
        ----------
        value : ShapeType | str
            New ShapeType instance.
        """
        if isinstance(value, str):
            value = ShapeType[value.upper()]
        self._stype = value

    @property
    def dmin(self) -> float:
        """Minimum distance between 'bone' atoms in the generated structure.

        Returns
        -------
        float
            Minimum distance between 'bone' atoms in the generated structure.
        """
        return self._dmin[0]

    @dmin.setter
    def dmin(self, value: float | list[float] | tuple[float, ...]) -> None:
        """Setter for the minimum distance between 'bone' atoms.

        Resets to 0.7 if shape is waves.

        Parameters
        ----------
        value : float
            Minimum distance between 'bone' atoms in the generated structure.
        """

        if isinstance(value, (list, tuple)):
            self._dmin = list(value)
            first_value = value[0]
        elif self.stype.is_waves:
            first_value = 0.7
        else:
            first_value = value

        if self._dmin[0] != first_value:
            self._dmin[0] = first_value

    @property
    def dmin_list(self) -> list[float]:
        return self._dmin[:]

    def dmin_item(self, i: int = 0) -> float:
        # AK: properties cannot have parameters, has to be a method. Not used anywhere
        if -1 < i < len(self._dmin):
            return self._dmin[i]
        else:
            err_msg = f"Dmin index out of range: {i} / {len(self._dmin)}"
            raise IndexError(err_msg)

    @property
    def rmin(self) -> float:
        """Radius of internal cavity in the centre of the generated structure.

        Returns
        -------
        float
            Radius of internal cavity in the centre of the generated structure.
        """
        return self._rmin[0]

    @property
    def rmin_list(self) -> list[float]:
        return self._rmin[:]

    def rmin_item(self, i: int = 0) -> float:
        # AK: properties cannot have parameters, has to be a method. Not used anywhere.
        if -1 < i < len(self._rmin):
            return self._rmin[i]
        else:
            err_msg = f"Rmin index out of range: {i} / {len(self._rmin)}"
            raise IndexError(err_msg)

    @rmin.setter
    def rmin(self, value: float | list[float] | tuple[float, ...]) -> None:
        """Setter for the radius of internal cavity.

        The cavity is in the centre of the generated structure. Can't be less
        than ``dmin`` for FIBO fill and 0.5``dmin`` for
        RINGS/RINGS0 fill. ``Lring`` and ``nmols`` properties are calculated
        based on this value.

        Parameters
        ----------
        value : float | list[float] | tuple[float, ...]
            The radius of internal cavity in the centre of the generated
            structure.
        """
        if isinstance(value, (list, tuple)):
            first_value = value[0]
        else:
            first_value = value

        if self.fill is Fill.FIBO and first_value < self.dmin:
            first_value = self.dmin
            logger.info(
                f"WARNING: Input cavity radius {self.rmin} < dmin {self.dmin} nm "
                f"for fill FIBO - reset to dmin!"
            )
        elif (
            self.fill is Fill.RINGS or self.fill is Fill.RINGS0
        ) and first_value < 0.5 * self.dmin:
            first_value = 0.5 * self.dmin
            logger.info(
                f"Input cavity radius {self.rmin} < 0.5 dmin = {self.dmin} nm "
                "for RINGS / RINGS0 Fill - reset to 0.5*dmin!"
            )

        if isinstance(value, (list, tuple)):
            self._rmin = list(value[:])
        if self._rmin[0] != first_value:
            self._rmin[0] = first_value

    @property
    def fill(self) -> Fill:
        """Type of molecules' placement for filling in the ``type``.

        One of the following: {rings*/area/fibo/mesh}.

        Returns
        -------
        Fill
            Type of molecules' placement for filling in the ``type``.
        """
        return self._fill

    @fill.setter
    def fill(self, value: str | Fill) -> None:
        """Type of molecules' placement for filling in the shape.

        One of the following: {rings*/area/fibo/mesh}.

        Parameters
        ----------
        value : str | Fill
            Fill instance or a corresponding name.

        Raises
        ------
        ValueError
            Raises exception if the shape is specified to be a vesicle or a
            ball, but the fill value to set is not fibo or rings*.
        """
        if isinstance(value, str):
            value = Fill[value.upper()]
        if self.stype.is_spherical and value not in {Fill.RINGS, Fill.RINGS0, Fill.FIBO}:
            err_msg = f"Unsupported option '--fill={value}'."
            raise ValueError(err_msg)
        if value != self._fill:
            self._fill = value

    @property
    def nmols(self) -> int:
        """Number of molecules in the inner layer for 'ball' or 'ves' structures.
        Can only be used with self._fill=`FIBO`, defaults to 0 otherwise.

        Returns
        -------
        int
            Number of molecules in the inner ball for 'ball' or 'ves' structures.
        """
        # if self.fill is not Fill.FIBO:
        #     return Defaults.Shape.NMOLS
        #     #return 0
        # return int(TINY + 3.04 * np.pi * self.rmin**2 / self.dmin**2)

        # AB: Upon promoting self._nmols to a list, the logic of this getter
        # AB: should be similar to that of self._dmin and self._rmin so that
        # AB: the number of molecules in each layer can be set explicitly.

        if self.fill is not Fill.FIBO or self.stype.is_waves:
            return Defaults.Shape.NMOLS
        elif len(self._nmols) < 2 and self._nmols[0] < self.MINIMUM_NMOLS:
            self._nmols = [int(TINY + 3.04 * np.pi * self.rmin**2 / self.dmin**2)]
            # return int(TINY + 3.04 * np.pi * self.rmin**2 / self.dmin**2)
        return self._nmols[0]

    @property
    def nmols_list(self) -> list[int]:
        """Number of molecules packed in the layers for 'ball' or 'ves' structures.
        Can only be used with self._fill=`FIBO`, defaults to 0 otherwise.

        Returns
        -------
        list[int]
            Number of molecules in each layer for 'ball' or 'ves' structures.
        """
        return self._nmols[:]

    def nmols_item(self, i: int = 0) -> float:
        # AK: properties cannot have parameters, has to be a method. Not used anywhere.
        if -1 < i < len(self._nmols):
            return self._nmols[i]
        else:
            err_msg = f"Nmols index out of range: {i} / {len(self._nmols)}"
            raise IndexError(err_msg)

    @nmols.setter
    def nmols(self, value: int | list[int] | tuple[int, ...]) -> None:
        """Setter for the number of molecules in each layer for `ball` or `ves` shapes.

        Parameters
        ----------
        value : int | list[int] | tuple[int, ...]
            Number of molecules in each layer.

        Raises
        ------
        ValueError
            If fill mode, shape type, or per-layer molecule count is invalid.
        """

        if self.fill is not Fill.FIBO:
            err_msg = "Nmols cannot be set for Fill values other than FIBO."
            raise ValueError(err_msg)

        if not self.stype.is_partially_spherical:
            err_msg = "Nmols can only be set for a spherical or a partially spherical shape."
            raise ValueError(err_msg)

        if isinstance(value, (list, tuple)):
            if len(value) != len(self._rmin):
                err_msg = (
                    f"Length of nmols list should be {len(self._rmin)} to match the number "
                    f"of layers due to [Rmin]."
                )
                raise ValueError(err_msg)
            first_value = value[0]
            new_nmols = []
            new_dmin = []
            for idx, val in enumerate(value):
                if val < self.MINIMUM_NMOLS:
                    err_msg = f"Nmols cannot be less than {self.MINIMUM_NMOLS} due to constraints!"
                    raise ValueError(err_msg)
                else:
                    new_nmols.append(val)
                    new_dmin.append(float(np.sqrt(self._rmin[idx] ** 2 * 3.04 * np.pi / val)))
                    # AB: conversion to float prevents having scrambled numpy types in Yaml files!
            logger.info(f"NOTE: Resetting Nmols = {self.nmols_list} -> {new_nmols}")

            # AB: make sure dmin value is not less than the minimum allowed
            if new_dmin[0] >= Defaults.Shape.DMIN * 0.5:
                logger.info(f"NOTE: Resetting Dmin  = {self.dmin_list} -> {new_dmin}")
                self._dmin = new_dmin
                self._nmols = new_nmols
        elif self.stype.is_waves:
            first_value = Defaults.Shape.NMOLS
        else:
            first_value = value

        if first_value < self.MINIMUM_NMOLS:
            err_msg = (
                f"Nmols cannot be less than {self.MINIMUM_NMOLS} due to Dmin / Rmin constraints!"
            )
            raise ValueError(err_msg)

        if self._nmols[0] != first_value:
            self._nmols[0] = first_value

        # AB: conversion to float prevents having scrambled numpy types in Yaml files!
        new_rmin = float(np.sqrt(self.dmin**2 * first_value / (3.04 * np.pi)))
        logger.info(f"NOTE: Resetting Rmin  = {self.rmin_list} -> {new_rmin}")
        if abs(self.rmin - new_rmin) > TINY:
            self.rmin = new_rmin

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
        return int(0.5 + TINY + self.rmin * 2 * np.pi / self.dmin)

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
            Raised if the number specified is less than required by `dmin`/
            `rmin` (see the formula in the getter and assume `rmin` can't be
            less than `dmin`).
        ValueError
            Raised if `Fill` is not correct to use with `lring`.
        ValueError
            Raised if `Shape` is not correct to use with `lring`.
        """
        if value < self.MINIMUM_LRING:
            err_msg = (
                f"Lring cannot be less than {self.MINIMUM_LRING} due to Dmin / Rmin constraints!"
            )
            raise ValueError(err_msg)

        if self.fill is not Fill.RINGS and self.fill is not Fill.RINGS0:
            err_msg = "Lring cannot be set for Fill values other than Rings or Rings0."
            raise ValueError(err_msg)

        if not self.stype.is_partially_spherical:
            err_msg = "Lring can only be set for a spherical or a partially spherical shape."
            raise ValueError(err_msg)

        new_rmin = self.dmin * value / (2 * np.pi)
        if self.rmin != new_rmin:
            self.rmin = new_rmin

    @property
    def layers(self) -> Layers:
        """A set of parameters to create a layered structure.

        A number of (mono-)layers in the output `ves` structure and scaling
        factors for `dmin` and `layer radii`.

        Returns
        -------
        Layers
            An instance with the number of (mono-)layers in the output `ves`
            structure and scaling factors for dmin and layer radii {1*}.
        """
        return self._layers

    @layers.setter
    def layers(self, value: Layers | int | list[float | int]) -> None:
        """Setter for the parameters to create a layered structure.

        A number of (mono-)`layer`s in the output `ves` structure and scaling
        factors for `dmin` and `layer` radii {1*}.

        Parameters
        ----------
        value : Layers | int | list[float | int]
            int to set only the number of `layer`s, iterable to set possibly
            other values in the following order: number of `layer`s, scaling
            factor for `dmin`, scaling factor for `rmin`.

        Raises
        ------
        ValueError
            Raised if int input is negative.
        ValueError
            Raised if iterable input has negative values.
        """
        if isinstance(value, int):
            new_layers = Layers(value)
        elif isinstance(value, list):
            new_layers = Layers(*value)
        else:
            new_layers: Layers = value

        self._layers = new_layers

        if self.stype.is_lattice:
            return

        lnmol = len(self._nmols)
        ldmin = len(self._dmin)
        lrmin = len(self._rmin)

        llnum = max(lnmol, ldmin, lrmin, new_layers.quantity)

        # AB: Number of layers is set to the maximum initially (derived from the input lists)
        # AB: NOTE: number of entries in fractions list need to be checked separately!
        if new_layers.quantity != llnum:
            new_layers.quantity = llnum
            logger.warning(
                f"NOTE: Resetting Layers -> {new_layers.as_list} "
                f"(due to Nmols, Dmin or Rmin given explicitly)"
            )

        # AB: Correcting the number of layers based on the shape type.
        if new_layers.quantity > 1 and not (
            self.stype.is_vesicle
            or self.stype.is_ball
            or self.stype.is_bilayer
            or self.stype.is_monolayer
        ):
            new_layers.quantity = 1
            logger.warning(
                f"NOTE: Resetting Layers -> {new_layers.as_list} "
                f"(due to shape type {self.stype})"
            )
        elif new_layers.quantity < 2 and (
            self.stype.is_vesicle or self.stype.is_bilayer or self.stype.is_monolayer
        ):
            new_layers.quantity = 2
            logger.warning(
                f"NOTE: Resetting Layers -> {new_layers.as_list} "
                f"(due to shape type {self.stype})"
            )

        # AB: Now check if all the numbers (derived from the input lists) are still consistent

        llnum = new_layers.quantity

        if llnum != lnmol > 1:
            err_msg = (
                f"Number of Nmols values {self._nmols} does not match "
                f"layers = {new_layers.as_list}"
            )
            raise ValueError(err_msg)

        if llnum != ldmin > 1:
            err_msg = (
                f"Number of Dmin values {self._dmin} does not match layers = {new_layers.as_list}"
            )
            raise ValueError(err_msg)

        if llnum != lrmin > 1:
            err_msg = (
                f"Number of Rmin values {self._rmin} does not match layers = {new_layers.as_list}"
            )
            raise ValueError(err_msg)

        # AB: Finally, reset the scaling factors if necessary
        # Warn only when a real scaling is dropped: 1.0 scales nothing, -1.0 is unused
        dmin_scaled = abs(abs(new_layers.dmin_scaling) - 1.0) > TINY
        rmin_scaled = abs(abs(new_layers.rmin_scaling) - 1.0) > TINY

        if lnmol == new_layers.quantity > 1:
            new_layers.dmin_scaling = -1.0
            if dmin_scaled:
                logger.warning(
                    f"NOTE: Resetting Layers -> {new_layers.as_list} "
                    f"(due to Nmols = {self._nmols} given explicitly)"
                )
        elif ldmin == new_layers.quantity > 1:
            new_layers.dmin_scaling = -1.0
            if dmin_scaled:
                logger.warning(
                    f"NOTE: Resetting Layers -> {new_layers.as_list} "
                    f"(due to Dmin = {self._dmin} given explicitly)"
                )

        if lrmin == new_layers.quantity > 1:
            new_layers.rmin_scaling = -1.0
            if rmin_scaled:
                logger.warning(
                    f"NOTE: Resetting Layers -> {new_layers.as_list} "
                    f"(due to Rmin = {self._rmin} given explicitly)"
                )

        self._layers = new_layers

    @property
    def turns(self) -> int:
        """A number of full turns in a 'rod'.

        Stack of rings, or a band spiral (>0) {0*}.

        Returns
        -------
        int
            A number of full turns in a 'rod'.
        """
        return self._turns

    @turns.setter
    def turns(self, value: int) -> None:
        """A setter for a number of full turns in a 'rod'.

        Parameters
        ----------
        value : int
            A number of full turns in a 'rod'.

        Raises
        ------
        ValueError
            If the value is less than 0.
        """
        if value < 0:
            err_msg = "Turns can't be less than 0."
            raise ValueError(err_msg)
        self._turns = value

    @property
    def dens_range(self) -> list[float]:
        if len(self._rmin) > 2:
            return self._rmin[:3]
        elif len(self._rmin) == 2:
            return [self._rmin[0], 0.0, self._rmin[1]]
        else:
            return [self._rmin[0], 0.0, 0.1]


class MoleculeOptions:
    def __init__(self, shape: ShapeOptions) -> None:
        self._shape = shape

        self.mint: list[int] = []
        self.mext: list[int] = []
        self._fracs: list[list[float]] = []
        self._norm_fracs: list[list[float]] = []
        self._cumulative_fracs: list[list[float]] = []
        self._resnames: list[str] = [Defaults.Molecule.RESNM]
        self._molids: list[int] = [Defaults.Molecule.MOLID]

    @property
    def molid(self) -> int:
        if not self.molids:
            err_msg = "molids is empty, no molid to return"
            raise RuntimeError(err_msg)
        return self.molids[0]

    @property
    def resnm(self) -> str:
        if not self.resnames:
            err_msg = "The list of names is empty, no resnm to return"
            raise RuntimeError(err_msg)
        return self.resnames[0]

    @property
    def molids(self) -> list[int]:
        return self._molids

    @molids.setter
    def molids(self, value: list[int]) -> None:
        if not self._shape.stype.is_lattice and len(self.resnames) == 0 and len(self.molids) == 0:
            err_msg = "Either molids or resnames have to be specified"
            raise ValueError(err_msg)
        self._molids = value

    @property
    def resnames(self) -> list[str]:
        return self._resnames

    @resnames.setter
    def resnames(self, value: list[str]) -> None:
        unique: list[str] = []
        for rnm in value:
            if rnm not in unique:
                unique.append(rnm)
        if unique != value:
            logger.info("Duplicate names were removed from the names input")
        self._resnames = unique

    @property
    def fracs(self) -> list[list[float]]:
        return self._fracs

    @fracs.setter
    def fracs(self, value: list[list[float]]) -> None:
        # print(f"Initial fracs -> {value} ({len(value)} sets) "
        #       f"& # layers = {self._shape.layers.quantity} "
        #       f"& # resnames = {len(self.resnames)}")

        # AB: check if the fractions list is not empty
        # AB: if the list is empty then molecules are placed cyclically, so clear stored fractions
        fracs_copy = [list(layer) for layer in value]
        if len(fracs_copy) == 0:
            self._fracs = []
            self._norm_fracs = []
            self._cumulative_fracs = []
            return

        # AB: the number of fraction sets cannot be more than 1 for a monolayer
        if self._shape.stype.is_monolayer:
            if len(fracs_copy) > 1:
                err_msg = (
                    f"Number of fraction sets {len(fracs_copy)} > 1 for monolayer "
                )
                raise ValueError(err_msg)
        else:

            # AB: ensure fraction sets match the number of layers;
            # AB: if only one set is provided, repeat it for all layers
            if len(fracs_copy) == 1 and self._shape.layers.quantity > 1:
                fracs_copy = [list(fracs_copy[0]) for _ in range(self._shape.layers.quantity)]

            # AB: check if the number of fraction sets matches the number of layers
            if len(fracs_copy) != self._shape.layers.quantity:
                err_msg = (
                    f"Number of fraction sets {len(fracs_copy)} =/= {self._shape.layers.quantity} "
                    f"number of layers (leaflets): {fracs_copy}"
                )
                raise ValueError(err_msg)

        # AB: check if the number of fractions in each layer matches total resnames
        fails = [len(layer) for layer in fracs_copy if len(layer) != len(self.resnames)]

        if len(fails) > 0:
            err_msg = (
                f"Number of fractions {fails} =/= {len(self.resnames)} number of resnames "
                f"in {len(fails)} layer set(s)!"
            )
            raise ValueError(err_msg)

        logger.info(f"Species' fractions from input = {fracs_copy}")
        self._fracs = fracs_copy

        self._norm_fracs = []
        self._cumulative_fracs = []
        for layer in self._fracs:
            if not layer:
                self._norm_fracs.append([])
                self._cumulative_fracs.append([])
                continue
            total = sum(layer)
            if total <= 0:
                err_msg = f"Layer fractions must sum to a positive value, got {layer}"
                raise ValueError(err_msg)
            layer_norm_fracs: list[float] = [frac / total for frac in layer]
            # AB: 'normalised' implies summing up to 1.0 rather than 100%
            self._norm_fracs.append(layer_norm_fracs)
            self._cumulative_fracs.append(list(np.cumsum(layer_norm_fracs)))

        logger.info(f"Species' normalised fractions = {self._norm_fracs}")
        logger.info(f"Species' cumulative fractions = {self._cumulative_fracs}")

        # AB: do not report it here, as it is reported in utils.Generator._gen_waves()
        # logger.debug(
        #     f"Number of layers to generate mol_msurf = {self.msurf} "
        #     f"{len(self.fracs)} -> {self.fracs} ..."
        # )

    @property
    def norm_fracs(self) -> list[list[float]]:
        return self._norm_fracs

    @property
    def cumulative_fracs(self) -> list[list[float]]:
        return self._cumulative_fracs

    @property
    def msurf(self) -> int:
        value = len(self.fracs)
        if value == 0:
            value = 1
        return value


class LatticeOptions:
    """An Options class for lattice attributes."""

    def __init__(self) -> None:
        self._nlatt = Defaults.Lattice.NLATT.copy()

    @property
    def nlatt(self) -> list[int]:
        """lattice numbers in X, Y, Z, i.e. number of nodes on a rectangular 3D lattice.

        Returns
        -------
        list[int]
            list of node numbers in a lattice
        """
        return self._nlatt

    @nlatt.setter
    def nlatt(self, value: list[int] | int) -> None:
        if isinstance(value, int):
            self._nlatt = [value, value, value]
        elif len(value) != 3:
            err_msg = "nlatt as list must contain exactly 3 numbers"
            raise ValueError(err_msg)
        else:
            self._nlatt = value

    @property
    def nlatx(self) -> int:
        """lattice number in X, i.e. number of nodes in X dimension on a rectangular
        3D lattice

        Returns
        -------
        int
            lattice number in X
        """
        return self._nlatt[0]

    @property
    def nlaty(self) -> int:
        """lattice number in Y, i.e. number of nodes in Y dimension on a rectangular
        3D lattice

        Returns
        -------
        int
            lattice number in Y
        """
        return self._nlatt[1]

    @property
    def nlatz(self) -> int:
        """lattice number in Z, i.e. number of nodes in Z dimension on a rectangular
        3D lattice

        Returns
        -------
        int
            lattice number in Z
        """
        return self._nlatt[2]


class MembraneOptions:
    """An Options class for membrane attributes.

    Attributes
    ----------
    nside : int
        number of molecules on the side of a bilayer/monolayer
    zsep : float
        Z distance between lipid heads
    """

    def __init__(self) -> None:
        self.nside: int = Defaults.Membrane.NSIDE
        self.zsep: float = Defaults.Membrane.ZSEP


class FlagsOptions:
    """An Options class for flags attributes.

    Attributes
    ----------
    fxz : bool
        use 'XZ-flattened' initial molecule orientation to minimise its 'spread'
        along Y axis
    rev : bool
        reverse 'internal' <-> 'external' atom indexing in each of the
        picked-up molecules
    alignz : bool
        Align initial molecule configuration along Z axis (only valid with
        'smiles' and 'latt' input for shape)
    """

    def __init__(self) -> None:
        self.fxz: bool = Defaults.Flags.FXZ
        self.rev: bool = Defaults.Flags.REV
        self.alignz: bool = Defaults.Flags.ALIGNZ


class AngleOptions:
    """An Options class for angle attributes.

    Attributes
    ----------
    alpha : float
        initial azimuth angle (in XY plane), for molecules on the 'equator'
        ring (0,...,360)
    theta : float
        initial altitude angle (w.r.t. OZ axis), for molecules on the 'equator'
        ring (0,...,180)
    """

    def __init__(self) -> None:
        self.alpha: float = Defaults.Angle.ALPHA
        self.theta: float = Defaults.Angle.THETA


class InputOptions:
    """Class dedicated to storing options for input handling"""

    def __init__(self, file_path: str | None = None) -> None:
        """Constructor method"""
        if file_path is not None:
            abs_path = os.path.abspath(file_path)
            self._path = os.path.dirname(abs_path)
            base_name = os.path.basename(abs_path)
            self._base, self._ext = os.path.splitext(base_name)
        else:
            self._ext: str = Defaults.Input.EXT
            self._base: str = Defaults.Input.BASE
            self._path: str = Defaults.Input.PATH
        self.is_cell = Defaults.Input.IS_CELL
        self.is_waves = Defaults.Input.IS_WAVES
        self.protein_files: list[str] = []
        self.protein_zshift: float = 0.0
        # add storage for json
        self.protein_placement_json: str = ""
        self.protein_lipid_ratio: float = 0.0
        self.protein_footprint: str = "circle"

    @property
    def full_path(self) -> str:
        return os.path.join(self.path, self.file)

    @property
    def path(self) -> str:
        return self._path

    @path.setter
    def path(self, value: str) -> None:
        if not os.path.isdir(value):
            err_msg = f"Directory not found: '{value}'"
            raise ValueError(err_msg)
        self._path = value

    @property
    def file(self) -> str:
        return f"{self._base}{self._ext}"

    @file.setter
    def file(self, value: str) -> None:
        if len(value) == 0:
            logger.info("Empty file name provided for InputOptions, ignored")
            return

        self.base, self.ext = os.path.splitext(value)

        logger.info(f"User-provided input file name '{self.file}'")
        if self.file[:6] != CONFIG_BASE and self.file[:5] != FIELD_BASE:
            logger.debug(f"Input file extension: '{self.ext}'")

    @property
    def base(self) -> str:
        return self._base

    @base.setter
    def base(self, value: str) -> None:
        if len(value) > 4 and value[-4:] in INPUT_EXTENSIONS:
            err_msg = (
                f"Inconsistent input for input file name base"
                f" and extension: '{value}' + '{self._ext}'"
            )
            raise ValueError(err_msg)
        self._base = value

    @property
    def ext(self) -> str:
        return self._ext

    @ext.setter
    def ext(self, value: str) -> None:
        if len(value) == 0:
            logger.info("User provided an empty extension")
            self._ext = value
            return

        if value[0] != ".":
            value = f".{value}"

        value = value.lower()

        if (value not in INPUT_EXTENSIONS) and not self.is_config and not self.is_field:
            err_msg = (
                f"Unsupported input extension: '{value}' [.xyz/.pdb/.gro; optional "
                f".dlp/.dlm for DL_POLY/DL_MESO {CONFIG_BASE}/{FIELD_BASE}]"
            )
            raise ValueError(err_msg)

        self._ext = value

    @property
    def is_smiles(self) -> bool:
        return self.ext == SSML

    @property
    def is_gro(self) -> bool:
        return self.ext == SGRO

    @property
    def is_xyz(self) -> bool:
        return self.ext == SXYZ

    @property
    def is_pdb(self) -> bool:
        return self.ext == SPDB

    @property
    def is_dlp(self) -> bool:
        return self.ext == SDLP

    @property
    def is_dlm(self) -> bool:
        return self.ext == SDLM

    @property
    def is_config(self) -> bool:
        return self.base[:6] == CONFIG_BASE

    @property
    def is_field(self) -> bool:
        return self.base[:5] == FIELD_BASE


class OutputOptions:
    """Class dedicated to storing options for output handling"""

    def __init__(self) -> None:
        """Constructor method"""
        self._ext: str = Defaults.Output.EXT
        self._base: str = Defaults.Output.BASE
        self._path: str = Defaults.Output.PATH
        self.must_add_mol_sfx: bool = Defaults.Output.MUST_ADD_MOL_SUFFIXES
        self.must_add_shape_sfx: bool = Defaults.Output.MUST_ADD_SHAPE_SUFFIXES

    def __eq__(self, other: object) -> bool:
        return (
            isinstance(other, type(self))
            and self.ext == other.ext
            and self.base == other.base
            and self.file == other.file
            and self.path == other.path
        )

    def __hash__(self) -> int:
        """Hashing method override."""
        return hash(self.full_path)

    @property
    def full_path(self) -> str:
        return os.path.join(self.path, f"{self._base}{self._ext}")

    @full_path.setter
    def full_path(self, value: str) -> None:
        self.path = os.path.dirname(value)
        self.file = os.path.basename(value)

    @property
    def path(self) -> str:
        return self._path

    @path.setter
    def path(self, value: str) -> None:
        if not os.path.isdir(value):
            err_msg = f"Directory not found: '{value}'"
            raise ValueError(err_msg)
        self._path = value

    @property
    def file(self) -> str | None:
        # MS: omit file extension if .dlp or .dlm is selected and add 'CONFIG_'
        # to beginning instead
        if self.must_add_suffixes:
            return None
        return f"{self._base}{self._ext}"

    @file.setter
    def file(self, value: str | None) -> None:
        if value is None:
            logger.info("None-value provided for file name in OutputOptions, ignored")
            return
        if len(value) == 0:
            logger.info("Empty file name provided for OutputOptions, ignored")
            return

        self.base, self.ext = os.path.splitext(value)
        self.must_add_mol_sfx = False
        self.must_add_shape_sfx = False

        logger.info(f"User-provided output file name '{self.file}' => extension '{self._ext}'")

    @property
    def base(self) -> str | None:
        if not self.must_add_suffixes:
            return None
        return self._base

    @base.setter
    def base(self, value: str) -> None:
        if len(value) > 4 and value[-4:] in OUTPUT_EXTENSIONS:
            err_msg = (
                "Inconsistent input for output file name base"
                f" and extension: '{value}' + '{self._ext}'"
            )
            raise ValueError(err_msg)
        self.must_add_suffixes = True
        self._base = value

    @property
    def ext(self) -> str | None:
        if not self.must_add_suffixes:
            return None
        if self._ext in {SDLP, SDLM}:
            return ""
        return self._ext

    @ext.setter
    def ext(self, value: str) -> None:
        if len(value) == 0 and not self.has_config_prefix:
            err_msg = "Empty output file extension"
            raise ValueError(err_msg)
        if len(value) == 0:
            self._ext = value
            return

        if value[0] != ".":
            value = f".{value}"

        value = value.lower()

        if value not in OUTPUT_EXTENSIONS:
            err_msg = f"Output file extension `{value}` is not supported"
            raise ValueError(err_msg)

        self.must_add_suffixes = True
        if value in {SDLP, SDLM}:
            logger.info(
                f"User has provided the output file extension `{value}` - will"
                " construct filename as 'CONFIG_' + 'base name'"
            )
            if not self.has_config_prefix:
                self.base = f"CONFIG_{self.base}"
            value = ""
        else:
            logger.info(
                f"User-provided output file extension "
                f"'{self._ext}' (given separately or by default)"
            )

        self._ext = value

    @property
    def has_config_prefix(self) -> bool:
        return self._base[:6] == "CONFIG" if self._base else False

    @property
    def must_add_suffixes(self) -> bool:
        return self.must_add_mol_sfx or self.must_add_shape_sfx

    @must_add_suffixes.setter
    def must_add_suffixes(self, value: bool) -> None:
        self.must_add_mol_sfx = value
        self.must_add_shape_sfx = value

    @property
    def is_gro(self) -> bool:
        return self._ext == SGRO

    @property
    def is_xyz(self) -> bool:
        return self._ext == SXYZ

    @property
    def is_pdb(self) -> bool:
        return self._ext == SPDB


class DensityOptions:
    def __init__(self) -> None:
        """Constructor method"""
        self._names = Defaults.Density.NAMES.copy()

    @property
    def names(self) -> list[str]:
        """A list of density names to calculate using `dens`.

        Default value is {NONE*}. Example: '[CH2,C,H,O]'.

        Returns
        -------
        List[str]
            A list of density names.
        """
        return self._names

    @names.setter
    def names(self, value: list[str] | str) -> None:
        """A list of density names to calculate.

        Parameters
        ----------
        value : list[str] | str
            A list of density names or a single name.
        """
        if isinstance(value, str):
            value = [value]
        self._names = value


class SmilesOptions:
    def __init__(self) -> None:
        # AB: option dbcis/dbkinks belong to 'smiles'
        self.dbcis: list[str] = Defaults.Smiles.DBCIS.copy()


class BaseOptions:
    def __init__(self) -> None:
        self.ldpd = Defaults.Base.LDPD
        self.sbuff = Defaults.Base.SBUFF
        self.origin = Defaults.Base.ORIGIN
        self._offset = Defaults.Base.OFFSET.copy()

    @property
    def offset(self) -> list[float]:
        return self._offset

    @offset.setter
    def offset(self, value: list[float]) -> None:
        coords = list(value)
        if coords:
            while len(coords) < 3:
                coords.append(0.0)
        self._offset: list[float] = coords[:3]

    @property
    def abs_slv_buff(self) -> float:
        return abs(self.sbuff)


class Options:
    """A container for other (prefixed) Options classes (see above)."""

    def __init__(
        self,
        shape: ShapeOptions | None = None,
        mol: MoleculeOptions | None = None,
        lat: LatticeOptions | None = None,
        memb: MembraneOptions | None = None,
        flags: FlagsOptions | None = None,
        ang: AngleOptions | None = None,
        inp: InputOptions | None = None,
        out: OutputOptions | None = None,
        dens: DensityOptions | None = None,
        base: BaseOptions | None = None,
        smiles: SmilesOptions | None = None,
    ) -> None:
        super().__init__()
        self.shape = ShapeOptions() if shape is None else shape
        self.molecule = MoleculeOptions(self.shape) if mol is None else mol
        self.lattice = LatticeOptions() if lat is None else lat
        self.membrane = MembraneOptions() if memb is None else memb
        self.flags = FlagsOptions() if flags is None else flags
        self.angle = AngleOptions() if ang is None else ang
        self.input = InputOptions() if inp is None else inp
        self.output = OutputOptions() if out is None else out
        self.density = DensityOptions() if dens is None else dens
        self.base = BaseOptions() if base is None else base
        self.smiles = SmilesOptions() if smiles is None else smiles


class OptionsSerDes:
    """Serialize and deserialize Options objects"""

    @staticmethod
    def serialize(
        opts: Options,
    ) -> dict[str, dict[str, Any]]:
        """Serialize options objects

        Parameters
        ----------
        opts : Options
            container for Options classes

        Returns
        -------
        Dict
            Serialized data from options objects
        """
        return {
            Keys.INPUT: {
                Keys.Input.PATH: opts.input.path,
                Keys.Input.FILE: opts.input.file,
                Keys.Input.BASE: opts.input.base,
                Keys.Input.EXT: opts.input.ext,
                Keys.Input.PROTEIN_FILES: opts.input.protein_files,
                Keys.Input.PROTEIN_ZSHIFT: opts.input.protein_zshift,
                Keys.Input.PROTEIN_PLACEMENT_JSON: opts.input.protein_placement_json,
                Keys.Input.PROTEIN_LIPID_RATIO:
                    opts.input.protein_lipid_ratio,
                Keys.Input.PROTEIN_FOOTPRINT:
                    opts.input.protein_footprint,
            },
            Keys.OUTPUT: {
                Keys.Output.PATH: opts.output.path,
                Keys.Output.FILE: opts.output.file,
                Keys.Output.BASE: opts.output.base,
                Keys.Output.EXT: opts.output.ext,
            },
            Keys.MOLECULE: {
                Keys.Molecule.RESNAMES: opts.molecule.resnames,
                Keys.Molecule.MINT: opts.molecule.mint,
                Keys.Molecule.MEXT: opts.molecule.mext,
                Keys.Molecule.FRACS: opts.molecule.fracs,
                Keys.Molecule.MOLIDS: opts.molecule.molids,
            },
            Keys.SHAPE: {
                Keys.Shape.STYPE: str(opts.shape.stype),
                Keys.Shape.DMIN: opts.shape.dmin_list,
                Keys.Shape.RMIN: opts.shape.rmin_list,
                Keys.Shape.LRING: opts.shape.lring,
                Keys.Shape.TURNS: opts.shape.turns,
                Keys.Shape.NMOLS: opts.shape.nmols_list,
                Keys.Shape.LAYERS: opts.shape.layers.as_list,
                Keys.Shape.FILL: str(opts.shape.fill),
            },
            Keys.ANGLE: {
                Keys.Angle.ALPHA: opts.angle.alpha,
                Keys.Angle.THETA: opts.angle.theta,
            },
            Keys.MEMBRANE: {
                Keys.Membrane.NSIDE: int(opts.membrane.nside),
                Keys.Membrane.ZSEP: float(opts.membrane.zsep),
            },
            Keys.LATTICE: {
                Keys.Lattice.NLATT: opts.lattice.nlatt,
            },
            Keys.BASE: {
                Keys.Base.LDPD: opts.base.ldpd,
                Keys.Base.SBUFF: opts.base.sbuff,
                Keys.Base.ORIGIN: str(opts.base.origin),
                Keys.Base.OFFSET: opts.base.offset,
            },
            Keys.FLAGS: {
                Keys.Flags.FXZ: opts.flags.fxz,
                Keys.Flags.REV: opts.flags.rev,
                Keys.Flags.ALIGNZ: opts.flags.alignz,
            },
            Keys.DENSITY: {Keys.Density.NAMES: opts.density.names},
            Keys.SMILES: {Keys.Smiles.DBCIS: opts.smiles.dbcis},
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
        opts : Options
            shape options
        file_name : str, optional
            yaml file name, by default VALIDATED_OPTIONS_FILE_NAME
        """
        options = cls.serialize(opts)

        # AB: ensure the last dot in the file name is not a floating point in a number
        file_name, ext = os.path.splitext(file_name)
        # if len(ext) > 1 and ext[1].isdigit():
        #     file_name += ext
        if len(ext) > 1 and ext != ".yaml":
            file_name += ext
        file_name = f"{file_name}.yaml"

        if os.path.isfile(file_name):
            logger.debug(f"dump Yaml file {file_name} exists, overwriting!")

        with open(file_name, "w", encoding="utf-8") as fstream:
            yaml.dump(options, fstream, default_flow_style=False)

    @staticmethod
    def deserialize(
        options: dict[str, Any],
    ) -> Options:
        """Deserialize a dict into different options objects

        Parameters
        ----------
        options : dict[str, Any]
            a dict with data for options that corresponds to the yaml structure

        Returns
        -------
        Options
            a container for options objects
        """
        opts = Options()

        input_data = options.get(Keys.INPUT, {})
        input_path = input_data.get(Keys.Input.PATH, Defaults.Input.PATH)
        if input_path is not None:
            opts.input.path = input_path
        input_file = input_data.get(Keys.Input.FILE, Defaults.Input.FILE)
        if input_file is not None:
            opts.input.file = input_file
        input_base = input_data.get(Keys.Input.BASE, Defaults.Input.BASE)
        if input_base is not None:
            opts.input.base = input_base
        input_ext = input_data.get(Keys.Input.EXT, Defaults.Input.EXT)
        if input_ext is not None:
            opts.input.ext = input_ext
        protein_files = input_data.get(
            Keys.Input.PROTEIN_FILES,
            []
        )
        opts.input.protein_files = protein_files
        protein_zshift = input_data.get(
            Keys.Input.PROTEIN_ZSHIFT,
            0.0
        )
        opts.input.protein_zshift = float(protein_zshift)
        opts.input.protein_placement_json = input_data.get(
        Keys.Input.PROTEIN_PLACEMENT_JSON,
        ""
        )
        opts.input.protein_lipid_ratio = float(input_data.get(
            Keys.Input.PROTEIN_LIPID_RATIO,
            0.0,
            )
        )

        opts.input.protein_footprint = input_data.get(
            Keys.Input.PROTEIN_FOOTPRINT,
            "circle",
        )

        output = options.get(Keys.OUTPUT, {})
        output_path = output.get(Keys.Output.PATH, Defaults.Output.PATH)
        if output_path is not None:
            opts.output.path = output_path
        output_base = output.get(Keys.Output.BASE, Defaults.Output.BASE)
        if output_base is not None:
            opts.output.base = output_base
        output_ext = output.get(Keys.Output.EXT, Defaults.Output.EXT)
        if output_ext is not None:
            opts.output.ext = output_ext
        file = output.get(Keys.Output.FILE, Defaults.Output.FILE)
        if file is not None:
            opts.output.file = file
            opts.output.must_add_suffixes = False

        molecule = options.get(Keys.MOLECULE, {})
        opts.molecule.resnames = molecule.get(Keys.Molecule.RESNAMES, [Defaults.Molecule.RESNM])
        opts.molecule.molids = molecule.get(Keys.Molecule.MOLIDS, [Defaults.Molecule.MOLID])
        opts.molecule.mint = molecule.get(Keys.Molecule.MINT, Defaults.Molecule.MINT)
        opts.molecule.mext = molecule.get(Keys.Molecule.MEXT, Defaults.Molecule.MEXT)

        # AB: when reading YAML input it's important to set layers before fracs!
        # opts.molecule.fracs = molecule.get(keys.Molecule.FRACS, Defaults.Molecule.FRACS)

        # AB: To read 'dmin'/'rmin' as lists and not trigger errors in Layer.__init__()
        # AB: we need to set opts.shape.dmin and opts.shape.rmin before opts.shape.layers
        other = options.get(Keys.BASE, {})
        logger.debug(f"Yaml read options.other = {other} ...")

        shape = options.get(Keys.SHAPE, {})
        if shape.get(Keys.Shape.STYPE):
            opts.shape.stype = ShapeType[shape.get(Keys.Shape.STYPE).upper()]
        # AK: set 'fill' before 'dmin'/'rmin' so that 'rmin' clamps against the
        # AK: deserialized fill (there is no validation cascade to fix it later)
        if shape.get(Keys.Shape.FILL):
            opts.shape.fill = Fill[shape.get(Keys.Shape.FILL).upper()]
        opts.shape.dmin = shape.get(Keys.Shape.DMIN, [Defaults.Shape.DMIN])
        opts.shape.rmin = shape.get(Keys.Shape.RMIN, [Defaults.Shape.RMIN])
        opts.shape.turns = shape.get(Keys.Shape.TURNS, Defaults.Shape.TURNS)

        if shape.get(Keys.Shape.NMOLS) and opts.shape.fill == Fill.FIBO:
            # AB: Convert single int to list[int] for backward compatibility
            # AB: with old YAML files where nmols was a single int value
            if isinstance(shape.get(Keys.Shape.NMOLS), int):
                shape[Keys.Shape.NMOLS] = [shape.get(Keys.Shape.NMOLS)]
            if len(shape.get(Keys.Shape.NMOLS)) > 1:
                opts.shape.nmols = shape.get(Keys.Shape.NMOLS)
                # AB: reset Dmin values by recalculating them from nmols_list,
                # AB: if nmols is given explicitly as a list of values for each layer
                # AB: for FIBO vesicles only!
                # if len(opts.shape.nmols_list) > 1:
                shape[Keys.Shape.DMIN] = opts.shape.dmin_list
        # else:
        #     opts.shape.nmols = [Defaults.Shape.NMOLS]

        layers = list(shape.get(Keys.Shape.LAYERS, Defaults.Shape.LAYERS))
        layers[1] = float(layers[1])
        layers[2] = float(layers[2])
        # logger.debug(f"Yaml read options.shape.layers = {layers} ...")
        opts.shape.layers = layers

        # AB: when reading YAML input it's important to set layers before fracs!
        opts.molecule.fracs = molecule.get(Keys.Molecule.FRACS, Defaults.Molecule.FRACS)

        angle = options.get(Keys.ANGLE, {})
        opts.angle.alpha = angle.get(Keys.Angle.ALPHA, Defaults.Angle.ALPHA)
        opts.angle.theta = angle.get(Keys.Angle.THETA, Defaults.Angle.THETA)

        membrane = options.get(Keys.MEMBRANE, {})
        opts.membrane.nside = int(membrane.get(Keys.Membrane.NSIDE, Defaults.Membrane.NSIDE))
        opts.membrane.zsep = float(membrane.get(Keys.Membrane.ZSEP, Defaults.Membrane.ZSEP))

        lattice = options.get(Keys.LATTICE, {})
        opts.lattice.nlatt = lattice.get(Keys.Lattice.NLATT, Defaults.Lattice.NLATT.copy())

        base = options.get(Keys.BASE, {})
        opts.base.ldpd = base.get(Keys.Base.LDPD, Defaults.Base.LDPD)
        opts.base.sbuff = base.get(Keys.Base.SBUFF, Defaults.Base.SBUFF)
        if base.get(Keys.Base.ORIGIN):
            opts.base.origin = Origin[base.get(Keys.Base.ORIGIN).upper()]
        if base.get(Keys.Base.OFFSET):
            opts.base.offset = base.get(Keys.Base.OFFSET, Defaults.Base.OFFSET.copy())

        flags = options.get(Keys.FLAGS, {})
        opts.flags.fxz = flags.get(Keys.Flags.FXZ, Defaults.Flags.FXZ)
        opts.flags.rev = flags.get(Keys.Flags.REV, Defaults.Flags.REV)
        opts.flags.alignz = flags.get(Keys.Flags.ALIGNZ, Defaults.Flags.ALIGNZ)

        density = options.get(Keys.DENSITY, {})
        opts.density.names = density.get(Keys.Density.NAMES, Defaults.Density.NAMES.copy())

        smiles = options.get(Keys.SMILES, {})
        opts.smiles.dbcis = smiles.get(Keys.Smiles.DBCIS, Defaults.Smiles.DBCIS.copy())

        return opts

    @classmethod
    def read_validated_yaml(cls, file_name: str = VALIDATED_OPTIONS_FILE_NAME) -> Options:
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
        with open(file_name, "r", encoding="utf-8") as fstream:
            saved_options = yaml.safe_load(fstream) or {}
        return cls.deserialize(saved_options)
