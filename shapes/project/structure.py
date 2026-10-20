"""Module for defining and managing molecular structure shapes.

This module provides classes for creating and assembling various molecular structure
geometries used in molecular modeling and simulation. It includes support for different
shape types such as rings, balls, vesicles, rods, bilayers, monolayers, and lattices.

Classes:
    Structure: Interface for all molecular structures with assembly capabilities.
    DiscreteStructure: Base class for all discrete structures.
    Ring: Circular ring-shaped molecular structure with angular and radial parameters.
    Ball: Spherical structure with support for layered composition.
    Vesicle: Spherical shell structure composed of multiple lamellae layers.
    Rod: Rod-shaped structure with helical parameters.
    Bilayer: Two-dimensional bilayer membrane structure.
    Monolayer: Single-layer membrane structure.
    Lattice: Periodic arrangement of structures in a lattice configuration.
"""

from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any

from shapes.basics.defaults import Defaults, Fill
from shapes.basics.options import InputOptions, Options, ShapeType
from shapes.basics.utils import Generator
from shapes.project.base import BaseAsset
from shapes.project.composition import Composition
from shapes.project.files.staging import Job
from shapes.project.layers import Lamellae, Layers
from shapes.project.species import Components


class Structure(BaseAsset, ABC):
    """Represents a structural asset within the project.

    This abstract base class provides the interface and basic initialization
    for structural assets, requiring subclasses to implement ``recipe``.
    """

    def __init__(self, **kwargs: Any) -> None:
        """Initialize the object with a name and a list of paths.

        Parameters
        ----------
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)
        self._options = Options()

    @abstractmethod
    def recipe(self, output_path: Path) -> dict[str, Any]:
        """Gather the plain values ``generate`` needs to write the structure.

        Parameters
        ----------
        output_path : Path
            The file to generate, in a directory that exists.

        Returns
        -------
        dict[str, Any]
            The keyword arguments of ``generate``.
        """

    def assemble(self, *, background: bool = False) -> None:
        """Generate the structure and hold it as ``<name>.gro``.

        The job logs to ``assembly.log`` and works in ``assembly.tmp/``, kept after a
        failure. In the background, read ``files_locked`` until False, then ``job.error``.

        Parameters
        ----------
        background : bool, default=False
            Generate in a process of its own and return at once, instead of blocking.
        """
        self.check_files_unlocked()
        self._job = Job(self, "assembly")
        recipe = self.recipe(self._job.scratch / "structure.gro")

        def generate(job: Job) -> dict[str, Path | None]:
            job.call_in_child(Structure.generate, **recipe)
            return {".gro": job.scratch / "structure.gro"}

        self._job.start(generate, background=background)

    @staticmethod
    def generate(
        options: Options,
        inputs: list[tuple[Path, tuple[str, ...]]],
        unit: dict[str, Any] | None = None,
    ) -> tuple[list[tuple[str, int]], float]:
        """Run the generator on a recipe, blocking, writing the file it names.

        Takes plain values only, so it runs as well in a process of its own. Each
        component is written as one block, in the order of the returned molecules.

        Parameters
        ----------
        options : Options
            The generator options, naming the file to write.
        inputs : list[tuple[Path, tuple[str, ...]]]
            Each structure file read in, with the molecule names taken from it.
        unit : dict[str, Any] | None, default=None
            The recipe of a unit to generate first, whose file is among *inputs*.

        Returns
        -------
        tuple[list[tuple[str, int]], float]
            The molecules written, as name and count in file order, and the box volume
            in nm³.
        """
        if unit is not None:
            Structure.generate(**unit)
        generator = Generator(options)
        for path, names in inputs:
            generator.read_input(InputOptions(str(path)), names)
        generator.generate_shape()
        generator.dump_file()
        molecules = [(mols.name, len(mols)) for mols in generator.mols_out if len(mols) > 0]
        cell = generator.cell
        return molecules, cell.a * cell.b * cell.c

    @property
    @abstractmethod
    def components(self) -> Components:
        """Components the structure is built from.

        Returns
        -------
        Components
            The collection the generator reads the molecules from, not a copy.
        """

    @property
    def path(self) -> Path | None:
        """Retrieve the file path associated with this object.

        This method searches through the collection of paths related to the structure
        to find a match based on the structure name. A path is considered a match if its
        stem (filename without extension) contains the object's name as a substring.

        Returns
        -------
        Path | None
            The first Path object whose stem matches the name criteria, or None if
            no matching path is found.

        Examples
        --------
        >>> struct.path
        PosixPath('/home/ales/shapespyer/shapes/project/myfile.gro')
        >>> struct.path
        None
        """
        for item in self.paths:
            if item.stem == self.name or self.name in item.stem:
                return item
        return None


class DiscreteStructure(Structure):
    """A Discrete Structure parent for managing molecular components and their
    assembly.

    This class extends BaseAsset to handle the organization, configuration, and
    assembly of molecular components into a complete discrete structure. It
    manages component properties and generates assembly options.
    """

    def __init__(
        self,
        components: Components | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize a Discrete Structure instance.

        Initializes parent class with name and paths parameters. Creates an empty
        Options instance for structure configuration and an empty Components collection
        that is populated with valid Component instances from the provided arguments.
        Only Component instances are added; other types are ignored.

        Parameters
        ----------
        components : Components | None, default=None, optional
            Component container to be added to the structure.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.

        Raises
        ------
        TypeError
            if components argument is not instance of `Components`
        """
        super().__init__(**kwargs)

        if components is not None:
            if isinstance(components, Components):
                self._components = components
            else:
                error_msg = f"Got an unexpected type {type(components).__name__} as Components."
                raise TypeError(error_msg)
        else:
            self._components = Components()

    @property
    def components(self) -> Components:
        """Components the structure is built from, followed by its compositions.

        Returns
        -------
        Components
            The structure's own collection, not a copy.
        """
        return self._components

    @property
    def _attr_param_map(self) -> dict[str, str]:
        """Attribute names mapped to their initializer parameter names.

        Adds ``_components``, going by ``components``, to the inherited mapping.

        Returns
        -------
        dict[str, str]
            Each attribute to serialize mapped to the parameter name it goes by in the
            serialized output, the repr and the initializer call.
        """
        attrs = super()._attr_param_map
        attrs["_components"] = "components"
        return attrs

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format.

        This method prepares and configures output and molecule-related options
        by extracting data from the current structure and its components.
        Sets the following options:
        - molecule.resnames: List of residue names from all components
        - molecule.mint: Initial vector point per component (if any component's mint>0)
        - molecule.mext: Terminal vector point per component (if any component's mext>0)
        """
        self._options.molecule.resnames = [component.name for component in self.components]
        mint = [component.mint for component in self.components]
        if sum(mint) > 0:
            self._options.molecule.mint = mint
        mext = [component.mext for component in self.components]
        if sum(mext) > 0:
            self._options.molecule.mext = mext

    @property
    @abstractmethod
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator, one per layer, in component order.

        Each subclass builds them from its compositions, in the form
        ``MoleculeOptions.fracs`` takes.

        Returns
        -------
        list[list[float]]
            One set per layer or leaflet, each with one fraction per component.
        """

    def recipe(self, output_path: Path) -> dict[str, Any]:
        """Gather the plain values ``generate`` needs to write the structure.

        The generator options are built afresh on every call.

        Parameters
        ----------
        output_path : Path
            The file to generate, in a directory that exists.

        Returns
        -------
        dict[str, Any]
            The keyword arguments of ``generate``.

        Raises
        ------
        ValueError
            If a component is absent from every fraction set, or holds no structure
            file.
        """
        self._options = Options()
        self._to_options()
        fracs = self.fracs
        unused = [
            component.name
            for index, component in enumerate(self.components)
            if not any(fractions[index] for fractions in fracs)
        ]
        if unused:
            err_msg = (
                f"Components unused by {self.name}: {', '.join(unused)}; "
                "remove them or mark them present"
            )
            raise ValueError(err_msg)
        inputs: list[tuple[Path, tuple[str, ...]]] = []
        for component in self.components:
            if component.structure_file_path is None:
                err_msg = f"Component {component.name} of {self.name} holds no structure file"
                raise ValueError(err_msg)
            inputs.append((component.structure_file_path, (component.name,)))
        self._options.output.full_path = str(output_path)
        return {"options": self._options, "inputs": inputs}


class RingStructure(DiscreteStructure):
    """Ring discrete structure class."""

    def __init__(
        self,
        alpha: float = Defaults.Angle.ALPHA,
        theta: float = Defaults.Angle.THETA,
        dmin: float = Defaults.Shape.DMIN,
        rmin: float = Defaults.Shape.RMIN,
        composition: Composition | None = None,
        fxz: bool = Defaults.Flags.FXZ,
        rev: bool = Defaults.Flags.REV,
        **kwargs: Any,
    ) -> None:
        """Initialize a Ring object with components and configuration parameters.

        Parameters
        ----------
        alpha : float, default=Defaults.Angle.ALPHA
            Initial azimuth angle (in XY plane), for molecules on the 'equator' ring
            (0,...,360) {0.0* degrees}.
        theta : float, default=Defaults.Angle.THETA
            Initial altitude angle (w.r.t. OZ axis), for molecules on the 'equator' ring
            (0,...,180) {0.0* degrees}.
        dmin : float, default=Defaults.Shape.DMIN
            Minimum distance between 'bone' atoms in the generated structure {0.5 * nm}.
        rmin : float, default=Defaults.Shape.RMIN
            Radius of internal cavity in the centre of the generated structure {0.25* nm}
        composition : Composition | None, default=None
            How much of each component the ring holds. None takes a new composition
            over the structure components.
        fxz : bool, default=Defaults.Flags.FXZ
            Use 'XZ-flattened' initial molecule orientation to minimize its 'spread' along
            Y axis.
        rev : bool, default=Defaults.Flags.REV
            Reverse 'internal' <-> 'external' atom indexing in each of the picked-up
            molecules.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)

        self.alpha: float = alpha
        self.theta: float = theta
        self.dmin: float = dmin
        self.rmin: float = rmin
        if composition is not None:
            self.composition = composition
        else:
            self.composition = Composition(self.components)
        self.fxz: bool = fxz
        self.rev: bool = rev

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format."""
        self._options.shape.stype = ShapeType.RING

        super()._to_options()

        self._options.angle.alpha = float(self.alpha)
        self._options.angle.theta = float(self.theta)
        self._options.shape.dmin = float(self.dmin)
        self._options.shape.rmin = float(self.rmin)
        self._options.molecule.fracs = self.fracs
        self._options.flags.fxz = self.fxz
        self._options.flags.rev = self.rev

    @property
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator: the ring's one set.

        Returns
        -------
        list[list[float]]
            The composition's fractions, as the only set.
        """
        return [self.composition.fractions]


class BallStructure(DiscreteStructure):
    """A spherical discrete structure.

    Can be composed of multiple components and organized into layers.
    """

    def __init__(
        self,
        fxz: bool = Defaults.Flags.FXZ,
        rev: bool = Defaults.Flags.REV,
        fill: Fill = Defaults.Shape.FILL,
        layers: Layers | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize a Ball object with components and configuration parameters.

        Parameters
        ----------
        fxz : bool, default=Defaults.Flags.FXZ
            Use 'XZ-flattened' initial molecule orientation to minimize its 'spread' along
            Y axis.
        rev : bool, default=Defaults.Flags.REV
            Reverse 'internal' <-> 'external' atom indexing in each of the picked-up
            molecules.
        fill : Fill, default=Defaults.Shape.FILL
            Type of molecules' placement for filling in the shape {rings*/area/fibo/mesh}.
        layers : Layers | None, default=None
            Container managing the concentric layers of the ball structure. None takes
            one layer with the default dmin and rmin.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)

        self.fxz: bool = fxz
        self.rev: bool = rev
        self.fill = fill
        if layers is not None:
            self.layers: Layers = layers
        else:
            self.layers = Layers(self.components)
            self.layers.add()

    @property
    def fill(self) -> Fill:
        """Type of molecules' placement for filling in the shape.

        {rings*/area/fibo/mesh}.
        """
        return self._fill

    @fill.setter
    def fill(self, value: str | Fill) -> None:
        """Set the fill property of the structure.

        Parameters
        ----------
        value : str | Fill
            The fill value to set. If a string is provided, it will be converted to
            the corresponding Fill enum member (case-insensitive).

        Examples
        --------
        >>> shape.fill("fibo")
        >>> shape.fill(Fill.FIBO)
        """
        if isinstance(value, str):
            value = Fill[value.upper()]
        self._fill = value

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format.

        Layer dmins and rmins go to the generator all set, or only the first layer's,
        for the generator to scale the later layers from.

        Raises
        ------
        ValueError
            If there is no layer, the first layer has no dmin or rmin, or only some of
            the later layers have one.
        """
        self._options.shape.stype = ShapeType.BALL

        super()._to_options()

        self._options.shape.fill = self.fill

        if len(self.layers) == 0:
            err_msg = f"{self.name} has no layers"
            raise ValueError(err_msg)
        first_layer, *later_layers = self.layers

        # AK: set dmin before rmin (rmin clamps against dmin), and both before
        # AK: layers so the layers setter reconciles against the correct per-layer
        # AK: counts (assign layers as a whole value, not by mutating its fields,
        # AK: as there is no validation cascade anymore)
        if first_layer.dmin is None:
            err_msg = f"The first layer of {self.name} has no dmin"
            raise ValueError(err_msg)
        if all(layer.dmin is None for layer in later_layers):
            self._options.shape.dmin = [first_layer.dmin]
        elif all(layer.dmin is not None for layer in later_layers):
            self._options.shape.dmin = [layer.dmin for layer in self.layers]
        else:
            err_msg = f"Set dmin on every layer of {self.name} after the first, or on none"
            raise ValueError(err_msg)

        if first_layer.rmin is None:
            err_msg = f"The first layer of {self.name} has no rmin"
            raise ValueError(err_msg)
        if all(layer.rmin is None for layer in later_layers):
            self._options.shape.rmin = [first_layer.rmin]
        elif all(layer.rmin is not None for layer in later_layers):
            self._options.shape.rmin = [layer.rmin for layer in self.layers]
        else:
            err_msg = f"Set rmin on every layer of {self.name} after the first, or on none"
            raise ValueError(err_msg)

        self._options.shape.layers = [
            len(self.layers),
            self.layers.dmin_scaling,
            self.layers.rmin_scaling,
        ]
        self._options.molecule.fracs = self.fracs

        self._options.flags.fxz = self.fxz
        self._options.flags.rev = self.rev

    @property
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator: one per layer, in layer order.

        Returns
        -------
        list[list[float]]
            Each layer's composition fractions.
        """
        return [layer.composition.fractions for layer in self.layers]


class VesicleStructure(DiscreteStructure):
    """A vesicle discrete structure.

    Can be composed of multiple components and organized into lamellae.
    """

    def __init__(
        self,
        fxz: bool = Defaults.Flags.FXZ,
        rev: bool = Defaults.Flags.REV,
        fill: Fill = Defaults.Shape.FILL,
        lamellae: Lamellae | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize a Vesicle object with components and configuration
        parameters.

        Parameters
        ----------
        fxz : bool, default=Defaults.Flags.FXZ
            Use 'XZ-flattened' initial molecule orientation to minimize its 'spread' along
            Y axis.
        rev : bool, default=Defaults.Flags.REV
            Reverse 'internal' <-> 'external' atom indexing in each of the picked-up
            molecules.
        fill : Fill, default=Defaults.Shape.FILL
            Type of molecules' placement for filling in the shape {rings*/area/fibo/mesh}.
        lamellae : Lamellae | None, default=None
            Container managing the concentric lamellae of the vesicle structure, each with
            an inner and an outer leaflet. None takes one lamella with the default rmin
            and inner leaflet dmin.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)

        self.fxz: bool = fxz
        self.rev: bool = rev
        self.fill = fill
        if lamellae is not None:
            self.lamellae = lamellae
        else:
            self.lamellae = Lamellae(self.components)
            self.lamellae.add()

    @property
    def fill(self) -> Fill:
        """Type of molecules' placement for filling in the shape
        {rings*/area/fibo/mesh}.
        """
        return self._fill

    @fill.setter
    def fill(self, value: str | Fill) -> None:
        """Set the fill property of the structure.

        Parameters
        ----------
        value : str | Fill
            The fill value to set. If a string is provided, it will be converted to
            the corresponding Fill enum member (case-insensitive).

        Examples
        --------
        >>> shape.fill("fibo")
        >>> shape.fill(Fill.FIBO)
        """
        if isinstance(value, str):
            value = Fill[value.upper()]
        self._fill = value

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format.

        Leaflet dmins and rmins go to the generator all set, or only the first leaflet's
        to scale from. An outer leaflet's rmin is set only with a shell, as
        ``rmin + shell_thickness - max_bone_length`` (half the shell with no bone length).

        Raises
        ------
        ValueError
            If there is no lamella, the first lamella has no rmin or inner leaflet dmin,
            or only some of the later leaflets have one.
        """
        self._options.shape.stype = ShapeType.VES

        super()._to_options()

        self._options.shape.fill = self.fill

        if len(self.lamellae) == 0:
            err_msg = f"{self.name} has no lamellae"
            raise ValueError(err_msg)

        leaflet_dmins = []
        leaflet_rmins = []
        for lamella in self.lamellae:
            leaflet_dmins.extend((lamella.inner_leaflet_dmin, lamella.outer_leaflet_dmin))
            outer_leaflet_rmin = None
            if lamella.rmin is not None and lamella.shell_thickness:
                bone_length = lamella.outer_leaflet_composition.max_bone_length
                if bone_length is None:
                    outer_leaflet_rmin = lamella.rmin + lamella.shell_thickness / 2
                else:
                    outer_leaflet_rmin = lamella.rmin + lamella.shell_thickness - bone_length
            leaflet_rmins.extend((lamella.rmin, outer_leaflet_rmin))
        first_leaflet_dmin, *later_leaflet_dmins = leaflet_dmins
        first_leaflet_rmin, *later_leaflet_rmins = leaflet_rmins

        # AK: set dmin before rmin (rmin clamps against dmin), and both before
        # AK: layers so the layers setter reconciles against the correct per-layer
        # AK: counts (assign layers as a whole value, not by mutating its fields,
        # AK: as there is no validation cascade anymore)
        if first_leaflet_dmin is None:
            err_msg = f"The inner leaflet of the first lamella of {self.name} has no dmin"
            raise ValueError(err_msg)
        if all(leaflet_dmin is None for leaflet_dmin in later_leaflet_dmins):
            self._options.shape.dmin = [first_leaflet_dmin]
        elif all(leaflet_dmin is not None for leaflet_dmin in later_leaflet_dmins):
            self._options.shape.dmin = leaflet_dmins
        else:
            err_msg = (
                f"Set dmin on every leaflet of {self.name} after the first inner one, "
                "or on none"
            )
            raise ValueError(err_msg)

        if first_leaflet_rmin is None:
            err_msg = f"The first lamella of {self.name} has no rmin"
            raise ValueError(err_msg)
        if all(leaflet_rmin is None for leaflet_rmin in later_leaflet_rmins):
            self._options.shape.rmin = [first_leaflet_rmin]
        elif all(leaflet_rmin is not None for leaflet_rmin in later_leaflet_rmins):
            self._options.shape.rmin = leaflet_rmins
        else:
            err_msg = (
                f"Set rmin and shell_thickness on every lamella of {self.name}, or rmin "
                "on the first lamella only, without a shell"
            )
            raise ValueError(err_msg)

        self._options.shape.layers = [
            len(self.lamellae) * 2,
            self.lamellae.dmin_scaling,
            self.lamellae.rmin_scaling,
        ]
        self._options.molecule.fracs = self.fracs

        self._options.flags.fxz = self.fxz
        self._options.flags.rev = not self.rev

    @property
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator: one per leaflet.

        Returns
        -------
        list[list[float]]
            Each leaflet's composition fractions, inner then outer for every lamella. A
            symmetric lamella gives the same set twice.
        """
        return [
            composition.fractions
            for lamella in self.lamellae
            for composition in (
                lamella.inner_leaflet_composition,
                lamella.outer_leaflet_composition,
            )
        ]


class RodStructure(DiscreteStructure):
    """A rod discrete structure."""

    def __init__(
        self,
        turns: int = Defaults.Shape.TURNS,
        dmin: float = Defaults.Shape.DMIN,
        rmin: float = Defaults.Shape.RMIN,
        composition: Composition | None = None,
        fxz: bool = Defaults.Flags.FXZ,
        rev: bool = Defaults.Flags.REV,
        **kwargs: Any,
    ) -> None:
        """Initialize a Rod object with components and configuration parameters.

        Parameters
        ----------
        turns : int, default=Defaults.Shape.TURNS
            Number of full turns in a 'rod', i.e. stack of rings, or a band spiral
            (>0) {0*}.
        dmin : float, default=Defaults.Shape.DMIN
            Minimum distance between 'bone' atoms in the generated structure
            {0.5 * nm}.
        rmin : float, default=Defaults.Shape.RMIN
            Radius of internal cavity in the centre of the generated structure
            {0.25* nm}.
        composition : Composition | None, default=None
            How much of each component the rod holds. None takes a new composition
            over the structure components.
        fxz : bool, default=Defaults.Flags.FXZ
            Use 'XZ-flattened' initial molecule orientation to minimize its 'spread'
            along Y axis.
        rev : bool, default=Defaults.Flags.REV
            Reverse 'internal' <-> 'external' atom indexing in each of the picked-up
            molecules.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)

        self.turns: int = turns
        self.dmin: float = dmin
        self.rmin: float = rmin
        if composition is not None:
            self.composition: Composition = composition
        else:
            self.composition = Composition(self.components)
        self.fxz: bool = fxz
        self.rev: bool = rev

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format."""
        self._options.shape.stype = ShapeType.ROD

        super()._to_options()

        self._options.shape.turns = int(self.turns)
        self._options.shape.dmin = float(self.dmin)
        self._options.shape.rmin = float(self.rmin)
        self._options.molecule.fracs = self.fracs
        self._options.flags.fxz = self.fxz
        self._options.flags.rev = self.rev

    @property
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator: the rod's one set.

        Returns
        -------
        list[list[float]]
            The composition's fractions, as the only set.
        """
        return [self.composition.fractions]


class BilayerStructure(DiscreteStructure):
    """A bilayer discrete structure that can be composed of multiple
    components.
    """

    def __init__(
        self,
        dmin: float = Defaults.Shape.DMIN,
        zsep: float = Defaults.Membrane.ZSEP,
        nside: int = Defaults.Membrane.NSIDE,
        composition: Composition | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize a Bilayer object with components and configuration
        parameters.

        Parameters
        ----------
        dmin : float, default=Defaults.Shape.DMIN
            Minimum distance between 'bone' atoms in the generated structure {0.5 * nm}.
        zsep : float, default=Defaults.Membrane.ZSEP
            XY distance between molecules in a bilayer.
        nside : int, default=Defaults.Membrane.NSIDE
            Number of molecules on the side of a bilayer.
        composition : Composition | None, default=None
            How much of each component the bilayer holds. None takes a new composition
            over the structure components.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)

        self.dmin: float = dmin
        self.zsep: float = zsep
        self.nside: int = nside
        if composition is not None:
            self.composition = composition
        else:
            self.composition = Composition(self.components)

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format."""
        self._options.shape.stype = ShapeType.BILAYER

        super()._to_options()

        self._options.shape.dmin = float(self.dmin)
        self._options.membrane.zsep = float(self.zsep)
        self._options.membrane.nside = int(self.nside)
        self._options.molecule.fracs = self.fracs

    @property
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator: the bilayer's one set.

        Returns
        -------
        list[list[float]]
            The composition's fractions, as the only set.
        """
        return [self.composition.fractions]


class MonolayerStructure(DiscreteStructure):
    """A monolayer discrete structure that can be composed of multiple
    components.
    """

    def __init__(
        self,
        dmin: float = Defaults.Shape.DMIN,
        zsep: float = Defaults.Membrane.ZSEP,
        nside: int = Defaults.Membrane.NSIDE,
        composition: Composition | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize a Monolayer object with components and configuration
        parameters.

        Parameters
        ----------
        dmin : float, default=Defaults.Shape.DMIN
            Minimum distance between 'bone' atoms in the generated structure {0.5 * nm}.
        zsep : float, default=Defaults.Membrane.ZSEP
            XY distance between molecules in a monolayer.
        nside : int, default=Defaults.Membrane.NSIDE
            Number of molecules on the side of a monolayer.
        composition : Composition | None, default=None
            How much of each component the monolayer holds. None takes a new
            composition over the structure components.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)

        self.dmin: float = dmin
        self.zsep: float = zsep
        self.nside: int = nside
        if composition is not None:
            self.composition = composition
        else:
            self.composition = Composition(self.components)

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format."""
        self._options.shape.stype = ShapeType.MONOLAYER

        super()._to_options()

        self._options.shape.dmin = float(self.dmin)
        self._options.membrane.zsep = float(self.zsep)
        self._options.membrane.nside = int(self.nside)
        self._options.molecule.fracs = self.fracs

    @property
    def fracs(self) -> list[list[float]]:
        """Fraction sets for the generator: the monolayer's one set.

        Returns
        -------
        list[list[float]]
            The composition's fractions, as the only set.
        """
        return [self.composition.fractions]


class LatticeStructure(Structure):
    """A periodic structure that repeats a discrete unit on its lattice nodes."""

    def __init__(
        self,
        alpha: float = Defaults.Angle.ALPHA,
        theta: float = Defaults.Angle.THETA,
        nlatx: int = 1,
        nlaty: int = 1,
        nlatz: int = 1,
        sbuff: float = Defaults.Base.SBUFF,
        lattice_type: ShapeType = ShapeType.LCUB,
        unit: DiscreteStructure | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the lattice with its unit and configuration parameters.

        Parameters
        ----------
        alpha : float, default=Defaults.Angle.ALPHA
            Initial azimuth angle (in XY plane), for molecules on the 'equator' ring
            (0,...,360) {0.0* degrees}.
        theta : float, default=Defaults.Angle.THETA
            Initial altitude angle (w.r.t. OZ axis), for molecules on the 'equator' ring
            (0,...,180) {0.0* degrees}.
        nlatx : int, default=1
            Number of lattice unit cells repeated along X {1*}.
        nlaty : int, default=1
            Number of lattice unit cells repeated along Y {1*}.
        nlatz : int, default=1
            Number of lattice unit cells repeated along Z {1*}.
        sbuff : float, default=Defaults.Base.SBUFF
            Solvation buffer size around the generated structure {1.0* nm}.
        lattice_type : ShapeType, default=ShapeType.LCUB
            Lattice type: LCUB (simple cubic), LBCC (body-centred cubic), LFCC
            (face-centred cubic) or LHCP (hexagonal close packing).
        unit : DiscreteStructure | None, default=None
            The discrete structure repeated on the lattice nodes. None takes a default
            ``RingStructure``.
        **kwargs : Any
            Arbitrary keyword arguments for the parent class and/or Serializer to use.
        """
        super().__init__(**kwargs)
        self._options = Options()

        self.alpha: float = alpha
        self.theta: float = theta
        self.nlatx: int = nlatx
        self.nlaty: int = nlaty
        self.nlatz: int = nlatz
        self.sbuff: float = sbuff
        self.lattice_type = lattice_type
        if unit is not None:
            self.unit: DiscreteStructure = unit
        else:
            self.unit: DiscreteStructure = RingStructure()

    def __str__(self) -> str:
        """Generate a string representation of the object.

        This method constructs a string that includes the class name, the object's
        name, and its unit.

        Returns
        -------
        str
            A string representation of the object, including its name and unit.
        """
        return f"{self.__class__.__name__}({self.name}) with unit {self.unit}"

    def __repr__(self) -> str:
        """Generate a string representation of the object."""
        return str(self)

    @property
    def components(self) -> Components:
        """Components of the unit the lattice repeats.

        Returns
        -------
        Components
            The unit's own collection, not a copy.
        """
        return self.unit.components

    @property
    def lattice_type(self) -> ShapeType:
        """The lattice type.

        Returns
        -------
        ShapeType
            LCUB, LBCC, LFCC or LHCP.
        """
        return self._type

    @lattice_type.setter
    def lattice_type(self, value: str | ShapeType) -> None:
        """Set the type of the lattice.

        Parameters
        ----------
        value : str | ShapeType
            A lattice ``ShapeType``, or its name in any case: LCUB, LBCC, LFCC or LHCP.

        Raises
        ------
        ValueError
            If the value is a ``ShapeType`` that is not a lattice.
        """

        if isinstance(value, str):
            value = ShapeType[value.upper()]

        if not value.is_lattice:
            error_msg = f"Unknown ShapeType lattice value {value}."
            raise ValueError(error_msg)

        self._type = value

    def _to_options(self) -> None:
        """Convert internal structure configuration to CLI options format."""
        self._options.shape.stype = self.lattice_type

        self._options.angle.alpha = float(self.alpha)
        self._options.angle.theta = float(self.theta)

        self._options.lattice.nlatt = [int(self.nlatx), int(self.nlaty), int(self.nlatz)]
        self._options.base.sbuff = float(self.sbuff)

    def recipe(self, output_path: Path) -> dict[str, Any]:
        """Gather the plain values ``generate`` needs to write the lattice.

        The unit's recipe is nested in it, writing the unit beside *output_path* under
        the unit's full name, and the lattice reads that file in.

        Parameters
        ----------
        output_path : Path
            The file to generate, in a directory that exists.

        Returns
        -------
        dict[str, Any]
            The keyword arguments of ``generate``.
        """
        unit_path = output_path.parent / f"{self.unit.full_name}.gro"
        unit_recipe = self.unit.recipe(unit_path)
        self._options = Options()
        self._to_options()
        self._options.output.full_path = str(output_path)
        names = tuple(component.name for component in self.unit.components)
        return {"options": self._options, "inputs": [(unit_path, names)], "unit": unit_recipe}
