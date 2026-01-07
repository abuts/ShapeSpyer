from pathlib import Path
import logging

from shapes.basics.options import InputOptions, Options, ShapeType
from shapes.basics.utils import Generator
from shapes.basics.defaults import Defaults, Fill
from shapes.project.core import (
    BaseAsset,
    Component,
    Components,
    BaseAssetCollection,
    Fractions,
)
from shapes.project.layers import Lamellae, Layers

logger = logging.getLogger("__main__")


class Structure(BaseAsset):
    def __init__(
        self, 
        *components: Component,
        name: str | None = None,
        paths: list[str | Path] | None = None,
    ):
        super().__init__(name, paths)
        self._options = Options()
        self.components = Components()
        for component in components:
            if isinstance(component, Component):
                self.components.append(component)

    def _to_options(self):
        self._options.output.path = str(
            self._manager.prepare_path(self.__class__.__name__, self.name)
        )
        self._options.output.base = self.name

        self._options.molecule.resnames = [
            component.name for component in self.components
        ]
        mint = [component.mint for component in self.components]
        if sum(mint) > 0:
            self._options.molecule.mint = mint
        mext = [component.mext for component in self.components]
        if sum(mext) > 0:
            self._options.molecule.mext = mext

    def assemble(self):
        self._to_options()
        generator = Generator(self._options)

        for component in self.components:
            input_opts = InputOptions(component.structure_file_path)
            generator.read_input(input_opts, (component.name,))

        generator.generate_shape()
        generator.dump_file()

    @property
    def path(self) -> Path | str | None:
        for item in self.paths:
            if item.stem == self.name or self.name in item.stem:
                return item
        return None

    def show(self):
        if self.path is None:
            logger.warning("Nothing to show")
            return
        try:
            shell = get_ipython().__class__.__name__
            if shell == 'ZMQInteractiveShell':
                try:
                    import nglview
                    view = nglview.show_structure_file(str(self.path))
                    return view
                except ModuleNotFoundError:
                    logger.warning("Please use the Shapespyer extras installation.")
                    return
            elif shell == 'TerminalInteractiveShell':
                raise NotImplementedError
            else:
                raise NotImplementedError
        except NameError:
            return False


class Ring(Structure):
    def __init__(
            self, 
            *components: Component, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(*components, name=name, paths=paths)

        self.alpha: float = Defaults.Angle.ALPHA
        self.theta: float = Defaults.Angle.THETA
        self.dmin = Defaults.Shape.DMIN
        self.rmin = Defaults.Shape.RMIN
        self.fractions = Fractions(self.components, empty=False)
        self.fxz = Defaults.Flags.FXZ
        self.rev = Defaults.Flags.REV

    def _to_options(self):
        self._options.shape.stype = ShapeType.RING

        super()._to_options()

        self._options.angle.alpha = float(self.alpha)
        self._options.angle.theta = float(self.theta)
        self._options.shape.dmin = float(self.dmin)
        self._options.shape.rmin = float(self.rmin)
        fracs = [
            self.fractions.get(component.name, 100) for component in self.components
        ]
        self._options.molecule.fracs = [fracs]
        self._options.flags.fxz = self.fxz
        self._options.flags.rev = self.rev


class Ball(Structure):
    def __init__(
            self, 
            *components: Component, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(*components, name=name, paths=paths)

        self.dmin = Defaults.Shape.DMIN
        self.rmin = Defaults.Shape.RMIN
        self.fxz = Defaults.Flags.FXZ
        self.rev = Defaults.Flags.REV
        self.fill = Defaults.Shape.FILL
        self.layers = Layers(self.components)
        self.layers.add(empty=False)

    @property
    def fill(self) -> Fill:
        return self._fill
    
    @fill.setter
    def fill(self, value: str | Fill):
        if isinstance(value, str):
            value = Fill[value.upper()]
        self._fill = value

    def _to_options(self):
        self._options.shape.stype = ShapeType.BALL

        super()._to_options()

        self._options.shape.fill = self.fill

        self._options.shape.layers.quantity = len(self.layers)
        fracs = []
        dmins = []
        rmins = []
        for layer in self.layers.as_list:
            layer_fracs = [
                layer.fractions.get(component.name, 100) for component in self.components
            ]
            fracs.append(layer_fracs)
            dmins.append(layer.dmin)
            rmins.append(layer.rmin)
        self._options.shape.layers.rmin_scaling = self.layers.rmin_scaling
        self._options.shape.layers.dmin_scaling = self.layers.dmin_scaling
        self._options.molecule.fracs = fracs
        if rmins and None not in rmins:
            self._options.shape.rmin = rmins
        else:
            self._options.shape.rmin = self.rmin
        if dmins and None not in dmins:
            self._options.shape.dmin = dmins
        else:
            self._options.shape.dmin = self.dmin
    
        self._options.flags.fxz = self.fxz
        self._options.flags.rev = self.rev


class Vesicle(Structure):
    def __init__(
            self, 
            *components: Component, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(*components, name=name, paths=paths)

        self.dmin = Defaults.Shape.DMIN
        self.rmin = Defaults.Shape.RMIN
        self.fxz = Defaults.Flags.FXZ
        self.rev = Defaults.Flags.REV
        self.fill = Defaults.Shape.FILL
        self.lamellae = Lamellae(self.components)
        self.lamellae.add(empty=False)

    @property
    def fill(self) -> Fill:
        return self._fill
    
    @fill.setter
    def fill(self, value: str | Fill):
        if isinstance(value, str):
            value = Fill[value.upper()]
        self._fill = value

    def _to_options(self):
        self._options.shape.stype = ShapeType.VES

        super()._to_options()

        self._options.shape.fill = self.fill

        self._options.shape.layers.quantity = len(self.lamellae) * 2
        fracs = []
        dmins = []
        rmins = []
        for lamella in self.lamellae.as_list:
            lamella_fracs = [
                lamella.fractions.get(component.name, 100) for component in self.components
            ]
            fracs.append(lamella_fracs)
            dmins.append(lamella.dmin)
            rmins.append(lamella.rmin)
        self._options.shape.layers.rmin_scaling = self.lamellae.rmin_scaling
        self._options.shape.layers.dmin_scaling = self.lamellae.dmin_scaling
        self._options.molecule.fracs = fracs
        if rmins and None not in rmins:
            self._options.shape.rmin = rmins
        else:
            self._options.shape.rmin = self.rmin
        if dmins and None not in dmins:
            self._options.shape.dmin = dmins
        else:
            self._options.shape.dmin = self.dmin
    
        self._options.flags.fxz = self.fxz
        self._options.flags.rev = not self.rev


class Rod(Structure):
    def __init__(
            self, 
            *components: Component, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(*components, name=name, paths=paths)

        self.turns = Defaults.Shape.TURNS
        self.dmin = Defaults.Shape.DMIN
        self.rmin = Defaults.Shape.RMIN
        self.fractions = Fractions(self.components, empty=False)
        self.fxz = Defaults.Flags.FXZ
        self.rev = Defaults.Flags.REV 

    def _to_options(self):
        self._options.shape.stype = ShapeType.ROD

        super()._to_options()

        self._options.shape.turns = int(self.turns)
        self._options.shape.dmin = float(self.dmin)
        self._options.shape.rmin = float(self.rmin)
        fracs = [
            self.fractions.get(component.name, 100) for component in self.components
        ]
        self._options.molecule.fracs = [fracs]
        self._options.flags.fxz = self.fxz
        self._options.flags.rev = self.rev


class Bilayer(Structure):
    def __init__(
            self, 
            *components: Component, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(*components, name=name, paths=paths)

        self.dmin = Defaults.Shape.DMIN
        self.zsep = Defaults.Membrane.ZSEP
        self.nside = Defaults.Membrane.NSIDE
        self.fractions = Fractions(self.components, empty=False)

    def _to_options(self):
        self._options.shape.stype = ShapeType.BILAYER

        super()._to_options()

        self._options.shape.dmin = float(self.dmin)
        self._options.membrane.zsep = int(self.zsep)
        self._options.membrane.nside = int(self.nside)

        fracs = [
            self.fractions.get(component.name, 100) for component in self.components
        ]
        self._options.molecule.fracs = [fracs]


class Monolayer(Structure):
    def __init__(
            self, 
            *components: Component, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(*components, name=name, paths=paths)

        self.dmin = Defaults.Shape.DMIN
        self.zsep = Defaults.Membrane.ZSEP
        self.nside = Defaults.Membrane.NSIDE
        self.fractions = Fractions(self.components, empty=False)

    def _to_options(self):
        self._options.shape.stype = ShapeType.MONOLAYER

        super()._to_options()

        self._options.shape.dmin = float(self.dmin)
        self._options.membrane.zsep = int(self.zsep)
        self._options.membrane.nside = int(self.nside)

        fracs = [
            self.fractions.get(component.name, 100) for component in self.components
        ]
        self._options.molecule.fracs = [fracs]


class Lattice(Structure):
    def __init__(
            self, 
            *structures: Structure, 
            name: str | None = None, 
            paths: list[str | Path] | None = None,
        ):
        super().__init__(name=name, paths=paths)

        self.alpha: float = Defaults.Angle.ALPHA
        self.theta: float = Defaults.Angle.THETA
        self.nlatx: int = Defaults.Lattice.NLATT[0]
        self.nlaty: int = Defaults.Lattice.NLATT[1]
        self.nlatz: int = Defaults.Lattice.NLATT[2]
        self.sbuff: float = Defaults.Base.SBUFF

        self.structures: BaseAssetCollection[Structure] = BaseAssetCollection()
        for struct in structures:
            if isinstance(struct, Structure):
                self.structures.append(struct)

    def _to_options(self):
        self._options.shape.stype = ShapeType.LAT

        self._options.output.path = str(
            self._manager.prepare_path(self.__class__.__name__, self.name)
        )
        self._options.output.base = self.name

        self._options.angle.alpha = float(self.alpha)
        self._options.angle.theta = float(self.theta)

        self._options.lattice.nlatt = [
            int(self.nlatx), 
            int(self.nlaty), 
            int(self.nlatz)
        ]
        self._options.base.sbuff = float(self.sbuff)

    def assemble(self):
        self._to_options()
        generator = Generator(self._options)

        for struct in self.structures:
            input_opts = InputOptions(struct.path)
            names = tuple(comp.name for comp in struct.components)
            generator.read_input(input_opts, names)

        generator.generate_shape()
        generator.dump_file()


class StructureFactory:
    def __init__(self):
        self._available_structures: dict[ShapeType, type[Structure]] = {
            ShapeType.RING: Ring,
            ShapeType.BALL: Ball,
            ShapeType.VES: Vesicle,
            ShapeType.ROD: Rod,
            ShapeType.BILAYER: Bilayer,
            ShapeType.MONOLAYER: Monolayer,
            ShapeType.LAT: Lattice,
        }
        self._aliases = {
            "BAL": "BALL",
            "MICELLE": "BALL",
            "BALP": "BALL",
            "VES": "VESICLE",
            "VESP": "VESICLE",
        }

    @property
    def available_structures(self):
        return set(key.__name__ for key in self._available_structures.values())
    
    def _key_from_alias(self, structure_name: str | ShapeType):
        if (isinstance(structure_name, ShapeType) 
            and structure_name in self._available_structures.keys()):
            return structure_name
        elif isinstance(structure_name, ShapeType):
            structure_name = structure_name.name
        if isinstance(structure_name, str):
            structure_name = structure_name.upper()
            alias = self._aliases.get(structure_name)
            if alias is not None:
                return ShapeType[alias]
        return None
    
    def create(self, structure_name: str | ShapeType):
        key = self._key_from_alias(structure_name)
        if key is not None:
            return self._available_structures[key]
        return None
