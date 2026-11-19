"""The chemical species a sample is built from, and the buffer it is solvated in.

Classes
-------
Species
    A subclass of BaseAsset representing a molecule by its structure and topology
    files, with its net charge.
Solvent
    A subclass of Species representing a solvent.
Ion
    A subclass of Species representing an ion.
Component
    A subclass of Species representing a component with additional attributes like
    number of atoms and counter ions.
Lipid
    A subclass of Component representing a lipid.
Surfactant
    A subclass of Component representing a surfactant.
Components
    A collection class for managing Component objects.
BufferComponent
    A subclass of BaseAsset representing something dissolved in the buffer at a molar
    concentration.
Salt
    A subclass of BufferComponent representing a salt by its cation and anion.
BufferComponents
    A collection class for managing BufferComponent objects.
Buffer
    A subclass of BaseAsset representing a solvent and what is dissolved in it.
"""
import logging
import math
from pathlib import Path
from typing import Any, Self

import nglview
from typeguard import typechecked

from shapes.basics.defaults import SDLM, SDLP, SGRO, SPDB, SXYZ
from shapes.basics.options import InputOptions
from shapes.basics.utils import ReaderHandler
from shapes.designs.smiles import Smiles
from shapes.ioports.ioframe import CellParameters
from shapes.ioports.iogro import groFile
from shapes.ioports.iopdb import pdbFile
from shapes.project.base import BaseAsset, BaseCollection
from shapes.project.files.manager import AppFileManager
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")

# The structure formats the generator reads, in order of preference
STRUCTURE_SUFFIXES = (SGRO, SPDB, SXYZ, SDLP, SDLM)


class Species(BaseAsset):
    """A molecule held as its structure and topology files."""

    @property
    def structure_file_path(self) -> Path | None:
        """The structure file of the species.

        The first suffix of ``STRUCTURE_SUFFIXES`` the species holds is used, so a
        ``.pdb`` beside a ``.gro`` is ignored.

        Returns
        -------
        Path | None
            The one held file of that suffix, or None if the species holds no structure
            file.

        Raises
        ------
        ValueError
            If the species holds several files of that suffix.
        """
        for suffix in STRUCTURE_SUFFIXES:
            path = self.file_with_suffix(suffix)
            if path is not None:
                return path
        return None

    @property
    def topology_file_path(self) -> Path | None:
        """The topology file of the species.

        Returns
        -------
        Path | None
            The one held ``.itp`` file, or None if the species holds none.

        Raises
        ------
        ValueError
            If the species holds several ``.itp`` files.
        """
        return self.file_with_suffix(".itp")

    @property
    def charge(self) -> float | None:
        """Net charge of one molecule, read from the topology file.

        The molecule type read is the one named like the species, or the only one in the
        file.

        Returns
        -------
        float | None
            The charge, or None if the species has no topology file.

        Raises
        ------
        ValueError
            If the topology file holds no molecule type named like the species, and not
            exactly one molecule type either.
        """
        atoms = self._molecule_atoms("charge")
        if atoms is None:
            return None
        # + 0.0 turns -0.0 into 0.0
        return round(sum(float(fields[6]) for fields in atoms), 6) + 0.0

    @property
    def masses(self) -> tuple[float, ...] | None:
        """Atom masses of one molecule, in u and in the topology file's order.

        The molecule type read is the one ``charge`` reads. The mass column of
        ``[ atoms ]`` may be left out, the atom types of the force field giving the
        masses then; those are not read.

        Returns
        -------
        tuple[float, ...] | None
            One mass per atom, or None if the species has no topology file or an atom
            has no mass column.

        Raises
        ------
        ValueError
            If the topology file holds no molecule type named like the species, and not
            exactly one molecule type either.
        """
        atoms = self._molecule_atoms("masses")
        if atoms is None or any(len(fields) < 8 for fields in atoms):
            return None
        return tuple(float(fields[7]) for fields in atoms)

    def _molecule_atoms(self, quantity: str) -> list[list[str]] | None:
        """The ``[ atoms ]`` fields of the species' molecule type in its topology file.

        That is the molecule type named like the species, or the only one in the file.

        Parameters
        ----------
        quantity : str
            What is read from them, such as ``"charge"``, for the error message.

        Returns
        -------
        list[list[str]] | None
            The fields of each atom line, in order, or None if the species has no
            topology file.

        Raises
        ------
        ValueError
            If the topology file holds no molecule type named like the species, and not
            exactly one molecule type either.
        """
        path = self.topology_file_path
        if path is None:
            return None
        molecules = self._itp_atoms(path)
        if self.name in molecules:
            return molecules[self.name]
        if len(molecules) == 1:
            return next(iter(molecules.values()))
        err_msg = (
            f"Can't tell the {quantity} of {self.name} from {path}: "
            f"found {list(molecules)}."
        )
        raise ValueError(err_msg)

    @staticmethod
    def _itp_atoms(path: Path) -> dict[str, list[list[str]]]:
        """Read the atom lines of each molecule type in a GROMACS ``.itp`` file.

        Conditional blocks are read as ``gmx grompp`` reads them when the run defines
        nothing. Included files are not followed.

        Parameters
        ----------
        path : Path
            The ``.itp`` file to read.

        Returns
        -------
        dict[str, list[list[str]]]
            The fields of each ``[ atoms ]`` line, comments removed, in order, by the name
            of its molecule type; only molecule types that have atoms.

        Raises
        ------
        ValueError
            If a line of an ``[ atoms ]`` section has fewer than 7 fields.
        """
        molecules: dict[str, list[list[str]]] = {}
        branches: list[bool] = []  # one per open #ifdef or #ifndef, True while it is read
        defined: set[str] = set()
        section = molecule = ""
        with path.open(encoding="utf-8", errors="replace") as fstream:
            for raw in fstream:
                line = raw.split(";", 1)[0].strip()
                fields = line.lstrip("#").split()
                if line.startswith("#"):
                    directive = fields[0] if fields else ""
                    name = fields[1] if len(fields) > 1 else ""
                    if directive in {"ifdef", "ifndef"}:
                        branches.append((name in defined) == (directive == "ifdef"))
                    elif directive == "else" and branches:
                        branches[-1] = not branches[-1]
                    elif directive == "endif" and branches:
                        branches.pop()
                    elif directive == "define" and all(branches):
                        defined.add(name)
                    elif directive == "undef" and all(branches):
                        defined.discard(name)
                elif not line or not all(branches):
                    continue
                elif line.startswith("["):
                    section = line.strip("[]").strip().lower()
                elif section == "moleculetype":
                    molecule = fields[0]
                    section = ""
                elif section == "atoms":
                    if len(fields) < 7:
                        err_msg = f"Malformed [ atoms ] line in {path}: {raw.strip()!r}"
                        raise ValueError(err_msg)
                    molecules.setdefault(molecule, []).append(fields)
        return molecules


class Solvent(Species):
    """A species that is a solvent.

    It adds nothing to Species; the class name picks the library section it loads
    from and saves to.
    """


class Ion(Species):
    """A species that is an ion.

    It adds nothing to Species; the class name picks the library section it loads
    from and saves to.
    """


class Component(Species):
    """A molecule the structure is built from, held as its structure and topology files.

    Besides its files, a component carries what the structure and sample model need: its
    counter ion and the interior and exterior (back-)bone atom indices.
    """

    _RESIDUE_NAME_LENGTH = 5

    def __init__(
        self,
        counter_ion: Ion | str | None = None,
        mint: int = 0,
        mext: int = 0,
        **kwargs: Any,
    ) -> None:
        """Initialize the component and its counter ion.

        Parameters
        ----------
        counter_ion : Ion | str | None, default=None
            The counter ion, or the name of one to load from the library.
        mint : int, default=0
            Index of the interior (back-)bone atom, closer to the structure center.
        mext : int, default=0
            Index of the exterior (back-)bone atom, farther from the structure center.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.mint: int = mint
        self.mext: int = mext
        self._positions: tuple[Vec3, ...] | None = None
        self._positions_source: tuple[Path, str] | None = None
        if isinstance(counter_ion, str):
            self.counter_ion = Ion.load(counter_ion)
        else:
            self.counter_ion: Ion | None = counter_ion

    @classmethod
    def from_smiles(
        cls,
        name: str,
        smiles: str,
        box: tuple[float, float, float],
        *,
        formula: str | None = None,
        cis: bool = False,
        align_z: bool = False,
        flatten_xz: bool = False,
        extension: str = ".gro",
    ) -> Self:
        """Generate a component's structure from its SMILES string.

        Hydrogens are added. The molecule is centred in *box*, at its centre in a
        ``.gro`` file and at the origin in a ``.pdb`` one. Atoms follow the SMILES
        order, so ``mint`` is 0 and ``mext`` the last atom: write the inner end first.

        Parameters
        ----------
        name : str
            Name of the component, also the residue name in the file, at most 5
            characters.
        smiles : str
            The SMILES string of one molecule of two atoms or more.
        box : tuple[float, float, float]
            Box lengths along X, Y and Z, in nm.
        formula : str | None, default=None
            Chemical formula for the file's title line. None takes *name*.
        cis : bool, default=False
            Kink C=C double bonds as cis instead of trans.
        align_z : bool, default=False
            Rotate the molecule so a terminal bond lies along Z.
        flatten_xz : bool, default=False
            Flatten the aligned molecule into the XZ plane, with *align_z* only.
        extension : str, default=".gro"
            Format of the structure file, ``.gro`` or ``.pdb``.

        Returns
        -------
        Self
            A new, unsaved component holding the structure file as ``<name><extension>``.

        Raises
        ------
        ValueError
            If *extension* is neither ``.gro`` nor ``.pdb``, *name* is longer than 5
            characters, or *smiles* can't be built into a molecule with finite coordinates.
        """
        if extension not in {".gro", ".pdb"}:
            err_msg = f"Can't write a SMILES structure as {extension}, only as .gro or .pdb"
            raise ValueError(err_msg)
        if len(name) > cls._RESIDUE_NAME_LENGTH:
            err_msg = (
                f"Name {name} is longer than {cls._RESIDUE_NAME_LENGTH} characters, the residue"
                " name length in .gro and .pdb files"
            )
            raise ValueError(err_msg)
        try:
            molecule = Smiles(smile=smiles, name=name).getMolecule(
                smile=smiles,
                aname=name,
                dbkinks=["C"] if cis else [],
                addHatoms=True,
                alignZ=align_z,
                is_flatxz=flatten_xz,
            )
        except Exception as err:
            err_msg = f"Can't build {name} from SMILES {smiles}: {err}"
            raise ValueError(err_msg) from err
        if any(math.isnan(coordinate) for atom in molecule for coordinate in atom.getRvec()):
            err_msg = f"Building {name} from SMILES {smiles} gave NaN coordinates"
            raise ValueError(err_msg)
        molecules = MoleculeSet(0, 0, sname=formula or name, stype="output")
        molecules.addItem(molecule)
        molecules.moveBy(-molecules.getRcog(isupdate=True))
        cell = CellParameters()
        cell.dims_from_vec(Vec3(*box) * 10.0)  # nm -> angstrom, as SMILES coordinates
        component = cls(name=name)
        path = AppFileManager().locate_asset_dir(component) / f"{name}{extension}"
        writer, scale = (groFile, 0.1) if extension == ".gro" else (pdbFile, 1.0)
        writer(path, "w").writeOutMols({
            "header": f"{formula or name} from SMILES {smiles}",
            "molsout": [molecules],
            "simcell": cell,
            "lscale": scale,
        })
        component.paths = [path]
        component.mext = len(molecule) - 1
        return component

    @property
    def number_of_atoms(self) -> int | None:
        """Number of atoms in one molecule, read from the structure file.

        The molecule counted is the first one whose residue name is the component's name.

        Returns
        -------
        int | None
            The atom count, or None if the component has no structure file or nothing is
            read from it.
        """
        positions = self._atom_positions()
        if positions is None:
            return None
        return len(positions)

    @property
    def bone(self) -> tuple[int, int] | None:
        """Interior and exterior (back-)bone atom indices the structure is built with.

        While ``mint`` equals ``mext`` (unset), the bone runs from the last atom to the
        first, as in files that start with the head group.

        Returns
        -------
        tuple[int, int] | None
            ``(mint, mext)``, or None if unset and no molecule of two atoms or more is read.
        """
        if self.mint != self.mext:
            return self.mint, self.mext
        number_of_atoms = self.number_of_atoms
        if number_of_atoms is None or number_of_atoms < 2:
            return None
        return number_of_atoms - 1, 0

    @property
    def bone_length(self) -> float | None:
        """Distance between the interior and exterior (back-)bone atoms, in nm.

        It is measured on the first molecule whose residue name is the component's name,
        between the atoms ``bone`` gives, so it is not the length of the whole molecule.

        Returns
        -------
        float | None
            The distance, or None if there is no bone or no molecule is read.
        """
        bone = self.bone
        positions = self._atom_positions()
        if bone is None or positions is None:
            return None
        mint, mext = bone
        return abs(positions[mext] - positions[mint])

    @property
    def molecule_length(self) -> float | None:
        """Distance between the first and the last atom of the molecule, in nm.

        It is measured on the first molecule whose residue name is the component's name.
        Unlike ``bone_length``, it does not depend on ``mint`` and ``mext``: the sizes of a
        structure take it as the molecule's length.

        Returns
        -------
        float | None
            The distance, or None if no molecule of two atoms or more is read.
        """
        positions = self._atom_positions()
        if positions is None or len(positions) < 2:
            return None
        return abs(positions[-1] - positions[0])

    def _atom_positions(self) -> tuple[Vec3, ...] | None:
        """Atom positions of the molecule, read once per structure file and name.

        The molecule read is the first one whose residue name is the component's name. The
        file is read again only after the structure file or the name has changed.

        Returns
        -------
        tuple[Vec3, ...] | None
            The positions in nm, in atom order, or None if the component has no structure
            file or nothing is read from it.
        """
        path = self.structure_file_path
        if path is None:
            return None
        source = (path, self.name)
        if self._positions_source != source:
            molecule_sets = ReaderHandler().read_input(
                CellParameters(),
                InputOptions(str(path)),
                (self.name,),
                (),
            )
            self._positions = (
                tuple(atom.getRvec() for atom in molecule_sets[0].items[0].items)
                if molecule_sets
                else None
            )
            self._positions_source = source
        return self._positions

    def show(self) -> nglview.NGLWidget | None:
        """Render the structure file in a Jupyter notebook with NGLView.

        The default representations are replaced by a ball+stick one of the atoms the
        component's name selects.

        Returns
        -------
        nglview.NGLWidget | None
            The widget, or None if the component has no structure file (a warning is logged)
            or the call is made outside IPython.

        Raises
        ------
        NotImplementedError
            If the call is made in an IPython shell other than a Jupyter kernel.
        """
        if self.structure_file_path is None:
            logger.warning("Nothing to show")
            return None
        shell = self._ipython_shell()
        if shell is None:
            return None
        if shell != "ZMQInteractiveShell":
            raise NotImplementedError
        view = nglview.show_structure_file(str(self.structure_file_path))
        view.clear_representations()
        view.add_representation("ball+stick", selection=self.name, radius=0.25)
        return view

    @staticmethod
    def _ipython_shell() -> str | None:
        """Name the class of the running IPython shell.

        Returns
        -------
        str | None
            The shell's class name, or None outside IPython.
        """
        try:
            return get_ipython().__class__.__name__
        except NameError:
            return None


class Lipid(Component):
    """A component that is a lipid.

    It adds nothing to Component; the class name picks the library section it loads from
    and saves to.
    """


class Surfactant(Component):
    """A component that is a surfactant.

    It adds nothing to Component; the class name picks the library section it loads from
    and saves to.
    """


class Components(BaseCollection[Component]):
    """A collection of components, unique by name by default."""

    def __init__(self, **kwargs: Any) -> None:
        """Initialize the collection.

        Parameters
        ----------
        **kwargs : Any
            Passed on to the parent initializer. ``uniques`` defaults to True here, unlike
            in BaseCollection, so adding a component under a held name, or renaming one
            to it, raises ValueError.
        """
        uniques = kwargs.pop("uniques", True)
        super().__init__(uniques=uniques, **kwargs)


class BufferComponent(BaseAsset):
    """Something dissolved in the buffer at a molar concentration.

    Attributes
    ----------
    PARTICLES_PER_NM3_AT_1M : float, default=0.602214076
        Particles per nm³ at 1 mol/L: 6.02214076e23 per 1e24 nm³.
    """

    PARTICLES_PER_NM3_AT_1M: float = 0.602214076

    def __init__(self, concentration: float = 0.0, **kwargs: Any) -> None:
        """Initialize the buffer component with its concentration.

        Parameters
        ----------
        concentration : float, default=0.0
            Molar concentration in the buffer, in mol/L.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.concentration = concentration

    @property
    def concentration(self) -> float:
        """Molar concentration in the buffer, in mol/L.

        Returns
        -------
        float
            The concentration, 0 or more.
        """
        return self._concentration

    @concentration.setter
    @typechecked
    def concentration(self, value: float) -> None:
        """Set the molar concentration in the buffer.

        Parameters
        ----------
        value : float
            The concentration in mol/L, 0 or more.

        Raises
        ------
        ValueError
            If *value* is negative.
        """
        if value < 0:
            err_msg = f"A concentration can't be negative, got {value}"
            raise ValueError(err_msg)
        self._concentration = float(value)

    @classmethod
    def formula_units(cls, concentration: float, volume_nm3: float) -> int:
        """Count the formula units at a molar concentration in a volume.

        Parameters
        ----------
        concentration : float
            Molar concentration, in mol/L.
        volume_nm3 : float
            Volume, in nm³.

        Returns
        -------
        int
            The count, rounded to the nearest integer, a half going to the even one.
        """
        return round(cls.PARTICLES_PER_NM3_AT_1M * concentration * volume_nm3)


class Salt(BufferComponent):
    """A salt dissolved in the buffer, held as its cation and anion."""

    def __init__(
        self,
        cation: Ion | str | None = None,
        cation_count: int = 1,
        anion: Ion | str | None = None,
        anion_count: int = 1,
        **kwargs: Any,
    ) -> None:
        """Initialize the salt with its ions and their counts per formula unit.

        Parameters
        ----------
        cation : Ion | str | None, default=None
            The positive ion, or the name of one to load from the library.
        cation_count : int, default=1
            Number of cations in one formula unit.
        anion : Ion | str | None, default=None
            The negative ion, or the name of one to load from the library.
        anion_count : int, default=1
            Number of anions in one formula unit.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.cation = cation
        self.cation_count = cation_count
        self.anion = anion
        self.anion_count = anion_count

    @property
    def cation(self) -> Ion | None:
        """The positive ion of the salt.

        Returns
        -------
        Ion | None
            The ion, or None while it is not set.
        """
        return self._cation

    @cation.setter
    def cation(self, value: Ion | str | None) -> None:
        """Set the positive ion of the salt.

        An ion whose charge can't be read from a topology file is taken as it is.

        Parameters
        ----------
        value : Ion | str | None
            The ion, or the name of one to load from the library. None unsets it.

        Raises
        ------
        ValueError
            If the charge of the ion is not positive.
        """
        if isinstance(value, str):
            value = Ion.load(value)
        try:
            charge = None if value is None else value.charge
        except ValueError:
            charge = None
        if charge is not None and charge <= 0:
            err_msg = f"A cation must be positively charged, but {value.name} has {charge:+g}."
            raise ValueError(err_msg)
        self._cation = value

    @property
    def anion(self) -> Ion | None:
        """The negative ion of the salt.

        Returns
        -------
        Ion | None
            The ion, or None while it is not set.
        """
        return self._anion

    @anion.setter
    def anion(self, value: Ion | str | None) -> None:
        """Set the negative ion of the salt.

        An ion whose charge can't be read from a topology file is taken as it is.

        Parameters
        ----------
        value : Ion | str | None
            The ion, or the name of one to load from the library. None unsets it.

        Raises
        ------
        ValueError
            If the charge of the ion is not negative.
        """
        if isinstance(value, str):
            value = Ion.load(value)
        try:
            charge = None if value is None else value.charge
        except ValueError:
            charge = None
        if charge is not None and charge >= 0:
            err_msg = f"An anion must be negatively charged, but {value.name} has {charge:+g}."
            raise ValueError(err_msg)
        self._anion = value

    @property
    def cation_count(self) -> int:
        """Number of cations in one formula unit.

        Returns
        -------
        int
            The count, 1 or more.
        """
        return self._cation_count

    @cation_count.setter
    @typechecked
    def cation_count(self, value: int) -> None:
        """Set the number of cations in one formula unit.

        Parameters
        ----------
        value : int
            The count, 1 or more.

        Raises
        ------
        ValueError
            If *value* is below 1.
        """
        if value < 1:
            err_msg = f"A formula unit holds at least one cation, got {value}"
            raise ValueError(err_msg)
        self._cation_count = value

    @property
    def anion_count(self) -> int:
        """Number of anions in one formula unit.

        Returns
        -------
        int
            The count, 1 or more.
        """
        return self._anion_count

    @anion_count.setter
    @typechecked
    def anion_count(self, value: int) -> None:
        """Set the number of anions in one formula unit.

        Parameters
        ----------
        value : int
            The count, 1 or more.

        Raises
        ------
        ValueError
            If *value* is below 1.
        """
        if value < 1:
            err_msg = f"A formula unit holds at least one anion, got {value}"
            raise ValueError(err_msg)
        self._anion_count = value

    @property
    def charge(self) -> float | None:
        """Net charge of one formula unit.

        Returns
        -------
        float | None
            The charge, 0.0 for a neutral salt, or None while an ion or its charge is
            missing.
        """
        if self.cation is None or self.anion is None:
            return None
        cation_charge, anion_charge = self.cation.charge, self.anion.charge
        if cation_charge is None or anion_charge is None:
            return None
        return self.cation_count * cation_charge + self.anion_count * anion_charge


class BufferComponents(BaseCollection[BufferComponent]):
    """A collection of buffer components, unique by name by default."""

    def __init__(self, **kwargs: Any) -> None:
        """Initialize the collection.

        Parameters
        ----------
        **kwargs : Any
            Passed on to the parent initializer. ``uniques`` defaults to True here, unlike
            in BaseCollection, so adding a buffer component under a held name, or renaming
            one to it, raises ValueError.
        """
        uniques = kwargs.pop("uniques", True)
        super().__init__(uniques=uniques, **kwargs)


class Buffer(BaseAsset):
    """The solvent of a sample model and what is dissolved in it."""

    @typechecked
    def __init__(
        self,
        solvent: Solvent | None = None,
        components: BufferComponents | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the buffer with its solvent and components.

        Parameters
        ----------
        solvent : Solvent | None, default=None
            The solvent the model is solvated in. None takes no solvent.
        components : BufferComponents | None, default=None
            What is dissolved in the solvent. None takes a new empty collection.
        **kwargs : Any
            Passed on to the parent initializer.
        """
        super().__init__(**kwargs)
        self.solvent: Solvent | None = solvent
        self.components: BufferComponents = (
            components if components is not None else BufferComponents()
        )
