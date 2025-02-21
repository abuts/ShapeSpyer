"""
.. module:: iotop
   :platform: Linux - NOT TESTED, Windows (WSL Ubuntu) - NOT TESTED
   :synopsis: Topology handling

.. moduleauthor:: Saul Beck <saul.beck[@]stfc.ac.uk>

The module contains classes Topology(iofile, ABC), ITPTopology(Topology) and PSFTopology(Topology)
"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
#  Contrib: MSci Saul Beck (c) 2024              #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.7 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:

from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Dict, List, Union, Tuple, Type #, Optional #, ClassVar
from dataclasses import dataclass, fields, asdict, InitVar #, field, Field
from math import fmod

from pyasn1.type.univ import Boolean

from shapes.ioports.iofiles import ioFile


# TODO - Add / Fix docstrings
# TODO - Format / clean up code
# TODO - Move into separate classes?

# AB: below is the declaration of @dataclass decorator - for reference
# def dataclass(cls: Optional[{__module__, __mro__, __dict__}] = None,  # since ver. 3.7
#               /,
#               *,
#               init: bool = True,   # create __init__ (class constructor)
#               repr: bool = True,   # create __repr__ (class representation)
#               eq: bool = True,     # create __eq__   ('equal' comparison as if it were a tuple of ordered fields)
#               order: bool = False, # create __lt__(), __le__(), __gt__(), and __ge__() methods
#                                    # which compare the class as if it were a tuple of ordered fields.
#               unsafe_hash: bool = False, # hashable in unsafe situations (only logically immutable))
#               frozen: bool = False,  # mutable or not
#               match_args: bool = True), create __match_args__ tuple from the list of parameters
#                                      # to __init__() method (even if __init__() is not generated)
#               kw_only: bool = False, # mark all fields as keyword-only  (self-explanatory). - ver.3.10+
#               slots: bool = False    # generate __slots__ attribute - ver.3.10+
#                                      # and new class will be returned instead of the original one.
#                                      # If __slots__ is already defined in the class, then TypeError is raised.
#               ) -> Union[(cls:{__module__, __mro__, __dict__})->  # possible instantiations by mapping
#               {__module__, __mro__, __dict__},
#               {__module__, __mro__, __dict__}]

# helper functions - <<<

# AB: check for the correspondence between dictionary and fields of a dataclass
def is_valid_dict_for(cls: Type[dataclass],
                      prop_dict: Dict = None,
                      optional: List[str] = None) -> Boolean:
    #prop_dict = vars(cls)
    if not isinstance(prop_dict, dict):
        print(f"{cls.__name__}:: Not a dictionary:\n{prop_dict}\n")
        # raise ValueError(f"Invalid input for dictionary: {prop_dict}\n")
        # let errors be processed outside
        return False
    prop_keys  = prop_dict.keys()
    dict_valid = True
    #cls_fields: Tuple[Field, ...] = fields(cls)
    cls_fields = fields(cls)
    skip_optional = isinstance(optional, list)
    for fld in cls_fields:
        if fld.name in prop_keys:
            if not isinstance(prop_dict[fld.name], fld.type):
                print(f"{cls.__name__}:: Invalid type for key '{fld.name}' in dictionary:\n{prop_dict}\n")
                dict_valid = False
                break
        elif skip_optional and fld.name not in optional:
        #else:
            print(f"{cls.__name__}:: Key '{fld.name}' not found in dictionary:\n{prop_dict}\n")
            dict_valid = False
            break
    if not dict_valid:
        print(f"{cls.__name__}:: Invalid dictionary:\n{prop_dict}\n")
        # raise ValueError(f"Invalid dictionary: {prop_dict}\n")
        # let errors be processed outside
    return dict_valid

# AB: create a (data) class from the given dictionary if it qualifies
def create_from_dict(cls:  Type[dataclass],
                     prop_dict: Dict = None,
                     optional: List[str] = None) -> dataclass:
    if is_valid_dict_for(cls, prop_dict, optional):
        return cls(**prop_dict)
    else:
        raise TypeError(f"Invalid dictionary:\n{prop_dict}\n")
        # return None

# AB: update a dataclass instance from the given dictionary if it qualifies
def update_from_dict(cls: dataclass,
                     prop_dict: Dict = None,
                     optional: List[str] = None) -> dataclass:
    if not isinstance(prop_dict, dict):
        raise ValueError(f"Not a dictionary:\n{prop_dict}\n")
    prop_keys  = prop_dict.keys()
    dict_valid = True
    cls_fields = fields(cls)
    skip_optional = isinstance(optional, list)
    for fld in cls_fields:
        if fld.name in prop_keys:
            if isinstance(prop_dict[fld.name], fld.type):
                # print(f"update_from_dict():: {cls.__name__} "
                #       f"setting '{fld.name}' = {prop_dict[fld.name]}")
                setattr(cls, fld.name, prop_dict[fld.name])
            else:
                dict_valid = False
                raise TypeError(f"Invalid type for key '{fld.name}' in dictionary: {prop_dict}\n")
                # break
        elif skip_optional and fld.name not in optional:
        #else:
            dict_valid = False
            raise TypeError(f"Key '{fld.name}' not found in dictionary: {prop_dict}\n")
            # break
    if not dict_valid:
        raise ValueError(f"Invalid dictionary:\n{prop_dict}\n")
    return cls

# end of helper functions - >>>


@dataclass
class TopProperty(ABC):
    # name: str # = ""
    # type: str # = ""

    # AB: if needed, block instantiating this *abstract* class:
    # def __new__(cls, *args, **kwargs):
    #     if cls == TopProperty: #or cls.__bases__[0] == TopProperty:
    #         raise TypeError("Cannot instantiate abstract class TopProperty.")
    #     return super().__new__(cls)

    @classmethod
    def is_valid_dict(cls, prop_dict: Dict = None, optional: List[str] = None):
        #pass
        return is_valid_dict_for(cls, prop_dict, optional)

    @classmethod
    def from_dict(cls, prop_dict: Dict = None, optional: List[str] = None):
        if is_valid_dict_for(cls, prop_dict, optional):
            return cls(**prop_dict)
        else:
            raise TypeError(f"Invalid dictionary: {prop_dict}\n")
            # return None

    def to_dict(self):
        #from dataclasses import asdict
        return asdict(self)

    def update_from_dict(self, prop_dict: Dict = None, optional: List[str] = None):
        pass

    def __getitem__(self, key: str):
        return getattr(self, key)

    def __setitem__(self, key: str, value: Any = None):
        setattr(self, key, value)

    def get(self, key: str, default: Any = None):
        item = getattr(self, key)
        if item:
            return item
        else:
            return default

    def set(self, key: str, value: Any = None):
        item = setattr(self, key, value)

# end of class TopProperty(ABC)


@dataclass  # (order=True)
class TopAtom(TopProperty):
    name: str     = ""
    type: str     = ""
    mass: float   = 0.0
    charge: float = 0.0
    group:  int   = -1
    residue: Dict = None  # {resname: str, resid: int}
    segment: str = ""     # can only be present in PSF files (but not always!)

    # @classmethod
    # def is_valid_dict(cls, prop_dict: Dict = None, optional = ["segment"]):
    #     return is_valid_dict_for(cls, prop_dict)

    def update_from_dict(self, prop_dict: Dict = None, optional: List[str] = None):
        return update_from_dict(self, prop_dict, optional)

    # def __getitem__(self, key: str): #, default):
    #     item = getattr(self, key)
    #     if item:
    #         return item
    #     else:
    #         return None #default
    #
    # def get(self, key: str, default: Any = None):
    #     item = getattr(self, key)
    #     if item:
    #         return item
    #     else:
    #         return default

# end of dataclass TopAtom


@dataclass
class TopIndices(TopProperty):
    #nids: InitVar[int] # number of indices
    indx: Tuple[int, ...] = None
    func: int = -1  # function index
    fprm: Tuple[float, ...] = None # fundction pamameters
    name: str = ""
    type: str = ""

    # @classmethod
    # def is_valid_dict(cls, prop_dict: Dict = None):
    #     return is_valid_dict_for(cls, prop_dict)

    def update_from_dict(self, prop_dict: Dict = None, optional: List[str] = None):
        return update_from_dict(self, prop_dict, optional)

    def getNindx(self) -> int:
        if isinstance(self.indx, tuple):
            return len(self.indx)
        else:
            return 0

    def getNfprm(self) -> int:
        if isinstance(self.fprm, tuple):
            return len(self.fprm)
        else:
            return 0

# end of dataclass TopIndices


@dataclass
class TopBond(TopIndices):
    #name: str # = ""
    #type: str # = ""
    indx: Tuple[int, int]
    func: List # = [1]  # [int, float, ...]

@dataclass
class TopAngle(TopIndices):
    #name: str # = ""
    #type: str # = ""
    indx: Tuple[int, int, int]
    func: List # = [1]  # [int, float, ...]

@dataclass
class TopDihedral(TopIndices):
    #name: str # = ""
    #type: str # = ""
    indx: Tuple[int, int, int, int]
    func: List # = [1]  # [int, float, ...]


@dataclass
class TopologyParameters:
    """Data class to store topology parameters."""

    # TODO Do we need to handle more info?

    # AB: assuming that 'segment' in PSF is the same as 'molecule' in ITP files
    #segment: str = ""
    molecule: str = ""
    nrexcl: int = 3
    remarks: List[str] = None
    atoms: List[TopAtom] = None
    bonds: List[TopIndices] = None
    angles: List[TopIndices] = None
    dihedrals: List[TopIndices] = None
    impropers: List[TopIndices] = None

    # atoms: List[Dict] = None
    # bonds: List[Dict] = None
    # angles: List[Dict] = None
    # dihedrals: List[Dict] = None
    # impropers: List[Dict] = None

    def __post_init__(self):
        """Initialise empty containers if None so can write to an empty file."""
        self.atoms = self.atoms or []
        self.bonds = self.bonds or []
        self.angles = self.angles or []
        self.dihedrals = self.dihedrals or []
        self.impropers = self.impropers or []
        self.remarks = self.remarks or []

    def __repr__(self):
        indt = '  '
        repr = f"{self.__class__.__qualname__}::\n"
        if len(self.remarks) > 0:
            repr += f"{indt}remarks = [\n"
            for rem in self.remarks:
                repr += f"{indt}{indt}" + "'" + rem + "'"
            repr += f"\n{indt}]\n"
        if len(self.atoms) > 0:
            repr += f"{indt}atoms = [\n"
            for atom in self.atoms:
                repr += f"{indt}{indt}{atom}\n"
                # repr += f"{indt}{indt}" + "{"
                # repr += f"'name': '{atom['name']}', "
                # repr += f"'type': '{atom['type']}', "
                # repr += f"'charge': {atom['charge']}, "
                # repr += f"'mass': {atom['mass']}, "
                # repr += f"'group': {atom['group']}, "
                # repr += f"'residue': {atom['residue']}" + "}\n"
            repr += f"{indt}]\n"
        else:
            repr += f"{indt}atoms = []\n"
        if len(self.atoms) > 0:
            repr += f"{indt}bonds = [\n"
            for bond in self.bonds:
                repr += f"{indt}{indt}{bond}\n"
                # repr += f"{indt}{indt}" + "{"
                # repr += f"'name': '{bond['name']}', "
                # repr += f"'type': '{bond['type']}', "
                # repr += f"'indx': '{bond['indx']}', "
                # repr += f"'func': '{bond['func']}'" + "}\n"
            repr += f"{indt}]\n"
        else:
            repr += f"{indt}bonds = []\n"
        if len(self.angles) > 0:
            repr += f"{indt}angles = [\n"
            for angle in self.angles:
                repr += f"{indt}{indt}{angle}\n"
                # repr += f"{indt}{indt}" + "{"
                # repr += f"'name': '{angle['name']}', "
                # repr += f"'type': '{angle['type']}', "
                # repr += f"'indx': '{angle['indx']}', "
                # repr += f"'func': '{angle['func']}'" + "}\n"
            repr += f"{indt}]\n"
        else:
            repr += f"{indt}angles = []\n"
        if len(self.dihedrals) > 0:
            repr += f"{indt}dihedrals = [\n"
            for dihed in self.dihedrals:
                repr += f"{indt}{indt}{dihed}\n"
                # repr += f"{indt}{indt}" + "{"
                # repr += f"'name': '{dihed['name']}', "
                # repr += f"'type': '{dihed['type']}', "
                # repr += f"'indx': '{dihed['indx']}', "
                # repr += f"'func': '{dihed['func']}'" + "}\n"
            repr += f"{indt}]\n"
        else:
            repr += f"{indt}dihedrals = []\n"
        if len(self.impropers) > 0:
            repr += f"{indt}impropers = [\n"
            for dihed in self.impropers:
                repr += f"{indt}{indt}{dihed}\n"
                # repr += f"{indt}{indt}" + "{"
                # repr += f"'name': '{dihed['name']}', "
                # repr += f"'type': '{dihed['type']}', "
                # repr += f"'indx': '{dihed['indx']}', "
                # repr += f"'func': '{dihed['func']}'" + "}\n"
            repr += f"{indt}]\n"
        else:
            repr += f"{indt}impropers = []\n"
        repr += "\n"
        return repr
    # end of TopologyParameters.__repr__()

# end of dataclass TopologyParameters


class Topology(ioFile, ABC):
    """
    Abstract base class for topologies - Using ioFile interface.

    This class defines the interface and functionality that all topology implementations
    must provide. It handles reading, writing ...  storing the data in the class"""

    _topology_types = {}  # Registry for topology implementations

    def __init__(self, fpath: Union[str, Path, None] = None, mode: str = "r"):
        """Initialise base topology attributes and iofile attributes"""

        self.parameters = TopologyParameters()

        if fpath is not None and len(str(fpath)) > 4 :
            super().__init__(str(fpath), mode)
        else:
            self._fio = None
            self._fname = ""
            self._name = ""
            self._ext = ""
            self._fmode = "r"
            self._is_open = False
            self._is_rmode = False
            self._is_wmode = False
            self._is_amode = False

    def __del__(self):
        """Clean up by closing file if open."""
        if hasattr(self, "_fio") and self._fio is not None:
            self.close()
        if self.parameters:
            del self.parameters

    @property
    def residues(self) -> List[Dict]:
        """Get residues list."""
        unique_residues = {}
        for atom in self.parameters.atoms:
            #atom_dict = atom.to_dict()
            res_info = atom.get("residue", {})
            res_name = res_info.get("name", "")
            res_id = res_info.get("indx", 0)
            key = (res_name, res_id)
            if key not in unique_residues:
                unique_residues[key] = {"name": res_name, "indx": res_id}
        return list(unique_residues.values())

    @property
    def residue_names(self) -> List[str]:
        """Return a list of unique residue names in order of appearance."""
        seen = set()
        names = []
        for atom in self.parameters.atoms:
            res_name = atom.get("residue", {}).get("name", "")
            if res_name not in seen:
                seen.add(res_name)
                names.append(res_name)
        return names

    @property
    #def atoms(self) -> List[Dict]:
    def atoms(self) -> List[TopAtom]:
        """Get atoms list."""
        return self.parameters.atoms

    @atoms.setter
    def atoms(self, vatoms: List[TopAtom]):
        """Set atoms list."""
        self.parameters.atoms = vatoms

    @property
    #def beads(self) -> List[Dict]:
    def beads(self) -> List[TopAtom]:
        """Get beads list (alias -> atoms)."""
        return self.parameters.atoms

    @property
    #def bonds(self) -> List[Dict]:
    def bonds(self) -> List[TopIndices]:
        """Get bonds list."""
        return self.parameters.bonds

    @bonds.setter
    def bonds(self,
              vbonds: List[TopIndices],
              copy = False) -> List[TopIndices]:
        """Set bonds list."""
        if self.is_valid_indx_list(vbonds, 2):
            if copy:
                self.parameters.bonds = vbonds.copy()
            else:
                self.parameters.bonds = vbonds

    @property
    #def angles(self) -> List[Dict]:
    def angles(self) -> List[TopIndices]:
        """Get angles list."""
        return self.parameters.angles

    @angles.setter
    def angles(self,
               vangles: List[TopIndices],
               copy = False) -> List[TopIndices]:
        """Set angles list."""
        if self.is_valid_indx_list(vangles, 3):
            if copy:
                self.parameters.angles = vangles.copy()
            else:
                self.parameters.angles = vangles

    @property
    #def dihedrals(self) -> List[Dict]:
    def dihedrals(self) -> List[TopIndices]:
        """Get dihedrals list."""
        return self.parameters.dihedrals

    @dihedrals.setter
    def dihedrals(self,
                  vangles: List[TopIndices],
                  copy: bool = False) -> List[TopIndices]:
        """Set dihedrals list."""
        if self.is_valid_indx_list(vangles, 4):
            if copy:
                self.parameters.angles = vangles.copy()
            else:
                self.parameters.angles = vangles

    @property
    #def impropers(self) -> List[Dict]:
    def impropers(self) -> List[TopIndices]:
        """Get impropers list."""
        return self.parameters.impropers

    @impropers.setter
    def impropers(self,
                  vangles: List[TopIndices],
                  copy: bool = False) -> List[TopIndices]:
        """Set impropers list."""
        if self.is_valid_indx_list(vangles, 4):
            if copy:
                self.parameters.angles = vangles.copy()
            else:
                self.parameters.angles = vangles

    def is_valid_indx_list(self,
                           props: List[TopIndices],
                           nidx: int = 2) -> bool:
        is_valid = ( isinstance(props, list) and len(props) > 0 )
        if is_valid:
            for vprop in props:
                tprop = vprop #.copy()
                if isinstance(vprop, dict):
                    tprop = TopIndices(**vprop)
                if not self.is_valid_indx(tprop, nidx):
                    is_valid = False
                    break
        else:
            is_valid = False
            raise ValueError(f"Invalid atom indices list: {props}")
        return is_valid

    def is_valid_indx(self, topProp: TopIndices = None, nidx: int = 2) -> bool:
        is_valid = isinstance(topProp, TopIndices)
        if not is_valid:
            raise TypeError(f"Not a TopIndices: {topProp}")
        if len(topProp.indx) != nidx:
            raise TypeError(f"Invalid number of indices: "
                            f"{len(topProp.indx)} =/= {nidx}")
        if isinstance(self.parameters.atoms, list) and len(self.parameters.atoms) > 0:
            if any(idx not in range(len(self.atoms)) for idx in topProp.indx):
                is_valid = False
                raise ValueError(f"Indices: {topProp.indx} "
                                 f"out of {range(len(self.atoms))}")
                #raise ValueError(f"Indices: {topProp['indx']} out of {range(len(self.atoms))}")
            elif topProp.name and any(self.atoms[idx].name not in topProp.name for idx in topProp.indx):
                is_valid = False
                raise ValueError(f"Invalid property name: "
                                 f"'{topProp.name}' (no atom matches it)")
            elif topProp.type and any(self.atoms[idx].type not in topProp.type for idx in topProp.indx):
                is_valid = False
                raise ValueError(f"Invalid property type: "
                                 f"'{topProp.type}' (no atom matches it)")
        else:
            is_valid = False
            raise TypeError(f"Invalid atom list: {self.parameters.atoms}")
        return is_valid

    @classmethod
    def register_topology_type(cls, fext: str):
        """
        Decorator to register topology implementations.

        For example: @Topology.register_topology_type('.itp')

        Parameters
        ----------
        fext : str
            File extension to associate with this topology type (e.g., '.itp')

        Returns
        -------
        callable
            Decorator function that registers the topology class
        """

        def decorator(topology_class: Type["Topology"]):
            cls._topology_types[fext.lower()] = topology_class
            return topology_class

        return decorator
    # end of Topology.register_topology_type()

    @classmethod
    def from_file(cls, fpath: Union[str, Path], mode: str = "r") -> "Topology":
        """
        Factory method to create topology from file.

        Parameters
        ----------
        fpath : Union[str, Path]
            Path to the topology file
        mode : str
            File mode ('r' for read, 'w' for write)

        Returns
        -------
        Topology
            Appropriate topology instance for the file type

        Raises
        ------
        ValueError
            If the file type is not supported
        """
        fpath = Path(fpath).resolve()
        fext  = fpath.suffix.lower()

        topology_class = cls._topology_types.get(fext)
        if topology_class is None:
            supported = ", ".join(cls._topology_types.keys())
            raise ValueError(
                f"Unsupported file type: {fext}. "
                f"Supported types are: {supported}"
            )

        return topology_class(fpath, mode)
    # end of Topology.from_file()

    @abstractmethod
    def read(self) -> None:
        """Read the topology file."""
        pass

    @abstractmethod
    def write(self) -> None:
        """Write the topology to file."""
        pass

# end of class Topology(ioFile, ABC)


@Topology.register_topology_type(".itp")
class ITPTopology(Topology):
    """
    ITP-specific topology implementation.

    Handles reading and writing of .itp files. Implements all methods required by the Topology
    base class.

    References:

    https://userguide.mdanalysis.org/stable/formats/reference/itp.html
    https://manual.gromacs.org/2024.4/reference-manual/topologies/topology-file-formats.html

    """

    def __init__(self, fpath: Union[str, Path, None] = None, mode: str = "r"):
        """
        Initialise the ITP topology.

        Parameters
        ----------
        fpath : Union[str, Path, None], optional
            Path to the ITP file. If None, creates an empty topology.
        mode : str, optional
            File mode ('r' for read, 'w' for write)

        Raises
        ------
        ValueError
            If fpath is provided and:
            - File extension is not .itp
            - Mode is invalid
        """
        super().__init__(fpath, mode)

        if fpath is not None:
            if Path(fpath).suffix.lower() != ".itp":
                raise ValueError(f"Invalid ITP file extension: {Path(fpath).suffix}")

            # Read file in read mode
            if mode == "r":
                self.read()
                # if not self.is_open():
                #     self.open("r")
                # if self._fio is None:
                #     raise IOError(f"Failed to open file '{self._fname}' for reading")
    # end of ITPTopology.__init__()

    def read(self) -> None:
        """
        Parse the ITP file contents.

        Processes the ITP file sections including:
        atoms, bonds, angles, dihedrals, improper dihedrals.

        Comments (lines starting with ';') are ignored.

        """
        if self.parameters:
            del self.parameters
        self.parameters = TopologyParameters()

        try:
            if not self.is_open():
                self.open("r")

            if self._fio is None:
                raise IOError("File handle is None")

            itp_content = self._fio.read()
            current_section = ""

            count_dihsec = 0
            for line in itp_content.split("\n"):
                line = line.strip()

                # Skip empty lines and comments
                if not line or line.startswith(";"):
                    continue

                # Check for section headers
                if line.startswith("["):
                    current_section = line.strip("[]").strip()
                    if current_section == "dihedrals": count_dihsec +=1
                    continue

                # Parse different sections
                if current_section == "atoms":
                    try:
                        self._parse_atoms(line)
                    except ValueError:
                        print(f"Warning: Error processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_atoms(line)
                elif current_section == "bonds":
                    try:
                        self._parse_indices(line,
                                            self.parameters.bonds, 2)
                    except ValueError:
                        print(f"Warning! ValueError processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 2, self.parameters.bonds)
                    # self._parse_bonds(line)
                elif current_section == "angles":
                    try:
                        self._parse_indices(line,
                                            self.parameters.angles, 3)
                    except ValueError:
                        print(f"Warning! ValueError processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 3, self.parameters.angles)
                    # self._parse_angles(line)
                elif current_section == "dihedrals":
                    try:
                        self._parse_indices(line,
                                            self.parameters.dihedrals, 4)
                    except ValueError:
                        print(f"Warning! ValueError processing section "
                              f"{current_section} {count_dihsec}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 4, self.parameters.dihedrals)
                    # self._parse_dihedrals(line)

                # AB: ITP format does not provide 'impropers' section
                # elif current_section == "impropers":
                #     try:
                #         self._parse_indices(line,
                #                             self.parameters.impropers, 4)
                #     except ValueError:
                #         print(f"Warning! ValueError processing section "
                #               f"{current_section}: {str(ValueError)}")
                #         continue
                #     # self._parse_indices(line, self.parameters.impropers, 4)
                #     # self._parse_impropers(line)
                elif current_section == "moleculetype":
                    self._parse_moleculetype(line)
        finally:
            # Required by iofiles class
            if self.is_open():
                self.close()
    # end of ITPTopology.read()

    def _parse_moleculetype(self, line: str) -> None:

        MOLNAME_IDX = 0
        NREXCLD_IDX = 1
        DEFAULT_NRX = 3

        parts = line.split()
        if len(parts) >= 2:
            self.parameters.molecule = parts[MOLNAME_IDX]
            try:
                nrexcl = int(parts[NREXCLD_IDX])
                self.parameters.nrexcl = nrexcl
            except ValueError:
                print(f"Warning! Setting default Nrexcl = {DEFAULT_NRX}")
                self.parameters.nrexcl = DEFAULT_NRX
    # end of ITPTopology._parse_moleculetype()

    def _parse_atoms(self, line: str) -> None:
        """
        Parse atom entries from the [atoms] section.

        Parameters
        ----------
        line : str
            Line containing atom information

        Notes
        -----
        Format: nr type resnr residue atom cgnr charge mass
        """
        # Atom field indices
        ATOM_IDX_NAME = 4
        ATOM_IDX_TYPE = 1
        ATOM_IDX_CHARGE = 6
        ATOM_IDX_MASS = 7
        ATOM_IDX_RESID = 2
        ATOM_IDX_RESNAME = 3
        ATOM_IDX_GROUP = 5
        MIN_ATOM_FIELDS = 7
        DEFAULT_MASS = 1.0
        is_default_mass_used = False
        parts = line.split()
        if len(parts) >= MIN_ATOM_FIELDS:
            atom_name = parts[ATOM_IDX_NAME]
            atom_type = parts[ATOM_IDX_TYPE]
            charge = float(parts[ATOM_IDX_CHARGE])
            # Some ITP files have mass as a comment at the end of the line; 
            # some like this ;{mass}
            # some like this : {mass}
            try:
                mass = float(parts[ATOM_IDX_MASS]) if len(parts) > ATOM_IDX_MASS else DEFAULT_MASS
            except (ValueError, IndexError):
                try:
                    mass = float(parts[ATOM_IDX_MASS + 1]) if len(parts) > ATOM_IDX_MASS + 1 else DEFAULT_MASS
                except (ValueError, IndexError):
                    is_default_mass_used = True
                    mass = DEFAULT_MASS
            res_indx = int(parts[ATOM_IDX_RESID])
            res_name = parts[ATOM_IDX_RESNAME]
            atom_group = int(parts[ATOM_IDX_GROUP])

            self.parameters.atoms.append(
                TopAtom(
                    name = atom_name,
                    type = atom_type,
                    mass = mass,
                    charge = charge,
                    group = atom_group,
                    segment = "",
                    residue = {
                        "name": res_name,
                        "indx": res_indx
                    }
                )
            )

            # atom_dict = {
            #         "name": atom_name,
            #         "type": atom_type,
            #         "mass": mass,
            #         "charge": charge,
            #         "group": atom_group,
            #         "segment" : "",
            #         "residue": {
            #             "name": res_name,
            #             "indx": res_indx
            #         },
            #     }
            # top_atom = create_from_dict(TopAtom, atom_dict)
            # top_atom = TopAtom()
            # top_atom.from_dict(atom_dict)
            # top_atom = TopAtom.from_dict(atom_dict)
            # print(f"Added: {top_atom}")

            # self.parameters.atoms.append(top_atom)
            # self.parameters.atoms.append(atom_dict)
            # (
                # {
                #     "name": atom_name,
                #     "type": atom_type,
                #     "charge": charge,
                #     "mass": mass,
                #     "group": atom_group,
                #     "segment": "",
                #     "residue": {
                #         "name": res_name,
                #         "indx": res_indx,
                #     },
                # }
            # )
        if is_default_mass_used:
            print("No masses were found in the ITP file... Defaulted to a mass of 1.0")
    # end of ITPTopology._parse_atoms()

    def _parse_indices(self,
                       line: str = "",
                       container: List[TopIndices] = None,
                       nids: int = 0
                       ) -> None:
        """
        Parse sets of indices from either of ITP sections:
        [bonds], [angles], [dihedrals], [impropers].

        Parameters
        ----------
        line : str
            Input line containing indices and function parameters
        container : List[Dict]
            A uniform list of `TopIndices` objects corresponding
            to bonds, angles or dihedrals
        nids : int
            Expected number of indices on the input line to fill in
            `indx` field in `TopIndices` objects

        Raises
        ------
        IOError
            If line contains too few or too many entries, i.e. indices and function parameters

        Notes
        -----
        Format: ai aj [ak [al] ] func mean force_const1 [force_const2]
        """

        parts = line.split()
        MIN_FIELDS = nids + 1
        if MIN_FIELDS > len(parts):
            raise OSError(f"Too few entries on the input line '{line}' "
                          f"({len(parts)} < {nids+1}\n")
        MAX_FIELDS = nids + 3
        if nids > 3:
            MAX_FIELDS += 1
        if len(parts) > MAX_FIELDS and parts[MAX_FIELDS][0] != ";":
                raise OSError(f"Too many entries on the input line '{line}' "
                              f"({len(parts)} > {MAX_FIELDS} )\n")

        # Convert 1-based index to 0-based
        indices = [int(idx) - 1 for idx in parts[:MIN_FIELDS-1]]
        fparams = [int(parts[nids])]
        if len(parts) > MIN_FIELDS:
            for p in parts[MIN_FIELDS:]:
                if p[0] == ";" : break
                fparams.append(float(p))

        names = [self.parameters.atoms[idx].name for idx in indices]
        types = [self.parameters.atoms[idx].type for idx in indices]
        # names = [self.parameters.atoms[idx]["name"] for idx in indices]
        # types = [self.parameters.atoms[idx]["type"] for idx in indices]

        if all( -1 < idx < len(self.parameters.atoms) for idx in indices):
            container.append(
                TopIndices(
                    name = "-".join(names),
                    type = "-".join(types),
                    indx = tuple(indices[:nids]),
                    func = fparams[0],
                    fprm = tuple(fparams[1:])
                )
            )
            # print(f"Added: {container[-1]} (nids = {nids})")
            # container.append(
            #     {
            #         "name": "-".join(names),
            #         "type": "-".join(types),
            #         "indx": tuple(indices[:nids]),
            #         "func": fparams,
            #     }
            # )
        else:
             raise IndexError(f"Indices {indices} outside {range(len(names))} "
                              f"for {names}")
    # end of _parse_indices()

    def write(self) -> None:
        """
        Write the topology to an ITP file.

        Writes all topology information including atoms, bonds, angles,
        dihedrals, and impropers in the .itp format.

        Raises
        ------
        IOError
            If file cannot be opened for writing or file handle is None
        ValueError
            If required data is missing or invalid
        """
        if not self._fio:
            try:
                if self._fname:
                    self.open("w")
                else:
                    raise IOError("No ITP file name specified for writing")
            except IOError as e:
                raise IOError(f"Failed to open ITP file '{self._fname}' "
                              f"for writing: {str(e)}")

        elif self.is_open() and self.is_rmode():
            print(f"Closing and re-opening ITP file for writing ...")
            self.close()

        if not self.is_open():
            self.open("w")

        if self._fio is None:
            raise IOError(f"File handle is None for ITP file '{self._fname}'")

        try:
            # Write header section
            self._write_header()

            # Write moleculetype section
            self._write_moleculetype()

            # Write atoms section if any atoms exist
            if self.atoms:
                self._write_atoms()

            # Write bonds section if any bonds exist
            if self.bonds:
                self._write_bonds()

            # Write angles section if any angles exist
            if self.angles:
                self._write_angles()

            # Write dihedrals sections if any exist
            if self.dihedrals:
                self._write_dihedrals()

            # Write dihedrals sections if any exist
            if self.impropers:
                self._write_impropers()
                # self._write_dihedrals()

        finally:
            if self.is_open():
                self.close()
    # end of ITPTopology.write()

    def _write_header(self) -> None:
        """Write the ITP file header with comments."""
        self._fio.write("; Generated by Shapespyer\n\n")

    def _write_moleculetype(self) -> None:
        """Writes [moleculetype] section."""

        # Format constants
        HEADER = "[ moleculetype ]\n"
        COMMENT = "; name    nrexcl\n"

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        # AB: molecule_type is the same as 'segment_id' in PSF files
        # AB: normally it is also the same as 'residue' in section [ atom ]
        # AB: but can differ from 'residue' in section [ atom ] (think proteins)
        molecule_type = self.parameters.molecule or "MOL"
        self._fio.write(f"{molecule_type:<10} {self.parameters.nrexcl}\n\n")

    def _write_atoms(self) -> None:
        """
        Write [atoms] section to ITP file.

        Notes
        -----
        Format: nr type resnr residue atom cgnr charge mass
        """
        # Section formatting
        HEADER = "[ atoms ]\n"
        COMMENT = ";  id     type resid resnm name cgnr charge mass\n"

        DEFAULT_MASS = "; 1.0"

        resname = self.parameters.molecule or "RES"
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        for i, atom in enumerate(self.parameters.atoms, 1):
            atom_dict = atom.to_dict()
            residue = atom_dict.get("residue", {"name": resname, "indx": 1})
            atom_mass = str(atom_dict.get("mass", DEFAULT_MASS))

            # Format atom line with consistent spacing
            atom_line = (
                f"{i:>5d} "
                f"{atom_dict['type']:>8} "
                f"{residue['indx']:>4d} "
                f"{residue['name']:<4} "
                f"{atom_dict['name']:<4} "
                f"{i:>5d} "
                f"{atom_dict['charge']:>10.5f} "
                f"{atom_mass:>8}\n"
                #f"{atom.get('mass', DEFAULT_MASS):>10.3f}\n"
            )

            self._fio.write(atom_line)
        self._fio.write("\n")
    # end of ITPTopology._write_atoms()

    def _fparams_str(self, func: int = -1, fparams: tuple = None) -> None:
        fline = f"{func:>3} "
        if fparams and isinstance(fparams, tuple): # Union[Tuple, List]):
            for p in fparams:
                fline += "".join('{:>10.4f}'.format(p))
            fline += "\n"
        return fline

    def _write_bonds(self) -> None:
        """
        Writes [bonds] section to ITP file.

        Notes
        -----
        Format: ai aj funct length
        """
        # Section formatting
        HEADER = "[ bonds ]\n"
        COMMENT = ";   ai     aj func    params\n"
        COL_WIDTH = 6

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        for bond in self.bonds:
            idx1, idx2 = bond.indx
            if idx1 < len(self.atoms) and idx2 < len(self.atoms):
                if  self.atoms[idx1].name not in bond.name or \
                    self.atoms[idx2].name not in bond.name:
                    raise ValueError(f"Invalid bond: {bond.name}\n")

                bond_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
                             + self._fparams_str(bond.func, bond.fprm))

                # func = bond.func
                # bond_line += f"{func:>3} "
                # for p in bond.fprm:
                #     bond_line += "".join('{:>10.4f}'.format(p))
                # bond_line += "\n"

                # func = 1
                # if len(bond.func) == 1:
                #     func = bond.func #[0]
                #     bond_line += f"{func:>3}\n"
                # elif len(bond.func) == 3:
                #     func, bmean, force = bond.func
                #     bond_line += f"{func:>3} {bmean:>10.4f} {force:>10.4f}\n"
                # else:
                #     bond_line += f"{func:>3}\n"

                self._fio.write(bond_line)
            else:
                raise ValueError(f"Invalid bond with indices: {idx1}, {idx2}\n")

        # for bond in self.bonds:
        #     idx1, idx2 = bond["indx"]
        #     if idx1 < len(self.atoms) and idx2 < len(self.atoms):
        #         if  self.atoms[idx1]['name'] not in bond['name'] or \
        #             self.atoms[idx2]['name'] not in bond['name']:
        #             raise ValueError(f"Invalid bond: {bond['name']}\n")
        #
        #         bond_line = f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
        #
        #         func = 1
        #         if len(bond["func"]) == 1:
        #             func = bond["func"]
        #             bond_line += f"{func:>3}\n"
        #         elif len(bond["func"]) == 3:
        #             func, bmean, force = bond["func"]
        #             bond_line += f"{func:>3} {bmean:>10.4f} {force:>10.4f}\n"
        #         else:
        #             bond_line += f"{func:>3}\n"
        #
        #         self._fio.write(bond_line)
        #     else:
        #         raise ValueError(f"Invalid bond with indices: {idx1}, {idx2}\n")

        self._fio.write("\n")
    # end of ITPTopology._write_bonds()

    def _write_angles(self) -> None:
        """
        Writes [angles] section to ITP file.

        Notes
        -----
        Format: ai aj ak funct angle force.c
        """
        HEADER = "[ angles ]\n"
        COMMENT = ";   ai     aj     ak func    params\n"
        COL_WIDTH = 6
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        for angle in self.parameters.angles:
            idx1, idx2, idx3 =  angle.indx

            angle_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} {idx3+1:>{COL_WIDTH}d} "
                          + self._fparams_str(angle.func, angle.fprm))

            # func = angle.func
            # if len(angle.fprm) > 0:
            #     angle_line += (f"{func:>3} " +
            #                   "".join('{:>10.4f}{:>10.4f}{:>10.4f}'.format(*angle.fprm)))
            # else:
            #     angle_line += f"{func:>3}\n"

            # func = 1
            # if len(angle.func) == 1:
            #     func = angle.func[0]
            #     angle_line += f"{func:>3d}\n"
            # elif len(angle.func) == 3:
            #     func, amean, force = angle.func
            #     angle_line += f"{func:>3d} {amean:>10.4} {force:>10.4f}\n"
            # else:
            #     angle_line += f"{func:>3d}\n"

        # for angle in self.parameters.angles:
        #     idx1, idx2, idx3 = angle["indx"]
        #
        #     angle_line = f"{idx1 + 1:>{COL_WIDTH}d} {idx2 + 1:>{COL_WIDTH}d} {idx3 + 1:>{COL_WIDTH}d} "
        #
        #     func = 1
        #     if len(angle["func"]) == 1:
        #         func = angle["func"]
        #         angle_line += f"{func:>3d}\n"
        #     elif len(angle["func"]) == 3:
        #         func, amean, force = angle["func"]
        #         angle_line += f"{func:>3d} {amean:>10.4} {force:>10.4f}\n"
        #     else:
        #         angle_line += f"{func:>3d}\n"

            self._fio.write(angle_line)
        self._fio.write("\n")
    # end of ITPTopology._write_angles()

    def _write_dihedrals(self) -> None:
        """
        Writes [dihedrals] section to ITP file.

        Notes
        -----
        Format: ai aj ak al funct phi k
        """
        # Section formatting
        HEADER = "[ dihedrals ]\n"
        COMMENT = "; proper dihedrals\n;   ai     aj     ak     al func    params\n"
        COL_WIDTH = 6

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        for dihedral in self.parameters.dihedrals:
            #idx1, idx2, idx3, idx4 = dihedral["indx"]
            idx1, idx2, idx3, idx4 = dihedral.indx

            angle_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
                          f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} "
                          + self._fparams_str(dihedral.func, dihedral.fprm))

            # func = dihedral.func
            # if len(dihedral.fprm) > 0:
            #     angle_line += (f"{func:>3} " +
            #                   "".join('{:>10.4f}{:>10.4f}{:>10.4f}'.format(*dihedral.fprm)))
            # else:
            #     angle_line += f"{func:>3}\n"

            # func = 1
            # if len(dihedral.func) == 1:
            #     func = dihedral.func[0]
            #     angle_line += f"{func:>3d}\n"
            # elif len(dihedral.func) == 4:
            #     func, amean, force1, force2  = dihedral.func
            #     angle_line += f"{func:>3d} {amean:>10.4f} "
            #     angle_line += f"{force1:>10.4f} {force2:>10.4f}\n"
            # else:
            #     angle_line += f"{func:>3d}\n"

            self._fio.write(angle_line)

        # for dihedral in self.parameters.dihedrals:
        #     idx1, idx2, idx3, idx4 = dihedral["indx"]
        #
        #     angle_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
        #                   f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} ")
        #
        #     func = 1
        #     if len(dihedral["func"]) == 1:
        #         func = dihedral["func"]
        #         angle_line += f"{func:>3d}\n"
        #     elif len(dihedral["func"]) == 4:
        #         func, amean, force1, force2  = dihedral["func"]
        #         angle_line += f"{func:>3d} {amean:>10.4f} "
        #         angle_line += f"{force1:>10.4f} {force2:>10.4f}\n"
        #     else:
        #         angle_line += f"{func:>3d}\n"
        #
        #     self._fio.write(angle_line)

            # func, amean, force1, force2 = dihedral["func"]
            # self._fio.write(
            #     f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
            #     f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} "
            #     f"{func:>{COL_WIDTH}} {amean:>8.2f} {force1:>8.2f} {force2:>8.2f}\n"
            # )
        self._fio.write("\n")
    # end of ITPTopology._write_dihedrals()

    def _write_impropers(self) -> None:
        """
        Writes [impropers] section to ITP file.

        Notes
        -----
        Format: ai aj ak al funct phi k
        """
        # Section formatting
        HEADER = "[ dihedrals ]\n"
        COMMENT = "; improper dihedrals\n;   ai     aj     ak     al func    params\n"
        COL_WIDTH = 6

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        for improper in self.parameters.impropers:
            #idx1, idx2, idx3, idx4 = improper["indx"]
            idx1, idx2, idx3, idx4 = improper.indx

            angle_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
                          f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} "
                          + self._fparams_str(improper.func, improper.fprm))

            # func = improper.func
            # if len(improper.fprm) > 0:
            #     angle_line += (f"{func:>3} " +
            #                   "".join('{:>10.4f}{:>10.4f}{:>10.4f}'.format(*improper.fprm)))
            # else:
            #     angle_line += f"{func:>3}\n"

            # func = 1
            # if len(improper.func) == 1:
            #     func = improper.func[0]
            #     angle_line += f"{func:>3d}\n"
            # elif len(improper.func) == 4:
            #     func, amean, force1, force2  = improper.func
            #     angle_line += f"{func:>3d} {amean:>10.4f} "
            #     angle_line += f"{force1:>10.4f} {force2:>10.4f}\n"
            # else:
            #     angle_line += f"{func:>3d}\n"

            # if len(improper["func"]) == 1:
            #     func = improper["func"]
            #     angle_line += f"{func:>3d}\n"
            # elif len(improper["func"]) == 4:
            #     func, amean, force1, force2  = improper["func"]
            #     angle_line += f"{func:>3d} {amean:>10.4f} "
            #     angle_line += f"{force1:>10.4f} {force2:>10.4f}\n"
            # else:
            #     angle_line += f"{func:>3d}\n"

            self._fio.write(angle_line)

            # func, amean, force1, force2 = improper["func"]
            # self._fio.write(
            #     f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
            #     f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} "
            #     f"{func:>{COL_WIDTH}} {amean:>8.2f} {force1:>8.2f} {force2:>8.2f}\n"
            # )
        self._fio.write("\n")
    # end of ITPTopology._write_impropers()

# end of class ITPTopology(Topology)


@Topology.register_topology_type(".psf")
class PSFTopology(Topology):
    """
    PSF-specific topology implementation.

    Handles reading and writing of .psf files. Implements all methods required by the Topology
    base class.

    References:

    https://www.ks.uiuc.edu/Training/Tutorials/namd/namd-tutorial-win-html/node24.html
    https://charmm-gui.org/?doc=lecture&module=pdb&lesson=6

    """

    def __init__(self, fpath: Union[str, Path, None] = None, mode: str = "r"):
        """
        Initialise the PSF topology.

        Parameters
        ----------
        fpath : Union[str, Path, None], optional
            Path to the PSF file. If None, creates an empty topology.
        mode : str, optional
            File mode ('r' for read, 'w' for write)

        Raises
        ------
        ValueError
            If fpath is provided and:
            - File extension is not .psf
            - Mode is invalid
        """
        super().__init__(fpath, mode)

        if fpath is not None:
            if Path(fpath).suffix.lower() != ".psf":
                raise ValueError(f"Invalid PSF file extension: {Path(fpath).suffix}")

            # Read file if in read mode
            if mode == "r":
                self.read()
                # if not self.is_open():
                #     self.open("r")
                # if self._fio is None:
                #     raise IOError(f"Failed to open file '{self._fname}' for reading")
    # end of PSFTopology.__init__()

    def read(self) -> None:
        """
        Parse the PSF file content.

        Processes the PSF file sections including: header,
        remarks, molecule and residue information (from remarks),
        atoms, bonds, angles, dihedrals, impropers,
        donors, and acceptors.

        Raises
        ------
        IOError
            If file handle is None or cannot be opened
        ValueError
            If PSF file format is invalid
        """
        if self.parameters:
            del self.parameters
        self.parameters = TopologyParameters()

        try:
            if not self.is_open():
                self.open("r")

            if self._fio is None:
                raise IOError(f"File handle is None for PSF file 'self._fname'")

            # Initialise section tracking
            current_section = None
            atoms_seen = 0
            ntitle_count = 0
            expected_ntitle = 0
            atom_names = []  # Track atom names in order

            # Reset parameters
            self.parameters.remarks = []

            for line in self._fio:
                line = line.strip()
                if not line:
                    continue

                # Parse section headers
                if self._is_section_header(line):
                    current_section, count = self._parse_header(line)
                    # AB: count is never used!
                    continue

                # Handle PSF header
                if line.startswith("PSF"):
                    continue

                # Process NTITLE section
                if "NTITLE" in line:
                    try:
                        expected_ntitle = int(line.split()[0])
                    except ValueError:
                        expected_ntitle = 0
                    current_section = "NTITLE"
                    continue

                try:
                    # Handle each section
                    if current_section == "NTITLE":
                        self._parse_ntitle(line) #, ntitle_count, expected_ntitle)
                        ntitle_count += 1
                        if ntitle_count >= expected_ntitle:
                            current_section = None

                    elif current_section == "NATOM":
                        try:
                            atom_name = self._parse_atoms(line)
                            if atom_name:
                                atom_names.append(atom_name)
                                atoms_seen += 1
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NBOND":
                        try:
                            self._parse_indices(line,
                                                self.parameters.bonds, 2)
                            # self._parse_bonds(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NTHETA":
                        try:
                            self._parse_indices(line,
                                                self.parameters.angles, 3)
                            # self._parse_angles(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NPHI":
                        try:
                            self._parse_indices(line,
                                                self.parameters.dihedrals, 4)
                            # self._parse_dihedrals(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NIMPHI":
                        try:
                            self._parse_indices(line,
                                                self.parameters.impropers, 4)
                            # self._parse_impropers(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                except Exception as err:
                    print(f"Warning: Error processing line in section "
                          f"'{current_section}': {str(err)}")
                    continue

        finally:
            if self.is_open():
                self.close()
    # end of PSFTopology.read()

    def _is_section_header(self, line: str) -> bool:
        """
        Check if line is a PSF section header.

        Parameters
        ----------
        line : str
            Line from PSF file to check

        Returns
        -------
        bool
            True if line is a section header, False otherwise
        """
        # PSF file sections
        PSF_SECTIONS = [
            "NATOM",
            "NBOND",
            "NTHETA",
            "NPHI",
            "NIMPHI",
            "NDON",
            "NACC",
            "NGRP",
            "MOLNT",
        ]
        return "!" in line and any(section in line for section in PSF_SECTIONS)
    # end of PSFTopology._is_section_header()

    def _parse_header(self, line: str) -> tuple:  # [str, int]:
        """
        Parse section header to get type and count.

        Parameters
        ----------
        line : str
            PSF section header line

        Returns
        -------
        tuple[str, int]
            Section type and count of entries
        """
        try:
            header_parts = line.split("!")
            count_str = header_parts[0].strip()
            section_type = header_parts[1].split(":")[0].strip()
            try:
                count = int(count_str)
                return section_type, count
            except ValueError:
                raise ValueError(f"No integer count in section header '{section_type}'!")
                #return section_type, 0
        except IndexError:
            # AB: this exception can never occur: '!' is always present in the line
            # AB: due to calling _is_section_header() before this method
            raise IndexError(f"Incomplete section header'{section_type}'!")
            #return "", 0
    # end of PSFTopology._parse_header()

    def _parse_ntitle(self, line: str) -> None:
        """
        Process a line from the NTITLE section.

        Parameters
        ----------
        line : str
            Line from NTITLE section
        """
        if not line.startswith("REMARKS"):
            return

        remark = line.strip()
        self.parameters.remarks.append(remark)

        # AB: molecule_type is the same as 'segment_id' in PSF files
        # AB: normally it is also the same as 'residue' in section [ atom ]
        # AB: but can differ from 'residue' in section [ atom ] (think proteins)
        # Extract segment_id
        if "segment" in remark.lower():
            segment = self._extract_segment(remark)
            if segment:
                self.parameters.molecule = segment
    # end of PSFTopology._parse_ntitle()

    def _extract_segment(self, remark: str) -> str:
        """
        Extract segment information from remarks.

        Parameters
        ----------
        remark : str
            Remark line containing segment information
        """
        try:
            seg_name = remark.split()[1]
            return seg_name
        except IndexError:
            return ""
    # end of PSFTopology._extract_segment()

    def _parse_atoms(self, line: str) -> str:
        """
        Process an atom line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing atom information

        Return
        -------
        str
            Atom/atom name if successfully processed, empty string otherwise

        Notes
        -----
        Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
        """
        # AB: NAMD and CHARMM-GUI present PSF files with different column widths!
        # AB: Hence, we assume that the PSF format does not have fixed column width
        # AB: Segment_id column is optional in PSF files (for LAMMPS)!
        #
        # Atom line format indices
        # AB: commented-out are character columns and respective field widths in NAMD example
        ATOM_ID_IDX = 0  # 0
        #ATOM_ID_WIDTH = 8
        SEGMENT_ID_IDX = 1  # 9
        #SEGMENT_ID_WITH = 4
        RESIDUE_ID_IDX = 2  # 14
        #RESIDUE_ID_WITH = 4
        RESIDUE_NAME_IDX = 3  # 19
        #RESIDUE_NAME_WIDTH = 4
        ATOM_NAME_IDX = 4  # 24
        #ATOM_NATY_WIDTH = 4
        ATOM_TYPE_IDX = 5  # 29
        CHARGE_IDX = 6  # 34
        MASS_IDX = 7  # 45
        MIN_ATOM_FIELDS = 7

        parts = line.split()
        if len(parts) < MIN_ATOM_FIELDS:
            return ""

        atom_id = int(parts[ATOM_ID_IDX])
        segment = parts[SEGMENT_ID_IDX]

        # AB: allow for empty segment_id
        # AB: implying that all other fields are shifted
        noseg_shift = 0
        if not segment[0].isalpha():
            segment = "    "
            noseg_shift = -1

        res_indx = int(parts[RESIDUE_ID_IDX + noseg_shift])
        res_name = parts[RESIDUE_NAME_IDX + noseg_shift]
        atom_name = parts[ATOM_NAME_IDX + noseg_shift]
        atom_type = parts[ATOM_TYPE_IDX + noseg_shift]
        charge = float(parts[CHARGE_IDX + noseg_shift])
        mass = float(parts[MASS_IDX + noseg_shift])

        self.parameters.atoms.append(
            TopAtom(
                name=atom_name,
                type=atom_type,
                mass=mass,
                charge=charge,
                group=atom_id,
                residue={
                    "name": res_name,
                    "indx": res_indx
                },
                segment = segment
            )
        )

        # atom_dict = {
        #                 "name": atom_name,
        #                 "type": atom_type,
        #                 "charge": charge,
        #                 "mass": mass,
        #                 "segment": segment,
        #                 "residue": {
        #                     "name": res_name,
        #                     "indx": res_indx,
        #                 },
        #             }
        # top_atom = TopAtom.from_dict(atom_dict)
        # print(f"PSF read-in: {top_atom}\n")
        #
        # self.parameters.atoms.append(top_atom)
        # self.parameters.atoms.append(
        #     {
        #         "name": atom_name,
        #         "type": atom_type,
        #         "charge": charge,
        #         "mass": mass,
        #         "segment": segment,
        #         "residue": {
        #             "name": residue_name,
        #             "indx": residue_indx,
        #         },
        #     }
        # )
        #print(f"Parsed atom: {self.parameters.atoms[-1]}")

        # AB: molecule_type is the same as 'segment' in PSF files
        # AB: normally it is also the same as 'residue' in section !NATOMS
        # AB: but can differ from 'residue' in section !NATOMS (think proteins)
        # AB: the segment atom belongs to should not redefine molecule(type)
        # if not self.parameters.molecule:
        #     self.parameters.molecule = segment

        return atom_name
    # end of PSFTopology._parse_atoms()

    #def _parse_indices(self, line: str, container: List[Dict] = None, nids: int = 0) -> None:
    def _parse_indices(self,
                       line: str,
                       container: List[TopIndices] = None,
                       nids: int = 0
                       ) -> None:
        """
        Parse sets of indices from either of ITP sections:
        [bonds], [angles], [dihedrals], [impropers].

        Parameters
        ----------
        line : str
            Input line containing indices and function parameters
        nids : int
            Expected number of indices on the input line
        container : List[Dict]
            A list of dictionaries

        Raises
        ------
        IOError
            If line contains too few or too many entries, i.e. indices and function parameters

        Notes
        -----
        Format: ai aj [ak [al] ] func mean force_const1 [force_const2]
        """
        # Default function parameters
        # DEFAULT_FUNC = 1
        # DEFAULT_MEAN = 1.0
        # DEFAULT_FORCE = 1000.0

        parts = line.split()
        indices = [int(idx) for idx in parts]

        if fmod(len(indices), nids) > 0.0:
            raise IOError(f"Incorrect number of atom indices on line '{line}' "
                          f"- not multiple of {nids}!\n")

        inc = nids-1
        for i in range(0, len(indices), nids):
            if i + inc < len(indices):
                # Convert to 0-based indices
                indx = [indices[j] - 1 for j in range(i, i + nids)]
                if all( idx in range(len(self.parameters.atoms)) for idx in indx):

                    names = [self.parameters.atoms[idx].name for idx in indx]
                    types = [self.parameters.atoms[idx].type for idx in indx]
                    # names = [self.parameters.atoms[idx]["name"] for idx in indx]
                    # types = [self.parameters.atoms[idx]["type"] for idx in indx]

                    container.append(
                        TopIndices(
                            name = "-".join(names),
                            type = "-".join(types),
                            indx = tuple(indx),
                            func = -1,
                            fprm = None
                        )
                    )
                    # container.append(
                    #     {
                    #         "name": "-".join(names),
                    #         "type": "-".join(types),
                    #         "indx": tuple(indx),
                    #         "func": [],
                    #     }
                    # )
                else:
                    raise ValueError(f"Read-in atom indices {indx} "
                          f"outside {range(len(self.parameters.atoms))}!\n")
    # end of PSFTopology._parse_indices()

    def write(self) -> None:
        """
        Write PSF file content to output file.

        Creates a PSF format file containing atom definitions, bonds, angles,
        dihedrals, and impropers. Format follows CHARMM PSF specifications.

        Raises
        ------
        IOError
            If file cannot be opened for writing or file handle is None
        ValueError
            If required data is missing or invalid
        """
        if not self._fio:
            try:
                if self._fname:
                    self.open("w")
                else:
                    raise IOError("No PSF file name specified for writing")
            except IOError as e:
                raise IOError(f"Failed to open PSF file '{self._fname}' "
                              f"for writing: {str(e)}")

        elif self.is_open() and self.is_rmode():
            print(f"Closing and re-opening PSF file for writing ...")
            self.close()

        if not self.is_open():
            self.open("w")

        if self._fio is None:
            raise IOError(f"File handle is None for PSF file '{self._fname}'")

        try:
            # PSF format constants
            PSF_HEADER = "PSF\n\n"
            REMARKS_HEADER = "       1 !NTITLE\n"
            REMARKS_LINE = "REMARKS Generated by Shapespyer"
            COL_WIDTH = 8  # Standard column width for PSF format
            if len(self.parameters.remarks) < 1:
                self.parameters.remarks.append(REMARKS_LINE)
            elif "Generated by" not in self.parameters.remarks[-1] :
                self.parameters.remarks.append(REMARKS_LINE)
            # Write header and remarks
            self._fio.write(PSF_HEADER)
            self._fio.write(REMARKS_HEADER)
            for remark in self.parameters.remarks:
                self._fio.write(" " + remark + "\n")
            self._fio.write("\n")
            # Write atoms sectio
            atom_names = [atom.name for atom in self.parameters.atoms]
            #atom_names = [atom["name"] for atom in self.parameters.atoms]

            num_atoms = len(self.atoms)
            self._fio.write(f"{num_atoms:>{COL_WIDTH}} !NATOM\n")
            self._write_atoms()

            # Write bonds section
            self._fio.write(f"\n{len(self.bonds):>{COL_WIDTH}} !NBOND: bonds\n")
            if self.bonds:
                self._write_indices(self.bonds, 4)  # 4 bond pairs per line

            # Write angles section
            self._fio.write(f"\n{len(self.angles):>{COL_WIDTH}} !NTHETA: angles\n")
            if self.angles:
                self._write_indices(self.angles, 3)  # 3 angle triplets per line

            # Sort dihedrals by type

            self._fio.write(f"\n{len(self.dihedrals):>{COL_WIDTH}} !NPHI: dihedrals\n")
            if self.dihedrals:
                self._write_indices(self.dihedrals, 4)  # 4 indices per line
                #self._write_indices_dihedrals(self.dihedrals)

            self._fio.write(f"\n{len(self.impropers):>{COL_WIDTH}} !NIMPHI: impropers\n")
            if self.impropers:
                self._write_indices(self.impropers, 4)  # 4 indices per line
                #self._write_indices_dihedrals(self.impropers)

            # Write empty required sections
            for section in ["NDON: donors", "NACC: acceptors", "NNB"]:
                self._fio.write(f'\n{"0":>{COL_WIDTH}} !{section}\n\n')

        finally:
            if self.is_open():
                self.close()
    # end of PSFTopology.write()

    def _write_atoms(self) -> None:
        """
        Write the atoms section of the PSF file.

        Notes
        -----
        Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
        """
        # Format constants

        if self.parameters.molecule:
            self.parameters.molecule = "MAIN"

        DEFAULT_MASS = 1.0

        for i, atom in enumerate(self.parameters.atoms, 1):
            atom_dict = atom.to_dict()
            segment = atom_dict.get("segment", self.parameters.molecule) # \
                               # if self.parameters.segment is not None else "MAIN")
            residue = atom_dict.get("residue", {"name":"RES", "indx":1})
            atom_mass = atom_dict.get('mass', DEFAULT_MASS)

            atom_line = (f"{i:>8d} "
                         f"{segment:4} "
                         f"{residue['indx']:>4} "
                         f"{residue['name']:4} "
                         f"{atom_dict['name']:4} "
                         f"{atom_dict['type']:4} "
                         f"{atom_dict['charge']:10.6f} "
                         f"{atom_mass:10.4f}\n")
            self._fio.write(atom_line)
    # end of PSFTopology._write_atoms()

    def _write_indices(self, items: List[TopIndices], items_per_line: int) -> None:
        """Write grouped items (bonds, angles, dihedrals or impropers) to PSF file."""

        line_buffer = []
        COL_WIDTH = 8

        for item in items:
            indices = []
            item_dict = item.to_dict()
            for key in item_dict:
                if key.startswith("indx"):
                    try:
                        #indices = [idx + 1 for idx in item.indx]
                        indices = [idx + 1 for idx in item_dict["indx"]]
                    except ValueError:
                        print(f"PSFTopology._write_indices(): Warning! "
                              f"Invalid index value '{item_dict[key]}' "
                              f"for key '{key}' in item: {item_dict}")
                        continue

            if not indices:
                print(f"PSFTopology._write_indices(): Warning! "
                      f"No valid indices found for: {item_dict}")
                continue

            line_buffer.extend(indices)
            #print(f"PSFTopology._write_indices(): Check indices: {line_buffer}")

            num_indices = len(indices)

            if len(line_buffer) >= items_per_line * num_indices:
                self._fio.write(
                    "".join(
                        f"{idx:>{COL_WIDTH}}"
                        for idx in line_buffer[: items_per_line * num_indices]
                    )
                )
                self._fio.write("\n")
                line_buffer = line_buffer[items_per_line * num_indices :]

        # Write remaining items
        if line_buffer:
            self._fio.write("".join(f"{idx:>{COL_WIDTH}}" for idx in line_buffer))
            self._fio.write("\n")
    # end of PSFTopology._write_indices()

    def _write_indices_dihedrals(self, dihedrals: List[TopIndices]) -> None:
        """
        Write dihedral angles (proper or improper) to PSF file.

        Parameters
        ----------
        dihedrals : List[List]
            List of dihedral angles to write

        Raises
        ------
        ValueError
            If atom name is invalid

        Notes
        -----
        Format: Two sets of four atom indices per line
        """
        # Format constants
        COL_WIDTH = 8
        DIHEDRALS_PER_LINE = 2  # Two dihedrals per line
        INDICES_PER_DIHEDRAL = 4

        line_buffer = []

        for dihedral in dihedrals:
            try:
                #indices = [ idx+1 for idx in dihedral["indx"]]
                indices = [ idx+1 for idx in dihedral.indx]
                if any(idx not in range(1, len(self.parameters.atoms) + 1) for idx in indices):
                    raise ValueError(f"Index out of range in dihedral: {dihedral}")

                line_buffer.extend(indices)

                if len(line_buffer) >= DIHEDRALS_PER_LINE * INDICES_PER_DIHEDRAL:
                    self._fio.write(
                        "".join(
                            f"{idx:>{COL_WIDTH}}"
                            for idx in line_buffer[
                                : DIHEDRALS_PER_LINE * INDICES_PER_DIHEDRAL
                            ]
                        )
                    )
                    self._fio.write("\n")
                    line_buffer = line_buffer[
                        DIHEDRALS_PER_LINE * INDICES_PER_DIHEDRAL :
                    ]

            except (ValueError, KeyError) as e:
                raise ValueError(f"Invalid dihedral data: {dihedral}. Error: {e}")

        # Write any remaining dihedrals
        if line_buffer:
            self._fio.write("".join(f"{idx:>{COL_WIDTH}}" for idx in line_buffer))
            self._fio.write("\n")
    # end of PSFTopology._write_indices_dihedrals()

# end of class PSFTopology(Topology)
