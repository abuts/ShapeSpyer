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
#                                                 #
#  Contrib: Dr Saul Beck (c) 2024                #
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
from typing import Dict, List, Union, Type
from dataclasses import dataclass
from math import fmod
from Cython.Compiler.Naming import self_cname

from shapes.ioports.iofiles import ioFile

# TODO - Add / Fix docstrings
# TODO - Format / clean up code
# TODO - Move into separate classes?


@dataclass
class TopologyParameters:
    """Data class to store topology parameters."""

    # TODO Do we need to handle more info?

    molecule: str = ""
    nrexcl: int = 3
    atoms: List[Dict] = None
    bonds: List[Dict] = None
    angles: List[Dict] = None
    dihedrals: List[Dict] = None
    impropers: List[Dict] = None
    remarks: List[str] = None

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

# end of class TopologyParameters


class Topology(ioFile, ABC):
    """
    Abstract base class for topologies - Using ioFile interface.

    This class defines the interface and functionality that all topology implementations
    must provide. It handles reading, writing ...  storing the data in the class"""

    _topology_types = {}  # Registry for topology implementations

    def __init__(self, fpath: Union[str, Path, None] = None, mode: str = "r"):
        """Initialise base topology attributes and iofile attributes"""

        self._parameters = TopologyParameters()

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

    @property
    def atoms(self) -> List[Dict]:
        """Get atoms dictionary."""
        return self._parameters.atoms

    @property
    def beads(self) -> List[Dict]:
        """Get atoms dictionary."""
        return self._parameters.atoms

    @property
    def bonds(self) -> List[Dict]:
        """Get bonds list."""
        return self._parameters.bonds

    @bonds.setter
    def bonds(self, value):
        """Set the bonds dictionary."""
        self._parameters.bonds = value

    @property
    def angles(self) -> List[Dict]:
        """Get angles list."""
        return self._parameters.angles

    @property
    def dihedrals(self) -> List[Dict]:
        """Get dihedrals list."""
        return self._parameters.dihedrals

    @property
    def impropers(self) -> List[Dict]:
        """Get impropers list."""
        return self._parameters.impropers

    @property
    def residues(self) -> List[Dict]:
        """Get the residues dictionary."""
        unique_residues = {}
        for atom in self._parameters.atoms:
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
        for atom in self._parameters.atoms:
            res_name = atom.get("residue", {}).get("name", "")
            if res_name not in seen:
                seen.add(res_name)
                names.append(res_name)
        return names

    @classmethod
    def register_topology_type(cls, extension: str):
        """
        Decorator to register topology implementations.

        For example: @Topology.register_topology_type('.itp')

        Parameters
        ----------
        extension : str
            File extension to associate with this topology type (e.g., '.itp')

        Returns
        -------
        callable
            Decorator function that registers the topology class
        """

        def decorator(topology_class: Type["Topology"]):
            cls._topology_types[extension.lower()] = topology_class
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
        extension = fpath.suffix.lower()

        topology_class = cls._topology_types.get(extension)
        if topology_class is None:
            supported = ", ".join(cls._topology_types.keys())
            raise ValueError(
                f"Unsupported file type: {extension}. "
                f"Supported types are: {supported}"
            )

        return topology_class(fpath, mode)
    # end of Topology.from_file()

    @abstractmethod
    def read(self) -> None:
        """Read the entire topology file."""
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
        Read the ITP file and parse its contents.

        Reads and processes all sections including atoms, bonds, angles, dihedrals,
        and impropers. Stores the data in the appropriate class attributes.
        """

        self._parameters = TopologyParameters()
        try:
            if not self.is_open():
                self.open("r")

            if self._fio is None:
                raise IOError("File handle is None")

            itp_content = self._fio.read()
            current_section = ""

            for line in itp_content.split("\n"):
                line = line.strip()

                # Skip empty lines and comments
                if not line or line.startswith(";"):
                    continue

                # Check for section headers
                if line.startswith("["):
                    current_section = line.strip("[]").strip()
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
                        self._parse_indices(line, 2, self._parameters.bonds)
                    except ValueError:
                        print(f"Warning: Error processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 2, self._parameters.bonds)
                    # self._parse_bonds(line)
                elif current_section == "angles":
                    try:
                        self._parse_indices(line, 3, self._parameters.angles)
                    except ValueError:
                        print(f"Warning: Error processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 3, self._parameters.angles)
                    # self._parse_angles(line)
                elif current_section == "dihedrals":
                    try:
                        self._parse_indices(line, 4, self._parameters.dihedrals)
                    except ValueError:
                        print(f"Warning: Error processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 4, self._parameters.dihedrals)
                    # self._parse_dihedrals(line)
                elif current_section == "impropers":
                    try:
                        self._parse_indices(line, 4, self._parameters.impropers)
                    except ValueError:
                        print(f"Warning: Error processing section "
                              f"{current_section}: {str(ValueError)}")
                        continue
                    # self._parse_indices(line, 4, self._parameters.impropers)
                    # self._parse_impropers(line)
                elif current_section == "moleculetype":
                    self._parse_moleculetype(line)
        finally:
            # Required by iofiles class
            if self.is_open():
                self.close()
    # end of ITPTopology.read()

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
            atom_group = parts[ATOM_IDX_GROUP]
        
            self._parameters.atoms.append(
                {
                    "name": atom_name,
                    "type": atom_type,
                    "charge": charge,
                    "mass": mass,
                    "group": atom_group,
                    "residue": {
                        "name": res_name,
                        "indx": res_indx,
                    },
                }
            )
        if is_default_mass_used:
            print("No masses were found in the ITP file... Defaulted to a mass of 1.0")
    # end of ITPTopology._parse_atoms()

    def _parse_indices(self, line: str = "", nids: int = 0,
                           container: List[Dict] = None) -> None:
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
        indices = [int(idx) - 1 for idx in parts[:MIN_FIELDS]]
        fparams = [int(parts[nids])]
        if len(parts) > MIN_FIELDS:
            for p in parts[MIN_FIELDS:]:
                if p[0] == ";" : break
                fparams.append(float(p))

        names = [self._parameters.atoms[idx]["name"] for idx in indices]
        types = [self._parameters.atoms[idx]["type"] for idx in indices]

        if all( -1 < idx < len(names) for idx in indices):
            container.append(
                {
                    "name": "-".join(names),
                    "type": "-".join(types),
                    "indx": tuple(indices[:nids]),
                    "func": fparams,
                }
            )
        # else:
        #     raise IndexError("Indices outside the range {indices}")
    # end of _parse_indices()

    def _parse_moleculetype(self, line: str) -> None:

        MOL_NAME_POS = 0
        NREXCL_POS = 1
        DEFAULT_NREXCL = 3

        parts = line.split()
        if len(parts) >= 2:
            self._parameters.molecule = parts[MOL_NAME_POS]
            try:
                nrexcl = int(parts[NREXCL_POS])
                self._parameters.nrexcl = nrexcl
            except ValueError as e:
                self._parameters.nrexcl = DEFAULT_NREXCL
    # end of ITPTopology._parse_moleculetype()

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
        COMMENT = "; Name            nrexcl\n"

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        mol_name = self._parameters.molecule or "MOL"
        self._fio.write(f"{mol_name:<16} {self._parameters.nrexcl}\n\n")

    def _write_atoms(self) -> None:
        """
        Write [atoms] section to ITP file.

        Notes
        -----
        Format: nr type resnr residue atom cgnr charge mass
        """
        # Section formatting
        HEADER = "[ atoms ]\n"
        COMMENT = (
            ";   id       type  resnr residue  atom   cgnr     charge       mass\n"
        )
        COL_WIDTH = 5

        # Default values
        DEFAULT_RESIDUE_ID = 1
        DEFAULT_MASS = 1.0

        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        for i, atom_data in enumerate(self._parameters.atoms, 1):
            residue_info = atom_data.get("residue", {})
            residue_name = residue_info.get("name", "RES`")
            residie_indx = residue_info.get("indx", 1)

            # Format atom line with consistent spacing
            atom_line = (
                f"{i:>{COL_WIDTH}d} "
                f"{atom_data['type']:<8} "
                f"{residie_indx:>4d} "
                f"{residue_name:<4} "
                f"{atom_data['name']:<6} "
                f"{i:>6d} "
                f"{atom_data['charge']:>10.3f} "
                f"{atom_data.get('mass', DEFAULT_MASS):>10.3f}\n"
            )

            self._fio.write(atom_line)
        self._fio.write("\n")
    # end of ITPTopology._write_atoms()

    def _write_bonds(self) -> None:
        """
        Writes [bonds] section to ITP file.

        Notes
        -----
        Format: ai aj funct length
        """
        # Section formatting
        HEADER = "[ bonds ]\n"
        COMMENT = ";  i  j 	funct 	length 	force.c.\n"
        COL_WIDTH = 8

        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        try:
            for bond in self.bonds:
                idx1, idx2 = bond["indx"]
                bond_line = f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "

                func = 1
                if len(bond["func"]) == 1:
                    func = bond["func"]
                    bond_line += f"{func:>{COL_WIDTH}}\n"
                elif len(bond["func"]) == 3:
                    func, bmean, force = bond["func"]
                    bond_line += f"{func:>{COL_WIDTH}} {bmean:>{COL_WIDTH}} {force:>8.2f}\n"
                else:
                    bond_line += f"{func:>{COL_WIDTH}}\n"

                self._fio.write(bond_line)

        except ValueError as e:
            raise ValueError(f"Bond references undefined atom: {e}")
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
        COMMENT = ";\ti\tj\tk\tfunct\tangle\tforce.c.\n"
        COL_WIDTH = 5
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        for angle in self._parameters.angles:
            idx1, idx2, idx3 =  angle["indx"]

            angle_line = f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} {idx3+1:>{COL_WIDTH}d} "

            func = 1
            if len(angle["func"]) == 1:
                func = angle["func"]
                angle_line += f"{func:>{COL_WIDTH}}\n"
            elif len(angle["func"]) == 3:
                func, amean, force = angle["func"]
                angle_line += f"{func:>{COL_WIDTH}} {amean:>{COL_WIDTH}} {force:>8.2f}\n"
            else:
                angle_line += f"{func:>{COL_WIDTH}}\n"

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
        COMMENT = ";  ai    aj    ak    al funct    params\n"
        COL_WIDTH = 5

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        for dihedral in self._parameters.dihedrals:
            idx1, idx2, idx3, idx4 = dihedral["indx"]

            angle_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
                          f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} ")

            func = 1
            if len(dihedral["func"]) == 1:
                func = dihedral["func"]
                angle_line += f"{func:>{COL_WIDTH}d}\n"
            elif len(dihedral["func"]) == 4:
                func, amean, force1, force2  = dihedral["func"]
                angle_line += f"{func:>{COL_WIDTH}d} {amean:>{COL_WIDTH}f} "
                angle_line += f"{force1:>{COL_WIDTH}f} {force2:>{COL_WIDTH}f}\n"
            else:
                angle_line += f"{func:>{COL_WIDTH}}\n"

            self._fio.write(angle_line)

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
        HEADER = "[ impropers ]\n"
        COMMENT = ";  ai    aj    ak    al funct    params\n"
        COL_WIDTH = 5

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        for improper in self._parameters.impropers:
            idx1, idx2, idx3, idx4 = improper["indx"]

            angle_line = (f"{idx1+1:>{COL_WIDTH}d} {idx2+1:>{COL_WIDTH}d} "
                          f"{idx3+1:>{COL_WIDTH}d} {idx4+1:>{COL_WIDTH}d} ")

            func = 1
            if len(improper["func"]) == 1:
                func = improper["func"]
                angle_line += f"{func:>{COL_WIDTH}d}\n"
            elif len(improper["func"]) == 4:
                func, amean, force1, force2  = improper["func"]
                angle_line += f"{func:>{COL_WIDTH}d} {amean:>{COL_WIDTH}f} "
                angle_line += f"{force1:>{COL_WIDTH}f} {force2:>{COL_WIDTH}f}\n"
            else:
                angle_line += f"{func:>{COL_WIDTH}}\n"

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

        self.segment = None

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
        Read and parse the PSF file content.

        Processes the PSF file sections including header, remarks, atoms, bonds,
        angles, dihedrals, impropers, donors, and acceptors. Also extracts
        molecule and residue information from remarks.

        Raises
        ------
        IOError
            If file handle is None or cannot be opened
        ValueError
            If PSF file format is invalid
        """

        self._parameters = TopologyParameters()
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
            self._parameters.remarks = []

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
                        self._parse_ntitle(line, ntitle_count, expected_ntitle)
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
                            self._parse_indices(line, 2, self._parameters.bonds)
                            # self._parse_bonds(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NTHETA":
                        try:
                            self._parse_indices(line, 3, self._parameters.angles)
                            # self._parse_angles(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NPHI":
                        try:
                            self._parse_indices(line, 4, self._parameters.dihedrals)
                            # self._parse_dihedrals(line)
                        except ValueError:
                            print(f"Warning: Error processing section "
                                  f"{current_section}: {str(ValueError)}")
                            continue

                    elif current_section == "NIMPHI":
                        try:
                            self._parse_indices(line, 4, self._parameters.impropers)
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
                return section_type, 0
        except IndexError:
            # AB: this exception can never occur: '!' is always present in the line
            # AB: due to calling _is_section_header() before this method
            raise IndexError(f"Incomplete section header'{section_type}'!")
            return "", 0
    # end of PSFTopology._parse_header()

    def _parse_ntitle(
        self, line: str, ntitle_count: int, expected_ntitle: int
    ) -> None:
        """
        Process a line from the NTITLE section.

        Parameters
        ----------
        line : str
            Line from NTITLE section
        ntitle_count : int
            Current count of processed title lines
        expected_ntitle : int
            Expected total number of title lines
        """
        if not line.startswith("REMARKS"):
            return

        remark = line.strip()
        self._parameters.remarks.append(remark)

        # Extract segment information
        if "segment" in remark.lower():
            extracted_segment = self._extract_segment_info(remark)
            if extracted_segment:
                self.segment = extracted_segment
    # end of PSFTopology._parse_ntitle()

    def _extract_segment_info(self, remark: str) -> str:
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
    # end of PSFTopology._extract_segment_info()

    def _parse_atoms(self, line: str) -> str:
        """
        Process an atom line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing atom information

        Returnse
        -------
        str
            Atom/atom name if successfully processed, empty string otherwise

        Notes
        -----
        Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
        """
        # AB: NAMD and CHARMM-GUI present PSF files with different column widths!
        # AB: Hence, we assume that the PSF format does not have fixed column width
        #
        # AB: Is segment_id column optional in PSF files?
        # AB: In Valeria's generated PSF file for POPC bilayer it is empty (white space)
        # AB: If column width is not fixed (as we assume), how to handle absence of segment-id?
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
        segment_id = parts[SEGMENT_ID_IDX]

        # AB: allow for empty segment_id (implying that all other fields are shifted)
        noseg_shift = 0
        if not segment_id[0].isalpha():
            segment_id = "    "
            noseg_shift = -1

        residue_id = int(parts[RESIDUE_ID_IDX + noseg_shift])
        residue_name = parts[RESIDUE_NAME_IDX + noseg_shift]
        atom_name = parts[ATOM_NAME_IDX + noseg_shift]
        atom_type = parts[ATOM_TYPE_IDX + noseg_shift]
        charge = float(parts[CHARGE_IDX + noseg_shift])
        mass = float(parts[MASS_IDX + noseg_shift])

        self._parameters.atoms.append(
            {
                "name": atom_name,
                "type": atom_type,
                "charge": charge,
                "mass": mass,
                "segment": segment_id,
                "residue": {
                    "name": residue_name,
                    "indx": residue_id,
                },
            }
        )
        #print(f"Parsed atom: {self._parameters.atoms[-1]}")
        if not self._parameters.molecule:
            self._parameters.molecule = segment_id

        return atom_name
    # end of PSFTopology._parse_atoms()

    def _parse_indices(self, line: str, nids: int = 0, container: List[Dict] = None) -> None:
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
                if all( idx in range(len(self._parameters.atoms)) for idx in indx):
                    names = [self._parameters.atoms[idx]["name"] for idx in indx]
                    types = [self._parameters.atoms[idx]["type"] for idx in indx]
                    container.append(
                        {
                            "name": "-".join(names),
                            "type": "-".join(types),
                            "indx": tuple(indx),
                            "func": [],
                        }
                    )
                else:
                    raise ValueError(f"Read-in atom indices {indx} "
                          f"outside {range(len(self._parameters.atoms))}!\n")
    # end of PSFTopology._parse_indices()

    # def _parse_bonds(self, line: str) -> None:
    #     """
    #     Process a bond line from the PSF file.
    #
    #     Parameters
    #     ----------
    #     line : str
    #         Line containing bond indices
    #     atom_names : list
    #         List of all atom/atom names in order
    #
    #     Notes
    #     -----
    #     Format: Pairs of indices representing bonded atoms
    #     """
    #
    #     # Default parameters for bonds
    #     DEFAULT_BOND_LENGTH = 1.0
    #     DEFAULT_BOND_FUNC = "1"
    #
    #     indices = [int(idx) for idx in line.split()]
    #
    #     if fmod(len(indices), 2) > 0.0:
    #         print(f"\n_parse_angles(): Invalid format for atom indices {indices} "
    #               f"- not multiple of 2!\n")
    #         return
    #
    #     for i in range(0, len(indices), 2):
    #         if i + 1 < len(indices):
    #             indx = [indices[i] - 1, indices[i + 1] - 1] # Convert to 0-based
    #             if all( idx in range(len(self._parameters.atoms)) for idx in indx):
    #                 names = [self._parameters.atoms[idx]["name"] for idx in indx]
    #                 types = [self._parameters.atoms[idx]["type"] for idx in indx]
    #                 self._parameters.bonds.append(
    #                     {
    #                         "name": "-".join(names),
    #                         "type": "-".join(types),
    #                         "indx": tuple(indx),
    #                         "func": [],
    #                     }
    #                 )
    #             else:
    #                 print(f"\n_parse_bonds(): Read-in atom indices {indx} "
    #                       f"outside {range(len(self._parameters.atoms))}!\n")
    # # end of PSFTopology._parse_bonds()
    #
    # def _parse_angles(self, line: str) -> None:
    #     """
    #     Process an angle line from the PSF file.
    #
    #     Parameters
    #     ----------
    #     line : str
    #         Line containing angle indices
    #     atom_names : list
    #         List of all atom/atom names in order
    #
    #     Notes
    #     -----
    #     Format: Triplets of indices representing angle-forming atoms
    #     """
    #
    #     # Default parameters for angles
    #     DEFAULT_ANGLE_VALUE = 180.0  # degrees
    #     DEFAULT_ANGLE_FUNC = "1"     # Harmonic angle
    #
    #     indices = [int(idx) for idx in line.split()]
    #
    #     if fmod(len(indices), 3) > 0.0:
    #         print(f"\n_parse_angles(): Invalid format for atom indices {indices} "
    #               f"- not multiple of 3!\n")
    #         return
    #
    #     for i in range(0, len(indices), 3):
    #         if i + 2 < len(indices):
    #             indx = [indices[j] - 1 for j in range(i, i + 3)]
    #             if all( idx in range(len(self._parameters.atoms)) for idx in indx):
    #                 names = [self._parameters.atoms[idx]["name"] for idx in indx]
    #                 types = [self._parameters.atoms[idx]["type"] for idx in indx]
    #                 self._parameters.angles.append(
    #                     {
    #                         "name": "-".join(names),
    #                         "type": "-".join(types),
    #                         "indx": tuple(indx),
    #                         "func": [],
    #                     }
    #                 )
    #             else:
    #                 print(f"\n_parse_angles(): Read-in atom indices {indx} "
    #                       f"outside {range(len(self._parameters.atoms))}!\n")
    # # end of PSFTopology._parse_angles()
    #
    # def _parse_dihedrals(self, line: str) -> None:
    #     """
    #     Process a dihedral line from the PSF file.
    #
    #     Parameters
    #     ----------
    #     line : str
    #         Line containing dihedral indices
    #     atom_names : list
    #         List of all atom/atom names in order
    #
    #     Notes
    #     -----
    #     Format: Quartets of indices representing dihedral-forming atoms
    #     """
    #     indices = [int(idx) for idx in line.split()]
    #
    #     if fmod(len(indices), 4) > 0.0:
    #         print(f"\n_parse_dihedrals(): Invalid format for atom indices {indices} "
    #               f"- not multiple of 4!\n")
    #         return
    #
    #     for i in range(0, len(indices), 4):
    #         if i + 3 < len(indices):
    #             indx = [indices[j] - 1 for j in range(i, i + 4)]
    #             if all( idx in range(len(self._parameters.atoms)) for idx in indx):
    #                 names = [self._parameters.atoms[idx]["name"] for idx in indx]
    #                 types = [self._parameters.atoms[idx]["type"] for idx in indx]
    #                 self._parameters.dihedrals.append(
    #                     {
    #                         "name": "-".join(names),
    #                         "type": "-".join(types),
    #                         "indx": tuple(indx),
    #                         "func": [],
    #                     }
    #                 )
    #             else:
    #                 print(f"\n_parse_dihedrals(): Read-in atom indices {indx} "
    #                       f"outside {range(len(self._parameters.atoms))}!\n")
    # # end of PSFTopology._parse_dihedrals()
    #
    # def _parse_impropers(self, line: str) -> None:
    #     """
    #     Process a improper line from the PSF file.
    #
    #     Parameters
    #     ----------
    #     line : str
    #         Line containing improper indices
    #     atom_names : list
    #         List of all atom/atom names in order
    #
    #     Notes
    #     -----
    #     Format: Quartets of indices representing improper-forming atoms
    #     """
    #     indices = [int(idx) for idx in line.split()]
    #
    #     if fmod(len(indices), 4) > 0.0:
    #         print(f"\n_parse_impropers(): Invalid format for atom indices {indices} "
    #               f"- not multiple of 4!\n")
    #         return
    #
    #     for i in range(0, len(indices), 4):
    #         if i + 3 < len(indices):
    #             indx = [indices[j] - 1 for j in range(i, i + 4)]
    #             if all( idx in range(len(self._parameters.atoms)) for idx in indx):
    #                 names = [self._parameters.atoms[idx]["name"] for idx in indx]
    #                 types = [self._parameters.atoms[idx]["type"] for idx in indx]
    #                 self._parameters.impropers.append(
    #                     {
    #                         "name": "-".join(names),
    #                         "type": "-".join(types),
    #                         "indx": tuple(indx),
    #                         "func": [],
    #                     }
    #                 )
    #             else:
    #                 print(f"\n_parse_impropers(): Read-in atom indices {indx} "
    #                       f"outside {range(len(self._parameters.atoms))}!\n")
    # # end of PSFTopology._parse_impropers()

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
            if len(self._parameters.remarks) < 1:
                self._parameters.remarks.append(REMARKS_LINE)
            elif "Generated by" not in self._parameters.remarks[-1] :
                self._parameters.remarks.append(REMARKS_LINE)
            # Write header and remarks
            self._fio.write(PSF_HEADER)
            self._fio.write(REMARKS_HEADER)
            for remark in self._parameters.remarks:
                self._fio.write(" " + remark + "\n")
            self._fio.write("\n")
            # Write atoms sectio
            atom_names = [atom["name"] for atom in self._parameters.atoms]

            num_atoms = len(self.atoms)
            self._fio.write(f"{num_atoms:>{COL_WIDTH}} !NATOM\n")
            self._write_atoms()

            # Write bonds section
            self._fio.write(f"\n{len(self.bonds):>{COL_WIDTH}} !NBOND: bonds\n")
            if self.bonds:
                self._write_grouped_items(self.bonds, 4)  # 4 bond pairs per line

            # Write angles section
            self._fio.write(f"\n{len(self.angles):>{COL_WIDTH}} !NTHETA: angles\n")
            if self.angles:
                self._write_grouped_items(self.angles, 3)  # 3 angle triplets per line

            # Sort dihedrals by type

            self._fio.write(f"\n{len(self.dihedrals):>{COL_WIDTH}} !NPHI: dihedrals\n")
            if self.dihedrals:
                self._write_grouped_dihedrals(self.dihedrals)

            self._fio.write(f"\n{len(self.dihedrals):>{COL_WIDTH}} !NIMPHI: impropers\n")
            if self.impropers:
                self._write_grouped_dihedrals(self.impropers)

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

        Parameters
        ----------
        atom_names : list
            List of all atom names to write

        Notes
        -----
        Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
        """
        # Format constants

        DEFAULT_SEGMENT = "MAIN"
        if self.segment == None:
            DEFAULT_SEGMENT = self.segment

        COL_WIDTH = 8
        DEFAULT_RESIDUE_ID = 1
        DEFAULT_MASS = 1.0

        for i, atom in enumerate(self._parameters.atoms, 1):
            segment = atom.get("segment", self.segment \
                               if self.segment is not None else "MAIN")
            residue_info = atom.get("residue", {})
            res_indx = residue_info.get("indx", 1)
            res_name = residue_info.get("name", "RES")
            atom_type = atom.get("type", "")

            atom_line = (
                f"{i:>{COL_WIDTH}} "
                f"{segment:4} "
                f"{res_indx:>4} "
                f"{res_name:4} "
                f"{atom['name']:4} "
                f"{atom_type:4} "
                f"{atom['charge']:10.6f} "
                f"{atom.get('mass', DEFAULT_MASS):10.4f}\n"
            )

            self._fio.write(atom_line)
    # end of PSFTopology._write_atoms()

    def _write_grouped_items(self, items: List[dict], items_per_line: int) -> None:
        """Write grouped items (bonds or angles) to PSF file."""

        line_buffer = []
        COL_WIDTH = 8

        for item in items:
            indices = []
            for key in item:
                if key.startswith("indx"):
                    try:
                        indices = [idx + 1 for idx in item["indx"]]
                    except ValueError:
                        print(
                            f"_write_grouped_items(): Warning! "
                            f"Invalid index value '{item[key]}' "
                            f"for key '{key}' in item: {item}"
                        )
                        continue

            if not indices:
                print(f"_write_grouped_items(): Warning! "
                      f"No valid indices found for: {item}")
                continue

            line_buffer.extend(indices)
            #print(f"Grouped indices: {line_buffer}")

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
    # end of PSFTopology._write_grouped_items()

    def _write_grouped_dihedrals(self, dihedrals: List[Dict]) -> None:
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
                indices = [ idx+1 for idx in dihedral["indx"]]
                if any(idx not in range(1, len(self._parameters.atoms)+1) for idx in indices):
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
    # end of PSFTopology._write_grouped_dihedrals()

# end of class PSFTopology(Topology)
