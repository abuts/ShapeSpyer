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

from abc import ABC, abstractmethod
from pathlib import Path
from typing import Dict, List, Union, Type
from dataclasses import dataclass

from shapes.ioports.iofiles import ioFile

# TODO - Add / Fix docstrings
# TODO - Format / clean up code
# TODO - Move into separate classes?


@dataclass
class TopologyParameters:
    """Data class to store topology parameters."""

    # TODO Fix class to handle more info

    molecule: str = ""
    nrexcl: int = 3
    beads: List[Dict] = None
    bonds: List[Dict] = None
    angles: List[Dict] = None
    dihedrals: List[Dict] = None
    impropers: List[Dict] = None
    remarks: List[str] = None

    def __post_init__(self):
        """Initialise empty containers if None so can write to an empty file."""
        self.beads = self.beads or []
        self.bonds = self.bonds or []
        self.angles = self.angles or []
        self.dihedrals = self.dihedrals or []
        self.impropers = self.impropers or []
        self.remarks = self.remarks or []


class Topology(ioFile, ABC):
    """
    Abstract base class for topologies - Using ioFile interface.

    This class defines the interface and functionality that all topology implementations
    must provide. It handles reading, writing ...  storing the data in the class"""

    _topology_types = {}  # Registry for topology implementations

    def __init__(self, filepath: Union[str, Path, None] = None, mode: str = "r"):
        """Initialise base topology attributes and iofile attributes"""
        self._parameters = TopologyParameters()
        if filepath is not None:
            super().__init__(str(filepath), mode)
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
    def beads(self) -> List[Dict]:
        """Get beads dictionary."""
        return self._parameters.beads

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
        for bead in self._parameters.beads:
            res_info = bead.get("residue", {})
            res_name = res_info.get("name", "")
            res_id = res_info.get("indx", 0)
            key = (res_name, res_id)
            if key not in unique_residues:
                unique_residues[key] = {"name": res_name, "id": res_id}
        return list(unique_residues.values())

    @property
    def residue_names(self) -> List[str]:
        """Return a list of unique residue names in order of appearance."""
        seen = set()
        names = []
        for bead in self._parameters.beads:
            res_name = bead.get("residue", {}).get("name", "")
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

    @classmethod
    def from_file(cls, filepath: Union[str, Path], mode: str = "r") -> "Topology":
        """
        Factory method to create topology from file.

        Parameters
        ----------
        filepath : Union[str, Path]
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
        filepath = Path(filepath).resolve()
        extension = filepath.suffix.lower()

        topology_class = cls._topology_types.get(extension)
        if topology_class is None:
            supported = ", ".join(cls._topology_types.keys())
            raise ValueError(
                f"Unsupported file type: {extension}. "
                f"Supported types are: {supported}"
            )

        return topology_class(filepath, mode)

    @abstractmethod
    def read(self) -> None:
        """Read the entire topology file."""
        pass

    @abstractmethod
    def write(self) -> None:
        """Write the topology to file."""
        pass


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

    def __init__(self, filepath: Union[str, Path, None] = None, mode: str = "r"):
        """
        Initialise the ITP topology.

        Parameters
        ----------
        filepath : Union[str, Path, None], optional
            Path to the ITP file. If None, creates an empty topology.
        mode : str, optional
            File mode ('r' for read, 'w' for write)

        Raises
        ------
        ValueError
            If filepath is provided and:
            - File extension is not .itp
            - Mode is invalid
        """
        super().__init__(filepath, mode)

        if filepath is not None:
            if Path(filepath).suffix.lower() != ".itp":
                raise ValueError(f"Invalid file extension: {Path(filepath).suffix}")

            # Read file if in read mode
            if mode == "r":
                self.read()

    def read(self) -> None:
        """
        Read the ITP file and parse its contents.

        Reads and processes all sections including atoms, bonds, angles, dihedrals,
        and impropers. Stores the data in the appropriate class attributes.
        """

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
                    self._parse_atoms(line)
                elif current_section == "bonds":
                    self._parse_bonds(line)
                elif current_section == "angles":
                    self._parse_angles(line)
                elif current_section == "dihedrals":
                    self._parse_dihedrals(line)
                elif current_section == "impropers":
                    self._parse_impropers(line)
                elif current_section == "moleculetype":
                    self._parse_moleculetype(line)
        finally:
            # Required by iofiles class
            if self.is_open():
                self.close()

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
        BEAD_IDX_NAME = 4
        BEAD_IDX_TYPE = 1
        BEAD_IDX_CHARGE = 6
        BEAD_IDX_MASS = 7
        BEAD_IDX_RESID = 2
        BEAD_IDX_RESNAME = 3
        BEAD_IDX_GROUP = 5
        MIN_ATOM_FIELDS = 7
        DEFAULT_MASS = 1.0
        is_default_mass_used = False
        parts = line.split()
        if len(parts) >= MIN_ATOM_FIELDS:
            bead_name = parts[BEAD_IDX_NAME]
            bead_type = parts[BEAD_IDX_TYPE]
            charge = float(parts[BEAD_IDX_CHARGE])
            # Some ITP files have mass as a comment at the end of the line; 
            # some like this ;{mass}
            # some like this : {mass}
            try:
                mass = float(parts[BEAD_IDX_MASS]) if len(parts) > BEAD_IDX_MASS else DEFAULT_MASS
            except (ValueError, IndexError):
                try:
                    mass = float(parts[BEAD_IDX_MASS + 1]) if len(parts) > BEAD_IDX_MASS + 1 else DEFAULT_MASS
                except (ValueError, IndexError):
                    is_default_mass_used = True
                    mass = DEFAULT_MASS            
            res_indx = int(parts[BEAD_IDX_RESID])
            res_name = parts[BEAD_IDX_RESNAME]
            bead_group = parts[BEAD_IDX_GROUP]
        
            self._parameters.beads.append(
                {
                    "name": bead_name,
                    "type": bead_type,
                    "charge": charge,
                    "mass": mass,
                    "residue": {
                        "name": res_name,
                        "indx": res_indx,
                    },
                    "group": bead_group,
                }
            )

        if is_default_mass_used:
            print("No masses were found in the ITP file... Defaulted to a mass of 1.0")

    def _parse_bonds(self, line: str) -> None:
        """
        Parse bond entries from the [bonds] section.

        Parameters
        ----------
        line : str
            Line containing bond information

        Notes
        -----
        Format: ai aj funct r k
        """
        # Bond field indices
        BOND_IDX_FIRST = 0
        BOND_IDX_SECOND = 1
        BOND_IDX_FUNC = 2
        BOND_IDX_LENGTH = 3
        BOND_IDX_FORCE = 4
        MIN_BOND_FIELDS = 4

        parts = line.split()
        if len(parts) >= MIN_BOND_FIELDS:
            # Convert 1-based index to 0-based
            idx1, idx2 = int(parts[BOND_IDX_FIRST]) - 1, int(parts[BOND_IDX_SECOND]) - 1
            bfunc = parts[BOND_IDX_FUNC]
            mean = float(parts[BOND_IDX_LENGTH])
            fconst = (
                float(parts[BOND_IDX_FORCE]) if len(parts) > BOND_IDX_FORCE else 0.0
            )

            if idx1 < len(self._parameters.beads) and idx2 < len(
                self._parameters.beads
            ):

                bead1 = self._parameters.beads[idx1]
                bead2 = self._parameters.beads[idx2]
                name1 = bead1["name"]
                name2 = bead2["name"]
                type1 = bead1["type"]
                type2 = bead2["type"]

                self._parameters.bonds.append(
                    {
                        "name": f"{name1}-{name2}",
                        "type": f"{type1}-{type2}",
                        "idx1": idx1,
                        "idx2": idx2,
                        "function": [bfunc, mean, fconst],
                    }
                )

    def _parse_angles(self, line: str) -> None:
        """
        Parse angle entries from the [angles] section.

        Parameters
        ----------
        line : str
            Line containing angle information

        Notes
        -----
        Format: ai aj ak funct theta ktheta
        """
        # Angle field indices
        ANGLE_IDX_FIRST = 0
        ANGLE_IDX_SECOND = 1
        ANGLE_IDX_THIRD = 2
        ANGLE_IDX_FUNC = 3
        ANGLE_IDX_VALUE = 4
        ANGLE_IDX_FORCE = 5
        MIN_ANGLE_FIELDS = 5

        parts = line.split()
        if len(parts) >= MIN_ANGLE_FIELDS:
            # Convert 1-based indices to 0-based
            idx1 = int(parts[ANGLE_IDX_FIRST]) - 1
            idx2 = int(parts[ANGLE_IDX_SECOND]) - 1
            idx3 = int(parts[ANGLE_IDX_THIRD]) - 1
            afunc = parts[ANGLE_IDX_FUNC]
            angle = float(parts[ANGLE_IDX_VALUE])
            force = (
                float(parts[ANGLE_IDX_FORCE]) if len(parts) > ANGLE_IDX_FORCE else 0.0
            )
            if all(idx < len(self._parameters.beads) for idx in [idx1, idx2, idx3]):
                bead1 = self._parameters.beads[idx1]
                bead2 = self._parameters.beads[idx2]
                bead3 = self._parameters.beads[idx3]
                name1 = bead1["name"]
                name2 = bead2["name"]
                name3 = bead3["name"]
                type1 = bead1["type"]
                type2 = bead2["type"]
                type3 = bead3["type"]

                self._parameters.angles.append(
                    {
                        "name": f"{name1}-{name2}-{name3}",
                        "type": f"{type1}-{type2}-{type3}",
                        "idx1": idx1,
                        "idx2": idx2,
                        "idx3": idx3,
                        "function": [afunc, angle, force],
                    }
                )

    def _parse_dihedrals(self, line: str) -> None:
        """
        Parse dihedral entries from the [dihedrals] section.

        Parameters
        ----------
        line : str
            Line containing dihedral information

        Notes
        -----
        Format: ai aj ak al funct phi k mult
        """
        # Dihedral field indices
        DIH_IDX_FUNC = 4
        DIH_IDX_ANGLE = 5
        DIH_IDX_FORCE1 = 6
        DIH_IDX_FORCE2 = 7
        MIN_DIH_FIELDS = 6
        NUM_DIH_ATOMS = 4

        parts = line.split()
        if len(parts) >= MIN_DIH_FIELDS:
            # Convert 1-based indices to 0-based

            indices = [int(idx) - 1 for idx in parts[:NUM_DIH_ATOMS]]
            dfunc = parts[DIH_IDX_FUNC]
            angle = float(parts[DIH_IDX_ANGLE])
            force1 = (
                float(parts[DIH_IDX_FORCE1]) if len(parts) > DIH_IDX_FORCE1 else 0.0
            )
            force2 = (
                float(parts[DIH_IDX_FORCE2]) if len(parts) > DIH_IDX_FORCE2 else 0.0
            )

            names = [self._parameters.beads[idx]["name"] for idx in indices]
            types = [self._parameters.beads[idx]["type"] for idx in indices]
            self._parameters.dihedrals.append(
                {
                    "name": "-".join(names),
                    "type": "-".join(types),
                    "idx1": indices[0],
                    "idx2": indices[1],
                    "idx3": indices[2],
                    "idx4": indices[3],
                    "function": [dfunc, angle, force1, force2],
                }
            )

    def _parse_impropers(self, line: str) -> None:
        """Parse improper dihedral entries from the [impropers] section."""

        DIH_IDX_FUNC = 4
        MIN_DIH_FIELDS = 6
        NUM_DIH_ATOMS = 4

        parts = line.split()
        if len(parts) >= MIN_DIH_FIELDS:
            # Convert 1-based indices to 0-based
            indices = [int(idx) - 1 for idx in parts[:NUM_DIH_ATOMS]]
            ifunc = parts[DIH_IDX_FUNC]
            params = [float(p) for p in parts[DIH_IDX_FUNC + 1 :]]
            bead_names = [bead["name"] for bead in self._parameters.beads]

            if all(idx < len(bead_names) for idx in indices):
                self.impropers.append(
                    [*[bead_names[idx] for idx in indices], ifunc, params]
                )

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
                    raise IOError("No filename specified for writing")
            except IOError as e:
                raise IOError(
                    f"File not opened in write mode and failed to reopen: {str(e)}"
                )

        if not self.is_open():
            self.open("w")

        if self._fio is None:
            raise IOError("File handle is None")

        try:
            # Write header section
            self._write_header()

            # Write moleculetype section
            self._write_moleculetype()

            # Write atoms section if any atoms exist
            if self.beads:
                self._write_atoms_section()

            # Write bonds section if any bonds exist
            if self.bonds:
                self._write_bonds_section()

            # Write angles section if any angles exist
            if self.angles:
                self._write_angles_section()

            # Write dihedrals sections if any exist
            if self.dihedrals:
                self._write_dihedrals_section()

        finally:
            if self.is_open():
                self.close()

    def _write_header(self) -> None:
        """Write the ITP file header with comments."""
        self._fio.write("; Generated by ITPTopology class - Shapespyer\n\n")

    def _write_moleculetype(self) -> None:
        """Write the moleculetype section."""
        # Format constants
        HEADER = "[ moleculetype ]\n"
        COMMENT = "; Name            nrexcl\n"

        self._fio.write(HEADER)
        self._fio.write(COMMENT)

        mol_name = self._parameters.molecule or "MOL"
        self._fio.write(f"{mol_name:<16} {self._parameters.nrexcl}\n\n")

    def _write_atoms_section(self) -> None:
        """
        Write the atoms section.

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
        for i, bead_data in enumerate(self._parameters.beads, 1):
            residue_info = bead_data.get("residue", {})
            residue_name = residue_info.get("name", "RES`")
            residie_indx = residue_info.get("indx", 1)

            # Format atom line with consistent spacing
            atom_line = (
                f"{i:>{COL_WIDTH}d} "
                f"{bead_data['type']:<8} "
                f"{residie_indx:>4d} "
                f"{residue_name:<4} "
                f"{bead_data['name']:<6} "
                f"{i:>6d} "
                f"{bead_data['charge']:>10.3f} "
                f";{bead_data.get('mass', DEFAULT_MASS):>10.3f}\n"
            )

            self._fio.write(atom_line)

        self._fio.write("\n")

    def _write_bonds_section(self) -> None:
        """
        Write the bonds section.

        Notes
        -----
        Format: ai aj funct length
        """
        # Section formatting
        HEADER = "[ bonds ]\n"
        COMMENT = ";  i  j 	funct 	length 	force.c.\n"
        COL_WIDTH = 5

        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        try:
            for bond in self.bonds:
                idx1 = bond["idx1"] + 1
                idx2 = bond["idx2"] + 1
                func, length, force = bond["function"]

                bond_line = (
                    f"{idx1:>{COL_WIDTH}d} {idx2:>{COL_WIDTH}d} "
                    f"{func:>{COL_WIDTH}} {length:>{COL_WIDTH}} "
                    f"{force:>8.2f}\n"
                )

                self._fio.write(bond_line)

        except ValueError as e:
            raise ValueError(f"Bond references undefined bead: {e}")

        self._fio.write("\n")

    def _write_angles_section(self) -> None:
        """
        Write the angles section.
        Notes
        -----
        Format: ai aj ak funct angle force.c
        """
        HEADER = "[ angles ]\n"
        COMMENT = ";\ti\tj\tk\tfunct\tangle\tforce.c.\n"
        COL_WIDTH = 5
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        for angle_data in self._parameters.angles:
            idx1 = angle_data["idx1"] + 1
            idx2 = angle_data["idx2"] + 1
            idx3 = angle_data["idx3"] + 1
            func = angle_data["function"][0]
            func, angle, force = angle_data["function"]

            angle_line = (
                f"{idx1:>{COL_WIDTH}d} {idx2:>{COL_WIDTH}d} "
                f"{idx3:>{COL_WIDTH}d} {func:>{COL_WIDTH}} "
                f"{float(angle):>8.2f} "
                f"{float(force):>8.2f}\n"
            )
            self._fio.write(angle_line)
        self._fio.write("\n")

    def _write_dihedrals_section(self) -> None:
        """
        Write the dihedrals section.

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
            idx1 = dihedral["idx1"] + 1
            idx2 = dihedral["idx2"] + 1
            idx3 = dihedral["idx3"] + 1
            idx4 = dihedral["idx4"] + 1
            func, angle, force1, force2 = dihedral["function"]

            self._fio.write(
                f"{idx1:>{COL_WIDTH}d} {idx2:>{COL_WIDTH}d} {idx3:>{COL_WIDTH}d} {idx4:>{COL_WIDTH}d} "
                f"{func:>{COL_WIDTH}} {angle:>8.2f} {force1:>8.2f} {force2:>8.2f}\n"
            )

        self._fio.write("\n")


@Topology.register_topology_type(".psf")
class PSFTopology(Topology):
    """
    PSF-specific topology implementation.

    Handles reading and writing of .psf files. Implements all methods required by the Topology
    base class.

    References:

    https://www.ks.uiuc.edu/Training/Tutorials/namd/namd-tutorial-win-html/node24.html#:~:text=A%20PSF%20file%2C%20also%20called,field%20to%20a%20molecular%20system.
    https://charmm-gui.org/?doc=lecture&module=pdb&lesson=6


    """

    def __init__(self, filepath: Union[str, Path, None] = None, mode: str = "r"):
        """
        Initialise the PSF topology.

        Parameters
        ----------
        filepath : Union[str, Path, None], optional
            Path to the PSF file. If None, creates an empty topology.
        mode : str, optional
            File mode ('r' for read, 'w' for write)

        Raises
        ------
        ValueError
            If filepath is provided and:
            - File extension is not .psf
            - Mode is invalid
        """
        super().__init__(filepath, mode)

        if filepath is not None:
            if Path(filepath).suffix.lower() != ".psf":
                raise ValueError(f"Invalid file extension: {Path(filepath).suffix}")

            # Read file if in read mode
            if mode == "r":
                self.read()
        self.segment = None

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
        try:
            if not self.is_open():
                self.open("r")

            if self._fio is None:
                raise IOError("File handle is None")

            # Initialise section tracking
            current_section = None
            atoms_seen = 0
            ntitle_count = 0
            expected_ntitle = 0
            bead_names = []  # Track bead names in order

            # Reset parameters
            self._parameters.remarks = []

            for line in self._fio:
                line = line.strip()
                if not line:
                    continue

                # Parse section headers
                if self._is_section_header(line):
                    current_section, count = self._parse_section_header(line)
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
                        self._process_ntitle_line(line, ntitle_count, expected_ntitle)
                        ntitle_count += 1
                        if ntitle_count >= expected_ntitle:
                            current_section = None

                    elif current_section == "NATOM":
                        bead_name = self._process_atom_line(line)
                        if bead_name:
                            bead_names.append(bead_name)
                            atoms_seen += 1
                    elif current_section == "NBOND":
                        try:
                            self._process_bond_line(line, bead_names)
                        except ValueError:
                            continue

                    elif current_section == "NTHETA":
                        try:
                            self._process_angle_line(line, bead_names)
                        except ValueError:
                            continue

                    elif current_section == "NPHI":
                        try:
                            self._process_dihedral_line(line, bead_names)
                        except ValueError:
                            continue

                    elif current_section == "NIMPHI":
                        try:
                            self._process_improper_line(line, bead_names)
                        except ValueError:
                            continue
                except Exception as e:
                    print(
                        f"Warning: Error processing line in section {current_section}: {str(e)}"
                    )
                    continue

        finally:
            if self.is_open():
                self.close()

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

    def _parse_section_header(self, line: str) -> tuple:  # [str, int]:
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
                return section_type, 0
        except IndexError:
            return "", 0

    def _process_ntitle_line(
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

    def _process_atom_line(self, line: str) -> str:
        """
        Process an atom line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing atom information

        Returnse
        -------
        str
            Atom/bead name if successfully processed, empty string otherwise

        Notes
        -----
        Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
        """
        # Atom line format indices
        ATOM_ID_IDX = 0
        SEGMENT_ID_IDX = 1
        RESIDUE_ID_IDX = 2
        RESIDUE_NAME_IDX = 3
        ATOM_NAME_IDX = 4
        ATOM_TYPE_IDX = 5
        CHARGE_IDX = 6
        MASS_IDX = 7
        MIN_ATOM_FIELDS = 8

        parts = line.split()
        if len(parts) < MIN_ATOM_FIELDS:
            return ""

        atom_id = int(parts[ATOM_ID_IDX])
        segment_id = parts[SEGMENT_ID_IDX]
        residue_id = int(parts[RESIDUE_ID_IDX])
        residue_name = parts[RESIDUE_NAME_IDX]
        atom_name = parts[ATOM_NAME_IDX]
        atom_type = parts[ATOM_TYPE_IDX]
        charge = float(parts[CHARGE_IDX])
        mass = float(parts[MASS_IDX])

        self._parameters.beads.append(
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
        if not self._parameters.molecule:
            self._parameters.molecule = segment_id

        return atom_name

    def _process_bond_line(self, line: str, bead_names: list) -> None:
        """
        Process a bond line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing bond indices
        bead_names : list
            List of all bead/atom names in order

        Notes
        -----
        Format: Pairs of indices representing bonded atoms
        """

        # Default parameters for bonds
        DEFAULT_BOND_LENGTH = 1.0
        DEFAULT_BOND_FUNC = "1"

        indices = [int(idx) for idx in line.split()]

        for i in range(0, len(indices), 2):
            if i + 1 < len(indices):
                idx1, idx2 = indices[i] - 1, indices[i + 1] - 1  # Convert to 0-based
                if idx1 < len(bead_names) and idx2 < len(bead_names):
                    name1, name2 = bead_names[idx1], bead_names[idx2]
                    bead1 = self._parameters.beads[idx1]
                    bead2 = self._parameters.beads[idx2]
                    if bead1 and bead2:
                        type1 = bead1["type"]
                        type2 = bead2["type"]

                        self._parameters.bonds.append(
                            {
                                "name": f"{name1}-{name2}",
                                "type": f"{type1}-{type2}",
                                "idx1": idx1,
                                "idx2": idx2,
                                "function": [],  # Default values
                            }
                        )

    def _process_angle_line(self, line: str, bead_names: list) -> None:
        """
        Process an angle line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing angle indices
        bead_names : list
            List of all bead/atom names in order

        Notes
        -----
        Format: Triplets of indices representing angle-forming atoms
        """
        # Default parameters for angles
        DEFAULT_ANGLE_VALUE = 180.0  # degrees
        DEFAULT_ANGLE_FUNC = "1"  # Harmonic angle

        indices = [int(idx) for idx in line.split()]

        for i in range(0, len(indices), 3):
            if i + 2 < len(indices):
                idx1, idx2, idx3 = (
                    indices[i] - 1,
                    indices[i + 1] - 1,
                    indices[i + 2] - 1,
                )

                if all(idx < len(bead_names) for idx in [idx1, idx2, idx3]):
                    name1, name2, name3 = (
                        bead_names[idx1],
                        bead_names[idx2],
                        bead_names[idx3],
                    )

                    # Find the bead information from the beads list

                    bead1 = self._parameters.beads[idx1]
                    bead2 = self._parameters.beads[idx2]
                    bead3 = self._parameters.beads[idx3]

                    if bead1 and bead2 and bead3:
                        type1 = bead1["type"]
                        type2 = bead2["type"]
                        type3 = bead3["type"]

                        self._parameters.angles.append(
                            {
                                "name": f"{name1}-{name2}-{name3}",
                                "type": f"{type1}-{type2}-{type3}",
                                "idx1": idx1,
                                "idx2": idx2,
                                "idx3": idx3,
                                "function": [],
                            }
                        )

    def _process_dihedral_line(self, line: str, bead_names: list) -> None:
        """
        Process a dihedral line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing dihedral indices
        bead_names : list
            List of all bead/atom names in order

        Notes
        -----
        Format: Quartets of indices representing dihedral-forming atoms
        """

        indices = [int(idx) for idx in line.split()]

        for i in range(0, len(indices), 4):
            if i + 3 < len(indices):
                idx1, idx2, idx3, idx4 = [indices[j] - 1 for j in range(i, i + 4)]
                if all(idx < len(bead_names) for idx in [idx1, idx2, idx3, idx4]):
                    name1, name2, name3, name4 = [
                        bead_names[idx] for idx in [idx1, idx2, idx3, idx4]
                    ]

                    bead1 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name1
                        ),
                        None,
                    )
                    bead2 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name2
                        ),
                        None,
                    )
                    bead3 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name3
                        ),
                        None,
                    )
                    bead4 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name4
                        ),
                        None,
                    )

                    if bead1 and bead2 and bead3 and bead4:
                        type1 = bead1["type"]
                        type2 = bead2["type"]
                        type3 = bead3["type"]
                        type4 = bead4["type"]

                        self._parameters.dihedrals.append(
                            {
                                "name": f"{name1}-{name2}-{name3}-{name4}",
                                "type": f"{type1}-{type2}-{type3}-{type4}",
                                "idx1": idx1,
                                "idx2": idx2,
                                "idx3": idx3,
                                "idx4": idx4,
                                "function": [],
                            }
                        )

    def _process_improper_line(self, line: str, bead_names: list) -> None:
        """
        Process an improper dihedral line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing improper dihedral indices
        bead_names : list
            List of all bead/atom names in order

        Notes
        -----
        Format: Quartets of indices where first atom is central
        """
        # Default parameters for impropers
        DEFAULT_IMPROPER_FUNC = "2"
        DEFAULT_IMPROPER_PARAMS = [0.0]

        indices = [int(idx) for idx in line.split()]

        for i in range(0, len(indices), 4):
            if i + 3 < len(indices):
                idx1, idx2, idx3, idx4 = [indices[j] - 1 for j in range(i, i + 4)]
                if all(idx < len(bead_names) for idx in [idx1, idx2, idx3, idx4]):
                    name1, name2, name3, name4 = [
                        bead_names[idx] for idx in [idx1, idx2, idx3, idx4]
                    ]

                    bead1 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name1
                        ),
                        None,
                    )
                    bead2 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name2
                        ),
                        None,
                    )
                    bead3 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name3
                        ),
                        None,
                    )
                    bead4 = next(
                        (
                            bead
                            for bead in self._parameters.beads
                            if bead["name"] == name4
                        ),
                        None,
                    )

                    if bead1 and bead2 and bead3 and bead4:
                        type1 = bead1["type"]
                        type2 = bead2["type"]
                        type3 = bead3["type"]
                        type4 = bead4["type"]

                        self._parameters.impropers.append(
                            {
                                "name": f"{name1}-{name2}-{name3}-{name4}",
                                "type": f"{type1}-{type2}-{type3}-{type4}",
                                "idx1": idx1,
                                "idx2": idx2,
                                "idx3": idx3,
                                "idx4": idx4,
                                "function": [],
                            }
                        )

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
                    raise IOError("No filename specified for writing")
            except IOError as e:
                raise IOError(
                    f"File not opened in write mode and failed to reopen: {str(e)}"
                )

        if not self.is_open():
            self.open("w")

        if self._fio is None:
            raise IOError("File handle is None")

        try:
            # PSF format constants
            PSF_HEADER = "PSF\n\n"
            REMARKS_HEADER = "       1 !NTITLE\n"
            REMARKS_LINE = "REMARKS Generated by PSFTopology class - Shapespyer\n\n"
            COL_WIDTH = 8  # Standard column width for PSF format
            self._parameters.remarks.append(REMARKS_LINE)
            # Write header and remarks
            self._fio.write(PSF_HEADER)
            self._fio.write(REMARKS_HEADER)
            for remark in self._parameters.remarks:
                self._fio.write(" " + remark + "\n")
            # Write atoms sectio
            bead_names = [bead["name"] for bead in self._parameters.beads]

            num_atoms = len(self.beads)
            self._fio.write(f"{num_atoms:>{COL_WIDTH}} !NATOM\n")
            self._write_atoms_section()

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

            self._fio.write(
                f"\n{len(self.dihedrals):>{COL_WIDTH}} !NIMPHI: impropers\n"
            )
            if self.impropers:
                self._write_grouped_dihedrals(self.impropers)

            # Write empty required sections
            for section in ["NDON: donors", "NACC: acceptors", "NNB"]:
                self._fio.write(f'\n{"0":>{COL_WIDTH}} !{section}\n\n')

        finally:
            if self.is_open():
                self.close()

    def _write_atoms_section(self) -> None:
        """
        Write the atoms section of the PSF file.

        Parameters
        ----------
        bead_names : list
            List of all bead names to write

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

        for i, bead in enumerate(self._parameters.beads, 1):
            segment = bead.get(
                "segment", self.segment if self.segment is not None else "MAIN"
            )
            residue_info = bead.get("residue", {})
            res_indx = residue_info.get("indx", 1)
            res_name = residue_info.get("name", "RES")
            atom_type = bead.get("type", "")

            atom_line = (
                f"{i:>{COL_WIDTH}} "
                f"{segment:4} "
                f"{res_indx:>4} "
                f"{res_name:4} "
                f"{bead['name']:4} "
                f"{atom_type:4} "
                f"{bead['charge']:10.6f} "
                f"{bead.get('mass', DEFAULT_MASS):10.4f}\n"
            )

            self._fio.write(atom_line)

    def _write_grouped_items(self, items: List[dict], items_per_line: int) -> None:
        """Write grouped items (bonds or angles) to PSF file."""

        line_buffer = []
        COL_WIDTH = 8

        for item in items:
            indices = []
            for key in item:
                if key.startswith("idx"):
                    try:
                        index = int(item[key])
                        indices.append(index + 1)
                    except ValueError:
                        print(
                            f"Warning: Invalid index value '{item[key]}' for key '{key}' in item: {item}"
                        )
                        continue

            if not indices:
                print(f"Warning: No valid indices found for: {item}")
                continue

            line_buffer.extend(indices)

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
            If bead name is invalid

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
                indices = [
                    dihedral["idx1"] + 1,
                    dihedral["idx2"] + 1,
                    dihedral["idx3"] + 1,
                    dihedral["idx4"] + 1,
                ]  # 1-based indices

                if any(
                    idx <= 0 or idx > len(self._parameters.beads) for idx in indices
                ):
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
