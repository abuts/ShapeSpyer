"""
.. module:: iotop
   :platform: Linux - tested, Windows (WSL Ubuntu) - NOT TESTED 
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
#  Contrib: Dr Saul Beck (c) 2024                #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

from abc import ABC, abstractmethod
from pathlib import Path
from typing import Dict, List, Union, Type
from dataclasses import dataclass

from shapes.ioports.iofiles import ioFile


@dataclass
class TopologyParameters:
    """Data class to store topology parameters."""
    residue: str = ""
    beads: Dict[str, Dict] = None
    bonds: List[List] = None
    angles: List[List] = None
    dihedrals: List[List] = None
    impropers: List[List] = None

    def __post_init__(self):
        """Initialise empty containers if None so can write to an empty file."""
        self.beads = self.beads or {}
        self.bonds = self.bonds or []
        self.angles = self.angles or []
        self.dihedrals = self.dihedrals or []
        self.impropers = self.impropers or []


class Topology(ioFile, ABC):
    """
    Abstract base class for topologies - Using ioFile interface.
    
    This class defines the interface and functionality that all topology implementations
    must provide. It handles reading, writing ...  storing the data in the class"""

    _topology_types = {}  # Registry for topology implementations

    def __init__(self, filepath: Union[str, Path, None] = None, mode: str = 'r'):
        """Initialise base topology attributes and iofile attributes"""
        self._parameters = TopologyParameters()
        if filepath is not None:
            super().__init__(str(filepath), mode)
        else:
            self._fio = None
            self._fname = ""
            self._name = ""
            self._ext = ""
            self._fmode = 'r'
            self._is_open = False
            self._is_rmode = False
            self._is_wmode = False
            self._is_amode = False

    def __del__(self):
        """Clean up by closing file if open."""
        if hasattr(self, '_fio') and self._fio is not None:
            self.close()

    @property
    def beads(self) -> Dict[str, Dict]:
        """Get beads dictionary."""
        return self._parameters.beads

    @property
    def bonds(self) -> List[List]:
        """Get bonds list."""
        return self._parameters.bonds

    @property
    def angles(self) -> List[List]:
        """Get angles list."""
        return self._parameters.angles

    @property
    def dihedrals(self) -> List[List]:
        """Get dihedrals list."""
        return self._parameters.dihedrals

    @property
    def impropers(self) -> List[List]:
        """Get impropers list."""
        return self._parameters.impropers

    @property
    def residue_name(self) -> str:
        """Get residue name."""
        return self._parameters.residue

    @residue_name.setter
    def residue_name(self, value: str):
        """Set residue name."""
        self._parameters.residue = value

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
        def decorator(topology_class: Type['Topology']):
            cls._topology_types[extension.lower()] = topology_class
            return topology_class
        return decorator

    @classmethod
    def from_file(cls, filepath: Union[str, Path], mode: str = 'r') -> 'Topology':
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
        filepath = Path(filepath)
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


@Topology.register_topology_type('.itp')
class ITPTopology(Topology):
    """
    ITP-specific topology implementation.
    
    Handles reading and writing of .itp files. Implements all methods required by the Topology 
    base class.

    References: 

    https://userguide.mdanalysis.org/stable/formats/reference/itp.html
    https://manual.gromacs.org/2024.4/reference-manual/topologies/topology-file-formats.html
    """


       
    def __init__(self, filepath: Union[str, Path, None] = None, mode: str = 'r'):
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
            if Path(filepath).suffix.lower() != '.itp':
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
                self.open('r')
                
            if self._fio is None:
                raise IOError("File handle is None")
                
            itp_content = self._fio.read()
            current_section = ""
            
            for line in itp_content.split('\n'):
                line = line.strip()
                
                # Skip empty lines and comments
                if not line or line.startswith(';'):
                    continue
                    
                # Check for section headers
                if line.startswith('['):
                    current_section = line.strip('[]').strip()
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
        finally:
            # Required by iofiles class
            if self.is_open():
                self.close()



    def _parse_atoms(self, line: str) -> None:
        BEAD_IDX_NAME = 4
        BEAD_IDX_TYPE = 1
        BEAD_IDX_CHARGE = 6
        BEAD_IDX_MASS = 7
        MIN_ATOM_FIELDS = 7
        DEFAULT_MASS = 1.0


        """Parse atom entries from the [atoms] section."""
        parts = line.split()
        if len(parts) >= MIN_ATOM_FIELDS:
            bead_name = parts[BEAD_IDX_NAME]
            bead_type = parts[BEAD_IDX_TYPE]
            charge = float(parts[BEAD_IDX_CHARGE])
            
            self.beads[bead_name] = {
                "type": bead_type,
                "charge": charge,
                "mass": float(parts[BEAD_IDX_MASS]) if len(parts) > BEAD_IDX_MASS else DEFAULT_MASS
            }

    def _parse_bonds(self, line: str) -> None:
        """Parse bond entries from the [bonds] section."""

        BOND_IDX_FIRST = 0
        BOND_IDX_SECOND = 1
        BOND_IDX_FUNC = 2
        BOND_IDX_LENGTH = 3
        MIN_BOND_FIELDS = 4

        parts = line.split()
        if len(parts) >= MIN_BOND_FIELDS:
            # Convert 1-based index to 0
            idx1, idx2 = int(parts[BOND_IDX_FIRST])-1, int(parts[BOND_IDX_SECOND])-1
            bfunc = parts[BOND_IDX_FUNC]
            length = float(parts[BOND_IDX_LENGTH])
            
            bead_names = list(self.beads.keys())
            if idx1 < len(bead_names) and idx2 < len(bead_names):
                self.bonds.append([
                    bead_names[idx1],
                    bead_names[idx2],
                    length,
                    bfunc
                ])

    def _parse_angles(self, line: str) -> None:

        ANGLE_IDX_FIRST = 0
        ANGLE_IDX_SECOND = 1
        ANGLE_IDX_THIRD = 2
        ANGLE_IDX_FUNC = 3
        ANGLE_IDX_VALUE = 4
        MIN_ANGLE_FIELDS = 5

        """Parse angle entries from the [angles] section."""
        parts = line.split()
        if len(parts) >= MIN_ANGLE_FIELDS:
            # Convert 1-based indices to 0-based
            idx1 = int(parts[ANGLE_IDX_FIRST])-1
            idx2 = int(parts[ANGLE_IDX_SECOND])-1
            idx3 = int(parts[ANGLE_IDX_THIRD])-1
            afunc = parts[ANGLE_IDX_FUNC]
            angle = float(parts[ANGLE_IDX_VALUE])
            
            bead_names = list(self.beads.keys())
            if all(idx < len(bead_names) for idx in [idx1, idx2, idx3]):
                self.angles.append([
                    bead_names[idx1],
                    bead_names[idx2],
                    bead_names[idx3],
                    angle,
                    afunc
                ])

    def _parse_dihedrals(self, line: str) -> None:
        """Parse dihedral entries from the [dihedrals] section."""

        DIH_IDX_FUNC = 4
        MIN_DIH_FIELDS = 6
        NUM_DIH_ATOMS = 4

        parts = line.split()
        if len(parts) >= MIN_DIH_FIELDS:
        # Convert 1-based indices to 0-based
            indices = [int(idx)-1 for idx in parts[:NUM_DIH_ATOMS]]
            dfunc = parts[DIH_IDX_FUNC]
            params = [float(p) for p in parts[DIH_IDX_FUNC+1:]]
            
            bead_names = list(self.beads.keys())
            if all(idx < len(bead_names) for idx in indices):
                self.dihedrals.append([
                    *[bead_names[idx] for idx in indices],
                    dfunc,
                    params
                ])

    def _parse_impropers(self, line: str) -> None:
        """Parse improper dihedral entries from the [impropers] section."""

        DIH_IDX_FUNC = 4
        MIN_DIH_FIELDS = 6
        NUM_DIH_ATOMS = 4

        parts = line.split()
        if len(parts) >= MIN_DIH_FIELDS:
        # Convert 1-based indices to 0-based
            indices = [int(idx)-1 for idx in parts[:NUM_DIH_ATOMS]]
            ifunc = parts[DIH_IDX_FUNC]
            params = [float(p) for p in parts[DIH_IDX_FUNC+1:]]
            
            bead_names = list(self.beads.keys())
            if all(idx < len(bead_names) for idx in indices):
                self.impropers.append([
                    *[bead_names[idx] for idx in indices],
                    ifunc,
                    params
                ])
    def write(self) -> None:
        # TODO - Implement write, get from namd-setup-psf script
        pass

@Topology.register_topology_type('.psf')
class PSFTopology(Topology):
    """
    PSF-specific topology implementation.
    
    Handles reading and writing of .psf files. Implements all methods required by the Topology 
    base class.

    """
    
    def __init__(self, filepath: Union[str, Path, None] = None, mode: str = 'r'):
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
            if Path(filepath).suffix.lower() != '.psf':
                raise ValueError(f"Invalid file extension: {Path(filepath).suffix}")
            
            # Read file if in read mode
            if mode == "r":
                self.read()

    def read(self) -> None:
        # TODO 
        pass


    def write(self) -> None:
        # TODO 
        pass




