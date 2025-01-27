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

#TODO - Add / Fix docstrings
#TODO - Format / clean up code 
#TODO - Move into separate classes? 


@dataclass
class TopologyParameters:
    """Data class to store topology parameters."""
    
    # TODO Fix class to handle more info

    residue: str = ""
    molecule: str = ""
    nrexcl: int = 3 
    beads: Dict[str, Dict] = None
    bonds: List[Dict] = None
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
    def bonds(self) -> Dict[str, Dict]:
        """Get bonds list."""
        return self._parameters.bonds 

    @bonds.setter
    def bonds(self, value):
        """Set the bonds dictionary."""
        self._parameters.bonds = value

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

        parts = line.split()
        if len(parts) >= MIN_ATOM_FIELDS:
            bead_name = parts[BEAD_IDX_NAME]
            bead_type = parts[BEAD_IDX_TYPE]
            charge = float(parts[BEAD_IDX_CHARGE])
            
            # Store information about the atom # TODO Fix base class to handle more info
            self.beads[bead_name] = {
                "type": bead_type,
                "charge": charge,
                "mass": float(parts[BEAD_IDX_MASS]) if len(parts) > BEAD_IDX_MASS else DEFAULT_MASS,
                "residue": {
                    "indx": int(parts[BEAD_IDX_RESID]),
                    "name": parts[BEAD_IDX_RESNAME]
                },
                "group": (int(parts[BEAD_IDX_GROUP]),)
            }

            # Update residue information if not set
            if not self._parameters.residue:
                self._parameters.residue = parts[BEAD_IDX_RESNAME]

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
            idx1, idx2 = int(parts[BOND_IDX_FIRST])-1, int(parts[BOND_IDX_SECOND])-1
            bfunc = parts[BOND_IDX_FUNC]
            mean = float(parts[BOND_IDX_LENGTH])
            fconst = float(parts[BOND_IDX_FORCE]) if len(parts) > BOND_IDX_FORCE else 0.0
            
            bead_names = list(self.beads.keys())
            if idx1 < len(bead_names) and idx2 < len(bead_names):
                name1, name2 = bead_names[idx1], bead_names[idx2]
                type1, type2 = self.beads[name1]["type"], self.beads[name2]["type"]
                
                self._parameters.bonds.append({
                "name": f"{name1}-{name2}", 
                "type": f"{type1}-{type2}", 
                "id1": idx1,                 
                "id2": idx2,                 
                "function": [bfunc, mean, fconst]  
            })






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
            idx1 = int(parts[ANGLE_IDX_FIRST])-1
            idx2 = int(parts[ANGLE_IDX_SECOND])-1
            idx3 = int(parts[ANGLE_IDX_THIRD])-1
            afunc = parts[ANGLE_IDX_FUNC]
            angle = float(parts[ANGLE_IDX_VALUE])
            force = float(parts[ANGLE_IDX_FORCE]) if len(parts) > ANGLE_IDX_FORCE else 0.0
            
            bead_names = list(self.beads.keys())
            if all(idx < len(bead_names) for idx in [idx1, idx2, idx3]):
                names = [bead_names[idx] for idx in [idx1, idx2, idx3]]
                types = [self.beads[name]["type"] for name in names]
                
                self.angles.append([
                    *names,
                    angle,
                    afunc,
                    {
                        "name": "-".join(names),
                        "type": "-".join(types),
                        "force": force
                    }
                ])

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
            indices = [int(idx)-1 for idx in parts[:NUM_DIH_ATOMS]]
            dfunc = parts[DIH_IDX_FUNC]
            angle = float(parts[DIH_IDX_ANGLE])
            force1 = float(parts[DIH_IDX_FORCE1]) if len(parts) > DIH_IDX_FORCE1 else 0.0
            force2 = float(parts[DIH_IDX_FORCE2]) if len(parts) > DIH_IDX_FORCE2 else 0.0
            
            bead_names = list(self.beads.keys())
            if all(idx < len(bead_names) for idx in indices):
                names = [bead_names[idx] for idx in indices]
                types = [self.beads[name]["type"] for name in names]
                
                self.dihedrals.append([
                    *names,
                    dfunc,
                    {
                        "name": "-".join(names),
                        "type": "-".join(types),
                        "params": [angle, force1, force2]
                    }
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
        if not self._fio or self._mode != 'w':
            try:
                if self._fname:
                    self.open('w')
                else:
                    raise IOError("No filename specified for writing")
            except IOError as e:
                raise IOError(f"File not opened in write mode and failed to reopen: {str(e)}")

        if not self.is_open():
            self.open('w')
        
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
        
        mol_name = self._parameters.molecule or self.residue_name or 'MOL'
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
        COMMENT = ";   nr       type  resnr residue  atom   cgnr     charge       mass\n"
        COL_WIDTH = 8
        
        # Default values
        DEFAULT_RESIDUE_ID = 1
        DEFAULT_MASS = 1.0
        
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        
        for i, (bead_name, bead_data) in enumerate(self.beads.items(), 1):
            residue = self.residue_name or self._parameters.molecule or 'RES'
            
            # Format atom line with consistent spacing
            atom_line = (f"{i:>{COL_WIDTH}d} "
                        f"{bead_data['type']:<8} "
                        f"{DEFAULT_RESIDUE_ID:>4d} "
                        f"{residue:<4} "
                        f"{bead_name:<6} "
                        f"{i:>6d} "
                        f"{bead_data['charge']:>10.3f} "
                        f"{bead_data.get('mass', DEFAULT_MASS):>10.3f}\n")
            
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
        COMMENT = ";  ai    aj funct    length\n"
        COL_WIDTH = 5
        
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        
        bead_names = list(self.beads.keys())
        for bond in self.bonds:
            bead1_name, bead2_name, length, func = bond[:4]
            
            try:
                # Convert to 1-based indices
                idx1 = bead_names.index(bead1_name) + 1
                idx2 = bead_names.index(bead2_name) + 1
                
                # Format bond line
                self._fio.write(f"{idx1:>{COL_WIDTH}d} {idx2:>{COL_WIDTH}d} "
                            f"{func:>{COL_WIDTH}} {length:>8.3f}\n")
                            
            except ValueError as e:
                raise ValueError(f"Bond references undefined bead: {e}")
        
        self._fio.write("\n")

    def _write_angles_section(self) -> None:
        """
        Write the angles section.
        
        Notes
        -----
        Format: ai aj ak funct angle
        """
        # Section formatting
        HEADER = "[ angles ]\n"
        COMMENT = ";  ai    aj    ak funct    angle\n"
        COL_WIDTH = 5
        
        self._fio.write(HEADER)
        self._fio.write(COMMENT)
        
        bead_names = list(self.beads.keys())
        for angle in self.angles:
            bead1_name, bead2_name, bead3_name, angle_value, func = angle[:5]
            
            try:
                # Convert to 1-based indices
                idx1 = bead_names.index(bead1_name) + 1
                idx2 = bead_names.index(bead2_name) + 1
                idx3 = bead_names.index(bead3_name) + 1
                
                # Format angle line
                self._fio.write(f"{idx1:>{COL_WIDTH}d} {idx2:>{COL_WIDTH}d} "
                            f"{idx3:>{COL_WIDTH}d} {func:>{COL_WIDTH}} "
                            f"{angle_value:>8.2f}\n")
                            
            except ValueError as e:
                raise ValueError(f"Angle references undefined bead: {e}")
        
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
        
        bead_names = list(self.beads.keys())
        for dihedral in self.dihedrals:
            try:
                # Extract basic info
                atom_names = dihedral[:4]
                func = dihedral[4]
                params = dihedral[5] if len(dihedral) > 5 else []
                
                # Convert to 1-based indices
                indices = [bead_names.index(name) + 1 for name in atom_names]
                
                # Format dihedral line
                index_str = " ".join(f"{idx:>{COL_WIDTH}d}" for idx in indices)


                #Check if digit and format correctly - Fixes bug
                param_str = " ".join(
                    f"{float(p):>8.2f}" if p.replace('.', '', 1).isdigit() else f"{p:>8}"
                    for p in params
                )

                self._fio.write(f"{index_str} {func:>{COL_WIDTH}} {param_str}\n")
                
            except ValueError as e:
                #TODO - THROWS AN ERROR!!
                raise ValueError(f"Dihedral references undefined bead: {e}")
        
        self._fio.write("\n")



@Topology.register_topology_type('.psf')
class PSFTopology(Topology):
    """
    PSF-specific topology implementation.
    
    Handles reading and writing of .psf files. Implements all methods required by the Topology 
    base class.
    
    References:
    
    https://www.ks.uiuc.edu/Training/Tutorials/namd/namd-tutorial-win-html/node24.html#:~:text=A%20PSF%20file%2C%20also%20called,field%20to%20a%20molecular%20system.
    https://charmm-gui.org/?doc=lecture&module=pdb&lesson=6
        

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
                self.open('r')
                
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
            self._parameters.patches = []
            self._parameters.segments = {}
            
            for line in self._fio:
                line = line.strip()
                if not line:
                    continue
                    
                # Parse section headers
                if self._is_section_header(line):
                    current_section, count = self._parse_section_header(line)
                    continue
                    
                # Handle PSF header 
                if line.startswith('PSF'):
                    self._parameters.psf_type = line.strip()
                    continue
                    
                # Process NTITLE section
                if 'NTITLE' in line:
                    try:
                        expected_ntitle = int(line.split()[0])
                    except ValueError:
                        expected_ntitle = 0
                    current_section = 'NTITLE'
                    continue
                
                try:
                    # Handle each section
                    if current_section == 'NTITLE':
                        self._process_ntitle_line(line, ntitle_count, expected_ntitle)
                        ntitle_count += 1
                        if ntitle_count >= expected_ntitle:
                            current_section = None
                            
                    elif current_section == 'NATOM':
                        bead_name = self._process_atom_line(line)
                        if bead_name:
                            bead_names.append(bead_name)
                            atoms_seen += 1
                            
                    elif current_section == 'NBOND':
                        try:
                            self._process_bond_line(line, bead_names)
                        except ValueError:
                            continue
                        
                    elif current_section == 'NTHETA':
                        try:
                            self._process_angle_line(line, bead_names)
                        except ValueError:
                            continue
                        
                    elif current_section == 'NPHI':
                        try:
                            self._process_dihedral_line(line, bead_names)
                        except ValueError:
                            continue
                        
                    elif current_section == 'NIMPHI':
                        try:
                            self._process_improper_line(line, bead_names)
                        except ValueError:
                            continue
                except Exception as e:
                    print(f"Warning: Error processing line in section {current_section}: {str(e)}")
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
        PSF_SECTIONS = ['NATOM', 'NBOND', 'NTHETA', 'NPHI', 'NIMPHI', 'NDON', 'NACC', 'NGRP', 'MOLNT']
        return '!' in line and any(section in line for section in PSF_SECTIONS)

    def _parse_section_header(self, line: str) -> tuple: #[str, int]:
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
            header_parts = line.split('!')
            count_str = header_parts[0].strip()
            section_type = header_parts[1].split(':')[0].strip()
            
            try:
                count = int(count_str)
                return section_type, count
            except ValueError:
                return section_type, 0
        except IndexError:
            return "", 0

    def _process_ntitle_line(self, line: str, ntitle_count: int, expected_ntitle: int) -> None:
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
        if not line.startswith('REMARKS'):
            return
            
        remark = line[7:].strip()  # Remove 'REMARKS' prefix
        self._parameters.remarks.append(remark)
            
        # Extract segment information
        if 'segment' in remark.lower():
            self._extract_segment_info(remark)
                
        # Extract patch information    
        elif 'patch' in remark.lower():
            self._extract_patch_info(remark)

    def _extract_segment_info(self, remark: str) -> None:
        """
        Extract segment information from remarks.

        Parameters
        ----------
        remark : str
            Remark line containing segment information
        """
        try:
            seg_info = remark.split('{')[1].split('}')[0].strip()
            seg_name = remark.split()[1]
            
            # Extract molecule name if not set
            if not self._parameters.molecule:
                self._parameters.molecule = seg_name
            
            # Store segment info
            self._parameters.segments[seg_name] = seg_info
        except IndexError:
            pass

    def _extract_patch_info(self, remark: str) -> None:
        """
        Extract patch information from remarks.

        Parameters
        ----------
        remark : str
            Remark line containing patch information
        """
        self._parameters.patches.append(remark)
        
        # Try to extract residue info
        if ':' in remark:
            try:
                res_info = remark.split(':')[1].strip()
                if not self._parameters.residue:
                    self._parameters.residue = res_info.split()[0]  # Take first token as residue
            except IndexError:
                pass

    def _process_atom_line(self, line: str) -> str:
        """
        Process an atom line from the PSF file.

        Parameters
        ----------
        line : str
            Line containing atom information

        Returns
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
        
        self.beads[atom_name] = {
            'type': atom_type,
            'charge': charge,
            'mass': mass
        }
        
        if not self._parameters.molecule:
            self._parameters.molecule = segment_id
                
        if not self._parameters.residue:
            self._parameters.residue = residue_name
        
        if segment_id not in self._parameters.segments:
            self._parameters.segments[segment_id] = {}
                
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
                    self.bonds.append([
                        bead_names[idx1],
                        bead_names[idx2],
                        DEFAULT_BOND_LENGTH,
                        DEFAULT_BOND_FUNC
                    ])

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
        DEFAULT_ANGLE_FUNC = "1"     # Harmonic angle
        
        indices = [int(idx) for idx in line.split()]
        
        for i in range(0, len(indices), 3):
            if i + 2 < len(indices):
                idx1, idx2, idx3 = indices[i] - 1, indices[i + 1] - 1, indices[i + 2] - 1
                if all(idx < len(bead_names) for idx in [idx1, idx2, idx3]):
                    self.angles.append([
                        bead_names[idx1],
                        bead_names[idx2],
                        bead_names[idx3],
                        DEFAULT_ANGLE_VALUE,
                        DEFAULT_ANGLE_FUNC
                    ])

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
        # Default parameters for dihedrals
        DEFAULT_DIHEDRAL_FUNC = "1"  
        DEFAULT_DIHEDRAL_PARAMS = [0.0]  
        
        indices = [int(idx) for idx in line.split()]
        
        for i in range(0, len(indices), 4):
            if i + 3 < len(indices):
                idx1, idx2, idx3, idx4 = [indices[j] - 1 for j in range(i, i + 4)]
                if all(idx < len(bead_names) for idx in [idx1, idx2, idx3, idx4]):
                    self.dihedrals.append([
                        bead_names[idx1],
                        bead_names[idx2],
                        bead_names[idx3],
                        bead_names[idx4],
                        DEFAULT_DIHEDRAL_FUNC,
                        DEFAULT_DIHEDRAL_PARAMS
                    ])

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
                    self.impropers.append([
                        bead_names[idx1],
                        bead_names[idx2],
                        bead_names[idx3],
                        bead_names[idx4],
                        DEFAULT_IMPROPER_FUNC,
                        DEFAULT_IMPROPER_PARAMS
                    ])
        

                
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
        if not self._fio or self._mode != 'w':
            try:
                if self._fname:
                    self.open('w')
                else:
                    raise IOError("No filename specified for writing")
            except IOError as e:
                raise IOError(f"File not opened in write mode and failed to reopen: {str(e)}")

        if not self.is_open():
            self.open('w')
        
        if self._fio is None:
            raise IOError("File handle is None")
            
        try:
            # PSF format constants
            PSF_HEADER = "PSF\n\n"
            REMARKS_HEADER = "       1 !NTITLE\n"
            REMARKS_LINE = " REMARKS Generated by PSFTopology class - Shapespyer\n\n"
            COL_WIDTH = 8  # Standard column width for PSF format
            
            # Write header and remarks
            self._fio.write(PSF_HEADER)
            self._fio.write(REMARKS_HEADER)
            self._fio.write(REMARKS_LINE)

            # Write atoms section
            bead_names = list(self.beads.keys())
            num_atoms = len(self.beads)
            self._fio.write(f"{num_atoms:>{COL_WIDTH}} !NATOM\n")
            self._write_atoms_section(bead_names)

            # Write bonds section
            self._fio.write(f"\n{len(self.bonds):>{COL_WIDTH}} !NBOND: bonds\n")
            if self.bonds:
                self._write_grouped_items(self.bonds, 4)  # 4 bond pairs per line

            # Write angles section
            self._fio.write(f"\n{len(self.angles):>{COL_WIDTH}} !NTHETA: angles\n")
            if self.angles:
                self._write_grouped_items(self.angles, 3)  # 3 angle triplets per line

            # Sort dihedrals by type
            proper_dihedrals, improper_dihedrals = self._sort_dihedrals()
            
            # Write proper dihedrals
            self._fio.write(f"\n{len(proper_dihedrals):>{COL_WIDTH}} !NPHI: dihedrals\n")
            if proper_dihedrals:
                self._write_grouped_dihedrals(proper_dihedrals)

            # Write improper dihedrals
            self._fio.write(f"\n{len(improper_dihedrals):>{COL_WIDTH}} !NIMPHI: impropers\n")
            if improper_dihedrals:
                self._write_grouped_dihedrals(improper_dihedrals)

            # Write empty required sections
            for section in ["NDON: donors", "NACC: acceptors", "NNB"]:
                self._fio.write(f'\n{"0":>{COL_WIDTH}} !{section}\n\n')

        finally:
            if self.is_open():
                self.close()

    def _write_atoms_section(self, bead_names: list) -> None:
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
        DEFAULT_RESIDUE_ID = 1
        DEFAULT_MASS = 1.0
        
        for i, (bead_name, bead_data) in enumerate(self.beads.items(), 1):
            atom_line = (f"{i:>8} {DEFAULT_SEGMENT} {DEFAULT_RESIDUE_ID:>4} "
                        f"{self._parameters.residue:<4} {bead_name:<4} "
                        f"{bead_data['type']:<4} {bead_data['charge']:>10.6f} "
                        f"{bead_data.get('mass', DEFAULT_MASS):>10.4f}\n")
            self._fio.write(atom_line)

    def _sort_dihedrals(self) -> tuple: #[list, list]:
        """
        Sort dihedrals into proper and improper based on their function type.

        Returns
        -------
        tuple[list, list]
            Lists of proper and improper dihedrals respectively
        """
        IMPROPER_FUNC_TYPE = "2"
        proper_dihedrals = []
        improper_dihedrals = []
        
        for dihedral in self.dihedrals:
            func_type = dihedral[4]  # Based on [atom1, atom2, atom3, atom4, func, params]
            if str(func_type) == IMPROPER_FUNC_TYPE:  
                improper_dihedrals.append(dihedral)
            else:  
                proper_dihedrals.append(dihedral)
        
        # Add defined impropers
        improper_dihedrals.extend(self.impropers)
        
        return proper_dihedrals, improper_dihedrals

    def _write_grouped_items(self, items: List[List], items_per_line: int) -> None:
        """
        Write grouped items (bonds or angles) to PSF file.

        Parameters
        ----------
        items : List[List]
            List of items (bonds or angles) to write
        items_per_line : int
            Number of items to write per line (4 for bonds, 3 for angles)
            
        Raises
        ------
        ValueError
            If bead name is invalid
        """
        bead_names = list(self.beads.keys())
        line_buffer = []
        COL_WIDTH = 8
        
        for item in items:
            # Select appropriate number of atoms based on type
            atom_names = item[:2] if items_per_line == 4 else \
                        item[:3] if items_per_line == 3 else \
                        item[:4]  # For dihedrals/impropers
            
            try:
                # Convert bead names to 1-based indices
                indices = [bead_names.index(name) + 1 for name in atom_names]
                line_buffer.extend(indices)
                
                # Write line when buffer is full
                if len(line_buffer) >= items_per_line * 2: 
                    self._fio.write(''.join(f"{idx:>{COL_WIDTH}}" for idx in line_buffer[:items_per_line * 2]))
                    self._fio.write('\n')
                    line_buffer = line_buffer[items_per_line * 2:]
            except ValueError as e:
                raise ValueError(f"Invalid bead name in {item}: {e}")
        
        # Write any remaining items
        if line_buffer:
            self._fio.write(''.join(f"{idx:>{COL_WIDTH}}" for idx in line_buffer))
            self._fio.write('\n')

    def _write_grouped_dihedrals(self, dihedrals: List[List]) -> None:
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
        ATOMS_PER_LINE = 2  # Two dihedrals per line
        ATOMS_PER_DIHEDRAL = 4
        
        bead_names = list(self.beads.keys())
        line_buffer = []
        
        for dihedral in dihedrals:
            atom_names = dihedral[:4]
            
            try:
                # Convert bead names to 1-based indices
                indices = [bead_names.index(name) + 1 for name in atom_names]
                line_buffer.extend(indices)
                
                # Write line when we have 2 complete dihedrals (8 indices)
                if len(line_buffer) >= ATOMS_PER_LINE * ATOMS_PER_DIHEDRAL:
                    self._fio.write(''.join(f"{idx:>{COL_WIDTH}}" for idx in 
                                line_buffer[:ATOMS_PER_LINE * ATOMS_PER_DIHEDRAL]))
                    self._fio.write('\n')
                    line_buffer = line_buffer[ATOMS_PER_LINE * ATOMS_PER_DIHEDRAL:]
            except ValueError as e:
                raise ValueError(f"Invalid bead name in dihedral {atom_names}: {e}")
        
        # Write any remaining dihedrals
        if line_buffer:
            self._fio.write(''.join(f"{idx:>{COL_WIDTH}}" for idx in line_buffer))
            self._fio.write('\n')
