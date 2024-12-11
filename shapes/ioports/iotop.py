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
#TODO - Fix res / mol name from PSF reader
#TODO - Check / reference default values 
#TODO - Move into separate classes? 
#TODO - Add tests
#TODO - Remove magic numbers


@dataclass
class TopologyParameters:
    """Data class to store topology parameters."""
    residue: str = ""
    molecule: str = ""
    nrexcl: int = 3 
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
                elif current_section == "moleculetype":
                    self._parse_moleculetype(line)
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
        dihedrals, and impropers in GROMACS .itp format.
        """
        
        NUMBER_WIDTH = 6     # Atom/bead number width
        TYPE_WIDTH = 10     # Atom/bead type width
        NAME_WIDTH = 6      # Atom/bead name width
        CHARGE_WIDTH = 10   # Charge value width
        MASS_WIDTH = 10     # Mass value width
        INDEX_WIDTH = 5     # Index width for bonds, angles, etc.
        FUNC_WIDTH = 5      # Function number width
        PARAM_WIDTH = 8     # Parameter value width
        
        # Default values
        DEFAULT_MASS = 1.0
        DEFAULT_RESNR = 1
        DEFAULT_RESIDUE = "RES"
  
       # Format string for atom lines
        ATOM_LINE_FORMAT = (f"{{nr:{NUMBER_WIDTH}d}} {{type:>{TYPE_WIDTH}s}} "
                       f"{DEFAULT_RESNR} {{residue:<4}} {{name:>{NAME_WIDTH}s}} "
                       f"{{cgnr:{NUMBER_WIDTH}d}} {{charge:{CHARGE_WIDTH}.3f}} "
                       f"{{mass:{MASS_WIDTH}.3f}}\n")
            
        BOND_LINE_FORMAT = (f"{{idx1:{INDEX_WIDTH}d}} {{idx2:{INDEX_WIDTH}d}} "
                            f"{{func:{FUNC_WIDTH}s}} {{length:{PARAM_WIDTH}.3f}}\n")
            
        ANGLE_LINE_FORMAT = (f"{{idx1:{INDEX_WIDTH}d}} {{idx2:{INDEX_WIDTH}d}} "
                                f"{{idx3:{INDEX_WIDTH}d}} {{func:{FUNC_WIDTH}s}} "
                                f"{{angle:{PARAM_WIDTH}.2f}}\n")
        
        DIHEDRAL_LINE_FORMAT = (f"{{idx1:{INDEX_WIDTH}d}} {{idx2:{INDEX_WIDTH}d}} "
                                f"{{idx3:{INDEX_WIDTH}d}} {{idx4:{INDEX_WIDTH}d}} "
                                f"{{func:{FUNC_WIDTH}s}} {{params}}\n")
    
        
     
        
  
        SECTION_HEADERS = {
                "atoms": "[ atoms ]\n;   nr       type  resnr residue  atom   cgnr     charge       mass\n",
                "bonds": "[ bonds ]\n;  ai    aj funct    length\n",
                "angles": "[ angles ]\n;  ai    aj    ak funct    angle\n",
                "dihedrals": "[ dihedrals ]\n;  ai    aj    ak    al funct    params\n",
                "impropers": "[ impropers ]\n;  ai    aj    ak    al funct    params\n"
            }
  
     
  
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

           
            self._fio.write("; Generated by ITPTopology class - Shapespyer\n\n")
            
        
            # Write moleculetype section
            self._fio.write("[ moleculetype ]\n")
            self._fio.write("; Name            nrexcl\n")
            mol_name = self._parameters.molecule or self.residue_name or 'MOL'
            self._fio.write(f"{mol_name:<16} {self._parameters.nrexcl}\n\n")
            

            if self.beads:
           
            
                self._fio.write(SECTION_HEADERS["atoms"])
                
            
                for i, (bead_name, bead_data) in enumerate(self.beads.items(), 1):
                    atom_line = ATOM_LINE_FORMAT.format(
                        nr=i,                                      # Atom number (1-based)
                        type=bead_data['type'],                   
                        residue=self.residue_name or self._parameters.molecule or DEFAULT_RESIDUE,  # TODO Residue name  Clean this
                        name=bead_name,                           
                        cgnr=i,                                   
                        charge=bead_data['charge'],               
                        mass=bead_data.get('mass', DEFAULT_MASS)  
                    )
                    self._fio.write(atom_line)
                    
                self._fio.write("\n")
                
            if self.bonds:
                self._fio.write(SECTION_HEADERS["bonds"])
                
              
                bead_names = list(self.beads.keys())
                
                # Process each bond
                for bond in self.bonds:
                    #each bond should have [bead1_name, bead2_name, length, func]
                    
                    bead1_name, bead2_name, length, func = bond
                    
                    # Convert bead names to indices (1 based)
                    try:
                        idx1 = bead_names.index(bead1_name) + 1
                        idx2 = bead_names.index(bead2_name) + 1
                    except ValueError as e:
                        raise ValueError(f"Bond references undefined bead: {e}")
                        
                    self._fio.write(BOND_LINE_FORMAT.format(
                        idx1=idx1,
                        idx2=idx2, 
                        func=func,
                        length=length
                    ))
                    
            if self.angles:
                self._fio.write(SECTION_HEADERS["angles"])
                

                bead_names = list(self.beads.keys())
                
                # Process each angle
                for angle in self.angles:
                    # [bead1, bead2, bead3, angle_value, func]
                    bead1_name, bead2_name, bead3_name, angle_value, func = angle
                    
                    # 1-based indexing
                    try:
                        idx1 = bead_names.index(bead1_name) + 1
                        idx2 = bead_names.index(bead2_name) + 1
                        idx3 = bead_names.index(bead3_name) + 1
                    except ValueError as e:
                        raise ValueError(f"Angle references undefined bead: {e}")
                        

                    self._fio.write(ANGLE_LINE_FORMAT.format(
                        idx1=idx1,
                        idx2=idx2,
                        idx3=idx3,
                        func=func,
                        angle=angle_value
                    ))

                self._fio.write("\n")
        
        if self.is_open:
            self.close()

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
        
        
        # TODO Fix Res / Molecule 
   
   

        
        try:
            if not self.is_open():
                self.open('r')
                
            if self._fio is None:
                raise IOError("File handle is None")
            
            
            current_section = None
            atoms_seen = 0
            ntitle_count = 0
            expected_ntitle = 0
            
            self._parameters.remarks = []
            self._parameters.patches = []
            self._parameters.segments = {}
                
            for line in self._fio:
                line = line.strip()
                
                # Skip empty lines
                if not line:
                    continue
                    
                # Check for section headers
                if '!' in line:
                    header_parts = line.split('!')
                    if len(header_parts) >= 2:
                        count_str = header_parts[0].strip()
                        section_type = header_parts[1].split(':')[0].strip()
                        
                        try:
                            count = int(count_str)
                        except ValueError:
                            continue
                            
                        current_section = section_type
                        continue
                
                # Process PSF header and REMARKS
                if line.startswith('PSF'):
                    self._parameters.psf_type = line.strip()
                    continue
                    
                if 'NTITLE' in line:
                    try:
                        expected_ntitle = line.split()[0]
                    except ValueError:
                        pass
                    current_section = 'NTITLE'
                    continue
                    
                if current_section == 'NTITLE':
                    if line.startswith('REMARKS'):
                        remark = line[7:].strip()  # Remove 'REMARKS' prefix
                        self._parameters.remarks.append(remark)
                            
                        # Extract molecule/residue info
                        if 'segment' in remark.lower():
                            try:
                            
                                seg_info = remark.split('{')[1].split('}')[0].strip()
                                seg_name = remark.split()[1]
                                
                                # Extract molecule name from segment if not set
                                if not self._parameters.molecule:
                                    self._parameters.molecule = seg_name
                                
                                # Store segment info
                                self._parameters.segments[seg_name] = seg_info
                            except IndexError:
                                pass
                        
                        # Extract residue info from patches
                        elif 'patch' in remark.lower():
                            self._parameters.patches.append(remark)
                            # Try to extract residue info from patch line
                            if ':' in remark:
                                try:
                                    
                                    # TODO - Fix 
                                    
                                    res_info = remark.split(':')[1].strip()
                                    if not self._parameters.residue:
                                        self._parameters.residue = res_info
                                except IndexError:
                                    pass
                        
                        ntitle_count += 1
                        if ntitle_count >= expected_ntitle:
                            current_section = None
                    continue
                
                # Parse sections
                if current_section == 'NATOM':
                    # Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
                    
                    parts = line.split()
                    if len(parts) >= 8:
                        atom_id = int(parts[0])
                        segment_id = parts[1]
                        residue_id = int(parts[2])
                        residue_name = parts[3]
                        atom_name = parts[4]
                        atom_type = parts[5]
                        charge = float(parts[6])
                        mass = float(parts[7])
                        self.beads[atom_name] = {
                            'type': atom_type,
                            'charge': charge,
                            'mass': mass
                        }
                        
                        if not self._parameters.molecule:
                            self._parameters.molecule = segment_id
                            
                        # TODO - This is not correct 
                        if not self._parameters.residue:
                            self._parameters.residue = residue_name
                        
                        # Store extended segment information
                        if segment_id not in self._parameters.segments:
                            self._parameters.segments[segment_id] = {}

                        
                        if not self._parameters.residue and len(parts) >= 4:
                            self._parameters.residue = parts[3]
                        
                        atoms_seen += 1
                        
                elif current_section == 'NBOND':
                  
                    indices = [int(idx) for idx in line.split()]
                    bead_names = list(self.beads.keys())
                    
                    
                    for i in range(0, len(indices), 2):
                        if i + 1 < len(indices):
                            idx1, idx2 = indices[i] - 1, indices[i + 1] - 1  # Convert to 0-based
                            if idx1 < len(bead_names) and idx2 < len(bead_names):
                                self.bonds.append([
                                    bead_names[idx1],
                                    bead_names[idx2],
                                    1.0,  # Default bond length TODO 
                                    "1"   # Default bond function type TODO 
                                ])
                                
                elif current_section == 'NTHETA':
                    # Angles are listed as triplets
                    indices = [int(idx) for idx in line.split()]
                    bead_names = list(self.beads.keys())
             
                    for i in range(0, len(indices), 3):
                        if i + 2 < len(indices):
                            idx1, idx2, idx3 = indices[i] - 1, indices[i + 1] - 1, indices[i + 2] - 1
                            if all(idx < len(bead_names) for idx in [idx1, idx2, idx3]):
                                self.angles.append([
                                    bead_names[idx1],
                                    bead_names[idx2],
                                    bead_names[idx3],
                                    180.0,  # Default angle TODO
                                    "1"     # Default angle function type TODO
                                ])
                                
                elif current_section == 'NPHI':
                    # Dihedrals quadruplets of atom indices
                    indices = [int(idx) for idx in line.split()]
                    bead_names = list(self.beads.keys())
                    
           
                    for i in range(0, len(indices), 4):
                        if i + 3 < len(indices):
                            idx1, idx2, idx3, idx4 = [indices[j] - 1 for j in range(i, i + 4)]
                            if all(idx < len(bead_names) for idx in [idx1, idx2, idx3, idx4]):
                                self.dihedrals.append([
                                    bead_names[idx1],
                                    bead_names[idx2],
                                    bead_names[idx3],
                                    bead_names[idx4],
                                    "1",    # Default dihedral function type TODO
                                    [0.0]   # Default dihedral parameters TODO
                                ])
                                
                elif current_section == 'NIMPHI':
                    # Impropers are listed as quadruplets of atom indices
                    indices = [int(idx) for idx in line.split()]
                    bead_names = list(self.beads.keys())
                    
                    
                    for i in range(0, len(indices), 4):
                        if i + 3 < len(indices):
                            idx1, idx2, idx3, idx4 = [indices[j] - 1 for j in range(i, i + 4)]
                            if all(idx < len(bead_names) for idx in [idx1, idx2, idx3, idx4]):
                                self.impropers.append([
                                    bead_names[idx1],
                                    bead_names[idx2],
                                    bead_names[idx3],
                                    bead_names[idx4],
                                    "2",    # Default improper function type TODO
                                    [0.0]   # Default improper parameters TODO
                                ])
                                
            print(self._parameters)
                                
        finally:
            if self.is_open():
                self.close()
                
    def write(self) -> None:
        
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
           
            self._fio.write("PSF\n\n")
            self._fio.write("       1 !NTITLE\n")
            self._fio.write(" REMARKS Generated by PSFTopology class - Shapespyer\n\n")

       
            bead_names = list(self.beads.keys())
            num_atoms = len(self.beads)
            self._fio.write(f"{num_atoms:>8} !NATOM\n")
            
            for i, (bead_name, bead_data) in enumerate(self.beads.items(), 1):
                # Format: ID SEGID RESID RESNAME ATOMNAME ATOMTYPE CHARGE MASS
                atom_line = (f"{i:>8} MAIN {1:>4} {self._parameters.residue:<4} "
                            f"{bead_name:<4} {bead_data['type']:<4} "
                            f"{bead_data['charge']:>10.6f} {bead_data.get('mass', 1.0):>10.4f}\n")
                self._fio.write(atom_line)

         
            self._fio.write(f"\n{len(self.bonds):>8} !NBOND: bonds\n")
            if self.bonds:
                self._write_grouped_items(self.bonds, 4)  # 4 bond pairs per line


            self._fio.write(f"\n{len(self.angles):>8} !NTHETA: angles\n")
            if self.angles:
                self._write_grouped_items(self.angles, 3)  # 3 angle triplets per line

            proper_dihedrals = []
            improper_dihedrals = []
            
     
            for dihedral in self.dihedrals:
               
                func_type = dihedral[4]  # Based on [atom1, atom2, atom3, atom4, func, params]
                if str(func_type) == '2':  
                    improper_dihedrals.append(dihedral)
                else:  
                    proper_dihedrals.append(dihedral)
            
            # Add impropers
            improper_dihedrals.extend(self.impropers)
            
           
            self._fio.write(f"\n{len(proper_dihedrals):>8} !NPHI: dihedrals\n")
            if proper_dihedrals:
                self._write_grouped_dihedrals(proper_dihedrals)

            
            self._fio.write(f"\n{len(improper_dihedrals):>8} !NIMPHI: impropers\n")
            if improper_dihedrals:
                self._write_grouped_dihedrals(improper_dihedrals)

            # Write empty sections
            for section in ["NDON: donors", "NACC: acceptors", "NNB"]:
                self._fio.write(f'\n{"0":>8} !{section}\n\n')

        finally:
            if self.is_open():
                self.close()

    def _write_grouped_items(self, items: List[List], items_per_line: int) -> None:
        bead_names = list(self.beads.keys())
        line_buffer = []
        
        for item in items:
        
            atom_names = item[:2] if items_per_line == 4 else \
                        item[:3] if items_per_line == 3 else \
                        item[:4]  # For dihedrals/impropers
            
            try:
                # Convert bead names to 1-based indices
                indices = [bead_names.index(name) + 1 for name in atom_names]
                line_buffer.extend(indices)
                
                # Write line when buffer is full
                if len(line_buffer) >= items_per_line * 2: 
                    self._fio.write(''.join(f"{idx:>8}" for idx in line_buffer[:items_per_line * 2]))
                    self._fio.write('\n')
                    line_buffer = line_buffer[items_per_line * 2:]
            except ValueError as e:
                raise ValueError(f"Invalid bead name in {item}: {e}")
        
        # Write any remaining items
        if line_buffer:
            self._fio.write(''.join(f"{idx:>8}" for idx in line_buffer))
            self._fio.write('\n')

    def _write_grouped_dihedrals(self, dihedrals: List[List]) -> None:
        
        bead_names = list(self.beads.keys())
        ATOMS_PER_LINE = 2  
        ATOMS_PER_DIHEDRAL = 4
        
        line_buffer = []
        
        for dihedral in dihedrals:

            atom_names = dihedral[:4]
            
            try:
                # Convert bead names to 1-based indices
                indices = [bead_names.index(name) + 1 for name in atom_names]
                line_buffer.extend(indices)
                
                # Write line when we have 2 complete dihedrals (8 indices)
                if len(line_buffer) >= ATOMS_PER_LINE * ATOMS_PER_DIHEDRAL:
                    self._fio.write(''.join(f"{idx:>8}" for idx in line_buffer[:ATOMS_PER_LINE * ATOMS_PER_DIHEDRAL]))
                    self._fio.write('\n')
                    line_buffer = line_buffer[ATOMS_PER_LINE * ATOMS_PER_DIHEDRAL:]
            except ValueError as e:
                raise ValueError(f"Invalid bead name in dihedral {atom_names}: {e}")
        
        # Write any remaining dihedrals
        if line_buffer:
            self._fio.write(''.join(f"{idx:>8}" for idx in line_buffer))
            self._fio.write('\n')