"""
.. module:: convert_mapping
   :platform: Linux - tested, Windows (WSL Ubuntu) - NOT TESTED
   :synopsis: Class for converting a .map and .itp file to a JSON mapping file.

.. moduleauthor:: Saul Beck <saul.beck[@]stfc.ac.uk>

The module contains class MartiniMappingConverter 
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

import json
from shapes.ioports import iotop
from shapes.ioports.iotop import ITPTopology

class MartiniMappingConverter:
    """
    Converter for Martini mapping files to JSON format.
    
    Handles parsing and conversion of .map and .itp files containing molecular mapping
    information obtainable from the Martini Force Field Initiative website
    https://cgmartini.nl/

    Attributes
    ----------
    beads : list
        List of bead dictionaries, each containing bead information
    bonds : list
        List of bond definitions between beads
    angles : list
        List of angle definitions between beads
    residue_name : str
        Name of the residue being mapped
    """

    def __init__(self):
        self._topology = ITPTopology()
        self.beads = [] #{}
        self.bonds = []
        self.angles = []
        self.residue_name = ""
        self.molecule = ""

    def parse_map_file(self, map_content: str):
        """
        Parse .map file content to extract mapping information.
        
        Parameters
        ----------
        map_content : str
            Content of the .map file as string

        Notes
        -----
        Processes the file content to extract:
        - Residue name from [molecule] section
        - Atom to bead mappings from [atoms] section
        Updates the instance's beads list and residue_name
        """
        current_section = ""
        bead_map = {}  # Temporary dictionary to map bead names to atoms
        
        for line in map_content.split('\n'):
            line = line.strip()
            if not line or line.startswith(';'):
                continue
                
            if line.startswith('['):
                current_section = line.strip('[]').strip()
                continue
                
            if current_section == "molecule":
                self.residue_name = line.strip()
                self.molecule = line.strip()
            elif current_section == "atoms":
                parts = line.split()
                if len(parts) >= 3:
                    atom_name = parts[1]
                    bead_names = parts[2:]
                    
                    for bead_name in bead_names:
                        if bead_name not in bead_map:
                            bead_map[bead_name] = []
                        bead_map[bead_name].append(atom_name)
        
        # Convert bead_map to a list of bead dictionaries
        for bead_name, atoms in bead_map.items():
            self.beads.append({
                "name": bead_name,
                "residue": self.residue_name,
                "atoms": atoms,
                "weights": [],
                "type": "",
                "charge": 0.0,
                "mass": 0.0
            })
            # AB: original variant:
            # self.beads[bead_name] = {
            #     "atoms": atoms,
            #     "weights": [],
            #     "type": "",
            #     "charge": 0.0,
            #     "mass": 0.0

    # end of parse_map_file()
    
    def update_from_itp(self, itp_topology:ITPTopology) -> None:
        """
        Parse .itp file content to extract additional information.
        
        Parameters
        ----------
        itp_content : str
            Content of the .itp file as string

        Notes
        -----
        Processes the file content to extract:
        - Bead types and charges from [atoms] section
        - Bond definitions from [bonds] section
        - Angle definitions from [angles] section
        Updates the instance's beads, bonds, and angles attributes
        """
        print(f"\nitp_topology.beads = {itp_topology.beads}\n")
        # Update bead information
        for bead_name, bead_data in itp_topology.beads.items():
            if bead_name in self._topology.beads:
                self._topology.beads[bead_name].update({
                    "type": bead_data.get("type", ""),
                    "charge": bead_data.get("charge", 0.0),
                    "mass": bead_data.get("mass", 0.0)
                })

        # Update bonds and angles
        self.bonds = itp_topology.bonds.copy()
        self.angles = itp_topology.angles.copy()
    # end of update_from_itp()

    def parse_itp_file(self, itp_content: str) -> None:
        """
        Parse .itp file content to extract additional information.

        Parameters
        ----------
        itp_content : str
            Content of the .itp file as string

        Notes
        -----
        Processes the file content to extract:
        - Bead types and charges from [atoms] section
        - Bond definitions from [bonds] section
        - Angle definitions from [angles] section
        Updates the instance's beads, bonds, and angles attributes
        """

        for line in itp_content.split('\n'):
            line = line.strip()
            if not line or line.startswith(';'):
                continue

            if line.startswith('['):
                current_section = line.strip('[]').strip()
                continue

            if current_section == "atoms":
                parts = line.split()
                if len(parts) >= 7:
                    bead_name = parts[4]
                    bead_type = parts[1]
                    charge = float(parts[6])

                    if bead_name in self.beads:
                        self.beads[bead_name]["type"] = bead_type
                        self.beads[bead_name]["charge"] = charge
            elif current_section == "bonds":
                parts = line.split()
                if len(parts) >= 4:
                    idx1, idx2 = int(parts[0])-1, int(parts[1])-1
                    bfunc  = parts[2]         # function to restrain the bond
                    length = float(parts[3])  # target bond length / nm
                    bead_names = list(self.beads.keys())
                    if idx1 < len(bead_names) and idx2 < len(bead_names):
                        self.bonds.append([
                            bead_names[idx1],
                            bead_names[idx2],
                            length,
                            bfunc
                        ])
            elif current_section == "angles":
                parts = line.split()
                if len(parts) >= 5:
                    idx1, idx2, idx3 = int(parts[0])-1, int(parts[1])-1, int(parts[2])-1
                    afunc = parts[3]         # function to restrain the angle
                    angle = float(parts[4])  # target angle / degrees
                    bead_names = list(self.beads.keys())
                    if all(idx < len(bead_names) for idx in [idx1, idx2, idx3]):
                        self.angles.append([
                            bead_names[idx1],
                            bead_names[idx2],
                            bead_names[idx3],
                            angle,
                            afunc
                        ])
    # end of parse_itp_file()

    def to_json(self) -> dict:
        """
        Convert the parsed data to JSON format.
        
        Returns
        -------
        dict
            Dictionary containing structured mapping data with molecule name at the top level,
            followed by beads, bonds, and angles
        """
        return {
                    self.molecule: {
                        "residue": self.residue_name,
                        "beads": self.beads,
                        "bonds": self.bonds,
                        "angles": self.angles
                    }
                }
    # end of to_json()
 
def convert_mapping_files(map_file_path: str, itp_file_path: str, output_path: str):
        """
        Convert Martini mapping files to JSON format.
        
        Parameters
        ----------
        map_file_path : str
            Path to the input .map file
        itp_file_path : str
            Path to the input .itp file
        output_path : str
            Path where the output JSON file should be saved

        Notes
        -----
        Reads and processes both input files, combines their information,
        and saves the result in JSON format
        """
        converter = MartiniMappingConverter()
        
        with open(map_file_path, 'r') as f:
            converter.parse_map_file(f.read())

        # AB: original variant:
        # with open(itp_file_path, 'r') as f:
        #     converter.parse_itp_file(f.read())

        itp_topology = iotop.ITPTopology(itp_file_path, "r")
        converter.update_from_itp(itp_topology)

        output_data = converter.to_json()
        with open(output_path, 'w') as f:
            json.dump(output_data, f, indent=2)
# =======
#     Notes
#     -----
#     Reads and processes both input files, combines their information,
#     and saves the result in JSON format
#     """
#     converter = MartiniMappingConverter()
#
#     with open(map_file_path, 'r') as f:
#         converter.parse_map_file(f.read())
#
#     with open(itp_file_path, 'r') as f:
#         converter.parse_itp_file(f.read())
#
#     output_data = converter.to_json()
#     with open(output_path, 'w') as f:
#         json.dump(output_data, f, indent=2)
# >>>>>>> Stashed changes
# end of convert_mapping_files()
