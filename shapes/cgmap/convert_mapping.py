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

from typing import Dict, List, Tuple
from shapes.ioports.iotop import ITPTopology


class MartiniMappingConverter:
    """
    Converter for Martini mapping files to JSON format.

    Handles parsing and conversion of .map and .itp files containing molecular mapping
    information obtainable from the Martini Force Field Initiative website
    https://cgmartini.nl/

    Attributes
    ----------
    beads : List[Dict]
        List of bead dictionaries, each containing bead information
    bonds : List
        List of bond definitions between beads
    angles : List
        List of angle definitions between beads
    residue_name : str
        Name of the residue being mapped
    molecule : str
        Name of the molecule being mapped
    """

    def __init__(self):
        """Initialize the MartiniMappingConverter instance."""
        self._topology = ITPTopology()
        self.beads = []  # List of bead dictionaries
        self.bonds = []  # List of bond definitions
        self.angles = []  # List of angle definitions
        self.residue_name = ""  # Name of the residue
        self.molecule = ""  # Name of the molecule

    def parse_map_file(self, map_content: str) -> None:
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
        """
        if not map_content:
            raise ValueError("Map file content is empty")

        current_section = ""
        atom_to_beads: Dict[str, List[str]] = {}

        for line in map_content.split("\n"):
            line = line.strip()
            if not line or line.startswith(";"):
                continue

            if line.startswith("["):
                current_section = line.strip("[]").strip()
                continue

            if current_section == "molecule":
                self.residue_name = line.strip()
                self.molecule = line.strip()
            elif current_section == "atoms":
                parts = line.split()
                if len(parts) >= 3:
                    atom_name = parts[1]
                    bead_assignments = parts[2:]
                    atom_to_beads[atom_name] = bead_assignments

        bead_map: Dict[str, List[Tuple[str, float]]] = {}  # (atom, weight)
        for atom_name, bead_assignments in atom_to_beads.items():
            bead_counts: Dict[str, int] = {}
            for bead_name in bead_assignments:
                bead_counts[bead_name] = bead_counts.get(bead_name, 0) + 1

            total_counts = sum(bead_counts.values())

            for bead_name, count in bead_counts.items():
                weight = count / total_counts
                if bead_name not in bead_map:
                    bead_map[bead_name] = []
                bead_map[bead_name].append((atom_name, weight))

        for bead_name, atom_weights in bead_map.items():
            atoms, weights = zip(*atom_weights) if atom_weights else ([], [])
            self.beads.append(
                {
                    "name": bead_name,
                    "residue": self.residue_name,
                    "atoms": list(atoms),
                    "weights": list(weights),
                    "type": "",
                    "charge": 0.0,
                    "mass": 0.0,
                }
            )

        # Debugging: Print bead map for verification
        # print(f"\nparse_map_file(): Beads from mapping file:")
        # for item in bead_map.items():
        #     print(item)

        # end of parse_map_file()

    def update_from_itp(self, itp_topology: ITPTopology) -> None:
        """
        Parse .itp file content to extract additional information.

        Parameters
        ----------
        itp_topology : ITPTopology
            ITPTopology object containing parsed .itp file data

        Notes
        -----
        Processes the file content to extract:
        - Bead types and charges from [atoms] section
        - Bond definitions from [bonds] section
        - Angle definitions from [angles] section
        Updates the instance's beads, bonds, and angles attributes
        """
        if not itp_topology:
            raise ValueError("ITPTopology object is required")

        for bead in self.beads:
            bead_name = bead["name"]
            if bead_name in itp_topology.beads:
                bead_data = itp_topology.beads[bead_name]

                # Debugging: Print bead data to verify it contains charge and mass
                # print(f"Updating bead {bead_name} with data: {bead_data}")

                # Update bead properties only if the keys exist in bead_data
                if "type" in bead_data:
                    bead["type"] = bead_data["type"]
                if "charge" in bead_data:
                    bead["charge"] = bead_data["charge"]
                if "mass" in bead_data:
                    bead["mass"] = bead_data["mass"]
            else:
                print(f"Warning: Bead {bead_name} not found in .itp file")

        # Update bonds and angles
        self.bonds = itp_topology.bonds.copy()
        self.angles = itp_topology.angles.copy()

        # end of update_from_itp()

    def to_json(self) -> Dict:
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
                "angles": self.angles,
            }
        }

        # end of to_json()
