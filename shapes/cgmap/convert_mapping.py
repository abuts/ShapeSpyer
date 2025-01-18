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

from shapes.ioports.iotop import ITPTopology


class MartiniMappingConverter:
    """
    Converter for Martini mapping files to JSON format.

    Handles parsing and conversion of .map and .itp files containing molecular mapping
    information obtainable from the Martini Force Field Initiative website
    https://cgmartini.nl/

    Attributes
    ----------
    beads : Dictionary
        Dictionary of bead dictionaries, each containing bead information
    bonds : list
        List of bond definitions between beads
    angles : list
        List of angle definitions between beads
    residue_name : str
        Name of the residue being mapped
    """

    def __init__(self):
        self._topology = ITPTopology()
        self.beads = {}
        self.beads = []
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
        """
        current_section = ""
        atom_to_beads = {}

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

        bead_map = {}  # (atom, weight)
        for atom_name, bead_assignments in atom_to_beads.items():
            bead_counts = {}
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
                    "atoms": atoms,
                    "weights": weights,
                    "type": "",
                    "charge": 0.0,
                    "mass": 0.0,
                }
            )

        print(f"\nparse_map_file(): Beads from mapping file:")
        for item in bead_map.items():
            print(item)
    # end of parse_map_file()

    def update_from_itp(self, itp_topology: ITPTopology) -> None:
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
        # Update bead information
        for bead_name, bead_data in itp_topology.beads.items():
            if bead_name in self._topology.beads:
                self._topology.beads[bead_name].update(
                    {
                        "type": bead_data.get("type", ""),
                        "charge": bead_data.get("charge", 0.0),
                        "mass": bead_data.get("mass", 0.0),
                    }
                )

        self.bonds = itp_topology.bonds.copy()
        self.angles = itp_topology.angles.copy()
    # end of update_from_itp()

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
                "angles": self.angles,
            }
        }
    # end of to_json()
