"""
.. module:: MoleculeMapper
   :platform: Linux - tested, Windows (WSL Ubuntu) - NOT TESTED
   :synopsis: Class for coarse-graining 

.. moduleauthor:: Saul Beck <saul.beck[@]stfc.ac.uk>

The module contains class MoleculeMapper 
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
import yaml
import json
from pathlib import Path
from typing import Dict, List, Set, Tuple, Union


class MoleculeMapper:
    @classmethod
    def from_file(cls, filepath: Union[str, Path]) -> "MoleculeMapper":
        """
        Create a MoleculeMapper instance from either a JSON or YAML file.

        Parameters
        ----------
        filepath : str or Path
            Path to the mapping file (either .json or .yaml/.yml)

        Returns
        -------
        MoleculeMapper
            Initialised molecule mapper instance
        """
        filepath = Path(filepath)

        if not filepath.exists():
            raise FileNotFoundError(f"Mapping file not found: {filepath}")

        with open(filepath, "r") as f:
            if filepath.suffix.lower() in [".yaml", ".yml"]:
                try:
                    mapping_data = yaml.safe_load(f)
                except yaml.YAMLError as e:
                    raise ValueError(f"Error parsing YAML file: {e}")
            elif filepath.suffix.lower() == ".json":
                try:
                    mapping_data = json.load(f)
                except json.JSONDecodeError as e:
                    raise ValueError(f"Error parsing JSON file: {e}")
            else:
                raise ValueError(f"Unsupported file format: {filepath.suffix}")

        return cls(mapping_data)

    def __init__(self, mapping_data: Dict):
        """
        Initialize molecular mapping from configuration data.

        Parameters
        ----------
        mapping_data : dict
            Configuration data containing bead definitions, bond connections,
            and angle constraints for molecular mapping
        """
        self.residues = mapping_data  # Store all residues
        self._validate_mapping()

    def _validate_mapping(self) -> None:
        """Validate molecular mapping configuration for consistency and completeness."""
        required_bead_fields = ["atoms", "weights", "type", "charge", "mass"]

        for res_name, res_data in self.residues.items():
            for bead in res_data.get("beads", []):
                bead_name = bead["name"]
                missing_fields = [
                    field for field in required_bead_fields if field not in bead
                ]
                if missing_fields:
                    raise ValueError(
                        f"Bead {bead_name} in residue {res_name} missing required fields: {missing_fields}"
                    )

                if not isinstance(bead["atoms"], list):
                    raise ValueError(f"Atoms for bead {bead_name} must be a list")

            self._validate_connectivity(res_name)

    def _validate_connectivity(self, res_name: str) -> None:
        """
        Validate molecular connectivity for a specific residue.

        Parameters
        ----------
        res_name : str
            Name of the residue to validate
        """
        residue = self.residues[res_name]
        all_bead_names = {bead["name"] for bead in residue.get("beads", [])}

        # Check bonds
        for bond in residue.get("bonds", []):
            if len(bond) not in (4, 5):
                raise ValueError(f"Invalid bond format in {res_name}: {bond}")

            if bond[0] not in all_bead_names:
                raise ValueError(f"Bond references non-existent bead in {res_name}: {bond[0]}")
            if bond[1] not in all_bead_names:
                raise ValueError(f"Bond references non-existent bead in {res_name}: {bond[1]}")

            if not isinstance(bond[2], (int, float)):
                raise ValueError(f"Bond length must be a number in {res_name}: {bond[2]}")

            if not isinstance(bond[3], (int, str)):
                raise ValueError(f"Bond function must be an integer or string in {res_name}: {bond[3]}")

            if len(bond) == 5 and not isinstance(bond[4], dict):
                raise ValueError(f"Bond metadata must be a dictionary in {res_name}: {bond[4]}")

        # Check angles
        for angle in residue.get("angles", []):
            if len(angle) not in (5, 6):
                raise ValueError(f"Invalid angle format in {res_name}: {angle}")

            for i in range(3):
                if angle[i] not in all_bead_names:
                    raise ValueError(f"Angle references non-existent bead in {res_name}: {angle[i]}")

            if not isinstance(angle[3], (int, float)):
                raise ValueError(f"Angle value must be a number in {res_name}: {angle[3]}")

            if not isinstance(angle[4], (int, str)):
                raise ValueError(f"Angle function must be an integer or string in {res_name}: {angle[4]}")

            if len(angle) == 6 and not isinstance(angle[5], dict):
                raise ValueError(f"Angle metadata must be a dictionary in {res_name}: {angle[5]}")

    def get_bead_info(self, res_name: str, bead_name: str) -> Dict:
        """
        Retrieve detailed information about a specific molecular bead.

        Parameters
        ----------
        res_name : str
            Name of the residue
        bead_name : str
            Name of the bead

        Returns
        -------
        dict
            Detailed bead configuration or empty dict if not found
        """
        if res_name not in self.residues:
            return {}

        for bead in self.residues[res_name].get("beads", []):
            if bead["name"] == bead_name:
                return bead
        return {}

    def get_bonds_containing_bead(self, res_name: str, bead_name: str) -> List:
        """
        Find all molecular bonds involving a specific bead.

        Parameters
        ----------
        res_name : str
            Name of the residue
        bead_name : str
            Name of the bead

        Returns
        -------
        list
            All bond definitions containing the specified bead
        """
        if res_name not in self.residues:
            return []
        return [bond for bond in self.residues[res_name].get("bonds", []) 
                if bead_name in bond[:2]]
    def is_valid_residue(self, residue_name: str) -> bool:
        """
        Check if a residue is valid in the mapping.

        Parameters
        ----------
        residue_name : str
            Name of the residue to check

        Returns
        -------
        bool
            True if residue exists in mapping, False otherwise
        """
        return residue_name in self.residues
    def get_beads_for_residue(self, residue_name: str) -> List[Dict]:
            """
            Retrieve all beads associated with a specific residue.

            Parameters
            ----------
            residue_name : str
                Name of the residue

            Returns
            -------
            list
                List of bead dictionaries for the specified residue
            """
            if residue_name not in self.residues:
                return []
            return self.residues[residue_name].get("beads", [])
    def get_angles_containing_bead(self, res_name: str, bead_name: str) -> List:
        """
        Find all molecular angles involving a specific bead.

        Parameters
        ----------
        res_name : str
            Name of the residue
        bead_name : str
            Name of the bead

        Returns
        -------
        list
            All angle definitions containing the specified bead
        """
        if res_name not in self.residues:
            return []
        return [angle for angle in self.residues[res_name].get("angles", []) 
                if bead_name in angle[:3]]

    def get_connected_beads(self, res_name: str, bead_name: str) -> Set[str]:
        """
        Identify all beads directly bonded to a specific bead.

        Parameters
        ----------
        res_name : str
            Name of the residue
        bead_name : str
            Name of the bead

        Returns
        -------
        set
            Collection of bead identifiers directly connected to the specified bead
        """
        if res_name not in self.residues:
            return set()

        connected = set()
        for bond in self.residues[res_name].get("bonds", []):
            if bond[0] == bead_name:
                connected.add(bond[1])
            elif bond[1] == bead_name:
                connected.add(bond[0])
        return connected

    def get_all_residues(self) -> List[str]:
        """
        Get all residue names in the mapping.

        Returns
        -------
        list
            List of all residue names
        """
        return list(self.residues.keys())

    def get_bead_types(self, res_name: str = None) -> Set[str]:
        """
        Get all unique bead types, optionally filtered by residue.

        Parameters
        ----------
        res_name : str, optional
            Name of residue to filter by

        Returns
        -------
        set
            Set of unique bead types
        """
        if res_name:
            if res_name not in self.residues:
                return set()
            return {bead["type"] for bead in self.residues[res_name].get("beads", [])}
        else:
            types = set()
            for res_data in self.residues.values():
                types.update(bead["type"] for bead in res_data.get("beads", []))
            return types

    def save_to_file(self, filepath: Union[str, Path], format: str = "json") -> None:
        """
        Save the molecular mapping to a file.

        Parameters
        ----------
        filepath : str or Path
            Path where to save the mapping file
        format : str, optional
            Format to save in ('yaml' or 'json')
        """
        filepath = Path(filepath)
        with open(filepath, "w") as f:
            if format.lower() == "yaml":
                yaml.dump(self.residues, f, default_flow_style=False, sort_keys=False)
            elif format.lower() == "json":
                json.dump(self.residues, f, indent=2)
            else:
                raise ValueError(f"Unsupported format: {format}. Use 'yaml' or 'json'.")

    def __str__(self) -> str:
        """Generate a string representation of the mapping."""
        parts = []
        for res_name, res_data in self.residues.items():
            parts.append(
                f"{res_name}: {len(res_data.get('beads', []))} beads, "
                f"{len(res_data.get('bonds', []))} bonds, "
                f"{len(res_data.get('angles', []))} angles"
            )
        return "MoleculeMapper with:\n" + "\n".join(parts)
