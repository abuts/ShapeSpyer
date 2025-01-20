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

        Raises
        ------
        ValueError
            If the file format is not supported or file cannot be parsed
        FileNotFoundError
            If the file does not exist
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

        # Extract first key-value pair as molecule name and data
        if len(mapping_data) != 1:
            raise ValueError("Mapping file must contain exactly one molecule")

        molecule_name = next(iter(mapping_data))
        molecule_data = mapping_data[molecule_name]

        return cls(molecule_name, molecule_data)

    def __init__(self, molecule_name: str, mapping_data: Dict):
        """
        Initialize molecular mapping from configuration data.

        Parameters
        ----------
        molecule_name : str
            Name of the molecule
        mapping_data : dict
            Configuration data containing bead definitions, bond connections,
            and angle constraints for molecular mapping
        """
        self.molecule_name = molecule_name
        self.residue = mapping_data.get("residue", "")
        self.beads = mapping_data.get("beads", [])
        self.bonds = mapping_data.get("bonds", [])
        self.angles = mapping_data.get("angles", [])
        self._validate_mapping()

    def is_valid_residue(self, res_name: str) -> bool:
        """
        Check if a residue is supported by this molecular mapping.

        Parameters
        ----------
        res_name : str
            Name of the residue to validate

        Returns
        -------
        bool
            True if residue is supported in the mapping, False otherwise
        """
        return not self.residue or res_name in self.residue

    def save_to_file(self, filepath: Union[str, Path], format: str = "json") -> None:
        """
        Save the molecular mapping to a file in either YAML or JSON format.

        Parameters
        ----------
        filepath : str or Path
            Path where the mapping file should be saved
        format : str, optional
            Format to save the file in ('yaml' or 'json'), defaults to 'json'

        Raises
        ------
        ValueError
            If the specified format is not supported
        """
        filepath = Path(filepath)
        data = self.to_dict()

        with open(filepath, "w") as f:
            if format.lower() == "yaml":
                yaml.dump(data, f, default_flow_style=False, sort_keys=False)
            elif format.lower() == "json":
                json.dump(data, f, indent=2)
            else:
                raise ValueError(f"Unsupported format: {format}. Use 'yaml' or 'json'.")

        # end of save_to_file()

    def _validate_mapping(self) -> None:
        """
        Validate molecular mapping configuration for consistency and completeness.
        """
        required_bead_fields = ["atoms", "weights", "type", "charge", "mass"]

        for bead in self.beads:
            bead_name = bead["name"]
            missing_fields = [
                field for field in required_bead_fields if field not in bead
            ]
            if missing_fields:
                raise ValueError(
                    f"Bead {bead_name} missing required fields: {missing_fields}"
                )

            if not isinstance(bead["atoms"], list):
                raise ValueError(f"Atoms for bead {bead_name} must be a list")

        self._validate_connectivity()

        # end of _validate_mapping()

    def _validate_connectivity(self) -> None:
        """
        Validate molecular connectivity by ensuring all bond and angle references exist.

        Raises
        ------
        ValueError
            If any bonds or angles reference non-existent beads or have invalid formats
        """
        # Get all bead names
        all_bead_names = {bead["name"] for bead in self.beads}

        # Check bonds
        for bond in self.bonds:
            if len(bond) not in (4, 5):
                raise ValueError(f"Invalid bond format: {bond}. ")

            if bond[0] not in all_bead_names:
                raise ValueError(f"Bond references non-existent bead: {bond[0]}")
            if bond[1] not in all_bead_names:
                raise ValueError(f"Bond references non-existent bead: {bond[1]}")

            if not isinstance(bond[2], (int, float)):
                raise ValueError(f"Bond length must be a number: {bond[2]}")

            if not isinstance(bond[3], (int, str)):
                raise ValueError(
                    f"Bond function must be an integer or string: {bond[3]}"
                )

            if len(bond) == 5 and not isinstance(bond[4], dict):
                raise ValueError(f"Bond metadata must be a dictionary: {bond[4]}")

        # Check angles
        for angle in self.angles:
            if len(angle) not in (5, 6):
                raise ValueError(f"Invalid angle format: {angle}. ")

            # Check if referenced beads exist
            for i in range(3):
                if angle[i] not in all_bead_names:
                    raise ValueError(f"Angle references non-existent bead: {angle[i]}")

            # Check if angle value is valid
            if not isinstance(angle[3], (int, float)):
                raise ValueError(f"Angle value must be a number: {angle[3]}")

            # Check if function is valid - could be integer or string representation
            if not isinstance(angle[4], (int, str)):
                raise ValueError(
                    f"Angle function must be an integer or string: {angle[4]}"
                )

            # If metadata is present, validate it's a dictionary
            if len(angle) == 6 and not isinstance(angle[5], dict):
                raise ValueError(f"Angle metadata must be a dictionary: {angle[5]}")

        # end of _validate_connectivity()

    def get_bead_info(self, bead_name: str) -> Dict:
        """
        Retrieve detailed information about a specific molecular bead.

        Parameters
        ----------
        bead_name : str
            Identifier of the bead

        Returns
        -------
        dict
            Detailed bead configuration or empty dict if not found
        """
        for bead in self.beads:
            if bead["name"] == bead_name:
                return bead
        return {}

        # end of get_bead_info()

    def get_bonds_containing_bead(self, bead_name: str) -> List:
        """
        Find all molecular bonds involving a specific bead.

        Parameters
        ----------
        bead_name : str
            Identifier of the bead

        Returns
        -------
        list
            All bond definitions containing the specified bead
        """
        return [bond for bond in self.bonds if bead_name in bond[:2]]

        # end of get_bonds_containing_bead()

    def get_angles_containing_bead(self, bead_name: str) -> List:
        """
        Find all molecular angles involving a specific bead.

        Parameters
        ----------
        bead_name : str
            Identifier of the bead

        Returns
        -------
        list
            All angle definitions containing the specified bead
        """
        return [angle for angle in self.angles if bead_name in angle[:3]]

        # end of get_angles_containing_bead()

    def get_connected_beads(self, bead_name: str) -> Set[str]:
        """
        Identify all beads directly bonded to a specific bead.

        Parameters
        ----------
        bead_name : str
            Identifier of the bead

        Returns
        -------
        set
            Collection of bead identifiers directly connected to the specified bead
        """
        connected = set()
        for bond in self.bonds:
            if bond[0] == bead_name:
                connected.add(bond[1])
            elif bond[1] == bead_name:
                connected.add(bond[0])
        return connected

        # end of get_connected_beads()

    def calculate_mass(self, bead_name: str) -> float:
        """
        Get the mass of a molecular bead.

        Parameters
        ----------
        bead_name : str
            Identifier of the bead

        Returns
        -------
        float
            Mass of the bead (0.0 if not specified)
        """
        bead = self.get_bead_info(bead_name)
        return bead.get("mass", 0.0)

        # end of calculate_mass()

    def get_bead_types(self) -> Set[str]:
        """
        Retrieve all unique bead types defined in the molecular mapping.

        Returns
        -------
        set
            Collection of unique bead type identifiers
        """
        return {bead["type"] for bead in self.beads}

        # end of get_bead_types()

    def get_all_residues(self) -> List[str]:
        """
        Retrieve all unique residues defined in the molecular mapping.

        Returns
        -------
        list
            Collection of unique residue identifiers
        """
        return list(set(bead.get("residue", "") for bead in self.beads))

        # end of get_all_residues()

    def to_dict(self) -> Dict:
        """
        Convert the molecular mapping to a dictionary format.

        Returns
        -------
        dict
            Complete mapping configuration as a dictionary
        """
        return {
            self.molecule_name: {
                "residue": self.residue,
                "beads": self.beads,
                "bonds": self.bonds,
                "angles": self.angles,
            }
        }

        # end of to_dict()

    def get_beads_for_residue(self, residue: str) -> List[Dict]:
        """
        Retrieve all beads associated with a specific residue.

        Parameters
        ----------
        residue : str
            Identifier of the residue

        Returns
        -------
        list
            List of beads associated with the specified residue
        """
        return [bead for bead in self.beads if bead.get("residue") == residue]

        # end of get_all_residues()

    def __str__(self) -> str:
        """
        Generate a string representation of the molecular mapping.

        Returns
        -------
        str
            Summary of the mapping configuration
        """
        return (
            f"MoleculeMapper for {self.molecule_name} with {len(self.beads)} beads, "
            f"{len(self.bonds)} bonds, and {len(self.angles)} angles"
        )

    def validate_atom_names(
        self, available_atoms: Set[str]
    ) -> Tuple[bool, List[Tuple[str, str]]]:
        """
        Verify that all referenced atoms exist in the available atom set.

        Parameters
        ----------
        available_atoms : set
            Set of valid atom identifiers

        Returns
        -------
        tuple
            (bool, list) - Validation success status and list of missing atoms
        """
        missing_atoms = []
        for bead in self.beads:
            for atom in bead["atoms"]:
                if atom not in available_atoms:
                    missing_atoms.append((bead["name"], atom))
        return len(missing_atoms) == 0, missing_atoms

        # end of validate_atom_names()
