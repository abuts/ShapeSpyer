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

import yaml
import json
from pathlib import Path
from typing import Dict, List, Set, Tuple, Union
# from dataclasses import fields #, dataclass, asdict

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
        #print(mapping_data)
        self.residues = mapping_data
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

            for bond in res_data.get("bonds", []):
                # if "idx1" not in bond or "idx2" not in bond:
                # if "indx" not in bond.to_dict():
                if "indx" not in bond:
                    raise ValueError(
                        f"Bond {bond.get('name')} missing key 'indx' in residue {res_name}"
                        #f"Bond {bond.get('name')} missing idx1/idx2 in residue {res_name}"
                    )

    def _validate_atom_names(self, available_atoms):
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
        for res_name, res_data in self.residues.items():
            # for bead_name, bead_data in self.bonds.items():
            for bead in res_data.get("beads", []):
                for atom in bead["atoms"]:
                    if atom not in available_atoms:
                        missing_atoms.append((bead["name"], atom))
        return len(missing_atoms) == 0, missing_atoms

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

        # res_data = self.residues[res_name]
        # beads = res_data.get("beads", [])
        #
        # for bead in beads:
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

        res_data = self.residues[res_name]
        beads = res_data.get("beads", [])
        bonds = res_data.get("bonds", [])

        bead_index = None
        for i, bead in enumerate(beads):
            if bead["name"] == bead_name:
                bead_index = i
                break

        if bead_index is None:
            return []

        relevant_bonds = []
        for bond in bonds:
            # if bead_index in [bond["idx1"], bond["idx2"]]:
            if bead_index in [bond["indx"][0], bond["indx"][1]]:
                bond_data = bond.copy()
                bond_data["bead1"] = beads[bond["indx"][0]]["name"]
                bond_data["bead2"] = beads[bond["indx"][1]]["name"]
                # bond_data["bead1"] = beads[bond["idx1"]]["name"]
                # bond_data["bead2"] = beads[bond["idx2"]]["name"]
                relevant_bonds.append(bond_data)

        return relevant_bonds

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

        angles = self.residues[res_name].get("angles", [])

        relevant_angles = []

        for angle in angles:
            #if bead_name in [angle.get("idx1"), angle.get("idx2"), angle.get("idx3")]:
            if bead_name in [angle.get("indx")[0], angle.get("indx")[1], angle.get("indx")[2]]:
                relevant_angles.append(angle)

        return relevant_angles

    def get_connected_beads(self, res_name: str, bead_name: str) -> List[str]:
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
            return []

        res_data = self.residues[res_name]

        beads = res_data.get("beads", [])

        connected = []

        bead_index = None

        for i, b in enumerate(beads):
            if b["name"] == bead_name:
                bead_index = i
                break
        if bead_index == None:
            return connected

        for bond in res_data.get("bonds", []):
            #idx1, idx2 = bond["idx1"], bond["idx2"]
            idx1, idx2 = bond["indx"][0], bond["indx"][1]
            if bead_index == idx1:
                connected.append(beads[idx2]["name"])
            elif bead_index == idx2:
                connected.append(beads[idx1]["name"])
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

    def get_bead_names(self, res_name: str = None) -> Tuple[str]:
        """
        Get all unique bead types, optionally filtered by residue.

        Parameters
        ----------
        res_name : str, optional
            Name of residue to filter by

        Returns
        -------
        set
            Set of unique bead names
        """
        if res_name:
            if res_name not in self.residues:
                return tuple()
            return tuple({bead["name"] for bead in self.residues[res_name].get("beads", [])})
        else:
            names = []
            for res_data in self.residues.values():
                names.extend(bead["name"] for bead in res_data.get("beads", []))
            return tuple(names)

    def save_to_file(self, fpath: Union[str, Path], format: str = "json") -> None:
        """
        Save the molecular mapping to a file.

        Parameters
        ----------
        fpath : str or Path
            Path where to save the mapping file
        format : str, optional
            Format to save in ('yaml' or 'json')
        """

        fpath = Path(fpath)
        with open(fpath, "w") as f:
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
