"""
.. module:: cg_config
   :platform: Linux - tested, Windows (WSL Ubuntu) - NOT TESTED
   :synopsis: Class for coarse-graining 

.. moduleauthor:: Saul Beck <saul.beck[@]stfc.ac.uk>

The module contains class CoarseGrainer 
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

import sys
import json
import argparse
from shapes.stage.protovector import Vec3
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protoatom import Atom
from shapes.basics.mendeleyev import Chemistry
from shapes.ioports.iogro import groFile
from shapes.ioports.iopdb import pdbFile
from shapes.cgmap.molecule_mapper import MoleculeMapper
from shapes.cgmap.convert_mapping import MartiniMappingConverter
from shapes.ioports.iotop import ITPTopology


class CoarseGrainer:
    """
    A class to perform coarse-graining of molecular systems.

    Parameters
    ----------
    mapping_file : str
        Path to the JSON mapping file containing bead definitions.
    """

    def __init__(self, mapping_file: str):
        self.mapper = MoleculeMapper.from_file(mapping_file)

    def get_atom_mass(self, atom_name: str) -> float:
        """
        Get the atomic mass of an atom from the Chemistry class.

        Parameters
        ----------
        atom_name : str
            Name of the atom.

        Returns
        -------
        float
            Atomic mass of the atom. Defaults to 12.0 if the atom is not found.
        """
        is_element, element = Chemistry.isElement(atom_name)
        return (
            Chemistry.etable[element]["mau"]
            if is_element and element in Chemistry.etable
            else 12.0
        )

    def calculate_bead_mass(self, atoms: list, weights: list) -> float:
        """
        Calculate the total mass of a bead based on its constituent atoms.

        Parameters
        ----------
        atoms : list
            List of atom names in the bead.

        Returns
        -------
        float
            Total mass of the bead.
        """

        return sum(
            self.get_atom_mass(atom) * weight for atom, weight in zip(atoms, weights)
        )

    def coarse_grain_molecule(self, molecule: Molecule, residue_name: str) -> Molecule:
        """
        Coarse-grain a molecule using the provided residue name.

        Parameters
        ----------
        molecule : Molecule
            The molecule to coarse-grain.
        residue_name : str
            Name of the residue to coarse-grain.

        Returns
        -------
        Molecule
            The coarse-grained molecule.
        """
        molecule.getRvecs(isupdate=True)
        print(f"\ncoarse-graining {molecule}\n")

        cg_mol = Molecule(mindx=molecule.indx)
        cg_mol.name = residue_name

        bead_mols = []
        beads = self.mapper.get_beads_for_residue(residue_name)

        for i, bead in enumerate(beads):
            bead_name = bead["name"]
            bead_atoms = bead["atoms"]
            bead_weights = bead["weights"]
            print(f"\nProcessing bead {bead_name} (#{i}):")
            print("----------------------------------------")
            print("Atom contributions:")
            print("Atom Name | Weight | Position | Mass | Weighted Position")

            bead_mol = Molecule(i, aname=bead_name)
            bead_mols.append(bead_mol)

            for atom in molecule:
                if atom.name in bead_atoms:
                    atom_index = bead_atoms.index(atom.name)
                    weight = bead_weights[atom_index]
                    bead_mols[-1].addItem(atom)
                    print(
                        f"Added {atom} to CG bead {bead_name} # {i} with weight {weight}"
                    )

            bead_mass = self.calculate_bead_mass(bead_atoms, bead_weights)
            cg_atom = Atom(
                bead_name,
                bead["type"],
                bead_mass,
                bead.get("charge", 0.0),
                i,
                bead_mols[-1].getRvec(isupdate=True),
            )
            cg_mol.addItem(cg_atom)
            print(f"\nAdded CG bead {cg_atom} with calculated mass {bead_mass}")

        cg_mol.getRvecs(isupdate=True)
        print(f"\nCreated CG {cg_mol}\n")
        print(f"\nFinal CG molecule summary:")
        print(f"Total beads: {len(cg_mol.items)}")
        print(f"Molecular mass: {sum(atom.mass for atom in cg_mol.items)}")
        print(f"Center of geometry: {cg_mol.getRcog()}")
        return cg_mol

    def write_system_to_pdb(
        self, filename: str, molset: MoleculeSet, box: list, lscale=1.0
    ) -> None:
        """
        Write the coarse-grained system to a PDB file.

        Parameters
        ----------
        filename : str
            Path to the output PDB file.
        molset : MoleculeSet
            The coarse-grained molecule set.
        box : list
            Box dimensions of the system.
        lscale : float, optional
            Scaling factor for box dimensions (default is 1.0).
        """
        pdb = pdbFile(filename, fmode="w")
        remarks = f"Coarse Grained {molset.name} System"
        molsets = [molset]

        success = pdb.writeOutMols(remarks, box, molsets, lenscale=lscale)

        if success:
            print(f"Successfully wrote coarse-grained structure to: {filename}")
        else:
            print(f"Failed to write PDB file: {filename}")

        pdb.close()

    def write_system_to_gro(
        self, filename: str, molset: MoleculeSet, box: list, lscale=0.1
    ) -> None:
        """
        Write the coarse-grained system to a GRO file.

        Parameters
        ----------
        filename : str
            Path to the output GRO file.
        molset : MoleculeSet
            The coarse-grained molecule set.
        box : list
            Box dimensions of the system.
        lscale : float, optional
            Scaling factor for box dimensions (default is 1.0).
        """
        gro = groFile(filename, fmode="w")
        remarks = f"Coarse Grained {molset.name} System"
        molsets = [molset]

        box_scaled = [float(x) * lscale for x in box]

        success = gro.writeOutMols(remarks, box_scaled, molsets)

        if success:
            print(f"Successfully wrote coarse-grained structure to: {filename}")
        else:
            print(f"Failed to write PDB file: {filename}")

        gro.close()


def process_system(finp: str, fout: str, mapping_file: str) -> MoleculeSet:
    """
    Process a molecular system to generate a coarse-grained structure.

    Parameters
    ----------
    finp : str
        Path to the input structure file (e.g., .gro or .pdb).
    fout : str
        Path to the output coarse-grained file (e.g., .gro or .pdb).
    mapping_file : str
        Path to the JSON mapping file.

    Returns
    -------
    tuple
        A tuple containing the coarse-grained molecule set and box dimensions.
    """
    remarks = []
    molecules = []
    box = []

    # Determine if input and output files are GRO or PDB
    inp_gro = finp[-4:] == ".gro"
    out_gro = fout[-4:] == ".gro"

    # TODO - CHECK LSCALE
    # Read the atomistic configuration
    lscale_out = 1.0

    # TODO get resnames from mapping files

    cg = CoarseGrainer(mapping_file)
    cg_molset = MoleculeSet(0, name="CG_System", type="coarse-grained")
    residues_in_mapping = list(cg.mapper.get_all_residues())
    if inp_gro:
        gro = groFile(finp)
        success = gro.readInMols(
            remarks, molecules, box, resnames=residues_in_mapping, resids=("ALL",)
        )
        if not out_gro:
            lscale_out = 10.0
    else:
        pdb = pdbFile(finp)
        success = pdb.readInMols(
            remarks, molecules, box, resnames=residues_in_mapping, resids=("ALL",)
        )
        if out_gro:
            lscale_out = 0.1

    if not success:
        print("Failed to read input file")
        return None, None

    # Debug: Print the box dimensions
    print(f"Box dimensions from input file: {box}")

    # Ensure the box has three dimensions
    if not box or len(box) < 3:
        print(
            "Warning: No valid box dimensions found in the input file. Using default box dimensions (10.0, 10.0, 10.0)"
        )
        box = [10.0, 10.0, 10.0]  # Default box dimensions

    if box:
        box_vec = Vec3(box[0], box[1], box[2])
        print(f"Read-in Box = {box_vec}")
    else:
        print("No box size found in the input file")
        return None, None

    total_mols = sum(len(molset.items) for molset in molecules)
    processed_mols = 0

    for molset in molecules:
        for molecule in molset.items:
            residue_name = molecule.name
            if cg.mapper.is_valid_residue(residue_name):
                cg_mol = cg.coarse_grain_molecule(molecule, residue_name)
                cg_molset.addItem(cg_mol)
                processed_mols += 1
                print(
                    f"\rProcessing {residue_name} molecules: {processed_mols}/{total_mols}",
                    end="",
                )

    # Write the coarse-grained configuration
    if out_gro:
        for mol in cg_molset:
            mol.moveBy(-Vec3(*box) * 0.5)

        cg.write_system_to_gro(fout, cg_molset, box, lscale=lscale_out)
    else:
        cg.write_system_to_pdb(fout, cg_molset, box, lscale=lscale_out)

    return cg_molset


def convert_martini_mapping(
    map_file_path: str, itp_file_path: str, output_path: str
) -> str:
    """
    Convert Martini mapping files to JSON format and return the path to the JSON file.

    Parameters
    ----------
    map_file_path : str
        Path to the input .map file.
    itp_file_path : str
        Path to the input .itp file.
    output_path : str
        Path where the output JSON file should be saved.

    Returns
    -------
    str
        Path to the generated JSON mapping file.
    """
    converter = MartiniMappingConverter()

    with open(map_file_path, "r") as f:
        converter.parse_map_file(f.read())
# <<<<<<< HEAD
#
#     with open(itp_file_path, 'r') as f:
#         converter.parse_itp_file(f.read())
#         #converter.update_from_itp(f.read())
# =======
    itp_topology = ITPTopology(itp_file_path, "r")
    converter.update_from_itp(itp_topology)
# >>>>>>> cg_update

    output_data = converter.to_json()
    with open(output_path, "w") as f:
        json.dump(output_data, f, indent=2)

    return output_path


def main():
    """
    Main function to handle command-line arguments and execute coarse-graining.
    """
    parser = argparse.ArgumentParser(
        description="Coarse-grain a molecular system using either a JSON mapping file or .map/.itp files."
    )
    parser.add_argument(
        "input_file", help="Path to the input structure file (e.g., .gro or .pdb)"
    )
    parser.add_argument(
        "output_file",
        help="Path to the output coarse-grained file (e.g., .gro or .pdb)",
    )
    parser.add_argument("--json", help="Path to the JSON mapping file")
    parser.add_argument("--map", help="Path to the .map file (requires --itp)")
    parser.add_argument("--itp", help="Path to the .itp file (requires --map)")
    args = parser.parse_args()

    if not args.json and not (args.map and args.itp):
        print(
            "Error: You must provide either a JSON mapping file or both .map and .itp files."
        )
        sys.exit(1)

    if args.json and (args.map or args.itp):
        print("Error: You cannot provide both a JSON mapping file and .map/.itp files.")
        sys.exit(1)

    if args.map and not args.itp:
        print("Error: You must provide both .map and .itp files.")
        sys.exit(1)

    if args.itp and not args.map:
        print("Error: You must provide both .map and .itp files.")
        sys.exit(1)

    # Determine the mapping file to use
    if args.json:
        mapping_file = args.json
    else:
        # Convert .map and .itp files to JSON
        mapping_file = convert_martini_mapping(args.map, args.itp, "cg_mapping.json")
        print(f"Generated JSON mapping file: {mapping_file}")

    # Process the system using the mapping file
    cg_molset = process_system(args.input_file, args.output_file, mapping_file)

    if cg_molset:
        print(f"\nSuccessfully processed {len(cg_molset.items)} molecules")
    else:
        print("\nFailed to process molecules")


if __name__ == "__main__":
    main()
