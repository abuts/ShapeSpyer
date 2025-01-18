"""
.. module:: coarse_grainer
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
#import argparse
import re

from shapes.basics.mendeleyev import Chemistry
from shapes.stage.protovector import Vec3
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.ioports.iogro import groFile
from shapes.ioports.iopdb import pdbFile
from shapes.cgmap.molecule_mapper import MoleculeMapper
from shapes.cgmap.convert_mapping import MartiniMappingConverter
from shapes.ioports.iotop import ITPTopology


class CoarseGrainer(object):
    """
    A class to perform coarse-graining of molecular systems.

    Parameters
    ----------
    fpath_map : str
        Path to either .json or .map file containing AA -> CG bead mapping specs.
    fpath_itp : str
        Optional: Path to .itp file containing bond and angle specs to supplement .map file.
    """

    def __init__(self, fpath_map: str, fpath_itp: str = None ):
        # Determine the mapping file to use
        if len(fpath_map) < 5:
            sys.exit(f"CoarseGrainer:: ERROR: " \
                     f"Too short file name: '{fpath_map}' - FULL STOP!")
        if fpath_map[-4:] == '.map':
            if fpath_itp and isinstance(fpath_itp, str):
                if fpath_itp[-4:] == '.itp':
                    # Convert .map and .itp files to JSON
                    fpath_map = self.cgmap_to_json(fpath_map, fpath_itp)
                    print(f"CoarseGrainer:: Generated JSON mapping file: '{fpath_map}'")
                else:
                    sys.exit(f"CoarseGrainer:: ERROR: " \
                             f"Unsupported .itp file extension: '{fpath_itp}' - FULL STOP!")
            else:
                fpath_map = self.cgmap_to_json(fpath_map)
                # sys.exit(f"CoarseGrainer:: ERROR: " \
                #          f"Name of .itp file is missing (to supplement .map file) - FULL STOP!")
        if fpath_map[-4:] != 'json':
            sys.exit(f"CoarseGrainer:: ERROR: " \
                     f"Unsupported .json file extension: '{fpath_map}' - FULL STOP!")

        self.mapper = MoleculeMapper.from_file(fpath_map)

    def cgmap_to_json(self, map_file_path: str, itp_file_path: str = None) -> str:
        """
        Convert Martini mapping files to JSON format and return the path to the JSON file.

        Parameters
        ----------
        map_file_path : str
            Path to the input .map file.
        itp_file_path : str
            Path to the input .itp file.

        Returns
        -------
        str
            Path to the generated JSON mapping file.
        """
        converter = MartiniMappingConverter()

        with open(map_file_path, "r") as f:
            converter.parse_map_file(f.read())

        if isinstance(itp_file_path, str):
            itp_topology = ITPTopology(itp_file_path, "r")
            converter.update_from_itp(itp_topology)

        output_data = converter.to_json()
        output_path = map_file_path[:-4]+'.json'
        with open(output_path, "w") as f:
            json.dump(output_data, f, indent=2)

        return output_path
    # end of cgmap_to_json()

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
        # set atom masses in molecule to the respective element masses if known
        # if any atom is not recognised as an element, all atom masses are set to unity!
        molecule.setMassElems()
        molecule.getRvecs(isupdate=True)
        print(f"\nCoarse-graining {molecule}\n")

        cg_mol = Molecule(mindx=molecule.indx)
        cg_mol.name = residue_name

        bead_mols = []
        beads = self.mapper.get_beads_for_residue(residue_name)

        for i, bead in enumerate(beads):
            bead_name = bead["name"]
            bead_atoms = bead["atoms"]
            bead_weights = bead["weights"]
            print(f"\nProcessing bead {bead_name} # {i+1} :")
            print("----------------------------------------")
            print(" Atom Index  Name | Type | Elem | Mass | Weight | Position")
            #print("Atom contributions:")
            # print("Atom Name | Weight | Position | Mass | Weighted Position")

            bead_type = bead["type"]
            if len(bead_type) < 1:
                bead_type = "CG_bead"
                is_elem, elem = Chemistry.isElement(bead_name)
                if is_elem:
                    bead_type = elem+'_CG'
            bead_mol = Molecule(i, aname=bead_name, atype=bead_type)
            bead_mols.append(bead_mol)

            ia = 0
            for atom in molecule:
                if atom.name in bead_atoms:
                    ia += 1
                    # need to get a copy of the original atom as we are going to reweigh it!
                    batom = atom.copy()
                    batom.isMassElem = atom.isMassElem
                    belem = "None"
                    is_elem, elem = Chemistry.isElement(batom.name)
                    if is_elem:
                        belem = elem
                    atom_index = bead_atoms.index(atom.name)
                    # atom's weight within the bead according to CG map
                    weight = bead_weights[atom_index]
                    #
                    # need to set atom's mass if it has not been set beforehand (above)
                    # if atom.isMassElem:
                    #     batom.setMass(atom.getMass()*weight)
                    #     # print(f"\nSUCCESS: set element mass for atom '{batom.name}' ...")
                    # else:
                    #     batom.setMassElem()
                    #     batom.setMass(batom.getMass() * weight)
                    #     if not batom.isMassElem:
                    #         print(f"WARNING: failed to set element mass for atom '{batom.name}' ...")
                    #
                    # reweigh bead's atom according to CG mapping
                    # this only works correctly if atoms' masses have been set beforehand (above)
                    batom.setMass(atom.getMass()*weight)
                    # add new reweighed atom to the bead (sub-molecule)
                    bead_mols[-1].addItem(batom)
                    atom_props = '{:>11}{:>6}{:>7}{:>5}{:>10.5}{:>7.3}'.format(ia, \
                                batom.name, batom.type, belem, \
                                atom.mass, weight) + \
                                ''.join('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*atom.getRvec()))
                    print(atom_props)
                    # print(
                    #     f"Added {batom} to CG bead {bead_name} # {i} weighed by {weight} "
                    #     f"(isMassElem = {batom.isMassElem})"
                    # )

            # Molecule.getRvec(isupdate=True) updates Molecule's mass while updating its COM and COG
            bead_rvec = bead_mols[-1].getRvec(isupdate=True)
            bead_mass = bead_mols[-1].getMass()
            # bead_mass has been already set correctly above due to reweighing of the atoms
            # bead_mass = self.calculate_bead_mass(bead_atoms, bead_weights)
            cg_atom = Atom(
                bead_name,
                bead_type, # bead["type"],
                bead_mass,
                bead.get("charge", 0.0),
                i,
                bead_rvec
            )
            cg_mol.addItem(cg_atom)
            print(f"\nAdded CG {cg_atom}")
            #print(f"\nAdded CG {cg_atom} with calculated mass {bead_mass}")

        cg_mol.getRvecs(isupdate=True)
        print(f"\nCreated CG {cg_mol}\n")

        return cg_mol
    # end of coarse_grain_molecule()

    def make_cg_system(self, fpath_inp: str, fpath_out: str) -> MolecularSystem:
        """
        Process a molecular system to generate a coarse-grained structure.

        Parameters
        ----------
        fpath_inp : str
            Path to the input structure file (e.g., .gro or .pdb).
        fpath_out : str
            Path to the output coarse-grained file (e.g., .gro or .pdb).

        Returns
        -------
        tuple
            A tuple containing the coarse-grained molecule set and box dimensions.
        """
        remarks = []
        molsets = []
        box = []

        # Determine if input and output files are GRO or PDB
        inp_gro = fpath_inp[-4:] == ".gro"
        out_gro = fpath_out[-4:] == ".gro"

        # get resnames from the CG mapping file
        residues_in_mapping = list(self.mapper.get_all_residues())

        # Read the atomistic configuration without scaling coordinates
        lscale_out = 1.0
        if inp_gro:
            gro = groFile(fpath_inp)
            success = gro.readInMols(
                remarks, molsets, box, resnames=residues_in_mapping, resids=("ALL",)
            )
            # recenter the system at the origin
            # need to do this here not to affect pdb output
            for molset in molsets:
                for mol in molset:
                    mol.moveBy(-Vec3(*box) * 0.5)
            if not out_gro:
                lscale_out = 10.0
        else:
            pdb = pdbFile(fpath_inp)
            success = pdb.readInMols(
                remarks, molsets, box, resnames=residues_in_mapping, resids=("ALL",)
            )
            if out_gro:
                lscale_out = 0.1

        if not success:
            print("Failed to read input file")
            return None, None

        # Ensure the box is valid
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

        n_sets = sum(len(molset.items) for molset in molsets)
        n_done = 0

        cg_names = "CG_"
        cg_molsets = []
        for molset in molsets:
            cg_names += molset.name + '_'
            cg_molset = MoleculeSet(n_done, name="CG_"+molset.name, type="output")
            cg_molsets.append(cg_molset)
            for molecule in molset.items:
                residue_name = molecule.name
                if self.mapper.is_valid_residue(residue_name):
                    cg_mol = self.coarse_grain_molecule(molecule, residue_name)
                    cg_molset.addItem(cg_mol)
                    n_done += 1
                    print(f"\rProcessed {residue_name} molecules: {n_done}/{n_sets}\n") #, end="")

        cg_molsys = MolecularSystem(sname=cg_names[3:-1], stype='output', molsets=cg_molsets, vbox=box)

        # Write the coarse-grained configuration
        fout = None
        if out_gro:
            fout = groFile(fpath_out, fmode="w")
        else:
            fout = pdbFile(fpath_out, fmode="w")

        remarks = f"Coarse Grained {cg_molsys.name} System"
        success = fout.writeOutMols(remarks, box, cg_molsys.items, lenscale=lscale_out)

        if success:
            print(f"Successfully wrote CG configuration to file: {fpath_out}")
        else:
            print(f"Failed to write CG configuration to file: {fpath_out}")

        fout.close()

        return cg_molsys
    # end of make_cg_system()
