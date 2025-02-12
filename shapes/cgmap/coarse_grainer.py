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

import sys
import json
from typing import List, Optional, Dict, Any, Tuple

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
from shapes.ioports.iotraj import DCDTrajectory
import numpy as np
from shapes.ioports.ioframe import Frame, CellParameters
import os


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

    def __init__(self, fpath_map: str, fpath_itp: Optional[str] = None) -> None:
        if len(fpath_map) < 5:
            sys.exit(
                f"CoarseGrainer:: ERROR: "
                f"Too short file name: '{fpath_map}' - FULL STOP!"
            )

        if fpath_map.endswith(".map") and not fpath_itp:
            with open(fpath_map, "r") as f:
                map_content = f.read()
            converter = MartiniMappingConverter()
            converter.parse_map_file(map_content)
            json_data = converter.to_json()
            self.mapper = MoleculeMapper(json_data)
            self.mapper.save_to_file(str(fpath_map) + "_cg_mapping.json")

        elif fpath_map.endswith(".map") and fpath_itp:
            if not fpath_itp.endswith(".itp"):
                sys.exit(
                    f"CoarseGrainer:: ERROR: Unsupported ITP file extension: '{fpath_itp}' - FULL STOP!"
                )

            with open(fpath_map, "r") as f:
                map_content = f.read()
            converter = MartiniMappingConverter()
            converter.parse_map_file(map_content)
            itp_topology = ITPTopology.from_file(fpath_itp)
            converter.update_from_itp(itp_topology)
            json_data = converter.to_json()
            self.mapper = MoleculeMapper(json_data)
            self.mapper.save_to_file(str(fpath_map) + "_cg_mapping.json")

        elif fpath_map.endswith(".json"):
            self.mapper = MoleculeMapper.from_file(fpath_map)

        else:
            sys.exit(
                f"CoarseGrainer:: ERROR: Unsupported mapping file format: '{fpath_map}' - FULL STOP!"
            )
    # end of CoarseGrainer.__init__()

    def coarse_grain_trajectory(self, reference_file: str,
                                      trajectory_file: str,
                                      output_file: str) -> None:
        """
        Coarse grain a trajectory file.

        Parameters
        ----------
        reference_file : str
            Path to the reference file (.gro or .pdb format)
        trajectory_file : str
            Path to the trajectory file (.dcd format)
        output_file : str
            Path where the coarse-grained trajectory will be saved

        Notes
        -----
        Processes each frame in the trajectory:
        - Reads the coordinates
        - Maps atoms to coarse-grained beads based the mapping file
        - Writes coarse-grained structure and trajectory files
        - Input reference can be .gro or .pdb format (for first frame)
        - Only .dcd trajectory format is currently supported
        - Accounts for scaleing
        """

        input_is_gro = reference_file.lower().endswith(".gro")
        struct_ext = ".gro" if input_is_gro else ".pdb"
        struct_output = os.path.splitext(output_file)[0] + struct_ext

        if reference_file.endswith(".gro"):
            reader = groFile(reference_file)
        elif reference_file.endswith(".pdb"):
            reader = pdbFile(reference_file)
        else:
            raise ValueError(f"Unsupported file {reference_file}")

        remarks: List[str] = []
        molsets: List[MoleculeSet] = []
        box = []
        success = reader.readInMols(
            remarks,
            molsets,
            box,
            resnames=list(self.mapper.get_all_residues()),
            resids=("ALL",),
        )

        if not success:
            raise RuntimeError(f"Failed to read reference file: {reference_file}")

        molsys = MolecularSystem(molsets=molsets)

        if input_is_gro:
            box_half = Vec3(*box) * 0.5
            for molset in molsets:
                for mol in molset:
                    mol.moveBy(-box_half)

            molsys.getRvecsScaled(10.0)

        frames: List[Frame] = []

        if trajectory_file.endswith(".dcd"):
            dcd_in = DCDTrajectory(trajectory_file, "r")

            for frame_num, (cell_params, coordinates) in enumerate(dcd_in):
                print(f"Processing frame {frame_num}")
                self._update_coordinates(molsets, coordinates)

                current_box = Vec3(cell_params.a, cell_params.b, cell_params.c)
                cg_molsys = self.create_cg_system(molsets, current_box)

                if frame_num == 0:
                    output_is_gro = struct_output.endswith(".gro")
                    if output_is_gro:
                        self._write_output(cg_molsys, current_box, struct_output, 0.1)
                    else:
                        self._write_output(cg_molsys, current_box, struct_output, 1.0)
                frame = self._create_frame(cg_molsys, cell_params)
                frames.append(frame)

            dcd_in.close()

            if not frames:
                raise RuntimeError("No frames processed - check input trajectory file")

            dcd_out = DCDTrajectory(output_file, "w")
            print(len(frames))
            dcd_out.write(frames)
            dcd_out.close()

        else:
            raise ValueError("Unsupported trajectory format. Use .dcd files.")
    # end of CoarseGrainer.coarse_grain_trajectory()

    def coarse_grain_structure(self, structure_file: str,
                                     output_file: str) -> None:
        """
        Coarse grain a single structure file.

        Parameters
        ----------
        structure_file : str
            Path to input structure (.gro or .pdb format)
        output_file : str
            Path where coarse-grained structure will be saved

        Notes
        -----
        - Reads atomic structure
        - Maps atoms to coarse-grained beads based on mapping rules
        - Writes coarse-grained structure file
        - Supports .gro and .pdb formats for both input and output
        - Accounts for scaleing
        """

        input_is_gro = structure_file.lower().endswith(".gro")
        output_is_gro = output_file.lower().endswith(".gro")
        if structure_file.endswith(".gro"):
            reader = groFile(structure_file)
        elif structure_file.endswith(".pdb"):
            reader = pdbFile(structure_file)
        else:
            raise ValueError(
                "Unsupported structure file format. Use .gro or .pdb files."
            )

        remarks: List[str] = []
        molsets: List[MoleculeSet] = []
        box = []
        success = reader.readInMols(
            remarks,
            molsets,
            box,
            resnames=list(self.mapper.get_all_residues()),
            resids=("ALL",),
        )
        if not success:
            raise RuntimeError(f"Failed to read structure file: {structure_file}")
        if input_is_gro:
            box_half =  Vec3(*box[:3]) * 0.5
            for molset in molsets:
                for mol in molset:
                    mol.moveBy(-box_half)

        if input_is_gro:
            lscale_out = 10.0 if not output_is_gro else 1.0
        else:
            lscale_out = 0.1 if output_is_gro else 1.0

        cg_molsys = self.create_cg_system(molsets, Vec3(*box[:3]))
        self._write_output(cg_molsys, box, output_file, lscale_out)
    # end of CoarseGrainer.coarse_grain_structure()

    def create_cg_system(self, molsets: List[MoleculeSet],
                         box: Vec3) -> MolecularSystem:
        """
        Create a CG molecular system from AA molecule sets.

        Parameters
        ----------
        molsets : List[MoleculeSet]
            List of AA molecule sets to be coarse-grained
        box : Vec3
            The box

        Returns
        -------
        MolecularSystem
            The CG MolecularSystem

        Notes
        -----
        Internal function that:
        - Creates new coarse-grained molecule sets
        - Maps each molecule to its CG representation
        """
        cg_molsets: List[MoleculeSet] = []
        for molset in molsets:
            cg_molset = MoleculeSet(0, name=f"CG_{molset.name}", type="output")
            for molecule in molset:
                if self.mapper.is_valid_residue(molecule.name):
                    cg_mol = self._coarse_grain_molecule(molecule, molecule.name)
                    cg_molset.addItem(cg_mol)
            cg_molsets.append(cg_molset)
        return MolecularSystem(
            sname="CG_System", stype="output", molsets=cg_molsets, vbox=box
        )
    # end of CoarseGrainer.create_cg_system(

    def _update_coordinates(self, molsets: List[MoleculeSet],
                            coordinates: np.ndarray) -> None:
        atom_idx = 0
        for molset in molsets:
            for mol in molset:
                for atom in mol:
                    atom.setRvec(Vec3(*coordinates[atom_idx]))
                    atom_idx += 1
                mol.getRvecs(isupdate=True)
    # end of CoarseGrainer._update_coordinates()

    def _create_frame(self, cg_molsys: MolecularSystem,
                      cell_params: CellParameters) -> Frame:
        cg_coords: List[List[float]] = []
        for molset in cg_molsys.items:
            for mol in molset:
                mol.getRvecs(isupdate=True)
                for atom in mol:
                    coords = atom.getRvec().arr3()
                    cg_coords.append(coords)

        cg_coords_array = np.array(cg_coords)
        if cg_coords_array.shape[1] != 3:
            raise ValueError(
                f"Expected Nx3 array, but got shape {cg_coords_array.shape}"
            )

        return Frame.from_coordinates(cell_params, cg_coords_array, frame_type=".dcd")
    # end of CoarseGrainer._create_frame()

    def _write_output(self, cg_molsys: MolecularSystem,
                      box: List, output_file: str, lscale_out: float) -> None:
        if output_file.endswith(".gro"):
            writer = groFile(output_file, fmode="w")
        elif output_file.endswith(".pdb"):
            writer = pdbFile(output_file, fmode="w")
        else:
            raise ValueError("Unsupported output file format. Use .gro or .pdb files.")

        remarks = f"Coarse Grained {cg_molsys.name} System"
        success = writer.writeOutMols(
            remarks, box, cg_molsys.items, lenscale=lscale_out
        )
        if not success:
            raise RuntimeError(f"Failed to write output file: {output_file}")
        writer.close()
    # end of _write_output()

    def _coarse_grain_molecule(self, molecule: Molecule,
                               residue_name: str) -> Molecule:
        molecule.setMassElems()
        molecule.getRvecs(isupdate=True)
        # print(f"\nCoarse-graining {molecule}\n")

        cg_mol = Molecule(mindx=molecule.indx)
        cg_mol.name = residue_name

        beads = self.mapper.get_beads_for_residue(residue_name)

        for i, bead in enumerate(beads):
            bead_name = bead["name"]
            bead_atoms = bead["atoms"]
            bead_weights = bead["weights"]
            bead_charge = bead["charge"]

            # AB: what if the calculated bead mass differs from the one set here?
            bead_mass = bead["mass"]

            # print(f"\nProcessing bead {bead_name} # {i+1} :")
            # print("----------------------------------------")
            # print(" Atom Index  Name | Type | Elem | Mass | Weight | Position")
            #print("Atom contributions:")
            # print("Atom Name | Weight | Position | Mass | Weighted Position")

            bead_type = bead["type"]
            if len(bead_type) < 1:
                bead_type = "CG_bead"
                is_elem, elem = Chemistry.isElement(bead_name)
                if is_elem:
                    bead_type = elem+'_CG'

            bead_mol = Molecule(i, aname=bead_name, atype=bead_type)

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
                    batom.setMass(atom.getMass() * weight)
                    bead_mol.addItem(batom)
                    # add new reweighed atom to the bead (sub-molecule)
                    # atom_props = '{:>11}{:>6}{:>7}{:>5}{:>10.5}{:>7.3}'.format(ia, \
                    #             batom.name, batom.type, belem, \
                    #             atom.mass, weight) + \
                    #             ''.join('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*atom.getRvec()))
                    # print(atom_props)
                    #print(
                    #    f"Added {batom} to CG bead {bead_name} # {i} weighed by {weight} "
                    #    f"(isMassElem = {batom.isMassElem})"
                    #)

            # Molecule.getRvec(isupdate=True) updates Molecule's mass while updating its COM and COG
            bead_rvec = bead_mol.getRvec(isupdate=True)
            bead_mass = bead_mol.getMass()
            # bead_mass has been already set correctly above due to reweighing of the atoms
            # bead_mass = self.calculate_bead_mass(bead_atoms, bead_weights)
            cg_atom = Atom(bead_name, bead_type, bead_mass, bead_charge, i, bead_rvec)
            # cg_atom = Atom(
            #     bead_name,
            #     bead_type, # bead["type"],
            #     bead_mass,
            #     bead.get("charge", 0.0),
            #     i,
            #     bead_rvec
            # )
            cg_mol.addItem(cg_atom)
            # print(f"\nAdded CG {cg_atom}")
            #print(f"\nAdded CG {cg_atom} with calculated mass {bead_mass}")

        cg_mol.getRvecs(isupdate=True)
        # print(f"\nCreated CG {cg_mol}\n")
        return cg_mol
    # end of coarse_grain_molecule()

    # def make_cg_system(self, fpath_inp: str, fpath_out: str) -> MolecularSystem:
    #     """
    #     Process a molecular system to generate a coarse-grained structure.
    #
    #     Parameters
    #     ----------
    #     fpath_inp : str
    #         Path to the input structure file (e.g., .gro or .pdb).
    #     fpath_out : str
    #         Path to the output coarse-grained file (e.g., .gro or .pdb).
    #
    #     Returns
    #     -------
    #     tuple
    #         A tuple containing the coarse-grained molecule set and box dimensions.
    #     """
    #     remarks = []
    #     molsets = []
    #     box = []
    #
    #     # Determine if input and output files are GRO or PDB
    #     inp_gro = fpath_inp[-4:] == ".gro"
    #     out_gro = fpath_out[-4:] == ".gro"
    #
    #     # get resnames from the CG mapping file
    #     residues_in_mapping = list(self.mapper.get_all_residues())
    #
    #     # Read the atomistic configuration without scaling coordinates
    #     lscale_out = 1.0
    #     if inp_gro:
    #         gro = groFile(fpath_inp)
    #         success = gro.readInMols(
    #             remarks, molsets, box, resnames=residues_in_mapping, resids=("ALL",)
    #         )
    #         # recenter the system at the origin
    #         # need to do this here not to affect pdb output
    #         for molset in molsets:
    #             for mol in molset:
    #                 mol.moveBy(-Vec3(*box) * 0.5)
    #         if not out_gro:
    #             lscale_out = 10.0
    #     else:
    #         pdb = pdbFile(fpath_inp)
    #         success = pdb.readInMols(
    #             remarks, molsets, box, resnames=residues_in_mapping, resids=("ALL",)
    #         )
    #         if out_gro:
    #             lscale_out = 0.1
    #
    #     if not success:
    #         print("Failed to read input file")
    #         return None, None
    #
    #     # Ensure the box is valid
    #     if not box or len(box) < 3:
    #         print(
    #             "Warning: No valid box dimensions found in the input file. Using default box dimensions (10.0, 10.0, 10.0)"
    #         )
    #         box = [10.0, 10.0, 10.0]  # Default box dimensions
    #
    #     if box:
    #         box_vec = Vec3(box[0], box[1], box[2])
    #         print(f"Read-in Box = {box_vec}")
    #     else:
    #         print("No box size found in the input file")
    #         return None, None
    #
    #     n_sets = sum(len(molset.items) for molset in molsets)
    #     n_done = 0
    #
    #     cg_names = "CG_"
    #     cg_molsets = []
    #     for molset in molsets:
    #         cg_names += molset.name + '_'
    #         cg_molset = MoleculeSet(n_done, name="CG_"+molset.name, type="output")
    #         cg_molsets.append(cg_molset)
    #         for molecule in molset.items:
    #             residue_name = molecule.name
    #             if self.mapper.is_valid_residue(residue_name):
    #                 cg_mol = self.coarse_grain_molecule(molecule, residue_name)
    #                 cg_molset.addItem(cg_mol)
    #                 n_done += 1
    #                 print(f"\rProcessed {residue_name} molecules: {n_done}/{n_sets}\n") #, end="")
    #
    #     cg_molsys = MolecularSystem(sname=cg_names[3:-1], stype='output', molsets=cg_molsets, vbox=box)
    #
    #     # Write the coarse-grained configuration
    #     fout = None
    #     if out_gro:
    #         fout = groFile(fpath_out, fmode="w")
    #     else:
    #         fout = pdbFile(fpath_out, fmode="w")
    #
    #     remarks = f"Coarse Grained {cg_molsys.name} System"
    #     success = fout.writeOutMols(remarks, box, cg_molsys.items, lenscale=lscale_out)
    #
    #     if success:
    #         print(f"Successfully wrote CG configuration to file: {fpath_out}")
    #     else:
    #         print(f"Failed to write CG configuration to file: {fpath_out}")
    #
    #     fout.close()
    #
    #     return cg_molsys
    # # end of make_cg_system()

# end of class CoarseGrainer