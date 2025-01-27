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


class CoarseGrainer:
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

    def coarse_grain_trajectory(
        self, topology_file: str, trajectory_file: str, output_file: str
    ) -> None:
        """
        Coarse grain a trajectory file.

        Parameters
        ----------
        topology_file : str
            Path to the topology file (.gro or .pdb format)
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
        - Input topology can be .gro or .pdb format (for first frame)
        - Only .dcd trajectory format is currently supported
        - Accounts for scaleing
        """

        input_is_gro = topology_file.lower().endswith(".gro")
        struct_ext = ".gro" if input_is_gro else ".pdb"
        struct_output = os.path.splitext(output_file)[0] + struct_ext

        if topology_file.endswith(".gro"):
            reader = groFile(topology_file)
        elif topology_file.endswith(".pdb"):
            reader = pdbFile(topology_file)
        else:
            raise ValueError(f"Unsupported file {topology_file}")

        remarks: List[str] = []
        molsets: List[MoleculeSet] = []
        box: Vec3 = Vec3(0, 0, 0)
        success = reader.readInMols(
            remarks,
            molsets,
            box,
            resnames=list(self.mapper.get_all_residues()),
            resids=("ALL",),
        )

        molsys = MolecularSystem(molsets=molsets)

        if input_is_gro:
            box_half = box * 0.5
            for molset in molsets:
                for mol in molset:
                    mol.moveBy(-box_half)

            molsys.getRvecsScaled(10.0)

        if not success:
            raise RuntimeError(f"Failed to read topology file: {topology_file}")

        frames: List[Frame] = []

        if trajectory_file.endswith(".dcd"):
            dcd_in = DCDTrajectory(trajectory_file, "r")

            for frame_num, (cell_params, coordinates) in enumerate(dcd_in):
                print(f"Processing frame {frame_num}")
                self._update_coordinates(molsets, coordinates)

                current_box = Vec3(cell_params.a, cell_params.b, cell_params.c)
                cg_molsys = self._create_cg_system(molsets, current_box)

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
    
    # end of coarse_grain_trajectory()
    def coarse_grain_structure(self, structure_file: str, output_file: str) -> None:
        """
        Coarse grain a a single structure file.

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
        box: Vec3 = Vec3(0, 0, 0)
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
            box_half = box * 0.5
            for molset in molsets:
                for mol in molset:
                    mol.moveBy(-box_half)

        if input_is_gro:
            lscale_out = 10.0 if not output_is_gro else 1.0
        else:
            lscale_out = 0.1 if output_is_gro else 1.0

        cg_molsys = self._create_cg_system(molsets, box)
        self._write_output(cg_molsys, box, output_file, lscale_out)
    # end of coarse_grain_structure()
    def _create_cg_system(
        self, molsets: List[MoleculeSet], box: Vec3
    ) -> MolecularSystem:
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

    def _update_coordinates(
        self, molsets: List[MoleculeSet], coordinates: np.ndarray
    ) -> None:
        atom_idx = 0
        for molset in molsets:
            for mol in molset:
                for atom in mol:
                    atom.setRvec(Vec3(*coordinates[atom_idx]))
                    atom_idx += 1
                mol.getRvecs(isupdate=True)

    # end of _update_coordinates()

    def _create_frame(
        self, cg_molsys: MolecularSystem, cell_params: CellParameters
    ) -> Frame:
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

    # end of _create_frame()

    def _write_output(
        self, cg_molsys: MolecularSystem, box: Vec3, output_file: str, lscale_out: float
    ) -> None:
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

    def _coarse_grain_molecule(self, molecule: Molecule, residue_name: str) -> Molecule:
        molecule.setMassElems()
        molecule.getRvecs(isupdate=True)
        cg_mol = Molecule(mindx=molecule.indx)
        cg_mol.name = residue_name

        beads = self.mapper.get_beads_for_residue(residue_name)

        for i, bead in enumerate(beads):
            bead_name = bead["name"]
            bead_atoms = bead["atoms"]
            bead_weights = bead["weights"]
            bead_type = bead["type"]
            bead_charge = bead["charge"]
            bead_mass = bead["mass"]

            bead_mol = Molecule(i, aname=bead_name, atype=bead_type)

            for atom in molecule:
                if atom.name in bead_atoms:
                    atom_index = bead_atoms.index(atom.name)
                    weight = bead_weights[atom_index]
                    batom = atom.copy()
                    batom.setMass(atom.getMass() * weight)
                    bead_mol.addItem(batom)

            bead_rvec = bead_mol.getRvec(isupdate=True)
            bead_mass = bead_mol.getMass()
            cg_atom = Atom(bead_name, bead_type, bead_mass, bead_charge, i, bead_rvec)
            cg_mol.addItem(cg_atom)

        cg_mol.getRvecs(isupdate=True)
        return cg_mol

    # end of _coarse_grain_molecule()


# end of CoarseGrainer
