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
from shapes.ioports.iotraj import DCDTrajectory, Trajectory
import numpy as np
from shapes.ioports.ioframe import DCDFrame, Frame, CellParameters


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

        if fpath_map.endswith(".map"):
            if not fpath_itp:
                sys.exit(
                    f"CoarseGrainer:: ERROR: "
                    f"ITP file required when using MAP file - FULL STOP!"
                )
            if not fpath_itp.endswith(".itp"):
                sys.exit(
                    f"CoarseGrainer:: ERROR: "
                    f"Unsupported ITP file extension: '{fpath_itp}' - FULL STOP!"
                )

            # Read and parse .map file content
            with open(fpath_map, "r") as f:
                map_content = f.read()

            converter = MartiniMappingConverter()
            converter.parse_map_file(map_content)

            itp_topology = ITPTopology.from_file(fpath_itp)
            converter.update_from_itp(itp_topology)

            json_data = converter.to_json()
            self.mapper = MoleculeMapper(json_data)

        elif (
            fpath_map.endswith(".json")
            or fpath_map.endswith(".yaml")
            or fpath_map.endswith(".yml")
        ):
            self.mapper = MoleculeMapper.from_file(fpath_map)

        else:
            sys.exit(
                f"CoarseGrainer:: ERROR: "
                f"Unsupported mapping file format: '{fpath_map}' - FULL STOP!"
            )

    def coarse_grain_trajectory(
        self, topology_file: str, trajectory_file: str, output_file: str
    ) -> None:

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

        if not success:
            raise RuntimeError(f"Error, failed to read {topology_file}")

        if trajectory_file.endswith(".dcd"):
            reader = DCDTrajectory.from_file(trajectory_file)
            dcd_in = DCDTrajectory(trajectory_file, "r")
            frames: List[Frame] = []
            for frame_num, (cell_params, coordinates) in enumerate(dcd_in):
                print(f"Processing frame {frame_num}")
                self._update_coordinates(molsets, coordinates)

                box = Vec3(cell_params.a, cell_params.b, cell_params.c)

                cg_molsys = self._create_cg_system(molsets, box)
                frames.append(self._create_frame(cg_molsys, cell_params))

        return output_file

    # end of cgmap_to_json()

    def coarse_grain_structure(self, structure_file: str, output_file: str) -> None:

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
        # Recenter the system if input is .gro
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

    def _create_cg_system(
        self, molsets: List[MoleculeSet], box: Vec3
    ) -> MolecularSystem:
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
        """Update the coordinates of molecules in the molecule sets."""
        atom_idx = 0
        for molset in molsets:
            for mol in molset:
                for atom in mol:
                    atom.setRvec(Vec3(*coordinates[atom_idx]))
                    atom_idx += 1
                mol.getRvecs(isupdate=True)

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

    def _coarse_grain_molecule(self, molecule: Molecule, residue_name: str) -> Molecule:
        molecule.setMassElems()
        molecule.getRvecs(isupdate=True)
        cg_mol = Molecule(mindx=molecule.indx)
        beads = self.mapper.get_beads_for_residue(residue_name)

        for i, bead in enumerate(beads):
            bead_name = bead["name"]
            bead_atoms = bead["atoms"]
            bead_weights = bead["weights"]
            bead_type = bead.get("type", "CG_bead")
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
            cg_atom = Atom(
                bead_name, bead_type, bead_mass, bead.get("charge", 0.0), i, bead_rvec
            )
            cg_mol.addItem(cg_atom)

        cg_mol.getRvecs(isupdate=True)
        return cg_mol
