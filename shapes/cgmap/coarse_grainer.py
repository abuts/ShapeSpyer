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
#  Author: Dr Andrey Brukhno (c) 2020 - 2025     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
#  Contrib: MSci Saul Beck (c) 2024              #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.2.0 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:

import sys, os
#import json
from pathlib import Path
import numpy as np
from typing import List, Optional, Dict, Any, Tuple

from shapes.basics.globals import TINY
from shapes.basics.functions import timing #, pbc, pbc_rect, pbc_cube
from shapes.basics.mendeleyev import Chemistry
from shapes.stage.protovector import Vec3
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.ioports.iogro import groFile
from shapes.ioports.iopdb import pdbFile
from shapes.cgmap.molecule_mapper import MoleculeMapper
from shapes.cgmap.martini_converter import MartiniMapConverter
from shapes.ioports.iotop import ITPTopology
from shapes.ioports.iotraj import DCDTrajectory
from shapes.ioports.ioframe import Frame, CellParameters
from shapes.cgmap.watercg import cluster_molset #, get_water_atom_indices_global,

class CoarseGrainer(object):
    """
    A class to perform coarse-graining of molecular (sub-) systems.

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

        fpdir = os.path.dirname(fpath_map)
        fname, fext = os.path.splitext(os.path.basename(fpath_map))
        #fcgmap = os.path.join(fpdir, fname + ".json")
        fcgmap = os.path.join(fpdir, fname + "_cgmap.json")
        #print(f"New cgmap name: {fcgmap}")

        if fpath_map.endswith(".map") and not fpath_itp:
            with open(fpath_map, "r") as f:
                map_content = f.read()
            converter = MartiniMapConverter()
            converter.parse_map_str(map_content)
            cgmap_dict = converter.to_dict()
            self.mapper = MoleculeMapper(cgmap_dict)
            self.mapper.save_to_file(fcgmap)

        elif fpath_map.endswith(".map") and fpath_itp:
            if not fpath_itp.endswith(".itp"):
                sys.exit(
                    f"CoarseGrainer:: ERROR: Unsupported ITP file extension: '{fpath_itp}' - FULL STOP!"
                )

            with open(fpath_map, "r") as f:
                map_content = f.read()
            converter = MartiniMapConverter()
            converter.parse_map_str(map_content)
            itp_topology = ITPTopology.from_file(fpath_itp)
            converter.update_from_itp(itp_topology)
            cgmap_dict = converter.to_dict()
            self.mapper = MoleculeMapper(cgmap_dict)
            self.mapper.save_to_file(fcgmap)

        elif fpath_map.endswith(".json"):
            self.mapper = MoleculeMapper.from_file(fpath_map)

        else:
            sys.exit(
                f"CoarseGrainer:: ERROR: Unsupported mapping file format: '{fpath_map}' - FULL STOP!"
            )
    # end of CoarseGrainer.__init__()


    def coarse_grain_trajectory(
            self,
            fpath_ref: str,
            fpath_trj: str,
            fpath_out: str,
            water_pars: dict = None,
    ) -> None:

        """
        Coarse grain atomistic trajectory.

        Parameters
        ----------
        fpath_ref : str
            File path to the reference file (only .gro or .pdb formats)
        fpath_trj : str
            File path to the trajectory file (only .dcd format supported)
        fpath_out : str
            File path where the coarse-grained trajectory will be saved

        Notes
        -----
        Processes each frame in the trajectory:
        - Reads in the reference configuration (fpath_ref) and frames from the trajectory (fpath_trj)
        - Maps atoms onto coarse-grained beads based the AA-CG map file (read in beforehand)
        - Writes coarse-grained configuration and frames to trajectory file (fpath_out)
        - Accounts for re-scaling: nm <-> Angstrom (.gro <-> .pdb)
        """
        # ref_is_pdb = fpath_ref.lower().endswith(".pdb")
        ref_is_gro = fpath_ref.lower().endswith(".gro")
        ref_cg_ext = ".gro" if ref_is_gro else ".pdb"
        ref_cg_out = os.path.splitext(fpath_out)[0] + ref_cg_ext
        res_names = list(self.mapper.get_all_residues())

        wname = ""
        if water_pars:
            wname = water_pars["name"]  # .get('name', 'TIP3')
            if wname:
                res_names.append(wname)
        print(f"Reading residues {res_names} from file {fpath_ref}...")

        frames: List[Frame] = []

        if fpath_trj.endswith(".dcd"):

            # ref_out = os.path.splitext(fpath_out)[0] + '_ref' + ref_cg_ext
            # self.coarse_grain_structure(fpath_ref, ref_out)

            dcd_inp = DCDTrajectory(fpath=fpath_trj, fpath_ref=fpath_ref, mode="r")

            for iframe, (cell_params, coordinates) in enumerate(dcd_inp):
                # print(f"Processing frame {iframe} with {len(molsets)} molsets...")
                print(f"\nProcessing frame {iframe} for {len(res_names)} "
                      f"residues {res_names} ...\n")

                # AB: is_MolPBC=True puts whole molecules back into the primary cell
                molsys = dcd_inp.update_molsys(dcd_inp.frames[iframe], is_MolPBC=True)

                box_out = [cell_params.a, cell_params.b, cell_params.c]
                cg_molsys = self.create_cg_system(
                    molsets=molsys.items,
                    box=Vec3(*box_out[:3]),
                    wpars=water_pars,
                )

                if iframe == 0:
                    # Write initial structure
                    out_is_gro = ref_cg_out.endswith(".gro")
                    if out_is_gro:
                        self._write_output(cg_molsys, box_out, ref_cg_out, 0.1)
                    else:
                        self._write_output(cg_molsys, box_out, ref_cg_out, 1.0)

                frame = self._create_frame(cg_molsys, cell_params)
                frames.append(frame)

            dcd_inp.close()

            if not frames:
                raise RuntimeError("No frames processed - check input trajectory file")

            dcd_out = DCDTrajectory(fpath=fpath_out, mode="w")
            dcd_out.write(frames)
            dcd_out.close()

        else:
            raise ValueError("Unsupported trajectory format. Use .dcd files.")
    # end of CoarseGrainer.coarse_grain_trajectory()

    def coarse_grain_structure(
            self,
            fpath_inp: str = '',
            fpath_out: str = '',
            water_pars: dict = None,
    ):
        """
        Coarse grain a single structure file.

        Parameters
        ----------
        fpath_inp : str
            Path to input structure (.gro or .pdb format)
        fpath_out : str
            Path where coarse-grained structure will be saved

        Notes
        -----
        - Reads atomic structure
        - Maps atoms to coarse-grained beads based on mapping rules
        - Writes coarse-grained structure file
        - Supports .gro and .pdb formats for both input and output
        - Accounts for scaleing
        """

        ref_is_gro = False
        if fpath_inp:
            ref_is_gro = fpath_inp.lower().endswith(".gro")
            if fpath_inp.endswith(".gro"):
                reader = groFile(fpath_inp)
            elif fpath_inp.endswith(".pdb"):
                reader = pdbFile(fpath_inp)
            else:
                raise ValueError(
                    f"Unsupported structure file: {fpath_inp} - use either .gro or .pdb file!"
                )
        else:
            raise ValueError(
                f"Empty name of structure file - use either .gro or .pdb file!"
            )

        remarks: List[str] = []
        molsets: List[MoleculeSet] = []
        box = []
        res_names: List[str] = list(self.mapper.get_all_residues())

        wname = ""
        if water_pars:
            wname = water_pars["name"]  # .get('name', 'TIP3')
            if wname:
                res_names.append(wname)
        print(f"Reading residues {res_names} from file {fpath_inp}...")

        success = reader.readInMols(
            remarks, molsets, box,
            resnames=res_names, # list(self.mapper.get_all_residues()),
            resids=(0,),
        ) if reader else False

        if not success:
            raise RuntimeError(f"Failed to read structure file: {fpath_inp}")

        # get index of water species if it is present in molsets
        # it seems not being needed here, so commended out
        # windx = -1
        # if wname:
        #     mol_names = [mols[0].name for mols in molsets]
        #     if wname in mol_names:
        #         windx = mol_names.index(wname)
        #     else:
        #         raise ValueError(f"Input resname for water '{wname}' "
        #                          f"not found in the input file '{fpath_inp}'!")

        molsys = MolecularSystem(molsets=molsets)
        molsys.refresh(box=Vec3(*box[:3]), isMolPBC=True)
        if ref_is_gro:
            # AB: here 'box' only contains 3 items (cell dimensions)
            box_half = Vec3(*box[:3]) * 0.5
            molsys.moveBy(-box_half)
            molsys.getRvecsScaled(10.0)
            # box = Vec3(*box[:3])*10.0
        #     molsys.refresh(box=box, isMolPBC=True)
        # else:
        #     # AB: here 'box' can contain more than 3 items (cell dimensions)
        #     # AB: e.g. 'CRYST' record in PDB file also contains 3 angles
        #     # AB: but it does not matter for the next call (at least for now)
        #     molsys.refresh(box=Vec3(*box[:3]), isMolPBC=True)

        cg_molsys = self.create_cg_system(
            # molsets=molsets,
            molsets=molsys.items,
            box=Vec3(*box[:3]),
            wpars=water_pars,
        )

        if fpath_out:
            out_is_gro = fpath_out.lower().endswith(".gro")
            if ref_is_gro:
                lscale_out = 10.0 if not out_is_gro else 1.0
            else:
                lscale_out = 0.1 if out_is_gro else 1.0
            self._write_output(cg_molsys, box, fpath_out, lscale_out)

        return cg_molsys
    # end of CoarseGrainer.coarse_grain_structure()

    @timing
    def create_cg_system(self,
                         molsets: List[MoleculeSet],
                         box: Vec3,
                         wpars: dict = None,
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

        # get index of water species if it is present in molsets
        # it is used below
        windx = -1
        wname = ""
        if wpars:
            wname = wpars["name"]
            if wname:
                mol_names = [mols[0].name for mols in molsets]
                if wname in mol_names:
                    windx = mol_names.index(wname)
                else:
                    raise ValueError(f"Resname for water '{wname}' "
                                     f"not found amongst input names!")

        cg_molsets: List[MoleculeSet] = []
        for molset in molsets:
            if molset[0].name == wname:
                continue
            mcount = 0
            ncount = 0
            cg_molset = MoleculeSet(0, name=f"CG_{molset.name}", type="output")
            for molecule in molset:
                if self.mapper.is_valid_residue(molecule.name):
                    cg_mol = self._coarse_grain_molecule(molecule, molecule.name)
                    if cg_mol.isMassElems and mcount < 1:
                        mcount += 1
                        print(f"All bead masses in {cg_mol.name} "
                              f"were set based on elements...")
                    if cg_mol.isElemCSL and ncount < 1:
                        ncount += 1
                        print(f"All bead CSL in {cg_mol.name} "
                              f"were set based on elements...")
                        isElemALL = all([ atm.elem is not None for atm in cg_mol.items])
                        if not isElemALL:
                            raise RuntimeError(f"create_cg_system(): "
                                               f"inconsistent isElemALL state!"
                                               f"({self.isElemCSL} -> {isElemALL})!")
                        isElemCSL = all([atm.isElemCSL for atm in cg_mol.items])
                        if not isElemCSL:
                            raise RuntimeError(f"create_cg_system(): "
                                               f"inconsistent isElemCSL state!"
                                               f"({self.isElemCSL} -> {isElemCSL})!")

                    cg_mol.updateRvecs(box=box, isMolPBC=True)
                    cg_molset.addItem(cg_mol)
            if len(cg_molset) > 0:
                cg_molsets.append(cg_molset)

        if wname:
            box_out = [box[0], box[1], box[2]]
            wbeads_coords = cluster_molset(
                box_out,
                wmolset=molsets[windx],
                wpars=wpars, 
            )

            # Create CG water molset to write the reference structure
            wbeads_molset = MoleculeSet(name="CG_Water", type="output")

            # Create water molecules and add them to the wbeads_molset
            for i, wbead_coord in enumerate(wbeads_coords):
                wbead_atom = Atom(
                    aname="W",
                    atype="W",
                    aindx=i,
                    arvec=wbead_coord,
                )
                water_bead = Molecule(
                    aindx=i,
                    aname="WCG",
                    atype="WCG",
                )
                water_bead.addItem(wbead_atom)
                water_bead.updateRvecs()
                wbeads_molset.addItem(water_bead)

            # Append water molset to CG system
            cg_molsets.append(wbeads_molset)

        return MolecularSystem(
            sname="CG_System", stype="output", molsets=cg_molsets, vbox=box
        )
    # end of CoarseGrainer.create_cg_system()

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

    @timing
    def _create_frame(self, cg_molsys: MolecularSystem,
                      cell_params: CellParameters) -> Frame:
        box = Vec3(*cell_params.get_dimensions())  # list(cell_params.get_dimensions())
        cg_coords: List[List[float]] = []
        for molset in cg_molsys.items:
            for mol in molset:
                #mol.getRvecs(isupdate=True)
                mol.applyPBC(box)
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
                      box: List, fpath_out: str, lscale_out: float) -> None:
        box_out = box.copy()
        if fpath_out.endswith(".gro"):
            writer  = groFile(fpath_out, fmode="w")
            box_out = box[:3].copy()
            if (len(box) > 5 and
                any( [ abs(ba - 90.0) > TINY for ba in box[3:6] ] )) :
                    raise ValueError(f"Unsupported cell type with angles: "
                                     f"{box[3:6]}")
        elif fpath_out.endswith(".pdb"):
            writer = pdbFile(fpath_out, fmode="w")
        else:
            raise ValueError("Unsupported output file format. Use .gro or .pdb files.")

        remarks = f"Coarse Grained {cg_molsys.name} System"
        success = writer.writeOutMols(
            remarks, box_out, cg_molsys.items, lenscale=lscale_out
        )
        if not success:
            raise RuntimeError(f"Failed to write output file: {fpath_out}")
        writer.close()
    # end of _write_output()

    def set_cgmol_elems(self, cg_mol: Molecule) -> None:
        """
        The method attempts to assign elements and their respective properties,
        masses and CSL) to the set of atoms constituting a CG bead according to
        the CG map contained in `self.mapper` (instance of `class MoleculeMapper`).

        Parameters
        ----------
        cg_mol: Molecule
            A molecule in CG representation (coarse-grained beforehand)

        **NOTE**: This method only needs to be called for molecules in a CG system
        that has been read from a previously coarse-grained configuration or trajectory frame.

        """
        beads  = self.mapper.get_beads_for_residue(cg_mol.name)
        bnames, batoms, bwghts = zip(*[ (bead["name"], bead["atoms"], bead["weights"])
                                        for bead in beads ])
        nset = 0
        for bead in cg_mol.items:
            if bead.name not in bnames:
                raise ValueError(f"Bead '{bead.name}' not found in CG map: {bnames}!")
            ib = bnames.index(bead.name)
            if bead.setElems(batoms[ib]) and bead.setElemCSL(bwghts[ib]):
                bmass = 0.0
                for iw, elem in enumerate(bead.getElems()):
                    bmass += Chemistry.etable[elem]['mau']*bwghts[ib][iw]
                bead.setMass(bmass)
                bead.isMassElems = True
                nset += 1
        cg_mol.isMassElem = ( nset == cg_mol.nitems )

    def _coarse_grain_molecule(self, molecule: Molecule,
                               residue_name: str) -> Molecule:
        """
        The method assigns beads to groups of atoms (if possible, based on their
        respective elements' masses and CSL) according to the CG map contained in
        `self.mapper` (instance of `class MoleculeMapper`).

        Parameters
        ----------
        molecule: Molecule
            A molecule in atomistic (AA) representation

        Returns
        -------
        Molecule
            The corresponding CG molecule

        **NOTE** This is a core method which performs coarse-graining molecule-wise.

        """
        # AB: attempt to assign elements' masses to the atoms in `molecule`
        canSetElemCSL = molecule.setMassElems()
        # AB: all molecules COM's & COG's should have been updated beforehand
        molecule.updateRvecs() # isupdate=True)
        # print(f"\nCoarse-graining {molecule}\n")

        cg_mol = Molecule(mindx=molecule.indx)
        cg_mol.name = residue_name

        beads = self.mapper.get_beads_for_residue(residue_name)

        n_mass_itp = 0
        n_elem_csl = 0
        for i, bead in enumerate(beads):
            bead_name  = bead["name"]
            bead_atoms = bead["atoms"]
            bead_weights = bead["weights"]
            bead_charge  = bead["charge"]

            # AB: what if the calculated bead mass differs from the one set here?
            bead_mass = bead["mass"]
            is_mass_itp = ( bead_mass > 1.0 )
            if is_mass_itp:
                n_mass_itp += 1
            else:
                bead_mass = 1.0
            # AB: if bead["mass"] <= 0.0 (from .itp)
            # AB: try recalculating bead_mass with atom masses from Chemistry
            # AB: if that fails, raise Exception!

            # print(f"\nProcessing bead {bead_name} # {i+1} :")
            # print("----------------------------------------")
            # print(" Atom Index  Name | Type | Elem | Mass | Weight | Position")
            #print("Atom contributions:")
            # print("Atom Name | Weight | Position | Mass | Weighted Position")

            bead_type = bead["type"]
            if len(bead_type) < 1:
                bead_type = "CG_bead"
                # is_elem, elem = Chemistry.isElement(bead_name)
                # if is_elem:
                elem = Chemistry.getElement(bead_name)
                if elem:
                    bead_type = elem+'_CG'

            bead_mol = Molecule(i, aname=bead_name, atype=bead_type)

            is_bead_elems = True
            ia = 0
            for atom in molecule:
                if atom.name in bead_atoms:
                    ia += 1
                    # need to get a copy of the original atom as we are going to reweigh it!
                    batom = atom.copy()

                    if not is_mass_itp:
                        is_bead_elems = (atom.isMassElem and is_bead_elems)
                        if is_bead_elems:
                            belem = "None"
                            elem = Chemistry.getElement(batom.name)
                            if elem:
                                belem = elem
                            atom_index = bead_atoms.index(atom.name)
                            # atom's weight within the bead according to CG map
                            weight = bead_weights[atom_index]
                            batom.setMass(atom.getMass() * weight)
                            batom.isMassElem = atom.isMassElem
                        else:
                            raise ValueError(f"Bead mass could not be set!")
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
                    #
                    #batom.setMass(atom.getMass() * weight)
                    bead_mol.addItem(batom)
                    #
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

            # Molecule.getRvec(isupdate=True) updates Molecule's mass
            # while updating its COM and COG
            bead_rvec = bead_mol.getRvec(isupdate=True)
            bead_mass = bead_mol.getMass()
            cg_atom = Atom(bead_name, bead_type, bead_mass, bead_charge, i, bead_rvec)

            # AB: set elements and CSL for the bead
            if canSetElemCSL and cg_atom.setElems(bead["atoms"]):
            # if cg_atom.setElems(bead["atoms"]):
                cg_atom.setElemCSL(bead["weights"])
                if not cg_atom.isElemCSL:
                    print(f"\nWARNING: Failed to set ElemCSL {bead_name} : "
                          f"{cg_atom.getElemCSL()} ...")
                else:
                    n_elem_csl += 1
                #     bead_csl = [ Chemistry.ecsl[Chemistry.getElement(atm)] for atm in bead['atoms'] ]
                #     print(f"\ncoarse_grain_molecule(): Setting ElemCSL {bead_name} :\n"
                #           f"{cg_atom.getElemCSL()} : \n "
                #           f"{bead['atoms']} \n "
                #           f"{bead_csl} -> {sum(bead_csl)}\n "
                #           f"{bead['weights']} -> {sum(bead['weights'])}")
            else:
                print(f"\nWARNING: Failed to set atom Elems {bead_name} : "
                      f"{bead_atoms} ...")
            cg_mol.addItem(cg_atom)
            # print(f"\nAdded CG {cg_atom}")
            #print(f"\nAdded CG {cg_atom} with calculated mass {bead_mass}")

        if 0 < n_mass_itp < len(beads):
            raise Exception(f"Bead masses are inconsistent: "
                            f"only {n_mass_itp} / {len(beads)} "
                            f"were set in .itp file)")
        elif n_mass_itp == 0 :
            cg_mol.isMassElems = molecule.isMassElems
            # print(f"All bead masses in {cg_mol.name} "
            #       f"were set based on elements...")

        if n_elem_csl == len(beads) :
            cg_mol.isElemCSL = True
            # print(f"All bead CSL in {cg_mol.name} "
            #       f"were set based on elements...")
        elif 0 < n_elem_csl < len(beads):
            raise Exception(f"Bead CSL are inconsistent: "
                            f"only { n_elem_csl} / {len(beads)} "
                            f"were set based on elements)")

        # cg_mol.getRvecs(isupdate=True)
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
