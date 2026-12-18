"""
.. module:: iogro
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: provides classes for Gromacs oriented input/output

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

The module contains class groFile(ioFile)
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

import logging

import numpy as np

from shapes.basics.functions import timing
from shapes.basics.functions import get_mins, get_maxs
from shapes.basics.globals import HUGE, TINY
from shapes.ioports.iofiles import ioFile
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet as MolSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")


class groFile(ioFile):
    """
    Class **groFile(ioFile)** abstracts I/O operations on Gromacs files.

    Parameters
    ----------
    fname : string
        Full name of the file, possibly including the path to it
    fmode : string
        Mode for file operations, must be in ['r','w','a']
    try_open : boolean
        Flag to open the file upon creating the file object
    """

    # AB: do not remove the commented out line below - it's for reference!
    # def __init__(self, fname: str, fmode='r', try_open=False):
    def __init__(self, *args, **keys):
        super(groFile, self).__init__(*args, **keys)
        if self._ext != ".gro":
            err_msg = f"Wrong extension '{self._ext}' for GRO file '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)
        self._lnum = 0
        self._lfrm = 0
        self._remark = ""
        self._atom_map = []
        if self._fmode not in ["r", "w", "a"]:
            err_msg = f"Oops! Unknown mode '{self._fmode}' for file '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)
    # end of __init__()

    def getAtomMap(self) -> list[int]:
        """Return full-frame atom indices mapped onto the retained molecules."""
        return self._atom_map

    @timing
    def readInMolsTot(self, inp_data: dict = None, is_close: bool = True) -> bool:
        # AB: read in all species from the entire .gro file
        # AB: where the entire .gro file is first read as a string into the memory

        if not isinstance(inp_data, dict):
            raise TypeError(f"ERROR! Invalid type for 'inp_data' = {inp_data} of type "
                            f"{type(inp_data)} must be dictionary!")

        rems = inp_data["header"]
        mols = inp_data["molsinp"]
        cell = inp_data["simcell"]
        resnames = inp_data["resnames"]
        resids = inp_data["resids"]
        lenscale = inp_data["lscale"]
        solvbuff = inp_data["sbuff"] if "sbuff" in inp_data.keys() else 0.0

        # VL: The original PDB reader grouped molecules by residue name/residue id, 
        # VL: which is correct for lipids but wrong for proteins. 
        # VL: A protein with LEU, SER, etc. was split into many molecule types. 
        # VL: Protein mode groups the whole PDB as one molecule while keeping 
        # VL: amino-acid identity.
        # VL: add protein_mode variables
        mol_mode = inp_data.get("mol_mode", "by_residue")
        mol_name = inp_data.get("mol_name", None)
        # AB: The default must be False for compatibility with non-protein use cases
        keep_resinfo = inp_data.get("keep_resinfo", False)

        # AB: the protein mode has not been tested in this method, 
        # AB: but it is implemented in the same way as in iopdb.py 
        # AB: and below in ReadInMols(), so it is supposed to work

        is_protein_mode = mol_mode == "protein"

        if is_protein_mode and mol_name is None:
            mol_name = "PROT"

        is_input_cell = cell.is_proper()
        if not is_input_cell:
            # logger.warning(f"\nIll-defined input cell {cell} -> proper: "
            #                f"{cell.is_proper()} (?); "
            #                f"ortho: {cell.is_orthorhombic()}")
            if not cell.angs_ok():
                cell.angs_from_vec(Vec3(90.0,90.0,90.0))
                logger.debug(f"Cell angles reset to {cell.angs_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
            if not cell.dims_ok(): 
                logger.debug(f"Cell dimensions not set {cell.dims_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
        dims = cell.dims_vec()
        # angs = cell.angs_vec()

        if rems is None:
            rems = []
        elif not isinstance(rems, list):
            raise TypeError(f"Invalid type for 'rems' list ; {type(rems)}")
        if dims is None:
            dims = []
        elif not isinstance(dims, list):
            raise TypeError(f"Invalid type for 'dims' list ; {type(dims)}")
        if mols is None:
            mols = []
        elif not isinstance(mols, list):
            raise TypeError(f"Invalid type for 'mols' list ; {type(mols)}")

        if not self.is_open():
            self.open(fmode="r")
            logger.debug(f"Ready for reading GRO file '{self._fname}' ...")
        if not self.is_rmode():
            err_msg = (f"Oops! Wrong mode '{self._fmode}' (file in rmode = {self._is_rmode}) "
                       f"for reading file '{self._fname}'")
            logger.error(err_msg)
            raise ValueError(err_msg)

        logger.info(
            f"Reading GRO file '{self._fname}' "
            f"from line # {str(self._lnum)} (file is_open = {self.is_open()})..."
        )

        fstr = self._fio.read().split("\n")

        ierr = 0
        nrems = 1
        mlast = 0
        matms = 0
        natms = 0
        mmols = 0
        nmols = 0
        mspec = len(mols)-1
        resip = 0
        resix = 0
        resin = "none"
        resnp = "none"
        resnm = "none"

        for line in fstr[: nrems + 1]:
            if self._lnum == 0:
                self._remark = line.strip()
                self._lnum += 1
                logger.debug(f"GRO title: '{self._remark}'")
                rems.append(line)
                continue
            elif self._lnum < nrems + 1:
                self._lnum += 1
                control = line.strip().split()
                matms = int(control[0])
                logger.debug(f"Number of atoms to read: '{matms}'")
        matot = matms

        # AB: helper lists for molecular species
        mnatm = []  # helper list of atom numbers per molecule
        molnm = []  # helper list of molecule names
        mnmol = []  # helper list of molecular species to be read in
        if len(mols) > 0:
            mnmol = [mset.nitems for mset in mols]
            molnm = [mset.items[0].name for mset in mols]
            mnatm = [mset.items[0].nitems*len(mset.items) for mset in mols]
            # logger.debug(f"\nFound {len(mols)} MoleculeSet(s) in the input list:\n"
            #                f"mol.names:  {molnm}\n"
            #                f"mol.atoms:  {mnatm}\n"
            #                f"mol.counts: {mnmol}\n")
            # print(f"\nFound {len(mols)} MoleculeSet(s) in the input list:\n"
            #                f"mol.names:  {molnm}\n"
            #                f"mol.atoms:  {mnatm}\n"
            #                f"mol.counts: {mnmol}\n")
            matot += sum(mnatm)

        axyz = []
        bmin = Vec3(HUGE, HUGE, HUGE)
        bmax = Vec3(-HUGE, -HUGE, -HUGE)

        is_newspec = True
        nbeg = nrems + 1
        nend = nbeg + matms
        for line in fstr[nbeg:nend]:
            self._lnum += 1
            resip = resix
            resix = int(line[0:5].strip())
            resnp = resnm
            resnm = line[5:10].strip()

            # logger.debug(f"Read-in resix = {resix}, resnm = {resnm}")

            if resix != resip:
                if resnm != resnp:
                    if nmols > 0:
                        # AB: assuming that the species is finished when resname changes
                        logger.debug(
                            f"In total {nmols + 1} '{resin}' "
                            f"molecule(s) of {natms} atom(s) found ... "
                        )
                    if len(molnm) > 0 and resnm in molnm:
                        # AB: a previously encountered molecular species
                        is_newspec = False
                        resin = resnm
                        mspec = molnm.index(resnm)
                        nmols = mnmol[mspec]
                        logger.debug(
                            f"It's not a new species "
                            f"- {len(mols)}, mspec = {mspec}, nmols = {nmols} "
                            f"(check the molecule order in the input)"
                        )
                    else:
                        # AB: a new molecular species encountered
                        logger.debug(
                            f"Adding new molecular species "
                            f"- {len(mols)}, mspec = {mspec}, nmols = {nmols}"
                        )
                        is_newspec = True
                        resin = resnm
                        molnm.append(resnm)
                        if natms > 0:
                            mnatm.append(natms)
                        mnmol.append(nmols)
                        nmols = 0
                        mspec += 1
                        mols.append(
                            MolSet(mspec, 0, sname=resnm, stype="input")
                        )
                else:
                    # AB: a previously encountered and *active* molecular species
                    nmols += 1

                mols[mspec].addItem(Molecule(nmols, resnm, "input"))
                mlast = len(mols[mspec].items) - 1
                nmols += 1
                mmols += 1
                natms = 0

            natms += 1

            # atmix = int(line[15:20].strip())
            # logger.debug(f"Read-in resix = {resix}, resnm = {resnm}, atnm = {atms[i]}, atmid = {atmix}")

            latm = line[20:].split()
            if len(latm) < 3 and len(line) >= 44:
                latm = [line[20:28].strip(), line[28:36].strip(), line[36:44].strip()]
            # logger.debug(f"{self.__class__.__name__}.readInMolsTot(): Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
            #       ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i]))

            atype = line[5:10].strip()
            aname = line[10:15].strip()
            # aname, aindx = line[10:20].strip().split()
            # aindx = line[15:20].strip()

            avec = lenscale*Vec3(float(latm[0]), float(latm[1]), float(latm[2]))
            axyz.append(avec)

            #  mols[mspec].items[mlast].addItem(Atom(aname, atype, aindx=natms,
            #                                   arvec=avec))
            #                                   arvec=lenscale*Vec3(float(latm[0]),
            #                                                       float(latm[1]),
            #                                                       float(latm[2]))))

            # VL: preserve amino-acid residue info when creating Atom
            atom = Atom(aname, atype, aindx=natms, arvec=avec)

            if keep_resinfo:
                atom.resname = resnm
                atom.resid = resix
                atom.chainid = "" # same as iopdb, but no chainID in gro
                atom.gro_index = int(line[15:20].strip())

            mols[mspec].items[mlast].addItem(atom)        
  
            # bmin[0] = min(bmin[0], avec[0])
            # bmin[1] = min(bmin[1], avec[1])
            # bmin[2] = min(bmin[2], avec[2])
            # bmax[0] = max(bmax[0], avec[0])
            # bmax[1] = max(bmax[1], avec[1])
            # bmax[2] = max(bmax[2], avec[2])

        if mmols > 0:
            mnmol[0] = sum(mnmol[1:])
            if natms > 0:
                logger.debug(
                    f"In total(2) {nmols} '{resin}' "
                    f"molecule(s) of {natms} atom(s) found ... "
                )
                if is_newspec:
                    mnatm.append(natms)
                else:
                    # print(f"Adding {natms} atom(s) to the existing MoleculeSet '{resnp}', "
                    #       f" mspec = {mspec} ({is_newspec})")
                    mspec = molnm.index(resin) # VL: ok in the new logic because we defined resin = group_resnm
                    mnatm[mspec] += natms
            natms = sum(mnatm)
        else:
            err_msg = f"Read-in Mmols = {str(mmols)}, no molecule found in '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)

        self._lnum += 1
        line = fstr[nend]
        ldims = line.split()
        dims[0] = float(ldims[0]) * lenscale
        dims[1] = float(ldims[1]) * lenscale
        dims[2] = float(ldims[2]) * lenscale
        cell.dims_from_vec(dims)
        # AB: we do not validate the cell here, 
        # AB: because it may be incomplete and will be validated later
        # cell.validate()

        # arrange for abnormal EOF handling
        if self._lnum != nend + 1:
            ierr = 1
            err_msg = (f"Oops! Unexpected EOF or format in '{self._fname}' "
                       f"(line {str(self._lnum+1)})")
            logger.error(err_msg)
            raise ValueError(err_msg)

        natms = len(
            [a for mset in mols for mol in mset.items for a in mol.items]
        )
        if matms != natms:
            logger.debug(
                f"Total number of atoms: {matms} =/= {natms} number of atoms kept..."
            )

        # axyz = [a.rvec for mset in mols for mol in mset.items for a in mol.items]
        bmin, imin = get_mins(axyz)
        bmax, imax = get_maxs(axyz)
        bbox = np.array(bmax) - np.array(bmin) + np.array([solvbuff]*3)

        if not cell.is_populated():
            if not cell.angs_ok():
                cell.angs_from_vec(Vec3(90.0,90.0,90.0))
                logger.debug(f"Cell angs reset to {cell.angs_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
                # print(f"groFile::readInMols(1): Cell angs reset to {cell.angs_vec()} -> proper: "
                #       f"{cell.is_proper()}; "
                #       f"ortho: {cell.is_orthorhombic()}")
            if not cell.dims_ok():
                cell.dims_from_vec(bbox)
                logger.debug(f"Cell dims reset to {cell.dims_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
                # print(f"groFile::readInMols(1): Cell dims reset to {cell.dims_vec()} -> proper: "
                #       f"{cell.is_proper()}; "
                #       f"ortho: {cell.is_orthorhombic()}")
            cell.validate()

        elif ( solvbuff > TINY and 
            any( dim < bbox[i] for i, dim in enumerate(cell.dims_vec()) )
        ):
            bbox[0] = max(cell.a, bbox[0])
            bbox[1] = max(cell.b, bbox[1])
            bbox[2] = max(cell.c, bbox[2])

            cell.dims_from_vec(bbox)
            logger.debug(f"Cell dims reset to {cell.dims_vec()} -> proper: "
                         f"{cell.is_proper()}; "
                         f"ortho: {cell.is_orthorhombic()}")
            # print(f"groFile::readInMols(2): Cell dims reset to {cell.dims_vec()} -> proper: "
            #       f"{cell.is_proper()}; "
            #       f"ortho: {cell.is_orthorhombic()}")
            cell.validate()

        # logger.debug(f"{cell} -> proper: {cell.is_proper()}; "
        #                 f"ortho: {cell.is_orthorhombic()}")

        # logger.debug(f"{inp_data}")

        if ierr == 0:
            self._lfrm += 1  # increment the number of frames read in
            logger.info(
                f"File '{self._fname}' successfully read: lines = {self._lnum}, "
                f"natms = {matms} -> {natms} / {matot}, frame = {self._lfrm}"
                #f"natms = {natms} / {matms}, frame = {self._lfrm}"
            )
            # print(
            #     f"\nFile '{self._fname}' successfully read: lines = {self._lnum}, "
            #     f"natms = {matms} -> {natms} / {matot}, frame = {self._lfrm}"
            #     # f"natms = {natms} / {matms}, frame = {self._lfrm}"
            # )

        # VL: exactly like in iopdb, in protein mode we call build_residues after reading
        if is_protein_mode:
            for mset in mols:
                if mset.name == mol_name:
                    for mol in mset.items:
                        mol.build_residues()
        if is_close:
            self.close()
        return (ierr == 0)
    # end of readInMolsTot()


    @timing
    def readInMols(self, inp_data: dict = None, is_close: bool = True) -> bool:
        # AB: read in only the specified species (resnames) from the .gro file
        # AB: here the .gro file is read line by line

        if not isinstance(inp_data, dict):
            raise TypeError(f"ERROR! Invalid type for 'inp_data' = {inp_data} of type "
                            f"{type(inp_data)} must be dictionary!")

        rems = inp_data["header"]
        mols = inp_data["molsinp"]
        cell = inp_data["simcell"]
        resnames = inp_data["resnames"]
        resids = inp_data["resids"]
        lenscale = inp_data["lscale"]
        solvbuff = inp_data["sbuff"] if "sbuff" in inp_data.keys() else 0.0

        # VL: The original PDB reader grouped molecules by residue name/residue id, 
        # VL: which is correct for lipids but wrong for proteins. 
        # VL: A protein with LEU, SER, etc. was split into many molecule types. 
        # VL: Protein mode groups the whole PDB as one molecule while keeping 
        # VL: amino-acid identity.
        # VL: add protein_mode variables
        mol_mode = inp_data.get("mol_mode", "by_residue")
        mol_name = inp_data.get("mol_name", None)
        # AB: The default must be False for compatibility with non-protein use cases
        keep_resinfo = inp_data.get("keep_resinfo", False)

        is_protein_mode = mol_mode == "protein"

        if is_protein_mode and mol_name is None:
            mol_name = "PROT"

        is_input_cell = cell.is_proper()
        if not is_input_cell:
            # logger.warning(f"\nIll-defined input cell {cell} -> proper: "
            #                f"{cell.is_proper()} (?); "
            #                f"ortho: {cell.is_orthorhombic()}")
            if not cell.angs_ok():
                cell.angs_from_vec(Vec3(90.0,90.0,90.0))
                logger.debug(f"Cell angles reset to {cell.angs_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
            if not cell.dims_ok(): 
                logger.debug(f"Cell dimensions not set {cell.dims_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
        dims = cell.dims_vec()
        # angs = cell.angs_vec()

        if rems is None:
            rems = []
        elif not isinstance(rems, list):
            raise TypeError(f"Invalid type for 'rems' list ; {type(rems)}")
        if dims is None:
            dims = []
        elif not isinstance(dims, list):
            raise TypeError(f"Invalid type for 'dims' list ; {type(dims)}")
        if mols is None:
            mols = []
        elif not isinstance(mols, list):
            raise TypeError(f"Invalid type for 'mols' list ; {type(mols)}")

        if not self.is_open():
            self.open(fmode="r")
            logger.debug(f"Ready for reading GRO file '{self._fname}' ...")
        if not self.is_rmode():
            err_msg = (f"Oops! Wrong mode '{self._fmode}' (file in rmode = {self._is_rmode}) "
                       f"for reading file '{self._fname}'")
            logger.error(err_msg)
            raise ValueError(err_msg)
        if self._fio is None:
            err_msg = f"_fio attribute was not defined for file '{self._fname}'"
            logger.error(err_msg)
            raise RuntimeError(err_msg)

        logger.info(
            f"Reading GRO file '{self._fname}' "
            f"from line # {str(self._lnum)} "
            f"(file is_open = {self.is_open()})..."
        )

        # AB: Replicating logger messages with prints below (commented out)
        # AB: to make them visible in Jupyter notebooks (iPython).
        # AB: Otherwise, they are not shown or shown in the warnings subcell only.

        if self._lnum == 0:
            line = self._fio.readline().strip()
            self._remark = line
            self._lnum += 1
            logger.debug(f"GRO title: '{self._remark}'")
            rems.append(line)
        line = self._fio.readline().strip()
        self._lnum += 1
        control = line.split()
        matms = int(control[0])
        matot = matms

        ierr = 0
        nrems = 1
        natms = 0
        mmols = 0
        nmols = 0
        mspec = len(mols)-1
        resip = 0
        resix = 0
        resin = "none"
        resnp = "none"
        resnm = "none"
        resname = resnames[0]

        # AB: helper lists for molecular species
        mnatm = []  # helper list of atom numbers per molecule
        molnm = []  # helper list of molecule names
        mnmol = []  # helper list of molecular species to be read in
        # AB: Groupping source indices like the resulting MoleculeSets.
        amap = [[] for _ in mols]
        if len(mols) > 0:
            mnmol = [mset.nitems for mset in mols]
            molnm = [mset.items[0].name for mset in mols]
            mnatm = [mset.items[0].nitems*len(mset.items) for mset in mols]
            # logger.debug(f"\nFound {len(mols)} MoleculeSet(s) in the input list:\n"
            #                f"mol.names:  {molnm}\n"
            #                f"mol.atoms:  {mnatm}\n"
            #                f"mol.counts: {mnmol}\n")
            # print(f"\nFound {len(mols)} MoleculeSet(s) in the input list:\n"
            #                f"mol.names:  {molnm}\n"
            #                f"mol.atoms:  {mnatm}\n"
            #                f"mol.counts: {mnmol}\n")
            matot += sum(mnatm)

        axyz = []
        bmin = Vec3(HUGE, HUGE, HUGE)
        bmax = Vec3(-HUGE, -HUGE, -HUGE)

        # arrange for abnormal EOF handling
        if self._lnum == nrems + 1:
            is_molin = False
            is_newspec = True
            mlast = 0
            for src_idx in range(matms):
                # do not lstrip here - relying on field widths in GRO files!
                line = self._fio.readline().rstrip()
                if not line:  # or len(line.split())!=4 :
                    break
                self._lnum += 1

                resip = resix
                resix = int(line[0:5].strip())
                resnp = resnm
                resnm = line[5:10].strip()
                is_another = resnm != resnp

                # if is_another or resix != resip:
                # VL: add group_resnm and start_new_molecule like in iopdb
                if is_protein_mode:
                    group_resnm = mol_name
                else:
                    group_resnm = resnm

                if is_protein_mode:
                    start_new_molecule = (mmols == 0)
                else:
                    start_new_molecule = (is_another or resix != resip)

                # logger.debug(f"Read-in resix = "+str(resix)+", resnm = "+resnm+"")

                if start_new_molecule:
                    # another molecule / residue found in input
                    is_molin = (
                        group_resnm in resnames
                        or resname == "ALL"
                        or (resname == "ANY" and resix in resids)
                    )

                    if is_molin:

                        if is_another:
                        # AB: a species with a name different from the previous one

                            if nmols > 0:
                                logger.debug(f"In total(1) {nmols} '{resin}' molecule(s)"
                                                f" of {natms} atom(s) found ... ")
                            if len(molnm) > 0 and group_resnm in molnm:
                                # AB: a previously encountered molecular species
                                is_newspec = False
                                resin = group_resnm
                                mspec = molnm.index(group_resnm)
                                nmols = mnmol[mspec]
                                logger.debug(
                                    f"Extending MoleculeSet  '{resnm}' "
                                    f"in the input list, "
                                    f"mspec = {mspec}, nmols -> {nmols+1}"
                                    # f" =?= {mols[mspec].nitems + 1}"
                                )
                                natms = 0
                            else:
                            # AB: another molecular species encountered
                                is_newspec = True
                                resin = group_resnm
                                molnm.append(group_resnm)
                                if natms > 0:
                                    mnatm.append(natms)
                                    natms = 0
                                mnmol.append(nmols)
                                nmols = 0
                                mspec += 1
                                mols.append(MolSet(mspec, 0, sname=group_resnm, stype='input'))
                                amap.append([])
                                logger.debug(
                                    f"Adding new MoleculeSet '{resnm}' "
                                    f"to the input list, "
                                    f"mspec = {mspec}, nmols -> {nmols+1}"
                                    # f" =?= {mols[mspec].nitems + 1}"
                                )
                        nmols += 1
                        mols[mspec].addItem(Molecule(nmols-1, group_resnm, "input"))
                        mlast = len(mols[mspec].items) - 1
                        mmols += 1
                    # else:
                        # logger.debug(
                        #     f"Skipping molecule '{resnm}' with resid {resix} "
                        #     f"not in {resnames} or {resids} ..."
                        # )

                if is_molin:
                    natms += 1

                    # atmix = int(line[15:20].lstrip().rstrip())
                    # logger.debug(f"Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", atmid = "+str(atmix))

                    latm = line[20:].split()
                    if len(latm) < 3 and len(line) >= 44:
                        latm = [line[20:28].strip(), line[28:36].strip(), line[36:44].strip()]
                    # logger.debug(f"Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i])")

                    atype = resnm  # line[5:10].strip()
                    aname = line[10:15].strip()
                    # aname, aindx = line[10:20].strip().split()
                    # aindx = line[15:20].strip()

                    avec = lenscale*Vec3(float(latm[0]), float(latm[1]), float(latm[2]))
                    axyz.append(avec)

                    #  mols[mspec].items[mlast].addItem(Atom(aname, atype, aindx=natms,
                    #                                   arvec=avec))
                    #                                   arvec=lenscale*Vec3(float(latm[0]),
                    #                                                       float(latm[1]),
                    #                                                       float(latm[2]))))

                    # VL: preserve amino-acid residue info when creating Atom
                    atom = Atom(aname, atype, aindx=natms, arvec=avec)

                    if keep_resinfo:
                        atom.resname = resnm
                        atom.resid = resix
                        atom.chainid = ""
                        atom.gro_index = int(line[15:20].strip())

                    mols[mspec].items[mlast].addItem(atom)
                    amap[mspec].append(src_idx)

                    # bmin[0] = min(bmin[0], avec[0])
                    # bmin[1] = min(bmin[1], avec[1])
                    # bmin[2] = min(bmin[2], avec[2])
                    # bmax[0] = max(bmax[0], avec[0])
                    # bmax[1] = max(bmax[1], avec[1])
                    # bmax[2] = max(bmax[2], avec[2])

            if mmols > 0:
                mnmol[0] = sum(mnmol[1:])
                if natms > 0:
                    logger.debug(
                        f"In total(2) {nmols} '{resin}' molecule(s) of {natms} atom(s) "
                        "found ... "
                    )
                    if is_newspec:
                        mnatm.append(natms)
                    else:
                        # print(f"Adding {natms} atom(s) to the existing MoleculeSet '{resnp}', "
                        #       f" mspec = {mspec} ({is_newspec})")
                        mspec = molnm.index(resin)
                        mnatm[mspec] += natms
                natms = sum(mnatm)

                logger.debug(
                    f"Read-in Mmols = {str(mmols)}, Matms = {mnatm}, MolNames = {molnm}"
                )
            else:
                err_msg = (f"Read-in Mmols = {str(mmols)}, no molecule '{resname}' with resid "
                           f"in {resids} found in '{self._fname}'")
                logger.error(err_msg)
                raise ValueError(err_msg)

            line = self._fio.readline().rstrip()
            ldims = line.split()
            dims[0] = float(ldims[0])*lenscale
            dims[1] = float(ldims[1])*lenscale
            dims[2] = float(ldims[2])*lenscale
            cell.dims_from_vec(dims)
            # AB: we do not validate the cell here, 
            # AB: because it may be incomplete and will be validated later
            # cell.validate()

            # arrange for abnormal EOF handling
            if self._lnum != nrems + matms + 1:
                ierr = 1
                err_msg = (f"Oops! Unexpected EOF or format in '{self._fname}' "
                           f"(line {self._lnum + 1})")
                logger.error(err_msg)
                raise ValueError(err_msg)
        else:
            ierr = 1
            err_msg = (f"Oops! Unexpected EOF or empty line in '{self._fname}' "
                       f"(line {self._lnum + 1})")
            logger.error(err_msg)
            raise ValueError(err_msg)

        natms = len(
            [a for mset in mols for mol in mset.items for a in mol.items]
        )
        #if matms != natms:
        if matot != natms:
            logger.debug(
                f"Total number of atoms: {matot} =/= {natms} number of atoms kept..."
            )
            # logger.error(f"Oops! Inconsistent number of atoms: {matms} =/= {natms}"
            #      f" - FULL STOP!!!")
            # sys.exit(4)

        if ierr == 0:
            self._lfrm += 1  # increment the number of frames read in
            # logger.info(
            #     f"File '{self._fname}' successfully read: "
            #     f"lines = {str(self._lnum)} & natms = {str(natms)}"
            # )
            logger.info(
                f"File '{self._fname}' successfully read: lines = {self._lnum}, "
                f"natms = {matms} -> {natms} / {matot}, frame = {self._lfrm}"
            )
            # print(
            #     f"File '{self._fname}' successfully read: lines = {self._lnum}, "
            #     f"natms = {matms} -> {natms} / {matot}, frame = {self._lfrm}\n"
            # )

        # axyz = [a.rvec for mset in mols for mol in mset.items for a in mol.items]
        bmin, imin = get_mins(axyz)
        bmax, imax = get_maxs(axyz)
        bbox = np.array(bmax) - np.array(bmin) + np.array([solvbuff]*3)

        if not cell.is_populated():
            if not cell.angs_ok():
                cell.angs_from_vec(Vec3(90.0,90.0,90.0))
                logger.debug(f"Cell angs reset to {cell.angs_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
                # print(f"groFile::readInMols(1): Cell angs reset to {cell.angs_vec()} -> proper: "
                #       f"{cell.is_proper()}; "
                #       f"ortho: {cell.is_orthorhombic()}")
            if not cell.dims_ok():
                cell.dims_from_vec(bbox)
                logger.debug(f"Cell dims reset to {cell.dims_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
                # print(f"groFile::readInMols(1): Cell dims reset to {cell.dims_vec()} -> proper: "
                #       f"{cell.is_proper()}; "
                #       f"ortho: {cell.is_orthorhombic()}")
            cell.validate()

        elif ( solvbuff > TINY and 
            any( dim < bbox[i] for i, dim in enumerate(cell.dims_vec()) )
        ):
            bbox[0] = max(cell.a, bbox[0])
            bbox[1] = max(cell.b, bbox[1])
            bbox[2] = max(cell.c, bbox[2])

            cell.dims_from_vec(bbox)
            logger.debug(f"Cell dims reset to {cell.dims_vec()} -> proper: "
                         f"{cell.is_proper()}; "
                         f"ortho: {cell.is_orthorhombic()}")
            # print(f"groFile::readInMols(2): Cell dims reset to {cell.dims_vec()} -> proper: "
            #       f"{cell.is_proper()}; "
            #       f"ortho: {cell.is_orthorhombic()}")
            cell.validate()

        # logger.debug(f"{cell} -> proper: {cell.is_proper()}; "
        #                 f"ortho: {cell.is_orthorhombic()}")
        #
        # logger.debug(f"{inp_data}")
        # VL: exactly like in iopdb, in protein mode we call build_residues a    fter reading
        if is_protein_mode:
            for mset in mols:
                if mset.name == mol_name:
                    for mol in mset.items:
                        mol.build_residues()

        # AB: Flatten only after reading, preserving MoleculeSet order.
        self._atom_map = [idx for ids in amap for idx in ids]

        if is_close:
            self.close()
        return (ierr == 0)
    # end of readInMols()

    @timing
    def writeOutMols(self, out_data: dict = None):

        if not isinstance(out_data, dict):
            raise TypeError(f"ERROR! Invalid type for 'out_data' = {out_data} of type "
                            f"{type(out_data)} must be dictionary!")

        rems = out_data["header"]
        mols = out_data["molsout"]
        cell = out_data["simcell"]
        lenscale = out_data["lscale"]

        dims = out_data["simcell"].dims_vec()

        if rems is None:
            rems = ""
        elif not isinstance(rems, str):
            raise TypeError(f"Invalid type for 'rems' list ; {type(rems)}")
        if dims is None:
            dims = []
        elif not (isinstance(dims, list) or isinstance(dims, Vec3) or isinstance(dims, np.ndarray)):
            raise TypeError(f"Invalid type for 'dims' list ; {type(dims)}")
        if mols is None:
            mols = []
        elif not isinstance(mols, list):
            raise TypeError(f"Invalid type for 'mols' list ; {type(mols)}")

        if not self._is_open:
            self.open(fmode="w")
            logger.debug(f"Ready for writing GRO file '{self._fname}' ...")
        if not self._is_wmode:
            err_msg = f"Oops! Wrong mode '{self._fmode}' for writing file '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)
        if self._fio is None:
            err_msg = f"_fio attribute was not defined for file '{self._fname}'"
            logger.error(err_msg)
            raise RuntimeError(err_msg)

        imols = len(
            mols
        )  # mnmol[0] - number of molecule types / sets of unique molecules
        mmols = sum(
            len(ms) for ms in mols
        )  # mnmol[len(mnmol) - 1] - total number of molecules in all sets

        nout = 0  # total number of atoms to output
        for mts in mols:
            for mol in mts:
                nout += len(mol)

        logger.info(
            f"Writing GRO file '{self._fname}' "
            f"from line # {str(self._lnum)} with {nout} atoms in total ..."
        )
        # logger.debug(f"{self.__class__.__name__}.writeOutMols(): Writing GRO file '{self._fname}' "
        #       f"from line # {str(self._lnum)} for species {mols} - {nout} atoms in total ...")

        odims = Vec3()
        if isinstance(dims, Vec3):
            odims[:3] = dims * lenscale
        else:
            odims = Vec3(*dims[:3]) * lenscale

        hdims  = odims*0.5
        ierr  = 0
        nlines = 0
        natms = 0
        resid = 0
        is_fin = False
        for m in range(imols):
            nmols = len(mols[m])  # number of molecules of type / in set m
            for k in range(nmols):
                resnm = mols[m][
                    k
                ].name  # molnm[m] - name of molecules of type m / in set m
                resid += 1
                if resid == 1:
                    logger.debug(f"Writing molecule '{str(resid)+resnm}' "
                                 f"into GRO file '{self._fname}' ...")
                    self._fio.write(rems + "\n")
                    self._fio.write(str(nout) + "\n")
                    nlines += 2
                    rems = None
                elif (resid < 10 or (resid < 100 and resid % 10 == 0) or
                     (resid < 1000 and resid % 100 == 0) or
                     (resid < 10000 and resid % 1000 == 0) or
                     (resid < 100000 and resid % 10000 == 0) or
                     (resid % 100000 == 0) or resid == mmols):
                    logger.debug(f"Appending molecule '{str(resid)+resnm}' "
                                 f"to file '{self._fname}' ...")

                matms = len(mols[m][k])
                for i in range(matms):
                    nlines += 1
                    natms += 1
                    # iprn = natms % 100000

                    # rvec = mols[m][k][i].rvec*lenscale + hdims
                    # round tiny negative coordinates up to zero and avoid printing -0.0
                    atom = mols[m][k][i]
                    avec = mols[m][k][i].rvec*lenscale + hdims
                    rvec = [0.0 if abs(rv) < TINY else round(rv, 3) for rv in avec]
                    # preserve resname and resid
                    out_resnm = getattr(atom, "resname", resnm)
                    out_resid = getattr(atom, "resid", resid)
                 #   line = '{:>5}{:<5}{:>5}{:>5}'.format((resid % 100000), resnm,
                  #          mols[m][k][i].name, (natms % 100000)) + \
                   #         ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
                    line = '{:>5}{:<5}{:>5}{:>5}'.format(
                        (out_resid % 100000),
                        out_resnm[:5],
                        atom.name[:5],
                        (natms % 100000)
                        ) + ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
                    self._fio.write(line + "\n")
 
                    # logger.debug("File '"+self._fname+"' : successfully written n_lines = "+str(nlines)+ \
                    #      " : n_mols = " + str(resid) + " & n_atms = "+str(natms)+" / "+str(nout))

                if resid == mmols:
                    self._fio.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*odims) + "\n")
                    nlines += 1
                    is_fin = True

        if ierr == 0 and is_fin:
            logger.debug(
                f"File '{self._fname}' "
                f"successfully written: lines = {nlines}, "
                f"nmols = {resid}, "
                f"natms = {natms} / {nout}"
            )
        self.close()
        return ierr == 0

    # end of writeOutMols()

    def close(self):
        super(groFile, self).close()
        #self._lfrm = 0
        self._lnum = 0
        self._remark = ""
        # logger.debug(f"File '{self._fname}' closed")

    def __del__(self):
        self.close()


# end of Class groFile
