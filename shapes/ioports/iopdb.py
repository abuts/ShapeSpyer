"""
.. module:: iopdb
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: provides classes for PDB oriented input/output

.. moduleauthor:: Dr Valeria Losasso <valeria.losasso[@]stfc.ac.uk>

The module contains class pdbFile(ioFile)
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
#  Contrib: Dr Valeria Losasso (c) 2024          #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#          (PDB file IO and relevant tests)      #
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

from shapes.basics.functions import get_mins, get_maxs
from shapes.basics.globals import HUGE, TINY
from shapes.ioports.iofiles import ioFile
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet as MolSet
from shapes.stage.protovector import Vec3

# from shapes.stage.protomolecularsystem import MolecularSystem as MolSys

logger = logging.getLogger("__main__")


class pdbFile(ioFile):
    """
    Class **pdbFile(ioFile)** abstracts I/O operations on PDB files.

    Parameters
    ----------
    fname : string
        Full name of the file, possibly including the path to it
    fmode : string
        Mode for file operations, must be in ['r','w','a']
    try_open : boolean
        Flag to open the file upon creating the file object
    """

    # def __init__(self, fname: str, fmode='r', try_open=False):
    def __init__(self, *args, **keys):
        super(pdbFile, self).__init__(*args, **keys)

        if self._ext != ".pdb":
            err_msg = f"Wrong extension '{self._ext}' for PDB file '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)
        self._lnum = 0
        self._lfrm = 0
        self._remark = ""
        self._atom_map = []

        if self._fmode not in ["r", "w", "a"]:
            err_msg = f"Oops! Unkown mode '{self._fmode}' for file '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)

    # end of __init__()

    def getAtomMap(self) -> list[int]:
        """Return full-frame atom indices mapped onto the retained molecules."""
        return self._atom_map

    # def readInMols(self, rems: list = None, mols: list = None, dims: list | Vec3 = None,
    #                resnames=(), resids=(), lenscale=1.0, is_close=True):
    def readInMols(self, inp_data: dict = None, is_close: bool = True) -> bool:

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
        angs = cell.angs_vec()

        if rems is None:
            rems = []
        elif not isinstance(rems, list):
            raise TypeError(f"Invalid type for 'rems' list : {type(rems)}")
        if dims is None:
            dims = []
        elif not isinstance(dims, list):
            raise TypeError(f"Invalid type for 'dims' list : {type(dims)}")
        if mols is None:
            mols = []
        elif not isinstance(mols, list):
            raise TypeError(f"Invalid type for 'mols' list : {type(mols)}")

        if not self.is_open():
            self.open(fmode="r")
            logger.debug(f" Ready for reading PDB file '{self._fname}' ...")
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
            f"Reading PDB file '{self._fname}' "
            f"from line # {str(self._lnum)} (file is_open = {self.is_open()})..."
        )

        line = ""
        nrems = 0
        isread  = True
        isheader = False
        iscryst  = False
        if self._lnum == 0:
            raw_line = self._fio.readline()
            line = raw_line.rstrip()
            """making reader more tolerant of HEADER,CRYST lines wrt spacing, formatting etc"""
            # Skip blank lines, if any
            while raw_line and line == "":
                self._lnum += 1
                raw_line = self._fio.readline()
                line = raw_line.rstrip()

            # Read optional PDB header/title/remark records
            while line.startswith(("HEADER", "TITLE", "REMARK")):
                self._remark += line[9:].lstrip() + " "
                self._lnum += 1
                nrems += 1
                logger.debug(f"PDB title: '{self._remark}'")
                rems.append(line[9:].lstrip())
                line = self._fio.readline().rstrip()
                isread = False
                isheader = True
            if line.startswith("CRYST"):
                nrems += 1
                self._lnum += 1
                ldims = line[6:].split()
                #logger.debug(f"Reading CRYST1: {ldims}")
                # MS: convert dims size (unit cube) from Angstroems to nm,
                # MS: but keep angles in degrees
                for lb in range(3):
                    dims[lb] = float(ldims[lb]) * lenscale
                    #dims.append(float(ldims[lb])*(lenscale if lb < 3 else 1.0))
                #for lb in range(min(6,len(ldims))):
                for lb in range(3):
                    angs[lb] = float(ldims[lb+3])
                    #dims.append(float(ldims[lb])*(lenscale if lb < 3 else 1.0))

                # if len(ldims) > 6:
                #     lb = line.rfind(str(ldims[5])) + len(str(ldims[5]))
                #     dims.append(line[lb:])
                logger.info(f"PDB CRYST (dims): '{dims}'")
                line = self._fio.readline().rstrip()
                isread = False
                iscryst = True
                cell.dims_from_vec(dims)
                cell.angs_from_vec(angs)
                cell.validate()

        if not isheader:
            logger.warning(f"No HEADER/TITLE/REMARK record(s) found in PDB file '{self._fname}'\n"
                           "  - The structure is not properly annotated and cannot be "
                           "included in reproducible workflows!")

        if not iscryst:
            logger.warning(f"No CRYST record found in PDB file '{self._fname}'\n"
                           f"  - Cell dimensions will be estimated based "
                           f"on bounding box!")

        # AB: Replicating logger messages with prints below (commented out)
        # AB: to make them visible in Jupyter notebooks (iPython).
        # AB: Otherwise, they are not shown or shown in the warnings subcell only.

        matms = 0
        ierr = 0
        nout = 1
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
        # resid = resids[0]

        # AB: helper lists for molecular species
        # previously declared in globals.py, now only used locally here, in iopdb.readInMols()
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
            #                 f"mol.names:  {molnm}\n"
            #                 f"mol.atoms:  {mnatm}\n"
            #                 f"mol.counts: {mnmol}\n")

        axyz = []
        bmin = Vec3(HUGE, HUGE, HUGE)
        bmax = Vec3(-HUGE, -HUGE, -HUGE)

        # arrange for abnormal EOF handling
        if self._lnum == nrems:
            is_molin = False
            is_newspec = True
            mlast = 0
            # for i in range(matms):
            while True:
                # do not lstrip here - relaying on field widths in PDB files!
                if isread:
                    line = self._fio.readline().rstrip()
                isread = True
                if not line:  # or len(line.split())!=4 :
                    break
                if not (line[:4] == "ATOM" or line[:6] == "HETATM"):
                    continue
                self._lnum += 1
                matms += 1

                # AB: reference for 'ATOM' / 'HETATM' records:
                # https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html#ATOM

                resip = resix
                resix = int(line[22:26].strip())

                # AB: PDB format expects residue name of only 3 characters [18-20]
                # AB: but we allow for residue names of 5 characters [17-21],
                # AB: including 'altLoc' character before it [17] (Alternate location indicator)
                # AB: and a space after it = before 'chainID' character [22] (Chain identifier)
                resnp = resnm
                # resnm = line[16:22].strip()
                resnm = line[16:21].strip()
                is_another = resnm != resnp  # another molecular species
                # resname is not molecule name in protein 
                if is_protein_mode:
                    group_resnm = mol_name # ("PROT")
                else:
                    group_resnm = resnm

                # logger.debug(f"Read-in resix = "+str(resix)+", resnm = "+resnm+"")
                # if there is a protein, start a new molecule 
                if is_protein_mode:
                    start_new_molecule = (mmols == 0)
                else:
                    start_new_molecule = (is_another or resix != resip)

                if start_new_molecule:

                    # another molecule / residue found in input
                    is_molin = (
                        group_resnm  in resnames # it's = resnm if not protein
                        or resname == "ALL"
                        or (resname == "ANY" and resix in resids)
                    )

                    if is_molin:

                        if is_another:
                        # AB: a species with a name different from the previous one

                            logger.debug(
                                f"Another molecule '{resnm}' with resid {resix} "
                                f"@ {self._lnum - nrems - 1} atom ..."
                            )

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
                                    f"mspec = {mspec}, nmols -> {nmols + 1}"
                                    # f" =?= {mols[mspec].nitems + 1}"
                                )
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
                                    f"mspec = {mspec}, nmols -> {nmols + 1}"
                                    # f" =?= {mols[mspec].nitems + 1}"
                                )
                        nmols += 1
                        mols[mspec].addItem(Molecule(nmols-1, group_resnm, "input"))
                        mlast = len(mols[mspec].items) - 1
                        mmols += 1
                    # else:
                    #     logger.debug(
                    #         f"Skipping molecule '{resnm}' with resid {resix} "
                    #         f"not in {resnames} or {resids} ..."
                    #     )

                if is_molin:
                    natms += 1
                    # atmix = int(line[6:11].lstrip().rstrip())
                    # aindx = int(line[6:11].lstrip().rstrip())
                    # logger.debug(f"Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", atmid = "+str(atmix))

                    # AB: PDB format expects atom names of only 4 characters [13-16]
                    # AB: but we allow for an extra character in atom names [12-16]
                    # AB: which otherwise would be taken by space before it
                    # atype = line[12:16].strip()
                    atype = line[11:16].strip()
                    aname = line[11:16].strip()

                    # AB: atom coordinates in format Real(8:3) [31-54]
                    coord_slice = line[30:54]
                    latm = coord_slice.split()
                    if len(latm) != 3 and len(line) >= 54:
                        latm = [line[30:38].strip(), line[38:46].strip(), line[46:54].strip()]
                    # logger.debug(f"Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i]))

                    # MS: convert atom coordinates from angstroms to nm for assignment
                    avec = lenscale*Vec3(float(latm[0]), float(latm[1]), float(latm[2]))
                    axyz.append(avec)

                    atom = Atom(aname, atype, aindx=natms, arvec=avec)

                    if keep_resinfo: # if there is a protein, keep the original atom/res data
                        atom.resname = resnm
                        atom.resid = resix
                        atom.chainid = line[21].strip()
                        atom.pdb_index = int(line[6:11].strip())

                    mols[mspec].items[mlast].addItem(atom)
                    amap[mspec].append(matms - 1)

                            # arvec=lenscale * Vec3(
                            #     float(latm[0]), float(latm[1]), float(latm[2])
                            # ),)
                   # )

                    # AB: the outputs below were mostly for testing purposes
                    # if nmols <= nout:
                    #     logger.debug(f"{mols[mspec-1].items[mlast].items[len(mols[mspec-1].items[mlast].items)-1]}")
                    # elif nmols == nout+1 and natms < 2:
                    #     logger.debug(f"More than {nout} '{resnm}' molecule(s) ... ")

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
                    f"Read-in Mmols = {mmols}, Matms = {mnatm}, MolNames = {molnm}"
                )
            else:
                err_msg = (f"Read-in Mmols = {mmols}, no molecule '{resname}' with resid in "
                           f"{resids} found in '{self._fname}'")
                logger.error(err_msg)
                raise ValueError(err_msg)

        matot = sum(mnatm)

        natms = len(
            [a for mset in mols for mol in mset.items for a in mol.items]
        )
        # if matms != natms:
        if matot != natms:

            logger.debug(
                f"Total number of atoms: {matot} =/= {natms} number of atoms kept..."
            )
            # logger.debug(f"Oops! Inconsistent number of atoms: {matms} =/= {natms}"
            #      " - FULL STOP!!!")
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
        if not is_input_cell:
            if not cell.angs_ok():
                cell.angs_from_vec(Vec3(90.0,90.0,90.0))
                logger.debug(f"pdbFile::readInMols(1): Cell angs reset to {cell.angs_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
                # print(f"pdbFile::readInMols(1): Cell angs reset to {cell.angs_vec()} -> proper: "
                #       f"{cell.is_proper()}; "
                #       f"ortho: {cell.is_orthorhombic()}")
            if not cell.dims_ok():
                cell.dims_from_vec(bbox)
                logger.debug(f"pdbFile::readInMols(1): Cell dims reset to {cell.dims_vec()} -> proper: "
                             f"{cell.is_proper()}; "
                             f"ortho: {cell.is_orthorhombic()}")
                # print(f"pdbFile::readInMols(1): Cell dims reset to {cell.dims_vec()} -> proper: "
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
            logger.debug(f"pdbFile::readInMols(2): Cell dims reset to {cell.dims_vec()} -> proper: "
                         f"{cell.is_proper()}; "
                         f"ortho: {cell.is_orthorhombic()}")
            # print(f"pdbFile::readInMols(2): Cell dims reset to {cell.dims_vec()} -> proper: "
            #       f"{cell.is_proper()}; "
            #       f"ortho: {cell.is_orthorhombic()}")
            cell.validate()

        # logger.warning(f"{cell} -> proper: {cell.is_proper()}; "
        #                 f"ortho: {cell.is_orthorhombic()}")

        # logger.debug(f"{inp_data}")
        if is_protein_mode: # if we are dealing with a protein, build hierarchy with residues 
            for mset in mols:
                if mset.name == mol_name:
                    for mol in mset.items:
                        mol.build_residues() # calls the new build_residues() method from protomolecule

        # AB: Flatten only after reading, preserving MoleculeSet order.
        self._atom_map = [idx for ids in amap for idx in ids]

        if is_close:
            self.close()
        return (ierr == 0)
    # end of readInMols(...)


    # def writeOutMols(self, rems: str or list = None, dims: list | Vec3 or np.ndarray = None,
    #                  mols: list = None, lenscale=1.0):
    ### NEED TO REFACTOR - ??? ###
    def writeOutMols(self, out_data: dict = None):

        if not isinstance(out_data, dict):
            raise TypeError(f"ERROR! Invalid type for 'out_data' = {out_data} of type "
                            f"{type(out_data)} must be dictionary!")

        rems = out_data["header"]
        mols = out_data["molsout"]
        cell = out_data["simcell"]
        lenscale = out_data["lscale"]

        dims = list(cell.dims())
        dims.extend(list(cell.angs()))
        logger.info(f"output cell: {cell}")

        logger.info(f"output dims: {dims}")

        if rems is None:
            rems = []
        elif not ( isinstance(rems, list) or isinstance(rems, str)):
            raise TypeError(f"Invalid type for 'rems' list : {type(rems)}")
        if dims is None:
            dims = []
        elif not (isinstance(dims, list) or isinstance(dims, Vec3) or isinstance(dims, np.ndarray)):
            raise TypeError(f"Invalid type for 'dims' list : {type(dims)}")
        if mols is None:
            mols = []
        elif not isinstance(mols, list):
            raise TypeError(f"Invalid type for 'mols' list : {type(mols)}")

        if not self._is_open:
            self.open(fmode="w")
            logger.debug(f"Ready for writing PDB file '{self._fname}' ...")
        if not self._is_wmode:
            err_msg = f"Oops! Wrong mode '{self._fmode}' for writing file '{self._fname}'"
            logger.error(err_msg)
            raise ValueError(err_msg)
        if self._fio is None:
            err_msg = f"_fio attribute is not defined for file '{self._fname}'"
            logger.error(err_msg)
            raise RuntimeError(err_msg)

        logger.info(
            f"Writing PDB file '{self._fname}' "
            f"from line # {self._lnum} ..."
        )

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

        ierr = 0
        nlines = 0
        natms = 0
        resid = 0
        is_fin = False
        for m in range(imols):
            # matms = len(mols[m][0])  # mnatm[m] - number of atoms per molecule of type m
            nmols = len(
                mols[m]
            )  # int(len(atms[m]) / matms) - number of molecules of type / in set m
            for k in range(nmols):
                resnm = mols[m][
                    k
                ].name  # molnm[m] - name of molecules of type m / in set m
                resid += 1
                if resid == 1:
                    logger.debug(
                        f"Writing molecule '{str(resid)+resnm}' into PDB file "
                        f"'{self._fname}' ..."
                    )
                    if isinstance(rems, list):
                        if len(rems) > 0:
                            self._fio.write("HEADER    " + rems[0] + "\n")
                            st = " "
                            ns = 1
                            for rem in rems[1:]:
                                self._fio.write("TITLE    " + st + rem + "\n")
                                ns += 1
                                st = str(ns) + " "
                            nlines += len(rems)
                    elif isinstance(rems, str):
                        self._fio.write("HEADER    " + rems + "\n")
                        nlines += 1

                    odims = dims[:]
                    if isinstance(odims, Vec3) or isinstance(odims, list) or isinstance(odims, np.ndarray):
                        self._fio.write('CRYST1')
                        for i in range(3):
                            odims[i] *= lenscale
                        if len(odims) == 3:
                            self._fio.write('{:>9.3f}{:>9.3f}{:>9.3f}'.format(*odims)) # + "\n")
                            self._fio.write("  90.00  90.00  90.00 P 1           1\n")
                        elif len(odims) == 6:
                            self._fio.write('{:>9.3f}{:>9.3f}{:>9.3f}'.format(*odims[:3]))
                            self._fio.write('{:>7.2f}{:>7.2f}{:>7.2f}'.format(*odims[3:6]))
                            self._fio.write(" P 1           1\n")
                        elif len(odims) > 6:
                            self._fio.write('{:>9.3f}{:>9.3f}{:>9.3f}'.format(*odims[:3]))
                            self._fio.write('{:>7.2f}{:>7.2f}{:>7.2f}'.format(*odims[3:6]))
                            lend = ' '.join(map(str, odims[6:]))
                            self._fio.write(lend + "\n")
                            #print(f"CRYST for {odims} : lend = {lend}")
                        nlines += 1
                    rems = None
                elif (resid < 10 or (resid < 100 and resid % 10 == 0) or
                     (resid < 1000 and resid % 100 == 0) or
                     (resid < 10000 and resid % 1000 == 0) or
                     (resid < 100000 and resid % 10000 == 0) or
                     (resid % 100000 == 0) or resid == mmols):
                     logger.debug(f"Appending molecule '{str(resid)+resnm}' "
                                  f"to file '" + self._fname + "' ...")

                matms = len(
                    mols[m][k]
                )  # mnatm[m] - number of atoms in molecule

                for i in range(matms):
                    nlines += 1
                    natms += 1
                    # iprn = natms % 100000
                    atom = mols[m][k][i]
                    avec = mols[m][k][i].rvec * lenscale
                    # round tiny negative coordinates up to zero and avoid printing -0.0
                    rvec = [0.0 if abs(rv) < TINY else round(rv, 3) for rv in avec]
                    # for writing, writer doesn't write at "PROT" level but at original atom/res level
                    out_resnm = getattr(atom, "resname", resnm)
                    out_resid = getattr(atom, "resid", resid)

                    line = "ATOM  " + '{:>5}{:>5}'.format((natms % 100000),
                           mols[m][k][i].name) + \
                        '{:>5} {:>4}'.format(out_resnm, (out_resid % 100000)) + \
                        ''.join('{:>12.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
                    #" " + '{:>5}{:>4}'.format(resnm, resid) + ''.join('{:>12.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
                    self._fio.write(line + "\n")

                    # logger.debug("File '"+self._fname+"' : successfully written n_lines = "+str(nlines)+ \
                    #      " : n_mols = " + str(resid) + " & n_atms = "+str(natms)+" / "+str(nout))

        if ierr == 0: #and is_fin:
            logger.info(f"File '{self._fname}' successfully written: lines = {nlines} : "
                        f"n_mols = {resid} & n_atms = {natms} / {nout}")
        self.close()
        return (ierr == 0)
    # end of writeOutMols()

    def close(self):
        super(pdbFile, self).close()
        #self._lfrm = 0
        self._lnum = 0
        self._remark = ""

    def __del__(self):
        # super(ioFile, self).__del__()
        self.close()


# end of Class pdbFile
