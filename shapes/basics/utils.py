import logging
from typing import List, Union

import numpy as np
from numpy.typing import NDArray

from shapes.basics.defaults import SDLM, SDLP, SGRO, SPDB, SXYZ, ShapeOrigin
from shapes.basics.globals import TINY
from shapes.basics.options import Options
from shapes.designs.protoshape import Ring
from shapes.ioports import ioconfig, iogro, iopdb
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")

def order_species(options: Options, mols_in: List[MoleculeSet]):
##### - Ordering species - START
    # AB: making sure the order of species is as specified in the input
    slen = -1
    if options.output.ext == SPDB: 
        slen = 4

    mols_inp = []
    for i in range(len(options.molecule.names)):
        for j in range(len(mols_in)):
            if slen == 4:
                if (options.molecule.names[i])[:slen] == (mols_in[j][0].getName())[:slen]:
                    mols_inp.append(mols_in[j])
                    mols_inp[-1].indx = i
                    break
            elif options.molecule.names[i] == mols_in[j][0].getName():
                mols_inp.append(mols_in[j])
                mols_inp[-1].indx = i
                break
    if len(mols_in) != len(mols_inp):
        raise RuntimeError(
            "\n Numbers of read-in and expected distinct molecules (species) differ"
        )

    logger.debug(f"Read-in {mols_in}")

    mols_in = mols_inp
##### - Ordering species - DONE

    logger.debug(f"Ordered {mols_inp}")

    if len(mols_in) > 0:
        logger.info(
            f"Read-in M_mols = {len(mols_in)}, "
            f"Mol_Names = {[mol.name for mol in mols_in[:]]}, "
            f"N_mols = {[len(molset) for molset in mols_in]}, "
            f"N_atms = {[len(molset[0]) for molset in mols_in]}, "
            f"M_atms = {sum(len(mols) for molset in mols_in for mols in molset)}\n"
        )


def backbone_director(options: Options, mols_in: List[MoleculeSet]):
    # AB: check for the (back-)bone specs (mint/mext) and reset if needed
    isreset_mint = False
    if len(options.molecule.mint) < len(mols_in):
        logger.warning(f"The number of mint indices {len(options.molecule.mint)} "
                f"< {len(mols_in)} (number of species read in) - resetting ...")
        options.molecule.mint = []
        isreset_mint = True
    isreset_mext = False
    if len(options.molecule.mext) < len(mols_in):
        logger.warning(f"The number of mext indices {len(options.molecule.mext)} "
                f"< {len(mols_in)} (number of species read in) - resetting ...")
        options.molecule.mext = []
        isreset_mext = True
    if options.shape.shape.is_backboned: 
        # AB: figure out the (back-)bone vectors for all species where needed
        for m in range(len(mols_in)):
            # AB: assuming atom indexing starts from 'head-group'
            # AB: take the first (usually 'heavy') atom as (back-)bone 'head'
            mbeg = 0
            mend = mols_in[m][0].nitems - 1
            if isreset_mext:
                # AB: alternative 'defaults'
                # if mols_in[m][0].name == 'SDS':
                #     mbeg = 5  # the first C(H2) on SDS
                # elif mols_in[m][0].name in {'CTA', 'DTA'}:
                #     mbeg = 13  # the first C(H2) on CTAB(s)
                # elif ...
                if mols_in[m][0].name in options.molecule.names:
                    for ia in range(mols_in[m][0].nitems):
                        if mols_in[m][0][ia].name[0:1] in ['S', 'N', 'C']:
                            mbeg = ia
                            break
                options.molecule.mext.append(mbeg)
            else:
                mbeg = options.molecule.mext[m]
            # MS: if using full atom model of known molecules, can immediately identify last
            #     'heavy' atom in (back)-bone - otherwise (especially for CG representations)
            #     need to scan through particles (backwards) to find last one with a 'heavy' atom
            if isreset_mint:
                mlen = len(mols_in[m][0])
                if mols_in[m][0].name == 'SDS' and mlen == 42:
                    mend = 38 # terminal C(H3) on SDS
                elif mols_in[m][0].name == 'CTA' and mlen == 44:
                    mend = 40  # terminal C(H3) on C(10)TAB
                elif mols_in[m][0].name == 'DTA' and mlen == 50:
                    mend = 46  # terminal C(H3) on C(12)TAB=DTAB
                elif mols_in[m][0].name in options.molecule.names:
                    for ia in range(mols_in[m][0].nitems):
                        if mols_in[m][0][mend - ia].name[0:1] in ['C', 'N', 'S']:
                            mend -= ia
                            break
                options.molecule.mint.append(mend)
            else:
                mend = options.molecule.mint[m]

            isBackOrder = options.shape.rev
            if mend < mbeg:
                isBackOrder = not isBackOrder
                mend = options.molecule.mext[m]
                mbeg = options.molecule.mint[m]

            for n in range(len(mols_in[m])):
                mols_in[m][n].setBoneBeg(mbeg)
                mols_in[m][n].setBoneEnd(mend)
                mols_in[m][n].setBoneOrder(isBackOrder)


        mpick = options.molecule.npick - 1
        if options.shape.random:
            mpick = -mpick
        logger.info(
            f"Setting molecule 'bone' indices: {options.molecule.mint} ... {options.molecule.mext} ->  "
            f"{str([mol.getBoneInt() for mols in mols_in for mol in mols])} ... "
            f"{str([mol.getBoneExt() for mols in mols_in for mol in mols])} & "
            f"({options.molecule.npick} / {mpick})\n")

class ShapeGenerator:
    def generate(self, options: Options, mols_in: List[MoleculeSet], mols_out: List[MoleculeSet], rmin: float, ovec: Union[Vec3, None] = None) -> None:
        """Changes the state of mols_out
        """
        if ovec is None:
            ovec = Vec3()

        if options.shape.shape.is_ring:
            ring = Ring(rint=rmin, dmin=options.shape.dmin, ovec=ovec,
                    mols_inp=mols_in, mols_out=mols_out)
            
            ring.makeNew(
                alpha=options.shape.alpha,
                theta=options.shape.theta,
                nmols=options.shape.lring,
                frcs=options.molecule.norm_fracs,
                is_flatxz=options.shape.fxz,
                is_invert=options.shape.rev
            )

            logger.info(f"\nTotal number of molecules = {sum(len(mols) for mols in mols_out)}\n") ###
            logger.info(f"Molecule distribution = {[len(mols) for mols in mols_out]}\n")
        else:
            logger.warning(f"The shape {options.shape.shape} is unknown to the generator")



class StructurePlacer:
    def __init__(
        self,
        mols_out,
        gbox,
        options: Options,
        rlen: float = 1.0,
        sname: str = "mols_out",
        stype: str = "output",
    ):
        self.rlen = rlen
        self.options = options

        molsys = MolecularSystem(
            sname=sname, stype=stype, molsets=mols_out, vbox=gbox
        )

        mtot = molsys.getMass()
        isElemMass = molsys.setMassElems()
        if not isElemMass:
            logger.warning(
                f"\nMolSys failed to reset mass (a.u.) of all "
                f"{int(mtot)} atoms -> {molsys.getMass()} "
                f"(isMassElems = {molsys.isMassElems})"
            )
        else:
            logger.info(
                f"MolSys resetting mass (a.u.) of all "
                f"{int(mtot)} atoms -> {molsys.getMass()} "
                f"(isMassElems = {molsys.isMassElems})"
            )

        self.molsys = molsys

    def place(self) -> None:
        # AB: Rescale to nm and get Rcom & Rcog for the entire molecular system
        if self.options.input.smiles:
            # MS: convert angstroms used for SMILES creation to appropriate lengthscale for
            #     required output file - nm for GRO files, DPD lengthscales for DL_MESO CONFIG
            #     (lenscale will retain angstroms for xyz, PDB and DL_POLY CONFIG)
            if self.options.output.file[-4:] == SGRO:
                rcom, rcog = self.molsys.getRvecsScaled(
                    rscale=0.1, isupdate=True
                )
            else:
                lenscale = self.options.shape.ldpd  # defaults to 0.1 (nm)
                self.rlen = 1.0 / lenscale
                rcom, rcog = self.molsys.getRvecsScaled(
                    rscale=0.1 * self.rlen, isupdate=True
                )
        elif self.options.output.file[-4:] != SGRO:
            # MS: if not using GRO file as output, convert nm to angstroms
            #     (xyz, PDB, DL_POLY CONFIG) or DPD lengthscales (DL_MESO CONFIG)
            lenscale = self.options.shape.ldpd
            self.rlen = 1.0 / lenscale
            rcom, rcog = self.molsys.getRvecsScaled(
                rscale=self.rlen, isupdate=True
            )
        else:
            # MS: if using GRO file as output, retain nm as lengthscale
            #     but still calculate Rcom and Rcog for entire system
            # rcom = molsys.items[0].getRcom(isupdate=True)
            # rcog = molsys.items[0].getRcog(isupdate=True)
            # print(f"\n{sname}::main(): MolSys initial Rcom[0] = {rcom}")
            # print(f"{sname}::main(): MolSys initial Rcog[0] = {rcog}")
            # if len(molsys) > 1:
            #     rcom = molsys.items[1].getRcom(isupdate=True)
            #     rcog = molsys.items[1].getRcog(isupdate=True)
            #     print(f"\n{sname}::main(): MolSys initial Rcom[1] = {rcom}")
            #     print(f"{sname}::main(): MolSys initial Rcog[1] = {rcog}")
            rcom, rcog = self.molsys.getRvecs(isupdate=True)

        # MS: all distances and box sizes from this point onwards using and reporting
        # in correct units for output file
        logger.info(f"\nMolSys initial Rcom = {rcom}")
        logger.info(f"MolSys initial Rcog = {rcog}")

        self._move_structure(rcom, rcog)

    def _move_structure(self, rcom, rcog) -> None:
        # AB: center the system at the origin and apply solvation buffer
        bmin, bmax = self.molsys.getDims()

        cbox = np.array(bmax) - np.array(bmin)
        logger.debug(f"MolSys cbox before solvbuffer = {cbox}\n")

        borg = (np.array(bmax) + np.array(bmin)) * 0.5
        rcob = Vec3(*borg)

        # AB: allow for shape_options.abs_slv_buff=0.0 (exactly)
        sbuf = self.options.shape.abs_slv_buff  # abs(shape_options.slv_buff)
        if sbuf > 0.00001:
            if self.options.shape.shape.is_bilayer:
                cbox[2] += sbuf * self.rlen
            else:
                cbox += np.array([sbuf, sbuf, sbuf]) * self.rlen

            if self.options.shape.slv_buff < -TINY:
                # AB: set box size(s) to max (only if max differs < 1%)
                maxb = max(cbox)
                maxr = 1.01
                if maxb / cbox[0] < maxr:
                    cbox[0] = maxb
                if maxb / cbox[1] < maxr:
                    cbox[1] = maxb
                if maxb / cbox[2] < maxr:
                    cbox[2] = maxb
        logger.debug(f"MolSys cbox after solvbuffer = {cbox}\n")

        hbox = cbox * 0.5
        obox = hbox  # set to [0.,0.,0.] in non-Gromacs cases
        if self.rlen > 1.0:
            obox = np.array([0.0] * 3)

        if len(self.options.shape.offset) == 3:
            rvoff = self.options.shape.offset
            if abs(rvoff[0]) + abs(rvoff[1]) + abs(rvoff[2]) < TINY:
                shift = -Vec3(*obox)
            else:
                shift = Vec3(*rvoff)
            # print(f"\n{sname}::main(): MolSys will move structure "
            #       f"by offset {np.array(shift)} ...")
        else:
            shift = Vec3()

        logger.debug(
            f"MolSys rcob = {list(rcob)}\n"
            f"MolSys hbox = {hbox}\n"
            f"MolSys orig = {obox} + {list(shift)}"
        )

        # AB: just a test
        rcom_pbc, rcog_pbc = self.molsys.getRvecs(
            isupdate=True, box=cbox, isMolPBC=True
        )
        logger.info(f"\nMolSys *PBC* Rcom = {rcom_pbc}")
        logger.info(f"MolSys *PBC* Rcog = {rcog_pbc}")

        if self.options.shape.origin is ShapeOrigin.COB:
            self.molsys.moveBy(shift - rcob)
            logger.info(
                f"MolSys placing bounding box at {np.array(shift+obox)} ..."
            )
            rcom += shift - rcob
            rcog += shift - rcob
        elif self.options.shape.origin is ShapeOrigin.COG:
            self.molsys.moveBy(shift - rcog)
            logger.info(
                f"MolSys placing structure COG at {np.array(shift+obox)} ..."
            )
            rcob += shift - rcog
            rcom += shift - rcog
        elif self.options.shape.origin is ShapeOrigin.COM:
            self.molsys.moveBy(shift - rcom)
            logger.info(
                f"MolSys placing structure COM at {np.array(shift+obox)} ..."
            )
            rcob += shift - rcom
            rcog += shift - rcom

        rcom, rcog = self.molsys.getRvecs(
            isupdate=True, box=cbox, isMolPBC=True
        )

        # AB: just a test
        logger.debug(f"MolSys *PBC* Rcom = {self.molsys.getRcomPBC(cbox)}")
        logger.debug(f"MolSys *PBC* Rcog = {self.molsys.getRcogPBC(cbox)}")

        logger.debug(f"MolSys final Rcob = {rcob+obox}")
        logger.debug(f"MolSys final Rcom = {rcom+obox}")
        logger.debug(f"MolSys final Rcog = {rcog+obox}\n")

        self.cbox = cbox


class WriterHandler:
    def __init__(self, options: Options, dfout: str, rems_add: str = "") -> None:
        self.options = options
        self.dfout = dfout
        self.rems_add = rems_add
        
    def _set_writer(self):
        if self.options.output.file[-4:] == SGRO:
            pre_rem = "GRO"
            self.writer = iogro.groFile(self.dfout, "w")
        elif self.options.output.file[-4:] == SXYZ:
            logger.info(
                f"GRO input '{self.options.input.file}' => XYZ output '{self.options.output.file}'\n"
            )
            raise NotImplementedError(f"{SXYZ} file is not written")
        elif self.options.output.file[-4:] == SPDB:
            pre_rem = "PDB"
            self.writer = iopdb.pdbFile(self.dfout, "w")
        elif (
            self.options.output.file[:6] == "CONFIG"
            or self.options.output.file[-4:] == SDLP
            or self.options.output.file[-4:] == SDLM
        ):
            pre_rem = "CONFIG"
            self.writer = ioconfig.CONFIGFile(self.dfout, "w")
        else:
            raise RuntimeError(
                f"Unrecognised output format: '{self.options.output.file}' [no extension => DL_POLY/DL_MESO CONFIG]\n"
            )

        self.rem = f"{pre_rem} coords for molecule set {self.options.molecule.setname[:-1]}{self.rems_add}"

    def write_output(  # TODO add to 632-641
        self,
        cbox: NDArray,
        mols_out: List[MoleculeSet],
    ) -> None:
        self._set_writer()
        self.writer.writeOutMols(self.rem, cbox, mols_out)
