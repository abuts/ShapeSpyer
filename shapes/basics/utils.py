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
