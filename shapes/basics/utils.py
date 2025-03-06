import logging
from typing import List, Tuple

import numpy as np
from numpy.typing import NDArray

from shapes.basics.defaults import SDLM, SDLP, SGRO, SPDB, SXYZ, ShapeOrigin
from shapes.basics.options import (
    InputOptions,
    MoleculeOptions,
    OutputOptions,
    ShapeOptions,
)
from shapes.basics.globals import TINY
from shapes.ioports import ioconfig, iogro, iopdb
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")


def get_rcom_rcog(molsys: MolecularSystem, rlen: float, shape_options: ShapeOptions, input_options: InputOptions, output_options: OutputOptions) -> Tuple[Vec3, Vec3, float]:
    # AB: Rescale to nm and get Rcom & Rcog for the entire molecular system
    if input_options.smiles:
        # MS: convert angstroms used for SMILES creation to appropriate lengthscale for
        #     required output file - nm for GRO files, DPD lengthscales for DL_MESO CONFIG
        #     (lenscale will retain angstroms for xyz, PDB and DL_POLY CONFIG)
        if output_options.file[-4:]==SGRO:
            rcom, rcog = molsys.getRvecsScaled(rscale=0.1, isupdate=True)
        else:
            lenscale = shape_options.ldpd  # defaults to 0.1 (nm)
            rlen = 1.0/lenscale
            rcom, rcog = molsys.getRvecsScaled(rscale=0.1*rlen, isupdate=True)
    elif output_options.file[-4:] != SGRO:
        # MS: if not using GRO file as output, convert nm to angstroms
        #     (xyz, PDB, DL_POLY CONFIG) or DPD lengthscales (DL_MESO CONFIG)
        lenscale = shape_options.ldpd
        rlen = 1.0/lenscale
        rcom, rcog = molsys.getRvecsScaled(rscale=rlen, isupdate=True)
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
        rcom, rcog = molsys.getRvecs(isupdate=True)

    # MS: all distances and box sizes from this point onwards using and reporting
    # in correct units for output file
    logger.info(f"\nMolSys initial Rcom = {rcom}")
    logger.info(f"MolSys initial Rcog = {rcog}")

    return rcom, rcog, rlen


def move_structure(
    shape_options: ShapeOptions, 
    rlen: float,
    molsys: MolecularSystem,
    rcom: Vec3,
    rcog: Vec3,
) -> NDArray:
    # AB: center the system at the origin and apply solvation buffer
    bmin, bmax = molsys.getDims()

    cbox = np.array(bmax) - np.array(bmin)
    logger.debug(f"MolSys cbox before solvbuffer = {cbox}\n")

    borg = (np.array(bmax) + np.array(bmin))*0.5
    rcob = Vec3(*borg)

    # AB: allow for shape_options.abs_slv_buff=0.0 (exactly)
    sbuf = shape_options.abs_slv_buff  # abs(shape_options.slv_buff)
    if sbuf > 0.00001:
        if shape_options.shape.is_bilayer:
            cbox[2] += sbuf*rlen
        else:
            cbox += np.array([sbuf, sbuf, sbuf])*rlen

        if shape_options.slv_buff < -TINY:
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
    if rlen > 1.0 : 
        obox = np.array([0.0]*3)

    if len(shape_options.offset) == 3:
        rvoff = shape_options.offset
        if abs(rvoff[0])+abs(rvoff[1])+abs(rvoff[2]) < TINY:
            shift =-Vec3(*obox)
        else:
            shift = Vec3(*rvoff)
        # print(f"\n{sname}::main(): MolSys will move structure "
        #       f"by offset {np.array(shift)} ...")
    else:
        shift = Vec3()

    logger.debug(f"MolSys rcob = {list(rcob)}\n"
    f"MolSys hbox = {hbox}\n"
    f"MolSys orig = {obox} + {list(shift)}")

    # AB: just a test
    rcom_pbc, rcog_pbc = molsys.getRvecs(isupdate=True, box=cbox, isMolPBC=True)
    logger.info(f"\nMolSys *PBC* Rcom = {rcom_pbc}")
    logger.info(f"MolSys *PBC* Rcog = {rcog_pbc}")
    
    if shape_options.origin is ShapeOrigin.COB:
        molsys.moveBy(shift - rcob)
        logger.info(
            f"MolSys placing bounding box at {np.array(shift+obox)} ..."
        )
        rcom += shift - rcob
        rcog += shift - rcob
    elif shape_options.origin is ShapeOrigin.COG:
        molsys.moveBy(shift - rcog)
        logger.info(
            f"MolSys placing structure COG at {np.array(shift+obox)} ..."
        )
        rcob += shift - rcog
        rcom += shift - rcog
    elif shape_options.origin is ShapeOrigin.COM:
        molsys.moveBy(shift - rcom)
        logger.info(
            f"MolSys placing structure COM at {np.array(shift+obox)} ..."
        )
        rcob += shift - rcom
        rcog += shift - rcom

    rcom, rcog = molsys.getRvecs(isupdate=True, box=cbox, isMolPBC=True)

    # AB: output final PBC config
    # rems = "GRO coords for molecule set " + molecule_options.setname[:-1] + rems_add
    # fout = dfout
    # fout = fout.replace('.gro', '_pbc1.gro')
    # fgrow = iogro.groFile(fout, 'w')
    # fgrow.writeOutMols(rems, cbox, mols_out)

    # AB: just a test
    logger.debug(f"MolSys *PBC* Rcom = {molsys.getRcomPBC(cbox)}")
    logger.debug(f"MolSys *PBC* Rcog = {molsys.getRcogPBC(cbox)}")

    logger.debug(f"MolSys final Rcob = {rcob+obox}")
    logger.debug(f"MolSys final Rcom = {rcom+obox}")
    logger.debug(f"MolSys final Rcog = {rcog+obox}\n")

    return cbox


def write_output(
    input_options: InputOptions,
    output_options: OutputOptions,
    molecule_options: MoleculeOptions,
    rems_add: str,
    dfout: str,
    cbox: NDArray,
    mols_out: List[MoleculeSet],
) -> None:
    if output_options.file[-4:] == SGRO:
        # print(f"{sname}::main(): GRO input '"+finp+"' => GRO output '"+fout+"'\n")
        ###
        # AB: Shape generation and structure placement bits have been moved above!
        ###
        # AB: output the final structure
        # rems = rems_inp[0]
        rems = f"GRO coords for molecule set {molecule_options.setname[:-1]}{rems_add}"
        fgrow = iogro.groFile(dfout, "w")
        fgrow.writeOutMols(rems, cbox, mols_out)
        # print(f"\n{sname}::main(): Written output file '{dfout}' =?= '{output_options.file}' ...")

    elif output_options.file[-4:] == SXYZ:
        logger.info(
            f"GRO input '{input_options.file}' => XYZ output '{output_options.file}'\n"
        )
        raise NotImplementedError(f"{SXYZ} files is not written")
    elif output_options.file[-4:] == SPDB:
        rems = f"PDB coords for molecule set {molecule_options.setname[:-1]}{rems_add}"

        fpdb = iopdb.pdbFile(dfout, "w")
        fpdb.writeOutMols(rems, cbox, mols_out)
    elif (
        output_options.file[:6] == "CONFIG"
        or output_options.file[-4:] == SDLP
        or output_options.file[-4:] == SDLM
    ):
        rem = f"CONFIG coords for molecule set {molecule_options.setname[:-1]}{rems_add}"
        fconfw = ioconfig.CONFIGFile(dfout, "w")
        fconfw.writeOutMols(rem, cbox, mols_out)
    else:
        raise RuntimeError(
            f"Unrecognised output format: '{output_options.file}' [no extension => DL_POLY/DL_MESO CONFIG]\n"
        )
