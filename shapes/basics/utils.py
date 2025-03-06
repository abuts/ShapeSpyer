import logging
from typing import List

import numpy as np
from numpy.typing import ArrayLike

from shapes.basics.defaults import SDLM, SDLP, SGRO, SPDB, SXYZ, ShapeOrigin
from shapes.basics.options import (
    InputOptions,
    MoleculeOptions,
    OutputOptions,
    ShapeOptions,
)
from shapes.ioports import ioconfig, iogro, iopdb
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

logger = logging.getLogger("__main__")


def write_output(
    input_options: InputOptions,
    output_options: OutputOptions,
    molecule_options: MoleculeOptions,
    rems_add: str,
    dfout: str,
    cbox: ArrayLike,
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


def move_structure(
    shape_options: ShapeOptions,
    molsys: MolecularSystem,
    shift: Vec3,
    rcob: Vec3,
    rcom: Vec3,
    rcog: Vec3,
    obox: ArrayLike,
    cbox: ArrayLike,
) -> None:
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
    logger.info(f"MolSys *PBC* Rcom = {molsys.getRcomPBC(cbox)}")
    logger.info(f"MolSys *PBC* Rcog = {molsys.getRcogPBC(cbox)}")

    logger.info(f"MolSys final Rcob = {rcob+obox}")
    logger.info(f"MolSys final Rcom = {rcom+obox}")
    logger.info(f"MolSys final Rcog = {rcog+obox}\n")
