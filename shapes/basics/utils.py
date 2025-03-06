import logging
from typing import List

import numpy as np
from numpy.typing import ArrayLike

from shapes.basics.defaults import SDLM, SDLP, SGRO, SPDB, SXYZ
from shapes.basics.options import InputOptions, MoleculeOptions, OutputOptions
from shapes.ioports import ioconfig, iogro, iopdb
from shapes.stage.protomoleculeset import MoleculeSet

logger = logging.getLogger("__main__")


def write_output(
    input_options: InputOptions,
    output_options: OutputOptions,
    molecule_options: MoleculeOptions,
    rems_add: str,
    dfout: str,
    cbox: ArrayLike,
    mols_out: List[MoleculeSet],
):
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
        rems = (
            "PDB coords for molecule set "
            + molecule_options.setname[:-1]
            + rems_add
        )
        fpdb = iopdb.pdbFile(dfout, "w")
        fpdb.writeOutMols(rems, cbox, mols_out)
    elif (
        output_options.file[:6] == "CONFIG"
        or output_options.file[-4:] == SDLP
        or output_options.file[-4:] == SDLM
    ):
        rem = (
            "CONFIG coords for molecule set "
            + molecule_options.setname[:-1]
            + rems_add
        )
        fconfw = ioconfig.CONFIGFile(dfout, "w")
        fconfw.writeOutMols(rem, cbox, mols_out)
    else:
        raise RuntimeError(
            f"Unrecognised output format: '{output_options.file}' [no extension => DL_POLY/DL_MESO CONFIG]\n"
        )
