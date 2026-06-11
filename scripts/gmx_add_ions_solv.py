#!/usr/bin/env python3

# This software is provided under The Modified BSD-3-Clause License (Consistent with
# Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root
# directory of the library!

###################################################
#                                                 #
#  Shapespyer - soft matter structure generator   #
#                                                 #
#  gmx-add-ions-solv: insert one ion species and  #
#  optionally solvate an initial configuration -  #
#  the Python twin of gmx-add-ions-solv.bsh,      #
#  a thin argparse over GromacsEngine primitives. #
#                                                 #
###################################################

"""`gmx-add-ions-solv` - insert ions / solvate, the granular GROMACS primitive CLI.

Mirrors `gmx-add-ions-solv.bsh`'s positional grammar verbatim:

    gmx-add-ions-solv <config_name (no .gro)> <ion_number> <ion_config> [solv]

with the ion given as an `ion_config` path. Built directly on the public
`GromacsEngine` primitives (`add_ions` / `normalize_ion_names` / `solvate` /
`normalize_solvent_names`) - the engine reads the result back and raises on a
short insertion instead of the bash's silent `-try` shortfall.
"""

import argparse
import sys

from shapes.ioports.iogro import groFile
from shapes.sim.gromacs import GromacsEngine

_SOLV_WORDS = {"solv", "solvate"}


def main(argv: list[str] = sys.argv) -> int:
    parser = argparse.ArgumentParser(
        prog="gmx-add-ions-solv",
        description="Insert one ion species and optionally solvate a .gro configuration.")
    parser.add_argument("config_name", help="initial configuration name (without the .gro extension)")
    parser.add_argument("ion_number", type=int, help="number of ions to insert")
    parser.add_argument("ion_config", help="single-ion template .gro (the -ci seed)")
    parser.add_argument("solv", nargs="?", default="",
                        help="'solv'/'solvate' to add solvent after the ions")

    args = parser.parse_args(argv[1:])

    engine = GromacsEngine()
    structure = f"{args.config_name}.gro"
    gro = structure

    if args.ion_number > 0:
        gro = engine.add_ions(structure, ion_config=args.ion_config, n_ions=args.ion_number)
        # data-driven name fix: the single-ion template's residue name (replaces the
        # bash's hardwired NAT/CLA/BRA sed rules)
        resname = next(iter(groFile(args.ion_config).molecule_counts))
        gro = engine.normalize_ion_names(gro, ions=[resname])

    if args.solv.lower() in _SOLV_WORDS:
        gro = engine.solvate(gro, solvent_box="spc216.gro")
        gro = engine.normalize_solvent_names(gro, model="TIP3")

    print(gro)
    return 0


if __name__ == "__main__":
    sys.exit(main())
