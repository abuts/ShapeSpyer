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
from pathlib import Path

from shapes.basics.utils import LogConfiguration
from shapes.ioports.iogro import groFile
from shapes.sim.gromacs import GromacsEngine

_SOLV_WORDS: set[str] = {"solv", "solvate"}


def main(argv: list[str] = sys.argv) -> int:
    """Insert one ion species and optionally solvate a ``.gro`` configuration.

    Parses the positional grammar of ``gmx-add-ions-solv.bsh`` and drives the
    corresponding `GromacsEngine` primitives: insert ``ion_number`` ions from the
    ``ion_config`` template, normalize their residue/atom names, and - when the
    optional ``solv`` directive is given - solvate with ``spc216.gro`` and
    rename the solvent to the TIP3 convention.

    Parameters
    ----------
    argv : list[str], optional
        Command-line arguments including the program name at index 0, by default
        `sys.argv`. The remaining positional arguments are
        ``<config_name (no .gro)> <ion_number> <ion_config> [solv]``.

    Returns
    -------
    int
        Process exit status: ``0`` on success, ``1`` when neither ions nor
        solvent can be added (template missing or ``ion_number == 0`` with no
        ``solv`` directive).
    """
    logger = LogConfiguration().logger

    parser = argparse.ArgumentParser(
        prog="gmx-add-ions-solv",
        description="Insert one ion species and optionally solvate a .gro configuration.",
    )
    parser.add_argument(
        "config_name", help="initial configuration name (without the .gro extension)"
    )
    parser.add_argument("ion_number", type=int, help="number of ions to insert")
    parser.add_argument("ion_config", help="single-ion template .gro (the -ci seed)")
    parser.add_argument(
        "solv", nargs="?", default="", help="'solv'/'solvate' to add solvent after the ions"
    )

    args = parser.parse_args(argv[1:])

    engine = GromacsEngine()

    gro_file_name = args.config_name
    gro_file: Path = Path(f"{gro_file_name}.gro")
    solvate = args.solv.lower() in _SOLV_WORDS

    if args.ion_number > 0 and not Path(args.ion_config).is_file():
        logger.error(f"Ion template '{args.ion_config}' not found - FULL STOP!")
        return 1

    if args.ion_number <= 0 and not solvate:
        logger.error(
            f"Requested number of ions = {args.ion_number} == 0 and no "
            f"solvation requested - FULL STOP!"
        )
        return 1

    if args.ion_number > 0:
        logger.info(
            f"Adding {args.ion_number} ions from template '{args.ion_config}' : "
            f"'{gro_file}' -> '{gro_file_name}-ions{args.ion_number}.gro'"
        )
        gro_file = engine.add_ions(gro_file, ion_config=args.ion_config, n_ions=args.ion_number)
        resname = next(iter(groFile(args.ion_config).molecule_counts))
        gro_file = engine.normalize_ion_names(gro_file, ions=[resname])

    if solvate:
        logger.info(
            f"Adding solvent from template 'spc216.gro' : '{gro_file}' -> "
            f"'{gro_file_name}-wspce.gro'"
        )
        gro_file = engine.solvate(gro_file, solvent_box="spc216.gro")
        gro_file = engine.normalize_solvent_names(gro_file, model="TIP3")

    logger.info(f"Final configuration written to '{gro_file}'")
    return 0


if __name__ == "__main__":
    sys.exit(main())
