"""
.. module:: input
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction class for reading in input options and arguments in YAML format (for shape.py)

.. moduleauthor:: MSc Mariam Demir <mariam.demir[@]stfc.ac.uk>

The module contains class InputParser(object)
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
#  Contrib: MSc Mariam Demir (c) Oct - Dec 2023  #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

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
# TODO: insightful, especially lengthy, comments must be prefixed by developer's initials as follows:
# AB: TODO - reading the box/cell specs from a separate file?

import argparse
import logging
import os
import re
from typing import List, Union

from shapes.basics.defaults import (
    CONFIG_BASE,
    OUTPUT_EXTENTIONS,
    SDLM,
    SDLP,
    Defaults,
    Fill,
    ShapeName,
    ShapeOrigin,
)
from shapes.basics.help import beauty, help
from shapes.basics.options import (
    Options,
    OptionsSerDes,
    ShapeType,
)

logger = logging.getLogger("__main__")


class InputParser(object):
    """
    Class **InputParser()** - parses and stores the input (arguments and flags) from CLI or Yaml file
    """

    @staticmethod
    # def list_of_strings(arg: str) -> List[str]:
    #     split = re.sub(r"[\[\]\(\)]", "", arg.strip()).split(",")
    #     return [var.strip() for var in split]
    def list_of_strings(arg: str) -> list[str] or None:
        # from re import sub as re_sub
        split = re.sub(r"[\[\]\(\)]", "", arg.strip()).split(",")
        value = None
        if len(split) > 0:
            value = [var.strip() for var in split]
        elif isinstance(arg, str):
            value = [arg]
        return value

    @classmethod
    def list_of_ints(cls, arg: str) -> List[int]:
        return [int(x) for x in cls.list_of_strings(arg)]

    @classmethod
    def list_of_abs_ints(cls, arg: str) -> List[int]:
        return [abs(int(x)) for x in cls.list_of_strings(arg)]

    @classmethod
    def list_of_floats(cls, arg: str) -> List[float]:
        return [float(x) for x in cls.list_of_strings(arg)]

    @classmethod
    def list_of_list_of_floats(cls, arg: str) -> List[List[float]]:
        arg = arg.strip()
        if ":" in arg:
            flist = arg.split(":")
        elif "][" in arg:
            flist = arg.split("][")
        else:
            flist = [arg]

        top_list: List[List[float]] = [
            cls.list_of_floats(inner) for inner in flist
        ]

        return top_list

    @staticmethod
    def _make_parser(argv: List[str]) -> argparse.ArgumentParser:
        sname = os.path.basename(argv[0])

        if len(argv) - 1 < 1:
            # AB: print help page if no arguments are given
            argv.append('-h')
        #     raise ValueError("At least one option is expected!\n")

        hlp = help()
        tb = beauty()

        if argv[1] in ("-h", "--help"):
            hlp.header()

        parser = argparse.ArgumentParser(
            prog=sname,
            usage=tb.BOLD
            + sname
            + " -i <INP> -o <OUT> -s <SHAPE> [options]"
            + tb.END,
            description=None,
            epilog="End of help (nothing done)",
        )

        parser.add_argument("sname")
        parser.add_argument("-y", "--yaml", help=hlp.YAML)
        parser.add_argument(
            "-v", "--verbose", action="store_true", help=hlp.VERBOSE
        )
        parser.add_argument("-d", "--dio", metavar="IODIR", help=hlp.DIRIO)
        parser.add_argument("-b", "--box", metavar="IBOX", help=hlp.BOXINP)
        parser.add_argument("-i", "--inp", metavar="IFILE", help=hlp.FINAME)
        parser.add_argument("-o", "--out", metavar="ONAME", help=hlp.FONAME)
        parser.add_argument("-x", "--xout", metavar="OEXT", help=hlp.FOEXT)
        parser.add_argument("-s", "--shape", help=hlp.SHAPE)
        parser.add_argument("-f", "--fill", help=hlp.FILL)
        parser.add_argument("-l", "--lring", help=hlp.LRING)
        parser.add_argument("-t", "--turns", help=hlp.TURNS)
        parser.add_argument("-n", "--nmols", help=hlp.NMOLS)
        parser.add_argument("--layers", help=hlp.LAYERS)
        parser.add_argument("--nside", help=hlp.NSIDE)
        parser.add_argument("--zsep", help=hlp.ZSEP)
        parser.add_argument("-m", "--molids", help=hlp.MOLIDS)
        parser.add_argument("-r", "--rnames", help=hlp.RNAMES)
        parser.add_argument("--dnames", help=hlp.DNAMES)
        parser.add_argument("-c", "--cavr", help=hlp.CAVR)
        parser.add_argument("--dmin", help=hlp.DMIN)
        parser.add_argument("--ldpd", help=hlp.LDPD)
        parser.add_argument("--origin", help=hlp.ORIGIN)
        parser.add_argument("--offset", help=hlp.OFFSET)
        parser.add_argument("--alpha", help=hlp.ALPHA)
        parser.add_argument("--theta", help=hlp.THETA)
        parser.add_argument("--sbuff", help=hlp.SBUFF)
        parser.add_argument("--fxz", action="store_true", help=hlp.FLATTEN)
        parser.add_argument("--rev", action="store_true", help=hlp.REVERSE)
        parser.add_argument("--alignz", action="store_true", help=hlp.ALIGNZ)
        parser.add_argument("--frc", help=hlp.FRC)
        parser.add_argument("--mint", help=hlp.MINT)
        parser.add_argument("--mext", help=hlp.MEXT)
        parser.add_argument("--nl", help=hlp.NL)
        parser.add_argument("--nx", help=hlp.NX)
        parser.add_argument("--ny", help=hlp.NY)
        parser.add_argument("--nz", help=hlp.NZ)

        # parser.add_argument("--shift", type=str, default="",
        #                     help=hlp.OFFSET) #"initial azimuth for each molecule in degrees {0.0*}")

        # AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
        # parser.add_argument("--tstep", type=int, default=1,
        #                    help=hlp.TSTEP) #"number of 'steps' (open rings) per 'turn' in a 'rod' or a pitched 'band' {1*}")

        return parser

    def parseCLI(
        self, argv: List[str], options: Union[Options, None] = None
    ) -> Options:
        """
        Takes a set of command-line arguments, and updates the options dictionary
        with parameters accordingly (see ``self._options``).

        :param argv: a list of user-specified command-line arguments (ref ``shape.py --help``)
        :return: None
        """
        parser = self._make_parser(argv)
        args = parser.parse_args(argv)

        if args.verbose:
            logger.setLevel(logging.DEBUG)
            logger.info("Verbose mode is ON")
        else:
            logger.setLevel(logging.WARNING)
            logger.info("Verbose mode is OFF")

        if args.yaml:
            return OptionsSerDes.read_validated_yaml(args.yaml.strip())

        if options is None:
            options = Options()

        if args.dio:
            if args.dio.count(",") > 1:
                logger.warning(
                    "More than two IO directory names given - only two are"
                    " taken, the rest is ignored!"
                )

            dio = self.list_of_strings(args.dio)[:2]
            if not dio:
                raise ValueError("No valid values in IO directory names")

            options.input.path = dio[0]
            options.output.path = options.input.path
            if len(dio) > 1:
                options.output.path = dio[1]

            logger.debug(
                f"Got inp_path = '{options.input.path}'; out_path = '{options.output.path}'"
            )

        if args.box:
            raise NotImplementedError(
                "Box attribute of InputOptions is not used anywhere"
            )
            options.shape.inpbox = True
            options.input.box = args.box.strip()

        if args.inp:
            options.input.file = args.inp.strip()

        if args.out:
            fout = args.out.strip()
            if fout[:6] == CONFIG_BASE:
                # MS: user provided CONFIG as (full) file name for DL_POLY/DL_MESO
                logger.info(
                    f"User-provided output file name '{fout}' => "
                    "DL_POLY/DL_MESO format"
                )

                if fout[-4:] == SDLP or fout[-4:] == SDLM:
                    options.output.file = fout
                else:
                    options.output.base = fout
                options.output.must_add_suffixes = False

            elif len(fout) > 4 and fout[-4:] in OUTPUT_EXTENTIONS:
                # # AB: user provided the full file name

                options.output.file = fout
                options.output.must_add_suffixes = False
            else:
                # AB: user provided the file name base (make sure the '-x/--xout' is not used)
                options.output.base = fout  # OutBase + OutExt = OutFile
                options.output.must_add_suffixes = True
                logger.debug(
                    f"User-provided output file name base "
                    f"'{fout}' (given separately)"
                )

        if args.xout:
            options.output.ext = args.xout.strip().lower()
            options.output.must_add_suffixes = True

        if args.shape:
            options.shape.type = ShapeType(args.shape.rstrip())

        if args.fill:
            try:
                options.shape.fill = Fill[args.fill.rstrip().upper()]
            except KeyError:
                logger.warning(
                    "Unknown input value for '-f/--fill' "
                    "(shape filling algo) - using default"
                )

        if args.turns:
            options.shape.turns = int(args.turns.strip())

        if args.molids:
            options.molecule.ids = self.list_of_abs_ints(args.molids)

        if args.rnames:
            options.molecule.names = self.list_of_strings(args.rnames)

        if args.dnames:
            options.shape.density_names = self.list_of_strings(args.dnames)

        if args.cavr:
            options.shape.cavr = self.list_of_floats(args.cavr)

        if args.dmin:
            options.shape.dmin = self.list_of_floats(args.dmin)
            # options.shape.dmin = float(args.dmin)

        if args.lring:
            options.shape.lring = int(args.lring.strip())

        if args.nmols:
            options.shape.nmols = int(args.nmols.strip())

        if args.nside:
            options.membrane.nside = abs(int(args.nside))

        if args.zsep:
            options.membrane.zsep = abs(float(args.zsep))

        if args.layers:
            options.shape.layers = self.list_of_floats(args.layers)

        if args.ldpd:
            options.shape.ldpd = float(args.ldpd)

        if args.origin:
            value = args.origin.strip()

            try:
                options.shape.origin = ShapeOrigin[value.upper()]
            except KeyError:
                logger.warning(
                    f"Unknown input value ('{value}') for '--origin' (algo for "
                    f"the structure origin) - using default: '{Defaults.Shape.ORIGIN}' ..."
                )

        if args.offset:
            options.shape.offset = self.list_of_floats(args.offset)
            logger.debug(
                f"Read-in offset = {args.offset} ({options.shape.offset})"
            )

        if args.alpha:
            options.angle.alpha = float(args.alpha.strip())

        if args.theta:
            options.angle.theta = float(args.theta.strip())

        if args.sbuff:
            options.shape.slv_buff = float(args.sbuff.strip())

        if args.fxz:
            options.flag.fxz = args.fxz

        if args.alignz:
            options.flag.alignz = args.alignz

        if args.rev:
            options.flag.rev = args.rev

        if args.frc:
            options.molecule.fracs = self.list_of_list_of_floats(args.frc)
            logger.info(f"Species' fractions = {options.molecule.fracs}")

        if args.mint:
            options.molecule.mint = self.list_of_abs_ints(args.mint)

        if args.mext:
            options.molecule.mext = self.list_of_abs_ints(args.mext)

        if args.nl:
            nlatt = abs(args.nl.strip())
            options.lattice.nlatx = nlatt
            options.lattice.nlaty = nlatt
            options.lattice.nlatz = nlatt
            logger.warning(f"Nlatt ('{args.nl}') overrides options nx, ny, nz")

        if args.nx and not args.nl:
            options.lattice.nlatx = abs(args.nx.strip())

        if args.ny and not args.nl:
            options.lattice.nlaty = abs(args.ny.strip())

        if args.nz and not args.nl:
            options.lattice.nlatz = abs(args.nz.strip())

        logger.debug(f"(parse_args):\n{args}\n")

        # ARGUMENTS & HELP - END

        if (
            options.shape.type.name is ShapeName.BALL
            and options.shape.fill is not Fill.RINGS0
        ):
            if options.shape.fill is Fill.RINGS:
                logger.debug(
                    f"Will generate 'ball' with {options.shape.lring} "
                    "molecules projected on 'equator' ring - "
                    f"option '--fill=rings' (second variant) ..."
                )
            else:
                logger.debug(
                    f"Will generate 'ball' of {options.shape.nmols} molecules "
                    "covering its surface uniformly - option '--fill=fibo' "
                    "(Fibonacci spiral) ..."
                )
            if options.shape.cavr < 0.5:
                logger.debug(
                    f"Generating a 'ball' of radius Rmin = {options.shape.cavr} "
                    f" < 0.5 nm ..."
                )

        return options
