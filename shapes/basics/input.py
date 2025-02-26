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
#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
#  Contrib: MSc Mariam Demir (c) Oct - Dec 2023  #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

__author__ = "Andrey Brukhno"
__version__ = "0.1.7 (Beta)"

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
import sys
from typing import List, Tuple

from shapes.basics.defaults import (
    CONFIG_BASE,
    OUTPUT_EXTENTIONS,
    Defaults,
    Fill,
    ShapeName,
    ShapeOrigin,
)
from shapes.basics.help import beauty, help
from shapes.basics.options import (
    InputOptions,
    MoleculeOptions,
    OptionsSerDes,
    OutputOptions,
    Shape,
    ShapeOptions,
)

logger = logging.getLogger(__name__)


class InputParser(object):
    """
    Class **InputParser()** - parses and stores the input (arguments and flags) from CLI or Yaml file
    """

    @staticmethod
    def list_of_strings(arg: str) -> List[str]:
        split = re.sub(r"[\[\]\(\)]", "", arg.strip()).split(",")
        return [var.strip() for var in split]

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

        top_list: List[List[float]] = []

        for inner_list in flist:
            top_list.append(cls.list_of_floats(inner_list))

        return top_list

    @staticmethod
    def _make_parser(argv: List[str]) -> argparse.Namespace:
        sname = os.path.basename(argv[0])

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

        return parser.parse_args(argv)

    def parseCLI(
        self, argv: List[str]
    ) -> Tuple[ShapeOptions, InputOptions, OutputOptions, MoleculeOptions]:
        """
        Takes a set of command-line arguments, and updates the options dictionary
        with the parameters accordingly (see ``self._options``).

        :param argv: a list of the user-specified command-line arguments (ref ``shape.py --help``)
        :return: None
        """
        args: argparse.Namespace = self._make_parser(argv)

        if args.verbose:
            logger.setLevel(logging.DEBUG)
            logger.info("Verbose mode is ON")
        else:
            logger.info("Verbose mode is OFF")

        if args.yaml:
            return OptionsSerDes.read_validated_yaml(args.yaml.strip())

        shape_options = ShapeOptions()
        input_options = InputOptions()
        output_options = OutputOptions()
        molecule_options = MoleculeOptions()

        if args.dio:
            if args.dio.count(",") > 1:
                logger.warning(
                    "More than two IO directory names given - only two are"
                    " taken, the rest is ignored!"
                )

            dio = self.list_of_strings(args.dio)[:2]
            if not dio:
                raise ValueError("No valid values in IO directory names")

            input_options.path = dio[0]
            output_options.path = dio[-1]

            logger.debug(
                f"Got inp_path = '{input_options.path}'; out_path = '{output_options.path}'"
            )

        if args.box:
            shape_options.inpbox = True
            input_options.box = args.box.strip()

        if args.inp:
            input_options.file = args.inp.strip()

        if args.out:
            fout = args.out.strip()
            if fout[:6] == CONFIG_BASE:
                # MS: user provided CONFIG as (full) file name for DL_POLY/DL_MESO
                output_options.file = fout
                output_options.is_base = False
            elif len(fout) > 4 and fout[-4:] in OUTPUT_EXTENTIONS:
                # AB: user provided the full file name
                output_options.file = fout
                output_options.is_base = False
            else:
                # AB: user provided the file name base (make sure the '-x/--xout' is not used)
                output_options.base = fout  # OutBase + OutExt = OutFile
                output_options.is_base = True

        if args.xout:
            output_options.ext = args.xout.strip().lower()
            output_options.is_base = True

        if args.shape:
            shape_options.shape = Shape(args.shape.rstrip())

        if args.fill:
            try:
                shape_options.fill = Fill[args.fill.rstrip().upper()]
            except KeyError:
                logger.warning(
                    "Unknown input value for '-f/--fill' "
                    "(shape filling algo) - using default"
                )

        if args.lring:
            shape_options.lring = int(args.lring.strip())

        if args.turns:
            shape_options.turns = int(args.turns.strip())

        if args.nmols:
            shape_options.nmols = int(args.nmols.strip())

        if args.layers:
            shape_options.layers = self.list_of_floats(args.layers)

        if args.nside:
            shape_options.nside = abs(int(args.nside))

        if args.zsep:
            shape_options.zsep = abs(float(args.zsep))

        if args.molids:
            molecule_options.molids = self.list_of_abs_ints(args.molids)

        if args.rnames:
            molecule_options.names = self.list_of_strings(args.rnames)

        if args.dnames:
            shape_options.density_names = self.list_of_strings(args.dnames)

        if args.cavr:
            shape_options.cavr = self.list_of_floats(args.cavr)

        if args.dmin:
            shape_options.dmin = float(args.dmin)

        if args.ldpd:
            shape_options.ldpd = float(args.ldpd)

        if args.origin:
            value = args.origin.strip()

            try:
                shape_options.origin = ShapeOrigin[value.upper()]
            except KeyError:
                print(
                    f"\n{self.__class__.__name__}.setShapeOrigin('{value}'): "
                    f"WARNING! Unknown input value for '--origin' (algo for the structure origin) "
                    f"- using default: '{Defaults.Shape.ORIGIN}' ..."
                )

        if args.offset:
            shape_options.offset = self.list_of_floats(args.offset)
            logger.debug(
                f"Read-in offset = {args.offset} ({shape_options.offset})"
            )

        if args.alpha:
            shape_options.alpha = float(args.alpha.strip())

        if args.theta:
            shape_options.theta = float(args.theta.strip())

        if args.sbuff:
            shape_options.slv_buff = float(args.sbuff.strip())

        if args.fxz:
            shape_options.fxz = args.fxz

        if args.alignz:
            shape_options.alignz = args.alignz

        if args.rev:
            shape_options.rev = args.rev

        if args.frc:
            shape_options.random = True
            molecule_options.fracs = self.list_of_list_of_floats(args.frc)
            logger.info(f"Species' fractions = {molecule_options.fracs}")

        if args.mint:
            molecule_options.mint = self.list_of_abs_ints(args.mint)

        if args.mext:
            molecule_options.mint = self.list_of_abs_ints(args.mext)

        if args.nl:
            shape_options.nlatt = abs(args.nl.strip())
            shape_options.nlatx = shape_options.nlatt
            shape_options.nlaty = shape_options.nlatt
            shape_options.nlatz = shape_options.nlatt

        if args.nx:
            if shape_options.nlatt > 1:
                shape_options.nlatx = shape_options.nlatt
            else:
                shape_options.nlatx = abs(args.nx.strip())

        if args.ny:
            if shape_options.nlatt > 1:
                shape_options.nlaty = shape_options.nlatt
            else:
                shape_options.nlaty = abs(args.ny.strip())

        if args.nz:
            if shape_options.nlatt > 1:
                shape_options.nlatz = shape_options.nlatt
            else:
                shape_options.nlatz = abs(args.nz.strip())

        logger.debug(f"(parse_args):\n{args}\n")

        # ARGUMENTS & HELP - END

        if output_options.is_base:
            if output_options.ext not in OUTPUT_EXTENTIONS:
                print(
                    f"{self.__class__.__name__}.parseCLI(): ERROR! Unsupported output file extension: '{output_options.ext}' "
                    f"- FULL STOP!!!\n"
                )
                sys.exit(1)
        elif output_options.file and output_options.file[:6] == "CONFIG":
            # MS: no need to do anything to set output_options.base or set output_options.ext for CONFIG files,
            #     but need to make sure nothing is actually done and no error is thrown!
            pass
        elif (
            isinstance(output_options.file, str)
            and len(output_options.file) > 4
        ):
            output_options.base = output_options.file[:-4]
            output_options.ext = output_options.file[-4:].lower()
        elif (
            isinstance(output_options.base, str)
            and len(output_options.base) > 0
            and output_options.ext in OUTPUT_EXTENTIONS
        ):
            output_options.is_base = True
        else:
            print(
                f"{self.__class__.__name__}.parseCLI(): ERROR! Inconsistent input for "
                f"output file name base and/or extension: '{output_options.file}' =?= "
                f"'{output_options.base}' + '{output_options.ext}' - FULL STOP!!!\n"
            )
            sys.exit(1)

        if (
            isinstance(output_options.base, str)
            and len(output_options.base) > 4
        ):
            if (
                output_options.base[-4:] in OUTPUT_EXTENTIONS
                and output_options.is_base
            ):
                print(
                    f"{self.__class__.__name__}.parseCLI(): ERROR! Inconsistent input for "
                    f"output file name base and extension: '{output_options.base}' +"
                    f"'{output_options.ext}' - FULL STOP!!!\n"
                )
                sys.exit(1)

        if (
            shape_options.shape is ShapeName.BALL
            and shape_options.fill.name is not Fill.RINGS0
        ):
            if shape_options.fill.name is not Fill.RINGS:
                print(
                    f"{self.__class__.__name__}.parseCLI(): WARNNING! "
                    f"Will generate 'ball' with {shape_options.lring} molecules projected on 'equator' ring - "
                    f"option '--fill=rings' (second variant) ..."
                )
            # f"- experimental feature!..")
            else:
                print(
                    f"{self.__class__.__name__}.parseCLI(): WARNNING! "
                    f"Will generate 'ball' of {shape_options.nmols} molecules covering its surface uniformly - "
                    f"option '--fill=fibo' (Fibonacci spiral) ..."
                )
                # f"- experimental feature!..")
            if shape_options.cavr < 0.5:
                print(
                    f"{self.__class__.__name__}.parseCLI(): WARNNING! "
                    f"Generating a 'ball' of radius Rmin = {shape_options.cavr} "
                    f" < 0.5 nm ..."
                )
        return shape_options, input_options, output_options, molecule_options
