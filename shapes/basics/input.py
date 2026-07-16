"""
.. module:: input
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction class for reading input arguments in YAML format

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>,
                  MSc Mariam Demir <mariam.demir[@]stfc.ac.uk>,
                  Dr Ales Kutsepau <ales.kutsepau[@]dtu.dk>

The module contains class InputParser(object)
"""

# This software is provided under The Modified BSD-3-Clause License
# (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root
# directory of the library.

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
#  Refactor: Dr Ales Kutsepau (c) 2025           #
#            DMSC Postdoc, ESS, DTU, Denmark     #
#         (Options and interfaces, GUI backend)  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"


import argparse
import logging
import os
import re
import json

from shapes.basics.defaults import (
    CONFIG_BASE,
    OUTPUT_EXTENSIONS,
    SDLM,
    SDLP,
    Defaults,
    Fill,
    Origin,
)

from shapes.basics.help import beauty, help
from shapes.basics.options import Options, OptionsSerDes, ShapeType
from shapes.basics.utils import LogConfiguration
#from tests.shapes_unit_tests.basics.test_options import options

logger = logging.getLogger("__main__")


class InputParser(object):
    """
    Class **InputParser()** - parses and stores the input (arguments and flags)
    from CLI or Yaml file.
    """

    ARGUMENTS: dict[tuple[str, ...], dict[str, any]] = {
        ("-y", "--yaml"): {"help": help.YAML},
        ("-v", "--verbose"): {"action": "store_true", "help": help.VERBOSE,},
        ("-d", "--dio"): {"metavar": "IODIR", "help": help.DIRIO,},
        ("-b", "--box"): {"metavar": "IBOX", "help": help.BOXINP,},
        ("-i", "--inp"): {"metavar": "IFILE", "help": help.FINAME,},
        ("-o", "--out"): {"metavar": "ONAME", "help": help.FONAME,},
        ("-x", "--xout"): {"metavar": "OEXT", "help": help.FOEXT,},
        #("--shape",): {"help": help.SHAPE},
        ("-s", "--stype"): {"help": help.STYPE},
        ("-f", "--fill"): {"help": help.FILL},
        ("-l", "--lring"): {"help": help.LRING},
        ("-t", "--turns"): {"help": help.TURNS},
        ("-n", "--nmols"): {"help": help.NMOLS},
        ("-m", "--molids"): {"help": help.MOLIDS},
        ("-r", "--rnames",): {"help": help.RNAMES},
        ("--resnames",): {"help": help.RESNAMES},
        ("--layers",): {"help": help.LAYERS},
        ("--nside",): {"help": help.NSIDE},
        ("--zsep",): {"help": help.ZSEP},
        #("-c", "--cavr"): {"help": help.CAVR},
        ("--rmin",): {"help": help.RMIN},
        ("--rcut",): {"help": help.RCUT},
        ("--dmin",): {"help": help.DMIN},
        ("--ldpd",): {"help": help.LDPD},
        ("--origin",): {"help": help.ORIGIN},
        ("--offset",): {"help": help.OFFSET},
        ("--alpha",): {"help": help.ALPHA},
        ("--theta",): {"help": help.THETA},
        ("--sbuff",): {"help": help.SBUFF},
        ("--fxz",): {"action": "store_true", "help": help.FLATTEN},
        ("--rev",): {"action": "store_true", "help": help.REVERSE},
        ("--frc",): {"help": help.FRC},
        ("--fracs",): {"help": help.FRACS},
        ("--mint",): {"help": help.MINT},
        ("--mext",): {"help": help.MEXT},
        ("--nl",): {"help": help.NL},
        # ("--nx"): {"help": help.NX},
        # ("--ny"): {"help": help.NY},
        # ("--nz"): {"help": help.NZ},
        ("--dbkinks",): {"help": help.DBKINKS},
        ("--dbcis",): {"help": help.CIS},
        ("--alignz",): {"action": "store_true", "help": help.ALIGNZ},
        ("--dnames",): {"help": help.DNAMES},
        ("--prot",): {"help": help.PROT,},
        ("--prot-zshift",): {"help": help.PROT_ZSHIFT,},
        ("--prot-json",): {"help": help.PROT_JSON,},
        ("--prot-lipid-ratio",): {"help": help.PROT_LIPID_RATIO,},
        ("--prot-footprint",): {"help": help.PROT_FOOTPRINT,},
    }
    SHAPE_ARGS = [
        "--yaml", "--verbose", "--dio", "--box", "--inp", "--out", "--xout", "--molids", 
        "--rnames", "--resnames", "--stype", "--lring", "--turns", "--fill", "--nmols",
        "--mint", "--mext", "--dmin", "--rmin", "--layers", "--frc", "--fracs", "--sbuff", 
        "--origin", "--offset", "--alpha", "--theta", "--nside", "--zsep", "--ldpd", 
        "--fxz", "--rev", "--nl", "--rcut", "--prot", "--prot-zshift", "--prot-json",
        "--prot-lipid-ratio","--prot-footprint",
    ]  # fmt: skip
    SMILES_ARGS = [
        "--yaml", "--verbose", "--dio", "--inp", "--out", "--xout", "--molids", 
        "--rnames", "--resnames", "--dbkinks", "--dbcis", "--sbuff", "--origin", "--offset", 
        "--fxz", "--alignz", 
    ]  # fmt: skip
    DENSITIES_ARGS = [
        "--yaml", "--verbose", "--dio", "--inp", "--out", "--xout", "--molids", 
        "--rnames", "--resnames", "--dnames", "--rmin", "--rcut", "--origin",
    ]  # fmt: skip

    @staticmethod
    def list_of_strings(arg: str) -> list[str]:
        """
        Converts a string representation of a list of strings into an actual list of strings.

        :param arg: A string representing a list of strings, e.g. "[a,b,c]"
        :return: A list of strings
        """
        split = re.sub(r"[\[\]\(\)]", "", arg.strip()).split(",")
        value = None
        if len(split) > 0:
            value = [var.strip() for var in split]
        elif isinstance(arg, str):
            value = [arg]
        return value

    @classmethod
    def list_of_ints(cls, arg: str) -> list[int]:
        return [int(x) for x in cls.list_of_strings(arg)]

    @classmethod
    def list_of_abs_ints(cls, arg: str) -> list[int]:
        return [abs(int(x)) for x in cls.list_of_strings(arg)]

    @classmethod
    def list_of_floats(cls, arg: str) -> list[float]:
        return [float(x) for x in cls.list_of_strings(arg)]

    @classmethod
    def list_of_list_of_floats(cls, arg: str) -> list[list[float]]:
        """
        Converts a string representation of a list of lists of floats into
        an actual list of lists of floats.

        :param arg: A string representing a list of lists of floats,
                    e.g. "[[1.0,2.0],[3.0,4.0]]"
        :return: A list of lists of floats
        """
        arg = arg.strip()
        if ":" in arg:
            flist = arg.split(":")
        elif "][" in arg:
            flist = arg.split("][")
        elif "],[" in arg:
            flist = arg.split("],[")
        else:
            flist = [arg]

        top_list: list[list[float]] = [cls.list_of_floats(inner) for inner in flist]

        return top_list

    def _make_parser(self, argv: list[str]) -> argparse.ArgumentParser:
        """
        Creates the argument parser object, with arguments relevant to the
        script being run (shape_structure.py, smiles.py, densities.py).

        :param argv: a list of user-specified CLI arguments (ref ``shape --help``)
        :return: argparse.ArgumentParser object
        """
        sname = os.path.basename(argv[0])

        if len(argv) == 1:
            # AB: print help page if no arguments are given
            argv.append("-h")
        #     raise ValueError("At least one option is expected!\n")

        hlp = help()
        tb = beauty()

        if argv[1] == "-h":
            hlp.header()
        elif argv[1] == "--help":
            hlp.header_long()

        parser = argparse.ArgumentParser(
            prog=sname,
            usage=tb.BOLD + sname + " -i <INP> -o <OUT> -s <SHAPE> [options]" + tb.END,
            description=None,
            epilog="End of help (nothing done)",
        )

        # AB: this is not necessary and can be avoided - see parseCLI()
        # parser.add_argument("sname")

        selected_args = {}
        # if sname == "shape_structure.py" or sname == "shape.py" or sname == "shape":
        if sname == "shape.py" or sname == "shape":
            selected_args = self.SHAPE_ARGS
        elif sname == "smiles.py" or sname == "smiles":
            selected_args = self.SMILES_ARGS
        elif sname == "densities.py" or sname == "densities":
            selected_args = self.DENSITIES_ARGS

        for arg in selected_args:
            for name_or_flags, kwargs in self.ARGUMENTS.items():
                if arg in name_or_flags:
                    parser.add_argument(*name_or_flags, **kwargs)
                    continue

        return parser

    def parseCLI(self, argv: list[str], options: Options | None = None) -> Options:
        """
        Takes a set of command-line arguments, and updates the options dictionary
        with parameters accordingly (see ``self._options``).

        :param argv: a list of user-specified CLI arguments (ref ``<script> --help``)
        :return: None
        """

        parser = self._make_parser(argv)
        args = parser.parse_args(argv[1:])

        # AK: args may contain different sets of attributes depending on the script that
        # was called, so we have to check args via getattr(obj, attr_name, default)
        # instead of the usual obj.attr_name to ensure parseCLI working if the attribute
        # was not created. Use obj.attr_name if option is required for all scripts.

        log_config = LogConfiguration()
        if args.verbose:
            log_config.set_console_level(logging.WARNING)
            log_config.set_file_level(logging.DEBUG)
            # AB: uncomment to convert INFO into DEBUG:
            # log_config.set_debug_formatting_for_files()
            logger.info("Verbose mode is ON")
        else:
            log_config.set_console_level(logging.ERROR)
            log_config.set_file_level(logging.INFO)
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
                f"Got inp_path = '{options.input.path}';"
                f" out_path = '{options.output.path}'"
            )
        if args.inp:
            options.input.file = args.inp.strip()

            # Read placement JSON first 
            if getattr(args, "prot_json", False):
                options.input.protein_placement_json = args.prot_json

                with open(args.prot_json, "r", encoding="utf-8") as f:
                    placement = json.load(f)

                options.input.protein_files = [placement["structure"]]
                options.angle.theta = float(placement["theta"])
                options.angle.alpha = float(placement["phi"])
                options.input.protein_zshift = float(placement["zshift"]                )
                if "protein_lipid_ratio" in placement:
                    options.input.protein_lipid_ratio = float(
                        placement["protein_lipid_ratio"]
                    )

                if "footprint" in placement:
                    options.input.protein_footprint = placement["footprint"]

                logger.info(
                    f"Loaded protein placement from JSON: {args.prot_json}"
                )

            # Explicit CLI options override JSON values
            if getattr(args, "prot", False):
                options.input.protein_files = [
                    item.strip()
                    for item in args.prot.split(",")
                    if item.strip()
                ]
                logger.info(
                    f"Given protein files = {options.input.protein_files}"
                )

            if getattr(args, "prot_zshift", False):
                options.input.protein_zshift = float(
                    args.prot_zshift.strip()
                )
                logger.info(
                    f"Given protein_zshift = {args.prot_zshift} "
                    f"({options.input.protein_zshift})"
                )
            
            if getattr(args, "prot_lipid_ratio", False):
                options.input.protein_lipid_ratio = float(
                    args.prot_lipid_ratio.strip()
                )
                logger.info(
                    f"Given protein_lipid_ratio = {args.prot_lipid_ratio} "
                    f"({options.input.protein_lipid_ratio})"
                )
                
            if getattr(args, "prot_footprint", False):

                value = args.prot_footprint.strip().lower()

                if value not in ("circle", "box"):
                    raise ValueError(
                        f"Unknown footprint model '{value}'"
                    )

                options.input.protein_footprint = value

        if args.out:
            fout = args.out.strip()
            if fout[:6] == CONFIG_BASE:
                # MS: user provided CONFIG as (full) file name for DL_POLY/DL_MESO
                logger.info(
                    f"User-provided output file name '{fout}' => DL_POLY/DL_MESO format"
                )

                if fout[-4:] == SDLP or fout[-4:] == SDLM:
                    options.output.file = fout
                else:
                    options.output.base = fout
                options.output.must_add_suffixes = False

            elif len(fout) > 4 and fout[-4:] in OUTPUT_EXTENSIONS:
                # # AB: user provided the full file name

                options.output.file = fout
                options.output.must_add_suffixes = False
            else:
                # AB: user provided the file name base
                # (make sure the '-x/--xout' is not used)
                options.output.base = fout  # OutBase + OutExt = OutFile
                options.output.must_add_suffixes = True
                logger.debug(
                    f"User-provided output file name base '{fout}' (given separately)"
                )

        if args.xout:
            options.output.ext = args.xout.strip().lower()
            options.output.must_add_suffixes = True

        if getattr(args, "box", False):
            raise NotImplementedError(
                "Box attribute of InputOptions is not used anywhere"
            )
            options.input.box = args.box.strip()

        # if getattr(args, "shape", False):
        #     options.shape.stype = ShapeType[args.shape.rstrip().upper()]

        # AK: options below are assigned in dependency order (a prime attribute
        # AK: before the attributes that depend on it) as there is no validation
        # AK: cascade anymore - cross-attribute consistency is enforced here.
        if getattr(args, "stype", False):
            options.shape.stype = ShapeType[args.stype.strip().upper()]

        # AK: re-assert dmin (scalar) after stype so the 'waves' default reset is
        # AK: applied even when '--dmin' is not given on the CLI
        options.shape.dmin = options.shape.dmin

        if getattr(args, "fill", False):
            try:
                options.shape.fill = Fill[args.fill.rstrip().upper()]
            except KeyError:
                logger.warning(
                    "Unknown input value for '-f/--fill' "
                    "(shape filling algo) - using default"
                )

        if getattr(args, "turns", False):
            options.shape.turns = int(args.turns.strip())

        # AK: set names before ids - the molids setter validates against resnames
        if getattr(args, "rnames", False):
            options.molecule.resnames = self.list_of_strings(args.rnames)

        if getattr(args, "resnames", False):
            options.molecule.resnames = self.list_of_strings(args.resnames)

        if getattr(args, "molids", False):
            options.molecule.molids = self.list_of_abs_ints(args.molids)

        if getattr(args, "dmin", False):
            options.shape.dmin = self.list_of_floats(args.dmin)

        # if getattr(args, "cavr", False):
        #     options.shape.rmin = self.list_of_floats(args.cavr)

        if getattr(args, "rmin", False):
            options.shape.rmin = self.list_of_floats(args.rmin)

        if getattr(args, "rcut", False):
            options.shape.rmin = self.list_of_floats(args.rcut)

        if getattr(args, "lring", False):
            options.shape.lring = int(args.lring.strip())

        if getattr(args, "nmols", False):
            options.shape.nmols = self.list_of_abs_ints(args.nmols)
            #options.shape.nmols = int(args.nmols.strip())

        # AK: set layers after stype/dmin/rmin/nmols; re-assert unconditionally so
        # AK: the stype-driven reconciliation (e.g. >=2 layers for a vesicle) runs
        # AK: even when '--layers' is not given on the CLI
        if getattr(args, "layers", False):
            options.shape.layers = self.list_of_floats(args.layers)
        else:
            options.shape.layers = options.shape.layers

        if getattr(args, "nside", False):
            options.membrane.nside = abs(int(args.nside))

        if getattr(args, "zsep", False):
            options.membrane.zsep = abs(float(args.zsep))

        if getattr(args, "ldpd", False):
            options.base.ldpd = float(args.ldpd)

        if getattr(args, "origin", False):
            value = args.origin.strip()

            try:
                options.base.origin = Origin[value.upper()]
                logger.info(f"Given origin = {value.upper()} ({options.base.origin})")
            except KeyError:
                logger.warning(
                    f"Unknown input value ('{value}') for '--origin' (algorithm for the "
                    f"structure origin) - using default: '{Defaults.Base.ORIGIN}' ..."
                )

        if getattr(args, "offset", False):
            options.base.offset = self.list_of_floats(args.offset)
            logger.info(f"Given offset = {args.offset} ({options.base.offset})")

        if getattr(args, "alpha", False):
            options.angle.alpha = float(args.alpha.strip())
            logger.info(f"Given alpha = {args.alpha} ({options.angle.alpha})")

        if getattr(args, "theta", False):
            options.angle.theta = float(args.theta.strip())
            logger.info(f"Given theta = {args.theta} ({options.angle.theta})")

        if getattr(args, "sbuff", False):
            options.base.sbuff = float(args.sbuff.strip())
            logger.info(f"Given sbuff = {args.sbuff} ({options.base.sbuff})")

        if getattr(args, "frc", False):
            options.molecule.fracs = self.list_of_list_of_floats(args.frc)
            logger.warning(
                "DEPRECATED flag '--frc' used. Next time use '--fracs' instead."
            )
            logger.info(f"Species' fractions = {options.molecule.fracs}")

        if getattr(args, "fracs", False):
            options.molecule.fracs = self.list_of_list_of_floats(args.fracs)
            logger.info(f"Species' fractions = {options.molecule.fracs}")

        if getattr(args, "mint", False):
            options.molecule.mint = self.list_of_abs_ints(args.mint)

        if getattr(args, "mext", False):
            options.molecule.mext = self.list_of_abs_ints(args.mext)

        if getattr(args, "nl", False):
            nl = self.list_of_abs_ints(args.nl)
            if len(args.nl) == 1:
                nl = abs(int(nl[0]))
                nl = [nl,nl,nl]
            options.lattice.nlatt = nl
            #logger.warning(f"Nlatt ('{args.nl}' -> {nl}) overrides options nx, ny, nz")

        if getattr(args, "dnames", False):
            options.density.names = self.list_of_strings(args.dnames)

        if getattr(args, "dbkinks", False):
            options.base.dbcis = self.list_of_strings(args.dbkinks)

        if getattr(args, "dbcis", False):
            options.smiles.dbcis = self.list_of_strings(args.dbcis)
            logger.info(f"Smiles' dbcis = {options.smiles.dbcis}")

        if getattr(args, "fxz", False):
            options.flags.fxz = args.fxz

        if getattr(args, "rev", False):
            options.flags.rev = args.rev

        if getattr(args, "alignz", False):
            options.flags.alignz = bool(args.alignz)

        logger.debug(f"{args}")

        return options
