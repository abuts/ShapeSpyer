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

##from __future__ import absolute_import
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

# system modules for parsing arguments & options
import argparse
import logging
import os
import re
import sys
from typing import Tuple

from shapes.basics.defaults import (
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

    # DEFAULTS & CONVENTIONS
    _dinp = "."
    _dout = "."
    _sxyz = ".xyz"
    _spdb = ".pdb"
    _sgro = ".gro"
    _sdlp = ".dlp"
    _sdlm = ".dlm"
    _ssml = ".sml"

    _iexts = {
        _sgro,
        _sxyz,
        _ssml,
        _spdb,
        _sdlp,
        _sdlm,
    }  # , _sdpd]  # supported file extensions so far
    _oexts = {
        _sgro,
        _sxyz,
        _spdb,
        _sdlp,
        _sdlm,
    }  # , _sdpd]  # supported file extensions so far
    _shapes = [
        "ring",
        "rod",
        "ball",
        "ves",
        "balp",
        "vesp",
        "lat",
        "lat2",
        "lat3",
        "smiles",
        "waves",
        "bilayer",
        "dens",
    ]  # , 'band', 'mix'
    _sfill = ["rings0", "rings", "fibo", "mesh"]
    _origin = {
        "cog",
        "com",
        "cob",
    }

    # AB: default surface XYZ file
    _fwav = "config_wav.xyz"

    # AB: default GROMACS INPUT / OUTPUT
    # _finp = 'config_inp.gro'
    # _fout = 'config_out.gro'
    # _fsml = 'smiles.sml'

    # AB: default DL_POLY INPUT / OUTPUT
    # _fcfg = 'CONFIG'
    # _fhst = 'HISTORY'
    # _ftrj = 'TRAJOUT'

    def set_fracs_from_str(self, value: str, mopts: MoleculeOptions) -> None:
        fracs = []
        flist = value.strip()
        logger.debug(f"flist = '{flist}'")
        if flist.count("[") > 2 and flist.count("]") > 2:
            flist = flist.strip()[1:-1].strip()
            flist = re.split(
                r"\s*\]\s*,\s*\[\s*|\s*\]\s*:\s*\[\s*|\s*\]\s*\[\s*", flist
            )
            flist = [re.sub(r"\[|\]", "", frc).strip() for frc in flist]
        elif flist.count("[") == 1 and flist.count("]") == 1:
            flist = re.sub(r"\s*\[\s*|\s*\]\s*", "", flist).strip().split(":")
        else:
            flist = flist.strip().split(":")
        for frcl in flist:
            fracs.append([])
            frcs = frcl.strip().replace("[", "").replace("]", "").split(",")
            for frc in frcs:
                fracs[-1].append(float(frc))

        mopts.fracs = fracs
        logger.info(f"Species' fractions = {mopts.fracs}")

    def parseCLI(
        self, argv
    ) -> Tuple[ShapeOptions, InputOptions, OutputOptions, MoleculeOptions]:
        """
        Takes a set of command-line arguments, and updates the options dictionary
        with the parameters accordingly (see ``self._options``).

        :param argv: a list of the user-specified command-line arguments (ref ``shape.py --help``)
        :return: None
        """
        shape_options = ShapeOptions()
        input_options = InputOptions()
        output_options = OutputOptions()
        molecule_options = MoleculeOptions()

        sname = os.path.basename(argv[0])

        hlp = help()
        tb = beauty()

        if argv[1] in ("-y", "--yaml"):
            # MD: Check for flag, and if the third argument is 'yaml' (i.e. follows by file name), read it
            if (".yaml") or (".yml") in argv[2]:
                return OptionsSerDes.read_validated_yaml(argv[2])

        else:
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
            # verbosity
            parser.add_argument(
                "-v",
                "--verbose",
                action="store_true",
                required=False,
                help=hlp.VERBOSE,
            )  # "verbosity switch [OFF]") # a switch

            parser.add_argument(
                "-d",
                "--dio",
                default=".",
                required=False,
                metavar="IODIR",
                help=hlp.DIRIO,
            )  # "directory(ies) for input/output files {'.'*}")
            parser.add_argument(
                "-b",
                "--box",
                default=None,
                required=False,
                metavar="IBOX",
                help=hlp.BOXINP,
            )  # "input file specifying box dimensions (3 values) or cell matrix (9 values) "
            # "{shape.box*/<name>.box}")
            parser.add_argument(
                "-i",
                "--inp",
                default="config_inp.gro",
                required=True,
                metavar="IFILE",
                help=hlp.FINAME,
            )  ##"input configuration file containing molecule(s) coordinates "
            # "{config_inp.gro*/<name>.gro/<name>.xyz}")
            parser.add_argument(
                "-o",
                "--out",
                default="config_out",
                required=True,
                metavar="ONAME",
                help=hlp.FONAME,
            )  # "'base_name' of the output configuration file without extension {config_out*}")
            parser.add_argument(
                "-x",
                "--xout",
                default=".gro",
                required=False,
                metavar="OEXT",
                help=hlp.FOEXT,
            )  # "output file extension {.gro*/.xyz/.pdb?}")
            # parameters
            parser.add_argument(
                "-r",
                "--rnames",
                default="ANY",
                required=False,
                help=hlp.RNAMES,
            )  # "list of molecule names to pick up from input {ALL/ANY/SDS,CTAB/etc}")
            parser.add_argument(
                "-m", "--molids", default="1", help=hlp.MOLIDS
            )  # "list of molecule indices to pick up from input {1*/2,5/etc}")
            # parser.add_argument("-p", "--npick", type=int, default=1,
            #                     help=hlp.NPICK) #"number of molecules (residues) to pick up from input")
            # shapes = ['ring', 'rod', 'band', 'ball', 'ves', 'balp', 'vesp', 'mix', 'lat', 'lat2', 'lat3']
            parser.add_argument(
                "-s", "--shape", default="ring", required=True, help=hlp.SHAPE
            )  # "shape of the output structure to create {ring*/rod/band/ball/ves/balp/vesp/mix/lat/lat2/lat3}")
            parser.add_argument(
                "-f", "--fill", default="rings0", required=False, help=hlp.FILL
            )  # "type of filling in the shape {rings*/area/fibo/mesh}")
            parser.add_argument(
                "-c", "--cavr", type=str, default="0.25", help=hlp.CAVR
            )  # "radius of internal cavity {0.5*}")
            parser.add_argument(
                "-n", "--nmols", type=int, default=0, help=hlp.NMOLS
            )  # "number of molecules in the largest ring within the output structure (>9)")
            parser.add_argument(
                "-l", "--lring", type=int, default=0, help=hlp.LRING
            )  # "number of molecules in the largest ring within the output structure (>9)")
            parser.add_argument(
                "-t", "--turns", type=int, default=0, help=hlp.TURNS
            )  # "number of full 'turns' in a 'rod', i.e. stack of rings {1*}")
            parser.add_argument(
                "--dnames", default="NONE", required=False, help=hlp.DNAMES
            )  # "list of molecule names to pick up from input {ALL/ANY/SDS,CTAB/etc}")
            parser.add_argument(
                "--layers", type=str, default="1", help=hlp.LAYERS
            )  # "number of (mono-)layers in the vesicle structure (>0)")
            parser.add_argument(
                "--nside", type=int, default=10, help=hlp.NSIDE
            )  # "number of molecules in the side of the bilayer")
            parser.add_argument(
                "--zsep", type=float, default=0, help=hlp.ZSEP
            )  # "xy distance between molecule in a layer")
            parser.add_argument(
                "--origin", type=str, default="cog", help=hlp.ORIGIN
            )  # "initial azimuth for each molecule in degrees {0.0*}")
            parser.add_argument(
                "--offset", type=str, default="", help=hlp.OFFSET
            )  # "initial azimuth for each molecule in degrees {0.0*}")
            # parser.add_argument("--shift", type=str, default="",
            #                     help=hlp.OFFSET) #"initial azimuth for each molecule in degrees {0.0*}")

            # AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
            # parser.add_argument("--tstep", type=int, default=1,
            #                    help=hlp.TSTEP) #"number of 'steps' (open rings) per 'turn' in a 'rod' or a pitched 'band' {1*}")

            parser.add_argument(
                "--alpha", type=float, default=0.0, help=hlp.ALPHA
            )  # "initial azimuth for each molecule in degrees {0.0*}")
            parser.add_argument(
                "--theta", type=float, default=0.0, help=hlp.THETA
            )  # "initial altitude for each molecule in degrees {0.0*}")
            parser.add_argument(
                "--sbuff", type=float, default=1.0, help=hlp.SBUFF
            )  #
            parser.add_argument(
                "--dmin", type=float, default=0.5, help=hlp.DMIN
            )  #
            parser.add_argument(
                "--ldpd",
                type=float,
                required=False,
                default=0.1,
                help=hlp.LDPD,
            )  # "DPD length scale in nm used in input/output files {0.1}"
            parser.add_argument(
                "--mint",
                default="",
                required=False,  # type=list,
                help=hlp.MINT,
            )  #
            parser.add_argument(
                "--mext",
                default="",
                required=False,  # type=list,
                help=hlp.MEXT,
            )  #
            parser.add_argument(
                "--frc",
                default=[],
                required=False,  # type=list,
                help=hlp.FRC,
            )
            parser.add_argument("--nl", type=int, default=0, help=hlp.NL)  #
            parser.add_argument("--nx", type=int, default=0, help=hlp.NX)  #
            parser.add_argument("--ny", type=int, default=0, help=hlp.NY)  #
            parser.add_argument("--nz", type=int, default=0, help=hlp.NZ)  #

            # switches
            parser.add_argument(
                "--rev", action="store_true", required=False, help=hlp.REVERSE
            )  # "use reverse atom indexing, i.e. opposite to the input indexing [OFF]") # a switch!
            parser.add_argument(
                "--pin", action="store_true", required=False, help=hlp.PINNED
            )  # "create a 'pinned-through' vesicle, i.e. with holes on its six sides [OFF]") # a switch!
            parser.add_argument(
                "--fxz", action="store_true", required=False, help=hlp.FLATTEN
            )  # "use 'XZ-flattened' initial molecule orientation to minimise its 'spread' along Y axis "
            # "before its further reorientation and adding to a 'ring' formation around Z axis [OFF]") # a switch!
            parser.add_argument(
                "--alignz",
                action="store_true",
                required=False,
                help=hlp.ALIGNZ,
            )  # "align molecule configuration from SMILES along Z axis"

            args = parser.parse_args()
            # print(f"\n{self.__class__.__name__}.parseCLI(parse_args):\n{args}\n")

            if args.dio:
                # dio = args.dio.split(',')
                dio = re.sub(r"[\[\]\(\)]", "", args.dio).split(",")
                if len(dio) > 1:
                    if len(dio) > 2:
                        print(
                            f"\n{self.__class__.__name__}.parseCLI(): More than two IO directory names given - only two are taken, the rest is ignored!\n"
                        )
                    input_options.path = str(dio[0].rstrip())
                    output_options.path = str(dio[1].rstrip())
                    print(
                        f"\n{self.__class__.__name__}.parseCLI(): Got inp_path = '{input_options.path}' and out_path = '{output_options.path}'"
                    )
                else:
                    input_options.path = str(args.dio.rstrip())
                    output_options.path = input_options.path
                    print(
                        f"\n{self.__class__.__name__}.parseCLI(): Got inp_path = '{input_options.path}' == out_path = '{output_options.path}'"
                    )

            if args.box:
                shape_options.inpbox = True
                input_options.box = args.box.rstrip()
                # AB: TODO - reading the box/cell specs from a separate file?

            if args.inp:
                input_options.file = args.inp

            if args.ldpd:
                shape_options.ldpd = float(args.ldpd)

            if args.out:
                # raise ValueError(
                #     f"Incorrect input ('{value}') for '-o/--out' "
                #     "(output file name) - not a string"
                # )
                fout = args.out.rstrip()
                if fout[:6] == "CONFIG":
                    # MS: user provided CONFIG as (full) file name for DL_POLY/DL_MESO
                    output_options.file = fout
                    output_options.is_base = False
                elif len(fout) > 4 and fout[-4:] in self._oexts:
                    # AB: user provided the full file name
                    output_options.file = fout
                    output_options.is_base = False
                else:
                    # AB: user provided the file name base (make sure the '-x/--xout' is not used)
                    output_options.base = fout  # OutBase + OutExt = OutFile
                    output_options.is_base = True

            if args.xout:
                output_options.ext = args.xout.rstrip().lower()
                output_options.is_base = True
            else:
                output_options.is_base = False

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
                shape_options.lring = int(args.lring)

            if args.turns:
                shape_options.turns = args.turns

            if args.nmols:
                shape_options.nmols = int(args.nmols)

            if args.layers:
                value = args.layers
                if isinstance(value, int):
                    shape_options.layers = [value, 1.0, 1.0]
                elif isinstance(value, list):
                    value = [float(val) for val in value]
                    if len(value) < 2:
                        shape_options.layers = [int(value[0]), 1.0, 1.0]
                    elif len(value) == 2:
                        shape_options.layers = [int(value[0]), value[1], 1.0]
                    else:
                        shape_options.layers = [
                            int(value[0]),
                            value[1],
                            value[2],
                        ]
                elif isinstance(value, str):
                    strl = (
                        value.strip()
                        .replace("[", "")
                        .replace("]", "")
                        .split(",")
                    )
                    spec = []
                    for lstr in strl:
                        spec.append(float(lstr))
                    shape_options.layers = spec
                else:
                    print(
                        f"\n{self.__class__.__name__}.setShapeLayers('{value}'): "
                        f"ERROR! Incorrect input for '--layers' (the vesicle layers specs)"
                        f"- not a string, list or integer - FULL STOP!!!"
                    )
                    sys.exit(1)

            if args.nside:
                shape_options.nside = abs(int(args.nside))

            if args.zsep:
                shape_options.zsep = abs(float(args.zsep))

            if args.molids:
                molecule_options.molids = []
                idsl = re.sub(r"[\[\]\(\)]", "", args.molids).split(",")

                molecule_options.molid = abs(int(idsl[0]))
                molecule_options.molids = [abs(int(x)) for x in idsl]

            if args.rnames:
                names = re.sub(r"[\[\]\(\)]", "", args.rnames).split(",")
                molecule_options.names = [nm.rstrip() for nm in names]
                molecule_options.resnm = names[0].rstrip()

            if args.dnames:
                value = args.dnames.strip()
                names = re.sub(r"[\[\]\(\)]", "", value).split(",")
                for nm in names:
                    shape_options.density_names.append((str(nm.rstrip())))

            if args.cavr:
                value = args.cavr.strip()
                strl = re.sub(r"[\[\]\(\)]", "", value).split(",")
                shape_options.cavr = [float(lstr) for lstr in strl]

            if args.dmin:
                shape_options.dmin = float(args.dmin)

            if args.origin:
                value = args.origin.strip()
                if isinstance(value, str):
                    value = value.lower()

                    if value not in self._origin:
                        print(
                            f"\n{self.__class__.__name__}.setShapeOrigin('{value}'): "
                            f"WARNING! Unknown input value for '--origin' (algo for the structure origin) "
                            f"- using default: '{Defaults.Shape.ORIGIN}' ..."
                        )
                        # value = self._origin[0]
                    else:
                        shape_options.origin = ShapeOrigin[value.upper()]
                else:
                    print(
                        f"\n{self.__class__.__name__}.setShapeOrigin('{value}'): "
                        f"ERROR! Incorrect input for '--origin' (algo for the structure origin)"
                        f"- not a string - FULL STOP!!!"
                    )
                    sys.exit(1)

            if args.offset:
                value = args.offset
                if isinstance(value, list):
                    value = [float(val) for val in value]
                    if len(value) < 4:
                        while len(value) < 3:
                            value.append(0.0)
                        shape_options.offset = value
                    else:
                        shape_options.offset = value[:3]
                elif isinstance(value, str):
                    strl = (
                        value.strip()
                        .replace("[", "")
                        .replace("]", "")
                        .split(",")
                    )
                    shift = []
                    for lstr in strl:
                        shift.append(float(lstr))
                    shape_options.offset = shift
                else:
                    print(
                        f"\n{self.__class__.__name__}.setShapeOffset('{value}'): "
                        f"ERROR! Incorrect input for '--offset' (the structure origin's offset)"
                        f"- not a string - FULL STOP!!!"
                    )
                    sys.exit(1)
                print(
                    f"{self.__class__.__name__}.parseCLI(argp): "
                    f"Read-in offset = {args.offset} ({type(args.offset)})"
                )

            if args.alpha:
                shape_options.alpha = float(args.alpha)

            if args.theta:
                shape_options.theta = float(args.theta)

            if args.sbuff:
                shape_options.slv_buff = float(args.sbuff)

            if args.fxz:
                shape_options.fxz = True

            if args.alignz:
                shape_options.alignz = True

            if args.pin:
                raise NotImplementedError(
                    "Pin flag is currently determined "
                    "automatically from the shape type"
                )

            if args.rev:
                shape_options.rev = True

            if args.frc:
                shape_options.random = True
                self.set_fracs_from_str(args.frc, molecule_options)

            if args.mint:
                nums = re.sub(r"[\[\]\(\)]", "", args.mint).split(",")
                molecule_options.mint = list(map(lambda x: abs(int(x)), nums))

            if args.mext:
                nums = re.sub(r"[\[\]\(\)]", "", args.mext).split(",")
                molecule_options.mint = list(map(lambda x: abs(int(x)), nums))

            if args.nl:
                shape_options.nlatt = abs(args.nl)
                shape_options.nlatx = shape_options.nlatt
                shape_options.nlaty = shape_options.nlatt
                shape_options.nlatz = shape_options.nlatt

            if args.nx:
                if shape_options.nlatt > 1:
                    shape_options.nlatx = shape_options.nlatt
                else:
                    shape_options.nlatx = abs(args.nx)

            if args.ny:
                if shape_options.nlatt > 1:
                    shape_options.nlaty = shape_options.nlatt
                else:
                    shape_options.nlaty = abs(args.ny)

            if args.nz:
                if shape_options.nlatt > 1:
                    shape_options.nlatz = shape_options.nlatt
                else:
                    shape_options.nlatz = abs(args.nz)

            if args.verbose:
                print(
                    f"\n{self.__class__.__name__}.parseCLI(): Verbose mode is ON"
                )
            else:
                print(
                    f"\n{self.__class__.__name__}.parseCLI(): Verbose mode is OFF"
                )

        # ARGUMENTS & HELP - END

        if output_options.is_base:
            if output_options.ext not in self._oexts:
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
            and output_options.ext in self._oexts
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
                output_options.base[-4:] in self._oexts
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
            and shape_options.fill.name.lower() != self._sfill[0]
        ):
            if shape_options.fill.name.lower() == self._sfill[1]:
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

    # end of parseCLI


# end of InputParser
