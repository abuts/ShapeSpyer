import argparse
import logging
import os
import sys

from shapes.basics.defaults import OUTPUT_EXTENTIONS, Defaults, ShapeOrigin
from shapes.basics.help import help
from shapes.basics.input import InputParser
from shapes.basics.options import Options
from shapes.basics.utils import Generator, LogListener

logger = logging.getLogger(__name__)


def parse_args(argv: list[str]):
    options = Options()

    script_name = os.path.basename(argv[0])
    parser = argparse.ArgumentParser(
        prog=script_name,
        usage=f"{script_name} -i <INP> -o <OUT> [options]",
        description=None,
    )

    hlp = help()

    parser.add_argument(
        "-v", "--verbose", action="store_true", help=hlp.VERBOSE
    )
    parser.add_argument("-d", "--dio", metavar="IODIR", help=hlp.DIRIO)
    parser.add_argument("-i", "--inp", metavar="IFILE", help=hlp.FINAME)
    parser.add_argument("-o", "--out", metavar="ONAME", help=hlp.FONAME)
    parser.add_argument("-x", "--xout", metavar="OEXT", help=hlp.FOEXT)
    parser.add_argument("-m", "--molids", help=hlp.MOLIDS)
    parser.add_argument("-r", "--rnames", help=hlp.RNAMES)
    parser.add_argument("--dbkinks", help="double bond 'kinks' for atoms")
    parser.add_argument("--origin", help=hlp.ORIGIN)
    parser.add_argument("--alignz", action="store_true", help=hlp.ALIGNZ)

    if len(argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    args = parser.parse_args()

    if args.verbose:
        logger.setLevel(logging.DEBUG)
    else:
        logger.setLevel(logging.WARNING)

    if args.dio:
        if args.dio.count(",") > 1:
            logger.warning(
                "More than two IO directory names given - only two are"
                " taken, the rest is ignored!"
            )

        dio = InputParser.list_of_strings(args.dio)[:2]
        if not dio:
            raise ValueError("No valid values in IO directory names")

        options.input.path = dio[0]
        options.output.path = dio[-1]

        logger.debug(
            f"Got inp_path = '{options.input.path}'; "
            f"out_path = '{options.output.path}'"
        )

    if args.inp:
        options.input.file = args.inp.strip()

    if args.out:
        fout = args.out.strip()

        if len(fout) > 4 and fout[-4:] in OUTPUT_EXTENTIONS:
            options.output.file = fout
        else:
            # AB: user provided the file name base (make sure the '-x/--xout' 
            # is not used)
            options.output.base = fout  # OutBase + OutExt = OutFile
            
            logger.debug(
                f"User-provided output file name base "
                f"'{fout}' (given separately)"
            )
        options.output.must_add_mol_sfx = True
        options.output.must_add_shape_sfx = False

    if args.xout:
        options.output.ext = args.xout.strip().lower()

    if args.molids:
        options.molecule.ids = InputParser.list_of_abs_ints(args.molids)

    if args.rnames:
        options.molecule.names = InputParser.list_of_strings(args.rnames)

    if args.dbkinks:
        options.molecule.dbkinks = InputParser.list_of_strings(args.dbkinks)

    if args.origin:
        value = args.origin.strip()

        try:
            options.shape.origin = ShapeOrigin[value.upper()]
        except KeyError:
            logger.warning(
                f"Unknown input value ('{value}') for '--origin' (algo for "
                "the structure origin) - using default: "
                f"'{Defaults.Shape.ORIGIN}' ..."
            )
    if args.alignz:
        options.flag.alignz = args.alignz

    logger.debug(f"(parse_args):\n{args}\n")

    return options


def main(argv: list[str] = sys.argv):
    logging.basicConfig(
        level=logging.DEBUG,
        format="%(levelname)s! %(filename)s.%(funcName)s:%(lineno)s:: %(message)s",
        stream=sys.stdout,
    )

    try:
        options = parse_args(argv)
        listener = LogListener()
        options.molecule.add_listener(listener)
    except Exception as e:
        logger.exception(e)
        logger.error("FULL STOP!!!")
        logger.error(f"Try '{os.path.basename(argv[0])} --help'\n")
        sys.exit(1)

    try:
        gen = Generator(options)
        gen.generate_smiles()
        gen.dump_file()

    except Exception as e:
        logger.exception(e)
        sys.exit(2)

if __name__ == "__main__":
    main()
