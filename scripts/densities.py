import logging
import os
import sys

from shapes.basics.input import InputParser
from shapes.basics.options import Options
from shapes.basics.utils import Generator, LogListener

logger = logging.getLogger(__name__)


def main(argv: list[str] = sys.argv):
    
    logging.basicConfig(
        level=logging.DEBUG,
        format="%(levelname)s! %(filename)s.%(funcName)s:%(lineno)s:: %(message)s",
        stream=sys.stdout,
    )

    options = Options()
    inpPars = InputParser()
    listener = LogListener()
    options.shape.add_listener(listener)
    options.molecule.add_listener(listener)

    try:
        options = inpPars.parseCLI(argv, options)
        listener = LogListener()
        options.molecule.add_listener(listener)
    except Exception as e:
        logger.exception(e)
        logger.error("FULL STOP!!!")
        logger.error(f"Try '{os.path.basename(argv[0])} --help'\n")
        sys.exit(1)

    try:
        gen = Generator(options)
        gen.read_input()
        gen.generate_densities()
        gen.dump_file()

    except Exception as e:
        logger.exception(e)
        sys.exit(2)


if __name__ == "__main__":
    main()
    sys.exit(0)
