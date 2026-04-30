import os
import sys

from shapes.basics.input import InputParser
from shapes.basics.options import Options
from shapes.basics.utils import Generator, LogListener, LogConfiguration


def main(argv: list[str] = sys.argv):
    log_file = "densities.log"
    logger = LogConfiguration(file_name=log_file).logger
    #logger = LogConfiguration().logger

    options = Options()
    inpPars = InputParser()
    listener = LogListener()
    options.shape.add_listener(listener)
    options.molecule.add_listener(listener)

    logger.info("Parsing input parameters (from CLI or YAML) ...")
    try:
        options = inpPars.parseCLI(argv, options)
        listener = LogListener()
        options.molecule.add_listener(listener)
    except Exception as e:
        logger.exception(e)
        logger.error("FULL STOP!!!")
        logger.error(f"Try '{os.path.basename(argv[0])} --help'")
        sys.exit(1)

    try:
        gen = Generator(options)
        gen.read_input()
        gen.generate_densities()
        gen.dump_file()

    except Exception as e:
        logger.exception(e)
        sys.exit(2)

    try:
        os.rename(log_file, f"{gen.writer_handler.dfout}.log")
    except PermissionError as e:
        logger.warning("Unable to rename log file, no permission")


if __name__ == "__main__":
    main()
    sys.exit(0)
