import os
import sys

from shapes.basics.input import InputParser
from shapes.basics.options import Options
from shapes.basics.utils import Generator, LogConfiguration


def main(argv: list[str] | None = None):
    if argv is None:
        argv = sys.argv

    log_file = "densities.log"
    raw_args = list(argv[1:])
    if "-h" in raw_args or "--help" in raw_args:
        logger = LogConfiguration().logger
    else:
        logger = LogConfiguration(file_name=log_file).logger
    #logger = LogConfiguration().logger

    options = Options()
    inpPars = InputParser()

    logger.info("Parsing input parameters (from CLI or YAML) ...")
    try:
        options = inpPars.parseCLI(argv, options)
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

    for handler in list(logger.handlers):
        handler.flush()
        handler.close()
        logger.removeHandler(handler)
    try:
        if os.path.isfile(log_file):
            os.replace(log_file, f"{gen.writer_handler.dfout}.log")
    except OSError:
        logger.warning("Unable to move log file")


if __name__ == "__main__":
    main()
    sys.exit(0)
