"""Provides objects with default values for objects initialization

The default values are grouped into objects named after the classes they're supposed to
be used for. The point of having this module is to share default values across other
modules (in unit tests, for example).
"""

from enum import Enum, auto
from typing import Union


class ShapeName(Enum):
    """For internal use in :class:`shapes.basics.options.Shape` class."""

    SMILES = auto()
    RING = auto()
    ROD = auto()
    BALL = auto()
    BALP = auto()
    VES = auto()
    VESP = auto()
    LAT = auto()
    LAT2 = auto()
    LAT3 = auto()
    WAVES = auto()
    BILAYER = auto()
    MONOLAYER = auto()
    MIX = auto()


class Fill(Enum):
    """Describes the options for available patterns for filling the shape"""

    RINGS0 = auto()
    RINGS = auto()
    FIBO = auto()
    MESH = auto()


class ShapeOrigin(Enum):
    COG = auto()
    COM = auto()
    COB = auto()


class Defaults:
    class Input:
        PATH = "."
        FILE = "config_inp.gro"
        BASE = "config_inp"
        EXT = ".gro"
        BOX = None
        IS_BASE = False

    class Output:
        PATH = "."
        FILE = None
        BASE = "config_out"
        EXT = ".gro"
        IS_BASE = True
        MUST_ADD_SUFFIXES = True
        MUST_ADD_MOL_SUFFIXES = True
        MUST_ADD_SHAPE_SUFFIXES = True

    class Molecule:
        NAMES: list[str] = ["ANY"]
        MINT: list[int] = []
        MEXT: list[int] = []
        FRACS: list[list[float]] = []
        IDS: list[int] = [1]
        NPICK = 1

    class Shape:
        TYPE = "RING"
        DMIN = 0.5
        CAVR = 0.25
        DENSITY_NAMES = ["NONE"]
        LRING = 0
        TURNS = 0
        NMOLS = 0
        NSTEP = 0
        SLV_BUFF = 1.0
        LDPD = 0.1
        FILL = Fill.RINGS0
        ORIGIN = ShapeOrigin.COG
        OFFSET: list[float] = []
        class Layers:
            QUANTITY = 1
            DMIN_SCALING = 1.0
            CAVR_SCALING = 1.0

    class Angle:
        ALPHA = 0.0
        THETA = 0.0

    class Membrane:
        NSIDE = 10
        ZSEP = 0.0

    class Lattice:
        NLATT = 0
        NLATX = 0
        NLATY = 0
        NLATZ = 0

    class Flag:
        FXZ = False
        REV = False
        PIN = False
        WAV = False
        ALIGNZ = False
        SMILES = False
        INPBOX = False
        RANDOM = False


VALIDATED_OPTIONS_FILE_NAME = "input-dump.yaml"

SXYZ = ".xyz"
SPDB = ".pdb"
SDLP = ".dlp"
SDLM = ".dlm"
SGRO = ".gro"
SSML = ".sml"

INPUT_EXTENSIONS = [
    SXYZ,
    SPDB,
    SDLP,
    SDLM,
    SGRO,
    SSML,
]  # , spdb, sdpd]  # supported file extensions so far
OUTPUT_EXTENSIONS = [SXYZ, SPDB, SDLP, SDLM, SGRO]
STRUCTURE_EXTENSIONS = [SXYZ, SPDB, SDLP, SDLM, SGRO]

# AB: default surface XYZ file
FWAV = "config_wav.xyz"
CONFIG_BASE = "CONFIG"
FIELD_BASE = "FIELD"

# AB: default GROMACS INPUT / OUTPUT
# finp = 'config_inp.gro'
# fout = 'config_out.gro'
# fsml = 'smiles.sml'

# AB: default DL_POLY INPUT / OUTPUT
# fcfg = 'CONFIG'
# fhst = 'HISTORY'
# ftrj = 'TRAJOUT'
