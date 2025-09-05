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
        MUST_ADD_MOL_SUFFIXES = True
        MUST_ADD_SHAPE_SUFFIXES = True

    class Molecule:
        RESNM = "ANY"
        NAMES: list[str] = []
        MINT: list[int] = []
        MEXT: list[int] = []
        FRACS: list[list[float]] = []
        MOLIDS: list[int] = []
        MOLID = 1
        NPICK = 1

    class Shape:
        TYPE = ShapeName.SMILES
        CAVR = 0.25
        LRING = 0
        TURNS = 0
        NMOLS = 0
        LAYERS: list[Union[int, float]] = [1, 1.0, 1.0]
        NSTEP = 0
        FILL = Fill.RINGS0
        ORIGIN = ShapeOrigin.COG
        OFFSET: list[float] = []

    class Angle:
        ALPHA = 0.0
        THETA = 0.0

    class Membrane:
        NSIDE = 10
        ZSEP = 0.0

    class Other:
        MIN_DIST = 0.5
        SLV_BUFF = 1.0
        NLATT = 0
        NLATX = 0
        NLATY = 0
        NLATZ = 0
        LDPD = 0.1

    class Flags:
        FXZ = False
        REV = False
        PIN = False
        WAV = False
        ALIGNZ = False
        SMILES = False
        INPBOX = False
        RANDOM = False

    class Density:
        NAMES = ["NONE"]


VALIDATED_OPTIONS_FILE_NAME = "input-dump.yaml"


class SerDesKeys:
    INPUT = "input"

    class Input:
        PATH = "path"
        FILE = "file"
        BASE = "base"
        EXT = "ext"
        BOX = "box"
        IS_BASE = "isbase"

    OUTPUT = "output"

    class Output:
        PATH = "path"
        FILE = "file"
        BASE = "base"
        EXT = "ext"
        IS_BASE = "isbase"

    MOLECULE = "molecule"

    class Molecule:
        RESNM = "resnm"
        NAMES = "names"
        MINT = "mint"
        MEXT = "mext"
        FRACS = "fracs"
        MOLIDS = "molids"
        MOLID = "molid"

    SHAPE = "shape"

    class Shape:
        TYPE = "type"
        CAVR = "radius"
        LRING = "lring"
        TURNS = "turns"
        NMOLS = "nmols"
        LAYERS = "layers"
        FILL = "fill"
        ORIGIN = "origin"
        OFFSET = "offset"

    ANGLE = "angle"

    class Angle:
        ALPHA = "alpha"
        THETA = "theta"

    MEMBRANE = "membrane"

    class Membrane:
        NSIDE = "nside"
        ZSEP = "zsep"

    OTHER = "other"

    class Other:
        MIN_DIST = "minDist"
        SLV_BUFF = "slvBuff"
        NLATT = "nlatt"
        NLATX = "nlatx"
        NLATY = "nlaty"
        NLATZ = "nlatz"
        LDPD = "ldpd"

    FLAGS = "flags"

    class Flags:
        FXZ = "fxz"
        REV = "rev"
        PIN = "pin"
        WAV = "wav"
        ALIGNZ = "alignz"
        SMILES = "smiles"
        INPBOX = "inpbox"
        RANDOM = "random"

    DENSITY = "density"

    class Density:
        NAMES = "names"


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
