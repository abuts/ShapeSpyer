from enum import Enum, auto

class ShapeName(Enum):
    """For internal use in :class:`shapes.basics.options.Shape` class."""

    RING = auto()
    ROD = auto()
    BALL = auto()
    BALP = auto()
    VES = auto()
    VESP = auto()
    LAT = auto()
    LAT2 = auto()
    LAT3 = auto()
    SMILES = auto()
    WAVES = auto()
    BILAYER = auto()
    DENS = auto()
    MIX = auto()


class Fill(Enum):
    """Describes the options for available patterns for filling the shape
    """
    RINGS0 = auto()
    RINGS = auto()
    FIBO = auto()
    MESH = auto()

class ResNM(Enum):
    ANY = auto()
    ALL = auto()

class ShapeOrigin(Enum):
    COG = auto()
    COM = auto()
    COB = auto()

class DensityNames(Enum):
    ANY = auto()
    ALL = auto()
    NONE = auto()

class Defaults:
    class Input:
        PATH = "."
        FILE = "config_inp.gro"
        BASE = None
        EXT = None
        BOX = None
        IS_BASE = False
    class Output:
        PATH = "."
        FILE = None
        BASE = "config_out"
        EXT = ".gro"
        IS_BASE = True
    class Molecule:
        RESNM = ResNM.ANY
        NAMES = tuple()
        MINT = tuple()
        MEXT = tuple()
        FRACS = tuple()
        MOLIDS = tuple()
        NPICK = tuple()
    class Shape:
        TYPE = ShapeName.RING
        CAVR = 0.25
        LRING = 0
        TURNS = 0
        NMOLS = 0
        LAYERS = (1,1.0,1.0)
        NSTEP = 0
        FILL = Fill.RINGS0
        ORIGIN = ShapeOrigin.COG
        OFFSET = tuple()
    class Angle:
        ALPHA = 0.0
        THETA = 0.0
    class Membrane:
        NSIDE = 10
        ZSEP = 0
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
        ALLIGNZ = False
        SMILES = False
        INPBOX = False
        RANDOM = False
    class Density:
        NAMES = DensityNames.NONE
