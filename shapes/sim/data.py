"""Engine-agnostic value objects for molecular-simulation system setup.

The four value classes - `IonData`, `ComponentData`, `SolventData`, `SaltData` -
each store paths and **derive** their chemistry facts (`resname`/`charge`/`atoms`)
off an `ioports` `Topology`, built once and never mutated. `__init__` obtains the
facts once (reading `Topology.from_file(topfile)`, or taking an injected
`topology=`) and stores them as plain attributes; it parses nothing and runs no
validation. Every actual *check* lives in `SolvatedSystem.validate()`.

This module is the leaf of `shapes.sim`: it depends on `ioports.Topology` only, and
is imported one-way by both `system.py` and the engine backends. It holds no engine
and no plan.
"""

from pathlib import Path
from typing import Literal

from shapes.ioports.iotop import Topology


def _derive(topfile: "Path | None", topology: "Topology | None"):
    """Resolve the (resname, charge, atoms, residue_names) facts of a topology.

    Reads `Topology.from_file(topfile)` - ioports' own suffix registry - unless a
    pre-built `topology` is injected (the test seam `FakeTopology` and the NAMD seam,
    where chemistry comes from a residue lookup rather than a per-component file).
    Exactly one of `topfile` / `topology` is supplied.
    """
    if topology is None:
        if topfile is None:
            raise ValueError("either 'topfile' or 'topology' must be supplied")
        topology = Topology.from_file(topfile)
    return (
        topology.parameters.molecule,
        topology.net_charge,
        len(topology.atoms),
        list(topology.residue_names),
    )


class IonData:
    """A counter-ion / salt ion - engine-neutral, built once."""

    def __init__(self, ion_config: "str | Path", *,
                 topfile: "str | Path | None" = None,
                 topology: "Topology | None" = None):
        # ion_config = single-ion coords seed (gmx -ci); stored absolute (immutable)
        self.ion_config = Path(ion_config).resolve()
        self.topfile = Path(topfile).resolve() if topfile is not None else None
        self.resname, self.charge, self.atoms, self.residue_names = _derive(topfile, topology)

    def __repr__(self) -> str:
        return f"IonData(resname={self.resname!r}, charge={self.charge}, atoms={self.atoms})"

# end of class IonData


class ComponentData:
    """A structure-composing molecule (may carry a counter-ion)."""

    def __init__(self, counterion: "IonData | None" = None, *,
                 counterion_count: 'int | Literal["charge", "match"]' = "charge",
                 #   "charge" (default) -> |q.nmol/z| neutralizing count (valence-aware);
                 #   "match"            -> nmol (bash unset default; == "charge" iff monovalent);
                 #   int                -> explicit count (bash name:count)
                 topfile: "str | Path | None" = None,
                 topology: "Topology | None" = None):
        self.counterion = counterion
        self.counterion_count = counterion_count
        self.topfile = Path(topfile).resolve() if topfile is not None else None
        self.resname, self.charge, self.atoms, self.residue_names = _derive(topfile, topology)

    def __repr__(self) -> str:
        return (f"ComponentData(resname={self.resname!r}, charge={self.charge}, "
                f"atoms={self.atoms}, counterion={self.counterion})")

# end of class ComponentData


class SolventData:
    """The solvent - its topology facts plus the `gmx solvate -cs` seed box."""

    def __init__(self, solvent_box: "str | Path" = "spc216.gro", *,   # -cs seed; GROMACS-only
                 topfile: "str | Path | None" = None,
                 topology: "Topology | None" = None):
        # A bare name ("spc216.gro") is left untouched for gmx to resolve from its
        # share dir; an explicit path (separators or an existing file) is absolutised.
        sb = Path(solvent_box)
        self.solvent_box = sb.resolve() if (sb.parent != Path(".") or sb.exists()) else solvent_box
        self.topfile = Path(topfile).resolve() if topfile is not None else None
        self.resname, self.charge, self.atoms, self.residue_names = _derive(topfile, topology)
        # `charge` is derived for a uniform *Data surface but is informational only:
        # the solvent is NOT part of the electroneutrality check (its molecule count
        # is unknown until the engine solvates).

    def __repr__(self) -> str:
        return f"SolventData(resname={self.resname!r}, solvent_box={self.solvent_box!r})"

# end of class SolventData


class SaltData:
    """A neutral salt as a cation/anion pair plus a pair count (or a molarity)."""

    def __init__(self, cation: IonData, anion: IonData, pairs: int = 0):
        self.cation, self.anion, self.pairs = cation, anion, pairs
        # net-neutral pair (q+ + q- == 0) and pairs >= 0 are checked in validate()

    def molarity(self, cell_volume_nm3: float) -> float:
        """pairs -> mol/L, against the cell volume (1 mol/L = 0.6022 per nm**3)."""
        return self.pairs / (0.6022 * cell_volume_nm3)

    @classmethod
    def from_molarity(cls, cation: IonData, anion: IonData,
                      conc: float, cell_volume_nm3: float) -> "SaltData":
        """Build from a molar concentration, rounding to whole pairs."""
        return cls(cation, anion, round(0.6022 * conc * cell_volume_nm3))

    def __repr__(self) -> str:
        return (f"SaltData(cation={self.cation.resname!r}, "
                f"anion={self.anion.resname!r}, pairs={self.pairs})")

# end of class SaltData
