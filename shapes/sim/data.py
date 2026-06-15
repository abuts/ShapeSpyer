"""Engine-agnostic value objects for molecular-simulation system setup.

This module defines the four value classes - `IonData`, `ComponentData`,
`SolventData` and `SaltData` - that carry the chemistry of a system to be assembled.
The first three derive their facts (`resname` / `charge` / `atoms` / `residue_names`)
off an `ioports` `Topology` via the shared `_TopologyData` base, built once and never
mutated; the constructor parses nothing and runs no validation - every actual check
lives in `SimulationSystem.validate()`.

This is the leaf of `shapes.sim`: it depends on `ioports.Topology` only and is imported
one-way by both `system.py` and the engine backends. It holds no engine and no plan.

Usage
-----
Typical usage example:

    bra = IonData("toppar/single-ionBRA.gro", topfile="toppar/BRA.itp")
    cta = ComponentData(counterion=bra, topfile="toppar/CTA.itp")
    sol = SolventData(topfile="toppar/TIP3.itp")
    salt = SaltData(nat, cla, pairs=100)
"""

from pathlib import Path
from typing import Literal, Self

from shapes.ioports.iotop import Topology


class _TopologyData:
    """Base for value objects that derive their chemistry facts from a `Topology`.

    Resolves the topology once - reading `Topology.from_file(topfile)` (ioports' own
    suffix registry) or taking an injected `topology=` (the test seam `FakeTopology` and
    the NAMD seam) - and stores `topfile`, `resname`, `charge`, `atoms` and
    `residue_names` as plain attributes.
    """

    def __init__(self, *, topfile: str | Path | None = None,
                 topology: Topology | None = None) -> None:
        """Derive and store the topology facts once.

        Parameters
        ----------
        topfile : str | Path | None, default=None, optional
            Topology file (a GROMACS ``.itp``) to read the facts from; None for NAMD.
        topology : Topology | None, default=None, optional
            A pre-built topology supplying the facts directly, skipping the read.
            Exactly one of `topfile` / `topology` is supplied.

        Raises
        ------
        ValueError
            If neither `topfile` nor `topology` is supplied.
        """
        if topology is None:
            if topfile is None:
                raise ValueError("either 'topfile' or 'topology' must be supplied")
            topology = Topology.from_file(topfile)
        self.topfile = Path(topfile).resolve() if topfile is not None else None
        self.resname = topology.parameters.molecule
        self.charge = topology.net_charge
        self.atoms = len(topology.atoms)
        self.residue_names = list(topology.residue_names)

# end of class _TopologyData


class IonData(_TopologyData):
    """A counter-ion / salt ion - engine-neutral, built once.

    Stores the single-ion coordinates seed and, via the base, the ion's topology facts.
    """

    def __init__(self, ion_config: str | Path, *,
                 topfile: str | Path | None = None,
                 topology: Topology | None = None):
        """Build the ion and derive its facts once.

        Parameters
        ----------
        ion_config : str | Path
            Single-ion coordinates seed (the GROMACS ``gmx -ci`` template); stored
            absolute.
        topfile : str | Path | None, default=None, optional
            Topology file (a GROMACS ``.itp``) to read the facts from; None for NAMD.
        topology : Topology | None, default=None, optional
            A pre-built topology supplying the facts directly, skipping the read.
            Exactly one of `topfile` / `topology` is supplied.
        """
        super().__init__(topfile=topfile, topology=topology)
        self.ion_config = Path(ion_config).resolve()

    def __repr__(self) -> str:
        """Return a concise representation of the ion's derived facts."""
        return f"IonData(resname={self.resname!r}, charge={self.charge}, atoms={self.atoms})"

# end of class IonData


class ComponentData(_TopologyData):
    """A structure-composing molecule, optionally carrying a counter-ion.

    Holds the counter-ion (by reference, not by name) and, via the base, the component's
    topology facts.
    """

    def __init__(self, counterion: IonData | None = None, *,
                 counterion_count: int | Literal["charge", "match"] = "charge",
                 topfile: str | Path | None = None,
                 topology: Topology | None = None):
        """Build the component and derive its facts once.

        Parameters
        ----------
        counterion : IonData | None, default=None, optional
            The component's counter-ion, held by reference; None for a zwitterionic /
            neutral component.
        counterion_count : int | Literal["charge", "match"], default="charge"
            How many counter-ions to add: ``"charge"`` gives the valence-aware
            neutralising count ``|q.nmol/z|``; ``"match"`` gives ``nmol`` (one ion per
            molecule, the bash default); an ``int`` is an explicit count.
        topfile : str | Path | None, default=None, optional
            Topology file (a GROMACS ``.itp``) to read the facts from; None for NAMD.
        topology : Topology | None, default=None, optional
            A pre-built topology supplying the facts directly. Exactly one of
            `topfile` / `topology` is supplied.
        """
        super().__init__(topfile=topfile, topology=topology)
        self.counterion = counterion
        self.counterion_count = counterion_count

    def __repr__(self) -> str:
        """Return a concise representation of the component's derived facts."""
        return (f"ComponentData(resname={self.resname!r}, charge={self.charge}, "
                f"atoms={self.atoms}, counterion={self.counterion})")

# end of class ComponentData


class SolventData(_TopologyData):
    """The solvent: its topology facts plus the `gmx solvate -cs` seed box.

    The derived `charge` is informational only - the solvent is not part of the
    electroneutrality check, since its molecule count is unknown until the engine
    solvates.
    """

    def __init__(self, solvent_box: str | Path = "spc216.gro", *,
                 topfile: str | Path | None = None,
                 topology: Topology | None = None):
        """Build the solvent and derive its facts once.

        Parameters
        ----------
        solvent_box : str | Path, default="spc216.gro"
            The ``-cs`` seed for `gmx solvate`. A bare name is left untouched for `gmx`
            to resolve from its share dir; an explicit path (separators or an existing
            file) is absolute.
        topfile : str | Path | None, default=None, optional
            Topology file (a GROMACS ``.itp``) to read the facts from; None for NAMD.
        topology : Topology | None, default=None, optional
            A pre-built topology supplying the facts directly. Exactly one of
            `topfile` / `topology` is supplied.
        """
        super().__init__(topfile=topfile, topology=topology)
        sb = Path(solvent_box)
        self.solvent_box = sb.resolve() if (sb.parent != Path(".") or sb.exists()) else solvent_box

    def __repr__(self) -> str:
        """Return a concise representation of the solvent's facts and seed box."""
        return f"SolventData(resname={self.resname!r}, solvent_box={self.solvent_box!r})"

# end of class SolventData


class SaltData:
    """A neutral salt as a cation/anion pair plus a pair count (or a molarity).

    `pairs` is the single stored truth; the molarity is a view of it against a cell
    volume that belongs to the structure and is passed in (never stored). Unlike the
    other value classes it holds no topology of its own - it composes two `IonData`.
    """

    def __init__(self, cation: IonData, anion: IonData, pairs: int = 0):
        """Build the salt from its ion pair and a pair count.

        Parameters
        ----------
        cation : IonData
            The positive salt ion, held by reference.
        anion : IonData
            The negative salt ion, held by reference.
        pairs : int, default=0
            Number of cation/anion pairs to add. Net-neutrality of the pair and
            ``pairs >= 0`` are checked in `SimulationSystem.validate()`.
        """
        self.cation, self.anion, self.pairs = cation, anion, pairs

    def molarity(self, cell_volume_nm3: float) -> float:
        """Convert the stored pair count to a molar concentration.

        Parameters
        ----------
        cell_volume_nm3 : float
            The cell volume in nm**3 (passed in - it belongs to the structure, not the
            salt).

        Returns
        -------
        float
            The salt concentration in mol/L (using ``1 mol/L = 0.6022 per nm**3``).
        """
        return self.pairs / (0.6022 * cell_volume_nm3)

    @classmethod
    def from_molarity(cls, cation: IonData, anion: IonData,
                      conc: float, cell_volume_nm3: float) -> Self:
        """Build a `SaltData` from a target molar concentration.

        Parameters
        ----------
        cation : IonData
            The positive salt ion.
        anion : IonData
            The negative salt ion.
        conc : float
            Target concentration in mol/L.
        cell_volume_nm3 : float
            The cell volume in nm**3.

        Returns
        -------
        Self
            A new instance whose `pairs` is ``round(0.6022 * conc * cell_volume_nm3)``.
        """
        return cls(cation, anion, round(0.6022 * conc * cell_volume_nm3))

    def __repr__(self) -> str:
        """Return a concise representation of the salt pair and count."""
        return (f"SaltData(cation={self.cation.resname!r}, "
                f"anion={self.anion.resname!r}, pairs={self.pairs})")

# end of class SaltData
