"""The engine-agnostic core of `shapes.sim`.

This module defines `SolvatedSystem` - the resolver that holds the declarative state of
a system and turns it into a concrete, validated *plan* (molecule counts,
counter-ion/salt resolution, merge-by-resname, molarity math, name and title) - together
with the `Engine` protocol it depends on. The plan surface (`validate`, `.ions`,
`.basename`, ...) is pure and engine-free, so it is unit-testable with no MD engine
installed; the engine is **injected** and touched only by `setup()`, the one action.

`system.py` imports the leaf `data.py` and declares `Engine` here, beside its sole
consumer, but imports **no** concrete backend - the engine is always supplied from
outside.

Usage
-----
Typical usage example:

    system = SolvatedSystem(
        "config.gro", components=[ComponentData(counterion=bra, topfile=cta_itp)],
        salt=SaltData(nat, cla, pairs=100), solvent=SolventData(topfile=tip3_itp),
        engine=GromacsEngine())
    coordinates, topology = system.setup(outdir="equil")
"""

from pathlib import Path
from typing import Protocol

from shapes.ioports.iogro import groFile

from shapes.sim.data import ComponentData, IonData, SaltData, SolventData

# charges are floats; compare against a small tolerance rather than exact zero
_EPS = 1.0e-9


class Engine(Protocol):
    """Backend-neutral contract `SolvatedSystem.setup()` and the project layer depend on.

    Coarse on purpose: `setup_equil()` takes the engine-neutral *plan* and returns
    artifact paths. The backend chooses the order, the formats, and whether coordinates
    and topology are one file or two - none of which reaches `setup()`.

    Notes
    -----
    Precondition: `setup_equil()` WRITES the `.top` with relative `toppar/<name>.itp`
    `#include`s but does NOT create them; a `toppar/` directory holding each referenced
    `.itp` must be staged beside the output `.top` by the caller for the result to run.
    """

    def setup_equil(
        self,
        structure: Path,
        molecules: list[tuple[ComponentData, int]],
        ions: dict[str, tuple[IonData, int]],
        solvent: SolventData,
        *,
        forcefield: Path | None,
        title: str,
        outdir: Path,
        basename: str,
    ) -> dict[str, Path]:
        """Realise the solvated, ionized system; return the artifact paths.

        Parameters
        ----------
        structure : Path
            Bare-solute coordinates from `shape`.
        molecules : list[tuple[ComponentData, int]]
            Ordered components paired with their molecule counts.
        ions : dict[str, tuple[IonData, int]]
            Resname -> (ion, total count), with counter-ions and salt already merged.
        solvent : SolventData
            The solvent to add.
        forcefield : Path | None
            Deferred force-field include (placed by Analysis), or None.
        title : str
            The ``[ system ]`` title.
        outdir : Path
            Output directory for the artifact pair.
        basename : str
            Base name for the output files.

        Returns
        -------
        dict[str, Path]
            Mapping with ``"coordinates"`` and ``"topology"`` keys.
        """
        ...

    def count_residues(self, coordinates: Path, resname: str) -> int:
        """Count molecules of `resname` in a coordinate file.

        Parameters
        ----------
        coordinates : Path
            The coordinate file to read.
        resname : str
            The residue species to count.

        Returns
        -------
        int
            The number of molecules of that species.
        """
        ...

# end of class Engine


class SolvatedSystem:
    """A solvated, charge-balanced molecular system ready for simulation.

    Holds the declarative inputs and resolves them into a validated plan. The plan
    surface is pure (no MD engine); the injected engine is touched only by `setup()`,
    which validates, runs the engine, verifies the result, and writes the
    coordinate + topology pair.
    """

    def __init__(
        self,
        structure: str | Path,
        components: list[ComponentData],
        *,
        salt: SaltData | None = None,
        solvent: SolventData,
        forcefield: str | Path | None = None,
        engine: Engine,
    ) -> None:
        """Initialise the system from its declarative inputs.

        Parameters
        ----------
        structure : str | Path
            Bare-component ``.gro`` from `shape`.
        components : list[ComponentData]
            The structure-composing molecules (one entry per distinct species).
        salt : SaltData | None, default=None, optional
            Optional salt to add (settable after construction, e.g. by the CLI).
        solvent : SolventData
            The solvent to add (keyword-only, required).
        forcefield : str | Path | None, default=None, optional
            Deferred force-field include; Analysis fills it.
        engine : Engine
            The backend, injected by the caller (keyword-only, required; no core
            default).
        """
        self.structure = structure
        self.components = components
        self.salt = salt
        self.solvent = solvent
        self.forcefield = forcefield
        self._engine = engine
        # cached structure facts (read once, lazily)
        self._counts: dict[str, int] | None = None
        self._volume: float | None = None

    # ── structure read (ioports, not the MD engine - so still part of the pure surface) ──

    def _read_structure(self) -> None:
        """Read the structure ``.gro`` once, caching per-resname counts and the volume."""
        if self._counts is None:
            gro = groFile(str(Path(self.structure).resolve()))
            self._counts = gro.molecule_counts
            self._volume = gro.cell_volume_nm3

    @property
    def molecule_counts(self) -> dict[str, int]:
        """dict[str, int]: exact per-resname molecule counts of the structure."""
        self._read_structure()
        return dict(self._counts)

    @property
    def cell_volume_nm3(self) -> float:
        """float: cell volume of the structure box, in nm**3."""
        self._read_structure()
        return self._volume

    # ── counter-ion / salt resolution ──

    def _counterion_count(self, component: ComponentData, nmol: int) -> int:
        """Resolve a component's counter-ion count for the three count modes.

        Parameters
        ----------
        component : ComponentData
            The component whose counter-ion count is wanted.
        nmol : int
            The number of molecules of that component in the structure.

        Returns
        -------
        int
            The number of counter-ions: the explicit ``int``; ``nmol`` for ``"match"``;
            or the valence-aware ``|q.nmol/z|`` for ``"charge"``.

        Raises
        ------
        TypeError
            If `counterion_count` is a bool.
        ValueError
            If `counterion_count` is an unrecognised string.
        """
        mode = component.counterion_count
        if isinstance(mode, bool):  # guard: bool is an int subtype
            raise TypeError(f"invalid counterion_count: {mode!r}")
        if isinstance(mode, int):
            return mode                                   # explicit count
        if mode == "match":
            return nmol                                   # one ion per molecule (bash default)
        if mode == "charge":
            z = component.counterion.charge               # valence-aware |q.nmol/z|
            return round(abs(component.charge * nmol / z))
        raise ValueError(f"invalid counterion_count: {mode!r}")

    @property
    def ions(self) -> dict[str, tuple[IonData, int]]:
        """Merge counter-ions and salt **by resname**, summing counts.

        Two *distinct* `IonData` for one species still collapse to one summed count
        (holding the same object is an optimisation, not a correctness invariant).

        Returns
        -------
        dict[str, tuple[IonData, int]]
            Resname -> (kept-first ion object, total count), insertion-ordered:
            components' counter-ions first (in component order), then the salt cation
            and anion.
        """
        counts = self.molecule_counts
        merged: dict[str, tuple[IonData, int]] = {}

        def add(ion: IonData, n: int) -> None:
            if ion.resname in merged:
                kept, total = merged[ion.resname]
                merged[ion.resname] = (kept, total + n)      # keep-first object, sum counts
            else:
                merged[ion.resname] = (ion, n)

        for c in self.components:
            if c.counterion is not None:
                add(c.counterion, self._counterion_count(c, counts[c.resname]))
        if self.salt is not None:
            add(self.salt.cation, self.salt.pairs)
            add(self.salt.anion, self.salt.pairs)
        return merged

    # ── salt molarity views ──

    @property
    def salt_molarity(self) -> float:
        """Report the achieved salt molarity, resolved against the cell volume.

        Returns
        -------
        float
            The salt concentration in mol/L.

        Raises
        ------
        ValueError
            If no salt is set on this system.
        """
        if self.salt is None:
            raise ValueError("no salt set on this system")
        return self.salt.molarity(self.cell_volume_nm3)

    def set_salt_molarity(self, conc: float) -> None:
        """Set `salt.pairs` from a target molar concentration and the cell volume.

        Parameters
        ----------
        conc : float
            Target salt concentration in mol/L.

        Raises
        ------
        ValueError
            If no salt is set on this system.
        """
        if self.salt is None:
            raise ValueError("no salt set on this system")
        self.salt = SaltData.from_molarity(
            self.salt.cation, self.salt.anion, conc, self.cell_volume_nm3)

    # ── derived descriptive name + title (derived ONCE from the resolved composition) ──

    @property
    def basename(self) -> str:
        """Derive the descriptive system name - components, then ions, then solvent.

        Mirrors the bash ``TNAME`` (e.g. ``CTA168-BRA336-wTIP3``): each component as
        ``<resname><count>``, then each ion with a positive count, then
        ``-w<solvent resname>``.

        Returns
        -------
        str
            The derived base name.
        """
        counts = self.molecule_counts
        parts = [f"{c.resname}{counts[c.resname]}" for c in self.components]
        parts += [f"{ion.resname}{n}" for ion, n in self.ions.values() if n > 0]
        return "-".join(parts) + f"-w{self.solvent.resname}"

    @property
    def title(self) -> str:
        """str: the ``[ system ]`` title, a readable summary of the composition."""
        counts = self.molecule_counts
        solutes = ", ".join(f"{c.resname} ({counts[c.resname]})" for c in self.components)
        ions = ", ".join(f"{ion.resname} ({n})" for ion, n in self.ions.values() if n > 0)
        title = solutes
        if ions:
            title += f" with {ions}"
        title += f" in {self.solvent.resname}"
        return title

    # ── the single authoritative gate ──

    def validate(self) -> None:
        """Run every pure, engine-independent pre-engine check (design §5.5).

        Verifies the structure box, that the input is components-only with each
        component present exactly once, that there is no component/ion resname clash,
        and - per component - single-residue / moleculetype coincidence, presence,
        ``nmol >= 1``, charged-implies-counter-ion, counter-ion sign and divisibility;
        then the salt pair neutrality and ``pairs >= 0``, and finally solute
        electroneutrality.

        Raises
        ------
        ValueError
            If any check fails. The message identifies the offending species / pair.
        """
        counts = self.molecule_counts
        comp_resnames = {c.resname for c in self.components}

        # structure: box non-zero (parsing / header==lines is enforced by groFile)
        if not self.cell_volume_nm3 > 0.0:
            raise ValueError(f"structure '{self.structure}' has a degenerate (zero) box")

        # input is components-only, and every component is present exactly once
        if len(comp_resnames) != len(self.components):
            raise ValueError("duplicate component resnames in the system")
        extra = set(counts) - comp_resnames
        if extra:
            raise ValueError(f"structure is not components-only; unexpected residues: {sorted(extra)}")

        ion_resnames = {ion.resname for ion, _ in self.ions.values()}
        clash = comp_resnames & ion_resnames
        if clash:
            raise ValueError(f"component/ion resname clash: {sorted(clash)}")

        for c in self.components:
            # resname present in structure
            if c.resname not in counts:
                raise ValueError(f"component '{c.resname}' is absent from the structure")
            # nmol >= 1
            if counts[c.resname] < 1:
                raise ValueError(f"component '{c.resname}' has no molecules in the structure")
            # single-residue & parameters.molecule == residue_names[0]
            if len(set(c.residue_names)) != 1 or c.resname != c.residue_names[0]:
                raise ValueError(
                    f"component '{c.resname}' must be single-residue with a matching "
                    f"moleculetype; got residues {c.residue_names}")
            # charged => counter-ion
            if abs(c.charge) > _EPS and c.counterion is None:
                raise ValueError(
                    f"charged component '{c.resname}' (q={c.charge}) needs a counter-ion")
            # counter-ion sign & divisibility (for the valence-aware mode)
            if c.counterion is not None and abs(c.charge) > _EPS:
                z = c.counterion.charge
                if c.charge * z >= 0.0:
                    raise ValueError(
                        f"counter-ion '{c.counterion.resname}' (z={z}) does not oppose "
                        f"component '{c.resname}' (q={c.charge})")
                if c.counterion_count == "charge":
                    ratio = c.charge * counts[c.resname] / z
                    if abs(ratio - round(ratio)) > _EPS:
                        raise ValueError(
                            f"component '{c.resname}' charge is not neutralisable by an "
                            f"integer number of '{c.counterion.resname}' ions")

        # salt: pair neutral; pairs >= 0
        if self.salt is not None:
            if abs(self.salt.cation.charge + self.salt.anion.charge) > _EPS:
                raise ValueError(
                    f"salt pair is not net-neutral: {self.salt.cation.resname} "
                    f"({self.salt.cation.charge}) + {self.salt.anion.resname} "
                    f"({self.salt.anion.charge})")
            if self.salt.pairs < 0:
                raise ValueError(f"salt pair count must be >= 0, got {self.salt.pairs}")

        self._check_electroneutrality(counts)

    def _check_electroneutrality(self, counts: dict[str, int]) -> None:
        """Prove the prepared SOLUTE data (components + counter-ions + salt) is neutral.

        Sums ``q.nmol`` over the components and ``z.count`` over the resolved ions; the
        solvent is deliberately excluded (its count exists only after solvation). Salt
        pairs are net-neutral by construction so never contribute.

        Parameters
        ----------
        counts : dict[str, int]
            Per-resname molecule counts of the structure.

        Raises
        ------
        ValueError
            If the solute is not electroneutral. The message is itemised: it reports a
            per-pair residual ``q.nmol + z.count`` and flags the offending pair(s).
        """
        total = 0.0
        offenders = []
        for c in self.components:
            nmol = counts[c.resname]
            residual = c.charge * nmol
            line = f"component {c.resname} ({c.charge:+g}*{nmol} = {c.charge * nmol:+g})"
            if c.counterion is not None:
                count = self._counterion_count(c, nmol)
                z = c.counterion.charge
                residual += z * count
                line += (f" + counter-ion {c.counterion.resname} "
                         f"({z:+g}*{count} = {z * count:+g})")
            total += residual
            if abs(residual) > _EPS:
                offenders.append(f"{line} -> {residual:+g} uncompensated")
        # salt contributes pairs*(q+ + q-) == 0 by construction (checked in validate)

        if abs(total) > _EPS:
            detail = "; ".join(offenders) if offenders else f"net charge {total:+g}"
            raise ValueError(
                f"system is not electroneutral: {detail}. Set `counterion_count='charge'` "
                f"or an explicit count.")

    # ── the one action - the only place the engine runs ──

    def setup(self, outdir: str | Path = ".", *, basename: str | None = None) -> list[Path]:
        """Validate, run the engine, verify, and return the written artifact paths.

        Produces exactly two files, ``<basename>.gro`` and ``<basename>.top``; no
        ``.itp`` copied, no scratch left behind.

        Parameters
        ----------
        outdir : str | Path, default="."
            Output directory. Resolved to an absolute path before the engine runs.
        basename : str | None, default=None, optional
            Output base name; defaults to the derived `basename`.

        Returns
        -------
        list[Path]
            ``[coordinates, topology]`` - the written ``.gro`` and ``.top`` paths.
        """
        self.validate()
        outdir = Path(outdir).resolve()            # resolve BEFORE the engine cd's into its workdir
        counts = self.molecule_counts
        arts = self._engine.setup_equil(
            Path(self.structure).resolve(),        # absolutise every path at the engine boundary
            [(c, counts[c.resname]) for c in self.components],   # ordered + counts
            self.ions, self.solvent,
            forcefield=Path(self.forcefield).resolve() if self.forcefield else None,
            title=self.title, outdir=outdir, basename=basename or self.basename)
        self._verify(arts, counts)
        return [arts["coordinates"], arts["topology"]]

    def _verify(self, arts: dict[str, Path], counts: dict[str, int]) -> None:
        """Post-engine guards: solvent present, and solute counts unchanged vs. input.

        Parameters
        ----------
        arts : dict[str, Path]
            The engine's artifacts, with ``"coordinates"`` and ``"topology"`` keys.
        counts : dict[str, int]
            The input-structure per-resname molecule counts to check against.

        Raises
        ------
        RuntimeError
            If solvation produced no solvent, or a solute count changed.
        """
        coords = arts["coordinates"]
        if self._engine.count_residues(coords, self.solvent.resname) < 1:
            raise RuntimeError("solvation produced no solvent molecules")
        for c in self.components:
            got = self._engine.count_residues(coords, c.resname)
            if got != counts[c.resname]:
                raise RuntimeError(
                    f"solute '{c.resname}' count changed: {counts[c.resname]} -> {got}")

# end of class SolvatedSystem
