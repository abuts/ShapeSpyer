"""The engine-agnostic core of `shapes.sim`.

This module defines `SimulationSystem` - the resolver that holds the declarative state of
a system and turns it into a concrete, validated *plan* (molecule counts,
counter-ion/salt resolution, merge-by-resname, molarity math, name and title) - together
with the `Engine` protocol it depends on. The plan surface (`validate`, `.issues`,
`.ions`, `.basename`, ...) is pure and engine-free, so it is unit-testable with no MD engine
installed; the engine is **injected** and touched only by `setup()`, the one action.

`system.py` imports the leaf `data.py` and declares `Engine` here, beside its sole
consumer, but imports **no** concrete backend - the engine is always supplied from
outside.

Usage
-----
Typical usage example:

    system = SimulationSystem(
        "config.gro", components=[ComponentData(counterion=bra, topfile=cta_itp)],
        salt=SaltData(nat, cla, pairs=100), solvent=SolventData(topfile=tip3_itp),
        engine=GromacsEngine())
    coordinates, topology = system.setup(outdir="equil")
"""

from pathlib import Path
from typing import NamedTuple, Protocol

from shapes.ioports.iogro import groFile

from shapes.sim.data import ComponentData, IonData, SaltData, SolventData

# charges are floats; compare against a small tolerance rather than exact zero
_EPS = 1.0e-9


class Issue(NamedTuple):
    """One validation problem: which inputs are wrong, and the error describing it.

    A lightweight ``(attrs, error)`` pair (index 0 / index 1). `SimulationSystem.issues`
    returns a list of these; `validate()` raises ``issues[0].error``.

    Attributes
    ----------
    attrs : list[str]
        Dotted attribute path(s) into the `SimulationSystem` naming the offending
        input(s) - e.g. ``["components.0.charge", "components.0.counterion.charge"]``. A
        single check may implicate several (electroneutrality spans every charged
        component and its counter-ion).
    error : Exception
        The exception `validate()` raises for this problem.
    """

    attrs: list[str]
    error: Exception


class Engine(Protocol):
    """Backend-neutral contract `SimulationSystem.setup()` and the project layer depend on.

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


class SimulationSystem:
    """An equilibration-ready molecular system: a bare structure + its ions/solvent.

    Holds the declarative inputs (structure, components, optional salt, solvent, engine)
    and resolves them into a validated *plan*. The plan surface is pure (no MD engine);
    the injected engine is touched only by `setup()`, which validates, runs the engine,
    verifies the result, and writes the coordinate + topology pair.

    Why this layer exists (between the `*Data` and the `Engine`)
    -----------------------------------------------------------
    `Engine.setup_equil()` takes an *already-resolved* plan - ordered ``(component,
    count)`` pairs and a ``resname -> (ion, total)`` map - not the raw `*Data`. Something
    must turn the declarative inputs into that plan before the engine runs: read the
    structure for exact per-resname counts, resolve each counter-ion count across its
    three modes, merge counter-ions and salt by resname, do the molarity<->count math,
    derive the name/title, and prove the solute is electroneutral. That bookkeeping is
    **engine-independent** (a non-neutral system is invalid for any backend) and is the
    bulk of what the bash did in shell, so it is written **once here, above the engine**.
    Collapsing to a straight ``*Data -> Engine`` call would force that logic either into
    every backend (refattening each engine with chemistry, losing the gmx-free testable
    surface) or into every caller (the CLIs, the notebook, the `project` adapter) - so the
    resolver stays. It is a class rather than free functions because the state is real:
    `set_salt_molarity` mutates against the cell volume, the structure read caches, and
    callers pass a single object around.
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

    # ── validation: collect-all (.issues) + the single raising gate (validate) ──

    @property
    def issues(self) -> list[Issue]:
        """Every engine-independent validation problem, collected without raising.

        The non-raising twin of `validate()` (design §5.5): it runs *all* the checks and
        returns one `Issue` per failure - the offending attribute path(s) plus the
        exception - instead of stopping at the first. An empty list means the plan is
        valid. Safe to poll continuously (e.g. live GUI feedback): even a missing or
        unparsable structure ``.gro`` is reported as an `Issue` on ``"structure"`` rather
        than propagating, and the count-free chemistry checks still run when it is.

        Returns
        -------
        list[Issue]
            One `Issue` per failed check, in check order; ``issues[0]`` is exactly what
            `validate()` raises.
        """
        found: list[Issue] = []

        # the structure read underpins every count-dependent check; if the .gro cannot be
        # read, record that and fall back to the count-free chemistry checks only
        counts: dict[str, int] | None = None
        try:
            counts = self.molecule_counts
            if not self.cell_volume_nm3 > 0.0:
                found.append(Issue(
                    ["structure"],
                    ValueError(f"structure '{self.structure}' has a degenerate (zero) box")))
        except Exception as err:               # .issues must never raise - report the read
            found.append(Issue(["structure"], err))

        found += self._membership_issues(counts)
        for i, c in enumerate(self.components):
            found += self._component_issues(i, c, counts)
        found += self._salt_issues()
        if counts is not None:
            found += self._electroneutrality_issues(counts)
        return found

    def validate(self) -> None:
        """Collect every pre-engine problem, then raise the first (design §5.5).

        The single authoritative gate, run once by `setup()`. It defers to `issues` -
        which fills out *all* problems without raising - then raises the first, so a
        caller that wants them all (e.g. the CLI) reads `issues` directly instead.

        Raises
        ------
        Exception
            ``issues[0].error`` - a `ValueError` for a chemistry / structure problem (its
            message names the offending species / pair), or whatever reading the
            structure raised.
        """
        found = self.issues
        if found:
            raise found[0].error

    def _ion_objects(self) -> list[IonData]:
        """Every counter-ion + salt `IonData` (for resname-level checks; needs no counts)."""
        ions = [c.counterion for c in self.components if c.counterion is not None]
        if self.salt is not None:
            ions += [self.salt.cation, self.salt.anion]
        return ions

    def _membership_issues(self, counts: dict[str, int] | None) -> list[Issue]:
        """Cross-object checks: unique resnames, components-only, component/ion clash."""
        found: list[Issue] = []
        comp_resnames = {c.resname for c in self.components}
        if len(comp_resnames) != len(self.components):
            found.append(Issue(
                ["components"], ValueError("duplicate component resnames in the system")))
        if counts is not None:
            extra = set(counts) - comp_resnames
            if extra:
                found.append(Issue(
                    ["structure", "components"],
                    ValueError(f"structure is not components-only; unexpected residues: "
                               f"{sorted(extra)}")))
        clash = comp_resnames & {ion.resname for ion in self._ion_objects()}
        if clash:
            found.append(Issue(
                ["components", "salt"],
                ValueError(f"component/ion resname clash: {sorted(clash)}")))
        return found

    def _component_issues(self, i: int, c: ComponentData,
                          counts: dict[str, int] | None) -> list[Issue]:
        """Every check scoped to one component (and its counter-ion), in bash order."""
        found: list[Issue] = []
        base = f"components.{i}"
        # resname present in structure & nmol >= 1
        if counts is not None and c.resname not in counts:
            found.append(Issue(
                [f"{base}.resname"],
                ValueError(f"component '{c.resname}' is absent from the structure")))
        elif counts is not None and counts[c.resname] < 1:
            found.append(Issue(
                [f"{base}.resname"],
                ValueError(f"component '{c.resname}' has no molecules in the structure")))
        # single-residue & parameters.molecule == residue_names[0]
        if len(set(c.residue_names)) != 1 or c.resname != c.residue_names[0]:
            found.append(Issue(
                [f"{base}.residue_names", f"{base}.resname"],
                ValueError(f"component '{c.resname}' must be single-residue with a matching "
                           f"moleculetype; got residues {c.residue_names}")))
        # charged => counter-ion
        if abs(c.charge) > _EPS and c.counterion is None:
            found.append(Issue(
                [f"{base}.charge", f"{base}.counterion"],
                ValueError(f"charged component '{c.resname}' (q={c.charge}) needs a "
                           f"counter-ion")))
        # counter-ion sign &, for the valence-aware mode, integer divisibility
        if c.counterion is not None and abs(c.charge) > _EPS:
            z = c.counterion.charge
            if c.charge * z >= 0.0:
                found.append(Issue(
                    [f"{base}.charge", f"{base}.counterion.charge"],
                    ValueError(f"counter-ion '{c.counterion.resname}' (z={z}) does not "
                               f"oppose component '{c.resname}' (q={c.charge})")))
            elif (c.counterion_count == "charge" and counts is not None
                    and c.resname in counts):
                ratio = c.charge * counts[c.resname] / z
                if abs(ratio - round(ratio)) > _EPS:
                    found.append(Issue(
                        [f"{base}.charge", f"{base}.counterion.charge",
                         f"{base}.counterion_count"],
                        ValueError(f"component '{c.resname}' charge is not neutralisable by "
                                   f"an integer number of '{c.counterion.resname}' ions")))
        return found

    def _salt_issues(self) -> list[Issue]:
        """Salt-pair checks: net-neutral pair, non-negative pair count."""
        if self.salt is None:
            return []
        found: list[Issue] = []
        if abs(self.salt.cation.charge + self.salt.anion.charge) > _EPS:
            found.append(Issue(
                ["salt.cation.charge", "salt.anion.charge"],
                ValueError(f"salt pair is not net-neutral: {self.salt.cation.resname} "
                           f"({self.salt.cation.charge}) + {self.salt.anion.resname} "
                           f"({self.salt.anion.charge})")))
        if self.salt.pairs < 0:
            found.append(Issue(
                ["salt.pairs"],
                ValueError(f"salt pair count must be >= 0, got {self.salt.pairs}")))
        return found

    def _electroneutrality_issues(self, counts: dict[str, int]) -> list[Issue]:
        """Prove the prepared SOLUTE data (components + counter-ions + salt) is neutral.

        Sums ``q.nmol`` over the components and ``z.count`` over the resolved ions; the
        solvent is deliberately excluded (its count exists only after solvation) and salt
        pairs are net-neutral by construction. Returns a single itemised `Issue` - a
        per-pair residual flagging the offending pair(s) - or none.

        Parameters
        ----------
        counts : dict[str, int]
            Per-resname molecule counts of the structure.

        Returns
        -------
        list[Issue]
            ``[Issue]`` if the solute carries a net charge, else ``[]``. Bails out early
            (``[]``) when a component is absent or a counter-ion is uncharged - both are
            reported by the dedicated checks above.
        """
        total = 0.0
        offenders: list[str] = []
        attrs: list[str] = []
        for i, c in enumerate(self.components):
            if c.resname not in counts:
                return []                          # absent component already reported
            nmol = counts[c.resname]
            attrs.append(f"components.{i}.charge")
            residual = c.charge * nmol
            line = f"component {c.resname} ({c.charge:+g}*{nmol} = {c.charge * nmol:+g})"
            if c.counterion is not None:
                z = c.counterion.charge
                if z == 0:
                    return []                      # opposing-sign check already reported
                count = self._counterion_count(c, nmol)
                residual += z * count
                attrs.append(f"components.{i}.counterion.charge")
                line += (f" + counter-ion {c.counterion.resname} "
                         f"({z:+g}*{count} = {z * count:+g})")
            total += residual
            if abs(residual) > _EPS:
                offenders.append(f"{line} -> {residual:+g} uncompensated")
        # salt contributes pairs*(q+ + q-) == 0 by construction (checked in _salt_issues)

        if abs(total) > _EPS:
            detail = "; ".join(offenders) if offenders else f"net charge {total:+g}"
            return [Issue(
                attrs,
                ValueError(f"system is not electroneutral: {detail}. Set "
                           f"`counterion_count='charge'` or an explicit count."))]
        return []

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

# end of class SimulationSystem
