# `shapes.sim` — a small Python library for molecular-simulation system setup

**Status:** draft for discussion (rev. 12) · **Scope:** replace `gmx-setup-equil.bsh`,
`gmx-setup-multi.bsh`, `gmx-add-ions-solv.bsh` with one **engine-agnostic** Python package — GROMACS
first, NAMD a planned second backend — usable from CLIs, notebooks, and the `project` layer.

---

## 1. The problem

The Shapespyer geometry tool (`shape`) produces a **bare-component** `.gro` — just the molecules
that compose the structure, with no counter-ions, salt, solvent, or GROMACS topology. Three bash
scripts bridge that gap to a runnable system:

| Script | Role |
| --- | --- |
| `gmx-add-ions-solv.bsh` | primitive: insert one ion species / solvate (wraps `gmx insert-molecules`, `gmx solvate`) |
| `gmx-setup-equil.bsh` | orchestrator for a **single** component |
| `gmx-setup-multi.bsh` | orchestrator for **N** components |

They do their bookkeeping in shell — the root of every caveat in §8 (substring miscounts, user-typed
atom counts, column-exact `sed`, silent `-try` shortfalls, name mismatches, temp-file litter, no
Windows). We want **one small Python package**, driven identically from thin CLIs, Jupyter notebooks,
and the `project` layer (`SampleModel.assemble()`, which today shells out to the bash) — retiring
those caveats in the process.

---

## 2. Mindset (design principles)

1. **Small, typed surface.** One package `shapes/sim/`: four **value classes** (`ComponentData`,
   `IonData`, `SolventData`, `SaltData` — paths + derived chemistry) and one **resolver**
   `SimulationSystem`, all engine-agnostic, plus one or more **engine backends** behind a small protocol
   (`GromacsEngine` first). No file managers, no `Lipid`/`Surfactant` subtypes, no resolver protocol.

2. **Objects by reference, not foreign keys.** An ion is one `IonData`; a component holds it as its
   `counterion`, the salt holds it as `cation`/`anion` — the *same object*, not a name string. This
   makes a whole class of name-resolution checks structurally impossible (§5.5) and lets errors point
   at the actual offending pair (§5.5 electroneutrality). Holding the *same object* is an
   **optimisation, not a correctness invariant**: `ions` merges counter-ion + salt counts by **resname**
   (§5.4), so two *distinct* `IonData` for one species still collapse to one summed count; the GROMACS
   engine likewise composes its `#include` lines deduped by resname (§6.1). Holding the same object just
   spares the merge — it is never required for correctness.

3. **Declarative state, single action.** `SimulationSystem` holds the state; `setup()` is the one
   action. Single- and N-component setup are the *same method* differing only in how many
   `ComponentData` you pass, so **one** `gmx-setup-equil` CLI covers N ≥ 1 — the bash
   `setup-equil` (N=1) / `setup-multi` (N>1) split does **not** survive into Python (no
   `setup-multi` twin).

4. **Plan vs. execute, in one class.** `SimulationSystem`'s validations and derivations (`validate()`,
   `.ions`, `.basename`) are pure and engine-free; the engine is **injected** and touched
   only by `setup()`, so the whole plan surface is unit-testable with no MD engine installed.

5. **Output is filesystem artifacts.** `setup()` writes the coordinate + topology pair and returns the
   paths — nothing more. No stateful "system" object to thread through later calls.

6. **Names model the real world.** The molecules composing a structure are **components** (the word
   `smiles`/`shape` use). A component may carry a counter-ion. The descriptive name is derived
   **once** from the resolved composition — not twice and cross-checked as the bash does (`TNAME` vs
   `CNAME`).

7. **Strict dependency direction.**

   ```
   scripts/gmx_*.py ─┐
                     ├──▶ shapes.sim ──▶ shapes.ioports (groFile/ITPTopology; PDB/PSF for NAMD)
   shapes.project ───┘
   ```

   `shapes.sim` **must not import `shapes.project`** — `project` depends on `sim`, never the reverse.
   CLIs build the `*Data` off a `toppar/` directory; the `project → sim` adapter lives **in `project`**
   (§6.2).

8. **Engine-agnostic by design, GROMACS first.** The core knows chemistry, not file formats; each MD
   engine is a backend behind a coarse **operations protocol** (§6). The engine is **injected** into
   `SimulationSystem` — the core never defaults to a concrete backend — so a `NamdEngine` can drop in
   later without touching the core or the `project` interface. Only the GROMACS backend requires `gmx`
   on PATH. The `scripts/gmx_*.py` CLIs are deliberately **GROMACS-only** (the `gmx_` prefix + a
   hardwired `GromacsEngine()`); a later NAMD effort adds *parallel* thin scripts
   (`scripts/namd_setup_equil.py`) reusing the same core. The scripts split by engine; the library does
   not.

---

## 3. What exists (reuse) vs. what's missing (build)

**Reuse (the GROMACS backend's IO):**

| Asset | Location | Use |
| --- | --- | --- |
| `groFile` | `shapes/ioports/iogro.py` | molecule-aware `.gro` read (`readInMolsTot`/`readInMols`) → per-species `MolSet`s (`.sname` resname, `.nitems` count) — the raw material for **exact-resname counts** (replaces `grep -c`); fills a `CellParameters` whose `.volume()` gives the cell volume |
| `CellParameters` | `shapes/ioports/ioframe.py` | `.volume()` (ortho + triclinic) over the `.gro` box vectors → the cell volume in nm³ for the molarity math (§5.2) |
| `ITPTopology` | `shapes/ioports/iotop.py` | parse `.itp` for **atoms-per-molecule** (`len(atoms)`), **net charge** (`sum(a.charge)`), the **`[moleculetype]` name** |
| `PSFTopology` | `shapes/ioports/iotop.py` | NAMD's sibling on the same `Topology` base — same `.atoms` (per-atom `.charge`) and segment-name accessors |

**No topology parser lives in `sim`.** `ITPTopology`/`PSFTopology` already parse everything the plan
needs, and expose it on the `Topology` base: the `[moleculetype]`/segment name is `parameters.molecule`
and the atom count is `len(atoms)` — both used **directly**, no `sim`-side wrapper. The only missing
convenience is a **net-charge** reduction, added once to the `Topology` **base** in `iotop.py`, so ITP
and PSF gain it together:

```python
# shapes/ioports/iotop.py — one accessor on class Topology (ITPTopology + PSFTopology inherit it)
@property
def net_charge(self) -> float: return sum(a.charge for a in self.atoms)
```

`net_charge` **relies on a `Topology` contract** we already depend on elsewhere: every `atoms` entry
carries a per-atom `.charge` (`TopAtom.charge`). We don't re-validate it — it is ioports' job to populate
it; `net_charge` is just the reduction over it. It sums over **whatever atoms the topology holds**: for a
single-component `.itp` that is the molecule's net charge; for a whole-system `.psf` it is the system net
charge — the *same* summation, no special-casing, so a backend that hands `sim` a system-level PSF gets a
sensible number from the identical property.

`sim` then **parses nothing**: the `*Data` hold a `topfile: Path` and read `resname`/`charge`/`atoms`
straight off `Topology.from_file(self.topfile)` — **ioports' own** factory, a suffix registry already
in `iotop.py` (`.itp` → `ITPTopology`, `.psf` → `PSFTopology`). `resname` is `parameters.molecule`,
`charge` is `net_charge`, `atoms` is `len(atoms)` — all available on a NAMD topology unchanged, which is
what makes the core engine-agnostic.

**One `.gro` convenience to build.** Unlike the topology side, the counts/volume the plan needs are
*computed* by `groFile` but not *exposed* as clean accessors. `readInMolsTot` uses a **dict-in /
mutate-passed-containers** API: the caller pre-builds `{"header", "molsinp", "simcell", "resnames",
"resids", "lscale"}`, the read fills the `molsinp` list with per-species `MolSet`s and populates the
`simcell` `CellParameters`. The per-resname counts and the volume are then a trivial reduction —
`{m.sname: m.nitems for m in molsinp}` and `simcell.volume()` — but **no `molecule_counts: dict`,
`count_residues(resname) -> int`, or `cell_volume_nm3` accessor exists today**. Add these three thin
convenience reads to `groFile` (mirroring the `net_charge` addition to `Topology`), so `sim` stays
parse-free and reuses ioports for *all* coordinate facts rather than re-implementing the `readInMolsTot`
dance inline. `count_residues` (the engine's verify primitive, §6) is the same one-species reduction
applied to an output `.gro`. This is the only ioports gap the design relies on beyond `net_charge`; it is
called out in the build order (§11).

**Build:** the `shapes/sim/` package — the engine-agnostic core (the four `*Data` + `SimulationSystem`)
and the `GromacsEngine` backend with its topology-render helper.

> `shapes.project.core` already models the chemistry for the GUI (`Component`, `Ion`, `Solvent`,
> `AssetsLib`, `SampleModel`). `shapes.sim` does **not** depend on these; `project` adapts them into the
> `*Data` (names + paths) (§6.2).

---

## 4. Package layout

```
shapes/sim/
  __init__.py
  data.py      # the four value classes — engine-agnostic, depend on ioports.Topology only. Leaf
               #   module imported one-way by both system.py and the backends; no engine, no plan.
  system.py    # engine-AGNOSTIC core: SimulationSystem (plan/validations/derivations) + the Engine
               #   protocol (§6), beside its sole consumer. No MD engine, no parser, no backend import.
  gromacs.py   # GromacsEngine — first concrete backend: subprocess `gmx`, .gro/.top/.itp
  # namd.py    # NamdEngine — planned backend: pure-Python PSF + solvate, .pdb/.psf/.conf

scripts/
  gmx_setup_equil.py    # main(argv): argparse → name→path glue → build *Data → SimulationSystem(...).setup()
  gmx_add_ions_solv.py  # main(argv): argparse → direct GromacsEngine calls (granular primitive)
  # namd_setup_equil.py # planned NAMD front-end: same core, engine=NamdEngine()
```

Each script is composed like `scripts/shape.py` — a single `def main(argv=sys.argv)` + an
`if __name__ == "__main__": main()` — so `uv` exposes it through a one-line `[project.scripts]` entry,
exactly as the other Python tools are wired. The transition is then a **pyproject repoint**, not a
deletion (§9).

**Import graph (acyclic).** `data.py` is the leaf. `system.py` imports `data.py` and declares the
`Engine` protocol but imports **no** concrete backend (the engine is always supplied from outside).
Each backend imports `data.py` (it receives the `*Data`) and is **imported by** the composition root,
never by `system.py`. The `project → sim` adapter is a **function** (no class) beside
`SampleModel.assemble()` that builds the `*Data`, **constructs the engine**, and injects it (§6.2).

Pure / testable without any MD engine: `data.py` in full and all of `SimulationSystem` except
`setup()`'s engine calls. Execute (needs the backend): the engine backends and `setup()`'s
materialisation.

**Data flow (the `gmx-setup-equil` CLI workflow).** CLI names resolve to `toppar/` files, which build
the `*Data`; `SimulationSystem`'s pure plan surface consumes those plus the input `.gro`; `setup()`
gates on `validate()`, hands the validated plan to the injected engine, then verifies the engine's
output against the input counts before returning the two written paths.

```mermaid
flowchart TD
    subgraph CLI["CLI interface (what the user types)"]
        A1["config.gro"]
        A2["solute_names (SDS,CTA)"]
        A3["c-ion_names\npositional: NAT,BRA:80\nkeyed: CTA:BRA:charge"]
        A4["salt_pairs (-1 ⇒ #mols)\nsalt_ion1 / salt_ion2"]
    end

    subgraph TOP["toppar/ source files — INPUT"]
        F1["&lt;name&gt;.itp"]
        F2["&lt;ci&gt;.itp + single-ion&lt;ci&gt;.gro"]
        F3["&lt;cat/an&gt;.itp + single-ion&lt;cat/an&gt;.gro"]
        F4["TIP3.itp + spc216.gro\n(fixed solvent default)"]
    end
    A2 -->|name→path| F1
    A3 -->|name→path| F2
    A4 -->|name→path| F3

    subgraph DATA["*Data value classes (derive resname/charge/atoms via Topology.from_file)"]
        D1["ComponentData\nresname,charge,atoms + counterion, mode"]
        D2["IonData (counterion)"]
        D3["SaltData (cation/anion:IonData + pairs)"]
        D4["SolventData"]
        D2 --> D1
        D2 --> D3
    end
    F1 --> D1
    F2 --> D2
    F3 --> D3
    F4 --> D4

    subgraph SYS["SimulationSystem — engine-agnostic plan + the one action"]
        P1["molecule_counts {SDS:60, CTA:168}\n← reads INPUT config.gro"]
        P2["cell_volume_nm3 ← INPUT box"]
        P3["ions (merge counter-ions+salt by resname, sum)"]
        P4["basename → 'CTA168-BRA168-wTIP3'"]
        P5["title → 'CTA (168) with BRA (168) in TIP3'"]
        V["validate() / issues — ONE gate, all engine-agnostic checks\n• structure parses · box &gt; 0 · components-only\n• per-component: resname in structure · nmol ≥ 1 · single-residue\n  · charged ⇒ counter-ion · counter-ion opposes sign · integer divisibility\n• no duplicate resnames · component/ion clash\n• salt pair net-neutral · pairs ≥ 0 · solute electroneutrality"]
        SET["setup() — the one action\nVERIFIES: water &gt; 0  ·\noutput solute counts == input molecule_counts"]
    end

    A1 -->|structure| P1 & P2 & SET
    DATA --> P3 & P4 & P5 & V & SET
    P1 --> P3 & P4 & P5 & V
    P2 --> V
    V --> SET
    P3 & P4 & P5 --> SET
    P1 ==>|"expected (input counts)"| SET

    subgraph ENG["GromacsEngine — injected backend (only place gmx runs; private workdir)"]
        E1["setup_equil(structure, molecules[comp,count], ions, solvent,\nforcefield, title, basename)\nadd_ions → normalize_ion_names → solvate →\nnormalize_solvent_names → _includes (presence-checks source .itp) → render .top"]
        E2["count_residues(coords, resname)\n— reads OUTPUT .gro"]
    end
    SET ==>|"plan + abs paths"| E1

    subgraph OUT["Outputs (only these two files)"]
        O1["&lt;basename&gt;.gro — solvated, ionized coordinates"]
        O2["&lt;basename&gt;.top — #include toppar/*.itp + [molecules]"]
    end
    E1 --> O1 & O2
    O1 --> E2
    E2 ==>|"actual (output counts)"| SET

    PRE["RUN-TIME PREREQUISITE (user-staged, NOT produced)\ntoppar/ holding each #include'd .itp + forcefield.itp,\nbeside &lt;basename&gt;.top for grompp / MD"]
    O2 -. "#includes resolve against" .-> PRE
```

---

## 5. The real-world tier — the value objects + `SimulationSystem`

### 5.1 The value objects (`*Data`)

Each is a small **value class**, **built once and never mutated**, that stores paths and **derives** its
three facts — `resname`/`charge`/`atoms` — off an `ioports` `Topology`. `__init__` obtains them once
(reading `Topology.from_file(topfile)`, or taking an injected `topology=`) and stores them as plain
attributes; it parses nothing and runs no validation. This makes illegal states unrepresentable (you
cannot hold a `*Data` whose facts were never resolved) with no staleness or invalidation machinery.
Every actual *check* lives in `SimulationSystem.validate()` (§5.5).

`resname` is the itp's `[moleculetype]` (`Topology.parameters.molecule`), so a separate name argument —
and the "name == moleculetype" check — never exist. Only **one flat** `ComponentData` is needed: the
project's `Lipid`/`Surfactant` distinction is irrelevant to solvation and topology.

> **`parameters.molecule` vs. `residue_names`.** The `.gro` molecule *counts* key off the residue name
> while `#include`/`[ molecules ]` text keys off `parameters.molecule`. They can differ in general, but
> **our building blocks are single-residue, so the two coincide** — and `validate()` enforces that
> coincidence per component (`len(set(residue_names)) == 1` and `parameters.molecule == residue_names[0]`,
> §5.5) so a multi-residue
> or mislabelled `.itp` raises instead of silently miscounting.

```python
# Facts come from ioports.Topology.from_file(path) — the suffix registry (.itp→ITPTopology,
# .psf→PSFTopology). There is NO sim-local topology factory.

class IonData:                       # a counter-ion / salt ion — engine-neutral, built once
    def __init__(self, ion_config: Path, *,           # ion_config = single-ion coords seed: gmx -ci
                 topfile: Path | None = None,          # gmx .itp; None for NAMD
                 topology: "Topology | None" = None):  # pre-built Topology — supplies facts, skips read
        self.ion_config, self.topfile = ion_config, topfile
        t = topology if topology is not None else Topology.from_file(topfile)
        self.resname, self.charge, self.atoms = t.parameters.molecule, t.net_charge, len(t.atoms)

class ComponentData:                 # a structure-composing molecule
    def __init__(self, counterion: "IonData | None" = None, *,
                 counterion_count: 'int | Literal["charge", "match"]' = "charge",
                 #   "charge" (default) → |q·nmol/z| neutralizing count (valence-aware);
                 #   "match"            → nmol (bash unset default; == "charge" iff monovalent);
                 #   int                → explicit count (bash name:count)
                 topfile: Path | None = None, topology: "Topology | None" = None):
        self.counterion, self.counterion_count, self.topfile = counterion, counterion_count, topfile
        t = topology if topology is not None else Topology.from_file(topfile)
        self.resname, self.charge, self.atoms = t.parameters.molecule, t.net_charge, len(t.atoms)

class SolventData:
    def __init__(self, solvent_box: str = "spc216.gro", *,   # -cs seed (§5.3); GROMACS-only
                 topfile: Path | None = None, topology: "Topology | None" = None):
        self.solvent_box, self.topfile = solvent_box, topfile
        t = topology if topology is not None else Topology.from_file(topfile)
        self.resname, self.charge, self.atoms = t.parameters.molecule, t.net_charge, len(t.atoms)
        # charge derived for a uniform *Data surface, but it is informational only: the solvent is NOT
        # part of the electroneutrality check (its molecule count is unknown until the engine solvates).
        # validate() proves the prepared SOLUTE data — components + their counter-ions + salt — is
        # electroneutral; solvent neutrality is assumed (≈0 for water), not enforced here (§5.5).
```

`topfile` vs. `topology`: pass a **topology file** to read (GROMACS `.itp`) **or** a pre-built
**`Topology`** to skip the read — the latter is both the test seam (`FakeTopology`, §10) and the NAMD
seam (facts from a CHARMM residue lookup, since NAMD has no per-component file — its chemistry lives in
shared `.rtf`/`.str` keyed by resname, §6). Exactly one is supplied.

The **bash filename contract** (`{name}.itp`, `single-ion{name}.gro`) does **not** live in `sim` — the
`*Data` take explicit paths only. It lives in the GROMACS CLI as plain name→path glue (§7.2); the
`project` adapter passes explicit asset paths and never needs it (§6.2). So `sim` stays
convention-free and the `Engine` protocol stays operations-only.

### 5.2 `SaltData` — count ↔ concentration

A user often thinks in **molar concentration** ("150 mM NaCl"), not raw counts. We support that without
`genion`, computing the count from the cell volume:

```
N_pairs = round( 0.6022 · C[mol/L] · V[nm³] )      # 1 mol/L = 0.6022 per nm³
```

The formula lives on `SaltData`, but the **cell volume `V` belongs to the structure**, so it is *passed
in*, never stored — keeping `SaltData` pure. `pairs` stays the single stored truth; `SimulationSystem`
injects `V` for the `salt_molarity` view (§5.4). Caveats in §9.

```python
class SaltData:
    def __init__(self, cation: IonData, anion: IonData, pairs: int = 0):
        self.cation, self.anion, self.pairs = cation, anion, pairs
        # net-neutral pair (q+ + q- == 0) and pairs >= 0 are checked in validate()

    def molarity(self, cell_volume_nm3: float) -> float:       # pairs -> mol/L
        return self.pairs / (0.6022 * cell_volume_nm3)

    @classmethod
    def from_molarity(cls, cation, anion, conc, cell_volume_nm3) -> "SaltData":
        return cls(cation, anion, round(0.6022 * conc * cell_volume_nm3))
```

### 5.3 `SolventData.solvent_box` — the solvent seed

`solvent_box` is the `-cs` seed for `gmx solvate`: a small pre-equilibrated bulk-solvent snapshot gmx
*tiles* to fill the cell around the solute. `spc216.gro` = 216 SPC waters in a ~1.86 nm cube, shipped
with GROMACS. (GROMACS-backend detail; a NAMD backend solvates by its own mechanism.)

* **Use.** `gmx solvate -cp <solute.gro> -cs <box> -o <out.gro>` replicates the seed to fill the
  **solute's** box vectors, deletes overlaps, writes the solvated config. The final cell is the solute
  `.gro` box, not the seed (so the box-non-zero check is on the structure, not here).
* **Geometry.** Must match the model's water: `spc216.gro` is 3-site → SPC/SPC-E/**TIP3P**; a 4-site
  model (TIP4P) needs `tip4p.gro`. `solvate` emits `SOL` (`OW/HW1/HW2`); the engine then **renames** to
  the model convention (`TIP3`, `OH2/H1/H2`) via `normalize_solvent_names`.
* **Default.** `"spc216.gro"` is a bare name `gmx solvate -cs` resolves from its share dir; supply an
  explicit path only for a non-water or custom-equilibrated solvent.
* **In the GUI.** Don't expose it as a free field — **derive it from the chosen solvent model** (TIP3P →
  `spc216.gro`, …), manual override behind an *advanced* affordance, so the seed and model can't drift.

### 5.4 `SimulationSystem` — the engine-agnostic resolver (+ the one action)

A **regular class** (holds an engine, has behaviour). Because the engine exposes one coarse
`setup_equil()` (§6) that owns the operation *sequence*, `SimulationSystem` is the **resolver**, not an
orchestrator: its pure surface turns the declarative inputs into a concrete, validated *plan* — counts,
counter-ion/salt resolution, merge-by-resname into per-resname ion totals, molarity ↔ count math,
name and title. This is the bookkeeping the bash did in shell, written **once above the engine** so
every backend reuses it. (The `.top` `#include` text is a GROMACS format detail and is composed in its
engine — §6.1 — not here.) `setup()` is thin: `validate()` → `eng.setup_equil(plan)` → verify → write.

`validate()`'s checks are **engine-independent** (electroneutrality, charge/divisibility, resname
clashes, counts) — a non-neutral system is invalid for any backend — so they live here, shared.
Backend-specific checks (`gmx` on PATH, solvent-box geometry) stay in the engine (§5.3, §6.1).

```python
class SimulationSystem:
    """A solvated, charge-balanced molecular system ready for simulation."""
    def __init__(
        self,
        structure: str | Path,                 # bare-component .gro from `shape`
        components: list[ComponentData],
        *,
        salt: SaltData | None = None,
        solvent: SolventData,
        forcefield: str | Path | None = None,  # deferred include; Analysis fills it
        engine: Engine,                        # REQUIRED — injected by the caller; no core default
    ): ...

    # ── pure plan surface — no engine, unit-testable ──
    @property
    def ions(self) -> dict[str, tuple[IonData, int]]: ...  # merge c-ions + salt BY RESNAME, sum counts (§5.4 dedup)
    @property
    def molecule_counts(self) -> dict[str, int]: ...       # groFile.molecule_counts (new §3 reduction over MolSet.sname/.nitems)
    @property
    def cell_volume_nm3(self) -> float: ...                # groFile.cell_volume_nm3 → CellParameters.volume() over the .gro box
    @property
    def salt_molarity(self) -> float: ...                  # self.salt.molarity(self.cell_volume_nm3)
    def set_salt_molarity(self, conc: float) -> None: ...  # SaltData.from_molarity(...)
    @property
    def title(self) -> str: ...                            # descriptive system title (engine places it)
    @property
    def basename(self) -> str: ...                         # derived descriptive name (once)
    @property
    def issues(self) -> list[Issue]: ...                   # ALL pure pre-engine problems, non-raising (§5.5)
    def validate(self) -> None: ...                        # raise issues[0].error — the one gate setup() runs (§5.5)

    # ── the one action — the only place the engine runs ──
    def setup(self, outdir=".", *, basename=None) -> list[Path]:
        """validate() → eng.setup_equil() → verify → write. Produces exactly two files,
        <basename>.gro and <basename>.top; no .itp copied, no scratch left behind."""
        self.validate()
        outdir = Path(outdir).resolve()            # resolve BEFORE the engine cd's into its private workdir
        arts = self._engine.setup_equil(           # backend owns order, formats, cleanup
            Path(self.structure).resolve(),        # every path input absolutised at the engine boundary (§6.1)
            [(c, self.molecule_counts[c.resname]) for c in self.components],  # ordered + counts
            self.ions, self.solvent,               # ions: {resname: (IonData, total count)}
            forcefield=Path(self.forcefield).resolve() if self.forcefield else None,
            title=self.title, outdir=outdir, basename=basename or self.basename)
        self._verify(arts)                         # count_residues: water > 0 AND each solute count
                                                   #   == input molecule_counts (bash-style)
        return [arts["coordinates"], arts["topology"]]
```

**Absolute paths at the engine boundary.** The engine runs `gmx` in a **private workdir** and `cd`s into
it to contain backup litter (§6.1) — so any path passed in relative-to-CWD would no longer resolve from
inside that workdir. `SimulationSystem` therefore hands the engine **only absolute paths**: `setup()`
resolves `structure`, `outdir`, and `forcefield`; the `*Data` resolve their own path fields in `__init__`
(they are immutable — `IonData.ion_config` and an explicit `SolventData.solvent_box` are stored already
absolute, while a bare solvent name like `"spc216.gro"` is left untouched for `gmx` to resolve from its
share dir). The only relative strings anywhere are the `#include` references *inside* the `.top`, which
the GROMACS engine composes relative by intent (§6.1).

**Layout contract (`.top` is not self-contained — by design).** `setup()` writes **only** the
`<basename>.gro`/`.top` pair; it does not build `toppar/` or copy `.itp`s, so each `.itp` keeps a single
source of truth. The `.top` the engine emits references each topology by a relative
`#include "toppar/<name>.itp"`, so populating the run's `toppar/` beside the `.top` is the **caller's**
responsibility — `sim` deliberately stops at emitting the references. How those references are composed
(dedup, ordering, the forcefield line, the source-`.itp` presence check) is a GROMACS `.top` concern and
lives in `GromacsEngine` (§6.1), not in the engine-agnostic plan. Temp work happens in the engine's
private workdir → no `#*`/`-bak*` litter.

**How `setup()` mirrors `gmx-setup-multi.bsh`.** Same sequence, split across the pure plan surface and
`setup()`:

1. **Molecule counts.** Bash: `grep -c` then `NMOLS = NSATM / MATMS` ([:226-229](scripts/gmx-setup-multi.bsh#L226-L229)). → `molecule_counts`
   via `groFile` (exact-resname, no substring miscount); `≥ 1` / divisibility guards move to `validate()`.
2. **Counter-ion + salt resolution.** Bash defaults a c-ion count to its molecule count ([:255](scripts/gmx-setup-multi.bsh#L255)), folds
   salt onto matching ion names ([:277-304](scripts/gmx-setup-multi.bsh#L277-L304)), sums duplicates ([:309-340](scripts/gmx-setup-multi.bsh#L309-L340)). → `ions` canonicalises by
   `resname` and sums counts under that key (so distinct objects for one species still merge; holding the
   same `IonData` is a convenience, not a requirement — §5.4 dedup). The count honours
   `ComponentData.counterion_count`'s **three modes**: `int`, `"match"` (`nmol` — the bash default), and
   **`"charge"` (default)** — the valence-aware `|q·nmol/z|` (`q` = component net charge, `z` =
   counter-ion charge). For a **monovalent** component `"charge"` == `"match"`
   (`|q|=|z|=1 ⇒ nmol`), reproducing the bash exactly on its own domain; only a **multivalent** component
   diverges, where `"match"` would leave residual charge (caught by `validate()` electroneutrality, §5.5).
3. **Descriptive name.** Bash builds `TNAME`/`CNAME` and cross-checks them at the end
   ([:237-238](scripts/gmx-setup-multi.bsh#L237-L238), [:493-497](scripts/gmx-setup-multi.bsh#L493-L497)). → `basename` derives it **once** (§2.6) — the duplication and cross-check vanish.
4. **Topology assembly.** Bash grows `template.top` inline, deduping ion `#include`s by re-reading the
   half-written file ([:335](scripts/gmx-setup-multi.bsh#L335)) and writing the forcefield include
   unconditionally ([:204](scripts/gmx-setup-multi.bsh#L204), [:195-388](scripts/gmx-setup-multi.bsh#L195-L388)). → the pure plan supplies `title` and the per-resname
   `ions`/counts; `GromacsEngine` composes the `#include` block (resname-deduped, ordered, built in
   memory — never by reading a half-written `.top` back, §6.1) and renders the `.top` text-assembled
   (nothing parses it back); the forcefield line is always emitted, file placed by Analysis (§6.1, §6.2).
5. **Insert / solvate / verify / write.** Bash loops `gmx-add-ions-solv` (insert, last call also
   solvates), `sed`-renames, tracks filenames through `mv`s, verifies each insertion and the water count,
   `rm`s litter ([:401-512](scripts/gmx-setup-multi.bsh#L401-L512)). → `GromacsEngine.setup_equil()` runs the identical sequence in its private
   workdir (§6.1); `add_ions` reads back and raises on a shortfall (no silent `-try`); `setup()` then
   verifies via `count_residues`. No `sed`, no `mv`-tracking, no litter.

**The one deliberate reordering — with the bash cross-check kept.** The bash computes `[ molecules ]`
up front and verifies after; `setup()` defers the table until *after* solvation and groups it from the
**real** output coordinates, so it is consistent with the `.gro` by construction. That alone would make
the solute count tautological *against itself* — so `setup()` keeps the bash-style guard: it asserts the
**post-solvation solute counts equal the *input*-structure counts** (`molecule_counts`). A backend that
silently dropped or perturbed a solute is thus caught, not faithfully recorded into a
consistent-but-wrong pair. With the ion read-back (`add_ions`) and water (`count_residues`) checks,
every species — solute, ion, solvent — keeps a requested-vs-actual guard, exactly as the bash had.

### 5.5 Where each validation lives (and which the object model drops)

Every plan *check* lives in the **`SimulationSystem`** validation surface, run once before the engine.
Most are inherently cross-object (electroneutrality, resname clashes) so could not run at any single
`*Data`'s construction anyway; the per-object ones (charge sign, divisibility) are deferred here too so
there is **one** barrier rather than scattered gates. `*Data` construction guarantees only that the itp
*parsed*; engine-result checks live in the backend or just after the call.

That surface is **two methods over one collector**: the `issues` **property** runs *every* check and
returns a list of `Issue(attrs, error)` — `attrs` the dotted attribute path(s) into the system that are
wrong (e.g. `"components.0.counterion.charge"`), `error` the exception each would raise — **without
raising**; `validate()` is the thin authoritative gate that calls `issues` and raises `issues[0].error`
(the first problem). The caller chooses: `setup()` calls `validate()` (fail fast on the first), while a
CLI or GUI reads `issues` to **report them all at once** — the `gmx-setup-equil` CLI logs each at error
level beside the CLI option that controls it (§7.2), and a live GUI can poll `issues` for red/green
feedback (§6.3). `issues` never raises: even an unreadable structure `.gro` comes back as an `Issue` on
`"structure"`, with the count-free chemistry checks still run alongside it.

| Check | Lives in |
| --- | --- |
| itp exists & parses | **`*Data` construction** — a non-parsing itp can't be held |
| topfile present on disk (the `.top`'s `#include` source) | **`GromacsEngine`** (§6.1) — cheap `exists()` per `*Data` as it composes the includes; GROMACS-specific (`.itp`/`#include`), so not in the engine-agnostic `validate()` |
| structure parses; box non-zero; header == lines | `SimulationSystem.validate()` (via `groFile`) |
| moleculetype == name | **eliminated** — `.resname` is *derived from* the itp |
| single-residue & `parameters.molecule == residue_names[0]` | `SimulationSystem.validate()` (per component) — guards the `resname == parameters.molecule` precondition counts and `[ molecules ]` rely on (§5.1) |
| nmol ≥ 1 & atoms divisible | `SimulationSystem.validate()` |
| input is components-only | `SimulationSystem.validate()` |
| resname present in structure | `SimulationSystem.validate()` |
| counter-ion / salt names resolve | **eliminated** — counter-ion/salt *are* `IonData`; `.ions` derived |
| component/ion resname clash | `SimulationSystem.ions` / `validate()` |
| duplicate `#include` (same ion twice, copied `*Data`) | **not a check** — `GromacsEngine` dedups by resname *by construction*, keep-first (§6.1) |
| charged ⇒ counter-ion | `SimulationSystem.validate()` |
| counter-ion sign & divisibility | `SimulationSystem.validate()` |
| salt pair neutral; pairs ≥ 0 | `SimulationSystem.validate()` |
| **solute** electroneutrality (components + ions; solvent excluded) | `SimulationSystem.validate()` — see below |
| inserted == requested | `GromacsEngine.add_ions` inside `setup_equil()` (reads back, raises) |
| water > 0 & consistent | `SimulationSystem.setup()` after `setup_equil()`, via `count_residues` |
| post-solvation solute counts == input-structure counts | `SimulationSystem.setup()` — bash-style cross-check vs. the *input* `.gro` (§5.4) |

**Solute electroneutrality (itemised error).** `validate()` proves the **prepared solute data** is
neutral — it sums `Σ q_i·nmol_i + Σ z_j·count_j` over every component and resolved ion (**counter-ions +
salt**), the species whose counts are known *before* the engine runs; non-zero raises. The **solvent is
deliberately excluded** (its molecule count exists only after solvation, and it is assumed ≈neutral —
§5.1), so this is a solute-side guarantee, not a whole-solvated-box one. This is the backstop that
rejects a multivalent component
left on `counterion_count="match"` (its `nmol` ions under-neutralize) regardless of which count mode
produced the numbers. Because each component *holds* its counter-ion (§2.2), the error is **itemised,
not just "sum ≠ 0"**: it reports a per-pair residual `component <resname> (q·nmol) + counter-ion
<resname> (z·count) = <residual>`, flags the pair(s) whose residual ≠ 0 (salt pairs are net-neutral by
construction so never contribute), and names the fix — e.g. *"CTA (+2·60 = +120) + BRA (−1·60 = −60)
→ +60 uncompensated; use `counterion_count='charge'` (→ 120 BRA) or set the count explicitly."*

The object model's payoff is the **eliminated** rows: holding the `IonData` (not a name) makes the
"name == moleculetype" and name-resolution checks vanish. The rest concentrate in one `validate()` pass;
everything that survives concerns the structure `.gro` or engine output, which no object model can
pre-guarantee.

---

## 6. The engine tier

Engines sit behind a small **operations protocol**, `Engine`, defined in `system.py` beside its sole
consumer. It is deliberately **coarse**: one `setup_equil()` that realises the whole solvated, ionized
system (the equilibration-ready coordinate + topology pair) plus `count_residues` for verification.
`SimulationSystem.setup()` calls only these, so it never encodes a file format, an operation *order*, or a
residue-naming quirk — those are the backend's private business. That is what lets a backend whose
workflow differs from GROMACS (NAMD: solvate **then** replace waters with ions, emitting a coupled PSF +
coordinate pair) satisfy the same contract without touching the core or the `project` interface. The
fine-grained `gmx` steps (`add_ions`, `solvate`, `normalize_*`) are **not** in the protocol — they live
on `GromacsEngine` for the power-user CLI (§6.1).

**`setup_equil` precondition — the `toppar/` contract.** The `.top` `setup_equil()` writes references
each topology by a relative `#include "toppar/<name>.itp"` (the basename rule, §6.1). `setup_equil()`
**emits those references; it does not create the files they point to.** For the produced `.top` to be
usable (`grompp`, an MD run), a `toppar/` directory holding a `<name>.itp` for every `#include` —
including the `forcefield.itp` line, always emitted — must exist **beside the output `.top`** at run
time. **Staging that `toppar/` is the caller's job, not the engine's:** the CLI user populates it (the
bash convention), or the project's Analysis stage assembles it. The engine presence-checks each `*Data`'s
*source* `topfile` as it composes the includes (§6.1) — it does **not** verify the run-dir `toppar/`,
so a `.top` whose includes are not staged is a caller error, by design.

```python
from pathlib import Path
from typing import Protocol

class Engine(Protocol):
    """Backend-neutral contract SimulationSystem.setup() and the project layer depend on.

    Coarse on purpose: setup_equil() takes the engine-neutral *plan* and returns artifact paths. The
    backend chooses the order (gmx: insert→solvate; namd: solvate→autoionize), the formats
    (.gro+.top | .pdb/.coor+.psf), and whether coordinates and topology are one file or two — none of
    which reaches setup(). Lives in system.py beside SimulationSystem; since the core imports no concrete
    backend, a nominal `class GromacsEngine(Engine)` is a single acyclic edge, but structural
    conformance (no import at all) is equally fine.

    Precondition: setup_equil() WRITES the .top with relative `toppar/<name>.itp` #includes but does NOT
    create them; a `toppar/` holding each referenced .itp must be staged beside the output .top by the
    caller (CLI user / Analysis) for the result to run. See §6 "the toppar/ contract".
    """
    def setup_equil(
        self,
        structure: Path,                                 # bare-solute coordinates from `shape`
        molecules: list[tuple["ComponentData", int]],    # ordered: component + molecule count
        ions: dict[str, tuple["IonData", int]],          # resname -> (ion, total); c-ions + salt merged
        solvent: "SolventData",
        *,
        forcefield: Path | None,
        title: str,
        outdir: Path,
        basename: str,
    ) -> dict[str, Path]: ...                            # {"coordinates": ..., "topology": ...}
    def count_residues(self, coordinates: Path, resname: str) -> int: ...   # neutral verify primitive
```

### 6.1 `GromacsEngine` — `setup_equil()` plus granular `gmx` primitives

`GromacsEngine` implements `setup_equil()` and **also exposes the fine-grained `gmx` primitives** it is
composed of. Those extra methods are *not* in the `Engine` protocol — they are `GromacsEngine`'s own
public API, called directly by the `gmx-add-ions-solv` CLI (§7.2).

`setup_equil()` is **a composition of those same public primitives — one implementation, called two
ways**, not a private re-implementation. It calls `add_ions` / `normalize_ion_names` / `solvate` /
`normalize_solvent_names` exactly as the CLI does, only in a fixed sequence in its private workdir, so a
fix to a primitive reaches both paths — no drift.

```python
class GromacsEngine:                         # satisfies Engine structurally — NO `(Engine)` base
    def __init__(self, gmx="gmx", workdir: Path | None = None): ...

    # ── Engine protocol ──
    def setup_equil(self, structure, molecules, ions, solvent, *, forcefield,
                    title, outdir, basename) -> dict[str, Path]:
        # COMPOSED of the public primitives below (not a private copy), in a private workdir:
        #   add_ions (per ion) → normalize_ion_names → solvate → normalize_solvent_names →
        #   _includes(...) → render .top from title + real counts; → {coordinates, topology}
        ...
    def count_residues(self, coordinates, resname) -> int: ...           # protocol + verify primitive

    # ── .top #include composition (GROMACS-specific; lives here, not in the agnostic plan) ──
    def _includes(self, molecules, ions, solvent) -> list[Path]:
        seen: dict[str, Path] = {}                 # resname -> relative itp path, insertion-ordered
        for data in (*(c for c, _ in molecules), *(ion for ion, _ in ions.values()), solvent):
            assert data.topfile.exists(), f"missing #include source: {data.topfile}"   # presence check
            seen.setdefault(data.resname, Path("toppar") / data.topfile.name)   # dedup BY CONSTRUCTION, keep-first
        return list(seen.values())                 # deduped + ordered (components → ions → solvent)
```

* validates `gmx` on PATH up front; everything runs in a private temp `workdir`;
* `add_ions` **reads the result back and verifies the count**, raising instead of the bash's silent
  `-try` shortfall;
* `normalize_*` apply name conventions to *parsed* residues — no column-exact `sed`;
* `_includes` composes the `.top`'s `#include` block: one relative `toppar/<topfile.name>` per topology
  (the basename rule — relative and machine-independent, never the absolute path `Topology.from_file`
  resolves to), **deduped by resname by construction** (an insertion-ordered dict, `setdefault` keeps the
  first — so an ion that is also a counter-ion, or a copied `*Data`, collapses to one include with **no
  raising check**), in a deterministic, diffable order. Built **in memory before any text is emitted** —
  never by re-reading a half-written `.top` (the bash's `grep -c` read-back, [:335](scripts/gmx-setup-multi.bsh#L335), is not inherited).
  The forcefield `#include "toppar/forcefield.itp"` line is **always emitted** (mirroring the bash,
  [:204](scripts/gmx-setup-multi.bsh#L204)) and is **exempt** from the presence check — it is resolved later by whoever owns the
  run's force field. Two `*Data` with the same resname but different files simply collapse to the
  first-seen include; `sim` does not treat that as an error.

`scripts/gmx_add_ions_solv.py` is `argparse` over a few of these calls:

```python
eng = GromacsEngine(workdir="equil")
gro = eng.add_ions("CTA168.gro", ion_config="toppar/single-ionBRA.gro", n_ions=168)
gro = eng.normalize_ion_names(gro, ions=["BRA"])
gro = eng.solvate(gro, solvent_box="spc216.gro")
gro = eng.normalize_solvent_names(gro, model="TIP3")
assert eng.count_residues(gro, "BRA") == 168
```

### 6.2 The `project` adapter — `SampleModel.assemble()`

The adapter is a **function** in `project` (the only `project → sim` seam): it turns the model's
existing assets into the `*Data`, **constructs and injects the engine** (`GromacsEngine` today), and
calls `setup()`. No `toppar/` is staged — it passes the asset paths the project already holds straight
into the `*Data`. The point of this section is **feasibility, not the code**: every input is already
reachable, so the translation is mechanical.

| `SimulationSystem` input | Source on `SampleModel` / assets |
| --- | --- |
| `structure` (bare-component `.gro`) | `model.structure` — its assembled path |
| `components` | the structure's components → one `ComponentData` each, from the component asset's `.itp` |
| each component's `counterion` | the c-ion asset → an `IonData` (`.itp` + single-ion `.gro`), or `None` |
| `salt` | the model's two salt ions → a `SaltData` over their `IonData`, pair count resolved to an int |
| `solvent` | the model's solvent asset → a `SolventData` from its `.itp` |
| `engine` | constructed and injected by the adapter — required, no core default |

Two adapter-owned details, both mechanical: ions are **de-duplicated to one `IonData` per name** (a
counter-ion that is also a salt ion is the *same object*, §5.4); and the salt **pair count** is resolved
into a plain integer (the project-side equivalent of the bash `-1 ⇒ #molecules` convenience the CLI
resolves — §7.2). `SampleModel.assemble()` then builds the system through this adapter and calls
`setup()`, dropping its current flatten → shell → unflatten sandwich. Because `setup()` writes only the
model pair and copies no `.itp`s, the asset library stays the single source of truth for every `.itp`.

What the project layer sheds:

* `BaseFileManager.setup_sample_model` / `finalize_sample_model` — **deleted** (no pre-flatten, no
  post-move, no uuid temp tree — the engine owns its workdir, the output name *is* `basename`).
* `SampleModel.assemble` marshalling — the CSV joins, the `-1` salt sentinel and the
  `EXPECTED_IONS_NUM` branch collapse into the adapter.
* `Component.number_of_atoms` — demoted to display metadata (atoms-per-molecule comes from the `.itp`);
  the "atom count non-zero" and "every component needs a counter-ion" checks relax (`counterion=None` is
  legal for zwitterionic components).

The Analysis stage stays the owner of the **run** environment: `stage_equilibration` still assembles the
full `toppar/` around a copy of the model — the cleanup is to make it **plan-driven** (read the model
topology's includes and resolve each through `locate()`) instead of copying every asset of every type.
`Analysis` targets the same engine the model was assembled with.

### 6.3 Validation under a live GUI

The `project` assets stay GUI-mutable and are built empty then filled, so validation **cannot** run at
their construction — and need not: they never feed `SimulationSystem` directly. The §6.2 adapter reads
their settled paths into fresh, immutable `*Data` (the single project → sim seam, so no staleness
concern). The **single authoritative gate is `SimulationSystem.validate()`** (§5.5), run once by
`setup()`. The GUI may optionally call a cheap continuous `check()` per edit for live red/green
feedback — advisory only. Because the derived `resname`/`charge`/`atoms` follow the chosen itp rather
than being typed in, this model *removes* the old `number_of_atoms`-entry errors rather than guarding
them.

---

## 7. Usage

### 7.1 Declarative (notebook) — mixed, with a zwitterionic component

```python
from shapes.sim import SimulationSystem, ComponentData, IonData, SolventData, SaltData
from shapes.sim.gromacs import GromacsEngine

nat = IonData(nat_gro, topfile=nat_itp)
bra = IonData(bra_gro, topfile=bra_itp)
cla = IonData(cla_gro, topfile=cla_itp)

system = SimulationSystem(
    "config_SDS-CTA-DOPC_rod.gro",
    components=[
        ComponentData(counterion=nat, topfile=sds_itp),   # anionic      → Na+
        ComponentData(counterion=bra, topfile=cta_itp),   # cationic     → Br-
        ComponentData(topfile=dopc_itp),                  # zwitterionic → no counter-ion
    ],
    salt=SaltData(nat, cla, pairs=100),
    solvent=SolventData(topfile=tip3_itp),
    engine=GromacsEngine(),                   # injected — required; swap a NamdEngine() to retarget
)
system.setup(outdir="equil")              # ONE call → equil/<basename>.gro + .top
```

Salt by **molarity** — resolved from the box volume (§5.2):

```python
system = SimulationSystem("CTA168.gro",
                        [ComponentData(counterion=bra, topfile="toppar/CTA.itp")],
                        salt=SaltData(nat, cla), solvent=SolventData(topfile="toppar/TIP3.itp"),
                        engine=GromacsEngine())
system.set_salt_molarity(0.15)        # → sets system.salt.pairs from the cell volume
system.salt_molarity                  # ≈ 0.149  (reports the achieved value)
system.setup(outdir="equil")
```

### 7.2 CLI — the bash interface adapted (one deliberate break), built on

The CLIs **build on the existing interface** rather than re-deriving it — but the `gmx-setup-equil`
grammar is **no longer a verbatim copy** of `gmx-setup-multi.bsh`. **One positional was deliberately
dropped: `solute_atom_nums`** (the bash's arg 3). The bash needed a user-typed atoms-per-molecule to
compute `NMOLS = NSATM / MATMS`; in Python that number is read straight from the `.itp`
(`ComponentData.atoms`, §5.1), so the argument is *redundant by construction* — at best a cross-check,
at worst a silent disagreement with the topology the bash trusted blindly (§8). Keeping it would mean
asking the user for a value the tool already knows and can verify, so it is removed rather than
cross-checked-and-kept. The cost is honest: the **trailing positionals shift up by one slot**, so a raw
bash invocation is *not* drop-in — this is the single intentional grammar break, called out here and in
§7.3. Everything else (comma-delimited lists, the `-1 ⇒ #molecules` salt sentinel — which the CLI
**actually implements**, unlike the bash where it was left commented out, resolving `-1` against
`molecule_counts` before building `SaltData`) is preserved:

```
gmx-setup-equil <config.gro> <solute_names> [c-ion_names] [salt_pairs_num [salt_ion1 salt_ion2]]
```

```bash
gmx-setup-equil CTA168.gro CTA                       # solute + solvent only
gmx-setup-equil CTA168.gro CTA BRA                   # + BRA counter-ion, charge-matched (default)
gmx-setup-equil CTA168.gro CTA BRA 100               # + 100 salt pairs (default NAT/CLA)
gmx-setup-equil CTA168.gro CTA BRA 100 NAT CLA       # + explicit salt-ion names
gmx-setup-equil config.gro SDS,CTA NAT,BRA           # 2 solutes (comma-delimited lists)
gmx-setup-equil config.gro SDS,CTA NAT,BRA:80 -1     # name:count c-ion; salt -1 ⇒ #molecules
```

**Two parallel counter-ion spellings** in the `c-ion_names` field, auto-detected (a token with exactly
two colons selects the keyed form; otherwise positional):

* **positional** — one field per solute, aligned to `solute_names` *by order* (the bash spelling), each
  a `name` / `name:count` / `none`: `NAT,BRA:80,none`.
* **keyed** — `solute:ion:mode` triples, matched to solutes *by resname* in any order, **subset allowed**
  (a solute not listed gets no counter-ion): `CTA:BRA:charge,SDS:NAT:match`. This is what lets the
  positional `solute_names`-ordering stop being load-bearing — counter-ions name their solute directly,
  so the alignment that `solute_names` existed to provide is no longer needed (the groundwork for later
  deriving `solute_names` itself from the `.gro` resnames, §7.3).

The count field of either spelling accepts the same **three modes** as `ComponentData.counterion_count`
(§5.4): an integer (`BRA:80`), `match` (one ion per molecule — literal bash behaviour), or `charge` (the
valence-aware count). A bare `BRA` (or a keyed `mode` of `charge`) defaults to `charge` — identical to
the bash's `match` for every monovalent counter-ion it handled, and *correct* (rather than silently
non-neutral) for a multivalent one. A single component is just one entry in the lists, so this one
script covers both bash orchestrators (N=1 and N>1).

`gmx-add-ions-solv` mirrors `gmx-add-ions-solv.bsh` —
`<config_name (no .gro)> <ion_number> <ion_config> [solv]` (the ion given as an **`ion_config` path**):

```bash
gmx-add-ions-solv CTA168 168 toppar/single-ionBRA.gro        # insert 168 BRA ions
gmx-add-ions-solv CTA168 168 toppar/single-ionBRA.gro solv   # insert, then solvate
```

`scripts/gmx_setup_equil.py` resolves the names to files with its **own** name→path glue (the bash
filename contract, CLI-local), builds the `*Data` and a `SimulationSystem`, injects `GromacsEngine()`, and
calls `.setup()`. Two behaviours are *internally* improved without changing the interface:
`solute_atom_nums` is **cross-checked against the `.itp`** (a mismatch raises) rather than trusted, and
the name is derived once (§2.6). Before running the engine it reads `system.issues` and **logs every**
validation problem at error level — each tagged with the CLI option behind it (a non-neutral solute →
`<c-ion_names>`, a bad box → `<config.gro>`, …) — then stops, so a single run surfaces *all* argument
mistakes rather than one-per-run.

### 7.3 What the CLI *could* add (beyond bash parity)

§7.2 is the close-as-possible adaptation; nothing here is needed for parity. Opt-in surface for once
the transition (§9) closes:

* **`solute_atom_nums` — already done (§7.2).** Dropped outright (not kept as a cross-check): the count
  lives in the `.itp`, so asking for it can only agree (noise) or disagree (a bug). An optional
  `--atoms 60,40` *assert* could be re-added later for the paranoid, but it is not the default.
* **Keyed counter-ions — already done (§7.2).** The `solute:ion:mode` spelling matches counter-ions to
  solutes by resname, so the positional `solute_names` ordering is no longer what aligns them.
* **Derive `solute_names` from the `.gro`** — the resnames in the bare-component structure *are* the
  solute names *and* the `toppar/<name>.itp` / `single-ion<name>.gro` filename keys (the contract enforces
  `parameters.molecule == residue_names[0]`, §5.1), so `molecule_counts.keys()` already yields them. With
  keyed counter-ions removing the ordering dependency, `solute_names` could become optional — supplied
  only to *restrict* to a subset. (Not yet implemented; the positional is still accepted.)
* **Named flags** — `--counterions NAT,BRA`, `--salt 100`, `--salt-ions NAT CLA`.
* **Salt by molarity** — `--salt-conc 0.15` resolves the pair count from the cell volume (§5.2).
* **`none` for a zwitterionic component** — `--counterions NAT,BRA,none` (the bash can't express a
  per-component skip).
* **Ion by name in `gmx-add-ions-solv`** — `--ion BRA --n 168` resolves the single-ion `.gro` through the
  name→path glue.
* **A readable spelling for `-1`** — e.g. `--salt match`; `-1` stays accepted as the bash-parity alias.

```bash
gmx-setup-equil CTA168.gro CTA --counterions BRA --salt 100 --salt-ions NAT CLA
gmx-setup-equil CTA168.gro CTA --counterions BRA --salt-conc 0.15        # molarity → count
gmx-setup-equil config.gro SDS,CTA,DOPC --counterions NAT,BRA,none --salt 0
gmx-add-ions-solv CTA168.gro --ion BRA --n 168 --solvate
```

---

## 8. Pros — how the design retires each bash caveat

| Caveat (bash) | Resolved by |
| --- | --- |
| `grep -c <name>` substring miscount | exact-resname counts from `groFile` |
| `solute_atoms` user-typed, unvalidated | atoms-per-molecule from the `.itp` (`*Data.atoms`); the CLI arg is **dropped**, not cross-checked (§7.2) |
| only NAT/CLA/BRA name-fix; column-exact `sed` | data-driven name maps on the parsed structure |
| SPC→TIP3 global `sed` rename | same maps, residue-aware |
| `insert-molecules -try 10` silent shortfall | engine reads back & verifies → raises |
| 1:1 monovalent counter-ion assumption | charge-aware count `\|q·nmol/z\|` (`counterion_count="charge"`, default); `match`/`int` kept for parity; `validate()` rejects a wrongly-`match`ed multivalent component (§5.5) |
| TIP3 / `spc216.gro` hardcoded | `SolventData(topfile=, solvent_box=)` |
| `-1 ⇒ NMOLS` help/behaviour mismatch | now actually implemented — `SaltData.pairs` is always a concrete integer |
| `TNAME` vs `CNAME` mismatch | name derived once (`SimulationSystem.basename`) |
| `single-ion.gro` placeholder misnomer | solvent handled by `SolventData`, not a fake file |
| `#*` / `-bak*` litter | engine works in a private temp dir |
| `gmx` assumed on PATH; Windows unsupported | engine validates up front; the plan layer is pure Python |
| names/itps cross-referenced by string | counter-ion/salt **hold** the `IonData` → no foreign-key check |

---

## 9. Cons, open questions & decisions

**Cons / trade-offs (inherent to the design):**

* **The engine protocol is unproven against a second backend.** The coarse `setup_equil()` is *designed*
  to fit both, which should keep the protocol and `project` interface stable when `NamdEngine` lands; but
  only `GromacsEngine` exists today, so what's unverified is narrow — `setup_equil()`'s internal contract,
  which does not reach `setup()` or the project seam if the design holds.
* **The pure layer can't pre-guarantee engine output.** Water count, insertion success, and the final
  `[ molecules ]` table only exist after the engine runs — hence the post-engine verify step.
* **Salt molarity is approximate.** The count is rounded to whole pairs, computed against the *total-cell*
  volume (matching `genion -conc`, not water-only), and assumes the input `.gro` box is already the
  intended simulation cell.

**Open questions:** *(none currently — see the decisions below.)*

**Decisions:**

* **Transition is a pyproject repoint, not a deletion.** The `.py` scripts are built **alongside** the
  `.bsh` files (kept, not removed). Switch-over edits the `[project.scripts]` entry from the bash shim to
  the Python module's `main`, keeping the tool name identical; reversible by reverting the lines:

  ```toml
  gmx-setup-equil   = "scripts.gmx_setup_equil:main"     # was "scripts.bash_cli:gmx_setup_equil"
  gmx-add-ions-solv = "scripts.gmx_add_ions_solv:main"   # was "scripts.bash_cli:gmx_add_ions_solv"
  gmx-setup-multi   = "scripts.gmx_setup_equil:main"     # alias → the one script covers N ≥ 1 (§2.3)
  ```

* **Keep `SolventData` and `SaltData` as value classes**, not inlined onto `SimulationSystem`: `SaltData`
  owns the molarity ↔ count math (§5.2), `SolventData` the `-cs` seed (§5.3); a uniform set of `*Data`
  gives the adapter a single mechanical mapping target.
* **Engine protocol is coarse** (§6): one `setup_equil()` + `count_residues`; the fine-grained `gmx` ops
  stay on `GromacsEngine`. Run-input generation (`grompp`/`.tpr`, NAMD `.conf`) is **out of scope** — it
  belongs to the equilibration stage (`Analysis.equilibrate()`), dissected separately.
* **`salt` "match" (`-1`)** is resolved at the CLI edge against `molecule_counts` before `SaltData` is
  built; `SaltData.pairs` stays a concrete integer (§5.2, §7.2). The project path resolves the equivalent
  in the adapter (§6.2).
* **Validation is collect-all, gated by one raise.** `SimulationSystem.issues` (a property) fills out
  *every* problem as `Issue(attrs, error)` without raising; `validate()` raises only `issues[0].error`.
  The CLI iterates `issues` and logs each beside its controlling option, so a user fixes all problems in
  one pass instead of one-error-per-run (§5.5, §7.2).
* **Solvent stays required (for now).** The class is renamed `SimulationSystem` (was `SolvatedSystem`) to
  anticipate ions-only / solvent-only modes for coarse-graining — but the bash `gmx-setup-equil` /
  `gmx-setup-multi` it ports **always** solvate (every path calls `gmx-add-ions-solv … SOLV`; there is no
  skip flag), so `solvent: SolventData` remains a **required** argument. Making it optional is a
  deliberate, separate change, not assumed by this port.

---

## 10. Testing (aligned to project conventions)

Assume the itp/gro reads are solid (ioports' responsibility, tested there) — so the targets below are
the **logic that turns trusted facts into a plan**, not the parsing. The unit tier uses **synthetic
scenarios**, **no mocks**: construct each `*Data` with a **`FakeTopology`** — a *real* `Topology`
subclass (no-op `read`/`write`, `parameters.molecule` / `atoms` set in-memory) passed in via the
injected `topology=`, so the genuine `parameters.molecule`/`net_charge`/`len(atoms)` reads run with zero files. A
polymorphic substitute, not a mock; reaches the charge/count edge cases without an itp zoo.

(A full end-to-end workflow test — building a real system and checking the artifacts — is deferred; shape TBD.)

| Target (class · method/arg) | What to assert | Built with |
| --- | --- | --- |
| `SimulationSystem.validate()` | each branch passes/raises: charged ⇒ counter-ion, sign & divisibility, salt-pair neutral & `pairs ≥ 0`, electroneutrality (**incl. divalent left on `"match"` → raises, error names the offending pair + residual**), `nmol ≥ 1` & atoms-divisible, single-residue, resname clash, components-only (all engine-agnostic chemistry — `topfile` presence moved to the engine) | `FakeTopology` |
| `SimulationSystem.ions` (count modes) | `"charge"` → `\|q·nmol/z\|` (monovalent: `= nmol`; **divalent: `= 2·nmol`**), `"match"` → `nmol`, `int` → verbatim; **two distinct objects, same resname → counts summed** (not double-counted); per-resname totals | `FakeTopology` |
| `SaltData.molarity` · `from_molarity` | count ↔ molarity round-trip; rounding to whole pairs | none (no IO) |
| `SimulationSystem.salt_molarity` · `set_salt_molarity` | injects the cell `V`; achieved value reported | `FakeTopology` + known box |
| `SimulationSystem.basename` | name derived **once**; component+count then ion+count ordering | `FakeTopology` |
| `SimulationSystem.title` | the `[ system ]` title string derived from the composition | `FakeTopology` |
| `GromacsEngine._includes` (pure path logic — needs no `gmx`) | `#include` set (relative, `toppar/`-rooted); **two distinct objects same resname → one include (keep-first, no raise)**; deterministic order (components → ions → solvent); forcefield line always present; a set-but-missing `topfile` trips the presence check | `FakeTopology` (+ a real/missing `topfile` label for the presence branch) |
| the gmx CLI's name→path glue | the bash filename contract (`{name}.itp`, `single-ion{name}.gro`) — path building only | none (no IO) |
| `SimulationSystem.molecule_counts` · `.cell_volume_nm3` | exact-resname counts and box volume | small real `.gro` fixture |

**Not unit-tested here** (trusted or owned elsewhere): the `Topology` factory and accessors (ioports'
tests), the bare field assignment in the `*Data` constructors. **Engine backends** — the side-effecting
tier — are gated on `shutil.which("gmx")`, skipped when absent.

---

## 11. Build order

0. **ioports prerequisites (in `shapes/ioports/`, not `sim`):** the two reuse gaps the plan assumes but
   that don't exist yet — `Topology.net_charge` (§3) and `groFile`'s `molecule_counts` / `count_residues`
   / `cell_volume_nm3` convenience reads over `readInMolsTot` + `CellParameters.volume()` (§3). Small,
   tested with ioports' own fixtures; everything below depends on them.
1. **Pure core (no engine, no `project`):** `data.py` + `system.py`'s plan surface against the `Engine`
   protocol. Unit-test the base-name, the `ions` merge/count modes, and all of §5.5's pure checks before
   any engine exists.
2. **GROMACS backend (gmx-gated, but `_includes` is pure):** `gromacs.py` + `scripts/gmx_add_ions_solv.py`
   (§6.1). Unit-test `_includes` and the rendered `.top` here — `_includes` needs no `gmx`, so it runs
   even when the rest of the backend is skipped.
3. **Setup CLI:** `scripts/gmx_setup_equil.py` — owns the name→path glue, one script for N ≥ 1 (test the
   N = 1 case too).
4. **`project` adapter (§6.2):** the adapter function + the rewritten `SampleModel.assemble()`; delete
   `setup_sample_model` / `finalize_sample_model`.
5. **Analysis + cleanup:** make `stage_equilibration` plan-driven; once validated, **repoint** the
   `[project.scripts]` entries from the `bash_cli` shims to the Python `:main` (§9) — only the
   `pyproject.toml` lines change.
6. **(Later) NAMD backend:** `namd.py` satisfying the same `Engine` protocol — no change to `system.py`
   or the `project` interface.
