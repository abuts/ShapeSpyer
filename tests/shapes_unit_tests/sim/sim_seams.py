"""Shared test seams + builders for `shapes.sim` unit tests.

`FakeTopology` is a *real* `Topology` subclass (no-op read/write, atoms set
in-memory), so the genuine `parameters.molecule` / `net_charge` / `len(atoms)` /
`residue_names` reads run with zero files - a polymorphic substitute, not a mock.
The `*Data` take it via the injected `topology=` seam.

`write_structure` writes a small real bare-component `.gro` (the only file IO the
pure plan surface needs - exact molecule counts and the cell volume).

Lives in a uniquely-named module (not `conftest.py`) so the helpers can be imported
directly under pytest's default prepend import mode without colliding with other
`conftest` modules in the tree.
"""

from shapes.ioports.iotop import Topology, TopAtom

from shapes.sim.data import ComponentData, IonData, SolventData
from shapes.sim.system import SimulationSystem


class FakeTopology(Topology):
    """A Topology whose facts are set in memory; never touches a file."""

    def __init__(self, molecule, atoms):
        super().__init__()                       # fpath=None -> empty TopologyParameters
        self.parameters.molecule = molecule
        self.parameters.atoms = atoms

    def read(self) -> None:
        pass

    def write(self) -> None:
        pass


def fake_topology(molecule, charges, residues=None):
    """Build a FakeTopology with one TopAtom per charge.

    `residues` defaults to a single residue named `molecule`; pass a list (or str) to
    exercise the multi-residue / mislabelled cases.
    """
    if residues is None:
        residues = [molecule] * len(charges)
    elif isinstance(residues, str):
        residues = [residues] * len(charges)
    atoms = [
        TopAtom(name=f"A{i}", type="X", charge=q, residue={"name": r, "indx": 1})
        for i, (q, r) in enumerate(zip(charges, residues), 1)
    ]
    return FakeTopology(molecule, atoms)


def make_ion(resname, charge, *, ion_config="single-ion.gro", topfile=None):
    """An IonData with a dummy single-ion coords path and a single-atom topology.

    `topfile` (a real/missing path) can be supplied alongside the FakeTopology to
    exercise the GROMACS `_includes` presence check, which keys off `.topfile`.
    """
    return IonData(ion_config, topfile=topfile, topology=fake_topology(resname, [charge]))


def make_component(resname, charges, *, counterion=None, counterion_count="charge",
                   residues=None, topfile=None):
    return ComponentData(
        counterion=counterion, counterion_count=counterion_count,
        topfile=topfile, topology=fake_topology(resname, charges, residues))


def make_solvent(resname="TIP3", charges=(-0.834, 0.417, 0.417), *, topfile=None):
    return SolventData(topfile=topfile, topology=fake_topology(resname, charges))


def write_structure(tmp_path, species, box=(5.0, 5.0, 5.0), name="structure.gro"):
    """Write a bare-component .gro. `species`: list of (resname, count, atoms_per_mol)."""
    rows = []
    resid = 0
    atomid = 0
    for resname, count, napm in species:
        for _ in range(count):
            resid += 1
            for a in range(napm):
                atomid += 1
                rows.append((resid, resname, f"A{a + 1}", atomid))
    lines = ["bare components", str(len(rows))]
    for resid, resname, aname, atomid in rows:
        x = 0.01 * atomid
        lines.append(
            f"{resid:>5}{resname:<5}{aname:>5}{atomid:>5}"
            f"{x:>8.3f}{0.1:>8.3f}{0.1:>8.3f}")
    a, b, c = box
    lines.append(f"{a:>10.5f}{b:>10.5f}{c:>10.5f}")
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n")
    return path


class RecordingEngine:
    """A do-nothing Engine stand-in for the required `engine=` argument.

    The pure plan surface (ions / basename / validate / ...) never calls the engine;
    this raises loudly if `setup()` is reached in a pure-plan test.
    """

    def setup_equil(self, *args, **kwargs):
        raise AssertionError("setup_equil must not be called by pure-plan tests")

    def count_residues(self, coordinates, resname):
        raise AssertionError("count_residues must not be called by pure-plan tests")


def build_system(tmp_path, components, species, *, salt=None, solvent=None,
                 box=(5.0, 5.0, 5.0)):
    """Assemble a SimulationSystem over a freshly written bare-component .gro."""
    structure = write_structure(tmp_path, species, box)
    return SimulationSystem(
        structure, components, salt=salt,
        solvent=solvent or make_solvent(), engine=RecordingEngine())
