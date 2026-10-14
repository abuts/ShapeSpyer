from types import SimpleNamespace

from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protoresidue import Residue


def atom(resname="LEU", resid=1, chainid="A", name="CA"):
    """One stand-in atom carrying just the attributes the grouping reads."""
    return SimpleNamespace(
        resname=resname, resid=resid, chainid=chainid, name=name
    )


def identities(residues):
    return [(r.chainid, r.resid, r.resname) for r in residues]


def test_from_atoms_builds_one_residue():
    atoms = [atom(name="N"), atom(name="CA"), atom(name="C")]

    residue = Residue.from_atoms(atoms, resid=7, resname="SER", chainid="B")

    assert (residue.chainid, residue.resid, residue.resname) == ("B", 7, "SER")
    assert residue.items == atoms


def test_from_atoms_defaults_and_empty():
    residue = Residue.from_atoms([])

    assert (residue.chainid, residue.resid, residue.resname) == ("", 0, "UNK")
    assert residue.items == []


def test_group_atoms_splits_on_residue_identity():
    atoms = [
        atom("LEU", 1, "A"),
        atom("LEU", 1, "A"),
        atom("SER", 2, "A"),
    ]

    residues = Residue.group_atoms(atoms)

    assert identities(residues) == [("A", 1, "LEU"), ("A", 2, "SER")]
    assert [len(r.items) for r in residues] == [2, 1]


def test_group_atoms_keeps_chains_apart():
    """Residues sharing a number in different chains must not merge."""
    atoms = [atom("LEU", 1, "A"), atom("LEU", 1, "B")]

    assert identities(Residue.group_atoms(atoms)) == [
        ("A", 1, "LEU"),
        ("B", 1, "LEU"),
    ]


def test_group_atoms_preserves_first_appearance_order():
    atoms = [atom("SER", 2, "A"), atom("LEU", 1, "A")]

    assert identities(Residue.group_atoms(atoms)) == [
        ("A", 2, "SER"),
        ("A", 1, "LEU"),
    ]


def test_group_atoms_merges_non_contiguous_atoms():
    """Atoms of one residue are collected even when split in the file."""
    atoms = [atom("LEU", 1, "A"), atom("SER", 2, "A"), atom("LEU", 1, "A")]

    residues = Residue.group_atoms(atoms)

    assert identities(residues) == [("A", 1, "LEU"), ("A", 2, "SER")]
    assert [len(r.items) for r in residues] == [2, 1]


def test_group_atoms_on_empty_list():
    assert Residue.group_atoms([]) == []


def test_group_atoms_without_residue_data():
    """Atoms carrying no residue attributes collapse into one default."""
    residues = Residue.group_atoms([SimpleNamespace(), SimpleNamespace()])

    assert identities(residues) == [("", -1, "UNK")]
    assert len(residues[0].items) == 2


def test_group_atoms_on_single_residue_species():
    """A lipid is not a polypeptide: it yields a list of length one."""
    atoms = [atom("POPC", 1, "", name=f"C{i}") for i in range(1, 6)]

    residues = Residue.group_atoms(atoms)

    assert identities(residues) == [("", 1, "POPC")]
    assert len(residues[0].items) == 5


def make_molecule(specs):
    """Molecule holding one Atom per (resname, resid, chainid) triple."""
    molecule = Molecule()
    for resname, resid, chainid in specs:
        item = Atom(aname="CA")
        item.resname, item.resid, item.chainid = resname, resid, chainid
        molecule.addItem(item)

    return molecule


def test_molecule_build_residues_populates_residues():
    molecule = make_molecule(
        [("LEU", 1, "A"), ("LEU", 1, "A"), ("SER", 2, "A")]
    )

    molecule.build_residues()

    assert identities(molecule.residues) == [("A", 1, "LEU"), ("A", 2, "SER")]
    assert [len(r.items) for r in molecule.residues] == [2, 1]


def test_molecule_build_residues_is_idempotent():
    """Repeated calls rebuild rather than accumulate."""
    molecule = make_molecule([("LEU", 1, "A"), ("SER", 2, "A")])

    molecule.build_residues()
    first = identities(molecule.residues)
    molecule.build_residues()

    assert identities(molecule.residues) == first
    assert len(molecule.residues) == 2


def test_molecule_build_residues_on_empty_molecule():
    molecule = Molecule()

    molecule.build_residues()

    assert molecule.residues == []
