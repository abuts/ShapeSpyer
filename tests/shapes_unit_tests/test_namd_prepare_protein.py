"""Tests for optional protein preparation with PDBFixer."""

from types import SimpleNamespace

from scripts.namd_prepare_protein import detect_missing_residues


def test_missing_residues_are_reported_without_reconstruction():
    """Detected missing residues must not be silently rebuilt."""
    fixer = SimpleNamespace(
        missingResidues={(0, 2): ["GLY", "ALA"]}
    )

    report = detect_missing_residues(fixer)

    assert report == [
        {
            "chain_index": 0,
            "insertion_index": 2,
            "residues": ["GLY", "ALA"],
        }
    ]
    assert fixer.missingResidues == {}


def test_missing_heavy_atoms_and_terminals_are_reported():
    """Report missing atoms separately from missing terminal atoms."""
    chain = SimpleNamespace(id="A", index=0)
    residue = type("MockResidue", (), {"name": "LYS", "id": "42", "chain": chain})()

    fixer = SimpleNamespace(
        missingAtoms={
            residue: [
                SimpleNamespace(name="CG"),
                SimpleNamespace(name="CD"),
            ]
        },
        missingTerminals={
            residue: ["OXT"]
        },
    )

    from scripts.namd_prepare_protein import report_missing_atoms

    report = report_missing_atoms(fixer)

    assert report == {
        "missing_heavy_atoms": [
            {
                "chain": "A",
                "resid": "42",
                "resname": "LYS",
                "atoms": ["CG", "CD"],
            }
        ],
        "missing_terminal_atoms": [
            {
                "chain": "A",
                "resid": "42",
                "resname": "LYS",
                "atoms": ["OXT"],
            }
        ],
    }


def test_reconstruct_missing_lysine_atom(tmp_path):
    """Rebuild a missing NZ atom without changing existing coordinates."""
    from pathlib import Path

    import numpy as np
    from pdbfixer import PDBFixer
    from openmm import unit

    source = Path("tests/fixtures/proteins/bacteriorhodopsin_protein.pdb")
    original = source.read_text()

    # Remove NZ from LYS 30 in a temporary copy only.
    lines = original.splitlines(keepends=True)
    modified = [
        line for line in lines
        if not (
            line.startswith(("ATOM  ", "HETATM"))
            and line[12:16].strip() == "NZ"
            and line[17:20].strip() == "LYS"
            and line[21:22] == "A"
            and line[22:26].strip() == "30"
        )
    ]
    assert len(lines) - len(modified) == 1

    input_pdb = tmp_path / "missing_nz.pdb"
    input_pdb.write_text("".join(modified))

    fixer = PDBFixer(filename=str(input_pdb))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()

    missing = {
        (residue.name, residue.id): [atom.name for atom in atoms]
        for residue, atoms in fixer.missingAtoms.items()
    }
    assert "NZ" in missing[("LYS", "30")]

    original_coordinates = {
        (atom.residue.chain.id, atom.residue.id, atom.name):
        np.asarray(fixer.positions.value_in_unit(unit.angstrom)[atom.index])
        for atom in fixer.topology.atoms()
    }

    from scripts.namd_prepare_protein import reconstruct_missing_atoms
    reconstruct_missing_atoms(fixer, seed=42)

    repaired_atoms = {
        (atom.residue.chain.id, atom.residue.id, atom.name): atom
        for atom in fixer.topology.atoms()
    }
    assert ("A", "30", "NZ") in repaired_atoms

    repaired_positions = fixer.positions.value_in_unit(unit.angstrom)
    for key, coordinates in original_coordinates.items():
        np.testing.assert_allclose(
            repaired_positions[repaired_atoms[key].index],
            coordinates,
            atol=1e-5,
            rtol=0,
        )

    assert source.read_text() == original


def test_add_protein_hydrogens_uses_charmm36():
    """Hydrogen preparation must use CHARMM36 and the requested pH."""
    from unittest.mock import Mock, patch
    from scripts.namd_prepare_protein import add_protein_hydrogens

    fixer = Mock()

    with patch("openmm.app.ForceField") as forcefield_class:
        add_protein_hydrogens(fixer, pH=6.5)

    forcefield_class.assert_called_once_with("charmm36.xml")
    fixer.addMissingHydrogens.assert_called_once_with(
        pH=6.5,
        forcefield=forcefield_class.return_value,
    )


def test_add_protein_hydrogens_to_bacteriorhodopsin():
    """Add CHARMM36 hydrogens without moving existing heavy atoms."""
    from pathlib import Path

    import numpy as np
    from openmm import unit
    from pdbfixer import PDBFixer

    from scripts.namd_prepare_protein import (
        reconstruct_missing_atoms,
        add_protein_hydrogens,
    )

    source = Path("tests/fixtures/proteins/bacteriorhodopsin_protein.pdb")
    fixer = PDBFixer(filename=str(source))

    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    reconstruct_missing_atoms(fixer, seed=42)

    original_positions = {
        (atom.residue.chain.id, atom.residue.id, atom.name):
        np.asarray(fixer.positions.value_in_unit(unit.angstrom)[atom.index])
        for atom in fixer.topology.atoms()
    }

    add_protein_hydrogens(fixer, pH=7.0)

    atoms = list(fixer.topology.atoms())
    assert len(atoms) > len(original_positions)

    lys30 = next(
        residue for residue in fixer.topology.residues()
        if residue.name == "LYS" and residue.id == "30"
    )
    lys_names = {atom.name for atom in lys30.atoms()}
    assert {"HZ1", "HZ2", "HZ3"} <= lys_names

    positions = fixer.positions.value_in_unit(unit.angstrom)
    for atom in atoms:
        key = (atom.residue.chain.id, atom.residue.id, atom.name)
        if key in original_positions:
            np.testing.assert_allclose(
                positions[atom.index],
                original_positions[key],
                atol=1e-5,
                rtol=0,
            )


def test_protein_preparation_cli_arguments():
    """CLI must accept input/output PDB paths and configurable pH."""
    from scripts.namd_prepare_protein import parse_args

    args = parse_args([
        "--inp", "protein.pdb",
        "--out", "prepared.pdb",
        "--ph", "6.5",
    ])

    assert args.inp == "protein.pdb"
    assert args.out == "prepared.pdb"
    assert args.ph == 6.5


def test_prepare_protein_rejects_input_overwrite(tmp_path):
    """Protein preparation must not overwrite its input PDB."""
    import pytest
    from scripts.namd_prepare_protein import prepare_protein

    input_pdb = tmp_path / "protein.pdb"
    input_pdb.write_text("ORIGINAL CONTENT\n")

    with pytest.raises(ValueError, match="same file"):
        prepare_protein(
            input_pdb,
            tmp_path / "." / "protein.pdb",
            pH=7.0,
        )

    assert input_pdb.read_text() == "ORIGINAL CONTENT\n"


def test_prepare_protein_end_to_end(tmp_path):
    """Prepare bacteriorhodopsin and write a valid hydrogenated PDB."""
    from pathlib import Path

    from openmm.app import PDBFile

    from scripts.namd_prepare_protein import prepare_protein

    source = Path("tests/fixtures/proteins/bacteriorhodopsin_protein.pdb")
    original_content = source.read_bytes()
    output = tmp_path / "prepared_bacteriorhodopsin.pdb"

    report = prepare_protein(source, output, pH=7.0)

    assert output.is_file()
    assert source.read_bytes() == original_content

    prepared = PDBFile(str(output))
    atoms = list(prepared.topology.atoms())

    assert len(atoms) == 3503
    assert sum(atom.element.symbol == "H" for atom in atoms) == 1782

    assert report["missing_residues"] == []
    assert report["output"] == str(output.resolve())

    lys30 = next(
        residue for residue in prepared.topology.residues()
        if residue.name == "LYS" and residue.id == "30"
    )
    assert {"HZ1", "HZ2", "HZ3"} <= {
        atom.name for atom in lys30.atoms()
    }
    residues = {}
    for line in output.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            resid = line[22:26].strip()
            atom_name = line[12:16].strip()
            residues.setdefault(resid, set()).add(atom_name)

    # N-terminal THR 5
    assert {"HT1", "HT2", "HT3"} <= residues["5"]
    assert not {"H", "H2", "H3"} & residues["5"]

    # Internal GLY 6
    assert {"HN", "HA1", "HA2"} <= residues["6"]
    assert not {"H", "HA3"} & residues["6"]

    # Internal ARG 7
    assert "HN" in residues["7"]
    assert "H" not in residues["7"]

    # C-terminal GLY 231
    assert {"OT1", "OT2"} <= residues["231"]
    assert not {"O", "OXT"} & residues["231"]

def test_normalize_charmm36_protein_atom_names():
    """Map OpenMM protein atom names to CHARMM36 RTF conventions."""
    from scripts.namd_prepare_protein import charmm36_atom_name

    assert charmm36_atom_name("THR", "H", is_n_terminal=True) == "HT1"
    assert charmm36_atom_name("THR", "H2", is_n_terminal=True) == "HT2"
    assert charmm36_atom_name("THR", "H3", is_n_terminal=True) == "HT3"

    assert charmm36_atom_name("ARG", "H") == "HN"
    assert charmm36_atom_name("GLY", "HA2") == "HA1"
    assert charmm36_atom_name("GLY", "HA3") == "HA2"

    assert charmm36_atom_name("GLY", "O", is_c_terminal=True) == "OT1"
    assert charmm36_atom_name("GLY", "OXT", is_c_terminal=True) == "OT2"

    # Unaffected atoms retain their original names.
    assert charmm36_atom_name("ARG", "NH1") == "NH1"
    assert charmm36_atom_name("POPC", "H") == "H"

def test_charmm36_arg_methylene_hydrogen_names():
    from scripts.namd_prepare_protein import charmm36_atom_name

    for group in ("B", "G", "D"):
        assert charmm36_atom_name("ARG", f"H{group}2") == f"H{group}1"
        assert charmm36_atom_name("ARG", f"H{group}3") == f"H{group}2"

def test_charmm36_isoleucine_atom_names():
    from scripts.namd_prepare_protein import charmm36_atom_name

    expected = {
        "CD1": "CD",
        "HD11": "HD1",
        "HD12": "HD2",
        "HD13": "HD3",
        "HG12": "HG11",
        "HG13": "HG12",
        "HG21": "HG21",
        "HG22": "HG22",
        "HG23": "HG23",
    }

    for original, normalized in expected.items():
        assert charmm36_atom_name("ILE", original) == normalized

def test_charmm36_methylene_hydrogen_names():
    from scripts.namd_prepare_protein import charmm36_atom_name

    methylene_groups = {
        "ASN": ("B",),
        "ASP": ("B",),
        "GLN": ("B", "G"),
        "GLU": ("B", "G"),
        "LEU": ("B",),
        "LYS": ("B", "G", "D", "E"),
        "MET": ("B", "G"),
        "PHE": ("B",),
        "PRO": ("B", "G", "D"),
        "SER": ("B",),
        "TRP": ("B",),
        "TYR": ("B",),
    }

    for residue, groups in methylene_groups.items():
        for group in groups:
            assert charmm36_atom_name(residue, f"H{group}2") == f"H{group}1"
            assert charmm36_atom_name(residue, f"H{group}3") == f"H{group}2"

    # Methyl hydrogens must not be renumbered.
    for atom_name in ("HB1", "HB2", "HB3"):
        assert charmm36_atom_name("ALA", atom_name) == atom_name

def test_charmm36_serine_hydroxyl_hydrogen():
    from scripts.namd_prepare_protein import charmm36_atom_name

    assert charmm36_atom_name("SER", "HG") == "HG1"
    assert charmm36_atom_name("CYS", "HG1") == "HG1"
    assert charmm36_atom_name("THR", "HG1") == "HG1"
