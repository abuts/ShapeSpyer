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

    source = Path("examples/workshops/bacteriorhodopsin_protein.pdb")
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

    source = Path("examples/workshops/bacteriorhodopsin_protein.pdb")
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
