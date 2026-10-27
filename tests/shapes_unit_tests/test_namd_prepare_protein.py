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
