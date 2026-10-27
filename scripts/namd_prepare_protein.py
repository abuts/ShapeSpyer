#!/usr/bin/env python3
"""Prepare protein structures for molecular dynamics simulations.

Protein preparation uses PDBFixer, an optional Shapespyer dependency.
"""


def detect_missing_residues(fixer):
    """Report detected missing residues without reconstructing them.

    PDBFixer must have already called findMissingResidues().
    The missingResidues mapping is cleared to prevent automatic
    reconstruction during subsequent preparation steps.
    """
    report = [
        {
            "chain_index": chain_index,
            "insertion_index": insertion_index,
            "residues": list(residue_names),
        }
        for (chain_index, insertion_index), residue_names
        in sorted(fixer.missingResidues.items())
    ]

    fixer.missingResidues = {}
    return report


def report_missing_atoms(fixer):
    """Report missing heavy atoms and terminal atoms before repair."""

    def describe_residues(missing, atom_objects):
        entries = []

        for residue, atoms in missing.items():
            entries.append({
                "chain": residue.chain.id,
                "resid": residue.id,
                "resname": residue.name,
                "atoms": [
                    atom.name if atom_objects else atom
                    for atom in atoms
                ],
            })

        return entries

    return {
        "missing_heavy_atoms": describe_residues(
            fixer.missingAtoms, atom_objects=True
        ),
        "missing_terminal_atoms": describe_residues(
            fixer.missingTerminals, atom_objects=False
        ),
    }
