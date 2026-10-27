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


def reconstruct_missing_atoms(fixer, seed=42):
    """Reconstruct missing atoms without rebuilding missing residues.

    Requires findMissingAtoms() to have been called first.
    Existing heavy-atom coordinates are preserved by PDBFixer.
    """
    if not hasattr(fixer, "missingAtoms") or not hasattr(fixer, "missingTerminals"):
        raise ValueError(
            "Call findMissingAtoms() before reconstruct_missing_atoms()."
        )

    # Never reconstruct missing residues as part of atom repair.
    fixer.missingResidues = {}

    fixer.addMissingAtoms(seed=seed)


def add_protein_hydrogens(fixer, pH=7.0):
    """Add protein hydrogens using OpenMM's CHARMM36 force field.

    Parameters
    ----------
    fixer : pdbfixer.PDBFixer
        Protein structure after missing-heavy-atom reconstruction.
    pH : float, optional
        Target pH for standard amino-acid protonation (default 7.0).

    Notes
    -----
    Protonation is based on standard residue pKa values, not a
    detailed analysis of the local protein environment.

    Compatibility with the NAMD CHARMM36 topology must be verified
    separately.
    """
    from openmm.app import ForceField

    forcefield = ForceField("charmm36.xml")
    fixer.addMissingHydrogens(pH=pH, forcefield=forcefield)
