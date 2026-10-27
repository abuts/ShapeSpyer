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


def parse_args(argv=None):
    """Parse command-line arguments for protein preparation."""
    import argparse

    parser = argparse.ArgumentParser(
        description="Prepare a protein PDB for CHARMM36/NAMD simulations."
    )
    parser.add_argument(
        "-i", "--inp",
        required=True,
        help="Input protein PDB file.",
    )
    parser.add_argument(
        "-o", "--out",
        default="prepared_protein.pdb",
        help="Output prepared PDB file (default: prepared_protein.pdb).",
    )
    parser.add_argument(
        "--ph",
        type=float,
        default=7.0,
        help="pH for hydrogen addition (default: 7.0).",
    )
    return parser.parse_args(argv)


def prepare_protein(input_pdb, output_pdb, pH=7.0):
    """Prepare a protein PDB using PDBFixer and CHARMM36.

    Missing residues are reported but never reconstructed.
    Missing heavy atoms and hydrogens are added.
    The original input file is never overwritten.
    """
    from pathlib import Path

    from pdbfixer import PDBFixer
    from openmm.app import PDBFile

    input_path = Path(input_pdb).resolve()
    output_path = Path(output_pdb).resolve()

    if input_path == output_path:
        raise ValueError("Input and output refer to the same file.")

    if output_path.exists():
        raise FileExistsError(
            f"Output file already exists: {output_path}"
        )

    if not input_path.is_file():
        raise FileNotFoundError(
            f"Input protein PDB not found: {input_path}"
        )

    fixer = PDBFixer(filename=str(input_path))

    fixer.findMissingResidues()
    missing_residues = detect_missing_residues(fixer)
    print("Missing residues:", missing_residues)

    fixer.findMissingAtoms()
    missing_atoms = report_missing_atoms(fixer)
    print("Missing atoms:", missing_atoms)

    reconstruct_missing_atoms(fixer, seed=42)
    add_protein_hydrogens(fixer, pH=pH)

    with output_path.open("x") as output:
        PDBFile.writeFile(
            fixer.topology,
            fixer.positions,
            output,
            keepIds=True,
        )

    print(f"Prepared protein written to: {output_path}")
    return {
        "missing_residues": missing_residues,
        "missing_atoms": missing_atoms,
        "output": str(output_path),
    }


def main():
    """Command-line entry point for protein preparation."""
    args = parse_args()
    prepare_protein(args.inp, args.out, pH=args.ph)


if __name__ == "__main__":
    main()
