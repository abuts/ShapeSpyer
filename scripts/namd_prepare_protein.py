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
    normalize_charmm36_pdb(output_path)

    print(f"Prepared protein written to: {output_path}")
    return {
        "missing_residues": missing_residues,
        "missing_atoms": missing_atoms,
        "output": str(output_path),
    }


def charmm36_atom_name(
    resname: str,
    atom_name: str,
    *,
    is_n_terminal: bool = False,
    is_c_terminal: bool = False,
) -> str:
    """Translate OpenMM protein atom names to CHARMM36 RTF conventions.

    This changes names only, not coordinates, atom types or charges.
    """
    protein_residues = {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU",
        "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
        "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    }

    if resname not in protein_residues:
        return atom_name

    if is_n_terminal and atom_name in {"H", "H2", "H3"}:
        return {"H": "HT1", "H2": "HT2", "H3": "HT3"}[atom_name]

    if is_c_terminal and atom_name in {"O", "OXT"}:
        return {"O": "OT1", "OXT": "OT2"}[atom_name]

    if resname == "GLY" and atom_name in {"HA2", "HA3"}:
        return {"HA2": "HA1", "HA3": "HA2"}[atom_name]

    # OpenMM numbers methylene hydrogen pairs 2/3;
    # CHARMM36 numbers these pairs 1/2.
    methylene_groups = {
        "ARG": ("B", "G", "D"),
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

    for group in methylene_groups.get(resname, ()):
        if atom_name in (f"H{group}2", f"H{group}3"):
            return atom_name[:-1] + str(int(atom_name[-1]) - 1)



    # OpenMM/PDBFixer and CHARMM36 use different ILE atom names.
    if resname == "ILE":
        ile_names = {
            "CD1": "CD",
            "HD11": "HD1",
            "HD12": "HD2",
            "HD13": "HD3",
            "HG12": "HG11",
            "HG13": "HG12",
        }
        if atom_name in ile_names:
            return ile_names[atom_name]

    # CHARMM36 names the serine hydroxyl hydrogen HG1,
    # whereas OpenMM/PDBFixer uses HG.
    if resname == "SER" and atom_name == "HG":
        return "HG1"

    if atom_name == "H":
        return "HN"

    return atom_name

def normalize_charmm36_pdb(pdb_path):
    """Normalize protein atom names in a PDB without changing coordinates."""
    from pathlib import Path

    path = Path(pdb_path)
    lines = path.read_text().splitlines(keepends=True)

    # Identify terminal residues independently for each chain.
    chain_residues = {}
    for line in lines:
        if not line.startswith(("ATOM  ")):
            continue

        chain = line[21:22]
        residue_key = (line[22:26], line[26:27])
        residues = chain_residues.setdefault(chain, [])
        if residue_key not in residues:
            residues.append(residue_key)

    termini = {
        chain: (residues[0], residues[-1])
        for chain, residues in chain_residues.items()
        if residues
    }

    normalized = []
    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            normalized.append(line)
            continue

        chain = line[21:22]
        residue_key = (line[22:26], line[26:27])
        resname = line[17:20].strip()
        atom_name = line[12:16].strip()

        first, last = termini[chain]

        new_name = charmm36_atom_name(
            resname,
            atom_name,
            is_n_terminal=(residue_key == first),
            is_c_terminal=(residue_key == last),
        )

        normalized.append(
            line[:12] + f"{new_name:4s}" + line[16:]
        )

    path.write_text("".join(normalized))


def main():
    """Command-line entry point for protein preparation."""
    args = parse_args()
    prepare_protein(args.inp, args.out, pH=args.ph)


if __name__ == "__main__":
    main()
