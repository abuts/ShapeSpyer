"""
Residue container for proteins and potentially for other polymer-like molecules.

A Residue groups atoms that belong to the same biological residue,
for example:

    LEU 1
    SER 2
    ALA 3

This is different from a Molecule. For proteins, the Molecule is the
whole chain/protein, while Residues are the amino-acid units inside it.
"""


class Residue:
    """
    Container for all atoms belonging to one residue.
    """

    def __init__(
        self,
        resid=0,
        resname="UNK",
        chainid=""
    ):
        # numerical residue identifier from the PDB file.
        # example: 1, 2, 3, ...
        self.resid = resid

        # residue name from the PDB file
        # example: LEU, SER, ALA, POPC, etc
        self.resname = resname

        # chain identifier from the PDB file
        # example: A, B, or empty string if absent
        self.chainid = chainid

        # list of Atom objects belonging to this residue
        self.items = []

    def addItem(self, atom):
        """
        Add one atom to this residue.
        """

        # store a reference to the atom inside the residue
        self.items.append(atom)

    def __repr__(self):
        """
        Define how the residue is printed.

        Example output:
            Residue(LEU 1 natoms=21)
        """

        return (
            f"Residue("
            f"{self.resname} "
            f"{self.resid} "
            f"natoms={len(self.items)})"
        )
