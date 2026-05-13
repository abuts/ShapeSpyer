"""
Residue container for proteins and polymers
"""

class Residue:
    def __init__(
        self,
        resid=0,
        resname="UNK",
        chainid=""
    ):
        self.resid = resid
        self.resname = resname
        self.chainid = chainid

        # atoms belonging to this residue
        self.items = []

    def addItem(self, atom):
        self.items.append(atom)

    def __repr__(self):
        return (
            f"Residue("
            f"{self.resname} "
            f"{self.resid} "
            f"natoms={len(self.items)})"
        )
