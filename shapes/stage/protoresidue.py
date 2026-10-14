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

    @classmethod
    def from_atoms(cls, atoms, resid=0, resname="UNK", chainid=""):
        """
        Build a single Residue holding the given atoms.

        The atoms are taken as given: no check is made that they actually
        share the same residue identity. Use group_atoms() to split a mixed
        list of atoms into residues first.

        Parameters
        ----------
        atoms : iterable
            Atom objects to place in the residue.
        resid : int, optional
            Numerical residue identifier.
        resname : str, optional
            Residue name, e.g. LEU, SER, POPC.
        chainid : str, optional
            Chain identifier, empty if absent.

        Returns
        -------
        Residue
        """

        residue = cls(resid=resid, resname=resname, chainid=chainid)
        for atom in atoms:
            residue.addItem(atom)

        return residue

    @staticmethod
    def group_atoms(atoms):
        """
        Split a flat list of atoms into residues.

        Atoms are grouped on the key (chainid, resid, resname), so residues
        carrying the same number in different chains stay separate. The
        returned list follows the order in which each residue is first met,
        which for a file read in sequence is the order in that file.

        Atoms missing any of the three attributes fall back to the Residue
        defaults, so a molecule with no residue data at all collapses into
        one ("", -1, "UNK") residue rather than raising.

        Basically the process is:

            flat atom list
                   |
            group atoms by:
               chainid + resid + resname
                   |
            create Residue objects

        Parameters
        ----------
        atoms : iterable
            Atom objects to group.

        Returns
        -------
        list of Residue
            One Residue per distinct (chainid, resid, resname), in order of
            first appearance, e.g. [Residue(LEU 1), Residue(SER 2)].
        """

        # maps (chainid, resid, resname) -> Residue, for fast lookup while
        # iterating; residue_order keeps first-appearance order, which a
        # dict alone would not guarantee across Python versions
        residue_map = {}
        residue_order = []

        for atom in atoms:

            # a default is used so that the code does not crash if the atom
            # doesn't carry one of these attributes
            resname = getattr(atom, "resname", "UNK")
            resid = getattr(atom, "resid", -1)
            chainid = getattr(atom, "chainid", "")

            # define unique residue identity, example: ("A", 5, "LEU")
            key = (chainid, resid, resname)

            if key not in residue_map:
                residue_map[key] = Residue(
                    resid=resid,
                    resname=resname,
                    chainid=chainid
                )
                residue_order.append(key)

            residue_map[key].addItem(atom)

        return [residue_map[key] for key in residue_order]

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
