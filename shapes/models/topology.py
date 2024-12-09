"""
.. module:: models
   :platform: Linux - tested, Windows (WSL Ubuntu) - UNTESTED
   :synopsis: helper functions unfit for inclusion in any abstraction class

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.7 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:


#from shapes.stage.protoatomset import AtomSet

from pathlib import Path


def parse_itp_file(itp_content: str): # AB: based on Saul's parser for CG .itp
    """
    Parse .itp file content

    Parameters
    ----------
    itp_content : str
        Content of the .itp file as string

    Notes
    -----
    Processes the file content to extract:
    - Atoms' attributes from [atoms] section
    - Bonds' definitions from [bonds] section
    - Angles' definitions from [angles] section
    - Dihedrals' definitions from [dihedrals] section
    """

    atoms  = []
    bonds  = []
    angles = []
    diheds = []
    anames = []
    atypes = []

    section = ""

    for line in itp_content.split('\n'):
        line = line.strip()
        if not line or line.startswith(';'):
            continue

        if line.startswith('['):
            section = line.strip('[]').strip()
            continue

        if section == "atoms":
            parts = line.split()
            if len(parts) >= 7:
                atoms.append({ "type": parts[1],
                            "name": parts[4],
                            "residue": {"index": int(parts[2]), "name": parts[3]},
                            "group": int(parts[5]),
                            "charge": float(parts[6]) })
        elif section == "bonds":
            parts = line.split()

            if len(parts) >= 4:
                if len(anames) * len(atypes) == 0:
                    anames = [atom["name"] for atom in atoms]
                    atypes = [atom["type"] for atom in atoms]
                elif len(anames) != len(atypes):
                    print(f"ERROR in [bonds]: incomplete section [atoms] - FULL STOP!\n")
                    break
                idx1, idx2 = int(parts[0]) - 1, int(parts[1]) - 1
                bfunc = int(parts[2])    # function to restrain the bond
                bmean = float(parts[3])  # target bond length / nm
                force = float(parts[4])  # target bond length / nm
                if idx1 < len(anames) and idx2 < len(anames):
                    bonds.append({"indices": (idx1, idx2),
                                  "func": (bfunc, bmean, force),
                                  "name": anames[idx1] + "-" + anames[idx2],
                                  "type": atypes[idx1] + "-" + atypes[idx2]
                                  })
        elif section == "angles":
            parts = line.split()
            if len(parts) >= 5:
                if len(anames) * len(atypes) == 0:
                    anames = [atom["name"] for atom in atoms]
                    atypes = [atom["type"] for atom in atoms]
                elif len(anames) != len(atypes):
                    print(f"ERROR in [angles]: incomplete section [atoms] - FULL STOP!\n")
                    break
                idx1, idx2, idx3 = int(parts[0]) - 1, int(parts[1]) - 1, int(parts[2]) - 1
                afunc = int(parts[3])     # function to restrain the angle
                amean = float(parts[4])   # target angle / degrees
                force = float(parts[5])   # target bond length / nm
                if all(idx < len(anames) for idx in [idx1, idx2, idx3]):
                    angles.append({"indices": (idx1, idx2, idx3),
                                   "func": (afunc, amean, force),
                                   "name": anames[idx1] + "-" +
                                           anames[idx2] + "-" +
                                           anames[idx3],
                                   "type": atypes[idx1] + "-" +
                                           atypes[idx2] + "-" +
                                           atypes[idx3]
                                   })
        elif section == "dihedrals":
            parts = line.split()
            if len(parts) >= 5:
                if len(anames) * len(atypes) == 0:
                    anames = [atom["name"] for atom in atoms]
                    atypes = [atom["type"] for atom in atoms]
                elif len(anames) != len(atypes):
                    print(f"ERROR in [dihedrals]: incomplete section [atoms] - FULL STOP!\n")
                    break
                idx1, idx2, idx3, idx4 = int(parts[0]) - 1, int(parts[1]) - 1, int(parts[2]) - 1, int(parts[3]) - 1
                afunc = int(parts[4])    # function to restrain the angle
                amean = float(parts[5])  # target angle / degrees
                fpar1 = float(parts[6])  # target parameter 1
                fpar2 = float(parts[7]) if len(parts) > 7 else 0.0  # target parameter 2
                if all(idx < len(anames) for idx in [idx1, idx2, idx3, idx4]):
                    diheds.append({"indices": (idx1, idx2, idx3, idx4),
                                   "func": (afunc, amean, fpar1, fpar2),
                                   "name": anames[idx1] + "-" +
                                           anames[idx2] + "-" +
                                           anames[idx3] + "-" +
                                           anames[idx4],
                                   "type": atypes[idx1] + "-" +
                                           atypes[idx2] + "-" +
                                           atypes[idx3] + "-" +
                                           atypes[idx4]
                                   })
    return atoms, bonds, angles, diheds
    #return { "atoms": atoms, "bonds": bonds, "angles": angles, "diheds": diheds }

# end of parse_itp_file()


class MoleculeTopology(object):
    @classmethod
    def from_ITP(cls, fpath):
        """
        Creates an **MoleculeTopology** instance from GROMACS (.itp) topology file.

        Parameters
        ----------
        fpath : str or Path
            Path to the GROMACS (.itp) topology file

        Returns
        -------
        MoleculeTopology
            Initialised MoleculeTopology instance

        Raises
        ------
        ValueError
            If the file format is not supported or file cannot be parsed
        """
        filepath = Path(fpath)

        if not filepath.exists():
            raise FileNotFoundError(f"Topology (.itp) file not found: {filepath}")

        with open(filepath, 'r') as f:
            if filepath.suffix.lower() in ['.itp']:
                print(f"\nReading file: '{filepath}' ...\n")
                atoms, bonds, angles, diheds = parse_itp_file( f.read() )
                #top_data = parse_itp_file( f.read() )
                # try:
                #     mapping_data = yaml.safe_load(f)
                # except yaml.YAMLError as e:
                #     raise ValueError(f"Error parsing YAML file: {e}")
            # elif filepath.suffix.lower() == '.json':
                # try:
                #     mapping_data = json.load(f)
                # except json.JSONDecodeError as e:
                #     raise ValueError(f"Error parsing JSON file: {e}")
            else:
                raise ValueError(f"Unsupported file format: {filepath.suffix}")

            print(f"top_data :\nAtoms = {atoms}\n\nBonds = {bonds}\n\nAngles = {angles}\n\nDihedrals = {diheds}\n")
            # print(f"top_data : {top_data}\n")
        # return cls(top_data)
        return cls(atoms, bonds, angles, diheds)


    def __init__(self, atoms = [], bonds = [], angles = [], diheds = [], smilesTop: list = None):
        self.atoms = atoms
        self.bonds = bonds
        self.angles = angles
        self.diheds = diheds



