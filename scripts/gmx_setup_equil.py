#!/usr/bin/env python3

# This software is provided under The Modified BSD-3-Clause License (Consistent with
# Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root
# directory of the library!

###################################################
#                                                 #
#  Shapespyer - soft matter structure generator   #
#                                                 #
#  gmx-setup-equil: build an equilibration-ready  #
#  GROMACS system (coordinates + topology) from   #
#  a bare-component .gro - the Python twin of      #
#  gmx-setup-multi.bsh, covering N >= 1 solutes.   #
#                                                 #
###################################################

"""`gmx-setup-equil` - assemble a solvated, charge-balanced GROMACS system.

Preserves `gmx-setup-multi.bsh`'s positional grammar verbatim:

    gmx-setup-equil <config.gro> <solute_names> <solute_atom_nums> \\
                    [c-ion_names] [salt_pairs_num [salt_ion1 salt_ion2]]

with comma-delimited lists, `name:count` counter-ion syntax, and the `-1 => #molecules`
salt sentinel (which this CLI actually implements, unlike the bash). A single component
is just one entry in the lists, so this one script covers both bash orchestrators
(N = 1 and N > 1).

Two behaviours are improved *within* the grammar: `solute_atom_nums` is cross-checked
against the `.itp` (a mismatch raises) rather than trusted, and the descriptive name is
derived once (`SolvatedSystem.basename`). The name->path glue below is the bash filename
contract (`{name}.itp`, `single-ion{name}.gro`), CLI-local by design.
"""

import sys
from pathlib import Path

from shapes.sim import ComponentData, IonData, SaltData, SolvatedSystem, SolventData
from shapes.sim.gromacs import GromacsEngine

# where the topology/force-field files live (the bash TOPDIR)
TOPDIR = Path("toppar")

# fixed water model, as in the bash (CHARMM standard)
SOLVENT_RESNAME = "TIP3"
SOLVENT_BOX = "spc216.gro"

_SALT_DEFAULT_CATION = "NAT"
_SALT_DEFAULT_ANION = "CLA"
_SKIP_TOKENS = {"", "none"}


def itp_path(name: str) -> Path:
    """`toppar/<name>.itp` - the topology include for a component / ion."""
    return TOPDIR / f"{name}.itp"


def ion_seed_path(name: str) -> Path:
    """`toppar/single-ion<name>.gro` - the single-ion coords seed (gmx -ci)."""
    return TOPDIR / f"single-ion{name}.gro"


def split_csv(field: str) -> list[str]:
    """Split a comma-delimited CLI list, tolerating surrounding [ ] and whitespace."""
    field = field.strip().lstrip("[").rstrip("]")
    return [tok.strip() for tok in field.split(",")]


def parse_counterion_token(token: str) -> "tuple[str | None, int | str]":
    """Parse one `c-ion` field into (name | None, count-mode).

    Three modes mirror `ComponentData.counterion_count`: an integer (`BRA:80`),
    `BRA:match`, or `BRA:charge`; a bare `BRA` defaults to `charge`. `none` / empty
    means the component carries no counter-ion (a zwitterionic skip).
    """
    token = token.strip()
    if token.lower() in _SKIP_TOKENS:
        return None, "charge"
    if ":" in token:
        name, count = token.split(":", 1)
        count = count.strip()
        if count.lstrip("+-").isdigit():
            return name, int(count)
        if count.lower() in ("match", "charge"):
            return name, count.lower()
        raise ValueError(f"invalid counter-ion count '{count}' in '{token}' "
                         f"(use an integer, 'match', or 'charge')")
    return token, "charge"


def _build_components(names, atom_nums, ci_tokens):
    """One ComponentData per solute, cross-checking the given atom count vs the .itp."""
    components = []
    for name, natoms, token in zip(names, atom_nums, ci_tokens):
        ci_name, mode = parse_counterion_token(token)
        counterion = None
        if ci_name is not None:
            counterion = IonData(ion_seed_path(ci_name), topfile=itp_path(ci_name))
        comp = ComponentData(counterion=counterion, counterion_count=mode,
                             topfile=itp_path(name))
        if comp.atoms != natoms:
            raise ValueError(
                f"solute '{name}': given {natoms} atoms/molecule but its .itp has "
                f"{comp.atoms} - mismatch (drop the count, it is read from the .itp)")
        components.append(comp)
    return components


def main(argv: list[str] = sys.argv) -> int:
    args = argv[1:]
    if not args or args[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if len(args) < 3:
        raise SystemExit("need at least: <config.gro> <solute_names> <solute_atom_nums>")

    config = args[0]
    names = split_csv(args[1])
    atom_nums = [int(x) for x in split_csv(args[2])]
    if len(names) != len(atom_nums):
        raise SystemExit(f"{len(names)} solute names but {len(atom_nums)} atom counts")

    if len(args) > 3 and args[3].strip():
        ci_tokens = split_csv(args[3])
        if len(ci_tokens) != len(names):
            raise SystemExit(f"{len(names)} solutes but {len(ci_tokens)} counter-ion fields")
    else:
        ci_tokens = [""] * len(names)

    # salt (optional): args[4] = pairs (-1 => #molecules); args[5], args[6] = ion names
    salt_num = None
    cation_name, anion_name = _SALT_DEFAULT_CATION, _SALT_DEFAULT_ANION
    if len(args) > 4:
        salt_num = int(args[4])
        if len(args) == 6:
            raise SystemExit("provide TWO salt-ion names (or none for the NAT/CLA default)")
        if len(args) >= 7:
            cation_name, anion_name = args[5], args[6]

    components = _build_components(names, atom_nums, ci_tokens)
    solvent = SolventData(SOLVENT_BOX, topfile=itp_path(SOLVENT_RESNAME))
    system = SolvatedSystem(config, components, solvent=solvent, engine=GromacsEngine())

    if salt_num is not None:
        # the -1 sentinel resolves against the structure's molecule counts (bash parity,
        # but actually implemented): total number of solute molecules
        pairs = salt_num if salt_num >= 0 else sum(system.molecule_counts.values())
        system.salt = SaltData(
            IonData(ion_seed_path(cation_name), topfile=itp_path(cation_name)),
            IonData(ion_seed_path(anion_name), topfile=itp_path(anion_name)),
            pairs)

    coordinates, topology = system.setup()
    print(f"Wrote {coordinates} and {topology}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
