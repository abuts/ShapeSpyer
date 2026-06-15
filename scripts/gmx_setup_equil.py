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
derived once (`SimulationSystem.basename`). The name->path glue below is the bash filename
contract (`{name}.itp`, `single-ion{name}.gro`), CLI-local by design.
"""

import argparse
import sys
from pathlib import Path

from shapes.basics.input import InputParser
from shapes.basics.utils import LogConfiguration
from shapes.sim import ComponentData, IonData, SaltData, SimulationSystem, SolventData
from shapes.sim.gromacs import GromacsEngine

# where the topology/force-field files live (the bash TOPDIR); the filename
# contract is `<TOPDIR>/<name>.itp` for topologies and
# `<TOPDIR>/single-ion<name>.gro` for the single-ion coords seed (gmx -ci)
TOPDIR = Path("toppar")

# fixed water model, as in the bash (CHARMM standard)
SOLVENT_RESNAME = "TIP3"
SOLVENT_BOX = "spc216.gro"

_SALT_DEFAULT_CATION = "NAT"
_SALT_DEFAULT_ANION = "CLA"
_SKIP_TOKENS = {"", "none"}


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


def _build_components(
    names: list[str], atom_nums: list[int], ci_tokens: list[str]
) -> list[ComponentData]:
    """Build one `ComponentData` per solute, cross-checking its atom count vs the .itp.

    Parameters
    ----------
    names : list[str]
        Solute molecule names; each maps to a ``toppar/<name>.itp`` topology include.
    atom_nums : list[int]
        Declared atoms-per-molecule for each solute, validated against the .itp.
    ci_tokens : list[str]
        Per-solute counter-ion fields (``name`` / ``name:count`` / ``none``), parsed
        by `parse_counterion_token`.

    Returns
    -------
    list[ComponentData]
        One component per solute, in input order, each carrying its counter-ion.

    Raises
    ------
    ValueError
        If a solute's declared atom count disagrees with the count in its .itp.
    """
    components: list[ComponentData] = []
    for name, natoms, token in zip(names, atom_nums, ci_tokens):
        ci_name, mode = parse_counterion_token(token)
        counterion = None
        if ci_name is not None:
            counterion = IonData(
                TOPDIR / f"single-ion{ci_name}.gro", topfile=TOPDIR / f"{ci_name}.itp")
        comp = ComponentData(counterion=counterion, counterion_count=mode,
                             topfile=TOPDIR / f"{name}.itp")
        if comp.atoms != natoms:
            raise ValueError(
                f"solute '{name}': given {natoms} atoms/molecule but its .itp has "
                f"{comp.atoms} - mismatch (drop the count, it is read from the .itp)")
        components.append(comp)
    return components


def _cli_option_for(attr: str, names: list[str]) -> str:
    """Map a `SimulationSystem` attribute path to the CLI option that controls it.

    Turns each `Issue` into an actionable hint - which positional argument / field the
    user should fix. `names` (the solute list, positional 2) lets a ``components.<i>...``
    path name the specific solute.

    Parameters
    ----------
    attr : str
        A dotted attribute path from `Issue.attrs`, e.g.
        ``"components.0.counterion.charge"``.
    names : list[str]
        The parsed solute names, indexed by the component index embedded in `attr`.

    Returns
    -------
    str
        A short description of the controlling CLI option.
    """
    parts = attr.split(".")
    head = parts[0]
    if head == "structure":
        return "<config.gro> (arg 1)"
    if head == "salt":
        if "pairs" in parts:
            return "<salt_pairs> (arg 5)"
        return "<salt_ion1>/<salt_ion2> (args 6-7)"
    if head == "components":
        sol = ""
        if len(parts) > 1 and parts[1].isdigit() and int(parts[1]) < len(names):
            sol = f" for solute '{names[int(parts[1])]}'"
        if "counterion_count" in parts:
            return f"<c-ion_names> NAME:count field{sol}"
        if "counterion" in parts:
            return f"<c-ion_names> (arg 4){sol}"
        if "residue_names" in parts or "charge" in parts:
            return f"its toppar/*.itp topology{sol}"
        return f"<solute_names> (arg 2){sol}"
    return f"({attr})"


def main(argv: list[str] = sys.argv) -> int:
    """Assemble a solvated, charge-balanced GROMACS system from the CLI grammar.

    Parses ``gmx-setup-multi.bsh``'s positional arguments, builds one component per
    solute (with optional counter-ions), optionally adds salt, then solvates and
    writes the coordinates/topology pair via `SimulationSystem.setup`.

    Parameters
    ----------
    argv : list[str], optional
        Command-line arguments including the program name at index 0, by default
        `sys.argv`. The remaining positionals are
        ``<config.gro> <solute_names> <solute_atom_nums> [c-ion_names]
        [salt_pairs [salt_ion1 salt_ion2]]`` with comma-delimited lists.

    Returns
    -------
    int
        Process exit status: ``0`` on success (or ``-h``/``--help``), ``1`` on an
        argument/validation error.
    """
    logger = LogConfiguration().logger

    parser = argparse.ArgumentParser(
        prog="gmx-setup-equil",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "config", metavar="config.gro",
        help="initial configuration file (.gro) to build the system from",
    )
    parser.add_argument(
        "solute_names",
        help="comma-delimited solute molecule name(s), e.g. 'SDS' or 'SDS,CTAB'",
    )
    parser.add_argument(
        "solute_atom_nums",
        help="comma-delimited atoms-per-molecule, one per solute (cross-checked vs the .itp)",
    )
    parser.add_argument(
        "c_ion_names", nargs="?", default="",
        help="comma-delimited counter-ion field(s) (name / name:count / none), one per solute",
    )
    parser.add_argument(
        "salt_pairs", nargs="?", type=int, default=None,
        help="number of salt pairs to add (-1 => one pair per solute molecule)",
    )
    parser.add_argument(
        "salt_ion1", nargs="?", default=None,
        help=f"positive salt-ion name (default: {_SALT_DEFAULT_CATION})",
    )
    parser.add_argument(
        "salt_ion2", nargs="?", default=None,
        help=f"negative salt-ion name (default: {_SALT_DEFAULT_ANION})",
    )

    # no arguments => show help rather than argparse's terse missing-argument error
    if len(argv) <= 1:
        parser.print_help()
        return 0

    args = parser.parse_args(argv[1:])

    names = InputParser.list_of_strings(args.solute_names)
    atom_nums = InputParser.list_of_ints(args.solute_atom_nums)
    if len(names) != len(atom_nums):
        logger.error(
            f"{len(names)} solute names but {len(atom_nums)} atom counts - FULL STOP!"
        )
        return 1

    if args.c_ion_names.strip():
        ci_tokens = InputParser.list_of_strings(args.c_ion_names)
        if len(ci_tokens) != len(names):
            logger.error(
                f"{len(names)} solutes but {len(ci_tokens)} counter-ion fields - FULL STOP!"
            )
            return 1
    else:
        ci_tokens = [""] * len(names)

    # salt (optional): salt_pairs (-1 => #molecules) with an optional ion-name pair;
    # a lone salt_ion1 (one name, not two) is an error, as in the bash
    salt_num: int | None = args.salt_pairs
    if args.salt_ion1 is not None and args.salt_ion2 is None:
        logger.error(
            "Provide 2 names for salt ions (default: NAT / CLA for NaCl) - FULL STOP!"
        )
        return 1
    cation_name = args.salt_ion1 or _SALT_DEFAULT_CATION
    anion_name = args.salt_ion2 or _SALT_DEFAULT_ANION

    logger.info("Creating topology template based on the parameters given ...")

    # build the value objects + the system; a missing / garbled .itp or single-ion .gro
    # surfaces here as a clean error rather than a raw traceback
    try:
        components = _build_components(names, atom_nums, ci_tokens)
        solvent = SolventData(SOLVENT_BOX, topfile=TOPDIR / f"{SOLVENT_RESNAME}.itp")
        system = SimulationSystem(
            args.config, components, solvent=solvent, engine=GromacsEngine())
        if salt_num is not None:
            # the -1 sentinel resolves against the structure's molecule counts (bash
            # parity, but actually implemented): total number of solute molecules
            try:
                pairs = salt_num if salt_num >= 0 else sum(system.molecule_counts.values())
            except Exception:
                pairs = 0          # unreadable structure -> reported by system.issues below
            system.salt = SaltData(
                IonData(TOPDIR / f"single-ion{cation_name}.gro",
                        topfile=TOPDIR / f"{cation_name}.itp"),
                IonData(TOPDIR / f"single-ion{anion_name}.gro",
                        topfile=TOPDIR / f"{anion_name}.itp"),
                pairs)
    except Exception as err:
        logger.error(
            f"cannot build the system inputs (check names / toppar .itp files): {err}")
        return 1

    for comp in components:
        if comp.counterion is not None:
            logger.info(
                f"Adding counterions '{comp.counterion.resname}' for solute "
                f"'{comp.resname}' to configuration ...")
    if system.salt is not None:
        logger.info(
            f"Adding {system.salt.pairs} salt pairs '{cation_name}' (+) / "
            f"'{anion_name}' (-) to configuration ...")

    # report EVERY validation problem at error level - not just the first, as setup()
    # would via validate() - naming the CLI option behind each, then stop before the engine
    issues = system.issues
    if issues:
        logger.error(f"{len(issues)} problem(s) with the requested system - FULL STOP!")
        for issue in issues:
            opts = "; ".join(sorted({_cli_option_for(a, names) for a in issue.attrs}))
            logger.error(f"  {issue.error}  [set via: {opts}]")
        return 1

    logger.info(
        f"The solute will be solvated with '{SOLVENT_RESNAME}' water model - "
        f"standard in CHARMM FF.")

    try:
        coordinates, topology = system.setup()
    except Exception as err:
        logger.error(f"system setup failed in the GROMACS engine: {err}")
        return 1
    logger.info(f"Wrote '{coordinates}' and '{topology}' - ALL DONE!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
