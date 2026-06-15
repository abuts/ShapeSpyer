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

Adapts `gmx-setup-multi.bsh`'s positional grammar - but **not verbatim**. The bash's
`solute_atom_nums` (its positional arg 3) is **dropped**: atoms-per-molecule is read
straight from the `.itp` (`ComponentData.atoms`), so a user-typed count is redundant -
at best a cross-check, at worst a silent disagreement with the topology that the bash
trusted blindly. Removing it shifts the trailing positionals up by one slot:

    gmx-setup-equil <config.gro> <solute_names> \\
                    [c-ion_names] [salt_pairs_num [salt_ion1 salt_ion2]]

with comma-delimited lists, the `-1 => #molecules` salt sentinel (which this CLI
actually implements, unlike the bash), and **two parallel counter-ion spellings** in
the `c-ion_names` field:

  * **positional** - one field per solute, aligned to `solute_names` by order
    (the bash spelling), each `name` / `name:count` / `none`::

        NAT,BRA:80,none

  * **keyed** - `solute:ion:mode` triples, matched to solutes by resname, in any
    order, subset allowed (a solute not listed gets no counter-ion)::

        CTA:BRA:charge,SDS:NAT:match

A single component is just one entry in the lists, so this one script covers both bash
orchestrators (N = 1 and N > 1). The descriptive name is derived once
(`SimulationSystem.basename`). The name->path glue below is the bash filename contract
(`{name}.itp`, `single-ion{name}.gro`), CLI-local by design.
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


def parse_keyed_counterion_token(
    token: str,
) -> "tuple[str, str | None, int | str]":
    """Parse one keyed `solute_resname:counter-ion_name:mode` field.

    Returns ``(solute_resname, counter-ion name | None, count-mode)``. The `mode` part
    mirrors `parse_counterion_token`: an integer, ``match``, or ``charge``; a ``none`` /
    empty ion means the solute carries no counter-ion. Exactly two colons identify this
    spelling, disambiguating it from the positional ``name:count`` one.
    """
    solute, ion, count = (part.strip() for part in token.split(":"))
    if ion.lower() in _SKIP_TOKENS:
        return solute, None, "charge"
    if count.lstrip("+-").isdigit():
        return solute, ion, int(count)
    if count.lower() in ("match", "charge"):
        return solute, ion, count.lower()
    raise ValueError(f"invalid counter-ion mode '{count}' in '{token}' "
                     f"(use an integer, 'match', or 'charge')")


def resolve_counterions(
    field: str, names: list[str]
) -> "list[tuple[str | None, int | str]]":
    """Resolve the `c-ion_names` field into a per-solute ``(name | None, mode)`` list.

    Two parallel spellings are auto-detected. If *every* token is a ``solute:ion:mode``
    triple (exactly two colons) the **keyed** form is used - matched to `names` by
    resname, in any order, subset allowed (a solute not listed gets no counter-ion).
    Otherwise the **positional** form is used - one field per solute, aligned to `names`
    by order (the bash spelling). The result is always aligned to `names`.

    Parameters
    ----------
    field : str
        The raw `c-ion_names` CLI value (may be empty for "no counter-ions").
    names : list[str]
        The parsed solute names, defining the output order.

    Returns
    -------
    list[tuple[str | None, int | str]]
        One ``(counter-ion name | None, count-mode)`` per solute, in `names` order.

    Raises
    ------
    ValueError
        On a positional length mismatch, a keyed duplicate / unknown solute, or a
        malformed token.
    """
    if not field.strip():
        return [(None, "charge")] * len(names)
    tokens = InputParser.list_of_strings(field)
    if all(token.count(":") == 2 for token in tokens if token.strip()):
        spec: dict[str, tuple[str | None, int | str]] = {}
        for token in tokens:
            solute, ion, mode = parse_keyed_counterion_token(token)
            if solute in spec:
                raise ValueError(f"duplicate counter-ion entry for solute '{solute}'")
            spec[solute] = (ion, mode)
        unknown = sorted(set(spec) - set(names))
        if unknown:
            raise ValueError(
                f"counter-ion spec names unknown solute(s) {unknown}; "
                f"known solutes are {names}")
        return [spec.get(name, (None, "charge")) for name in names]
    if len(tokens) != len(names):
        raise ValueError(
            f"{len(names)} solutes but {len(tokens)} counter-ion fields")
    return [parse_counterion_token(token) for token in tokens]


def _build_components(
    names: list[str], specs: "list[tuple[str | None, int | str]]"
) -> list[ComponentData]:
    """Build one `ComponentData` per solute, attaching its resolved counter-ion.

    Parameters
    ----------
    names : list[str]
        Solute molecule names; each maps to a ``toppar/<name>.itp`` topology include.
        Atoms-per-molecule is read from that `.itp` (`ComponentData.atoms`) - no
        user-supplied count is needed or accepted (that bash arg was dropped).
    specs : list[tuple[str | None, int | str]]
        Per-solute ``(counter-ion name | None, count-mode)``, aligned to `names`, as
        resolved by `resolve_counterions` from either counter-ion spelling.

    Returns
    -------
    list[ComponentData]
        One component per solute, in input order, each carrying its counter-ion.
    """
    components: list[ComponentData] = []
    for name, (ci_name, mode) in zip(names, specs):
        counterion = None
        if ci_name is not None:
            counterion = IonData(
                TOPDIR / f"single-ion{ci_name}.gro", topfile=TOPDIR / f"{ci_name}.itp")
        components.append(ComponentData(
            counterion=counterion, counterion_count=mode,
            topfile=TOPDIR / f"{name}.itp"))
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
            return "<salt_pairs> (arg 4)"
        return "<salt_ion1>/<salt_ion2> (args 5-6)"
    if head == "components":
        sol = ""
        if len(parts) > 1 and parts[1].isdigit() and int(parts[1]) < len(names):
            sol = f" for solute '{names[int(parts[1])]}'"
        if "counterion_count" in parts:
            return f"<c-ion_names> NAME:count field{sol}"
        if "counterion" in parts:
            return f"<c-ion_names> (arg 3){sol}"
        if "residue_names" in parts or "charge" in parts:
            return f"its toppar/*.itp topology{sol}"
        return f"<solute_names> (arg 2){sol}"
    return f"({attr})"


def main(argv: list[str] = sys.argv) -> int:
    """Assemble a solvated, charge-balanced GROMACS system from the CLI grammar.

    Parses the (adapted, non-verbatim) ``gmx-setup-multi.bsh`` positional arguments -
    `solute_atom_nums` dropped, atoms read from the `.itp` - builds one component per
    solute (with optional counter-ions), optionally adds salt, then solvates and
    writes the coordinates/topology pair via `SimulationSystem.setup`.

    Parameters
    ----------
    argv : list[str], optional
        Command-line arguments including the program name at index 0, by default
        `sys.argv`. The remaining positionals are
        ``<config.gro> <solute_names> [c-ion_names]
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
        "c_ion_names", nargs="?", default="",
        help="counter-ions, either positional (name / name:count / none, one per solute) "
             "or keyed (solute:ion:mode triples, matched by resname, any order)",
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

    try:
        specs = resolve_counterions(args.c_ion_names, names)
    except ValueError as err:
        logger.error(f"{err} - FULL STOP!")
        return 1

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
        components = _build_components(names, specs)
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
