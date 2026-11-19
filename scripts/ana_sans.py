#!/usr/bin/env python3
"""
Compute the SANS curve I(q) of an aggregate in an atomistic structure, with SincCity.

The aggregate is the atoms of the residues named on the command line; water and ions
are left out, the solvent being a constant SLD. Each residue's elements come from the
masses in its .itp: nothing is guessed from atom names. One curve is written per
solvent SLD, as <out>_sld<value>.dat (two columns, as SasView reads them), and
<out>.json holds SincCity's settings and notes.

Example:
    ana-sans -i SDS80-NAT80-wTIP3-eq5.gro --rnames SDS --itp toppar/SDS.itp \\
             --sld -0.56,6.36 -o SDS80-eq5
"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

import argparse
import json
from pathlib import Path

from sinccity import GenericScatteringCalculator

from shapes.ioports.iotop import ITPTopology

# ITPTopology's mass for an atom line without one; no element weighs exactly this
MISSING_MASS = 1.0


def topology_masses(itp: Path, residue: str) -> tuple[float, ...]:
    """The masses of a residue's atoms in an .itp, in the file's order.

    Parameters
    ----------
    itp : Path
        The topology file.
    residue : str
        The residue name whose atoms are taken; other molecule types in the file are
        left out.

    Returns
    -------
    tuple[float, ...]
        One mass per atom, in u.

    Raises
    ------
    ValueError
        If the file holds no atom of the residue, or some atom has no mass column.
    """
    atoms = [atom for atom in ITPTopology(itp).atoms if atom.residue["name"] == residue]
    if not atoms:
        err_msg = f"{itp} holds no atoms of residue {residue}"
        raise ValueError(err_msg)
    masses = tuple(atom.mass for atom in atoms)
    if MISSING_MASS in masses:
        err_msg = f"{itp} gives no mass for some atoms of {residue}; add the mass column"
        raise ValueError(err_msg)
    return masses


def main(argv: list[str] | None = None) -> None:
    """Compute and write the curves the command line asks for.

    Parameters
    ----------
    argv : list[str] | None, default=None
        The arguments, without the program name; None takes them from the command line.
    """
    parser = argparse.ArgumentParser(
        prog="ana-sans",
        description="Compute the SANS curve I(q) of an aggregate in an atomistic "
                    "structure with SincCity, one curve per solvent SLD",
    )
    parser.add_argument("-i", "--inp", required=True, help="the structure, .gro or .pdb")
    parser.add_argument(
        "--rnames", required=True, help="residue names of the aggregate, comma-separated"
    )
    parser.add_argument(
        "-t", "--itp", required=True,
        help="one .itp per residue name, comma-separated, in the order of --rnames",
    )
    parser.add_argument(
        "--sld", default="-0.56",
        help="solvent SLDs in 1e-6/Ang^2, buffer included, comma-separated; one curve "
             "each {-0.56*}",
    )
    parser.add_argument(
        "--deut", default="", help="deuterated residue names, comma-separated, for every curve"
    )
    parser.add_argument(
        "-g", "--qgrid", default="0.002,0.2,256",
        help="qmin,qmax,npoints in 1/Ang, log spacing {0.002,0.2,256*}",
    )
    parser.add_argument(
        "--spread", type=float, default=0.25,
        help="relative standard deviation of the size; 0 is one size {0.25*}",
    )
    parser.add_argument(
        "--kernel", default="auto", choices=("auto", "histogram", "average", "pairs"),
        help="how SincCity sums the Debye formula: auto is the histogram for atoms, "
             "exact for any shape; average is fast but exact only for round aggregates "
             "{auto*}",
    )
    parser.add_argument(
        "-o", "--out", help="base name of the output files {the structure's name*}"
    )
    args = parser.parse_args(argv)

    residues = args.rnames.split(",")
    itps = args.itp.split(",")
    if len(itps) != len(residues):
        parser.error(f"--itp names {len(itps)} files for {len(residues)} residue names")
    masses = {
        residue: topology_masses(Path(itp), residue)
        for residue, itp in zip(residues, itps, strict=True)
    }
    q_min, q_max, q_points = args.qgrid.split(",")
    out = args.out or Path(args.inp).stem

    calculator = GenericScatteringCalculator()
    calculator.load_structure(args.inp, residues=residues, masses=masses)
    calculator.set_q_grid(float(q_min), float(q_max), int(q_points))
    calculator.set_params(
        deuterated=[name for name in args.deut.split(",") if name],
        size_pd=args.spread,
        kernel=args.kernel,
    )
    series = [
        {"label": f"sld{float(value):g}", "params": {"sld_solvent": float(value)}}
        for value in args.sld.split(",")
    ]
    profiles = calculator.calculate_series(series)
    for profile in profiles:
        profile.save_csv(f"{out}_{profile.label}.dat")
    record = {
        "settings": calculator.get_settings(),
        "series": series,
        "notes": {profile.label: list(profile.notes) for profile in profiles},
    }
    Path(f"{out}.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
# end of main()


if __name__ == "__main__":
    main()
