#!/usr/bin/env python3
"""
Build the nine per-group number-density profiles that dspc_rat's
build_npz_all_apl.py expects (carbon, nitrogen, phosphorus, oxygen,
hydrogen_heads, hydrogen_tails, hydrogen_linker, hydrogen_methyl, water),
from a NAMD DSPC monolayer trajectory.

This bins density by exact atom name (e.g. "C13", "H18R"), which
ana-trajectory's own Densities() does not expose - it only ever produces
per-chemical-element or per-automatic-heavy-atom-cluster profiles, both of
which collapse the structural (head/linker/tail/methyl) distinction these
nine files depend on. So this script reads trajectories directly with the
same DCDTrajectory/update_molsys machinery ana-trajectory itself uses
(shapes.ioports.iotraj), rather than going through ana_trajectory.py or
Densities(), and does its own exact-atom-name z-binning.

Usage:
  namd-dspc-monolayer-groupdens -r <ref.pdb> -d <traj.dcd> [-b <bin_size>] [-o <outdir>]
  namd-dspc-monolayer-groupdens (-h | --help)

Example
-------
Produce the nine .dat files from a finished production run, then feed them
into the existing build_npz_all_apl.py to get the candidate NPZ dspc_rat
loads (the output directory must be named after the APL value in A^2):

    namd-dspc-monolayer-groupdens \\
        -r config_DSPC_monolayer_solvated.pdb \\
        -d config_DSPC_monolayer_solvated_prod.dcd \\
        -o Sims/51.74

    cd Sims && python build_npz_all_apl.py
    # -> CREATED Sims/51.74/DSPC_monolayer_51p74_noSalt_resample.npz

Sanity-check the output before trusting it: phosphorus (headgroup) should
peak closer to the water slab (z near 0) than carbon (tails):

    sort -k2 -g -r Sims/51.74/phosphorus.dat | head -3
    sort -k2 -g -r Sims/51.74/carbon.dat | head -3

See pythonRAT/docs/trajectory_to_candidate_profiles.md (in the
MD_Reflectivity repo) for the full procedure, including a worked example
using the bundled examples/NAMD_DSPC_Monolayer test trajectory.
"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

import argparse
import logging
from pathlib import Path

import numpy as np

from shapes.basics.utils import LogConfiguration
from shapes.ioports.iotraj import DCDTrajectory

logger = logging.getLogger("__main__")


# Atom-name groupings for CHARMM36 DSPC, validated to cover all 142 atoms
# of one DSPC molecule (44 carbon, 88 hydrogen, 1 N, 8 O, 1 P) exactly once,
# with no gaps or overlaps (see tests/shapes_unit_tests/test_namd_dspc_monolayer_groupdens.py).
# Source: VL's original postprocessing_monolayer.py atom lists.
_CARBON_HEADS = ["C11", "C12", "C13", "C14", "C15"]
_CARBON_LINKER = ["C1", "C2", "C3"]
_CARBON_TAILS = [
    "C210", "C211", "C212", "C213", "C214", "C215", "C21", "C31",
    "C22", "C23", "C24", "C25", "C26", "C27", "C28", "C29",
    "C310", "C311", "C313", "C312", "C314", "C315", "C216", "C217",
    "C316", "C317", "C32", "C33", "C34", "C35", "C36", "C37", "C38", "C39",
]
_CARBON_METHYL = ["C218", "C318"]

_HYDROGEN_HEADS = [
    "H15A", "H15B", "H15C", "H13A", "H13B", "H13C", "H14A", "H14B", "H14C",
    "H11A", "H11B", "H12A", "H12B",
]
_HYDROGEN_LINKER = ["HA", "HB", "HS", "HX", "HY"]
_HYDROGEN_TAILS = [
    "H2S", "H2R", "H3S", "H3R", "H4S", "H4R", "H5S", "H5R", "H6S", "H6R",
    "H7S", "H7R", "H8S", "H8R", "H9S", "H9R", "H10S", "H10R", "H11S", "H11R",
    "H12S", "H12R", "H13S", "H13R", "H14S", "H14R", "H15S", "H15R",
    "H16R", "H16S", "H2Y", "H2X", "H3Y", "H3X", "H4Y", "H16Y", "H16X",
    "H17R", "H17S", "H17Y", "H17X", "H4X", "H5Y", "H5X", "H6Y", "H6X",
    "H7Y", "H7X", "H8Y", "H8X", "H9Y", "H9X", "H10Y", "H10X", "H11Y", "H11X",
    "H12Y", "H12X", "H13Y", "H13X", "H14Y", "H14X", "H15Y", "H15X",
]
_HYDROGEN_METHYL = ["H18R", "H18S", "H18T", "H18X", "H18Y", "H18Z"]

# Groups required by dspc_rat's build_npz_all_apl.py (REQUIRED_FILES).
DSPC_GROUPS = {
    "carbon": _CARBON_HEADS + _CARBON_LINKER + _CARBON_TAILS + _CARBON_METHYL,
    "nitrogen": ["N"],
    "phosphorus": ["P"],
    "oxygen": ["O11", "O12", "O13", "O14", "O21", "O22", "O31", "O32"],
    "hydrogen_heads": _HYDROGEN_HEADS,
    "hydrogen_linker": _HYDROGEN_LINKER,
    "hydrogen_tails": _HYDROGEN_TAILS,
    "hydrogen_methyl": _HYDROGEN_METHYL,
}


def parse_args():
    parser = argparse.ArgumentParser(
        prog="namd-dspc-monolayer-groupdens",
        description=(
            "Build the nine per-group number-density profiles dspc_rat's "
            "build_npz_all_apl.py expects, from a NAMD DSPC monolayer trajectory."
        ),
    )
    parser.add_argument("-r", "--ref", dest="ref_file", required=True,
                        help="Reference configuration file (.gro/.pdb)")
    parser.add_argument("-d", "--dcd", dest="dcd_file", required=True,
                        help="Input trajectory file (.dcd)")
    parser.add_argument("-b", "--bin-size", dest="bin_size", type=float, default=0.5,
                        help="Z-bin size in Angstrom [default: 0.5]")
    parser.add_argument("-o", "--outdir", dest="outdir", default=".",
                        help="Output directory for the group .dat files [default: .]")
    parser.add_argument("--resname", dest="resname", default="DSPC",
                        help="Lipid residue name [default: DSPC]")
    parser.add_argument("--water-resname", dest="water_resname", default="TIP3",
                        help="Water residue name [default: TIP3]")
    return parser.parse_args()


def _num_bins_for(dcd, bin_size):
    """Fix a bin count/z-range covering the largest Z box seen in the trajectory."""
    z_max_seen = max(frame.cell_params.c for frame in dcd.frames)
    num_bins = int(z_max_seen / bin_size)
    if num_bins % 2:
        num_bins += 1
    return num_bins


def accumulate_densities(dcd, resnames, bin_size, num_bins):
    """Bin every atom of every residue in resnames by its exact atom name.

    Returns {(residue_name, atom_name): summed_density_array}, already
    divided by the number of frames and by (xy_area * bin_size) per frame,
    i.e. a frame-averaged number density, not yet leaflet-folded.
    """
    z_max = bin_size * num_bins
    z_mid = z_max * 0.5

    accum = {}
    n_frames = 0

    for iframe in range(len(dcd.frames)):
        frame = dcd.frames[iframe]
        molsys = dcd.update_molsys(frame, is_MolPBC=True)

        area = frame.cell_params.a * frame.cell_params.b
        binc = 1.0 / (area * bin_size)

        for mset in molsys.items:
            if mset.name not in resnames:
                continue
            for mol in mset.items:
                for atom in mol.items:
                    key = (mset.name, atom.getName())
                    z = atom.getRvec()[2] + z_mid
                    ibin = int(z / bin_size)
                    if 0 <= ibin < num_bins:
                        if key not in accum:
                            accum[key] = np.zeros(num_bins)
                        accum[key][ibin] += binc

        n_frames += 1

    for key in accum:
        accum[key] /= n_frames

    return accum


def _fold_leaflets(density):
    """Average mirrored bins about the box midplane (in place equivalent).

    This is the vectorised equivalent of averaging the two leaflets of a
    paired-monolayer system, matching VL's original average_monolayers()
    but without discarding either leaflet's data before folding and without
    an O(n^2) file-reparsing loop.
    """
    folded = density.copy()
    lprf = len(folded) - 1
    for i in range(0, int(lprf / 2) + 1):
        avg = (folded[i] + folded[lprf - i]) / 2.0
        folded[i] = avg
        folded[lprf - i] = avg
    return folded


def _one_sided_profile(z_values, density):
    """Crop a box-centred, leaflet-folded profile to one half.

    Takes the z <= 0 half and reverses it, so the result starts near z = 0
    (the water-slab centre of the paired-monolayer box) and runs outward
    toward the air interface at negative z - matching the convention of the
    existing Sims/<APL>/*.dat files.
    """
    mask = z_values <= 0.0
    return z_values[mask][::-1], density[mask][::-1]


def build_group_densities(accum, groups, resname):
    """Sum per-atom frame-averaged densities within each named group."""
    summed = {}

    for group_name, atom_names in groups.items():
        total = None

        for atom_name in atom_names:
            key = (resname, atom_name)
            if key not in accum:
                raise KeyError(
                    f"Group '{group_name}' expects atom '{atom_name}' on "
                    f"residue '{resname}', but it was not found in the "
                    f"trajectory. Check --resname and the reference structure."
                )
            total = accum[key].copy() if total is None else total + accum[key]

        summed[group_name] = total

    return summed


def build_water_density(accum, water_resname):
    """Sum per-atom frame-averaged densities for every atom of the water residue.

    Divides by the number of distinct atom names found (e.g. 3 for TIP3:
    OH2, H1, H2), turning the atomic sum into a molecular number density -
    matching the convention of the existing Sims/<APL>/water.dat files.
    This is purely a scale convention: build_npz_all_apl.py normalises
    water.dat by its own bulk value, so the scale cancels either way.
    """
    water_keys = [key for key in accum if key[0] == water_resname]

    if not water_keys:
        raise KeyError(
            f"No atoms found for water residue '{water_resname}' in the "
            "trajectory. Check --water-resname."
        )

    total = None
    for key in water_keys:
        total = accum[key].copy() if total is None else total + accum[key]

    return total / len(water_keys)


def write_dat(path, z_values, density):
    with open(path, "w") as f:
        for z, d in zip(z_values, density):
            f.write(f"{z} {d}\n")


def main():
    LogConfiguration()

    args = parse_args()

    bin_size = abs(args.bin_size)
    if bin_size < 0.001:
        raise ValueError(f"Bin size must be greater than 0.001 (A), got {args.bin_size}")

    dcd = DCDTrajectory(
        fpath=args.dcd_file,
        fpath_ref=args.ref_file,
        mode="r",
        res_names=[args.resname, args.water_resname],
        tryMassElems=True,
    )

    num_bins = _num_bins_for(dcd, bin_size)
    z_max = bin_size * num_bins
    z_mid = z_max * 0.5
    z_values = np.linspace(-z_mid + bin_size / 2.0, z_mid - bin_size / 2.0, num_bins)

    accum = accumulate_densities(dcd, {args.resname, args.water_resname}, bin_size, num_bins)

    outdir = Path(args.outdir).expanduser()
    outdir.mkdir(parents=True, exist_ok=True)

    group_sums = build_group_densities(accum, DSPC_GROUPS, args.resname)
    group_sums["water"] = build_water_density(accum, args.water_resname)

    for group_name, density in group_sums.items():
        folded = _fold_leaflets(density)
        z_one_sided, density_one_sided = _one_sided_profile(z_values, folded)

        out_path = outdir / f"{group_name}.dat"
        write_dat(out_path, z_one_sided, density_one_sided)
        logger.info(f"Saved {out_path}")

    print(f"Wrote {len(group_sums)} group density files to {outdir}")


if __name__ == "__main__":
    main()
