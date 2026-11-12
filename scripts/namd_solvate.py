#!/usr/bin/env python3
"""
This script adds water and ions to the bilayer built by shape. The user can choose whether to not add
any ions, just neutralise the system or add a specific ionic strength in mM. The ion type can also
be chosen.

Water placement depends on --layer_type, because the two geometries built by shape put the
solvent in different places:

    bilayer    - min_z / max_z are taken over *all* atoms, i.e. the outer faces of the
                 membrane. Two water slabs of thickness --zlayer are grown outwards, one
                 above max_z and one below min_z.
    monolayer  - min_z / max_z are taken over the phosphorus atoms only, i.e. the two
                 head-group planes. shape builds the two leaflets head-to-head with their
                 tails pointing outwards into vacuum, so there is a single water slab and
                 it fills the gap *between* the planes. --zlayer is not used here.

Usage:
    namd-solvate
    namd-solvate (-h | --help) 
    namd-solvate [--inp <pdb_file,topology>] [--layer_type <layer_type>] [--out <outfile>] [--zlayer <float>] [--cation <cation>] [--anion <anion>] [--saltconc <saltconc>]

Options:
    -h --help     Show this screen.
    --inp <pdb_file,topology>   Input pdb and its topology file, separated by a comma
    --layer_type <layer_type>   Layer type ('bilayer' or 'monolayer')
    --out <outfile>             Ionized pdb [default: ionized.pdb]
    --zlayer <float>            Thickness of the z layer [default: 20.0]
    --cation <cation>           Species of salt cations - options: LI, NA, MG, K, CA, RU, CS, BA, ZN, CD. [default: NA]
    --anion <anion>             Species of salt anions  [default: CL]
    --saltconc <saltconc>       Salt concentration in mol/L (M), estimated from
                                the number of TIP3 waters (0.15 = 150 mM).
                                Neutralising ions are added separately.
                                [default: 0.0]
                                mM/L (if set to 0.0 and system charge greater or lower than 0, neutralise) [default: 0.0]
"""
# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

###################################################
#                                                 #
#  Shapespyer - soft matter structure generator   #
#               ver. 0.2.3 (beta)                 #
#                                                 #
#  Author: Dr Andrey Brukhno (c) 2020 - 2025      #
#          Daresbury Laboratory, SCD, STFC/UKRI   #
#                                                 #
#  Contrib: MSc Mariam Demir (c) Sep2023 - Feb24  #
#          Daresbury Laboratory, SCD, STFC/UKRI   #
#      (YAML IO, InputParser, topology analyses)  #
#                                                 #
#  Contrib: Dr Michael Seaton (c) 2024            #
#          Daresbury Laboratory, SCD, STFC/UKRI   #
#          (DL_POLY/DL_MESO DPD w-flows, tests)   #
#                                                 #
#  Contrib: Dr Valeria Losasso (c) 2024 - 2025    #
#          Daresbury Laboratory, SCD, STFC/UKRI   #
#        (PDB IO, Bilayer, NAMD w-flows, tests)   #
#                                                 #
#  Contrib: BSc Saul Beck (c) Sep 2024 - Feb 2025 #
#          Daresbury Laboratory, SCD, STFC/UKRI   #
#        (DCD/Martini IO, CG w-flows, examples)   #
#                                                 #
#  Contrib: Dr Ales Kutsepau (c) 2025             #
#          DMSC Postdoc, ESS, DTU, Denmark        #
#         (Options and interfaces, GUI backend)   #
#                                                 #
###################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.2.3 (Beta)"

import math, os
from pathlib import Path
import logging
import argparse
import numpy as np
import random

# AB: The following import only works upon installing Shapespyer:
# pip3 install $PATH_TO_shapespyer
from scipy.spatial import cKDTree
from shapes.basics.functions import timing
from shapes.basics.utils import LogConfiguration
from scripts.namd_setup_psf import get_lipid_residue_names
from scripts.namd_resources import find_namd_resource

logger = logging.getLogger("__main__")

# VL: safety net for the water insertion loops in main(). Both loops keep drawing random
# positions until the requested number of molecules has been accepted, so a region that can
# never accept that many molecules makes them spin forever. After this many consecutive
# rejections the region is treated as full and solvation carries on with what fits.
MAX_FAILED_INSERTS = 200000


def parse_args():
    parser = argparse.ArgumentParser(
        prog="namd-solvate",
        description=(
            "Add water and ions to a bilayer or monolayer structure."
        ),
    )
    parser.add_argument("--inp", dest="inp", default=None,
                        help="Input pdb and its topology file, separated by a comma")
    parser.add_argument("--layer_type", dest="layer_type", default=None,
                        help="Layer type ('bilayer' or 'monolayer')")
    parser.add_argument("--out", dest="out", default="ionized.pdb",
                        help="Ionized pdb [default: ionized.pdb]")
    parser.add_argument("--zlayer", dest="zlayer", default="20.0",
                        help="Thickness of the z layer [default: 20.0]")
    parser.add_argument("--cation", dest="cation", default="NA",
                        help="Species of salt cations")
    parser.add_argument("--anion", dest="anion", default="CL",
                        help="Species of salt anions")
    parser.add_argument(
        "--saltconc", dest="saltconc", default="0.0",
                        help="Salt concentration in mol/L (M); 0.15 = 150 mM. "
             "Estimated from TIP3 water count; neutralising ions added separately."
    )

    ns = parser.parse_args()
    return {
        "--inp": ns.inp,
        "--layer_type": ns.layer_type,
        "--out": ns.out,
        "--zlayer": ns.zlayer,
        "--cation": ns.cation,
        "--anion": ns.anion,
        "--saltconc": ns.saltconc,
    }


#@timing  # AB: uncomment for thorough benchmarking only
def gridnum2id(n, Ncell):
    """Map 3d grid number to cell ID"""
    return (n[0] * Ncell[1] + n[1]) * Ncell[2] + n[2]

#@timing  # AB: uncomment for thorough benchmarking only
def get_charge(membrane_topology):
    """Calculate net charge from the atom records of a PSF file."""
    total_charge = 0.0

    with open(membrane_topology, "r") as file:
        for line in file:
            if "!NATOM" in line:
                n_atoms = int(line.split()[0])
                break
        else:
            raise ValueError("PSF file does not contain a !NATOM section")

        for _ in range(n_atoms):
            columns = next(file).split()

            if len(columns) < 7:
                raise ValueError("Invalid PSF atom record")

            if len(columns) == 7:
                # PSF without segment IDs (legacy benchmark format).
                residue_name = columns[2]
                partial_charge = float(columns[5])
            elif len(columns) >= 8:
                # PSF with segment IDs.
                residue_name = columns[3]
                partial_charge = float(columns[6])
            else:
                raise ValueError(f"Invalid PSF atom record: {columns}")

            if residue_name != "TIP3":
                total_charge += partial_charge

    return round(total_charge)




#@timing  # AB: uncomment for thorough benchmarking only
def append_water(molecule_added, L, Lx, Ncell, lc, xyz0, outfile, len_pdb, origin=None):
    if origin is None:
        origin = np.zeros(3)
    #  Append a water molecule to the input PDB file
    with open(find_namd_resource("singlewat.pdb"), "r") as f:
        lines = f.readlines()
        atom_data = {"OH2": None, "H1": None, "H2": None}
    for line in lines:
        if 'ATOM' in line:
            atom_name = line[13:16].strip()
            x = float(line[30:38]) + xyz0[0]
            y = float(line[38:46]) + xyz0[1]
            z = float(line[46:54]) + xyz0[2]
            if atom_name in atom_data:
                index = len_pdb + 3*(molecule_added - 1) + lines.index(line)
                resid = molecule_added 
                resname = 'TIP3'
                atom_data[atom_name] = (index, resname, resid, x, y, z)
    mol_coord = [atom_data["OH2"][3:6], atom_data["H1"][3:6], atom_data["H2"][3:6]]
    #  Fill the grid with the new water coordinates
    for i in range(len(mol_coord)):
        num = (np.asarray(mol_coord[i]) - origin + 0.5*L) // Lx % Ncell
        lc[gridnum2id(num, Ncell)].append(i)
    #  Append water coordinates to the output pdb file
    append_rotated_water(molecule_added, mol_coord, len_pdb)
# end of append_water()

#@timing  # AB: uncomment for thorough benchmarking only
def get_pdb_bounds(pdb_file, layer_type):
    #  Get the coordinates from the PDB file, their min and max, and the pdb length
    x_coords, y_coords, z_coords = [], [], []
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                coords = line[30:54].split()
                x_coords.append(float(coords[0]))
                y_coords.append(float(coords[1]))
                if layer_type == 'bilayer':
                    z_coords.append(float(coords[2]))
                elif layer_type == 'monolayer':
                    if ' P ' in line:
                        z_coords.append(float(coords[2])) 
    len_pdb = len(x_coords)
    return min(x_coords), max(x_coords), min(y_coords), max(y_coords), min(z_coords), max(z_coords), x_coords, y_coords, z_coords, len_pdb

def get_lipid_z_bounds(pdb_file, lipid_names):
    """Return the z-coordinate boundaries of lipid atoms in a PDB."""
    z_coords = []

    with open(pdb_file, "r") as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")):
                continue

            resname = line[17:21].strip()

            if resname in lipid_names:
                z_coords.append(float(line[46:54]))

    if not z_coords:
        raise ValueError(
            f"No recognised lipid residues found in {pdb_file}"
        )

    return min(z_coords), max(z_coords)


def has_protein(pdb_file):
    """Return True if the PDB contains standard protein residues."""
    protein_residues = {
        "ALA", "ARG", "ASN", "ASP", "CYS",
        "GLN", "GLU", "GLY", "HSD", "HSE",
        "HSP", "HIS", "ILE", "LEU", "LYS",
        "MET", "PHE", "PRO", "SER", "THR",
        "TRP", "TYR", "VAL",
    }

    with open(pdb_file, "r") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                if line[17:21].strip() in protein_residues:
                    return True

    return False

def get_atom_coordinates(pdb_file):
    """Return coordinates of all existing atoms for collision detection."""
    coordinates = []

    with open(pdb_file, "r") as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")):
                continue

            coordinates.append([
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            ])

    if not coordinates:
        raise ValueError(f"No atoms found in {pdb_file}")

    return np.asarray(coordinates, dtype=np.float64)

def append_rotated_water(molecule_added, coordinates, len_pdb):
    """Append a rotated TIP3 water with numbered water segments."""

    atom_names = ("OH2", "H1", "H2")

    # Maximum 9999 residues per water segment.
    segment_number = (molecule_added - 1) // 9999 + 1
    residue_number = (molecule_added - 1) % 9999 + 1
    segment_id = f"WT{segment_number}"

    if len(segment_id) > 4:
        raise ValueError("Water segment ID exceeds PDB field width")

    with open("solvated.pdb", "a") as output:
        for atom_offset, (atom_name, xyz) in enumerate(
            zip(atom_names, coordinates)
        ):
            atom_index = (
                len_pdb + 3 * (molecule_added - 1) + atom_offset + 1
            )

            if atom_index > 99999:
                raise ValueError(
                    "Atom serial exceeds standard PDB limit of 99999"
                )

            line = (
                f"ATOM  {atom_index:5d} "
                f"{atom_name:4s} "
                f"{'TIP3':4s} "
                f"{residue_number:4d}    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                f"{0.00:6.2f}{0.00:6.2f}"
                f"      {segment_id:<4s}"
            )

            output.write(line + "\n")


def get_rotated_water_coordinates(oxygen_position, template_coords, rng):
    """Place a randomly oriented rigid water molecule at an oxygen position."""
    rotation = random_water_orientation(rng)

    # Keep the oxygen at the requested position.
    relative_coords = template_coords - template_coords[0]

    return relative_coords @ rotation.T + np.asarray(oxygen_position)

def random_water_orientation(rng):
    """Generate a uniformly random 3D rotation matrix."""
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)

    w, x, y, z = q

    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)],
        [2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)],
    ])


def solvate_protein_bilayer(
    pdb_file, lipid_names, zlayer, outfile, len_pdb,
    min_x, max_x, min_y, max_y, min_z, max_z,
    L, Lx, Ncell, lc, origin,
    exclusion_distance=2.5,
):
    """Place water around a protein-containing lipid bilayer."""

    lipid_min_z, lipid_max_z = get_lipid_z_bounds(
        pdb_file, lipid_names
    )

 #   atom_tree = cKDTree(get_atom_coordinates(pdb_file))
    # Build a periodic KD-tree using the simulation box dimensions.
    box_lower = np.asarray(origin) - np.asarray(L) / 2.0
    atom_coords = get_atom_coordinates(pdb_file)

    # Periodic in X/Y, nonperiodic in Z during initial hydration.
    tree_box = np.array([L[0], L[1], 1.0e6])

    wrapped_atoms = atom_coords - box_lower
    wrapped_atoms[:, :2] %= L[:2]
    wrapped_atoms[:, 2] += 5.0e5

    atom_tree = cKDTree(wrapped_atoms, boxsize=tree_box)

    def tree_coordinates(coords):
        """Convert coordinates for the XY-periodic KD-tree."""
        xyz = np.asarray(coords, dtype=float).copy()
        xyz -= box_lower
        xyz[..., :2] %= L[:2]
        xyz[..., 2] += 5.0e5
        return xyz

    # Load the TIP3 geometry once for protein-aware water placement.
    template_atoms = {}
    with open(find_namd_resource("singlewat.pdb")) as template_file:
        for line in template_file:
            if line.startswith(("ATOM", "HETATM")):
                atom_name = line[12:16].strip()
                template_atoms[atom_name] = np.array([
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ])

    template_coords = np.array([
        template_atoms[name] for name in ("OH2", "H1", "H2")
    ])



    # Water can occupy regions beyond the lipid surfaces,
    # including the space alongside protruding protein atoms.
    top_start = lipid_max_z
    bottom_end = lipid_min_z

    top_limit = max_z + float(zlayer)
    bottom_limit = min_z - float(zlayer)

    area = (max_x - min_x) * (max_y - min_y)
    rho = 0.0334

    # Estimate solvent-accessible volume using Monte Carlo sampling.
    # Use a local RNG to avoid affecting the existing solvation random state.
    rng = np.random.default_rng(42)
    n_samples = 20000

    def estimate_water_target(lower_z, upper_z):
        samples = rng.uniform(
            [min_x, min_y, lower_z],
            [max_x, max_y, upper_z],
            size=(n_samples, 3),
        )

        distances, _ = atom_tree.query(tree_coordinates(samples))
        accessible_fraction = np.mean(
            distances >= exclusion_distance
        )

        geometric_volume = area * (upper_z - lower_z)
        accessible_volume = geometric_volume * accessible_fraction

        return round(rho * accessible_volume)

    target_top = estimate_water_target(top_start, top_limit)
    target_bottom = estimate_water_target(bottom_limit, bottom_end)


    print(
        f"Protein-aware solvation: "
        f"lipid z-bounds=({lipid_min_z:.2f}, {lipid_max_z:.2f}) Å, "
        f"structure z-bounds=({min_z:.2f}, {max_z:.2f}) Å"
)
    print(
        f"Hydration regions: "
        f"bottom=({bottom_limit:.2f}, {bottom_end:.2f}) Å, "
        f"top=({top_start:.2f}, {top_limit:.2f}) Å"
)
    print(
        f"Water targets: bottom={target_bottom}, "
        f"top={target_top}, total={target_bottom + target_top}"
    )

    print(
        f"Box dimensions: L={L}, "
        f"XY area={area:.2f} Å²"
    )
    print(
        f"Geometric hydration volumes: "
        f"bottom={area * (bottom_end - bottom_limit):.1f} Å³, "
        f"top={area * (top_limit - top_start):.1f} Å³"
    )

    print(f"Box origin: {origin}")
    print(f"Periodic box lower corner: {box_lower}")
    print(f"Periodic box upper corner: {box_lower + L}")

    placed_oxygens = []
    water_tree = None
    tree_size = 0
    rebuild_interval = 100
    molecule_added = 0

    for lower_z, upper_z, target in (
        (top_start, top_limit, target_top),
        (bottom_limit, bottom_end, target_bottom),
    ):
        placed = 0
        attempts = 0
        max_attempts = max(1000, target * 100)

        while placed < target and attempts < max_attempts:
            attempts += 1

            xyz0 = np.array([
                np.random.uniform(min_x, max_x),
                np.random.uniform(min_y, max_y),
                np.random.uniform(lower_z, upper_z),
            ])

            # Reject overlap with existing protein/lipid atoms.
            if atom_tree.query(tree_coordinates(xyz0))[0] < exclusion_distance:
                continue

            # Generate a random orientation for the candidate TIP3 water.
            rotated_coords = get_rotated_water_coordinates(
                xyz0, template_coords, rng
            )

            # Check all three TIP3 atoms against the existing structure.
            # Use a separate hydrogen threshold because hydrogen contacts
            # can be shorter than heavy-atom contacts.

            atom_distances, _ = atom_tree.query(
                tree_coordinates(rotated_coords)
            )
            if atom_distances[0] < exclusion_distance:
                continue

            if np.any(atom_distances[1:] < 2.0):
                continue

            # Reject overlap with previously placed waters.
            # Check oxygen–oxygen distances across periodic boundaries.
            # Full XYZ periodic coordinates for water-water interactions.
            wrapped_xyz0 = (xyz0 - box_lower) % L

            if water_tree is not None:
                if water_tree.query(wrapped_xyz0)[0] < exclusion_distance:
                   continue

            if tree_size < len(placed_oxygens):
                recent_waters = np.asarray(placed_oxygens[tree_size:])
                delta = recent_waters - wrapped_xyz0

                # Minimum-image convention in X/Y only.
                delta -= L * np.round(delta / L)
                distances = np.linalg.norm(delta, axis=1)

                if np.any(distances < exclusion_distance):
                    continue

            molecule_added += 1
            placed += 1

            # preserve collision checks against all previously placed waters while avoiding a full distance calculation for every candidate
            placed_oxygens.append(wrapped_xyz0.copy())
            if len(placed_oxygens) - tree_size >= rebuild_interval:
                water_tree = cKDTree(
                    np.asarray(placed_oxygens),
                    boxsize=L,
                )
                tree_size = len(placed_oxygens)

            append_rotated_water(
                molecule_added,
                rotated_coords,
                len_pdb,
            )

        if placed < target:
            logger.warning(
                "Protein-aware solvation placed %d/%d waters "
                "in z-range %.2f to %.2f Å",
                placed, target, lower_z, upper_z,
            )

    return molecule_added


#@timing  # AB: uncomment for thorough benchmarking only
def calculate_n_ions(saltconc, volume):
    # calculate the number of cations and anions needed, based on volume and concentration
    volume_liters = volume * 10**(-27)
    moles_saltconc = volume_liters*saltconc
    n_cations = 6.022 * 10**(23) * moles_saltconc
    n_cations = round(n_cations)
    n_anions = n_cations
    return n_cations, n_anions


def calculate_total_ion_counts(saltconc, volume, membrane_charge):
    """Return salt ions plus the counterions required for neutrality."""
    if saltconc < 0:
        raise ValueError("Salt concentration must not be negative.")

    n_cations, n_anions = calculate_n_ions(saltconc, volume)

    if membrane_charge < 0:
        n_cations += -membrane_charge
    elif membrane_charge > 0:
        n_anions += membrane_charge

    return n_cations, n_anions


def finalize_solvation(
    temp_outfile,
    outfile,
    saltconc,
    volume,
    membrane_charge,
    cation,
    anion,
):
    """Add all required ions once, or retain the solvated structure unchanged."""
    n_cations, n_anions = calculate_total_ion_counts(
        saltconc,
        volume,
        membrane_charge,
    )

    if n_cations or n_anions:
        replace_water_with_ions(
            n_cations,
            n_anions,
            temp_outfile,
            outfile,
            neutralise=False,
            cation=cation,
            anion=anion,
        )
    else:
        os.replace(temp_outfile, outfile)

    if os.path.exists(temp_outfile):
        os.remove(temp_outfile)

    return n_cations, n_anions


def calculate_n_ions_from_water(saltconc, n_waters):
    """Estimate monovalent salt pairs from the number of TIP3 waters.

    Assumes a pure-water concentration of approximately 55.5 mol/L.
    saltconc is expressed in mol/L (M).
    """
    if saltconc < 0:
        raise ValueError("Salt concentration cannot be negative.")
    if n_waters < 0:
        raise ValueError("Number of waters cannot be negative.")

    n_pairs = round(n_waters * saltconc / 55.5)
    return n_pairs, n_pairs


@timing
def replace_water_with_ions(n_cations, n_anions, input, output_filename, neutralise=False, cation='NA', anion='CL'):
# Accept both chemical symbols and CHARMM36 residue names.
    ion_aliases = {
        "SOD": "NA",
        "CLA": "CL",
        "POT": "K",
        "LIT": "LI",
        "CAL": "CA",
        }

    cation = ion_aliases.get(cation.upper(), cation.upper())
    anion = ion_aliases.get(anion.upper(), anion.upper())


    # Replace water molecules with the required ions, assigning them the water oxygen coordinates

    random.seed(127)
    if os.path.exists(output_filename):
        os.remove(output_filename)
    dict_ion_string = {
                    'LI': "LIT LIT",
                    'NA': "SOD SOD",
                    'MG': " MG MG ",
                    'K':  "POT POT",
                    'CA': "CAL CAL",
                    'RU': "RUB RUB",
                    'CS': "CES CES",
                    'BA': "BAR BAR",
                    'CD': " CD CAD",
                    'CL': "CLA CLA",
                }
    with open(input, 'r') as file:
        lines = file.readlines()
    # Identify TIP3 water molecules
    water_lines = [i for i, line in enumerate(lines) if line.startswith("ATOM") and "TIP3" in line]
    # Group TIP3 lines by water molecules (3 lines per water molecule)
    water_molecules = [water_lines[i:i + 3] for i in range(0, len(water_lines), 3)]
    total_ions = n_cations + n_anions
    # Ensure there are enough water molecules to replace
    if len(water_molecules) < total_ions:
        raise ValueError("Not enough TIP3 water molecules to replace all ions.")
    # Randomly select a number of water molecules to replace equal to total ions
    selected_water_molecules = random.sample(water_molecules, total_ions)
    # Collect lines to remove and their residue numbers
    lines_to_remove = set(index for molecule in selected_water_molecules for index in molecule)
    residue_numbers_to_remove = {int(lines[i][22:26].strip()) for i in lines_to_remove}

    # Collect the coordinates for the oxygen atoms of the selected water molecules
    # Use the oxygen position of each selected TIP3 water.
    # The cation and anion selections must not overlap.
    cation_coordinates = [
        lines[molecule[0]][30:54]
        for molecule in selected_water_molecules[:n_cations]
    ]

    anion_coordinates = [
        lines[molecule[0]][30:54]
        for molecule in selected_water_molecules[
            n_cations:n_cations + n_anions
        ]
    ]

    # Determine the next available residue IDs for each ion species.
    # Match exact residue names rather than searching arbitrary substrings.
    cation_resname = dict_ion_string[cation].split()[-1]
    anion_resname = dict_ion_string[anion].split()[-1]

    last_resid_cation = 0
    last_resid_anion = 0

    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            continue

        residue_name = line[17:21].strip()
        residue_number = int(line[22:26].strip())

        if residue_name == cation_resname:
            last_resid_cation = max(last_resid_cation, residue_number)

        if residue_name == anion_resname:
            last_resid_anion = max(last_resid_anion, residue_number)

    # Build ion records at the oxygen coordinates of selected waters.
    # Preserve all original protein, lipid, and remaining water records.
    ion_lines = []

    # Use separate CHARMM segments for cations and anions.
    ion_specs = (
        (n_cations, cation_coordinates, cation, "IONS"),
        (n_anions, anion_coordinates, anion, "IONS"),
    )

    # Residue IDs must be unique within a segment. Since both ion
    # species share IONS, assign consecutive IDs across both species.
    existing_ion_resids = [
        int(line[22:26])
        for line in lines
        if line.startswith(("ATOM  ", "HETATM"))
        and line[72:76].strip() == "IONS"
    ]
    next_ion_resid = max(existing_ion_resids, default=0) + 1

    for count, coordinates, ion_type, segid in ion_specs:
        atom_name, residue_name = dict_ion_string[ion_type].split()

        for xyz in coordinates:
            if next_ion_resid > 9999:
                raise ValueError(
                    "Ion residue ID exceeds the four-column PDB limit."
                )

            ion_lines.append(
                f"ATOM  {1:5d} {atom_name:>4s} {residue_name:>4s}"
                f" {next_ion_resid:4d}    {xyz}"
                f"{1.00:6.2f}{0.00:6.2f}      {segid:<4s}\n"
            )
            next_ion_resid += 1

    # Remove complete TIP3 molecules selected for ion replacement.
    remaining_lines = [
        line for i, line in enumerate(lines)
        if i not in lines_to_remove
    ]

    # Append ions before any terminal END record.
    insert_at = next(
        (
            i for i, line in enumerate(remaining_lines)
            if line.startswith(("END", "ENDMDL"))
        ),
        len(remaining_lines),
    )
    remaining_lines[insert_at:insert_at] = ion_lines

    # Renumber atom serials, preserving residue IDs and segment IDs.
    new_lines = []
    atom_serial = 0

    for line in remaining_lines:
        if line.startswith(("ATOM  ", "HETATM")):
            atom_serial += 1

            if atom_serial > 99999:
                raise ValueError(
                    "Atom serial exceeds the five-column PDB limit."
                )

            line = line[:6] + f"{atom_serial:5d}" + line[11:]

        new_lines.append(line)

    # Write only after the replacement and validation are complete.
    with open(output_filename, "w") as file:
        file.writelines(new_lines)


# end of replace_water_with_ions()

@timing
def main(pdb_file=None, topology=None):
    LogConfiguration()

    # main routine
    temp_outfile = "solvated.pdb"
    rcut = 2.5
    curr_dir = os.getcwd()
    args = parse_args()
    inp = args["--inp"]
    inp_files = inp.split(',')
    file_map = {ext: f for f in inp_files if (ext := f.split('.')[-1]) in ('pdb', 'psf')}
    pdb_file = file_map.get('pdb')
    topology = file_map.get('psf')
    layer_type = args["--layer_type"]
    # Activate protein-aware solvation only for protein-containing bilayers.
    protein_aware = layer_type == "bilayer" and has_protein(pdb_file)
    outfile = args["--out"]
    zlayer = args["--zlayer"]
    saltconc = float(args["--saltconc"])
    cation = args["--cation"]
    anion = args["--anion"]
    # Normalise aliases before validating the ion species.
    cation = cation.upper()
    anion = anion.upper()

    cation = {"SOD": "NA", "POT": "K", "LIT": "LI"}.get(cation, cation)
    anion = {"CLA": "CL"}.get(anion, anion)

    # The current salt-pair and neutralisation calculations assume
    # monovalent cations and chloride anions.
    if cation not in {"LI", "NA", "K", "RU", "CS"} or anion != "CL":
        raise ValueError(
            "Ionisation currently supports monovalent chloride salts "
            "(LiCl, NaCl, KCl, RbCl, CsCl). "
            f"Requested: {cation}/{anion}"
        )

    min_x, max_x, min_y, max_y, min_z, max_z, x_coords, y_coords, z_coords, len_pdb = get_pdb_bounds(pdb_file, layer_type)
    dimx = max_x - min_x
    dimy = max_y - min_y
    if layer_type == 'bilayer': 
        dimz = (max_z + float(zlayer)) - (min_z - float(zlayer))
        volume = dimx * dimy * float(zlayer)
    elif layer_type == 'monolayer': 
        dimz = max_z - min_z
        volume = dimx * dimy * dimz
    rho = 0.0334
    nmol = math.ceil(rho*volume)
    zmax_water_top = max_z + float(zlayer)
    zmin_water_bottom = min_z - float(zlayer)
    L = np.asarray([dimx, dimy, dimz], np.double)
    origin = np.asarray([
        (min_x + max_x) / 2,
        (min_y + max_y) / 2,
        (min_z + max_z) / 2,
    ])
    box = L * np.eye(3)
    Ncell = (L // rcut).astype(int)
    lc = {}
    # remove previous "solvated.pdb"
    if os.path.exists(temp_outfile):
        os.remove(temp_outfile)
    #  create initial grid
    for i in range(Ncell[0]*Ncell[1]*Ncell[2]):
        lc[i] = []
    Lx = L / Ncell
    # rewrite membrane coordinates to output files
    if protein_aware:
        lipid_topology = find_namd_resource("top_all36_lipid.rtf")
        lipid_names = get_lipid_residue_names(lipid_topology)

    # VL: for a monolayer the membrane atoms are registered in the cell list as they go past,
    # so that the insertion loop below cannot drop a water molecule on top of a lipid - the
    # water slab runs straight through the head groups and without this the leaflets end up
    # riddled with overlapping water. A bilayer is deliberately left alone: its water grows
    # outwards from the two faces of the membrane, so the exclusion would only bite right at
    # the surface, and skipping it keeps the solvated configuration bit-for-bit identical to
    # the acceptance test references in bench/NAMD/ref (np.random is seeded in
    # shapes/basics/globals.py, so this script is reproducible run to run). Only applies to the
    # non-protein-aware path below; protein_aware systems are always bilayers.
    exclude_membrane = (not protein_aware) and layer_type == 'monolayer'

    with open(pdb_file, "r") as f, open(temp_outfile, "w") as g:
        for line in f:
            if protein_aware and line.startswith(("ATOM  ", "HETATM")):
                resname = line[17:21].strip()
                segid = "POPC" if resname in lipid_names else "PROT"

                # Preserve atom coordinates and place SEGID in columns 73–76.
                clean_line = line.rstrip("\n")

                g.write(
                    f"{clean_line[:66]:66s}"
                    f"{'':6s}"
                    f"{segid:<4s}"
                    f"{clean_line[76:].rstrip()}\n"
                      )
            elif protein_aware:
                g.write(line)
            else:
                # Preserve existing lipid-only behaviour.
                tmp_line = line.rstrip("\n")
                if exclude_membrane and (line.startswith("ATOM") or line.startswith("HETATM")):
                    xyz = np.asarray([float(line[30:38]), float(line[38:46]), float(line[46:54])], np.double)
                    num = ((xyz - origin + 0.5*L) // Lx).astype(int)
                    # NB: no wrapping here. For a monolayer the cell list only spans the water gap,
                    # while the tails stick out well beyond it, so "% Ncell" would alias them back
                    # into the grid and block nearly every cell. Atoms outside the grid cannot
                    # overlap the water anyway, so they are simply skipped.
                    if np.all(num >= 0) and np.all(num < Ncell):
                        lc[gridnum2id(num, Ncell)].append(-1)  # -1 marks a membrane atom
                g.write(tmp_line + "  0.00  0.00      M   \n")

    # Use the independent protein-aware procedure when appropriate.
    if protein_aware:
        molecule_added = solvate_protein_bilayer(
            pdb_file, lipid_names, zlayer, outfile, len_pdb,
            min_x, max_x, min_y, max_y, min_z, max_z,
            L, Lx, Ncell, lc, origin,
        )
    else:
        # Original lipid-only and monolayer solvation.
        # VL: the z window the water is accepted in is layer type specific - see the note at
        # the top of this file. It is loop invariant, so it is worked out once, here.
        if layer_type == 'bilayer':
            # water grows outwards from the upper face of the membrane
            zmin_water, zmax_water = max_z, zmax_water_top
        elif layer_type == 'monolayer':
            # water fills the gap between the two head-group planes, consistent with
            # volume = dimx * dimy * dimz for dimz = max_z - min_z above. NB: this used to read
            # (max_z, max_z), an empty window that no trial position could ever satisfy, so the
            # loop below never terminated for monolayers.
            zmin_water, zmax_water = min_z, max_z

        molecule_added = 0
        failed_inserts = 0
        while molecule_added < nmol and failed_inserts < MAX_FAILED_INSERTS:
            xyz0 = (np.random.random(3) - 0.5) * L + origin
            failed_inserts = failed_inserts + 1
            if (xyz0[2] > zmin_water) and (xyz0[2] < zmax_water) and (xyz0[0] > min_x) and (xyz0[0] < max_x) and (xyz0[1] < max_y) and( xyz0[1] > min_y):
                Ncell0 = ((xyz0 - origin + 0.5 * L) // Lx % Ncell).astype(int)
                gridnum = gridnum2id(Ncell0, Ncell)
                if len(lc[gridnum])==0:
                    molecule_added = molecule_added + 1
                    failed_inserts = 0
                    append_water(molecule_added, L, Lx, Ncell, lc, xyz0, outfile, len_pdb, origin)
        if molecule_added < nmol:
            logger.warning("Water slab is full: added %d of the %d requested molecules", molecule_added, nmol)

        # solvate bilayer's bottom layer
        if layer_type == 'bilayer':
            # VL: carry on numbering from the top slab rather than resetting to nmol, so that a
            # partially filled top slab cannot hand out duplicate residue ids down here
            nmol_bottom = molecule_added + nmol
            failed_inserts = 0
            while molecule_added < nmol_bottom and failed_inserts < MAX_FAILED_INSERTS:
                xyz0 = (np.random.random(3) - 0.5) * L + origin
                failed_inserts = failed_inserts + 1
                if (xyz0[2] < min_z) and (xyz0[2] > zmin_water_bottom) and (xyz0[0] > min_x) and (xyz0[0] < max_x) and (xyz0[1] < max_y) and( xyz0[1] > min_y) :
                    Ncell0 = (xyz0 - origin + 0.5*L) // Lx % Ncell
                    gridnum = gridnum2id(Ncell0, Ncell)
                    if len(lc[gridnum])==0:
                        molecule_added = molecule_added + 1
                        failed_inserts = 0
                        append_water(molecule_added, L, Lx, Ncell, lc, xyz0, outfile, len_pdb, origin)
            if molecule_added < nmol_bottom:
                logger.warning("Lower water slab is full: added %d of the %d requested molecules",
                               molecule_added - (nmol_bottom - nmol), nmol)

    # add ions
    # Add salt and neutralising ions.
    # Estimate aqueous volume from the TIP3 waters actually placed.
    membrane_topology = topology
    charge = get_charge(membrane_topology)

    if not math.isclose(charge, round(charge), abs_tol=1e-4):
        raise ValueError(
            f"Cannot neutralise a non-integer system charge: {charge}"
        )

    net_charge = int(round(charge))

    n_salt_cations, n_salt_anions = calculate_n_ions_from_water(
        saltconc, molecule_added
    )

    # Monovalent ions: add counterions to neutralise the system.
    n_cations = n_salt_cations + max(0, -net_charge)
    n_anions = n_salt_anions + max(0, net_charge)

    logger.info(
        "Ion placement: %d TIP3 waters, %.3f M salt, "
        "%d salt pairs, net system charge %+d, "
        "%d cations and %d anions",
        molecule_added,
        saltconc,
        n_salt_cations,
        net_charge,
        n_cations,
        n_anions,
    )

    if n_cations + n_anions == 0:
        import shutil
        shutil.copyfile(temp_outfile, outfile)
    else:
        replace_water_with_ions(
            n_cations,
            n_anions,
            temp_outfile,
            outfile,
            neutralise=False,
            cation=cation,
            anion=anion,
        )

    os.remove(temp_outfile)
# end of main()

if __name__ == '__main__':
    main()
