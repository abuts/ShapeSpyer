#!/usr/bin/env python3
"""
The script creates NAMD .psf file based on input .pdb file.

Usage:
    namd-setup-psf
    namd-setup-psf (-h | --help)
    namd-setup-psf [-i <input>] [-o <output>] 
    namd-setup-psf [--inp <input>] [--out <output>] 

Options:
    -h --help                Show help page.
    -i --inp <input>         Input PDB file for the system (3D coordinates etc)
    -o --out <output>        Output topology PSF file
"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2025     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#  Contrib: Dr Valeria Losasso (c) 2024 - 2025   #
#          BSc Saul Beck (c) Sep 2024 - Feb 2025 #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.2.3 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:


import os
import logging
import argparse
import shutil
import filecmp
from typing import Dict, List, Tuple, Any
from collections import defaultdict

# AB: The following import only works upon installing Shapespyer:
# pip3 install $PATH_TO_shapespyer
from shapes.basics.functions import timing
from shapes.basics.utils import LogConfiguration
from scripts.namd_resources import find_namd_resource

logger = logging.getLogger("__main__")


def parse_args():
    parser = argparse.ArgumentParser(
        prog="namd-setup-psf",
        description="Create a NAMD .psf file based on an input .pdb file.",
    )
    parser.add_argument("-i", "--inp", dest="inp", default=None,
                        help="Input PDB file for the system (3D coordinates etc)")
    parser.add_argument("-o", "--out", dest="out", default=None,
                        help="Output topology PSF file")
    parser.add_argument("--version", action="version", version="3.0")
    ns = parser.parse_args()
    return {"--inp": ns.inp, "--out": ns.out, "-i": ns.inp, "-o": ns.out}


from pathlib import Path

def get_lipid_residue_names(rtf_file=None):
    """Return residue names defined in the CHARMM36 lipid topology."""

    if rtf_file is None:
        rtf_file = find_namd_resource("top_all36_lipid.rtf")

    names = set()

    with open(rtf_file) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2 and parts[0] == "RESI":
                names.add(parts[1])

    return names



@timing
def parse_pdb(pdb_file: str, lipid_names=None) -> List[Dict[str, Any]]:
    atoms = []
    if lipid_names is None:
        lipid_names = get_lipid_residue_names()
    with open(pdb_file, "r") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            atoms.append(
                {
                    "index": int(line[6:11]),
                    "name": line[12:16].strip(),
                    "resname": line[17:21].strip(),
                    "resid": int(line[22:26]),
                    "segment": line[72:76].strip() or (line[17:21].strip() if line[17:21].strip() in lipid_names else "PROT"),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                    "element": line[76:78].strip(),
                }
            )
    return atoms
# end of parse_pdb()

@timing
def parse_rtf(rtf_files: List[str], include_patches: bool = False):
    residues = {}
    atom_masses = {}
    patches = {}
    for rtf_file in rtf_files:
        current_residue = None
        current_patch = None
        with open(rtf_file, "r") as f:
            for line in f:
                if not line.strip():
                    continue

                parts = line.split()
                if not parts:
                    continue

                if parts[0] == "MASS":
                    atom_masses[parts[2]] = float(parts[3])
                elif parts[0] == "RESI":
                    current_patch = None
                    current_residue = parts[1]
                    residues[current_residue] = {
                       "atoms": [], "bonds": [], "impropers": [], "cmaps": [],
                    }

                elif parts[0] == "PRES":
                    current_residue = None
                    current_patch = parts[1]
                    if include_patches:
                        patches[current_patch] = {
                        "atoms": [],
                        "bonds": [],
                        "impropers": [],
                        "delete_atoms": [],
                         }

                elif parts[0] == "ATOM" and current_residue:
                    residues[current_residue]["atoms"].append(
                        (parts[1], parts[2], float(parts[3]))
                    )

                elif parts[0] == "ATOM" and current_patch and include_patches:
                    patches[current_patch]["atoms"].append(
                        (parts[1], parts[2], float(parts[3]))
                    )
                elif parts[0] in ("BOND", "DOUBLE") and current_residue:
                    parts = parts[1:]
                    residues[current_residue]["bonds"].extend(
                        list(zip(parts[::2], parts[1::2]))
                    )
                elif parts[0] in ("BOND", "DOUBLE") and current_patch and include_patches:
                    bond_atoms = parts[1:]
                    patches[current_patch]["bonds"].extend(
                        zip(bond_atoms[::2], bond_atoms[1::2])
                    )
                elif (
                    parts[0] == "DELETE"
                    and len(parts) >= 3
                    and parts[1] == "ATOM"
                    and current_patch
                    and include_patches
                ):
                    patches[current_patch]["delete_atoms"].append(parts[2]) 
                elif parts[0] == "IMPR" and current_residue:
                    parts = parts[1:]
                    residues[current_residue]["impropers"].extend(
                        list(zip(parts[::4], parts[1::4], parts[2::4], parts[3::4])))
                elif parts[0] == "IMPR" and current_patch and include_patches:
                    patches[current_patch]["impropers"].extend(
                        tuple(parts[i:i + 4])
                        for i in range(1, len(parts) - 3, 4)
                    )
                elif parts[0] == "CMAP" and current_residue:
                    residues[current_residue]["cmaps"].extend(
                        tuple(parts[i:i + 8])
                        for i in range(1, len(parts) - 7, 8)
                    )
    if include_patches:
        return residues, atom_masses, patches

    return residues, atom_masses
# end of parse_rtf()

@timing
def write_psf(
    psf_file: str,
    atoms: List[Dict],
    residues: Dict,
    atom_masses: Dict,
    patches: Dict = None,
):
    # Using a lookup dictionaries for efficient access
    atom_lookup = {(a["segment"], a["resid"], a["name"]): a["index"] for a in atoms}
    atom_info_lookup = {
        (res_name, atom[0]): (atom[1], atom[2])
        for res_name, res in residues.items()
        for atom in res["atoms"]
    }
    protein_resnames = {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU",
        "GLY", "HSD", "HSE", "HSP", "HIS", "ILE", "LEU",
        "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
        "TYR", "VAL",
    }
    protein_segments = {
        atom["segment"]
        for atom in atoms
        if atom["resname"] in protein_resnames
    }

    if patches:
        segment_residues = defaultdict(list)
        for atom in atoms:
            resid = atom["resid"]
            segment = atom["segment"]
            if resid not in segment_residues[segment]:
                segment_residues[segment].append(resid)

        for segment, resids in segment_residues.items():
            if segment not in protein_segments:
                continue
            first_resid = resids[0]
            first_resname = next(
                atom["resname"]
                for atom in atoms
                if atom["segment"] == segment
                and atom["resid"] == first_resid
            )

            patch_name = {
                "GLY": "GLYP",
                "PRO": "PROP",
            }.get(first_resname, "NTER")

            if patch_name in patches:
                for name, atom_type, charge in patches[patch_name]["atoms"]:
                    atom_info_lookup[(segment, first_resid, name)] = (
                        atom_type, charge
                    )
            if "CTER" in patches:
                last_resid = resids[-1]
                for name, atom_type, charge in patches["CTER"]["atoms"]:
                    atom_info_lookup[(segment, last_resid, name)] = (
                        atom_type, charge
                    )

    resname_lookup = {a["index"]: a["resname"] for a in atoms}
    atom_name_lookup = {a["index"]: a["name"] for a in atoms}

    with open(psf_file, "w") as f:
        # Write header
        f.write("PSF CMAP\n\n")
        f.write("       1 !NTITLE\n")
        f.write(" REMARKS Generated by custom script\n\n")

        # Write atoms section
        f.write(f"{len(atoms):>8} !NATOM\n")
        for atom in atoms:
            if (
                    (atom["segment"], atom["resid"], atom["name"])
                    not in atom_info_lookup
                    and (atom["resname"], atom["name"])
                    not in atom_info_lookup
            ):
                raise ValueError(
                        f"No CHARMM36 topology definition for "
                        f"{atom['segment']}:{atom['resid']} "
                        f"{atom['resname']} atom {atom['name']}"
                )
            atom_type, charge = atom_info_lookup.get(
                (atom["segment"], atom["resid"], atom["name"]),
                atom_info_lookup.get((atom["resname"], atom["name"])),
            )
            mass = atom_masses[atom_type]
            f.write(
                f'{atom["index"]:>8} {atom["segment"]:<4} {atom["resid"]:>4} '
                f'{atom["resname"]:<4} {atom["name"]:<4} {atom_type:<4} '
                f"{charge:>10.6f} {mass:>10.4f}\n"
            )

        # Process bonds
        bond_dict = defaultdict(list)
        all_bonds = set()

        for atom in atoms:
            resname = atom["resname"]
            atom_name = atom["name"]
            resid = atom["resid"]

            for bond in residues[resname]["bonds"]:
                if atom_name in bond:
                    partner = bond[1] if bond[0] == atom_name else bond[0]
                    partner_idx = atom_lookup.get((atom["segment"], resid, partner))
                    if partner_idx:
                        bond = tuple(sorted((atom["index"], partner_idx)))
                        all_bonds.add(bond)
                        bond_dict[atom["index"]].append(partner_idx)

        # Resolve CHARMM inter-residue bond references (+/-).
        segment_residues = defaultdict(list)
        for atom in atoms:
            key = (atom["segment"], atom["resid"])
            if atom["resid"] not in segment_residues[atom["segment"]]:
                segment_residues[atom["segment"]].append(atom["resid"])

        for segment, resids in segment_residues.items():
            for position, resid in enumerate(resids):
                resname = next(
                    a["resname"] for a in atoms
                    if a["segment"] == segment and a["resid"] == resid
                )

                for first, second in residues[resname]["bonds"]:
                    if not (first.startswith(("+", "-")) or
                            second.startswith(("+", "-"))):
                        continue

                    def resolve(name):
                        target_position = position
                        if name.startswith("+"):
                            target_position += 1
                            name = name[1:]
                        elif name.startswith("-"):
                            target_position -= 1
                            name = name[1:]

                        if not 0 <= target_position < len(resids):
                            return None

                        if abs(resids[target_position] - resid) != abs(target_position - position):
                            return None
                        return atom_lookup.get(
                            (segment, resids[target_position], name)
                        )

                    first_idx = resolve(first)
                    second_idx = resolve(second)

                    if first_idx is None or second_idx is None:
                        continue

                    bond = tuple(sorted((first_idx, second_idx)))
                    all_bonds.add(bond)
                    bond_dict[first_idx].append(second_idx)
                    bond_dict[second_idx].append(first_idx)


        if patches:
            for segment, resids in segment_residues.items():
                if segment not in protein_segments:
                    continue
                first_resid = resids[0]
                first_resname = next(
                    atom["resname"]
                    for atom in atoms
                    if atom["segment"] == segment
                    and atom["resid"] == first_resid
                )

                patch_name = {
                    "GLY": "GLYP",
                    "PRO": "PROP",
                }.get(first_resname, "NTER")

                if patch_name not in patches:
                    continue

                for name1, name2 in patches[patch_name]["bonds"]:
                    idx1 = atom_lookup.get((segment, first_resid, name1))
                    idx2 = atom_lookup.get((segment, first_resid, name2))

                    if idx1 is None or idx2 is None:
                        continue

                    bond = tuple(sorted((idx1, idx2)))
                    if bond not in all_bonds:
                        all_bonds.add(bond)
                        bond_dict[idx1].append(idx2)
                        bond_dict[idx2].append(idx1)

        if patches and "CTER" in patches:
            for segment, resids in segment_residues.items():
                if segment not in protein_segments:
                    continue
                last_resid = resids[-1]

                for name1, name2 in patches["CTER"]["bonds"]:
                    idx1 = atom_lookup.get((segment, last_resid, name1))
                    idx2 = atom_lookup.get((segment, last_resid, name2))

                    if idx1 is None or idx2 is None:
                        continue

                    bond = tuple(sorted((idx1, idx2)))
                    if bond not in all_bonds:
                        all_bonds.add(bond)
                        bond_dict[idx1].append(idx2)
                        bond_dict[idx2].append(idx1)

        # Write bonds
        f.write(f"\n{len(all_bonds):>8} !NBOND: bonds\n")
        _write_grouped_items(f, sorted(all_bonds), 4)

        # Process angles
        all_angles = set()
        angle_dict = defaultdict(list)

        for j, bonded_atoms in bond_dict.items():
            if not _is_valid_angle(j, resname_lookup, atom_name_lookup):
                continue
            for i in bonded_atoms:
                for k in bonded_atoms:
                    if i < k:
                        angle = (i, j, k)
                        all_angles.add(angle)
                        angle_dict[(i, j)].append(k)
                        angle_dict[(k, j)].append(i)

        # Write angles
        f.write(f"\n{len(all_angles):>8} !NTHETA: angles\n")
        _write_grouped_items(f, sorted(all_angles), 3)

        # Process dihedrals
        all_dihedrals = set()
        for i, j in angle_dict:
            if "TIP" in resname_lookup[j]:
                continue
            for k in angle_dict[(i, j)]:
                for l in bond_dict[k]:
                    if l != j:
                        all_dihedrals.add((i, j, k, l))

        # Write dihedrals
        f.write(f"\n{len(all_dihedrals):>8} !NPHI: dihedrals\n")
        _write_grouped_items(f, sorted(all_dihedrals), 2)

        # Process impropers
        all_impropers = set()
        for atom in atoms:
            resname = atom["resname"]
            resid = atom["resid"]
            for improper in residues[resname]["impropers"]:
                try:
                    seg = atom["segment"]
                    improper_indices = tuple(
                        atom_lookup[(seg, resid, imp_atom)] for imp_atom in improper
                    )
                    all_impropers.add(improper_indices)
                except KeyError:
                    continue

        if patches and "CTER" in patches:
            for segment, resids in segment_residues.items():
                if segment not in protein_segments:
                    continue
                last_resid = resids[-1]

                for improper in patches["CTER"]["impropers"]:
                    indices = [
                        atom_lookup.get((segment, last_resid, name))
                        for name in improper
                    ]

                    if all(index is not None for index in indices):
                        all_impropers.add(tuple(indices))
        # Write impropers
        f.write(f"\n{len(all_impropers):>8} !NIMPHI: impropers\n")
        _write_grouped_items(f, sorted(all_impropers), 2)

        # Write empty sections
        for section in ["NDON: donors", "NACC: acceptors", "NNB"]:
            f.write(f'\n{"0":>8} !{section}\n\n')
        # Generate CHARMM36 CMAP cross-term corrections.
        all_cmaps = set()

        segment_residues = defaultdict(list)
        residue_names = {}

        for atom in atoms:
            segment = atom["segment"]
            resid = atom["resid"]

            if resid not in segment_residues[segment]:
                segment_residues[segment].append(resid)

            residue_names[(segment, resid)] = atom["resname"]

        for segment, resids in segment_residues.items():
            for position in range(1, len(resids) - 1):
                previous_resid = resids[position - 1]
                resid = resids[position]
                next_resid = resids[position + 1]

                # Do not bridge gaps in residue numbering.
                if previous_resid + 1 != resid or resid + 1 != next_resid:
                    continue

                resname = residue_names[(segment, resid)]

                for cmap in residues[resname].get("cmaps", []):
                    indices = []

                    for name in cmap:
                        target_resid = resid
                        atom_name = name

                        if name.startswith("-"):
                            target_resid = previous_resid
                            atom_name = name[1:]
                        elif name.startswith("+"):
                            target_resid = next_resid
                            atom_name = name[1:]

                        index = atom_lookup.get(
                            (segment, target_resid, atom_name)
                        )

                        if index is None:
                            break

                        indices.append(index)

                    if len(indices) == 8:
                        all_cmaps.add(tuple(indices))

        f.write(f"\n{len(all_cmaps):>8} !NCRTERM: cross-terms\n")
        _write_grouped_items(f, sorted(all_cmaps), 1)


# end of write_psf()

#@timing  # AB: it doesn't make sense for functions called frequently
def _is_valid_angle(atom_idx: int,
                    resname_lookup: Dict[int, str],
                    atom_name_lookup: Dict[int, str]) -> bool:
    resname = resname_lookup[atom_idx]
    if "TIP" not in resname:
        return True
    # For water, only build angles centered on oxygen
    return atom_name_lookup[atom_idx] in ("OH2", "O")



#@timing  # AB: it doesn't make sense for functions called frequently
def _write_grouped_items(f, items: List[Tuple], items_per_line: int):
    """Write items in groups with specified items per line."""
    for i, item in enumerate(items):
        if i % items_per_line == 0 and i != 0:
            f.write("\n")
        f.write("".join(f"{x:>8}" for x in item))
    f.write("\n")


def copy_forcefield_files(psf_file, rtf_files):
    """Copy force-field resources alongside the generated PSF."""

    target_dir = Path(psf_file).resolve().parent / "toppar"
    target_dir.mkdir(parents=True, exist_ok=True)

    resource_dir = Path(__file__).resolve().parent / "resources" / "toppar"

    prm_names = (
        "par_all36_lipid.prm",
        "par_all36_prot.prm",
        "par_all27_prot_na.prm",
        "par_all36_water_ions_workshop.prm",
        "par_all36_cgenff.prm",
    )

    source_files = [Path(p) for p in rtf_files]
    source_files.extend(resource_dir / name for name in prm_names)

    for source in source_files:
        if not source.is_file():
            raise FileNotFoundError(f"Missing force-field file: {source}")

        target = target_dir / source.name

        if target.exists():
            if not filecmp.cmp(source, target, shallow=False):
                raise FileExistsError(
                    f"Different force-field file already exists: {target}"
                )
            continue

        shutil.copy2(source, target)

@timing
def main():
    LogConfiguration()

    args = parse_args()
    pdb_file = args["--inp"]
    psf_file = args["--out"] or "output.psf"

    if not pdb_file:
        logger.error("Cannot open/find PDB file")
        return

    try:
        rtf_files = [
            str(find_namd_resource(name))
            for name in (
                "top_all36_prot.rtf",
                "top_all36_lipid.rtf",
                "top_all36_water_ions.rtf",
                "top_all36_cgenff.rtf",
            )
        ]

        lipid_names = get_lipid_residue_names(rtf_files[1])
        atoms = parse_pdb(pdb_file, lipid_names=lipid_names)

        residues, atom_masses, patches = parse_rtf(
            rtf_files, include_patches=True
        )

        write_psf(
            psf_file, atoms, residues, atom_masses, patches=patches
        )

        copy_forcefield_files(psf_file, rtf_files)
    except (TypeError, FileNotFoundError):
        logger.exception("PSF generation failed")
        raise

# end of main()

if __name__ == "__main__":
    main()
