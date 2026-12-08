#!/usr/bin/env python3
"""Analyse lipid tail order relative to planar or spherical membrane normals.

With head-group atoms, calculate frame-wise whole-tail order evolution.  Without
head-group atoms, calculate trajectory-averaged S_CC and S_CH profiles as functions of
the carbon index in each of two user-defined tail ranges.
"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2026     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
#  Tools for molecular structure analysis        #
#                                                #
##################################################

__author__ = "Andrey Brukhno"
__version__ = "0.3.0 (Beta - Tail Order Profiles)"

import sys, os
import argparse
import logging
import tempfile
from pathlib import Path
from numpy import zeros, arange, column_stack, sqrt, savetxt, mean, std, dot
from time import time

from shapes.basics.globals import TINY
from shapes.basics.defaults import NL_INDENT
from shapes.basics.input import InputParser
from shapes.basics.functions import sec2hms
from shapes.basics.utils import LogConfiguration

from shapes.stage.protovector import Vec3
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protomolecularsystem import MolecularSystem

from shapes.ioports.iotraj import DCDTrajectory
from shapes.ioports.iotop import Topology

from shapes.basics.help import beauty #, help

logger = logging.getLogger("__main__")

DEFAULT_CH_BOND_CUTOFF_NM = 0.12


def find_largest_cluster(molsys: MolecularSystem,
                         ctr_residues: list,
                         box: Vec3 = None,
                         dmax: float = 1.5,
                         is_bilayer: bool = False,
                         ) -> MoleculeSet:
    """Find the largest molecular cluster in molsys."""
    if box is None:
        logger.error(f"Box vector not specified for clustering "
                     f"of residues {ctr_residues}")
        raise ValueError(f"Box vector not specified for clustering")
    if not isinstance(box, Vec3):
        logger.error(f"Invalid box vector for clustering "
                     f"of residues {ctr_residues}")
        raise ValueError(f"Invalid box vector for clustering")
    if any(d <= 0.0 for d in [box[0], box[1], box[2]]):
        logger.error(f"Box dimensions must be positive!")
        raise ValueError(f"Box dimensions must be positive!")

    molecules = MoleculeSet(sname="Solutes")
    molecules.maxcluster = None  # Reset maxcluster to ensure fresh clustering
    for mset in molsys.items:
        if (mset.name in ctr_residues or
            "ALL" in ctr_residues or
            "All" in ctr_residues or
            "all" in ctr_residues):
            for mol in mset:
                molecules.addItem(mol)

    if len(molecules.items) < 1:
        logger.error(f"No molecules found for clustering from residues {ctr_residues}")
        raise ValueError(f"No molecules found for clustering")

    logger.info(f"Analyzing {len(molecules.items)} molecules for largest cluster ...")
    rcom, rcog = molecules.getRvecs(isupdate=True,
                                    box=box,
                                    isMolPBC = is_bilayer,
                                    dmax=dmax, nmax=15)

    if not molecules.maxcluster or len(molecules.maxcluster) == 0:
        largest_cluster = molecules
        # for mol in molecules.items:
        #     molecules.maxcluster.append(mol)
        logger.warning(f"No clusters found in molecule set {molecules.name} (or cluster analysis skipped)")
        #raise ValueError(f"No clusters found in molecule set {molecules.name}")
    else:
        largest_cluster = MoleculeSet(sname="LargestCluster")
        for mol in molecules.maxcluster[0]:
            largest_cluster.addItem(mol)

    logger.info(f"Found largest cluster with {len(largest_cluster.items)} molecules")
    return largest_cluster


# def classify_leaflet(mol_center: Vec3, head_atom_pos: Vec3) -> str:
#     """Classify lipid as inner or outer leaflet."""
#     dist_mol = mol_center.norm()
#     dist_head = head_atom_pos.norm()
#     return "outer" if (dist_head > dist_mol + TINY) else "inner"


def calculate_dual_tail_order(molecule,
                              head_pos: Vec3,
                              tail1_pos: Vec3,
                              tail2_pos: Vec3,
                              norm_vec: Vec3,
                              is_bilayer: bool = False
                              ) -> dict:
    """Calculate order parameters for both tails (explicit atom positions).

    Parameters
    ----------
    molecule : Molecule
        The molecule object
    head_pos : Vec3
        Position of head group atom
    tail1_pos : Vec3
        Position of first tail carbon
    tail2_pos : Vec3
        Position of second tail carbon
    norm_vec : Vec3
        Reference vector (radial for vesicles, Z-axis for bilayers)
    is_bilayer : bool
        If True, classify leaflets by Z-coordinate; if False, by radial distance
    """
    result = {
        'mol_name': molecule.name,
        'head_pos': head_pos,
        'radial_vec': norm_vec,
        'tail1_order_param': 0.0,
        'tail2_order_param': 0.0,
        'tail1_length': 0.0,
        'tail2_length': 0.0,
        'mean_order_param': 0.0,
        'leaflet': 'unknown',
        'ntails': 0,
    }

    if norm_vec is None or head_pos is None:
        return result

    # Classify leaflet
    if is_bilayer:
        # For bilayers: classify by Z coordinate
        result['leaflet'] = "outer" if (head_pos[2] > TINY) else "inner"
    else:
        # For vesicles: classify by radial distance
        dist_mol = molecule.getRvec().norm()
        dist_head = head_pos.norm()
        result['leaflet'] = "outer" if (dist_head - dist_mol > TINY) else "inner"

    # Tail 1: vector from C to P
    tail1_vec = head_pos - tail1_pos
    tail1_norm = tail1_vec.norm()

    if tail1_norm > TINY:
        result['tail1_length'] = tail1_norm
        result['ntails'] = 1
        cos_theta1 = dot(tail1_vec.arr3(), norm_vec.arr3()) / (tail1_norm * norm_vec.norm())
        cos_theta1 = max(-1.0, min(1.0, cos_theta1))
        cos_sq1 = cos_theta1 ** 2
        result['tail1_order_param'] = (3.0 * cos_sq1 - 1.0) / 2.0

    # Tail 2: vector from C to P
    tail2_vec = head_pos - tail2_pos
    tail2_norm = tail2_vec.norm()

    if tail2_norm > TINY:
        result['tail2_length'] = tail2_norm
        result['ntails'] = 2
        cos_theta2 = dot(tail2_vec.arr3(), norm_vec.arr3()) / (tail2_norm * norm_vec.norm())
        cos_theta2 = max(-1.0, min(1.0, cos_theta2))
        cos_sq2 = cos_theta2 ** 2
        result['tail2_order_param'] = (3.0 * cos_sq2 - 1.0) / 2.0

    # Average order
    if result['tail1_length'] > TINY and result['tail2_length'] > TINY:
        result['mean_order_param'] = (result['tail1_order_param'] + result['tail2_order_param']) / 2.0
    elif result['tail1_length'] > TINY:
        result['mean_order_param'] = result['tail1_order_param']
    elif result['tail2_length'] > TINY:
        result['mean_order_param'] = result['tail2_order_param']

    return result


def find_atom_by_name(molecule, atom_name: str) -> Vec3:
    """Find and return position of first atom matching name."""
    for atom in molecule.items:
        if atom.name == atom_name:
            return atom.getRvec()
    return None


def _element_from_atom_name(atom_name: str) -> str:
    """Return the first alphabetic character used by common GROMACS atom names."""
    for character in atom_name:
        if character.isalpha():
            return character.upper()
    return ""


def _order_parameter(director: Vec3, normal: Vec3) -> float | None:
    """Calculate S = (3 cos(theta)^2 - 1) / 2 for two non-zero vectors."""
    director_norm = director.norm()
    normal_norm = normal.norm()
    if director_norm <= TINY or normal_norm <= TINY:
        return None
    cos_theta = dot(director.arr3(), normal.arr3()) / (director_norm * normal_norm)
    cos_theta = max(-1.0, min(1.0, cos_theta))
    return (3.0 * cos_theta**2 - 1.0) / 2.0


def parse_tail_ranges(value: str, res_names: list[str]) -> dict:
    """Parse two merged carbon-subrange specifications per residue.

    The accepted grammar is::

        C1a[-C1b:C1c...],C2a:C2b[-C2c...];...

    Semicolon-separated entries correspond one-to-one with ``res_names``.  Each
    entry contains exactly two comma-separated tails.  Colons delimit anchors
    for consecutive subranges that share an atom.  Hyphens delimit independent
    components, each of which may be a colon range or a single carbon atom.  The
    atoms on either side of a hyphen are asserted to bond directly.  All
    components are merged in given order.
    """
    if not value or not value.strip():
        raise ValueError("carbon tail ranges must not be empty")

    residue_specs = value.split(";")
    if len(residue_specs) != len(res_names):
        raise ValueError(
            f"expected {len(res_names)} residue range specification(s), "
            f"got {len(residue_specs)}"
        )

    ranges = {}
    for res_name, residue_spec in zip(res_names, residue_specs, strict=True):
        tail_specs = residue_spec.split(",")
        if len(tail_specs) != 2:
            raise ValueError(
                f"range for {res_name} must contain exactly two tails separated by ','; "
                f"got '{residue_spec}'"
            )

        parsed_tails = []
        for tail_number, tail_spec in enumerate(tail_specs, start=1):
            subranges = []
            range_groups = tail_spec.split("-")
            if any(not group.strip() for group in range_groups):
                raise ValueError(
                    f"tail {tail_number} range for {res_name} contains an empty "
                    f"hyphen-delimited subrange; got '{tail_spec}'"
                )
            for range_group in range_groups:
                anchors = [
                    atom_name.strip() for atom_name in range_group.split(":")
                ]
                if any(not atom_name for atom_name in anchors):
                    raise ValueError(
                        f"tail {tail_number} range for {res_name} contains an empty "
                        f"atom name; got '{tail_spec}'"
                    )
                if len(anchors) == 1:
                    subranges.append((anchors[0], anchors[0]))
                    continue
                duplicate_pair = next(
                    (
                        (first, second)
                        for first, second in zip(anchors, anchors[1:])
                        if first == second
                    ),
                    None,
                )
                if duplicate_pair is not None:
                    raise ValueError(
                        f"tail {tail_number} range for {res_name} has identical "
                        f"consecutive anchors '{duplicate_pair[0]}'"
                )
                subranges.extend(zip(anchors, anchors[1:]))
            unique_specified_atoms = {
                atom_name for subrange in subranges for atom_name in subrange
            }
            if len(unique_specified_atoms) < 2:
                raise ValueError(
                    f"tail {tail_number} range for {res_name} must contain at least "
                    f"two non-empty atom names; got '{tail_spec}'"
                )
            parsed_tails.append(tuple(subranges))
        ranges[res_name] = tuple(parsed_tails)
    return ranges


def _tail_subranges(atom_range) -> tuple[tuple[str, str], ...]:
    """Normalize flat anchors or parsed explicit subranges."""
    if not atom_range:
        raise ValueError("a carbon range requires at least two anchor atoms")
    if isinstance(atom_range[0], str):
        if len(atom_range) < 2:
            raise ValueError("a carbon range requires at least two anchor atoms")
        return tuple(zip(atom_range, atom_range[1:]))
    subranges = tuple(tuple(subrange) for subrange in atom_range)
    if not subranges or any(len(subrange) != 2 for subrange in subranges):
        raise ValueError("every carbon subrange requires exactly two endpoint atoms")
    return subranges


def _format_tail_range(atom_range) -> str:
    """Reconstruct colon/hyphen notation from normalized tail subranges."""
    subranges = _tail_subranges(atom_range)
    first_begin, first_end = subranges[0]
    formatted = (
        first_begin if first_begin == first_end
        else f"{first_begin}:{first_end}"
    )
    previous_end = subranges[0][1]
    for begin_name, end_name in subranges[1:]:
        if begin_name == previous_end and begin_name != end_name:
            formatted += f":{end_name}"
        else:
            component = (
                begin_name if begin_name == end_name
                else f"{begin_name}:{end_name}"
            )
            formatted += f"-{component}"
        previous_end = end_name
    return formatted


def _make_connectivity(atom_names: list[str], bond_pairs: list[tuple[int, int]],
                       species_name: str) -> dict:
    """Build and validate a name-addressable molecular bond graph."""
    duplicates = sorted({name for name in atom_names if atom_names.count(name) > 1})
    if duplicates:
        raise ValueError(
            f"topology for {species_name} contains duplicate atom name(s): "
            f"{', '.join(duplicates)}"
        )
    name_to_index = {name: index for index, name in enumerate(atom_names)}
    adjacency = {index: set() for index in range(len(atom_names))}
    for first, second in bond_pairs:
        if first not in adjacency or second not in adjacency:
            raise ValueError(
                f"topology bond ({first}, {second}) is outside the atom range for "
                f"{species_name}"
            )
        adjacency[first].add(second)
        adjacency[second].add(first)
    if not bond_pairs:
        raise ValueError(f"topology for {species_name} contains no bonds")
    return {
        "species": species_name,
        "atom_names": tuple(atom_names),
        "name_to_index": name_to_index,
        "adjacency": adjacency,
    }


def _itp_section_name(line: str) -> str | None:
    """Return a normalized ITP section name, excluding inline comments."""
    data = line.partition(";")[0].strip()
    if not data.startswith("[") or "]" not in data:
        return None
    return data[1:data.index("]")].strip().lower()


def _itp_molecule_blocks(path: Path) -> dict[str, str]:
    """Split an ITP into independently readable molecule-type definitions."""
    lines = path.read_text().splitlines(keepends=True)
    starts = [
        index for index, line in enumerate(lines)
        if _itp_section_name(line) == "moleculetype"
    ]
    if not starts:
        raise ValueError(f"ITP file '{path}' contains no [ moleculetype ] section")

    blocks = {}
    for block_index, start in enumerate(starts):
        end = starts[block_index + 1] if block_index + 1 < len(starts) else len(lines)
        species_name = None
        for line in lines[start + 1:end]:
            if _itp_section_name(line) is not None:
                break
            data = line.partition(";")[0].strip()
            if data and not data.startswith("#"):
                species_name = data.split()[0]
                break
        if species_name is None:
            raise ValueError(
                f"ITP file '{path}' has no molecule name after [ moleculetype ]"
            )
        if species_name in blocks:
            raise ValueError(
                f"ITP file '{path}' defines molecule type '{species_name}' more than once"
            )
        blocks[species_name] = "".join(lines[start:end])
    return blocks


def _load_itp_block(block: str, species_name: str, directory: Path,
                    block_index: int) -> dict:
    """Read one extracted ITP molecule block with the standard topology reader."""
    block_path = directory / f"molecule_{block_index}.itp"
    block_path.write_text(block)
    topology = Topology.from_file(block_path)
    return _make_connectivity(
        [atom.name for atom in topology.atoms],
        [tuple(bond.indx) for bond in topology.bonds],
        species_name,
    )


def load_itp_connectivities(fpaths: list[str], res_names: list[str]) -> dict:
    """Read separate per-species ITPs or one multi-species system ITP."""
    paths = [Path(fpath) for fpath in fpaths]
    for path in paths:
        if path.suffix.lower() != ".itp":
            raise ValueError(f"ITP topology file must end with '.itp': '{path}'")

    requested = set(res_names)
    connectivities = {}
    with tempfile.TemporaryDirectory(prefix="ana_lipid_tails_itp_") as tmpdir:
        directory = Path(tmpdir)
        if len(paths) == 1:
            path = paths[0]
            blocks = _itp_molecule_blocks(path)
            if len(blocks) > 1:
                missing = [name for name in res_names if name not in blocks]
                if missing:
                    raise ValueError(
                        f"ITP file '{path}' contains no molecule type(s): "
                        + ", ".join(missing)
                    )
                for block_index, species_name in enumerate(res_names):
                    connectivities[species_name] = _load_itp_block(
                        blocks[species_name], species_name, directory, block_index
                    )
                return connectivities

        # Preserve the established one-<species>.itp-per-residue convention.
        for block_index, path in enumerate(paths):
            blocks = _itp_molecule_blocks(path)
            if len(blocks) != 1:
                raise ValueError(
                    "when more than one ITP file is supplied, every file must "
                    f"define exactly one molecule type; '{path}' defines {len(blocks)}"
                )
            species_name = path.stem
            if species_name not in requested:
                raise ValueError(
                    f"ITP filename '{path.name}' does not match any requested residue; "
                    f"expected one of: {', '.join(f'{name}.itp' for name in res_names)}"
                )
            if species_name in connectivities:
                raise ValueError(f"more than one ITP file supplied for {species_name}")
            connectivities[species_name] = _load_itp_block(
                next(iter(blocks.values())), species_name, directory, block_index
            )

    missing = [name for name in res_names if name not in connectivities]
    if missing:
        raise ValueError(
            "missing ITP topology file(s): "
            + ", ".join(f"{name}.itp" for name in missing)
        )
    return connectivities


def load_psf_connectivities(fpath: str, res_names: list[str]) -> dict:
    """Extract the first molecular instance of each requested PSF species."""
    path = Path(fpath)
    if path.suffix.lower() != ".psf":
        raise ValueError(f"PSF topology file must end with '.psf': '{fpath}'")
    topology = Topology.from_file(path)
    requested = set(res_names)
    first_instance_keys = {}
    first_instance_indices = {species_name: [] for species_name in res_names}

    # PSF atom order determines which molecular instance is the first one.  Retain
    # atoms only while their (segment, residue index, residue name) identity matches
    # that first instance; later copies of the same species are deliberately ignored.
    for global_index, atom in enumerate(topology.atoms):
        residue = atom.residue or {}
        species_name = residue.get("name")
        if species_name not in requested:
            continue
        instance_key = (atom.segment, residue.get("indx"), species_name)
        first_instance_keys.setdefault(species_name, instance_key)
        if instance_key == first_instance_keys[species_name]:
            first_instance_indices[species_name].append(global_index)

    connectivities = {}
    for species_name in res_names:
        global_indices = first_instance_indices[species_name]
        if not global_indices:
            raise ValueError(f"PSF contains no residue named '{species_name}'")
        global_to_local = {
            global_index: local_index
            for local_index, global_index in enumerate(global_indices)
        }
        local_bonds = []
        for bond in topology.bonds:
            first, second = bond.indx
            if first in global_to_local and second in global_to_local:
                local_bonds.append(
                    (global_to_local[first], global_to_local[second])
                )
        connectivities[species_name] = _make_connectivity(
            [topology.atoms[index].name for index in global_indices],
            local_bonds,
            species_name,
        )
    return connectivities


def _carbon_path_names(connectivity: dict, atom_range: tuple[str, str]) -> list[str]:
    """Find the unique shortest carbon-only bonded path between two named atoms."""
    begin_name, end_name = atom_range
    name_to_index = connectivity["name_to_index"]
    for endpoint in atom_range:
        if endpoint not in name_to_index:
            raise ValueError(
                f"atom '{endpoint}' is absent from the {connectivity['species']} topology"
            )
        if _element_from_atom_name(endpoint) != "C":
            raise ValueError(f"range endpoint '{endpoint}' is not a carbon atom")

    begin_index = name_to_index[begin_name]
    end_index = name_to_index[end_name]
    distances = {begin_index: 0}
    path_counts = {begin_index: 1}
    parents = {}
    queue = [begin_index]
    while queue:
        current = queue.pop(0)
        for neighbor in connectivity["adjacency"][current]:
            neighbor_name = connectivity["atom_names"][neighbor]
            if _element_from_atom_name(neighbor_name) != "C":
                continue
            candidate_distance = distances[current] + 1
            if neighbor not in distances:
                distances[neighbor] = candidate_distance
                path_counts[neighbor] = path_counts[current]
                parents[neighbor] = current
                queue.append(neighbor)
            elif distances[neighbor] == candidate_distance:
                path_counts[neighbor] += path_counts[current]

    if end_index not in distances:
        raise ValueError(
            f"no carbon-only bonded path connects '{begin_name}' and '{end_name}'"
        )
    if path_counts[end_index] != 1:
        raise ValueError(
            f"more than one shortest carbon path connects '{begin_name}' and "
            f"'{end_name}'"
        )

    path = [end_index]
    while path[-1] != begin_index:
        path.append(parents[path[-1]])
    path.reverse()
    return [connectivity["atom_names"][index] for index in path]


def _atoms_in_carbon_range(
    molecule,
    atom_range: tuple[str, ...] | tuple[tuple[str, str], ...],
    connectivity: dict | None = None,
) -> list:
    """Merge consecutive inclusive carbon subranges into one ordered sequence."""
    atom_names = [atom.name for atom in molecule.items]
    subranges = _tail_subranges(atom_range)

    anchor_names = dict.fromkeys(
        name for subrange in subranges for name in subrange
    )
    for anchor_name in anchor_names:
        if atom_names.count(anchor_name) != 1:
            raise ValueError(
                f"expected exactly one atom named '{anchor_name}' in {molecule.name}; "
                f"found {atom_names.count(anchor_name)}"
            )

    carbon_atoms = []
    if connectivity is not None:
        previous_end = None
        for subrange_index, endpoints in enumerate(subranges):
            begin_name, end_name = endpoints
            if previous_end is not None and begin_name != previous_end:
                previous_index = connectivity["name_to_index"].get(previous_end)
                begin_index = connectivity["name_to_index"].get(begin_name)
                if (
                    previous_index is None
                    or begin_index is None
                    or begin_index not in connectivity["adjacency"][previous_index]
                ):
                    raise ValueError(
                        f"explicit subrange bridge '{previous_end}-{begin_name}' "
                        f"is not a bond in the {connectivity['species']} topology"
                    )
            path_names = _carbon_path_names(connectivity, endpoints)
            subrange_atoms = [
                molecule.items[atom_names.index(name)] for name in path_names
            ]
            carbon_atoms.extend(
                subrange_atoms
                if subrange_index == 0 or begin_name != previous_end
                else subrange_atoms[1:]
            )
            previous_end = end_name
    else:
        previous_end = None
        for subrange_index, (begin_name, end_name) in enumerate(subranges):
            begin_index = atom_names.index(begin_name)
            end_index = atom_names.index(end_name)
            step = 1 if end_index > begin_index else -1
            selected = [
                molecule.items[index]
                for index in range(begin_index, end_index + step, step)
            ]

            if _element_from_atom_name(selected[0].name) != "C":
                raise ValueError(
                    f"subrange begins with non-carbon atom '{selected[0].name}'"
                )
            if _element_from_atom_name(selected[-1].name) != "C":
                raise ValueError(
                    f"subrange ends with non-carbon atom '{selected[-1].name}'"
                )

            subrange_atoms = [
                atom for atom in selected
                if _element_from_atom_name(atom.name) == "C"
            ]
            carbon_atoms.extend(
                subrange_atoms
                if subrange_index == 0 or begin_name != previous_end
                else subrange_atoms[1:]
            )
            previous_end = end_name

    # Subranges may overlap beyond their shared anchor or revisit an earlier
    # atom.  Preserve the first occurrence and discard every later replica.
    unique_carbon_atoms = []
    seen_carbon_ids = set()
    for carbon in carbon_atoms:
        carbon_id = id(carbon)
        if carbon_id in seen_carbon_ids:
            continue
        seen_carbon_ids.add(carbon_id)
        unique_carbon_atoms.append(carbon)
    carbon_atoms = unique_carbon_atoms

    if len(carbon_atoms) < 3:
        raise ValueError(
            f"range {_format_tail_range(atom_range)} in {molecule.name} contains "
            f"{len(carbon_atoms)} carbon atom(s); at least 3 are required for S_CC"
        )
    return carbon_atoms


def _validate_connectivity_against_molecule(molecule, connectivity: dict) -> None:
    """Ensure topology atom names map one-to-one onto a trajectory molecule."""
    molecule_names = [atom.name for atom in molecule.items]
    duplicates = sorted({name for name in molecule_names if molecule_names.count(name) > 1})
    if duplicates:
        raise ValueError(
            f"reference molecule {molecule.name} contains duplicate atom name(s): "
            f"{', '.join(duplicates)}"
        )
    topology_names = set(connectivity["atom_names"])
    reference_names = set(molecule_names)
    missing = sorted(topology_names - reference_names)
    extra = sorted(reference_names - topology_names)
    if missing or extra:
        details = []
        if missing:
            details.append("missing from reference: " + ", ".join(missing))
        if extra:
            details.append("missing from topology: " + ", ".join(extra))
        raise ValueError(
            f"topology/reference atom-name mismatch for {molecule.name} ("
            + "; ".join(details)
            + ")"
        )


def validate_tail_ranges(molsys: MolecularSystem, tail_ranges: dict,
                         topology_connectivities: dict | None = None,
                         dist_h: float | None = None,
                         verbose: bool = False) -> dict:
    """Validate ranges and return their ordered carbon names by residue and tail."""
    molecules_by_name = {}
    resolved_tail_names = {}
    for molecule_set in molsys.items:
        for molecule in molecule_set.items:
            molecules_by_name.setdefault(molecule.name, molecule)

    for res_name, residue_ranges in tail_ranges.items():
        molecule = molecules_by_name.get(res_name)
        if molecule is None:
            raise ValueError(f"no reference molecule found for residue '{res_name}'")
        if len(residue_ranges) != 2:
            raise ValueError(f"residue '{res_name}' must define exactly two tail ranges")
        connectivity = (
            topology_connectivities.get(res_name)
            if topology_connectivities is not None
            else None
        )
        if topology_connectivities is not None and connectivity is None:
            raise ValueError(f"no topology connectivity found for residue '{res_name}'")
        if connectivity is not None:
            _validate_connectivity_against_molecule(molecule, connectivity)
        bonded_hydrogens = _bonded_hydrogens_by_carbon(
            molecule, dist_h=dist_h, connectivity=connectivity
        )
        validated_tails = []
        for tail_number, atom_range in enumerate(residue_ranges, start=1):
            try:
                tail_atoms = _atoms_in_carbon_range(
                    molecule, atom_range, connectivity
                )
                tail_atoms = _filter_internal_methyl_carbons(
                    tail_atoms, bonded_hydrogens, res_name, tail_number,
                    verbose=verbose,
                )
                validated_tails.append(tail_atoms)
            except ValueError as error:
                raise ValueError(
                    f"invalid tail {tail_number} carbon range for {res_name}: {error}"
                ) from error
        overlap = {
            id(atom) for atom in validated_tails[0]
        } & {
            id(atom) for atom in validated_tails[1]
        }
        if overlap:
            raise ValueError(f"carbon ranges for residue '{res_name}' overlap")
        resolved_tail_names[res_name] = tuple(
            tuple(atom.name for atom in tail_atoms)
            for tail_atoms in validated_tails
        )

    return resolved_tail_names


def log_tail_ranges_and_names(tail_ranges: dict,
                              resolved_tail_names: dict) -> None:
    """Log each residue's configured ranges and resolved tail C atoms."""
    for residue_index, (res_name, residue_ranges) in enumerate(
        tail_ranges.items()
    ):
        if residue_index:
            logger.info("")
        tail_names = resolved_tail_names[res_name]
        logger.info(
            f"{res_name} tail atom ranges: "
            f"{_format_tail_range(residue_ranges[0])}, "
            f"{_format_tail_range(residue_ranges[1])}"
        )
        logger.info(
            f"{res_name} tail 1 atom names: {','.join(tail_names[0])}"
        )
        logger.info(
            f"{res_name} tail 2 atom names: {','.join(tail_names[1])}"
        )


def _bonded_hydrogens_by_carbon(molecule, dist_h: float | None = None,
                                connectivity: dict | None = None) -> dict:
    """Associate explicit hydrogens with carbons by distance or atom order.

    By default, scan atoms in their input order and assign every atom whose name
    starts with ``H`` to the most recently encountered carbon, until another
    carbon is encountered.  When ``dist_h`` is provided, instead assign each
    H-named atom to its nearest carbon within that distance in nm.
    """
    carbon_atoms = [
        atom for atom in molecule.items if _element_from_atom_name(atom.name) == "C"
    ]
    bonded = {id(carbon): [] for carbon in carbon_atoms}

    if connectivity is not None:
        molecule_atoms = {atom.name: atom for atom in molecule.items}
        for carbon in carbon_atoms:
            topology_index = connectivity["name_to_index"].get(carbon.name)
            if topology_index is None:
                continue
            for neighbor_index in connectivity["adjacency"][topology_index]:
                neighbor_name = connectivity["atom_names"][neighbor_index]
                if neighbor_name.upper().startswith("H"):
                    bonded[id(carbon)].append(molecule_atoms[neighbor_name])
        return bonded

    if dist_h is None:
        latest_carbon = None
        for atom in molecule.items:
            if _element_from_atom_name(atom.name) == "C":
                latest_carbon = atom
            elif atom.name.upper().startswith("H") and latest_carbon is not None:
                bonded[id(latest_carbon)].append(atom)
        return bonded

    hydrogen_atoms = [
        atom for atom in molecule.items if atom.name.upper().startswith("H")
    ]
    for hydrogen in hydrogen_atoms:
        nearest_carbon = None
        nearest_distance = None
        for carbon in carbon_atoms:
            distance = (hydrogen.getRvec() - carbon.getRvec()).norm()
            if nearest_distance is None or distance < nearest_distance:
                nearest_carbon = carbon
                nearest_distance = distance
        if nearest_carbon is not None and nearest_distance <= dist_h:
            bonded[id(nearest_carbon)].append(hydrogen)
    return bonded


def _filter_internal_methyl_carbons(carbons: list, bonded_hydrogens: dict,
                                    res_name: str, tail_number: int,
                                    verbose: bool = False) -> list:
    """Omit CH3 carbons inside a tail while retaining a terminal CH3 carbon."""
    filtered_carbons = []
    for carbon_index, carbon in enumerate(carbons[:-1], start=1):
        hydrogen_count = len(bonded_hydrogens.get(id(carbon), ()))
        if hydrogen_count == 3:
            if verbose:
                logger.warning(
                    f"Omitting internal carbon '{carbon.name}' at position "
                    f"{carbon_index} from tail {tail_number} of {res_name}: "
                    "it is bonded to three H atoms"
                )
            continue
        filtered_carbons.append(carbon)
    filtered_carbons.append(carbons[-1])
    return filtered_carbons


def calculate_tail_order_profiles(molecule, tail_ranges: tuple, normal: Vec3,
                                  dist_h: float | None = None,
                                  connectivity: dict | None = None) -> dict:
    """Calculate per-carbon S_CC and S_CH profiles for both lipid tails."""
    bonded_hydrogens = _bonded_hydrogens_by_carbon(
        molecule, dist_h=dist_h, connectivity=connectivity
    )
    profiles = {"SCC": {}, "SCH": {}}
    tail_carbons = {}

    for tail_number, atom_range in enumerate(tail_ranges, start=1):
        carbons = _atoms_in_carbon_range(molecule, atom_range, connectivity)
        carbons = _filter_internal_methyl_carbons(
            carbons, bonded_hydrogens, molecule.name, tail_number
        )
        tail_carbons[tail_number] = carbons
        profiles["SCC"][tail_number] = []
        profiles["SCH"][tail_number] = []

        # Assign the C_(i-1)--C_(i+1) director to the central carbon C_i.
        for carbon_index in range(1, len(carbons) - 1):
            director = (
                carbons[carbon_index + 1].getRvec()
                - carbons[carbon_index - 1].getRvec()
            )
            order = _order_parameter(director, normal)
            if order is not None:
                profiles["SCC"][tail_number].append(
                    (carbon_index + 1, carbons[carbon_index].name, order)
                )

        # Average all explicit C-H directors belonging to a carbon before the
        # carbon contributes one sample to the profile.
        for carbon_index, carbon in enumerate(carbons, start=1):
            carbon_hydrogen_orders = []
            for hydrogen in bonded_hydrogens.get(id(carbon), []):
                director = hydrogen.getRvec() - carbon.getRvec()
                order = _order_parameter(director, normal)
                if order is not None:
                    carbon_hydrogen_orders.append(order)
            if carbon_hydrogen_orders:
                profiles["SCH"][tail_number].append(
                    (carbon_index, carbon.name, mean(carbon_hydrogen_orders))
                )

    return profiles, tail_carbons


def _tail_anchor(tail_carbons: dict) -> Vec3:
    """Return the midpoint of the two range-begin carbon positions."""
    return (tail_carbons[1][0].getRvec() + tail_carbons[2][0].getRvec()) * 0.5


def _profile_leaflet(molecule, anchor: Vec3, is_bilayer: bool) -> str:
    """Classify a lipid without requiring a separately specified head atom."""
    if is_bilayer:
        return "outer" if anchor[2] > TINY else "inner"
    return "outer" if anchor.norm() - molecule.getRvec().norm() > TINY else "inner"


def write_tail_profile_files(profile_samples: dict, fpath_out: str,
                             res_names: list[str], nframes: int | None = None,
                             dist_h: float | None = None,
                             topology_backed: bool = False) -> None:
    """Write trajectory-averaged S_CC and S_CH as functions of tail carbon index."""
    for res_name in res_names:
        for leaflet in ("outer", "inner"):
            for tail_number in (1, 2):
                for parameter_name in ("SCC", "SCH"):
                    rows = []
                    for key, values in profile_samples.items():
                        (key_residue, key_leaflet, key_tail, key_parameter,
                         carbon_index, carbon_name) = key
                        if (
                            key_residue == res_name
                            and key_leaflet == leaflet
                            and key_tail == tail_number
                            and key_parameter == parameter_name
                        ):
                            rows.append((carbon_index, carbon_name, values))

                    if not rows:
                        continue
                    rows.sort(key=lambda row: row[0])
                    parameter_label = "S_CC" if parameter_name == "SCC" else "S_CH"
                    filename = (
                        f"{fpath_out}_{res_name}_{leaflet}_tail{tail_number}_"
                        f"{parameter_name.lower()}_order.dat"
                    )
                    with open(filename, "w") as fout:
                        fout.write(
                            f"# {parameter_label} lipid tail order profile for {leaflet} "
                            f"{res_name} tail {tail_number}\n"
                        )
                        fout.write(
                            "# Values are pooled averages over all analyzed lipids in all "
                            "included trajectory frames\n"
                        )
                        if nframes is not None:
                            fout.write(f"# frames_included {nframes}\n")
                        if topology_backed:
                            fout.write(
                                "# Carbon paths are reconstructed from explicit topology bonds\n"
                            )
                        fout.write("# S = (3 cos(theta)^2 - 1) / 2\n")
                        if parameter_name == "SCC":
                            fout.write(
                                "# theta is defined by the C_(i-1)--C_(i+1) director "
                                "and the membrane normal\n"
                            )
                        else:
                            fout.write(
                                "# theta is defined by a C_i--H director and the membrane "
                                "normal; hydrogens on C_i are averaged first\n"
                            )
                            if topology_backed:
                                fout.write(
                                    "# C-H association uses explicit topology bonds\n"
                                )
                            elif dist_h is None:
                                fout.write(
                                    "# C-H association uses following H atoms in input "
                                    "atom order; no distance cutoff\n"
                                )
                            else:
                                fout.write(
                                    f"# C-H association uses the nearest carbon within "
                                    f"{dist_h} nm (--dist_h)\n"
                                )
                        atom_names = " ".join(carbon_name for _, carbon_name, _ in rows)
                        fout.write(f"# Atom names: {atom_names}\n#\n")
                        fout.write("# index mean_order std_order n_samples\n")
                        for carbon_index, carbon_name, values in rows:
                            if not 0 <= carbon_index <= 999999:
                                raise ValueError(
                                    f"carbon index {carbon_index} cannot be represented "
                                    "in the seven-column output field"
                                )
                            mean_order = mean(values)
                            std_order = std(values) if len(values) > 1 else 0.0
                            fout.write(
                                f"{carbon_index:7d} {mean_order:10.6f} "
                                f"{std_order:9.6f} {len(values):9d}\n"
                            )
                    logger.info(f"Saved {filename}")


def ana_lipid_order(fpath_trj: str,
                    fpath_ref: str,
                    fpath_out: str,
                    res_names: list,
                    mol_head_atoms: dict,
                    mol_tail_atoms: dict,
                    scheme: dict,
                    dmax_clust: float = 1.5,
                    is_bilayer: bool = False,
                    dist_h: float | None = None,
                    topology_connectivities: dict | None = None,
                    verbose: bool = False,
                    ) -> None:
    """
    Analyze lipid tail order in spherical or planar bilayers.

    Parameters
    ----------
    fpath_trj : str
        Path to trajectory file (DCD)
    fpath_ref : str
        Path to reference structure (GRO or PDB)
    fpath_out : str
        Output file prefix
    res_names : list
        List of residue names to analyze
    mol_head_atoms : dict
        Mapping residue_name -> head_atom_name.  An empty mapping selects the
        per-carbon S_CC/S_CH profile mode.
    mol_tail_atoms : dict
        In whole-tail mode, mapping residue_name -> (tail1_atom_name,
        tail2_atom_name).  In per-carbon profile mode, mapping residue_name ->
        (tail1_subranges, tail2_subranges).  Shared endpoints represent
        colon-delimited consecutive subranges; distinct adjacent endpoints
        represent a hyphen-delimited, directly bonded bridge.
    scheme : dict
        Processing parameters (ifirst, frqncy)
    dmax_clust : float
        Max distance for inclusion of a molecule in a cluster (nm)
    is_bilayer : bool
        If True, analyze as planar bilayer; if False, analyze as spherical vesicle
    dist_h : float, optional
        In profile mode, associate each H-named atom with its nearest carbon
        within this cutoff in nm.  If omitted, use input atom order: assign each
        H-named atom to the latest carbon encountered.
    topology_connectivities : dict, optional
        Per-residue atom-name and bond adjacency maps read from ITP or PSF.  When
        supplied, bonded carbon paths and C-H pairs come from this topology.
    verbose : bool, optional
        If True, warn when internal CH3 carbons are omitted from tail sequences.
    """
    logger.info(f"Input trajectory: {fpath_trj}")
    logger.info(f"Reference structure: {fpath_ref}")
    logger.info(f"Output prefix: {fpath_out}")
    logger.info(f"Residues: {res_names}")
    whole_tail_mode = bool(mol_head_atoms)
    logger.info(
        "Calculation mode: "
        + (
            "whole tail order evolution"
            if whole_tail_mode
            else "per-carbon S_CC and S_CH profiles"
        )
    )
    logger.info(f"Head atoms mapping: {mol_head_atoms}")
    if whole_tail_mode:
        logger.info(f"Tail atom mapping: {mol_tail_atoms}")
    if not whole_tail_mode:
        if topology_connectivities is not None:
            logger.info("Tail connectivity and C-H association: explicit topology bonds")
        else:
            logger.info(
                "C-H association: "
                + (
                    "following-H atom order"
                    if dist_h is None
                    else f"nearest C within {dist_h} nm"
                )
            )
    if is_bilayer:
        logger.info(f"Analysis mode: PLANAR BILAYER")
    else:
        logger.info(f"Analysis mode: SPHERICAL VESICLE")

    # Get reference structure format
    ref_is_gro = fpath_ref.lower().endswith('.gro')

    # Helper function for writing config
    def write_config(fname, molsets, boxdims, header="Frame", is_gro=True):
        """Write configuration file (GRO or PDB format)."""

        from shapes.ioports import ioframe
        cell = ioframe.CellParameters()
        cell.dims_from_vec(boxdims)
        cell.angs_from_vec(Vec3(90.,90.,90.))

        out_data = dict()
        out_data.update({"header": header})
        out_data.update({"molsout": molsets})
        out_data.update({"simcell": cell})
        out_data.update({"lscale": 1.0})

        if is_gro:
            from shapes.ioports import iogro
            writer = iogro.groFile(fname + ".gro", "w")
            writer.writeOutMols(out_data)
        else:
            from shapes.ioports import iopdb
            out_data.update({"lscale": 10.0})
            writer = iopdb.pdbFile(fname + ".pdb", "w")
            writer.writeOutMols(out_data)
    # end of write_config()

    order_frames = []
    order_stats = []
    profile_samples = {}
    profile_hydrogen_counts = {res_name: 0 for res_name in res_names}

    if fpath_trj.endswith(".dcd"):
        dcd_inp = DCDTrajectory(fpath=fpath_trj, fpath_ref=fpath_ref, mode="r",
                               res_names=res_names, tryMassElems=True)
        if not whole_tail_mode:
            resolved_tail_names = validate_tail_ranges(
                dcd_inp.molsys, mol_tail_atoms, topology_connectivities,
                dist_h=dist_h, verbose=verbose,
            )
            log_tail_ranges_and_names(mol_tail_atoms, resolved_tail_names)
        mframes = len(dcd_inp.frames)
        nframes = 0

        for iframe, (cell_params, coordinates) in enumerate(dcd_inp):
            if (iframe < scheme["ifirst"] or
                (iframe - scheme["ifirst"]) % scheme["frqncy"] != 0):
                continue

            nframes += 1
            stime = time()
            logger.info(f"Processing frame {iframe} ...")

            box_out = Vec3(cell_params.a, cell_params.b, cell_params.c) * 0.1  # nm
            molsys = dcd_inp.update_molsys(dcd_inp.frames[iframe],
                                           is_MolPBC=True, lscale=0.1)

            # Handle vesicle clustering or bilayer
            # if is_bilayer:
            #     # For bilayers, no clustering needed - just use all molecules
            #     largest_cluster = MoleculeSet(sname="AllLipids")
            #     for mset in molsys.items:
            #         if (mset.name in res_names or
            #             "ALL" in res_names or
            #             "All" in res_names or
            #             "all" in res_names):
            #             for mol in mset:
            #                 largest_cluster.addItem(mol)
            #     logger.info(f"Bilayer frame {iframe}: analyzing {len(largest_cluster.items)} lipids")
            # else:
                # For vesicles: find largest cluster

            # Finding largest cluster is needed in all cases, including bilayers,
            # to ensure we are analyzing the correct set of lipids and not any other molecules
            # (like water, ions or proteins). We also need to place the COM of the cluster
            # at the origin to correctly classify leaflets and calculate order parameters.
            try:
                largest_cluster = find_largest_cluster(molsys,
                                                       res_names,
                                                       box=box_out,
                                                       dmax=dmax_clust,
                                                       is_bilayer=is_bilayer)
            except ValueError as e:
                logger.error(f"Failed to find largest cluster in frame {iframe}: {e}")
                continue

            # Calculate COM of largest cluster for centering
            rcom, rcog = largest_cluster.getRvecs(isupdate=True)
            logger.info(f"Bilayer center of mass at: {rcom}")

            # Translate system to center bilayer at origin
            shift = -rcom
            molsys.moveBy(shift)
            logger.info(f"System translated by {shift}")

            # Write centered configurations
            if iframe == 0 or iframe == mframes - 1:
                write_config(
                    fname=fpath_out + '_frm' + str(iframe) + '_centered',
                    molsets=molsys.items,
                    boxdims=box_out,
                    header=f"Frame {iframe} centered at origin",
                    is_gro=ref_is_gro,
                )

            # Analyze tail order for each lipid
            frame_data = {
                'frame': iframe,
                'time': time(),
                'bilayer_com': rcom,  # if not is_bilayer else Vec3(0.0, 0.0, 0.0),
                'lipids_outer': [],
                'lipids_inner': [],
            }

            for mol in largest_cluster.items:
                # Get residue name to find corresponding atoms
                res_name = mol.name
                if whole_tail_mode:
                    if res_name not in mol_head_atoms:
                        logger.warning(f"No head atom defined for residue {res_name}")
                        continue

                    head_atom_name = mol_head_atoms[res_name]
                    tail_atoms = mol_tail_atoms.get(res_name)

                    if not tail_atoms or len(tail_atoms) != 2:
                        logger.warning(f"Missing or invalid tail atoms for residue {res_name}")
                        continue

                    tail1_atom_name, tail2_atom_name = tail_atoms

                    # Find atomic positions
                    head_pos = find_atom_by_name(mol, head_atom_name)
                    tail1_pos = find_atom_by_name(mol, tail1_atom_name)
                    tail2_pos = find_atom_by_name(mol, tail2_atom_name)

                    if head_pos is None or tail1_pos is None or tail2_pos is None:
                        logger.debug(f"Missing atoms in {res_name}: "
                                    f"head={head_atom_name} ({head_pos is not None}), "
                                    f"tail1={tail1_atom_name} ({tail1_pos is not None}), "
                                    f"tail2={tail2_atom_name} ({tail2_pos is not None})")
                        continue

                    # Get reference vector (radial for vesicles, Z-axis for bilayers)
                    if is_bilayer:
                        norm_vec = Vec3(0.0, 0.0, 1.0)
                    else:
                        norm_vec = head_pos.copy()
                        vec_norm = norm_vec.norm()
                        if vec_norm < TINY:
                            continue
                        norm_vec /= vec_norm

                    # Calculate whole-tail order evolution.
                    order = calculate_dual_tail_order(mol,
                                                      head_pos,
                                                      tail1_pos,
                                                      tail2_pos,
                                                      norm_vec,
                                                      is_bilayer=is_bilayer)
                    if order['ntails'] > 0:
                        # Track molecule type
                        order['res_name'] = res_name
                        if order['leaflet'] == 'outer':
                            frame_data['lipids_outer'].append(order)
                        else:
                            frame_data['lipids_inner'].append(order)
                else:
                    tail_ranges = mol_tail_atoms.get(res_name)
                    if not tail_ranges:
                        logger.warning(f"No carbon tail ranges defined for residue {res_name}")
                        continue

                    connectivity = (
                        topology_connectivities.get(res_name)
                        if topology_connectivities is not None
                        else None
                    )
                    bonded_hydrogens = _bonded_hydrogens_by_carbon(
                        mol, dist_h=dist_h, connectivity=connectivity
                    )
                    # A first pass provides the range-begin anchor used for the
                    # local radial normal and leaflet classification.
                    tail_carbons = {
                        tail_number: _filter_internal_methyl_carbons(
                            _atoms_in_carbon_range(
                                mol, atom_range, connectivity
                            ),
                            bonded_hydrogens, res_name, tail_number,
                        )
                        for tail_number, atom_range in enumerate(tail_ranges, start=1)
                    }
                    anchor = _tail_anchor(tail_carbons)
                    if is_bilayer:
                        norm_vec = Vec3(0.0, 0.0, 1.0)
                    else:
                        norm_vec = anchor.copy()
                        if norm_vec.norm() <= TINY:
                            continue
                        norm_vec /= norm_vec.norm()

                    profiles, _ = calculate_tail_order_profiles(
                        mol, tail_ranges, norm_vec, dist_h=dist_h,
                        connectivity=connectivity
                    )
                    leaflet = _profile_leaflet(mol, anchor, is_bilayer)
                    for parameter_name, tails in profiles.items():
                        for tail_number, carbon_values in tails.items():
                            for carbon_index, carbon_name, order_value in carbon_values:
                                key = (
                                    res_name,
                                    leaflet,
                                    tail_number,
                                    parameter_name,
                                    carbon_index,
                                    carbon_name,
                                )
                                profile_samples.setdefault(key, []).append(order_value)
                                if parameter_name == "SCH":
                                    profile_hydrogen_counts[res_name] += 1

            # Collect whole-tail statistics per leaflet and molecule type.
            all_lipids = frame_data['lipids_outer'] + frame_data['lipids_inner']
            if whole_tail_mode and len(all_lipids) > 0:
                order_frames.append(frame_data)

                # Group lipids by leaflet and molecule type
                for leaflet_name, lipids_list in [('outer', frame_data['lipids_outer']),
                                                   ('inner', frame_data['lipids_inner'])]:
                    if len(lipids_list) == 0:
                        continue

                    # Collect stats for all lipids in this leaflet
                    order_params_tail1 = [lip['tail1_order_param'] for lip in lipids_list if lip['tail1_length'] > TINY]
                    order_params_tail2 = [lip['tail2_order_param'] for lip in lipids_list if lip['tail2_length'] > TINY]
                    mean_order_params = [lip['mean_order_param'] for lip in lipids_list]
                    tail1_lengths = [lip['tail1_length'] for lip in lipids_list if lip['tail1_length'] > TINY]
                    tail2_lengths = [lip['tail2_length'] for lip in lipids_list if lip['tail2_length'] > TINY]

                    frame_stat = {
                        'frame': iframe,
                        'leaflet': leaflet_name,
                        'res_name': None,  # None means aggregate of all residues
                        'nlipids': len(mean_order_params),
                        'mean_order_tail1': mean(order_params_tail1) if len(order_params_tail1) > 0 else 0.0,
                        'std_order_tail1': std(order_params_tail1) if len(order_params_tail1) > 1 else 0.0,
                        'mean_order_tail2': mean(order_params_tail2) if len(order_params_tail2) > 0 else 0.0,
                        'std_order_tail2': std(order_params_tail2) if len(order_params_tail2) > 1 else 0.0,
                        'mean_order_avg': mean(mean_order_params) if len(mean_order_params) > 0 else 0.0,
                        'std_order_avg': std(mean_order_params) if len(mean_order_params) > 1 else 0.0,
                        'mean_tail1_length': mean(tail1_lengths) if len(tail1_lengths) > 0 else 0.0,
                        'mean_tail2_length': mean(tail2_lengths) if len(tail2_lengths) > 0 else 0.0,
                    }
                    order_stats.append(frame_stat)

                    logger.info(f"Frame {iframe} {leaflet_name} (all): {len(mean_order_params)} lipids, "
                               f"tail1 order = {frame_stat['mean_order_tail1']:.4f} ± {frame_stat['std_order_tail1']:.4f}, "
                               f"tail2 order = {frame_stat['mean_order_tail2']:.4f} ± {frame_stat['std_order_tail2']:.4f}")

                    # Collect stats per molecule type
                    for res_name in res_names:
                        lipids_by_type = [lip for lip in lipids_list if lip['res_name'] == res_name]
                        if len(lipids_by_type) == 0:
                            continue

                        order_params_tail1_type = [lip['tail1_order_param'] for lip in lipids_by_type if lip['tail1_length'] > TINY]
                        order_params_tail2_type = [lip['tail2_order_param'] for lip in lipids_by_type if lip['tail2_length'] > TINY]
                        mean_order_params_type = [lip['mean_order_param'] for lip in lipids_by_type]
                        tail1_lengths_type = [lip['tail1_length'] for lip in lipids_by_type if lip['tail1_length'] > TINY]
                        tail2_lengths_type = [lip['tail2_length'] for lip in lipids_by_type if lip['tail2_length'] > TINY]

                        frame_stat_type = {
                            'frame': iframe,
                            'leaflet': leaflet_name,
                            'res_name': res_name,
                            'nlipids': len(mean_order_params_type),
                            'mean_order_tail1': mean(order_params_tail1_type) if len(order_params_tail1_type) > 0 else 0.0,
                            'std_order_tail1': std(order_params_tail1_type) if len(order_params_tail1_type) > 1 else 0.0,
                            'mean_order_tail2': mean(order_params_tail2_type) if len(order_params_tail2_type) > 0 else 0.0,
                            'std_order_tail2': std(order_params_tail2_type) if len(order_params_tail2_type) > 1 else 0.0,
                            'mean_order_avg': mean(mean_order_params_type) if len(mean_order_params_type) > 0 else 0.0,
                            'std_order_avg': std(mean_order_params_type) if len(mean_order_params_type) > 1 else 0.0,
                            'mean_tail1_length': mean(tail1_lengths_type) if len(tail1_lengths_type) > 0 else 0.0,
                            'mean_tail2_length': mean(tail2_lengths_type) if len(tail2_lengths_type) > 0 else 0.0,
                        }
                        order_stats.append(frame_stat_type)

                        logger.info(f"Frame {iframe} {leaflet_name} ({res_name}): {len(mean_order_params_type)} lipids, "
                                   f"tail1 order = {frame_stat_type['mean_order_tail1']:.4f} ± {frame_stat_type['std_order_tail1']:.4f}, "
                                   f"tail2 order = {frame_stat_type['mean_order_tail2']:.4f} ± {frame_stat_type['std_order_tail2']:.4f}")

            etime = time() - stime
            logger.info(f"Frame {iframe} processed in {sec2hms(etime)}")

        # Write output files (4 files per molecule type: outer/inner x tail1/tail2)
        if whole_tail_mode and len(order_stats) > 0:

            # Function to write output files for a given filter
            def write_output_files(stats_list, file_prefix, res_name=None):
                """Write output files combining overall and frame-wise statistics."""

                if not isinstance(stats_list, list):
                    raise TypeError(f"stats_list must be a list, got {type(stats_list)}")

                stats_outer = [s for s in stats_list if s['leaflet'] == 'outer']
                stats_inner = [s for s in stats_list if s['leaflet'] == 'inner']

                if res_name is None:
                    res_name = "ALL"

                # Helper function to write combined stats file
                def write_combined_file(filename, res_name, tail_num, stats_data):
                    """Write file with header, legend, overall stats, and frame-wise data."""

                    if res_name is None:
                        res_name = "ALL"

                    with open(filename, 'w') as fout:
                        # Descriptive header
                        fout.write(f"# Lipid tail order parameter for {res_name} tails # {tail_num}\n")
                        fout.write("# Order parameter S = (3/2)cos²θ - 1/2\n")
                        fout.write("# where θ is the angle between tail vector and normal to bilayer\n")
                        fout.write("#\n")

                        # Legend
                        # fout.write("# Legend:\n")
                        # fout.write("# frame:           Frame number from trajectory\n")
                        # fout.write("# mean_order:      Mean order parameter S across lipids in this frame\n")
                        # fout.write("# std_order:       Standard deviation of S across lipids in this frame\n")
                        # fout.write("#\n")

                        # Overall statistics
                        if len(stats_data) > 0:
                            mean_vals = [s[f'mean_order_tail{tail_num}'] for s in stats_data]
                            overall_mean = mean(mean_vals)
                            overall_std = std(mean_vals) if len(mean_vals) > 1 else 0.0
                            fout.write(f"# frames   mean_order_tail{tail_num}   std_order_tail{tail_num}\n")
                            fout.write(f"#{int(len(stats_data)):7d} {overall_mean:17.6f} {overall_std:17.6f}\n#\n")

                            # DO NOT REMOVE - keep for reference!
                            # fout.write("# Overall Accumulated Statistics:\n")
                            # fout.write(f"# Mean S across all {len(stats_data)} frames: {overall_mean:10.6f}\n")
                            # fout.write(f"# Std of mean S:                          {overall_std:10.6f}\n")
                            # fout.write("#\n")

                        # Column header for frame-wise data
                        # fout.write("# Frame-wise Data:\n")
                        fout.write(f"# frame   mean_order_tail{tail_num}   std_order_tail{tail_num}\n")

                        # Frame-wise data (uncommented)
                        if len(stats_data) > 0:
                            data = column_stack((
                                [s['frame'] for s in stats_data],
                                [s[f'mean_order_tail{tail_num}'] for s in stats_data],
                                [s[f'std_order_tail{tail_num}'] for s in stats_data],
                            ))
                            # Use savetxt with custom formatting, skipping header
                            for row in data:
                                fout.write(f"{int(row[0]):7d} {row[1]:17.6f} {row[2]:17.6f}\n")

                # Outer leaflet, tail 1
                if len(stats_outer) > 0:
                    write_combined_file(file_prefix + '_outer_tail1_order.dat', 'outer '+res_name, 1, stats_outer)
                    logger.info(f"Saved {file_prefix}_outer_tail1_order.dat")

                # Outer leaflet, tail 2
                if len(stats_outer) > 0:
                    write_combined_file(file_prefix + '_outer_tail2_order.dat', 'outer '+res_name, 2, stats_outer)
                    logger.info(f"Saved {file_prefix}_outer_tail2_order.dat")

                # Inner leaflet, tail 1
                if len(stats_inner) > 0:
                    write_combined_file(file_prefix + '_inner_tail1_order.dat', 'inner '+res_name, 1, stats_inner)
                    logger.info(f"Saved {file_prefix}_inner_tail1_order.dat")

                # Inner leaflet, tail 2
                if len(stats_inner) > 0:
                    write_combined_file(file_prefix + '_inner_tail2_order.dat', 'inner '+res_name, 2, stats_inner)
                    logger.info(f"Saved {file_prefix}_inner_tail2_order.dat")

            # Write aggregate files (all residues)
            stats_all = [s for s in order_stats if s['res_name'] is None]
            if len(stats_all) > 0:
                logger.info("Writing aggregate statistics (all residues)...")
                write_output_files(stats_all, fpath_out, None)

            # Write per-residue files
            for res_name in res_names:
                stats_by_res = [s for s in order_stats if s['res_name'] == res_name]
                if len(stats_by_res) > 0:
                    logger.info(f"Writing statistics for residue {res_name}...")
                    write_output_files(stats_by_res, fpath_out + '_' + res_name, res_name)

        if not whole_tail_mode:
            write_tail_profile_files(
                profile_samples, fpath_out, res_names, nframes=nframes,
                dist_h=dist_h,
                topology_backed=topology_connectivities is not None,
            )
            for res_name, count in profile_hydrogen_counts.items():
                if count == 0:
                    logger.warning(
                        f"No explicit carbon-bound hydrogens found for {res_name}; "
                        "S_CH output was not produced for this residue"
                    )

        logger.info(f"Analysis complete: processed {nframes} frames")
        dcd_inp.close()

    else:
        raise ValueError("Unsupported trajectory format (not a .dcd trajectory)!")


def main(argv: list[str] | None = None):
    """Main function to handle command-line arguments."""
    if argv is None:
        argv = sys.argv

    log_file = "ana-lipid-tails.log"
    sname = os.path.basename(argv[0]) if argv else "ana-lipid-tails"

    raw_args = list(argv[1:])
    if len(raw_args) < 1:
        # AB: print help page if no arguments are given
        raw_args.append('-h')

    logger = LogConfiguration().logger if ("-h" in raw_args or "--help" in raw_args) else LogConfiguration(file_name=log_file).logger

    tb = beauty()

    parser = argparse.ArgumentParser(
        prog=sname,
        # usage=(
        #       f"{sname} [-v] -i TRAJECTORY.dcd -r REFERENCE.gro|pdb "
        #       "--rnames NAMES --tail-atoms ATOMS_SPEC [mode options]"),
        usage=tb.BOLD
              + sname
              + "[-v] -i TRAJECTORY.dcd -r REFERENCE.gro|pdb "
              + "--rnames NAMES --tail-atoms ATOMS_SPEC [extra options]"
              + tb.END,
        description="""Analyze lipid-tail orientational order in a planar bilayer or
spherical vesicle. The presence or absence of --head-atoms selects one of two
distinct - mutually incompatible - routes of analysis:

  WHOLE TAIL ORDER EVOLUTION
    Supply --head-atoms. For every included trajectory frame, calculate one
    head-to-terminal-carbon order parameter for each of the two tails and report
    its evolution and leaflet statistics.

  PER-CARBON S_CC AND S_CH PROFILES
    Omit --head-atoms. Calculate S_CC from local C_(i-1)--C_(i+1) directors and
    S_CH from explicit C-H directors, then average each carbon-index value over
    all included molecules and trajectory frames.""",
        epilog=f"""TAIL SPECIFICATION

Whole tail order evolution:
  Provide one head atom per residue with --head-atoms and two terminal tail atoms
  per residue with --tail-atoms.

  --rnames     RES1,RES2
  --head-atoms RES1_HEAD_ATOM,RES2_HEAD_ATOM
  --tail-atoms RES1_TAIL_ATOM1,RES1_TAIL_ATOM2;RES2_TAIL_ATOM1,RES2_TAIL_ATOM2

Per-carbon S_CC and S_CH profiles:
  Omit --head-atoms. Each residue must define exactly two comma-separated tail
  specifications; separate tail specs for different residues with ';'. 
  Every atom name must be written in full on both sides of ':' and '-'.

  ':' resolves an inclusive backbone path between two carbon atoms (a consecutive 
      atom range). Additional ':' delimiters define consecutive subranges sharing 
      an atom in between the colons (similar to an extra stop on a travel route), 
      making it possible to 'navigate' through complex ring systems):
        C11:C15:C19

  '-' joins independently resolved backbone sections through an asserted direct bond,
      allowing to 'navigate' through bonds between non-consecutive backbone atoms.
      A section may be a (sub)range or a single atom:
        C11:C14-C16:C19
        C1-C3:C8
        C10:C15-C20
        C5:C8-C10-C12:C14

  Later atom replicas caused by overlapping subranges are removed, i.e. only 
  the first occurrence of each atom satisfying ATOMS_SPEC is kept. Within a (sub)range, 
  internal carbons bonded to three H atoms (methyl groups) are omitted, whereas 
  the last (terminal) CH3 carbon is retained. Use -v/--verbose to report such omissions.

CONNECTIVITY AND HYDROGENS IN PER-CARBON MODE

  Carbon-only restriction: every range endpoint must be a carbon atom. With ITP
  or PSF connectivity, every ':' subrange must also have a carbon-only bonded
  path; a backbone interruption such as C1-C2-O-C3 is rejected. Without topology,
  non-carbon heavy atoms between endpoints are skipped and the remaining carbons
  are treated as consecutive. This may not represent the chemical backbone, and
  following-H assignment may incorrectly associate a heteroatom-bound hydrogen
  with the preceding carbon. Do not use a topology-free range spanning such an
  interruption unless this approximation is explicitly intended.

  Without -t/--itp or -p/--psf, ':' paths and H assignments use reference-file
  atom order. H-named atoms following a carbon up to the next carbon are assigned
  to that carbon. Hyphen bonds are accepted as asserted by the input.

  With ITP or PSF input, carbon paths, hyphen bonds, and C-H connectivity are
  obtained from explicit bonds. Supply either one <residue>.itp file per residue,
  one ITP containing [moleculetype] definitions for all requested residues, or
  one PSF containing all requested residues. Do not mix the two ITP layouts.

  --dist_h [DIST] replaces the atom-order H assignment with the nearest-neigbour 
  cutoff in nanometer (nm); omitting DIST uses {DEFAULT_CH_BOND_CUTOFF_NM} nm. 
  NOTE: This option cannot be combined with connectivity determined from ITP/PSF topology.

OUTPUT

  WHOLE TAIL ORDER evolution writes frame-wise mean and standard deviation files
  for tail 1 and tail 2, separated by residue and inner/outer leaflet.

  Profile data are arranged in vertical columns as follows:
  ===========================================
  frame   mean_order_tail#   std_order_tail#
  ===========================================

  PER-CARBON ORDER analysis writes one trajectory-averaged S_CC or S_CH profile 
  per residue, tail, and leaflet. The ordered list of backbone (carbon) names 
  included in the analysis is recorded in the file header and in the log file.

  Profile data are arranged in vertical columns as follows:
  ===========================================
    index  mean_order  std_order  n_samples
  ===========================================

EXAMPLES

1. Whole tail order evolution for a planar DPPC bilayer:
   {sname} -i traj.dcd -r ref.gro --rnames DPPC \\
     --head-atoms P --tail-atoms C216,C316 --bilayer -o dppc_order

2. Per-carbon profiles using reference atom order and default H assignment:
   {sname} -i traj.dcd -r ref.gro --rnames DPPC \\
     --tail-atoms C22:C216,C32:C316 --bilayer -o dppc_profiles

3. Profiles with singleton atoms and explicitly bridged subranges:
   {sname} -i traj.dcd -r ref.gro --rnames DOPC \\
     --tail-atoms 'C22-C23:C218,C32-C33:C318' --bilayer

4. Two lipid species using one GROMACS ITP file per species:
   {sname} -i traj.dcd -r ref.gro --rnames DOPC,DPPC \\
     --tail-atoms 'C22:C218,C32:C318;C22:C216,C32:C316' \\
     -t DOPC.itp DPPC.itp --bilayer -o mixed_profiles

5. Two lipid species using one multi-species GROMACS ITP file:
   {sname} -i traj.dcd -r ref.gro --rnames DOPC,DPPC \\
     --tail-atoms 'C22:C218,C32:C318;C22:C216,C32:C316' \\
     -t system.itp --bilayer -o mixed_profiles

6. Per-carbon profiles with PSF connectivity:
   {sname} -i traj.dcd -r ref.pdb --rnames DOPC \\
     --tail-atoms 'C22:C218,C32:C318' -p system.psf
     
End of help (nothing done)
""",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    common_group = parser.add_argument_group("common input and output")
    common_group.add_argument(
        "-i", "--inp", metavar="DCD", help="Input trajectory (*.dcd; required)"
    )
    common_group.add_argument(
        "-r", "--ref", metavar="FILE",
        help="Reference structure (*.gro or *.pdb; required)",
    )
    common_group.add_argument(
        "-o", "--out", metavar="PREFIX",
        help="Output prefix (default: input trajectory basename)",
    )
    common_group.add_argument(
        "--rnames", default="", metavar="NAMES",
        help="Comma-separated residue names in specification order (required)",
    )
    common_group.add_argument(
        "--tail-atoms", default="", metavar="SPEC",
        help=(
            "Two tail endpoints or ranges per residue (required); syntax depends "
            "on the selected calculation mode and is detailed below"
        ),
    )

    whole_tail_group = parser.add_argument_group("whole tail order evolution")
    whole_tail_group.add_argument(
        "--head-atoms", default="", metavar="NAMES",
        help=(
            "Comma-separated head-group atoms, one per residue; supplying this "
            "option selects whole-tail order evolution"
        ),
    )

    profile_group = parser.add_argument_group(
        "per-carbon S_CC and S_CH profiles"
    )
    topology_group = profile_group.add_mutually_exclusive_group()
    topology_group.add_argument(
        "-t", "--itp", action="append", nargs="+", default=[], metavar="FILE",
        help=(
            "One or more GROMACS ITP files containing [atoms] and [bonds]. "
            "Supply either one <species>.itp file for every residue in --rnames, "
            "or one multi-species ITP containing every requested [moleculetype]. "
            "Do not combine these layouts; -t/--itp may be repeated."
        ),
    )
    topology_group.add_argument(
        "-p", "--psf", metavar="FILE",
        help=(
            "One NAMD/CHARMM PSF file containing atoms and bonds for all requested "
            "residue species. If a species occurs more than once, its first molecular "
            "instance in PSF atom order is used as the connectivity template."
        ),
    )
    profile_group.add_argument(
        "--dist_h", nargs="?", type=float,
        const=DEFAULT_CH_BOND_CUTOFF_NM, default=None, metavar="NM",
        help=(
            "Assign each H-named atom to its nearest carbon within NM; flag-only "
            f"default: {DEFAULT_CH_BOND_CUTOFF_NM} nm. Without this option, use "
            "following-H atom order. Incompatible with --itp/--psf"
        ),
    )

    processing_group = parser.add_argument_group("trajectory and membrane options")
    processing_group.add_argument(
        "-b", "--begin", default=0, metavar="FRAME",
        help="First trajectory frame to include (default: 0)",
    )
    processing_group.add_argument(
        "-q", "--freq", default=1, metavar="STRIDE",
        help="Frame stride (default: 1)",
    )
    processing_group.add_argument(
        "--dmax", default=1.5, metavar="NM",
        help="Maximum clustering distance in nm (default: 1.5; range: 0.1-3.0)",
    )
    processing_group.add_argument(
        "--bilayer", action="store_true",
        help="Use a planar bilayer normal; default: spherical-vesicle radial normal",
    )
    processing_group.add_argument(
        "-v", "--verbose", action="store_true",
        help="Enable debug logging and warnings about omitted internal CH3 atoms",
    )

    args = parser.parse_args(raw_args)

    log_config = LogConfiguration()
    if args.verbose:
        log_config.set_console_level(logging.WARNING)
        log_config.set_file_level(logging.DEBUG)
        logger.info("Verbose mode is ON (DEBUG level)")
    else:
        log_config.set_console_level(logging.ERROR)
        log_config.set_file_level(logging.INFO)
        logger.info("Verbose mode is OFF (INFO level)")

    # Validate arguments
    if not args.inp or not args.ref:
        sys.exit(f"\nYou need to provide both input and reference structure files - use option '-h' for more details.\n")

    if not args.inp.endswith(".dcd"):
        sys.exit(f"\nInput file name must end with '.dcd' - use option '-h' for more details.\n")

    if not args.ref.endswith(('.gro', '.pdb')):
        sys.exit(f"\nReference file name must end with '.gro' or '.pdb' - use option '-h' for more details.\n")

    if not args.rnames:
        sys.exit(f"\nYou need to provide a list of lipid residue names - use option '-h' for more details.\n")

    if not args.tail_atoms:
        sys.exit(f"\nYou need to provide tail atoms or carbon ranges - use option '-h' for more details.\n")

    # Parse residue names
    res_names = [r.strip() for r in args.rnames.split(',')]
    if any(not res_name for res_name in res_names):
        sys.exit("\nResidue names in --rnames must not be empty.\n")
    if len(set(res_names)) != len(res_names):
        sys.exit("\nResidue names in --rnames must be unique.\n")

    itp_paths = [fpath for group in args.itp for fpath in group]
    topology_connectivities = None
    if args.head_atoms.strip():
        if args.dist_h is not None:
            sys.exit("\n--dist_h is only valid when --head-atoms is omitted.\n")
        if itp_paths or args.psf:
            sys.exit(
                "\n--itp and --psf are only valid when --head-atoms is omitted.\n"
            )
        # Whole-tail mode: one head atom and one terminal atom per tail/residue.
        head_atom_names = [h.strip() for h in args.head_atoms.split(',')]
        if any(not atom_name for atom_name in head_atom_names):
            sys.exit("\nHead atom names must not be empty.\n")
        if len(res_names) != len(head_atom_names):
            sys.exit(
                f"\nMismatch: {len(res_names)} residues but "
                f"{len(head_atom_names)} head atoms\n"
            )

        tail_atom_pairs_str = [t.strip() for t in args.tail_atoms.split(';')]
        tail_atom_pairs = []
        for pair_str in tail_atom_pairs_str:
            atoms = [a.strip() for a in pair_str.split(',')]
            if len(atoms) != 2 or any(not atom for atom in atoms):
                sys.exit(
                    "\nFor whole tail order evolution, each tail atom pair must have "
                    "exactly 2 non-empty atom names separated by comma. "
                    f"Got: {pair_str}\n"
                )
            tail_atom_pairs.append(tuple(atoms))
        if len(res_names) != len(tail_atom_pairs):
            sys.exit(
                f"\nMismatch: {len(res_names)} residues but "
                f"{len(tail_atom_pairs)} tail atom pairs\n"
            )

        mol_head_atoms = {
            res: head for res, head in zip(res_names, head_atom_names)
        }
        mol_tail_atoms = {
            res: tail for res, tail in zip(res_names, tail_atom_pairs)
        }
    else:
        # Profile mode: exactly two inclusive carbon ranges per residue.
        mol_head_atoms = {}
        if args.dist_h is not None and args.dist_h <= 0.0:
            sys.exit("\n--dist_h must specify a positive C-H cutoff in nm.\n")
        if args.dist_h is not None and (itp_paths or args.psf):
            sys.exit(
                "\n--dist_h cannot be combined with --itp or --psf because explicit "
                "topology bonds determine C-H connectivity.\n"
            )
        try:
            mol_tail_atoms = parse_tail_ranges(args.tail_atoms, res_names)
        except ValueError as error:
            sys.exit(
                "\nInvalid --tail-atoms value for S_CC/S_CH profile mode: "
                f"{error}\nExpected format: "
                "C1a[-C1b:C1c...],C2a:C2b[-C2c...];...\n"
            )
        try:
            if itp_paths:
                topology_connectivities = load_itp_connectivities(
                    itp_paths, res_names
                )
            elif args.psf:
                topology_connectivities = load_psf_connectivities(
                    args.psf, res_names
                )
        except (OSError, TypeError, ValueError) as error:
            sys.exit(f"\nFailed to read topology connectivity: {error}\n")

    logger.info(f"Specified residue names: {res_names}")
    logger.info(f"Head atom mapping: {mol_head_atoms}")
    if topology_connectivities is not None:
        logger.info("Using explicit atom connectivity from topology input")

    # Parse other parameters
    dmax_clust = float(args.dmax)
    if dmax_clust < 0.1:
        raise ValueError("dmax cannot be set < 0.1 nm (1.0 A)")
    if dmax_clust > 3.0:
        raise ValueError("dmax cannot be set > 3.0 nm (30.0 A)")

    ifirst = int(args.begin)
    ifreq = int(args.freq)

    scheme = {"ifirst": ifirst, "frqncy": ifreq}

    # Get output prefix
    fpath_out = args.out
    if not fpath_out:
        fpath_out = os.path.splitext(os.path.basename(args.inp))[0]

    logger.info(f"Starting analysis...")

    ana_lipid_order(args.inp,
                    args.ref,
                    fpath_out,
                    res_names,
                    mol_head_atoms,
                    mol_tail_atoms,
                    scheme, dmax_clust,
                    is_bilayer=args.bilayer,
                    dist_h=args.dist_h,
                    topology_connectivities=topology_connectivities,
                    verbose=args.verbose)

    logger.info(f"Analysis finished!")


if __name__ == "__main__":
    main()
