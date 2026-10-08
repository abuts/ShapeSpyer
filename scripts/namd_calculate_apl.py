#!/usr/bin/env python3
"""Calculate area per lipid from a variable-cell DCD trajectory.

The command-line options follow the conventions used by the other shapespyer
analysis tools, ana-trajectory in particular: -i/--inp for the trajectory,
-r/--ref for the reference structure, -o/--out for the output, and
-b/--begin, -e/--end, -q/--freq to select the frames to analyse.

Both --begin and --end are *inclusive* frame indices, so '-b 10 -e 19' reads
ten frames. This differs from the exclusive 'stop' taken by calculate_apl()
below, which keeps Python slice semantics for callers using it as a library;
the two are reconciled in main().
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import sys
from collections import Counter
from pathlib import Path

import mdtraj as md
import numpy as np

from shapes.basics.help import beauty
from shapes.basics.utils import LogConfiguration
from shapes.ioports.iotraj import DCDTrajectory


def count_lipids(
    reference_file: str | Path,
    lipid_resnames: list[str],
) -> int:
    """Count lipid residues in a reference PDB or GRO file."""
    reference = md.load(str(reference_file))
    requested = {name.upper() for name in lipid_resnames}

    lipid_count = sum(
        residue.name.upper() in requested
        for residue in reference.topology.residues
    )

    if lipid_count == 0:
        names = ", ".join(sorted(requested))
        raise ValueError(
            f"No lipid residues named {names} were found in "
            f"{reference_file}."
        )

    return lipid_count


def parse_lipid_aliases(
    values: list[str] | None,
) -> dict[str, str]:
    """Parse SPECIES=RESNAME lipid aliases."""
    aliases = {}

    for value in values or []:
        if "=" not in value:
            raise ValueError(
                "Lipid aliases must use the format "
                "SPECIES=RESNAME, for example LPS=ECLI."
            )

        species, representative = value.split(
            "=",
            maxsplit=1,
        )

        species = species.strip().upper()
        representative = representative.strip().upper()

        if not species or not representative:
            raise ValueError(
                "Both species and representative residue "
                "must be specified in a lipid alias."
            )

        if representative in aliases.values():
            raise ValueError(
                f"Representative residue {representative} "
                "has been assigned more than once."
            )

        aliases[species] = representative

    return aliases


def identify_lipids(
    reference_file: str | Path,
    lipid_resnames: list[str],
    lipid_aliases: dict[str, str] | None = None,
) -> list[dict]:
    """Identify lipid molecules using residues or representatives."""
    reference = md.load(str(reference_file))

    residue_to_species = {
        name.upper(): name.upper()
        for name in lipid_resnames
    }

    for species, representative in (
        lipid_aliases or {}
    ).items():
        residue_to_species[
            representative.upper()
        ] = species.upper()

    lipids = []

    for residue in reference.topology.residues:
        source_resname = residue.name.upper()

        species_name = residue_to_species.get(
            source_resname
        )

        if species_name is None:
            continue

        atom_indices = [
            atom.index
            for atom in residue.atoms
        ]

        if not atom_indices:
            continue

        # MDTraj coordinates are in nm; convert z to Angstrom.
        z_A = float(
            np.mean(
                reference.xyz[
                    0,
                    atom_indices,
                    2,
                ]
            )
            * 10.0
        )

        lipids.append(
            {
                "resname": species_name,
                "source_resname": source_resname,
                "residue_index": residue.index,
                "z_A": z_A,
            }
        )

    if not lipids:
        requested = ", ".join(
            sorted(residue_to_species)
        )

        raise ValueError(
            f"No selected lipid representatives "
            f"({requested}) were found in "
            f"{reference_file}."
        )

    return lipids


def split_leaflets(
    lipids: list[dict],
) -> dict[str, list[dict]]:
    """Split lipid residues into lower and upper z clusters."""
    if len(lipids) < 2:
        raise ValueError(
            "At least two lipid residues are required for "
            "bilayer leaflet detection."
        )

    z_values = np.asarray(
        [lipid["z_A"] for lipid in lipids],
        dtype=float,
    )

    cluster_centres = np.asarray(
        [
            np.min(z_values),
            np.max(z_values),
        ],
        dtype=float,
    )

    labels = np.zeros(
        len(z_values),
        dtype=int,
    )

    for _iteration in range(100):
        distances = np.abs(
            z_values[:, np.newaxis]
            - cluster_centres[np.newaxis, :]
        )

        new_labels = np.argmin(
            distances,
            axis=1,
        )

        if np.all(new_labels == new_labels[0]):
            raise ValueError(
                "Could not separate the selected lipids "
                "into two leaflets."
            )

        new_centres = np.asarray(
            [
                np.mean(
                    z_values[new_labels == cluster]
                )
                for cluster in range(2)
            ]
        )

        if np.allclose(
            new_centres,
            cluster_centres,
        ):
            labels = new_labels
            break

        labels = new_labels
        cluster_centres = new_centres
    else:
        raise RuntimeError(
            "Leaflet classification did not converge."
        )

    lower_cluster = int(
        np.argmin(cluster_centres)
    )

    upper_cluster = int(
        np.argmax(cluster_centres)
    )

    return {
        "lower": [
            lipid
            for lipid, label in zip(
                lipids,
                labels,
                strict=True,
            )
            if label == lower_cluster
        ],
        "upper": [
            lipid
            for lipid, label in zip(
                lipids,
                labels,
                strict=True,
            )
            if label == upper_cluster
        ],
    }


def leaflet_composition(
    lipids: list[dict],
) -> dict[str, int]:
    """Count each lipid residue type in one leaflet."""
    return dict(
        sorted(
            Counter(
                lipid["resname"]
                for lipid in lipids
            ).items()
        )
    )


def calculate_component_apl(
    apl: np.ndarray,
    composition: dict[str, int],
) -> dict[str, np.ndarray]:
    """Estimate component APL contributions from composition fractions."""
    total_count = sum(composition.values())

    if total_count <= 0:
        raise ValueError(
            "Composition must contain at least one lipid."
        )

    return {
        species: apl * (count / total_count)
        for species, count in composition.items()
    }

def calculate_apl(
    trajectory: DCDTrajectory,
    lipid_count: int,
    start: int = 0,
    stop: int | None = None,
    stride: int = 1,
) -> dict:
    """Calculate APL for selected trajectory frames."""
    if lipid_count <= 0:
        raise ValueError(
            "lipid_count must be a positive integer."
        )

    if start < 0:
        raise ValueError(
            "start must be zero or greater."
        )

    if stop is not None and stop <= start:
        raise ValueError(
            "stop must be greater than start."
        )

    if stride <= 0:
        raise ValueError(
            "stride must be a positive integer."
        )

    evolution = trajectory.get_cell_evolution()
    selected = slice(start, stop, stride)

    frame_indices = np.arange(
        trajectory.number_of_frames,
        dtype=int,
    )[selected]

    if frame_indices.size == 0:
        raise ValueError(
            "The frame selection contains no trajectory frames."
        )

    area = evolution["cell_ab"][selected]
    time = evolution["time"][selected]
    apl = area / lipid_count

    return {
        "frame": frame_indices,
        "time": time,
        "area_A2": area,
        "apl_A2": apl,
        "lipid_count": lipid_count,
        "frame_count": int(apl.size),
        "mean_apl_A2": float(np.mean(apl)),
        "std_apl_A2": float(np.std(apl)),
        "min_apl_A2": float(np.min(apl)),
        "max_apl_A2": float(np.max(apl)),
    }


def save_results(
    results_by_region: dict[str, dict],
    output_directory: str | Path,
    metadata: dict,
) -> tuple[Path, Path]:
    """Save APL time series and summary metadata."""
    output_directory = Path(output_directory)

    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    csv_path = output_directory / "apl_timeseries.csv"
    json_path = output_directory / "apl_summary.json"

    first_results = next(
        iter(results_by_region.values())
    )

    with csv_path.open("w", newline="") as output:
        writer = csv.writer(output)

        if set(results_by_region) == {"system"}:
            results = results_by_region["system"]

            component_apl = results.get(
                "component_apl_A2",
                {},
            )

            component_names = sorted(component_apl)

            writer.writerow(
                [
                    "frame",
                    "time",
                    "area_A2",
                    "apl_A2",
                    *[
                        f"apl_component_{species}_A2"
                        for species in component_names
                    ],
                ]
            )

            writer.writerows(
                zip(
                    results["frame"],
                    results["time"],
                    results["area_A2"],
                    results["apl_A2"],
                    *[
                        component_apl[species]
                        for species in component_names
                    ],
                    strict=True,
                )   
            )   
        else:
            upper = results_by_region["upper"]
            lower = results_by_region["lower"]

            upper_components = upper.get(
                "component_apl_A2",
                {},
            )
            lower_components = lower.get(
                "component_apl_A2",
                {},
            )

            upper_names = sorted(upper_components)
            lower_names = sorted(lower_components)

            writer.writerow(
                [
                    "frame",
                    "time",
                    "area_A2",
                    "apl_upper_A2",
                    "apl_lower_A2",
                    *[
                        f"apl_upper_component_{species}_A2"
                        for species in upper_names
                    ],
                    *[
                        f"apl_lower_component_{species}_A2"
                        for species in lower_names
                    ],
                ]
            )

            writer.writerows(
                zip(
                    first_results["frame"],
                    first_results["time"],
                    first_results["area_A2"],
                    upper["apl_A2"],
                    lower["apl_A2"],
                    *[
                        upper_components[species]
                        for species in upper_names
                    ],
                    *[
                        lower_components[species]
                        for species in lower_names
                    ],
                    strict=True,
                )
            )

    region_summaries = {}

    for region_name, results in results_by_region.items():
        region_summary = {
            "lipid_count": results["lipid_count"],
            "frame_count": results["frame_count"],
            "mean_apl_A2": results["mean_apl_A2"],
            "std_apl_A2": results["std_apl_A2"],
            "min_apl_A2": results["min_apl_A2"],
            "max_apl_A2": results["max_apl_A2"],
        }

        component_apl = results.get(
            "component_apl_A2",
            {},
        )

        if component_apl:
            region_summary["component_apl_A2"] = {
                species: {
                    "mean_A2": float(np.mean(values)),
                    "std_A2": float(np.std(values)),
                    "min_A2": float(np.min(values)),
                    "max_A2": float(np.max(values)),
                }
                for species, values in component_apl.items()
            }

        region_summaries[region_name] = region_summary



    summary = {
        **metadata,
        "regions": region_summaries,
    }

    with json_path.open("w") as output:
        json.dump(summary, output, indent=2)
        output.write("\n")

    return csv_path, json_path


def frame_stop(
    begin: int,
    end: int | None,
    freq: int,
) -> int | None:
    """Validate a --begin/--end/--freq window and return an exclusive stop.

    The command line takes an inclusive last frame, which is what the other
    shapespyer analysis tools do, whereas calculate_apl() slices the trajectory
    and so wants a Python-style exclusive bound. The conversion is done here so
    that the error messages name the options the user actually typed.
    """
    if begin < 0:
        raise ValueError(
            f"--begin ({begin}) must be zero or greater."
        )

    if freq <= 0:
        raise ValueError(
            f"--freq ({freq}) must be a positive integer."
        )

    if end is None:
        return None

    if end < begin:
        raise ValueError(
            f"--end ({end}) must not be smaller than --begin ({begin})."
        )

    return end + 1


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line options."""
    if argv is None:
        argv = sys.argv

    sname = os.path.basename(argv[0])

    tb = beauty()

    parser = argparse.ArgumentParser(
        prog=sname,
        usage=tb.BOLD
              + sname
              + " [-v] -i <INP> -r <REF> (-n <NLIPS> | -l <LNAMES>)"
                " [-o <OUT>] [-b <BEGIN>] [-e <END>] [-q <FREQ>] [extra options]"
              + tb.END,
        description=(
            "Calculate area per lipid from a variable-cell "
            "NAMD DCD trajectory."
        ),
        epilog="End of help (nothing done)",
    )

    parser.add_argument(
        "-v", "--verbose", action="store_true",
        help="Enable verbose output for debugging"
    )

    parser.add_argument(
        "-i", "--inp",
        required=True,
        help="Path to the input trajectory file (*.dcd)"
    )

    parser.add_argument(
        "-r", "--ref",
        required=True,
        help="Path to the reference structure file (*.gro|*.pdb)"
    )

    lipid_source = parser.add_mutually_exclusive_group(
        required=True
    )

    lipid_source.add_argument(
        "-n", "--nlips",
        type=int,
        help="Number of lipids sharing the interfacial area; "
             "overrides automatic residue counting"
    )

    lipid_source.add_argument(
        "-l", "--lnames",
        nargs="+",
        help="List of lipid residue names to count in the reference structure"
    )

    parser.add_argument(
        "--lalias",
        action="append",
        default=[],
        metavar="SPECIES=RESNAME",
        help="Map a molecular species to one representative residue, "
             "e.g. LPS=ECLI; may be repeated"
    )

    parser.add_argument(
        "-b", "--begin", type=int, default=0,
        help="Index of first frame to take from trajectory (inclusive) {0*}"
    )

    parser.add_argument(
        "-e", "--end", type=int, default=None,
        help="Index of last frame to take from trajectory (inclusive) "
             "{last frame*}"
    )

    parser.add_argument(
        "-q", "--freq", type=int, default=1,
        help="Frequency of frames taken from trajectory (stride) {1*}"
    )

    parser.add_argument(
        "-o", "--out", default="APL",
        help="Path to the output directory {APL*}"
    )

    parser.add_argument(
        "-g", "--geometry",
        choices=[
            "monolayer",
            "paired-monolayers",
            "symmetric-bilayer",
            "asymmetric-bilayer",
        ],
        default="monolayer",
        help="Membrane geometry {monolayer,paired-monolayers,"
             "symmetric-bilayer,asymmetric-bilayer; 'monolayer'*}; "
             "mixed compositions are detected and reported automatically"
    )

    return parser.parse_args(argv[1:])


def main(argv: list[str] | None = None) -> None:
    """Run the APL calculator."""
    # NB: resolved here rather than as a signature default, so that a caller or
    # a test replacing sys.argv is actually honoured.
    if argv is None:
        argv = sys.argv

    if len(argv) - 1 < 1:
        # print the help page if no arguments are given
        argv = argv + ["-h"]

    # NB: parsed before the log file is opened, so that '-h' and a rejected
    # command line do not leave a stray log behind in the working directory.
    args = parse_args(argv)

    logger = LogConfiguration(file_name="namd-calculate-apl.log").logger

    log_config = LogConfiguration()
    if args.verbose:
        log_config.set_console_level(logging.WARNING)
        log_config.set_file_level(logging.DEBUG)
        logger.info("Verbose mode is ON (DEBUG level)")
    else:
        log_config.set_console_level(logging.ERROR)
        log_config.set_file_level(logging.INFO)
        logger.info("Verbose mode is OFF (INFO level)")

    stop = frame_stop(args.begin, args.end, args.freq)

    lipid_aliases = parse_lipid_aliases(
        args.lalias
    )

    compositions = {}
    total_selected_lipid_count = None

    if args.nlips is not None:
        if args.geometry in {
            "paired-monolayers",
            "asymmetric-bilayer",
        }:
            raise ValueError(
                f"{args.geometry} analysis requires "
                "--lnames so upper and lower layer "
                "counts can be determined separately."
            )

        region_counts = {
            "system": args.nlips,
        }

        lipid_count_source = "command_line"
        lipid_resnames = None

        print(
            f"Lipids used for APL: "
            f"{args.nlips}"
        )
    else:

        lipids = identify_lipids(
            args.ref,
            args.lnames,
            lipid_aliases=lipid_aliases,
        )

        total_selected_lipid_count = len(lipids)
        lipid_count_source = "reference_structure"
        lipid_resnames = args.lnames

        if args.geometry == "monolayer":
            region_counts = {
                "system": len(lipids),
            }

            compositions = {
                "system": leaflet_composition(lipids),
            }

        else:
            leaflets = split_leaflets(lipids)

            upper_count = len(
                leaflets["upper"]
            )

            lower_count = len(
                leaflets["lower"]
            )

            upper_composition = leaflet_composition(
                leaflets["upper"]
            )

            lower_composition = leaflet_composition(
                leaflets["lower"]
            )

            if args.geometry == "symmetric-bilayer":
                if upper_count != lower_count:
                    raise ValueError(
                        "The detected leaflets contain "
                        f"{upper_count} and {lower_count} lipids. "
                        "Use --geometry asymmetric-bilayer."
                    )

                if upper_composition != lower_composition:
                    raise ValueError(
                        "The detected leaflets have different "
                        "compositions. Use --geometry "
                        "asymmetric-bilayer."
                    )

                region_counts = {
                    "system": upper_count,
                }

                compositions = {
                    "upper": upper_composition,
                    "lower": lower_composition,
                }

            else:
                region_counts = {
                    "upper": upper_count,
                    "lower": lower_count,
                }

                compositions = {
                    "upper": upper_composition,
                    "lower": lower_composition,
                }

        print(
            f"Selected lipids in structure: "
            f"{total_selected_lipid_count}"
        )

        for region_name, lipid_count in region_counts.items():
            print(
                f"{region_name.capitalize()} lipids "
                f"used for APL: {lipid_count}"
            )

    trajectory = DCDTrajectory(
        fpath=args.inp,
        mode="r",
    )

    try:
        results_by_region = {}

        for region_name, lipid_count in region_counts.items():
            results = calculate_apl(
                trajectory,
                lipid_count=lipid_count,
                start=args.begin,
                stop=stop,
                stride=args.freq,
            )

            if args.geometry == "symmetric-bilayer":
                region_composition = compositions.get("upper")
            else:
                region_composition = compositions.get(region_name)

            if (
                region_composition is not None
                and len(region_composition) > 1
            ):
                results["component_apl_A2"] = calculate_component_apl(
                    results["apl_A2"],
                    region_composition,
                )

            results_by_region[region_name] = results



        metadata = {
            "geometry": args.geometry,
            "lipid_count_source": lipid_count_source,
            "total_selected_lipid_count": (
                total_selected_lipid_count
            ),
            "lipid_resnames": lipid_resnames,
            "lipid_aliases": lipid_aliases,
            "composition": compositions,
            # recorded as typed on the command line, i.e. --end inclusive
            "frame_selection": {
                "begin": args.begin,
                "end": args.end,
                "freq": args.freq,
            },
        }

        csv_path, json_path = save_results(
            results_by_region,
            output_directory=args.out,
            metadata=metadata,
        )
    finally:
        trajectory.close()

    for region_name, results in results_by_region.items():
        print(
            f"{region_name.capitalize()} mean APL: "
            f"{results['mean_apl_A2']:.5f} A^2"
        )

    print(f"Time series: {csv_path}")
    print(f"Summary: {json_path}")


if __name__ == "__main__":
    main()
