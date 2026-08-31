#!/usr/bin/env python3
"""Calculate area per lipid from a variable-cell DCD trajectory."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import mdtraj as md
import numpy as np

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
    results: dict,
    output_directory: str | Path,
    lipid_count_source: str,
    lipid_resnames: list[str] | None,
) -> tuple[Path, Path]:
    """Save the APL time series and summary."""
    output_directory = Path(output_directory)
    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    csv_path = output_directory / "apl_timeseries.csv"
    json_path = output_directory / "apl_summary.json"

    with csv_path.open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(
            ["frame", "time", "area_A2", "apl_A2"]
        )

        writer.writerows(
            zip(
                results["frame"],
                results["time"],
                results["area_A2"],
                results["apl_A2"],
                strict=True,
            )
        )

    summary = {
        "lipid_count": results["lipid_count"],
        "lipid_count_source": lipid_count_source,
        "lipid_resnames": lipid_resnames,
        "frame_count": results["frame_count"],
        "mean_apl_A2": results["mean_apl_A2"],
        "std_apl_A2": results["std_apl_A2"],
        "min_apl_A2": results["min_apl_A2"],
        "max_apl_A2": results["max_apl_A2"],
    }

    with json_path.open("w") as output:
        json.dump(summary, output, indent=2)
        output.write("\n")

    return csv_path, json_path


def parse_args() -> argparse.Namespace:
    """Parse command-line options."""
    parser = argparse.ArgumentParser(
        prog="shapespyer-apl",
        description=(
            "Calculate area per lipid from a variable-cell "
            "NAMD DCD trajectory."
        ),
    )

    parser.add_argument(
        "-d",
        "--dcd",
        required=True,
        help="Input DCD trajectory.",
    )

    parser.add_argument(
        "-r",
        "--reference",
        required=True,
        help="Reference PDB or GRO file.",
    )

    lipid_source = parser.add_mutually_exclusive_group(
        required=True
    )

    lipid_source.add_argument(
        "-n",
        "--lipid-count",
        type=int,
        help=(
            "Number of lipids sharing the interfacial area. "
            "This overrides automatic residue counting."
        ),
    )

    lipid_source.add_argument(
        "--lipid-resname",
        nargs="+",
        help=(
            "Automatically count lipid residues with these "
            "names in the reference structure."
        ),
    )

    parser.add_argument(
        "--start",
        type=int,
        default=0,
        help="First frame index; default: 0.",
    )

    parser.add_argument(
        "--stop",
        type=int,
        default=None,
        help="Exclusive final frame index.",
    )

    parser.add_argument(
        "--stride",
        type=int,
        default=1,
        help="Frame stride; default: 1.",
    )

    parser.add_argument(
        "-o",
        "--output",
        default="APL",
        help="Output directory; default: APL.",
    )

    return parser.parse_args()


def main() -> None:
    """Run the APL calculator."""
    args = parse_args()

    if args.lipid_count is not None:
        lipid_count = args.lipid_count
        lipid_count_source = "command_line"
        lipid_resnames = None
    else:
        lipid_count = count_lipids(
            args.reference,
            args.lipid_resname,
        )
        lipid_count_source = "reference_structure"
        lipid_resnames = args.lipid_resname

    print(f"Lipids used for APL: {lipid_count}")

    trajectory = DCDTrajectory(
        args.dcd,
        args.reference,
        "r",
    )

    try:
        results = calculate_apl(
            trajectory,
            lipid_count=lipid_count,
            start=args.start,
            stop=args.stop,
            stride=args.stride,
        )

        csv_path, json_path = save_results(
            results,
            output_directory=args.output,
            lipid_count_source=lipid_count_source,
            lipid_resnames=lipid_resnames,
        )
    finally:
        trajectory.close()

    print(
        f"Mean APL: "
        f"{results['mean_apl_A2']:.5f} A^2"
    )
    print(f"Time series: {csv_path}")
    print(f"Summary: {json_path}")


if __name__ == "__main__":
    main()
