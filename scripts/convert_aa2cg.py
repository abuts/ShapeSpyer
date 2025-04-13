#!/usr/bin/env python3
import sys
import argparse
from pathlib import Path
from shapes.cgmap.coarse_grainer import CoarseGrainer
from shapes.cgmap.martini_converter import MartiniMapConverter


def main():
    """
    Main function to handle command-line arguments and execute coarse-graining.
    """
    parser = argparse.ArgumentParser(
        description="Coarse-grain a molecular system including water (optional), using either" 
                    "a .json mapping file or .map (+.itp) files."
    )
    parser.add_argument(
        "--inp",
        help="Path to the input structure file (*.gro|*.pdb or *.dcd)"
    )
    parser.add_argument(
        "--ref",
        help="Path to the reference structure file (*.gro|*.pdb) "
             "- necessary for AA->CG trajectory conversion"
    )
    parser.add_argument(
        "--out",
        help="Path to the output coarse-grained file (*.gro|*.pdb or *.dcd)",
    )
    parser.add_argument("--json", help="Path to the JSON mapping file")
    parser.add_argument("--map", help="Path to the .map file (requires --itp)")
    parser.add_argument("--itp", help="Path to the .itp file (requires --map)")
    parser.add_argument("--water", action="store_true", help="Enable CG conversion of water")
    parser.add_argument("--water_resname", default="TIP3", help="Water residue name")
    args = parser.parse_args()

    if not args.json and not args.map:
        sys.exit(f"\nPlease provide either .json file "
                 f"or .map file (and optionally .itp file) "
                 f"- use option '-h' for more details.\n")

    if args.json and (args.map or args.itp):
        raise Exception("ERROR: You cannot provide both .json file "
                        "and .map/.itp files.")

    if args.itp and not args.map:
        raise Exception("ERROR: You must provide .map file "
                        "to be able to use .itp file.")

    if args.map and not args.itp:
        print("WARNING: Only .map file provided, "
              "so bonds and angles will be omitted.")

    # Initialise CoarseGrainer
    cg = None
    if args.json:
        cg = CoarseGrainer(args.json)
    elif args.map:
        if args.itp:
            cg = CoarseGrainer(args.map, args.itp)
        else:
            cg = CoarseGrainer(args.map)
    if not cg:
        raise Exception("Failed to create CoarseGrainer object!")

    is_conf = ( Path(args.inp).suffix.lower() in ['.gro', '.pdb'] and
                Path(args.out).suffix.lower() in ['.gro', '.pdb'] )
    is_traj = ( Path(args.inp).suffix.lower() == '.dcd' and
                Path(args.out).suffix.lower() == '.dcd' )

    if is_conf:
        cg.coarse_grain_structure(args.inp, args.out)
    elif is_traj:
        if args.ref:
            if Path(args.ref).suffix.lower() in ['.gro', '.pdb']:
                cg.coarse_grain_trajectory(args.ref, args.inp, args.out, args.water_resname)
            else:
                raise Exception(f"Unsupported reference structure file name: "
                                f"{args.ref}!")
        else:
            raise Exception(f"Please provide reference structure file name!"
                            f"{args.ref}!")
    else:
        raise Exception("One cannot coarse-grain structure into trajectory, "
                        "nor vice versa!")

# end of main()

if __name__ == "__main__":
    main()
