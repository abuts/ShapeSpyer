#!/usr/bin/env python3

import sys
import argparse

from shapes.cgmap.coarse_grainer import CoarseGrainer


def main():
    """
    Main function to handle command-line arguments and execute coarse-graining.
    """
    parser = argparse.ArgumentParser(
        description="Coarse-grain a molecular system using either a JSON mapping file or .map/.itp files."
    )
    parser.add_argument(
        "input_file", help="Path to the input structure file (e.g., .gro or .pdb)"
    )
    parser.add_argument(
        "output_file",
        help="Path to the output coarse-grained file (e.g., .gro or .pdb)",
    )
    parser.add_argument("--json", help="Path to the JSON mapping file")
    parser.add_argument("--map", help="Path to the .map file (requires --itp)")
    parser.add_argument("--itp", help="Path to the .itp file (requires --map)")
    args = parser.parse_args()

    #if not args.json and not (args.map and args.itp):
    if not args.json and not args.map:
        sys.exit(f"ERROR: You must provide either .json file "
                 f"or .map file (and optionally .itp file).")

    if args.json and (args.map or args.itp):
        sys.exit("ERROR: You cannot provide both .json file "
                 "and .map/.itp files.")

    if args.map and not args.itp:
        print("WARNING: Only .map file provided, "
              "so bonds and angles will be omitted.")
        # print("ERROR: You must provide both .map and .itp files.")
        # sys.exit(1)

    if args.itp and not args.map:
        sys.exit("ERROR: You must provide .map file "
                 "to be able to use .itp file.")

    cg = None
    if args.json:
        cg = CoarseGrainer(args.json)
    elif args.map:
        if args.itp:
            cg = CoarseGrainer(args.map, args.itp)
        else:
            cg = CoarseGrainer(args.map)
    else:
        sys.exit("\nFailed to create CoarseGrainer - FULL STOP!")
    if not cg:
        sys.exit("\nFailed to create CoarseGrainer - FULL STOP!")

    # Process the system using the mapping file
    if cg_molsys := cg.make_cg_system(args.input_file, args.output_file):
        print(f"\nSuccessfully processed {len(cg_molsys.items)} molecules")
    else:
        print("\nFailed to process molecules - FULL STOP!")

# end of main()

if __name__ == "__main__":
    main()
