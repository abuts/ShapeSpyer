#!/usr/bin/env python3

import sys
import re

def parse_trailing_floats(line, delimiter=None):
    """
    Splits the line and checks if any field (part) match strict floats
    or scientific notation floats. Must contain a decimal point.
    Returns a list of floats if successful, otherwise None.
    """
    # Matches optional sign, digits, decimal point, digits, 
    # followed by an optional scientific exponent like e-5, E+12, or e4
    # float_regex = re.compile(r'^[+-]?[0-9]+\.[0-9]+([eEdD][+-]?[0-9]+)?$')
    # float_regex = re.compile(r'^[+-]?\d+\.\d+(?:[eEdD][+-]?\d+)?$')

    float_regex = re.compile(r"""
        (?<![\w.])              # not preceded by word char or dot
        [+-]?                   # optional sign
        (?:
            (?:\d+\.\d*)        # 1. or 1.23
            |
            (?:\.\d+)           # .23
            # |
            # (?:\d+)             # 123 - only foating point numbers!
        )
        (?:[eE][+-]?\d+)?       # optional exponent
        (?![\w.])               # not followed by word char or dot
    """, 
    re.VERBOSE)

    # floats = [ float(m.group()) for m in float_regex.finditer(line) ]
    floats = [ float(fstr) for fstr in float_regex.findall(line) ]
    
    if len(floats) == 0: 
        floats = None
        print(f"Line: {line} ...")
        print(f"Found: {float_regex.findall(line)} ...")

    return floats


def compare_files(file1_path, file2_path, epsilon=0.001, delimiter=None, quiet=False):
    with open(file1_path, 'r') as f1, open(file2_path, 'r') as f2:
        lines1 = f1.readlines()
        lines2 = f2.readlines()

    num_lines1 = len(lines1)
    num_lines2 = len(lines2)
    max_lines = max(num_lines1, num_lines2)

    if num_lines1 > num_lines2:
        if not quiet:
            print(f"--- File {file1_path} is longer by {num_lines1 - num_lines2} lines: "
                f"{num_lines1} vs {num_lines2} ---")
    elif num_lines2 > num_lines1:
        if not quiet:
            print(f"--- File {file2_path} is longer by {num_lines2 - num_lines1} lines: "
                  f"{num_lines2} vs {num_lines1} ---")

    has_mismatch = False

    for i in range(max_lines):
        l1 = lines1[i] if i < num_lines1 else None
        l2 = lines2[i] if i < num_lines2 else None

        # Structural check for uneven line counts
        if l1 is None or l2 is None:
            has_mismatch = True
            break
            # print(f"--- Line {i+1} Mismatch (File ended early) ---")
            # if l1 is not None: print(f"< {l1.strip()}")
            # if l2 is not None: print(f"> {l2.strip()}")
            # print()
            # continue

        # Skip immediately if lines are identical strings
        if l1 == l2:
            continue

        # Attempt to parse target for floats
        floats1 = parse_trailing_floats(l1, delimiter)
        floats2 = parse_trailing_floats(l2, delimiter)

        # Fallback to text diff if floats are not found
        if floats1 is None or floats2 is None:
            has_mismatch = True
            if not quiet:
                print(f"--- Line {i+1} Text Diff {floats1} <-?-> {floats2} ---")
                print(f"< {l1.strip()}")
                print(f"> {l2.strip()}\n")
            continue

        ncols1 = len(floats1)
        ncols2 = len(floats2)

        if ncols1 != ncols2:
            has_mismatch = True
            if not quiet:
                print(f"--- Line {i+1} Float Count Mismatch ---")
                print(f"< {l1.strip()} (Parsed {ncols1} floats)")
                print(f"> {l2.strip()} (Parsed {ncols2} floats)\n")
            continue

        # Evaluate absolute differences against epsilon
        outside_tolerance = False
        diffs = []
        for val1, val2 in zip(floats1, floats2):
            diff = abs(val1 - val2)
            diffs.append(diff)
            if diff > epsilon*1.001:
                outside_tolerance = True

        # Print detailed numerical reports if differences breach epsilon
        if outside_tolerance:
            has_mismatch = True
            if not quiet:
                print(f"--- Line {i+1} : numerical diff exceeded {epsilon} ---")
                print(f"< {l1.strip()}")
                print(f"> {l2.strip()}")
                diff_str = ", ".join([f"Δ({idx})={d:.5e}" for idx, d in enumerate(diffs)])
                print(f"  Deltas: {diff_str}\n")

    if not has_mismatch:
        if not quiet:
            print(f"Files match (found floats within specified tolerance of {epsilon}).")
        sys.exit(0)
    else:
        print(f"Files differ (found floats outside the specified tolerance of {epsilon}).")
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(f"\nUsage: python {sys.argv[0]} [-q] file1.txt file2.txt [epsilon]\n")
        print(f"Compares two text files line by line, checking for numerical differences\n"
              f"in floats outside the specified tolerance defined by epsilon.\n")
        print("Default: epsilon=0.001")
        print("     -q: quiet mode (suppresses detailed output)\n")
        sys.exit(2)
    
    quiet_mode = sys.argv[1] == "-q"
    args = sys.argv[1:]
    if quiet_mode:
        args = sys.argv[2:]
    file1 = args[0]
    file2 = args[1]

    eps = float(args[2]) if len(args) > 2 else 0.001

    compare_files(file1, file2, epsilon=eps, delimiter=None, quiet=quiet_mode)
