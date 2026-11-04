#!/usr/bin/env python3
"""Compare PSF molecular topology independently of formatting."""

import sys
from collections import Counter
from pathlib import Path

SECTIONS = {
    "!NBOND": 2,
    "!NTHETA": 3,
    "!NPHI": 4,
    "!NIMPHI": 4,
    "!NCRTERM": 8,
}


def parse_psf(path):
    lines = Path(path).read_text().splitlines()
    atoms = []
    interactions = {name: Counter() for name in SECTIONS}

    for i, line in enumerate(lines):
        fields = line.split()
        if len(fields) < 2:
            continue

        section = fields[1]

        if section == "!NATOM":
            count = int(fields[0])
            for record in lines[i + 1:i + 1 + count]:
                columns = record.split()
                if len(columns) == 7:
                    columns = [columns[0], ""] + columns[1:]

                atoms.append((
                    *columns[2:6],
                    float(columns[6]),
                    float(columns[7]),
                ))

        elif section in SECTIONS:
            count = int(fields[0])
            width = SECTIONS[section]
            values = []

            for record in lines[i + 1:]:
                if len(values) >= count * width:
                    break
                values.extend(int(x) for x in record.split())

            if len(values) != count * width:
                raise ValueError(f"Invalid {section} section in {path}")

            for j in range(0, len(values), width):
                interaction = tuple(values[j:j + width])
                interactions[section][interaction] += 1

    return atoms, interactions


def main():
    reference, generated = sys.argv[1:3]

    try:
        old_atoms, old_interactions = parse_psf(reference)
        new_atoms, new_interactions = parse_psf(generated)
    except (OSError, ValueError, IndexError) as exc:
        print(f"PSF parsing failed: {exc}", file=sys.stderr)
        return 1

    if old_atoms != new_atoms:
        print("PSF atom identities or parameters differ")
        return 1

    for section in SECTIONS:
        if old_interactions[section] != new_interactions[section]:
            print(f"PSF topology differs in {section}")
            return 1

    print("PSF molecular topology matches reference")
    return 0


if __name__ == "__main__":
    sys.exit(main())
