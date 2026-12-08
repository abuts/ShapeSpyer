#!/usr/bin/env python3
"""

Prepare NAMD input files for minimisation, equilibration and production.

By default, generate the standard three-stage workflow:
    minimisation -> equilibration -> production

With --protein-equil, generate a four-stage workflow:
    minimisation -> equilibration 1 -> equilibration 2 -> production

In protein-aware mode, lipid phosphorus atoms and protein backbone atoms
are restrained during minimisation and equilibration 1. Protein backbone
restraints are released during equilibration 2, while lipid phosphorus
restraints remain active. Production runs without positional restraints.


Usage:
    namd-setup-equil
    namd-setup-equil (-h | --help)
    namd-setup-equil [--out_min <outfile1>] [--out_equil <outfile2>] [--out_prod <outfile3>] [--struct <structure>] [--temp <temperature>] [--steps_min <steps1>] [--steps_equil <steps2>] [--steps_prod <steps3>] [--protein-equil] [--out_equil2 <outfile4>] [--steps_equil2 <steps4>]

Options:
    -h --help                Show this screen.
    --out_min <outfile1>     Custom input file for minimisation [default: min.conf]
    --out_equil <outfile2>   Custom input file for equilibration stage 1 [default: equil.conf]
    --out_equil2 <outfile4>  Custom input file for equilibration stage 2 [default: equil2.conf]
    --out_prod <outfile3>    Custom input file for production [default: prod_1.conf]
    --struct <structure>     Input structure (root) [default: ionized]
    --temp <temperature>     Temperature for simulation (Kelvin) [default: 300]
    --steps_min <steps1>     Minimisation steps [default: 10000]
    --steps_equil <steps2>   Equilibration stage 1 steps [default: 1000000]
    --steps_equil2 <steps4>  Equilibration stage 2 steps [default: 1000000]
    --steps_prod <steps3>    Production steps [default: 10000000]
    --protein-equil          Enable protein-aware two-stage equilibration
                             (default: disabled; lipid-only workflow)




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


import os
import argparse
import shutil, fileinput

# AB: The following import only works upon installing Shapespyer:
# pip3 install $PATH_TO_shapespyer
from shapes.basics.functions import timing


def parse_args():
    parser = argparse.ArgumentParser(
        prog="namd-setup-equil",
        description=(
            "Prepare NAMD input files for minimisation, equilibration and production."
        ),
    )
    parser.add_argument("--out_min", dest="out_min", default="min.conf",
                        help="Custom input file for minimisation [default: min.conf]")
    parser.add_argument("--out_equil", dest="out_equil", default="equil.conf",
                        help="Custom input file for equilibration [default: equil.conf]")
    parser.add_argument("--out_prod", dest="out_prod", default="prod_1.conf",
                        help="Custom input file for production [default: prod_1.conf]")
    parser.add_argument("--struct", dest="struct", default="ionized",
                        help="Input structure (root) [default: ionized]")
    parser.add_argument("--temp", dest="temp", default="300",
                        help="Temperature for simulation (Kelvin) [default: 300]")
    parser.add_argument("--steps_min", dest="steps_min", default="10000",
                        help="Minimization steps [default: 10000]")
    parser.add_argument("--steps_equil", dest="steps_equil", default="1000000",
                        help="Equilibration steps [default: 1000000]")
    parser.add_argument("--steps_prod", dest="steps_prod", default="10000000",
                        help="Production steps [default: 10000000]")
    parser.add_argument(
        "--constant_area",
        dest="constant_area",
        choices=("yes", "no"),
        default=None,
        help=(
            "Override useConstantArea in generated NAMD files. "
            "By default, preserve the value in each template."
        ),
    )
    parser.add_argument(
        "--protein-equil",
        action="store_true",
        help="Enable two-stage equilibration with protein backbone restraints",
    )
    parser.add_argument(
        "--out_equil2",
        default="equil2.conf",
        help="Output file for second equilibration stage [default: equil2.conf]",
    )
    parser.add_argument(
        "--steps_equil2",
        default="1000000",
        help="Steps for second equilibration stage [default: 1000000]",
    )
    ns = parser.parse_args()
    return {
        "--out_min": ns.out_min,
        "--out_equil": ns.out_equil,
        "--out_prod": ns.out_prod,
        "--struct": ns.struct,
        "--temp": ns.temp,
        "--steps_min": ns.steps_min,
        "--steps_equil": ns.steps_equil,
        "--steps_prod": ns.steps_prod,
        "--constant_area": ns.constant_area,
        "--protein-equil": ns.protein_equil,
        "--out_equil2": ns.out_equil2,
        "--steps_equil2": ns.steps_equil2,
    }


def update_constant_area(line, constant_area):
    """Override a NAMD useConstantArea directive when requested."""
    if constant_area is not None and line.startswith("useConstantArea"):
        return f"useConstantArea       {constant_area}\n"
    return line


def find_file(filename, start_dir='.'):
    """
    Search for a file in the given directory and its subdirectories.

    Parameters
    ----------
    filename: str
        Name of the file to search for
    start_dir: str
        Directory to start the search from (default is current directory)

    Returns
    -------
        Full path to the file if found, None otherwise
    """

    # Check current directory
    if os.path.exists(os.path.join(start_dir, filename)):
        return os.path.join(start_dir, filename)
    
    # Walk through subdirectories
    for root, dirs, files in os.walk(start_dir):
        if filename in files:
            return os.path.join(root, filename)
    
    return None  # File not found

#@timing
def calculate_box(pdb):
    x = []
    y = []
    z = []
    with open (pdb, 'r') as f:
        for line in f:
            if 'TIP' in line:
                coord_x = line.split()[5]
                coord_y = line.split()[6]
                coord_z = line.split()[7]
                x.append(float(coord_x))
                y.append(float(coord_y))
                z.append(float(coord_z))
    cell_x = "{:4.1f}".format(max(x) - min(x))
    cell_y = "{:4.1f}".format(max(y) - min(y))
    cell_z = "{:4.1f}".format(max(z) - min(z))
    center_x = "{:.2f}".format(min(x) + float(cell_x)/2)
    center_y = "{:.2f}".format(min(y) + float(cell_y)/2)
    center_z = "{:.2f}".format(min(z) + float(cell_z)/2)
    return cell_x, cell_y, cell_z, center_x, center_y, center_z


@timing
def write_constraintfile(struc, include_protein=False, output=None):
    """Write a NAMD positional-restraint PDB using the B-factor column.

    Lipid phosphorus atoms are restrained in all modes.
    When include_protein=True, protein backbone atoms are also restrained.
    """
    pdb_file = struc + ".pdb"
    constr_file = output or struc + ".fix"

    backbone_atoms = {"N", "CA", "C", "O"}

    with open(pdb_file, "r") as source, open(constr_file, "w") as target:
        lipid_resnames = {
                    "POPC", "DPPC", "DSPC", "DOPC", "DLPC",
                    "DMPC", "POPE", "DOPE", "DPPE", "POPG",
                    "DPPG", "DSPG", "DOPG", "DLPG", "DMPG",
        }

        for line in source:
            if line.startswith(("ATOM  ", "HETATM")):
                atom_name = line[12:16].strip()
                segid = line[72:76].strip()


                resname = line[17:21].strip()

                restrain_lipid = (
                    resname in lipid_resnames
                    and atom_name == "P"
                    )

                restrain_protein = (
                    include_protein
                    and segid == "PROT"
                    and atom_name in backbone_atoms
                )

                force_constant = (
                    1.0 if restrain_lipid or restrain_protein else 0.0
                )

                line = (
                    line[:60]
                    + f"{force_constant:6.2f}"
                    + line[66:]
                )

            target.write(line)


def namd_relative_path(path, config_file):
    """Return a POSIX path relative to the directory containing a NAMD config."""
    config_dir = os.path.dirname(os.path.abspath(config_file))
    return os.path.relpath(os.path.abspath(path), start=config_dir).replace(os.sep, "/")


def main():

    args = parse_args()
    outfile1 = args["--out_min"]
    outfile2 = args["--out_equil"]
    outfile3 = args["--out_prod"]
    struct = args["--struct"]
    temp = args["--temp"]
    steps1 = args["--steps_min"]
    steps2 = args["--steps_equil"]
    steps3 = args["--steps_prod"]
    constant_area = args["--constant_area"]
    protein_equil = args["--protein-equil"]
    outfile4 = args["--out_equil2"]
    steps4 = args["--steps_equil2"]
    # Resolve input files and output prefixes relative to each NAMD config.
    structure_psf = struct + ".psf"
    structure_pdb = struct + ".pdb"
    lipid_fix = struct + ".fix"
    protein_fix = struct + "_lipid_protein.fix"
    # Force-field files are stored alongside the generated PSF.
    toppar_dir = os.path.join(os.path.dirname(struct), "toppar")

    if protein_equil:
        # Protein-aware workflow: outputs alongside their configuration files.
        min_prefix = os.path.join(os.path.dirname(outfile1), os.path.basename(struct) + "_min")
        equil_prefix = os.path.join(os.path.dirname(outfile2), os.path.basename(struct) + "_equil")
        prod_prefix = os.path.join(os.path.dirname(outfile3), os.path.basename(struct) + "_prod")
    else:
        # Original workflow: outputs alongside the input structure.
        min_prefix = struct + "_min"
        equil_prefix = struct + "_equil"
        prod_prefix = struct + "_prod"

    if protein_equil:
        equil2_prefix = os.path.join(
            os.path.dirname(outfile4),
            os.path.basename(struct) + "_equil2",
        )

    # Generalisation to make the script look into subdirectories in test routines
    template_min = 'min_template.conf'
    template_min = find_file(template_min)
    shutil.copy(template_min, outfile1)

    # Standard lipid-only restraint file
    write_constraintfile(struct)

    # Additional restraint file for protein-containing systems
    if protein_equil:
        write_constraintfile(
            struct,
            include_protein=True,
            output=struct + "_lipid_protein.fix",
        )


    template_equil = 'equil_template.conf'
    template_equil = find_file(template_equil)
    shutil.copy(template_equil, outfile2)

    template_prod = 'prod_template.conf'
    template_prod = find_file(template_prod)
    shutil.copy(template_prod, outfile3)

    # writing minimisation file
    for line in fileinput.input(outfile1, inplace=True):
        line = update_constant_area(line, constant_area)
        if line.startswith('structure'):
            structure = namd_relative_path(structure_psf, outfile1)
            print(line.split()[0], 11*" ", structure)
        elif line.startswith('coordinates'):
            coord = namd_relative_path(structure_pdb, outfile1)
            cell_x, cell_y, cell_z, center_x, center_y, center_z = calculate_box(structure_pdb)
            print(line.split()[0], 9*" ", coord)
        elif line.startswith('outputName'):
             outputName = namd_relative_path(min_prefix, outfile1)
             print(line.split()[0], 12*" ", outputName)  
        elif line.startswith('set'):
            coord = namd_relative_path(structure_pdb, outfile1)
            print(line.split()[0], line.split()[1], 5*" ", temp)
        elif line.startswith('cellBasisVector1'):
            print(line.split()[0], 4*" ", str(cell_x), " 0.    0." )
        elif line.startswith('cellBasisVector2'):
            print(line.split()[0], 4*" ", "0.   ", str(cell_y), " 0." )
        elif line.startswith('cellBasisVector3'):
            print(line.split()[0], 4*" ", "0.    0.   ", str(cell_z))
        elif line.startswith('cellOrigin'):
            print(line.split()[0], 10*" ", str(center_x), str(center_y), str(center_z))
        elif line.startswith('consref'):
            print(line.split()[0], 13*" ", coord)
        elif line.startswith('conskfile'):
            if protein_equil:
                conskfile = namd_relative_path(protein_fix, outfile1)
            else:
                conskfile = namd_relative_path(lipid_fix, outfile1)
            print(line.split()[0], 11*" ", conskfile)
        elif line.startswith('minimize'):
            print(line.split()[0], 12*" ", steps1)
        elif line.lstrip().startswith('parameters'):
            parameter_file = line.split()[1]
            if protein_equil:
                parameter_path = os.path.join(
                    toppar_dir, os.path.basename(parameter_file)
                )
                print(
                    'parameters',
                    namd_relative_path(parameter_path, outfile1)
                )
            else:
                print(line.rstrip('\n'))
        else:
            print(line.strip('\n'))

    # Writing equilibration stage 1
    for line in fileinput.input(outfile2, inplace=True):
        line = update_constant_area(line, constant_area)
        if line.startswith('structure'):
            print(line.split()[0], 11*" ",
                  namd_relative_path(structure_psf, outfile2))

        elif line.startswith('coordinates'):
            print(line.split()[0], 9*" ",
                  namd_relative_path(structure_pdb, outfile2))

        elif line.startswith('outputName'):
            print(line.split()[0], 11*" ",
                  namd_relative_path(equil_prefix, outfile2))

        elif line.startswith('set inputname'):
            print(line.split()[0], line.split()[1], 11*" ",
                  namd_relative_path(min_prefix, outfile2))

        elif line.startswith('bincoordinates'):
            print(line.split()[0], 11*" ",
                  namd_relative_path(min_prefix + ".coor", outfile2))

        elif line.startswith('binvelocities'):
            print(line.split()[0], 11*" ",
                  namd_relative_path(min_prefix + ".vel", outfile2))

        elif line.startswith('extendedSystem'):
            print(line.split()[0], 11*" ",
                  namd_relative_path(min_prefix + ".xsc", outfile2))

        elif line.startswith('set temp'):
            print(line.split()[0], line.split()[1], 5*" ", temp)

        elif line.startswith('consref'):
            print(line.split()[0], 13*" ",
                  namd_relative_path(structure_pdb, outfile2))

        elif line.startswith('conskfile'):
            restraint = protein_fix if protein_equil else lipid_fix
            print(line.split()[0], 11*" ",
                  namd_relative_path(restraint, outfile2))

        elif line.startswith('run'):
            print(line.split()[0], 12*" ", steps2)
        elif line.lstrip().startswith('parameters'):
            parameter_file = line.split()[1]
            if protein_equil:
                parameter_path = os.path.join(
                    toppar_dir, os.path.basename(parameter_file)
                )
                print(
                    'parameters',
                    namd_relative_path(parameter_path, outfile2)
                )
            else:
                print(line.rstrip('\n'))
        else:
            print(line.rstrip('\n'))

    # Writing equilibration stage 2 (protein-aware mode only)
    if protein_equil:
        shutil.copy(template_equil, outfile4)

        for line in fileinput.input(outfile4, inplace=True):
            line = update_constant_area(line, constant_area)
            if line.startswith('structure'):
                print(line.split()[0], 11 * " ",
                      namd_relative_path(structure_psf, outfile4))

            elif line.startswith('coordinates'):
                print(line.split()[0], 9 * " ",
                      namd_relative_path(structure_pdb, outfile4))

            elif line.startswith('outputName'):
                print(line.split()[0], 11 * " ",
                      namd_relative_path(equil2_prefix, outfile4))

            elif line.startswith('set inputname'):
                print(line.split()[0], line.split()[1], 11 * " ",
                      namd_relative_path(equil_prefix, outfile4))

            elif line.startswith('bincoordinates'):
                print(line.split()[0], 11 * " ",
                      namd_relative_path(equil_prefix + ".coor", outfile4))

            elif line.startswith('binvelocities'):
                print(line.split()[0], 11 * " ",
                      namd_relative_path(equil_prefix + ".vel", outfile4))

            elif line.startswith('extendedSystem'):
                print(line.split()[0], 11 * " ",
                      namd_relative_path(equil_prefix + ".xsc", outfile4))

            elif line.startswith('set temp'):
                print(line.split()[0], line.split()[1], 5 * " ", temp)

            elif line.startswith('consref'):
                print(line.split()[0], 13 * " ",
                      namd_relative_path(structure_pdb, outfile4))

            elif line.startswith('conskfile'):
                print(line.split()[0], 11 * " ",
                      namd_relative_path(lipid_fix, outfile4))
            elif line.startswith('run'):
                print(line.split()[0], 12 * " ", steps4)

            elif line.lstrip().startswith('parameters'):
                parameter_file = line.split()[1]
                parameter_path = os.path.join(
                    toppar_dir, os.path.basename(parameter_file)
                )
                print(
                    'parameters',
                    namd_relative_path(parameter_path, outfile4)
                )

            else:
                print(line.rstrip('\n'))


    # Writing production configuration
    previous_prefix = equil2_prefix if protein_equil else equil_prefix

    for line in fileinput.input(outfile3, inplace=True):
        line = update_constant_area(line, constant_area)
        if line.startswith('structure'):
            print(line.split()[0], 11 * " ",
                  namd_relative_path(structure_psf, outfile3))

        elif line.startswith('coordinates'):
            print(line.split()[0], 9 * " ",
                  namd_relative_path(structure_pdb, outfile3))

        elif line.startswith('outputName'):
            print(line.split()[0], 11 * " ",
                  namd_relative_path(prod_prefix, outfile3))

        elif line.startswith('set inputname'):
            print(line.split()[0], line.split()[1], 11 * " ",
                  namd_relative_path(previous_prefix, outfile3))

        elif line.startswith('bincoordinates'):
            print(line.split()[0], 11 * " ",
                  namd_relative_path(previous_prefix + ".coor", outfile3))

        elif line.startswith('binvelocities'):
            print(line.split()[0], 11 * " ",
                  namd_relative_path(previous_prefix + ".vel", outfile3))

        elif line.startswith('extendedSystem'):
            print(line.split()[0], 11 * " ",
                  namd_relative_path(previous_prefix + ".xsc", outfile3))

        elif line.startswith('set temp'):
            print(line.split()[0], line.split()[1], 5 * " ", temp)

        elif line.startswith('run'):
            print(line.split()[0], 12 * " ", steps3)
        elif line.lstrip().startswith('parameters'):
            parameter_file = line.split()[1]
            if protein_equil:
                parameter_path = os.path.join(
                    toppar_dir, os.path.basename(parameter_file)
                )
                print(
                    'parameters',
                    namd_relative_path(parameter_path, outfile3)
                )
            else:
                print(line.rstrip('\n'))
        else:
            print(line.rstrip('\n'))




if __name__ == "__main__":
    main()
