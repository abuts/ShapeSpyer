#!/usr/bin/env python3

"""
.. module:: namd-bilayer-calculate-sld.py
       :platform: Linux - tested, Windows [WSL Ubuntu] - tested, MacOS - tested
       :synopsis: part of the NAMD workflow.

.. moduleauthor:: Dr Valeria Losasso <valeria.losasso[@]stfc.ac.uk

The script calculates the scattering length densities of lipid groups (PO4, choline etc), averaged over a DCD trajectory


Usage:
  namd-bilayer-calculate-sld.py


Required inputs:
  number densities data files derived from namd-bilayer-postprocessing.py


"""
# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#  Contrib: Dr Valeria Losasso (c) 2024          #
#           BSc Saul Beck (c) 2024               #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.7 (Beta)"

import numpy as np
from basics.mendeleyev import Chemistry

# Scattering lengths for each atom type
scattering_lengths = Chemistry.ecsl
# scattering_lengths = {
#     "C": 6.646,   # Values in fm for neutrons
#     "O": 5.803,
#     "P": 5.13,
#     "N": 9.36,
#     "H": -3.739,
#     "D": 6.671,
#     "S": 2.847
# }

# Define component composition in terms of atom types and their counts
component_composition = Chemistry.egrp
# component_composition = {
#     "PO4": {"P": 1, "O": 4},
#     "CH3": {"C": 1, "H": 3},
#     "alk": {"C": 1, "H": 2},
#     "gly": {"C": 3, "O": 1, "H": 5},
#     "water": {"O": 1, "H": 2},
#     "chol": {"C": 5, "H": 13, "N": 1},
#     "coo": {"C": 2, "O": 4}
#     # Add other components as needed
# }

# Function to calculate SLDs from number densities
def calculate_sld(density_files):
    z_bins = None
    sld_profiles = {}

    for component, file_path in density_files.items():
        # Load data: assumes two columns, z and density
        data = np.loadtxt(file_path)
        z_bins = data[:, 0] if z_bins is None else z_bins
        number_densities = data[:, 1]

        # Calculate SLD for each bin by summing over atomic contributions
        sld = np.zeros_like(number_densities)
        for atom, count in component_composition[component].items():
            sld += number_densities * count * scattering_lengths[atom]

        # Store the SLD profile for this component
        sld_profiles[component] = sld

    return z_bins, sld_profiles

# Read .dat files for each component
density_files = {component: f"{component.lower()}.dat" for component in component_composition.keys()}

# Calculate SLD profiles
z_bins, sld_profiles = calculate_sld(density_files)

# Write SLD profiles to individual .dat files
for component, sld in sld_profiles.items():
    output_file = f"{component.lower()}_sld.dat"
    np.savetxt(output_file, np.column_stack((z_bins, sld)))
    print(f"Saved SLD profile for {component} to {output_file}")

