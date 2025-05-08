#!/usr/bin/env python3
"""
The script calculates the number densities for every atom found in the input
topology file (.psf), by averaging over the input trajectory file (.dcd).

Usage:
  namd-bilayer-calculate-ndens.py -r <ref_file> -d <dcd_file> [-t <top_file>] [-b <z_bin_size>]
  namd-bilayer-calculate-ndens.py (-h | --help)

Options:
  -h --help                Show this help page
  -r <ref_file>            Reference configuration file (.gro/.pdb)
  -d <dcd_file>            Input trajectory file (.dcd)
  -t <top_file>            Input topology file (.psf)
  -b <z_bin_size>          The bin size along OZ axis (Angstrom)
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
from pathlib import Path

# from shapes.ioports.iogro import groFile
# from shapes.ioports.iopdb import pdbFile
from shapes.basics.globals import TINY
from shapes.stage.protovector import Vec3
from shapes.ioports.iotop import ITPTopology, PSFTopology
from shapes.ioports.iotraj import DCDTrajectory
from docopt import docopt

# AB: The following import only works upon installing Shapespyer:
# pip3 install $PATH_TO_shapespyer
from shapes.basics.functions import timing


class NumberDensityCalculator:
    """
    A class to calculate number densities for atoms along the z-axis of
    a simulation box. This class reads a DCD trajectory and topology file,
    and calculates the number of atoms per bin in the z-dimension,
    normalised by the volume of each slice.
    """
    
    def __init__(self,
                 ref_file: str = None,
                 dcd_file: str or DCDTrajectory = None,
                 top_file: str or PSFTopology or ITPTopology = None,
                 bin_size=0.5):
        """
        Initialise the number density calculator with the DCDReader object and
        the topology file.

        :param dcd_reader: A custom DCDReader object (from SB & AB 's DCDReader.py script) that loads and reads frames from a DCD trajectory.
        :param topology: A topology file containing atom and residue information.
        :param bin_size: Size of each bin in the z-direction (default 0.5 Angstroms).
        """
        # self.ref_config = None  # Reference file
        # if isinstance(ref_file, groFile):
        #     self.dcd_reader = ref_file
        # elif isinstance(ref_file, pdbFile):
        #     self.dcd_reader = ref_file
        # elif isinstance(ref_file, str):
        #     if ref_file.endswith('.gro'):
        #         self.ref_config = groFile(ref_file)
        #     elif ref_file.endswith('.pdb'):
        #         self.ref_config = pdbFile(ref_file)
        #     else:
        #         raise IOError(f"Unrecognised reference (GRO or PDB) file: {ref_file}")
        # else:
        #     raise IOError(f"Incorrect input for reference (GRO or PDB) file: {ref_file}")

        self.dcd_reader = None  # Trajectory file
        if isinstance(dcd_file, DCDTrajectory):
            self.dcd_reader = dcd_file
        elif isinstance(dcd_file, str):
            if not isinstance(ref_file, str):
                raise IOError(f"Incorrect input for reference (GRO or PDB) file: "
                              f"{dcd_file}")
            if dcd_file.endswith('.dcd'):
                self.dcd_reader = DCDTrajectory.from_file(dcd_file, ref_file, 'r')
        else:
            raise IOError(f"Unrecognised trajectory (DCD) file: {dcd_file}")

        self.ref_topology = None  # Topology file
        if isinstance(top_file, str):
            if top_file.endswith('.itp'):
                self.ref_topology = ITPTopology.from_file(top_file)
            elif top_file.endswith('.psf'):
                self.ref_topology = PSFTopology.from_file(top_file)
            else:
                raise IOError(f"Unrecognised topology (PSF or ITP) file: {top_file}")
        elif top_file:
            self.ref_topology = top_file
        # AB: top_file is optional
        # if self.ref_topology is None :
        #     raise IOError(f"Incorrect input for topology (PSF or ITP) file: {top_file}")

        self.bin_size = bin_size  # Size of each bin along z-axis for density calculations
        self.atom_residue_pairs = []  # List to store (residue_name, atom_name) pairs from the topology
        self.z_lengths = []  # List to store z-dimension lengths from each frame in the trajectory
        self.densities = {}  # Dictionary to store density data for each atom-residue pair
        self.atom_residue_pairs = None # self.get_atom_residue_pairs()
        #self.atom_residue_pairs = self.parse_topology_psf()  # Parse topology to get atom-residue pairs
        # self.calculate_number_densities()  # Calculate the number densities for the trajectory

    @timing
    def get_atom_residue_pairs(self):
        atom_residue_pairs = []
        if self.ref_topology:
            for atom in self.ref_topology.atoms:
                atom_residue_pairs.append((atom['residue']['name'], atom['name']))
            print(f"(Residue, Atom) pairs = {atom_residue_pairs} from topology.")
        else:
            for molset in self.dcd_reader._molsys.items:
                for atom in molset[0]:
                    atom_residue_pairs.append((molset[0].name, atom.name))
            print(f"(Residue, Atom) pairs = {atom_residue_pairs} from configiration.")
        return atom_residue_pairs

    @timing
    def parse_topology_psf(self):
        """
        Parse the topology file to extract atom-residue pairs.
        
        :return: A list of (residue_name, atom_name) tuples.
        """
        atom_residue_pairs = []
        with open(self.ref_topology, 'r') as f:
            in_atom_section = False  # Flag to indicate if the parser is in the atom section of the topology file
            for line in f:
                if "!NATOM" in line:
                    in_atom_section = True  # Start reading atom section
                    continue
                if "!NBOND" in line:
                    in_atom_section = False  # End reading atom section
                    break
                if in_atom_section:
                    fields = line.split()
                    if len(fields) > 4:  # Ensure that we are parsing valid lines
                        atom_name = fields[4]  # Atom name is in the 5th column
                        residue_name = fields[3]  # Residue name is in the 4th column
                        atom_residue_pairs.append((residue_name, atom_name))  # Append the atom-residue pair
        return atom_residue_pairs
    # end of parse_topology()

    @timing
    def calculate_number_densities(self):
        """
        Calculate the number densities of atoms along the z-axis for each frame in the DCD trajectory.
        This function bins atom positions in the z-dimension and normalises the counts by the volume of the bin slice.
        """
        max_z_length = 0  # Track the maximum z-length across all frames

        num_atoms = self.dcd_reader.number_of_atoms
        print(f"Number of species in dcd file = {len(self.dcd_reader.molsys.items)}")
        print(f"Number of atoms in dcd file = {num_atoms}")

        areas, zdims = zip(*[(frame.cell_params.a * frame.cell_params.b,
                              frame.cell_params.c) for frame in self.dcd_reader.frames])
        # Total number of bins based on z_max and bin_size
        z_max = max(zdims)
        num_bins = int(z_max / self.bin_size)
        if num_bins & 1:  # % 2 > 0:
            num_bins += 1
        self.bin_size = z_max / float(num_bins)

        self.z_lengths = zdims
        self.total_bins = num_bins
        print(f"Total number of bins = {num_bins}\n")

        self.atom_residue_pairs = self.get_atom_residue_pairs()

        z_mid = z_max * 0.5
        # is_box_shift = False
        # Iterate over each frame in the DCD trajectory
        # for frame in self.dcd_reader.frames:
        for ifrm, frame in enumerate(self.dcd_reader.frames):
            cbox = list(frame.cell_params.get_dimensions()) # [a, b, c]
            area = cbox[0] * cbox[1]
            zdim = cbox[2]
            binc = 1.0/(area * self.bin_size)

            # AB: When using frame.coordinates, might need to shift
            # the entire system into the positive 3D quadrant.
            # NOTE that for z-density calculation it is important
            # NOT TO reconstruct (unwrap) molecules, i.e. keep all atoms
            # in the primary box, so using frame.coordinates (not z_atom) below.
            # if ifrm == 0:
            #     coord_min = min(np.reshape(frame.coordinates, (frame.coordinates.size)))
            #     box_shift = Vec3()
            #     if coord_min < -TINY:
            #         box_shift = 0.5 * Vec3(*cbox)
            #         is_box_shift = True
            #         z_mid = z_max / 2.0
            #     print(f"Frame 0: z_mid = {z_mid} (is_box_shift = {is_box_shift})")
            # elif is_box_shift:
            #     box_shift = 0.5 * Vec3(*cbox)
            #     z_mid = z_max / 2.0

            # Create a zero-initialised density array for each atom-residue pair
            frame_densities = {pair: np.zeros(num_bins) for pair in self.atom_residue_pairs}
            resnames = set([ pair[0] for pair in self.atom_residue_pairs ])

            # AB: is_MolPBC=True puts whole molecules back into the primary cell
            # but adds a noticeable overhead!
            molsys = self.dcd_reader._update_molsys(frame) #, is_MolPBC=True)

            aidx = 0
            for molset in molsys.items:
                residue_name = molset[0].name
                if residue_name not in resnames:
                    continue
                for mol in molset:
                    for atom in mol:
                        # NOTE that self._molsys is always centered at the origin.
                        # AB: get Z-coordinate with a shift, so it is positive!
                        z_atom = atom.getRvec()[2] + z_mid

                        # AB: it's more tricky to deal with bare coordiantes!
                        # z_coord = frame.coordinates[aidx, 2] + z_mid

                        # AB: this only works if all coordinates are positive!
                        #bin = int(z_coord / self.bin_size)
                        bin = int(z_atom / self.bin_size)
                        if bin < num_bins:
                            frame_densities[(residue_name, atom.name)][bin] += binc
                        else:
                            print(f"Z-coord = {z_atom} >? {z_max} => bin = {bin}")
                        aidx += 1

            # AB: This adds noticeable overhead! So doing it in-place above...
            # Normalise the bin counts by the volume of the slice
            # for pair, density in frame_densities.items():
            #     for i in range(num_bins):
            #         volume_of_slice = area * self.bin_size  # Volume of each bin slice
            #         if volume_of_slice > 0:  # Avoid division by zero
            #             frame_densities[pair][i] /= volume_of_slice

            # Store the densities for this frame
            for pair, density in frame_densities.items():
                if pair not in self.densities:
                    self.densities[pair] = []  # Initialise if not present
                self.densities[pair].append(density)

        # AB: no need doing it this way
        # Determine the total number of bins based on the maximum zdim across all frames
        # self.total_bins = int(max_z_length / self.bin_size)
    # end of calculate_number_densities()

    @timing
    def save_results(self):
        """
        Save the averaged number densities for each atom-residue pair into separate files.
        The results are averaged across all frames and written to .dat files for each atom-residue pair.
        """
        # AB: this results in rescaling (down-scaling) of bin Z-values!
        # Average z-dimension length across all frames
        # average_z_length = np.mean(self.z_lengths)

        # AB: using max and mid Z dimensions of the cell
        # to avoid rescaling of bin Z values!
        z_max = max(self.z_lengths)
        z_mid = z_max * 0.5

        # Loop over all atom-residue pairs and save their densities
        for pair, densities_per_frame in self.densities.items():
            residue_name, atom_name = pair

            # AB: this loop is overcomplicated for the purpose...
            # TODO: refactor to simplify

            # AB: Is this necessary (after my amendments above)?
            # Interpolate each frame's density to match the maximum bin count (self.total_bins)
            densities_resampled = []
            for density in densities_per_frame:
                resampled_density = np.interp(
                    np.linspace(0, len(density), self.total_bins),
                    np.arange(len(density)),
                    density
                )
                densities_resampled.append(resampled_density)

            # Convert the resampled densities into a NumPy array (shape: num_frames x total_bins)
            densities_array = np.array(densities_resampled)

            # Average densities across frames for each bin
            average_density = np.mean(densities_array, axis=0)
            print(f"Average density len = {len(average_density)}")

            # AB: No need for this, if the coordinates used above were positive
            # shift = -(len(average_density) // 2) - 1
            # average_densities = np.roll(average_density, shift)

            # AB: this results in rescaling (down-scaling) of bin Z-values!
            # Generate z-values corresponding to the bin positions
            # z_values = np.linspace(0, average_z_length, len(average_density))
            # mid_z = average_z_length/2
            # z_values = [(i if i < mid_z else i - average_z_length) for i in z_values]

            z_values = np.linspace(-z_mid, z_mid, len(average_density))

            # Save the data to a file
            file_name = f"{atom_name}_{residue_name}.dat"
            with open(file_name, 'w') as f:
                z1 = None
                # for z, d in zip(z_values, average_densities):
                for z, d in zip(z_values, average_density):
                    if np.isnan(d):  # Replace NaN values with 0
                        d = 0.0
                    if z != z1: 
                       f.write(f"{z:.8f} {d:.8f}\n")
                       z1 = z
            print(f"Saved {file_name}")
    # end of save_results()

# end of class NumberDensityCalculator


@timing
def main():
    """
    Main function to parse command line arguments and run the number density calculation.
    """
    args = docopt(__doc__)  # Parse arguments using docopt

    bsize = 0.5
    if args['-b']:
        bsize = float(args['-b'])

    if bsize < 0.001:
        raise Exception(f"Bin size must be greater than 0.001 (A), got {bsize}")

    # Load the DCD trajectory
    # dcd_reader = DCDFile(args['-d'])

    ref_input = None
    ref_fname = args['-r']
    # if ref_fname:
    #     # if ref_fname.endswith('.gro'):
    #     #     ref_input = groFile(ref_fname)
    #     # elif ref_fname.endswith('.pdb'):
    #     #     ref_input = pdbFile(ref_fname)
    #     # else:
    #     #     raise IOError(f"Topology in either PSF or ITP format is expected "
    #     #                   f"(*.psf or *.itp), got '{ref_fname}'")
    # else:
    ref_fpath = Path(ref_fname)
    extension = ref_fpath.suffix.lower()
    if not ref_fname or extension not in ['.gro','.pdb']:
        raise IOError(f"Reference configuration file name is expected "
                  f"(*.gro or *.pdb), got '{ref_fname}'")

    dcd_input = None
    dcd_fname = args['-d']
    if dcd_fname:
        if not dcd_fname.endswith('.dcd'):
            raise IOError(f"Trajectory in DCD format is expected "
                          f"(*.dcd), got '{dcd_fname }'")
    else:
        raise IOError(f"Trajectory file name is expected "
                      f"(*.dcd), got '{dcd_fname}'")
    dcd_input = DCDTrajectory(dcd_fname, ref_fname, 'r')

    top_input = None
    top_fname = args['-t']
    if top_fname:
        if top_fname.endswith('.itp'):
            top_input = ITPTopology(top_fname)
        elif top_fname.endswith('.psf'):
            top_input = PSFTopology(top_fname)
        else:
            raise IOError(f"Topology in either PSF or ITP format is expected "
                          f"(*.psf or *.itp), got '{top_fname}'")
        print(f"Using topology from file: {top_fname} -> {top_input}")
        # Initialise the number density calculator
        calculator = NumberDensityCalculator(ref_fname, dcd_input,
                                             top_file=top_input, bin_size=bsize)
    else:
        print(f"No topology file specified!\n")
        # Initialise the number density calculator
        calculator = NumberDensityCalculator(ref_fname, dcd_input,
                                             bin_size=bsize)

    # calculate the densities
    calculator.calculate_number_densities()

    # Save the results to files
    calculator.save_results()

if __name__ == "__main__":
    main()

