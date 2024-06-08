#!/usr/bin/env python3
"""Usage:
    dlm-ana-mass-density.py [--in <input>] [--out <output>] 
                            (--lscale <lscale> | --water <water>)
                            [--averaged] [--frame <frame>] [--dr <dr>] 
                            [--rmax <rmax>] [--masses <masses>] [--plot <plot>]

Determines mass density profiles from DL_MESO_DPD results - either 
equilibration or production runs - by finding radial distribution functions
of species from centre-of-mass of molecular structure

Options:
    --in <input>            Folder with output files from DL_MESO_DPD 
                            calculation - either a HISTORY file from a 
                            production run or an export and FIELD file from 
                            an equilibration run 
                            [default: dlm-prod]
    --out <output>          Name of output file to write mass density profiles
                            [default: massdensity.dat]
    --lscale <lscale>       DPD length scale for simulation given in nm to 
                            help determine other scales used in simulation: 
                            use either this or water coarse-graining level 
                            (below)
    --water <water>         Coarse-graining level of water in use for DPD 
                            simulation (number of molecules per bead) to help 
                            determine other scales: use either this or DPD 
                            length scale (above)
    --averaged              Use all available frames from HISTORY file for 
                            mass density profile
    --frame <frame>         Use frame number <frame> from HISTORY file for 
                            mass density profile (default value of 0 sets it 
                            to final frame) [default: 0]
    --dr <dr>               Histogram bin size (distance spacing) in nm to 
                            use for density profile [default: 0.1]
    --rmax <rmax>           Maximum distance in nm to use for density profile
                            [default: 4.0]
    --masses <masses>       Override masses for each bead species with values
                            in daltons (unified mass units) given as 
                            space-separated list in same order as original
                            simulation's FIELD file 
    --plot <plot>           Plot resulting mass density profile to PDF file 
                            <plot>.pdf (only use if name specified)

michael.seaton@stfc.ac.uk, 07/06/24
"""
from docopt import docopt
from pathlib import Path
from tqdm import tqdm
import dlmexportread as dlme
import dlmfieldread as dlmf
import dlmhistoryread as dlmh
import os
import sys
import shutil
import psutil
import math
import numpy as np
import matplotlib.pyplot as plt
from statistics import mode

if __name__ == '__main__':
    # first check command-line arguments, including folder names for 
    # equilibration and production run: some other options (e.g.
    # mass/length/time scales and configuration key) are hard-coded
    # here

    print("\nDL_MESO_DPD Mass Density Analysis")
    print("=================================")
    print("\nCalculates mass density profile from DL_MESO_DPD simulation results\n")

    args = docopt(__doc__)
    input = args["--in"]
    output = args["--out"]

    # see what is actually available in input folder: 
    # first look for a HISTORY file, then if not available,
    # try looking for an export and a FIELD file (latter will
    # be needed to identify bead types)

    dlmhistory = False
    species = []
    speciesmass = []
    if os.path.isfile(input+"/HISTORY"):
        dlmhistory = True
        bo, ri, rd, intsize, longintsize, realsize, filesize, numframe, nsteplast = dlmh.read_prepare(input+"/HISTORY")
        if numframe<1:
            print("WARNING: HISTORY file in {0:s} does not include any trajectory data - will try export/FIELD file instead".format(input))
            dlmhistory = False
        else:
            # if we have found a valid HISTORY file, get hold of information on species, molecules etc.
            # and initial system volume (to find maximum possible distance from COM), 
            # then calculate initial particle density to help with scaling and put together 
            # list of species names and masses
            nsyst, nusyst, _, _, _, keytrj, _, speciesprop, moleculeprop, particleprop, _, framesize, headerpos = dlmh.read_header(input+"/HISTORY", bo, ri, rd, intsize, longintsize, realsize, numframe)
            _, dimx0, dimy0, dimz0, _, _, _, _ = dlmh.read_frame(input+"/HISTORY", ri, rd, 0, framesize, headerpos, keytrj)
            dr_max = math.sqrt(dimx0*dimx0+dimy0*dimy0+dimz0*dimz0)
            rho = float(nsyst) / (dimx0*dimy0*dimz0)
            for spec in range(len(speciesprop)):
                species.append(speciesprop[spec][0])
                #speciesmass.append(speciesprop[spec][1])

    if not dlmhistory and os.path.isfile(input+"/export"):
        if not os.path.isfile(input+"/FIELD"):
            sys.exit("ERROR: Cannot find a FIELD file to go with a DL_MESO_DPD export (restart) file in {0:s}".format(input))
        else:
            # if we have found a valid export file *and* a valid FIELD file, get hold of information
            # on species, molecules etc. and system volume (to find maximum possible distance from COM)
            # then calculate initial particle density to help with scaling and put together 
            # list of species names and masses
            bo, ri, rd, intsize, realsize, text, nsyst, nusyst = dlme.read_prepare(input+"/export", False)
            _, _, dimx0, dimy0, dimz0, _, _, _, _ = dlme.read_configuration(input+"/export", bo, ri, rd, intsize, realsize)
            _, speciesprop, moleculeprop, _, _, _, _, _ = dlmf.read_field(input+"/FIELD")
            dr_max = math.sqrt(dimx0*dimx0+dimy0*dimy0+dimz0*dimz0)
            rho = float(nsyst) / (dimx0*dimy0*dimz0)
            for spec in range(len(speciesprop)):
                species.append(speciesprop[spec][0])
                #speciesmass.append(speciesprop[spec][1])

    if len(species)==0:
        sys.exit("ERROR: Cannot find any DL_MESO_DPD simulation results in {0:s}".format(input))

    # using provided DPD lengthscale or number of water
    # molecules per bead, obtain other value and then
    # work out mass, energy and time units (assuming
    # system temperature is room temperature: 298.15 K)
    
    rhowater = 996.95 # density of liquid water at 298.15 K (in kg/m^3)
    escale = 8.31446261815324 * 298.15 # energy scale (in J/mol)
    
    # length scale given in nm (10^-9 m)
    
    if args["--lscale"] != None:
        lscale = float(args["--lscale"])
        water = lscale*lscale*lscale*6.02214076e-4*rhowater / (0.01801528*rho)
    else:
        water = float(args["--water"])
        lscale = 10.0*(rho * water * 0.1801528 / (6.02214076*rhowater))**(1.0/3.0)
    
    mscale = 18.01528 * water # mass scale in Daltons 
    tscale = math.sqrt(0.001*mscale/escale) * lscale * 1000.0 # time scale in ps (10^-12 s)

    # work out masses for all bead species, either from values given
    # in HISTORY/FIELD file or from user-supplied list

    if args["--masses"] != None:
        # parse list of masses in daltons, but substitute values from
        # HISTORY/FIELD file if any are missing
        masses = [float(x) for x in args["--masses"].split(',')]
        print(masses)
        for spec in range(len(speciesprop)):
            if len(masses)>spec and masses[spec]>0.0:
                speciesmass.append(masses[spec])
            else:
                speciesmass.append(speciesprop[spec][1]*mscale)
    else:
        for spec in range(len(speciesprop)):
            speciesmass.append(speciesprop[spec][1]*mscale)


    # work out number of histogram bins to prepare based on 
    # user-provided spacing and maximum possible distance from COM

    dr = float(args["--dr"])
    rmax = float(args["--rmax"])
    bins = math.ceil(rmax / dr)
    dr = rmax / bins

    # check if averaging values from trajectory file or just using single frame
    # (last one by default): no such option if restart file is in use

    averaged = args["--averaged"] and dlmhistory

    if averaged:
        first = 0
        last = numframe
    else:
        framenum = int(args["--frame"])
        if framenum == 0:
            framenum = numframe
        first = framenum-1
        last = framenum
 
    numbins = int(bins)
    numspecies = len(species)

    # print out results

    print("\nProperties determined from input files and user-supplied values")
    print("---------------------------------------------------------------\n")

    print("Number of molecules per water bead = {0:f}".format(water))
    print("DPD length scale = {0:f} nm".format(lscale))
    print("DPD energy scale (assuming temperature of 298.15 K) = {0:f} J/mol ({1:e} J)".format(escale, escale*1.0e-23/6.02214076))
    print("DPD mass scale (mass of one water bead) = {0:f} u ({1:f} kg/mol, {2:e} kg)".format(18.01528*water, 0.001*mscale, mscale*1.0e-26/6.02214076))
    print("DPD time scale = {0:f} ps".format(tscale))

    print("\nNumber of bead species = {0:d}".format(numspecies))
    print("Available bead species in simulation and masses: ")
    for spec in range(numspecies):
        print("{0:8s} {1:f} u".format(species[spec], speciesmass[spec]))

    print("\nGrid spacing for mass density profile = {0:f} nm".format(dr))
    print("Maximum possible distance available = {0:f} nm".format(rmax))
    print("Number of histogram bins = {0:d}".format(numbins))
    
    if dlmhistory:
        print("\nNumber of trajectory frames available = {0:d}".format(numframe))
        if averaged:
            time, _, _, _, _, _, _, _ = dlmh.read_frame(input+"/HISTORY", ri, rd, numframe-1, framesize, headerpos, keytrj)
            print("Using all available frames for mass density profile (over {0:f} ns)\n".format(0.001*time*tscale))
        elif framenum==numframe:
            time, _, _, _, _, _, _, _ = dlmh.read_frame(input+"/HISTORY", ri, rd, numframe-1, framesize, headerpos, keytrj)
            print("Using final available frame for mass density profile (after {0:f} ns)\n".format(0.001*time*tscale))
        else:
            time, _, _, _, _, _, _, _ = dlmh.read_frame(input+"/HISTORY", ri, rd, framenum-1, framesize, headerpos, keytrj)
            print("Using frame {0:d} for mass density profile (after {0:f} ns)\n".format(framenum, 0.001*time*tscale))
    else:
        time, _, _, _, _, _, _, _, _ = dlme.read_configuration(input+"/export", bo, ri, rd, intsize, realsize)
        print("\nSimulation restart state available (at {0:f} ns) for mass density profile\n".format(0.001*time*tscale))

    # set up data array to collect numbers of particles in histogram ranges
 
    rdf = np.zeros((numspecies, numbins+1))

    # HISTORY file option: run through all required trajectory frames

    if dlmhistory:

        # set up species for all beads
        beadspecies = [x[1] for x in particleprop]
        nspec = np.zeros(numspecies)
        for i in range(numspecies):
            nspec[i] = sum(x==i+1 for x in beadspecies)
        beadspecies = np.asarray(beadspecies)
        for frame in tqdm(range(first, last)):
            # get all available information from DL_MESO_DPD HISTORY frame
            time, dimx, dimy, dimz, shrdx, shrdy, shrdz, particledata = dlmh.read_frame(input+"/HISTORY", ri, rd, frame, framesize, headerpos, keytrj)
            # work through all particles that are in molecular structure
            # (with indices greater than nusyst) and find its centre-of-mass
            # taking the periodic boundary conditions into account
            xi_x = zeta_x = 0.0
            xi_y = zeta_y = 0.0
            xi_z = zeta_z = 0.0
            mass = 0.0
            for part in range(nusyst, nsyst):
                theta_x = (2.0*particledata[part][1]/dimx + 1.0) * np.pi
                theta_y = (2.0*particledata[part][2]/dimy + 1.0) * np.pi
                theta_z = (2.0*particledata[part][3]/dimz + 1.0) * np.pi
                mass_i = speciesmass[beadspecies[part]-1]
                xi_x += np.cos(theta_x) * mass_i
                zeta_x += np.sin(theta_x) * mass_i
                xi_y += np.cos(theta_y) * mass_i
                zeta_y += np.sin(theta_y) * mass_i
                xi_z += np.cos(theta_z) * mass_i
                zeta_z += np.sin(theta_z) * mass_i
                mass += mass_i
            omega_x = math.atan2(-zeta_x, -xi_x) + math.pi
            omega_y = math.atan2(-zeta_y, -xi_y) + math.pi
            omega_z = math.atan2(-zeta_z, -xi_z) + math.pi
            com_x = 0.5 * dimx * (omega_x / math.pi - 1.0)
            com_y = 0.5 * dimy * (omega_y / math.pi - 1.0)
            com_z = 0.5 * dimz * (omega_z / math.pi - 1.0)
            #print(com_x, com_y, com_z)
            # now run through all particles in the system, identify its
            # species, find its distance from the centre-of-mass
            # (taking periodic boundaries into account) and assign to
            # the required histogram bin
            com = np.asarray([com_x, com_y, com_z])
            box_size = np.asarray([dimx, dimy, dimz])
            for part in range(nsyst):
                dxyz = particledata[part][1:4] - com
                dxyz = (dxyz + 0.5*box_size)%box_size - box_size//2
                dr_i = lscale*np.sqrt(dxyz[0]*dxyz[0] + dxyz[1]*dxyz[1] + dxyz[2]*dxyz[2])
                spec = beadspecies[part]-1
                bin_i = min(int(dr_i/dr), numbins) # use additional bin for all distances above rmax
                rdf[spec][bin_i] += 1.0
        # if finding averaged profile, divide numbers of beads by number of frames
        if averaged:
            rdf = rdf / float(numframe)

    # export file option: run through simulation restart configuration

    else:
        # get hold of particle data and sort through species
        time, temp, dimx, dimy, dimz, shrdx, shrdy, shrdz, particledata = dlme.read_configuration(input+"/export", bo, ri, rd, intsize, realsize)
        beadspecies = [x[1] for x in particledata]
        nspec = np.zeros(numspecies)
        for i in range(numspecies):
            nspec[i] = sum(x==i+1 for x in beadspecies)
        beadspecies = np.asarray(beadspecies)
        # work through all particles that are in molecular structure
        # (with indices greater than nusyst) and find its centre-of-mass
        # taking the periodic boundary conditions into account
        xi_x = zeta_x = 0.0
        xi_y = zeta_y = 0.0
        xi_z = zeta_z = 0.0
        mass = 0.0
        for part in range(nusyst, nsyst):
            theta_x = (2.0*particledata[part][3]/dimx + 1.0) * np.pi
            theta_y = (2.0*particledata[part][4]/dimy + 1.0) * np.pi
            theta_z = (2.0*particledata[part][5]/dimz + 1.0) * np.pi
            mass_i = speciesmass[beadspecies[part]-1]
            xi_x += np.cos(theta_x) * mass_i
            zeta_x += np.sin(theta_x) * mass_i
            xi_y += np.cos(theta_y) * mass_i
            zeta_y += np.sin(theta_y) * mass_i
            xi_z += np.cos(theta_z) * mass_i
            zeta_z += np.sin(theta_z) * mass_i
            mass += mass_i
        omega_x = math.atan2(-zeta_x, -xi_x) + math.pi
        omega_y = math.atan2(-zeta_y, -xi_y) + math.pi
        omega_z = math.atan2(-zeta_z, -xi_z) + math.pi
        com_x = 0.5 * dimx * (omega_x / math.pi - 1.0)
        com_y = 0.5 * dimy * (omega_y / math.pi - 1.0)
        com_z = 0.5 * dimz * (omega_z / math.pi - 1.0)
        # now run through all particles in the system, identify its
        # species, find its distance from the centre-of-mass
        # (taking periodic boundaries into account) and assign to
        # the required histogram bin
        com = np.asarray([com_x, com_y, com_z])
        box_size = np.asarray([dimx, dimy, dimz])
        for part in range(nsyst):
            dxyz = particledata[part][3:6] - com
            dxyz = (dxyz + 0.5*box_size)%box_size - 0.5*box_size
            dr_i = lscale*np.sqrt(dxyz[0]*dxyz[0] + dxyz[1]*dxyz[1] + dxyz[2]*dxyz[2])
            spec = beadspecies[part]-1
            bin_i = min(int(dr_i/dr), numbins) # use additional bin for all distances above rmax
            rdf[spec][bin_i] += 1.0

    # convert numbers of beads in each histogram bin to densities,
    # taking masses of beads and volumes of spherical shells into account 

    binlims = np.linspace(0.0, rmax, numbins+2)
    r = binlims[:-1] + 0.5 * dr

    rdfall = np.zeros(numbins)

    for spec in range(numspecies):
        rdf[spec] = 0.01 * speciesmass[spec] * rdf[spec] / (4.0 * np.pi * dr * (r * r + dr * dr / 12.0) * 6.02214076)
        rdfall[0:numbins] += rdf[spec][0:numbins]

    # output resulting density profiles to tab-delimited file

    so = "#     position"
    for spec in range(numspecies):
        so += "      {:>8}".format(species[spec])
    so += "   all species\n"
    for i in range(numbins):
        so += "{0:14.7f}".format(r[i])
        for spec in range(numspecies):
            so +="{0:14.7f}".format(rdf[spec][i])
        so += "{0:14.7f}\n".format(rdfall[i])
    open(output,"w").write(so)
    print("\nDensity profiles written to {0:s}".format(output))

    # optionally create PDF of density profile plot

    if args["--plot"] != None:
        plotname = args["--plot"]
        if (plotname[-4:]!='.pdf'):
            plotname += ".pdf"
        for spec in range(numspecies):
            plt.plot(r[0:numbins], rdf[spec][0:numbins], '.-', label='{0:s}'.format(species[spec]))
        plt.plot(r[0:numbins], rdfall[0:numbins], '.-', label='all species')
        plt.xlabel(r'Distance from COM, $r$ / nm')
        plt.ylabel(r'Density of species, $\rho (r)$ / g cm$^{-3}$')
        plt.legend()
        plt.xlim(0.0, rmax)
        plt.savefig(plotname)
        plt.close()
        print("Density profiles plotted in {0:s}".format(plotname))

    print("ALL DONE!\n")

