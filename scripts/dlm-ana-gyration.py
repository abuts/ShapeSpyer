#!/usr/bin/env python3
"""Usage:
    dlm-ana-gyration.py [--in <input>] [--out <output>] 
                        (--lscale <lscale> | --water <water>)
                        [--masses <masses>] [--plot <plot>]

Determines radii of gyration (overall and those around coordinate axes) for a 
molecular structure from DL_MESO_DPD results - either equilibration or 
production runs - after finding its centre-of-mass for all available 
configurations/trajectory frames

Options:
    --in <input>            Folder with output files from DL_MESO_DPD 
                            calculation - either a HISTORY file from a 
                            production run or an export and FIELD file from 
                            an equilibration run
                            [default: dlm-prod]
    --out <output>          Name of output file to write radii of gyration
                            and results of principal component analysis 
                            [default: gyrationpca.dat]
    --lscale <lscale>       DPD length scale for simulation given in nm to 
                            help determine other scales used in simulation: 
                            use either this or water coarse-graining level 
                            (below)
    --water <water>         Coarse-graining level of water in use for DPD 
                            simulation (number of molecules per bead) to help 
                            determine other scales: use either this or DPD 
                            length scale (above)
    --masses <masses>       Override masses for each bead species with values
                            in daltons (unified mass units) given as 
                            space-separated list in same order as original
                            simulation's FIELD file 
    --plot <plot>           Plot resulting principal component analysis results 
                            to PDF file <plot>.pdf (only use if name specified 
                            and more than one set of values available from a 
                            HISTORY file)

michael.seaton@stfc.ac.uk, 10/06/24
"""
from docopt import docopt
import dlmexportread as dlme
import dlmfieldread as dlmf
import dlmhistoryread as dlmh
import os
import sys
import math
import numpy as np
import matplotlib.pyplot as plt

if __name__ == '__main__':
    # first check command-line arguments, including folder names for 
    # equilibration and production run: some other options (e.g.
    # mass/length/time scales and configuration key) are hard-coded
    # here

    print("\nDL_MESO_DPD Radii of Gyration Analysis")
    print("======================================")
    print("\nCalculates radii of gyration from DL_MESO_DPD simulation results\n")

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
            # and initial system volume, then calculate initial particle density to help with scaling 
            # and put together lists of species names and masses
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
            # on species, molecules etc. and system volume then calculate initial particle density to help with scaling 
            # and put together lists of species names and masses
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
        for spec in range(len(speciesprop)):
            if len(masses)>spec and masses[spec]>0.0:
                speciesmass.append(masses[spec])
            else:
                speciesmass.append(speciesprop[spec][1]*mscale)
    else:
        for spec in range(len(speciesprop)):
            speciesmass.append(speciesprop[spec][1]*mscale)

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

    if dlmhistory:
        print("\nNumber of trajectory frames available = {0:d}".format(numframe))
        time, _, _, _, _, _, _, _ = dlmh.read_frame(input+"/HISTORY", ri, rd, numframe-1, framesize, headerpos, keytrj)
        print("Using all available frames for radii of gyration (over {0:f} ns)\n".format(0.001*time*tscale))
    else:
        time, _, _, _, _, _, _, _, _ = dlme.read_configuration(input+"/export", bo, ri, rd, intsize, realsize)
        print("\nSimulation restart state available (at {0:f} ns) for radius of gyration\n".format(0.001*time*tscale))

    # prepare output file with values

    so = '#         time           R_g         R_g,x         R_g,y         R_g,z\n'

    # HISTORY file option: run through all required trajectory frames

    if dlmhistory:

        # prepare lists with times and radii in preparation for plotting
        # (only to be used if option selected and only for HISTORY files)

        times = []
        rg_all = []
        rg_x = []
        rg_y = []
        rg_z = []

        # set up species for all beads
        beadspecies = [x[1] for x in particleprop]
        nspec = np.zeros(numspecies)
        for i in range(numspecies):
            nspec[i] = sum(x==i+1 for x in beadspecies)
        beadspecies = np.asarray(beadspecies)
        for frame in range(numframe):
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
            # find vectors for all particles in structure from its centre-of-mass
            # and use to find radii of gyration, including those around coordinate axes
            # (sums of squares of components orthogonal to each axis): note we have
            # already calculated the total mass of the structure)
            com = np.asarray([com_x, com_y, com_z])
            box_size = np.asarray([dimx, dimy, dimz])
            dxyz = np.array([(x[1:4]-com + 0.5*box_size)%box_size-box_size//2 for x in particledata[nusyst:nsyst]])
            mrx2 = mry2 = mrz2 = 0.0
            for part in range(nusyst,nsyst):
                mass_i = speciesmass[beadspecies[part]-1] 
                mrx2 += mass_i*dxyz[part-nusyst][0]*dxyz[part-nusyst][0]
                mry2 += mass_i*dxyz[part-nusyst][1]*dxyz[part-nusyst][1]  
                mrz2 += mass_i*dxyz[part-nusyst][2]*dxyz[part-nusyst][2]  
            rgyr = lscale * math.sqrt((mrx2 + mry2 + mrz2) / mass)
            rgx = lscale * math.sqrt((mry2 + mrz2) / mass)
            rgy = lscale * math.sqrt((mrx2 + mrz2) / mass)
            rgz = lscale * math.sqrt((mrx2 + mry2) / mass)
            # add values to output file, lists for plotting (if option in use)
            # and print to screen for current timestep
            so += '{0:14.7f}{1:14.7f}{2:14.7f}{3:14.7f}{4:14.7f}\n'.format(0.001*time*tscale, rgyr, rgx, rgy, rgz)
            times.append(0.001*time*tscale)
            rg_all.append(rgyr)
            rg_x.append(rgx)
            rg_y.append(rgy)
            rg_z.append(rgz)
            print("Time = {0:f} ns, r_g = {1:f} nm, r_g,x = {2:f} nm, r_g,y = {3:f} nm, r_g,z = {4:f} nm".format(0.001*time*tscale, rgyr, rgx, rgy, rgz))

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
        # find vectors for all particles in structure from its centre-of-mass
        # and use to find radii of gyration, including those around coordinate axes
        # (sums of squares of components orthogonal to each axis): note we have
        # already calculated the total mass of the structure)
        com = np.asarray([com_x, com_y, com_z])
        box_size = np.asarray([dimx, dimy, dimz])
        dxyz = np.array([(x[3:6]-com + 0.5*box_size)%box_size-box_size//2 for x in particledata[nusyst:nsyst]])
        mrx2 = mry2 = mrz2 = 0.0
        for part in range(nusyst,nsyst):
            mass_i = speciesmass[beadspecies[part]-1] 
            mrx2 += mass_i*dxyz[part-nusyst][0]*dxyz[part-nusyst][0]
            mry2 += mass_i*dxyz[part-nusyst][1]*dxyz[part-nusyst][1]  
            mrz2 += mass_i*dxyz[part-nusyst][2]*dxyz[part-nusyst][2]  
        rgyr = lscale * math.sqrt((mrx2 + mry2 + mrz2) / mass)
        rgx = lscale * math.sqrt((mry2 + mrz2) / mass)
        rgy = lscale * math.sqrt((mrx2 + mrz2) / mass)
        rgz = lscale * math.sqrt((mrx2 + mry2) / mass)
        print("Time = {0:f} ns, r_g = {1:f} nm, r_g,x = {2:f} nm, r_g,y = {3:f} nm, r_g,z = {4:f} nm".format(0.001*time*tscale, rgyr, rgx, rgy, rgz))

    # output resulting radii of gyration to tab-delimited file

    open(output,"w").write(so)
    print("\nRadii of gyration written to {0:s}".format(output))

    # optionally create PDF of radii of gyration plot

    if args["--plot"] != None and dlmhistory:
        plotname = args["--plot"]
        if (plotname[-4:]!='.pdf'):
            plotname += ".pdf"
        plt.plot(times[:], rg_all[:], '.-', label=r'$R_g$')
        plt.plot(times[:], rg_x[:], '.-', label=r'$R_{g,x}$')
        plt.plot(times[:], rg_y[:], '.-', label=r'$R_{g,y}$')
        plt.plot(times[:], rg_z[:], '.-', label=r'$R_{g,z}$')
        plt.xlabel(r'Time, $t$ / ns')
        plt.ylabel(r'Radius, $r (t)$ / nm')
        plt.legend()
        plt.savefig(plotname)
        plt.close()
        print("Radii of gyration plotted in {0:s}".format(plotname))

    print("ALL DONE!\n")

