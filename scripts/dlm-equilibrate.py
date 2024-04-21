#!/usr/bin/env python3
"""Usage:
    dlm-equilibrate.py [--in <solvate> --out <equil>]
                       (--lscale <lscale> | --water <water>)
                       [--equiltime <equiltime>]
                       [--dlmeso <dpd> --numcore <numcore>]

Prepares input files for DL_MESO_DPD equilibration run calculation - creating
CONTROL file for existing CONFIG and FIELD files (obtained after solvating
structure originally created using Shapespyer) - and runs DL_MESO_DPD
to allow structure to relax into a stable state before carrying out
a production run

Options:
    --in <solvate>              Folder with input/output files from previous solvation
                                (CONFIG and FIELD files) [default: dlm-solvate]
    --out <equil>               Folder to launch DL_MESO_DPD equilibration run
                                [default: dlm-equil]
    --lscale <lscale>           DPD length scale for simulation given in nm to help
                                determine other scales for simulation: use either
                                this or water coarse-graining level
    --water <water>             Coarse-graining level of water in use for DPD simulation
                                (number of molecules per bead) to help determine other
                                scales for simulation: use either this or length scale
    --equiltime <equiltime>     Sets time for simulation equilibration to <equiltime>
                                ns: overrides default number of timesteps
    --dlmeso <dpd>              Location of pre-compiled DL_MESO_DPD executable
                                (dpd.exe)
    --numcore <numcore>         Use <numcore> processor cores to run DL_MESO_DPD
                                [default: 1] (a value more than 1 requires DL_MESO_DPD
                                to be compiled with MPI)

michael.seaton@stfc.ac.uk, 18/04/24
"""
from docopt import docopt
from tqdm import tqdm
import dlmconfigread as dlmc
import dlmfieldread as dlmf
import dlmoutputread as dlmo
import os
import sys
import subprocess
import shutil
import time
import math
import numpy as np

if __name__ == '__main__':
    # first check command-line arguments, including folder names for 
    # equilibration and production run: some other options (e.g.
    # mass/length/time scales and configuration key) are hard-coded
    # here

    print("\nDL_MESO_DPD System Equilibration")
    print("================================")
    print("\nEquilibrating a newly-created DPD simulation using DL_MESO\n")

    args = docopt(__doc__)
    solvate = args["--in"]
    equil = args["--out"]
    cin = solvate+"/CONFIG"
    fin = solvate+"/FIELD"

    # read bead species data from FIELD file to read in numbers of
    # beads, find maximum interaction cutoff distance and to check
    # if there are charges in the system: if so, need to add directive
    # to CONTROL file to include electrostatic interactions
    
    charged = False
    rcut = 0.0
    try:
        calcname, speciesprop, moleculeprop, interactprop, _, _, _, _ = dlmf.read_field(fin)
        numbeads = 0
        for i in range(len(speciesprop)):
            numbeads += speciesprop[i][3]
            if speciesprop[i][2]!=0.0:
                charged = True
        for i in range(len(moleculeprop)):
            numbeads += moleculeprop[i][1] * len(moleculeprop[i][2])
        for i in range(len(interactprop)):
            if interactprop[i][2] == 'lj':
                rcut = max(rcut, 2.5*interactprop[i][4])
            elif interactprop[i][2] == 'wca':
                rcut = max(rcut, interactprop[i][4]*2.0**(1.0/6.0))
            elif interactprop[i][2] == 'dpd':
                rcut = max(rcut, interactprop[i][4])
            elif interactprop[i][2] == 'gas' or interactprop[i][2] == 'mdpd':
                rcut = max(rcut, interactprop[i][5])
            elif interactprop[i][2][0:4] == 'mors' or interactprop[i][2][0:4] == 'brow' or interactprop[i][2][0:4] == 'ndpd':
                rcut = max(rcut, interactprop[i][6])
            elif interactprop[i][2][0:4] == 'gmdp' :
                rcut = max(rcut, interactprop[i][7])
    except FileNotFoundError:
        print("ERROR: Cannot open/find FIELD file")
    
    print("Found bead species, molecule and interaction data in file: {0:s}".format(fin))

    # now read in simulation box size from CONFIG file:
    # get hold of volume for density calculation and,
    # if electrostatics required, get Ewald convergence parameter
    # and maximum reciprocal space vector for SPME directive
    
    try:
        calcname, _, _, dimx, dimy, dimz, _ = dlmc.read_config(cin)
    except FileNotFoundError:
        print("ERROR: Cannot open/find CONFIG file")

    print("Found system configuration in file: {0:s}".format(cin))

    rho = float(numbeads) / (dimx*dimy*dimz)
    if charged:
        precision = 1.0e-4 # relative error in energy - set here to reasonable default value
        relec = 3.0        # electrostatic real-space cutoff distance - set here to reasonable default value
        alpha = math.sqrt(abs(math.log(precision*relec))) / relec
        tol = 1.0 / math.sqrt (precision + 0.25/(alpha * alpha))
        # five iterations enough to find reciprocal vector
        for i in range(5):
            tol1 = tol*tol + 4.0*alpha*alpha*math.log(tol*tol*precision)
            tol1 = 0.5*tol*tol1 / (tol*tol+4.0*alpha*alpha)
            tol = tol - tol1
        kmax1 = round(0.5+tol*dimx/math.pi)
        kmax2 = round(0.5+tol*dimy/math.pi)
        kmax3 = round(0.5+tol*dimz/math.pi)
        kmx = math.pi * max(float(kmax1)/dimx, float(kmax2)/dimy, float(kmax3)/dimz)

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
    
    mscale = 0.01801528 * water # mass scale in kg/mol
    tscale = math.sqrt(mscale/escale) * lscale * 1000.0 # time scale in ps (10^-12 s)

    # find permittivity parameter for degree of coarse-graining
    # (only used for systems with charges: based on water at 298.15K)
    
    permittivity = (1602.176634**2)*6.02214076/(8.8541878128*78.2*escale*lscale)
    
    # if user provides equilibration time, set number of timesteps
    # (if not, use default value)
    
    tstep = 0.01
    
    if args["--equiltime"] != None:
        equiltime = float(args["--equiltime"])
        numsteps = round(1000.0 * equiltime / (tscale * tstep))
    else:
        numsteps = 100000
        equiltime = 0.001 * float(numsteps) * tstep * tscale

    # print out results

    print("\nSimulation properties determined from FIELD and CONFIG files")
    print("------------------------------------------------------------\n")

    print("Maximum interaction cutoff distance = {0:f}".format(rcut))
    print("Total number of beads in simulation = {0:d}".format(numbeads))
    print("System volume (box size) = {0:f} ({1:f} by {2:f} by {3:f})".format(dimx*dimy*dimz, dimx, dimy, dimz))
    print("Mean particle density = {0:f}".format(rho))
    if charged:
        print("Electrostatic (Ewald real-space) cutoff distance = {0:f}".format(relec))
        print("Maximum relative error for electrostatic energy = {0:f}".format(precision))
        print("Ewald real-space damping parameter (alpha) = {0:f}".format(alpha))
        print("SPME maximum reciprocal space vector (k-max) = ({0:d},{1:d},{2:d})".format(kmax1, kmax2, kmax3))
        
    print("\nSimulation properties determined from user input")
    print("------------------------------------------------\n")

    print("Number of molecules per water bead = {0:f}".format(water))
    print("DPD length scale = {0:f} nm".format(lscale))
    print("DPD energy scale (assuming temperature of 298.15 K) = {0:f} J/mol ({1:e} J)".format(escale, escale*1.0e-23/6.02214076))
    print("DPD mass scale (mass of one water bead) = {0:f} u ({1:f} kg/mol, {2:e} kg)".format(18.01528*water, mscale, mscale*1.0e-23/6.02214076))
    print("DPD time scale = {0:f} ps".format(tscale))
    print("Equilibration time for DPD calculation = {0:f} ns ({1:d} timesteps)".format(equiltime, numsteps))
    
    # check for existence of production run directory:
    # create it if it does not exist and copy over FIELD
    # and CONFIG files
    
    os.makedirs(equil, exist_ok=True)
    shutil.copyfile(fin, equil+"/FIELD")
    shutil.copyfile(cin, equil+"/CONFIG")

    print("\nPreparing simulation input files")
    print("--------------------------------\n")
    print("Directory in which to run DL_MESO_DPD: {0:s}".format(equil))
    print("Copied FIELD file to {0:s}".format(equil+"/FIELD"))
    print("Copied CONFIG file to {0:s}".format(equil+"/CONFIG"))

    # create CONTROL file for production run
    
    sc = "{0:s}\n\n".format(calcname)
    sc += "temperature 1.0\n"
    sc += "cutoff {0:f}\n".format(rcut)
    if charged:
        sc += "electrostatic cutoff {0:f}\n".format(relec)
    sc += "timestep {0:f}\n".format(tstep)
    sc += "steps {0:d}\n".format(numsteps)
    sc += "stack size 100\n"
    sc += "print every 100\n"
    sc += "job time 3600.0\n"
    sc += "close time 20.0\n"
    sc += "ensemble nvt mdvv\n"
    if charged:
        sc += "spme {0:f} {1:d} {2:d} {3:d} 8\n".format(alpha, kmax1, kmax2, kmax3)
        sc += "permittivity constant {0:f}\n".format(permittivity)
        sc += "smear slater approx\n"
        sc += "smear beta 0.929 overlap\n"
    sc += "\nfinish\n"

    open(equil+"/CONTROL", "w").write(sc)
    print("Created simulation control file: {0:s}".format(equil+"/CONTROL"))
    
    # launch DL_MESO_DPD to carry out calculation

    print("\nRunning DL_MESO_DPD")
    print("-------------------\n")
    
    maxcores = os.cpu_count()
    currentdir = os.getcwd()
    #print(maxcores, currentdir)

    if args["--dlmeso"]==None or not os.path.isfile(args["--dlmeso"]):
        print("No DL_MESO_DPD (dpd.exe) executable given: need to compile code first!")
        print("(Run DL_MESO_DPD in {0:s} to equilibrate system.)".format(currentdir+"/"+equil))
    else:
        command = args["--dlmeso"]
        numcore = int(args["--numcore"])
        if numcore>maxcores:
        # safe default to refuse to oversubscribe (run on more cores than available):
        # can be overridden with mpirun command-line options or system settings by
        # changing the command below, but DO SO AT YOUR OWN RISK!
            sys.exit("ERROR: Cannot run DL_MESO_DPD on more than the available number of cores\n       {0:d} cores available, {1:d} cores requested".format(maxcores, numcore))
        elif numcore>1:
            rundlmeso = "mpirun -np {0:d} ".format(numcore)+command
        else:
            rundlmeso = command
        dlmesorun = subprocess.Popen(rundlmeso, shell=True, cwd=equil)
        print("Running DL_MESO_DPD simulation ...")
        is_running = True
        output_file = False
        # loop until DL_MESO_DPD calculation has come to an end
        while dlmesorun.poll() == None:
            # if the OUTPUT file has just appeared in directory,
            # note it has been found and find its modification time
            
            if not output_file and os.path.isfile(equil+"/OUTPUT"):
                output_file = True
                modtime = os.path.getmtime(equil+"/OUTPUT")
            # check if OUTPUT file has been modified: if so, read it
            # and if there are results, get hold of those and
            # print information about last reported timestep to screen
            elif output_file and modtime != os.path.getmtime(equil+"/OUTPUT"):
                modtime = os.path.getmtime(equil+"/OUTPUT")
                numlines, startrun, startstep, numstep, terminate, datanames = dlmo.read_prepare(equil+"/OUTPUT")
                if terminate:
                    break
                if startrun>0:
                    rundata, averages, fluctuations, datanames = dlmo.read_run(equil+"/OUTPUT", startrun, terminate)
                    stepnumber = int(rundata[-1][0])
                    simtime = float(rundata[-1][1])
                    print("Step {0:d} of {1:d} ({2:.3f} ns, {3:.2f}%)".format(stepnumber, numsteps, 0.001*tscale*tstep*float(stepnumber), 100.0*float(stepnumber)/float(numsteps)), end='\r')
                
        print("\n\nFinished DL_MESO_DPD simulation after {0:d} timesteps".format(numsteps))
        
        #os.chdir(currentdir)
