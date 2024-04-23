#!/usr/bin/env python3
"""Usage:
    dlm-equilibrate.py [--in <solvate> --out <equil>]
                       (--lscale <lscale> | --water <water>)
                       [--equiltime <equiltime> | --equilstep <equilstep>]
                       [--dlmeso <dpd> --numcore <numcore> --restart]
                       [--plot --visual]

Prepares input files for DL_MESO_DPD equilibration run calculation - creating
CONTROL file for existing CONFIG and FIELD files (obtained after solvating
structure originally created using Shapespyer) - and runs DL_MESO_DPD
to allow structure to relax into a stable state before carrying out
a production run

Options:
    --in <solvate>          Folder with input/output files from previous 
                            solvation (CONFIG and FIELD files) 
                            [default: dlm-solvent]
    --out <equil>           Folder to launch DL_MESO_DPD equilibration run
                            [default: dlm-equil]
    --lscale <lscale>       DPD length scale for simulation given in nm to 
                            help determine other scales for simulation: use 
                            either this or water coarse-graining level (below)
    --water <water>         Coarse-graining level of water in use for DPD 
                            simulation (number of molecules per bead) to help 
                            determine other scales for simulation: use either 
                            this or DPD length scale (above)
    --equiltime <time>      Sets time for simulation equilibration to <time> 
                            nanoseconds (determines number of timesteps)
    --equilstep <steps>     Sets number of timesteps for simulation 
                            equilibration to <steps> [default: 25000]
    --dlmeso <dpd>          Location of pre-compiled DL_MESO_DPD executable
                            (dpd.exe): can use symbolic link, absolute or 
                            relative path (will resolve accordingly)
    --numcore <numcore>     Use <numcore> processor cores to run DL_MESO_DPD
                            [default: 1] (a value more than 1 requires 
                            DL_MESO_DPD to be compiled with MPI)
    --restart               Restarts previous equilibration simulation: 
                            renames any previous run's output files, adds 
                            restart instruction to CONTROL file and resumes 
                            calculation from where it left off
    --plot                  Plot time progressions of system potential 
                            energies, pressures and temperatures during 
                            simulation to files in output folder
    --visual                Convert endpoint of simulation as VTF file to open
                            using VMD and visualise equilibrated system

michael.seaton@stfc.ac.uk, 18/04/24
"""
from docopt import docopt
from pathlib import Path
from datetime import datetime
import dlmconfigread as dlmc
import dlmexportread as dlme
import dlmfieldread as dlmf
import dlmoutputread as dlmo
import os
import sys
import subprocess
import shutil
import psutil
import time
import math
import numpy as np
import matplotlib.pyplot as plt
from statistics import mode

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

    # check if meant to be restarting and if the required input and
    # restart files are available: if not, warn user and proceed
    # as though carrying out a new calculation

    restart = False
    if args["--restart"]:
        if not os.path.isdir(equil) or not os.path.isfile(equil+"/CONFIG") or not os.path.isfile(equil+"/FIELD") or not os.path.isfile(equil+"/CONTROL"):
            print("WARNING: No simulation run directory ({0:s}) or input files found!".format(equil))
            print("         Will continue as though running a new calculation")
        elif not os.path.isfile(equil+"/OUTPUT") or not os.path.isfile(equil+"/export") or not os.path.isfile(equil+"/REVIVE"):
            print("WARNING: Missing simulation run output files required for restart in directory ({0:s})!".format(equil))
            print("         Will continue as though running a new calculation")
        else:
        # get information about previous calculation from OUTPUT file
        # before renaming to avoid overwriting
            _, startrun, startstep, termstep, numstep, datanames, terminate = dlmo.read_prepare(equil+"/OUTPUT")
            rundata, _, _, _ = dlmo.read_run(equil+"/OUTPUT", startrun, terminate)
            if startrun<0 or len(rundata)<1:
                print("WARNING: Previously attempted simulation in directory {0:s} did not start!".format(equil))
                print("         Will continue as though running a new calculation")
            elif not terminate:
                laststep = int(rundata[-1][0])
                restart = True
                print("Restarting simulation previously terminated unexpectedly after timestep {0:d}".format(laststep))
                print("(assuming simulation will restart from timestep {0:d})".format((laststep//1000)*1000))
            else:
                restart = True
                print("Restarting simulation previously terminated expectedly at timestep {0:d}".format(termstep))
            if restart:
                renamed = False
                numrestart = 0
                while not renamed:
                    if not os.path.isfile(equil+"/OUTPUT.{0:03d}".format(numrestart)):
                        os.rename(equil+"/OUTPUT", equil+"/OUTPUT.{0:03d}".format(numrestart))
                        if os.path.isfile(equil+"/potentialenergy.pdf"):
                            os.rename(equil+"/potentialenergy.pdf", equil+"/potentialenergy.{0:03d}.pdf".format(numrestart))
                        if os.path.isfile(equil+"/pressure.pdf"):
                            os.rename(equil+"/pressure.pdf", equil+"/pressure.{0:03d}.pdf".format(numrestart))
                        if os.path.isfile(equil+"/temperature.pdf"):
                            os.rename(equil+"/temperature.pdf", equil+"/temperature.{0:03d}.pdf".format(numrestart))
                        break
                    else:
                        numrestart +=1
      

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
        numsteps = int(args["--equilstep"])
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

    # create CONTROL file for equilibration run
    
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
    if restart:
        sc += "restart\n"
    sc += "\nfinish\n"

    open(equil+"/CONTROL", "w").write(sc)
    print("Created simulation control file: {0:s}".format(equil+"/CONTROL"))
    
    # launch DL_MESO_DPD to carry out calculation

    print("\nRunning DL_MESO_DPD")
    print("-------------------\n")
    
    maxthreads = psutil.cpu_count()
    maxcores = psutil.cpu_count(logical=False)
    currentdir = os.getcwd()

    command = str(Path(args["--dlmeso"]).resolve()) if args["--dlmeso"] != None else None
    if command==None: 
        print("ERROR: No DL_MESO_DPD (dpd.exe) executable given - need to compile code first!")
        print("(Run DL_MESO_DPD in {0:s} directory to equilibrate system.)".format(currentdir+"/"+equil))
    elif not os.path.isfile(command):
        print("ERROR: No DL_MESO_DPD (dpd.exe) executable found at {0:s}}!".format(command))
        print("(Run DL_MESO_DPD in {0:s} directory to equilibrate system.)".format(currentdir+"/"+equil))
    else:
        print("DL_MESO_DPD executable provided: {0:s}".format(command))
        numcore = int(args["--numcore"])
        print("Number of cores requested = {0:d}, maximum number of cores (threads) available = {1:d} ({2:d})".format(numcore, maxcores, maxthreads))
        if numcore>maxthreads:
        # safe default to refuse to oversubscribe (run on more cores than available):
        # could be overridden with mpirun command-line options or system settings by
        # replacing the error message with a command, but DO SO AT YOUR OWN RISK!
            sys.exit("ERROR: Cannot run DL_MESO_DPD on more than the available number of cores/threads!")
        elif numcore>maxcores:
        # number of requested cores exceeds number of physical cores but not number of threads:
        # will attempt to hyperthread (use threads as cores) using Open-MPI command-line options
            rundlmeso = "mpirun -np {0:d} --use-hwthread-cpus ".format(numcore)+command
        elif numcore>1:
        # use MPI to launch calculation on multiple cores
            rundlmeso = "mpirun -np {0:d} ".format(numcore)+command
        else:
        # use command on its own to launch calculation on a single core 
        # (but possibly multiple threads if DL_MESO_DPD compiled with OpenMP)
            rundlmeso = command
        dlmesorun = subprocess.Popen(rundlmeso, shell=True, cwd=equil)
        if numcore==1:
            print("Running DL_MESO_DPD simulation on one core ... starting at {0:s}\n".format(datetime.now().strftime("%d/%m/%Y %H:%M:%S")))
        else:
            print("Running DL_MESO_DPD simulation on {0:d} cores ... starting at {1:s}\n".format(numcore, datetime.now().strftime("%d/%m/%Y %H:%M:%S")))
        terminate = False
        output_file = False
        names_avail = False
        stepnumber = -1
        pe_scale = float(numbeads)*escale*0.001             # converts potential energy per bead in DPD units to total potential energy in kJ/mol
        pressure_scale = escale/(lscale**3)*0.01/6.02214076 # converts pressure in DPD units to pressure in MPa
        temperature_scale = 298.15                          # converts temperature in DPD energy units (kT) to K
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
                if not names_avail:
                    _, startrun, _, _, numstep, terminate, datanames = dlmo.read_prepare(equil+"/OUTPUT")
                    names_avail = (len(datanames)>0)
                    if names_avail:
                        data_num = len(datanames)
                        pe_total_name = datanames.index('pe-total')
                        pressure_name = datanames.index('pressure')
                        temperature_name = datanames.index('temperature')
                else:
                    _, startrun, _, _, numstep, terminate, _ = dlmo.read_prepare(equil+"/OUTPUT")
                if terminate:
                    break
                if startrun>0:
                    rundata, _, _, _ = dlmo.read_run(equil+"/OUTPUT", startrun, terminate)
                    stepnumber = int(rundata[-1,0])
                    simtime = float(rundata[-1,1])
                    pe_total = float(rundata[-1,2+data_num+pe_total_name])*pe_scale # time-averaged potential energy in kJ/mol
                    pressure = float(rundata[-1,2+data_num+pressure_name])*pressure_scale # time-averaged pressure in MPa
                    temperature = float(rundata[-1,2+data_num+temperature_name])*temperature_scale # time-averaged temperature in K
                    print("Step {0:d}/{1:d} ({2:.3f} ns, {3:.1f}%), wall time {4:.3f}s, E={5:.2f} kJ/mol, P={6:.2f} MPa, T={7:.2f} K".format(stepnumber, numsteps, 0.001*tscale*tstep*float(stepnumber), 100.0*float(stepnumber)/float(numsteps), simtime, pe_total, pressure, temperature), end='\r')

        print("\n") # moves off line printing progress
        # write message depending on how much of the simulation
        # DL_MESO_DPD was able to complete
        if not terminate and stepnumber<numsteps:
            print("DL_MESO_DPD not started or prematurely closed down: check screen and {0:s} for more details".format(equil+"/OUTPUT"))
        elif stepnumber<numsteps:
            print("DL_MESO_DPD closed down early after {0:d} timesteps ({1:f} seconds at {2:s})".format(numsteps, simtime, datetime.now().strftime("%d/%m/%Y %H:%M:%S")))
            print("Will need to restart simulation to complete equilibration (use '--restart' option)")
        else:
            print("Finished DL_MESO_DPD simulation after {0:d} timesteps ({1:f} seconds at {2:s}):\n".format(numsteps, simtime, datetime.now().strftime("%d/%m/%Y %H:%M:%S")))

        # print out/plot/visualise information if any obtainable from OUTPUT file (and export file)
        if stepnumber>0:
            # work out time-averages, fluctuations (standard deviations), 
            # initial and final values for system potential energy, pressure and temperature
            rundata, averages, fluctuations, finaldatanames = dlmo.read_run(equil+"/OUTPUT", startrun, terminate)
            pe_total_av = float(averages[pe_total_name])
            pe_total_fl = float(fluctuations[pe_total_name])
            pe_total_init = float(rundata[0,2+pe_total_name])
            pe_total_final = float(rundata[-1,2+pe_total_name])
            print("Potential energy = {0:.2f} +/- {1:.2f} kJ/mol (initial value: {2:.2f} kJ/mol, final value: {3:.2f} kJ/mol)".format(pe_total_av*pe_scale, pe_total_fl*pe_scale, pe_total_init*pe_scale, pe_total_final*pe_scale))
            pressure_av = float(averages[pressure_name])
            pressure_fl = float(fluctuations[pressure_name])
            pressure_init = float(rundata[0,2+pressure_name])
            pressure_final = float(rundata[-1,2+pressure_name])
            print("Pressure = {0:.2f} +/- {1:.2f} MPa (initial value: {2:.2f} MPa, final value: {3:.2f} MPa)".format(pressure_av*pressure_scale, pressure_fl*pressure_scale, pressure_init*pressure_scale, pressure_final*pressure_scale))
            temperature_av = float(averages[temperature_name])
            temperature_fl = float(fluctuations[temperature_name])
            temperature_init = float(rundata[0,2+temperature_name])
            temperature_final = float(rundata[-1,2+temperature_name])
            print("Temperature = {0:.2f} +/- {1:.2f} K (initial value: {2:.2f} K, final value: {3:.2f} K)\n".format(temperature_av*temperature_scale, temperature_fl*temperature_scale, temperature_init*temperature_scale, temperature_final*temperature_scale))

            # if requested, plot time progressions of potential energy,
            # pressure and temperature as graphs in PDF files
            # (lines give rolling averages, dots give instantaneous values)
            if args["--plot"]:
                xtime = (rundata[:,0])*tscale*tstep*0.001                             # simulation times in ns
                ype = (rundata[:,2+pe_total_name])*pe_scale                           # potential energies in kJ/mol (instantaneous)
                ypeav = (rundata[:,2+data_num+pe_total_name])*pe_scale                # potential energies in kJ/mol (rolling average)
                ypress = (rundata[:,2+pressure_name])*pressure_scale                  # pressures in MPa (instantaneous)
                ypressav = (rundata[:,2+data_num+pressure_name])*pressure_scale       # pressures in MPa (rolling average)
                ytemp = (rundata[:,2+temperature_name])*temperature_scale             # temperatures in K (instantaneous)
                ytempav = (rundata[:,2+data_num+temperature_name])*temperature_scale  # temperatures in K (rolling average)
                plt.scatter(xtime, ype, marker='.', color='r', label='instantaneous')
                plt.plot(xtime, ypeav, color='b', label='rolling average')
                plt.xlabel("Time [ns]")
                plt.ylabel("Potential energy [kJ/mol]")
                plt.legend()
                plt.savefig(equil+'/potentialenergy.pdf')
                plt.close()
                print("Saved potential energy plot in {0:s}".format(equil+"/potentialenergy.pdf"))
                plt.scatter(xtime, ypress, marker='.', color='r', label='instantaneous')
                plt.plot(xtime, ypressav, color='b', label='rolling average')
                plt.xlabel("Time [ns]")
                plt.ylabel("Pressure [MPa]")
                plt.legend()
                plt.savefig(equil+'/pressure.pdf')
                plt.close()
                print("Saved pressure plot in {0:s}".format(equil+"/pressure.pdf"))
                plt.scatter(xtime, ytemp, marker='.', color='r', label='instantaneous')
                plt.plot(xtime, ytempav, color='b', label='rolling average')
                plt.axhline(y=temperature_scale, color='k', linestyle='--')
                plt.legend()
                plt.xlabel("Time [ns]")
                plt.ylabel("Temperature [K]")
                plt.savefig(equil+'/temperature.pdf')
                plt.close()
                print("Saved temperature plot in {0:s}\n".format(equil+"/temperature.pdf"))

            # if requested, take DL_MESO_DPD simulation restart configuration file
            # (export) and produce VTF file of system state (with filename based on timestep number)

            if args["--visual"] and os.path.isfile(equil+"/export"):
                bo, ri, rd, intsize, realsize, _, nsyst, nusyst = dlme.read_prepare(equil+"/export", False)
                _, _, dimx, dimy, dimz, _, _, _, particledata = dlme.read_configuration(equil+"/export", bo, ri, rd, intsize, realsize)
                _, speciesprop, moleculeprop, interactprop, _, _, _, _ = dlmf.read_field(equil+"/FIELD")
                # get hold of full bond table and molecule types 
                # based on information in FIELD file
                bonds = []
                molenum = [0] * nusyst
                nmoldef = len(moleculeprop)
                beadstart = nusyst 
                for k in range(nmoldef):
                    nmol = moleculeprop[k][1]
                    molnum = 0
                    numbead = len(moleculeprop[k][2])
                    molbond = moleculeprop[k][4]
                    numbonds = len(molbond)
                    molcon = moleculeprop[k][5]
                    numcons = len(molcon)
                    for j in range(nmol):
                        molnum += 1            
                        for i in range(numbonds):
                            bond1 = beadstart + molbond[i][1] - 1
                            bond2 = beadstart + molbond[i][2] - 1
                            bonds.append([bond1, bond2])
                        for i in range(numcons):
                            bond1 = beadstart + molcon[i][0] - 1
                            bond2 = beadstart + molcon[i][1] - 1
                        beadstart = beadstart + numbead
                        for i in range(numbead):
                            molenum.append(molnum)
                # find particle species radii based on interaction data
                radius = []
                numspe = len(speciesprop)
                for i in range(numspe):
                    namspe = speciesprop[i][0]
                    for j in range(len(interactprop)):
                        if interactprop[j][0] == namspe and interactprop[j][1] == namspe:
                            if interactprop[j][2] == 'lj' or interactprop[j][2] == 'wca' or interactprop[j][2] == 'dpd':
                                radius.append(interactprop[j][4])
                            elif interactprop[j][2] == 'gas' or interactprop[j][2]=='mdpd':
                                radius.append(interactprop[j][5])
                            elif interactprop[j][2] == 'mors' or interactprop[j][2] == 'brow': 
                                radius.append(interactprop[j][6])
                            elif interactprop[j][2] == 'ndpd':
                                bii = 0.5*((interactprop[j][5]+1.0)/interactprop[j][4])**(1.0/(interactprop[j][5]-1.0)) if interactprop[j][5]>1.0 else 0.0
                                bii = min(1.0-bii, 1.0) if bii<1.0 else 1.0
                                bii *= interactprop[j][6]
                                radius.append(bii) # value for nDPD will depend on values of n and b, but no more than cutoff distance
                            elif interactprop[j][2] == 'gmdp':
                                radius.append(interactprop[j][7])
                            elif interactprop[j][2] == 'tab':
                                radius.append(1.0) # not included in FIELD file, so assume usual value
                # now open VTF file with indication of equilibration time (so far)
                fw = open(equil+"/equilibrated-{0:d}ps.vtf".format(round(tscale*tstep*float(stepnumber))), "w")
                # work out most common bead species (not in molecules) and identify as default type before writing all other bead data: 
                # rescale radii into angstroms and masses into daltons/unified atomic mass units
                speclist = [x[1] for x in particledata]
                if nusyst > 0:
                    common_spec = mode(speclist[0:nusyst])
                else:
                    common_spec = mode(speclist[0:nsyst])
                fw.write('atom default    radius {0:10.6f} mass {1:10.6f} charge {2:10.6f} name {3:8s}\n'.format(radius[common_spec-1]*10.0*lscale, speciesprop[common_spec-1][1]*18.01528*water, speciesprop[common_spec-1][3], speciesprop[common_spec-1][0]))
                for i in range(nusyst):
                    if speclist[i]!=common_spec or i==nusyst-1:
                        spec = speclist[i] - 1
                        fw.write('atom {0:10d}    radius {1:10.6f} mass {2:10.6f} charge {3:10.6f} name {4:8s}\n'.format(i, radius[spec]*10.0*lscale, speciesprop[spec][1]*18.01528*water, speciesprop[spec][3], speciesprop[spec][0]))
                for i in range(nusyst, nsyst):
                    spec = particledata[i][1]-1
                    moletype = particledata[i][2]-1
                    fw.write('atom {0:10d}    radius {1:10.6f} mass {2:10.6f} charge {3:10.6f} name {4:8s} resid {5:d} resname {6:8s}\n'.format(i, radius[spec]*10.0*lscale, speciesprop[spec][1]*18.01528*water, speciesprop[spec][3], speciesprop[spec][0], molenum[i], moleculeprop[moletype][0]))
                # write bond tables to file (if available)
                if len(bonds)>0:
                    fw.write('\n')
                    for i in range(len(bonds)):
                        fw.write('bond {0:10d}:{1:10d}\n'.format(bonds[i][0], bonds[i][1]))
                # write box and particle data to file, rescaling sizes and positions into angstroms
                fw.write('\n')
                fw.write('timestep indexed\n')
                fw.write('pbc {0:12.6f} {1:12.6f} {2:12.6f} 90 90 90\n'.format(10.0*dimx*lscale, 10.0*dimy*lscale, 10.0*dimz*lscale))
                halfx = 0.5 * dimx
                halfy = 0.5 * dimy
                halfz = 0.5 * dimz
                for i in range(nsyst):
                    fw.write('{0:10d} {1:12.6f} {2:12.6f} {3:12.6f}\n'.format(i, 10.0*(particledata[i][3]+halfx)*lscale, 10.0*(particledata[i][4]+halfy)*lscale, 10.0*(particledata[i][5]+halfz)*lscale))
                # close VTF file
                fw.close()
                print("Written final snapshot to {0:s} (open in VMD to visualise)\n".format(equil+"/equilibrated-{0:d}ps.vtf".format(round(tscale*tstep*float(stepnumber)))))

            
            print("ALL DONE!\n")



        
        #os.chdir(currentdir)
