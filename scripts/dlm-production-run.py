#!/usr/bin/env python3
"""Usage:
    dlm-production-run.py [--in <equil> --out <prod> --swapbit]

Prepares input files for DL_MESO_DPD production run calculation (converting
export file from equilibration run to CONFIG file, preparing CONTROL and FIELD
files) and 

Converts a frame from DL_MESO_DPD HISTORY file into DL_MESO_DPD/DL_POLY CONFIG 
format to initialise new calculation

Options:
    --in <equil>        Folder with input/output files from previous equilibration calculation
                        (export and FIELD files) [default: dlm-equil]
    --out <prod>        Folder to launch DL_MESO_DPD production run [default: dlm-prod]

michael.seaton@stfc.ac.uk, 15/12/23
"""
from docopt import docopt
from tqdm import tqdm
import dlmexportread as dlm
import dlmfieldread as dlmfield
import os
import sys
import shutil
import numpy as np

def config_write(fw, text, levcfg, dimx, dimy, dimz, particledata, speciesprop, lscale, vscale, fscale):

    # writes particle data to DL_MESO_DPD/DL_POLY CONFIG file (assuming it is already open)
    
    nbeads = len(particledata)
    
    # start with simulation title at top of file

    fw.write(text[:80]+"\n")

    # write CONFIG data key, boundary condition key (not used by DL_MESO_DPD) 
    # and total number of particles (also not directly used by DL_MESO_DPD)

    fw.write('{0:10d} {1:10d} {2:10d}\n'.format(levcfg, 2, nbeads))

    # write simulation box size (rescaling with lengthscale if required)
    
    fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(dimx*lscale, 0.0, 0.0))
    fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(0.0, dimy*lscale, 0.0))
    fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(0.0, 0.0, dimz*lscale))

    # run through particles and write record for each to file, including
    # species name and global index for each particle

    for i in range(nbeads):
        glob = particledata[i][0]
        spec = particledata[i][1] - 1
        name = speciesprop[spec][0]
        fw.write('{0:8s}{1:10d}\n'.format(name, glob))
        fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(particledata[i][3]*lscale, particledata[i][4]*lscale, particledata[i][5]*lscale))
        if(levcfg>0):
            fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(particledata[i][6]*vscale, particledata[i][7]*vscale, particledata[i][8]*vscale))
        if(levcfg>1):
            fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(particledata[i][9]*fscale, particledata[i][10]*fscale, particledata[i][11]*fscale))



if __name__ == '__main__':
    # first check command-line arguments, including folder names for 
    # equilibration and production run: some other options (e.g.
    # mass/length/time scales and configuration key) are hard-coded
    # here

    args = docopt(__doc__)
    equil = args["--in"]
    prod = args["--out"]
    mscale = 1.0
    lscale = 1.0
    tscale = 1.0
    levcfg = 2
    swapbit = False
    expin = equil+"/export"
    field = equil+"/FIELD"
    conout = prod+"/CONFIG"

    # check for existence of production run directory: create it if it does not exist
    
    os.makedirs(prod, exist_ok=True)

    # read very beginning of DL_MESO_DPD export file to determine endianness,
    # sizes of number types, name of simulation and numbers of particles
    
    bo, ri, rd, intsize, realsize, text, nsyst, nusyst = dlm.read_prepare(expin, swapbit)

    # get scaling factors for velocities and forces from those for lengths, times and masses

    vscale = lscale / tscale
    fscale = mscale * vscale / tscale

    # open CONFIG file
    
    fw = open(conout, "w")

    # get all available information from DL_MESO_DPD export file
    time, temp, dimx, dimy, dimz, shrdx, shrdy, shrdz, particledata = dlm.read_configuration(expin, bo, ri, rd, intsize, realsize)

    # find number of unique particle species among data from export file

    numspe = len(np.unique(particledata[:][1]))

    # try to read in FIELD file to obtain species information 
    # (specifically names) 

    if(os.path.isfile(field)):
        calcname, speciesprop, moleculeprop, interactprop, surfaceprop, thermprop, frozenprop, externprop = dlmfield.read_field(field)
    else:
        sys.exit("ERROR: Cannot find "+field+" with species/interaction data")

    # write data to CONFIG file
    config_write(fw, text, levcfg, dimx, dimy, dimz, particledata, speciesprop, lscale, vscale, fscale)

    # close CONFIG file
    fw.close()

    # copy over FIELD file into production run directory
    shutil.copyfile(field, prod)

    # create CONTROL file for production run

    # launch DL_MESO_DPD to carry out calculation
