#!/usr/bin/env python3
"""Usage:
    dlm-visualise-dcd.py [--in <histin>] [--out <out>] [--mscale <mscale>] 
                         [--lscale <lscale>] [--water <water>] 
                         [--first <first>] [--last <last>] [--step <step>]

Converts DL_MESO_DPD HISTORY file into AMBER-style DCD and protein structure
(PSF) files

Options:
    --in <histin>       Name of DL_MESO_DPD-format HISTORY file to read in and
                        convert [default: HISTORY]
    --out <out>         Starting name of DCD and PSF files to write  
                        [default: traject]
    --mscale <mscale>   DPD mass scale in daltons or unified atomic mass units 
                        [default: 1.0]
    --lscale <lscale>   DPD length scale in nm (default value equal to 
                        1 Angstrom) [default: 0.1]
    --water <water>     Get DPD mass and length scales from coarse-graining 
                        level of <water> molecules per water bead: use instead 
                        of mscale and lscale options
    --first <first>     Starting DL_MESO_DPD HISTORY file frame number for 
                        inclusion in DCD file [default: 1]
    --last <last>       Finishing DL_MESO_DPD HISTORY file frame number for 
                        inclusion in DCD file (value of 0 here will use last 
                        available frame) [default: 0]
    --step <step>       Incrementing number of frames in DL_MESO_DPD HISTORY 
                        between frames in DCD file [default: 1]

michael.seaton@stfc.ac.uk, 25/06/24
"""
from docopt import docopt
from tqdm import tqdm
import dlmhistoryread as dlm
import numpy as np
from statistics import mode
import sys
import struct
import math
import os
import sys

def fort_write_bin(fout, data, format_string, byte_order):

    # write data to binary file as a Fortran-style record (assuming file is already open):
    # based on equivalent fort_write_bin function in dlp2dcd.py3
    
    # prepare format string (replacing commas with spaces) and find size in bytes
    
    format_string = format_string.replace(',',' ')
    recl = int(struct.calcsize(format_string))

    # prepare binary writers based on endianness (byte order)
    
    if(byte_order == 'little'):
        fmt0 = '<'
        ifmt = '<i'
    else:
        fmt0 = '>'
        ifmt = '>i'

    # prepare to write a bytes object of required size (determined from format string)
    
    fout.write(struct.pack(ifmt,recl))

    i = 0
    fmt = fmt0
    for char in format_string:
        if char == ' ' :
            if len(fmt) > 1 :
                if hasattr(data,"__len__") : # array-like
                    if hasattr(data[i],"__iter__") : # an actual list or array
                        fout.write(struct.pack(fmt,*data[i]))
                    else : # a scalar or a string
                        fout.write(struct.pack(fmt,data[i]))
                else : # a scalar
                    fout.write(struct.pack(fmt,data))

                i += 1
            fmt = fmt0
        else :
            fmt += char

    fout.write(struct.pack(ifmt,recl))


def dcd_write_header(fout, nsyst, rec1, rec2, byte_order):

    # write two-record header for binary DCD file (assuming file is already open):
    # based on equivalent dcd_write_header function in dlp2dcd.py3
    
    # write record 1 with numbers of frames, first frame timestep number, frequency of
    # saving frames, total number of timesteps, timestep size, presence of crystal information
    # and CHARMM version number
    
    fort_write_bin(fout, rec1,'4B 9i f 10i ', byte_order)

    # prepare formatting for record 2 (based on its length) and write to file
    
    fmt='i '
    for i in range(rec2[0]):
        fmt +='80B '
        
    fort_write_bin(fout, rec2, fmt, byte_order)

    # write total number of particles to file
    
    fort_write_bin(fout, nsyst, 'i ', byte_order)


def dcd_write_frame(fout, nsyst, cell, xyz, byte_order):

    # write trajectory frame to binary DCD file (assuming file is already open):
    # based on equivalent dcd_write_frame function in dlp2dcd.py3
    
    # write simulation cell data for current trajectory frame
    
    fort_write_bin(fout,tuple([cell,]),'6d ',byte_order)

    # prepare formatting for writing particle positions
    ffmt = '{0:d}f '.format(nsyst)
    
    # write particle positions to file: x-components, y-components, z-components
    
    fort_write_bin(fout, tuple([xyz[0],]), ffmt, byte_order)
    fort_write_bin(fout, tuple([xyz[1],]), ffmt, byte_order)
    fort_write_bin(fout, tuple([xyz[2],]), ffmt, byte_order)


if __name__ == '__main__':
    # first check command-line arguments

    args = docopt(__doc__)
    histin = args["--in"]
    out = args["--out"]
    first = int(args["--first"])
    last = int(args["--last"])
    step = int(args["--step"])
    
    # read very beginning of DL_MESO_DPD HISTORY file to determine endianness,
    # sizes of number types, filesize, number of frames and last timestep number
    
    bo, ri, rd, intsize, longintsize, realsize, filesize, numframe, nsteplast = dlm.read_prepare(histin)

    # if not specified last frame to use in command-line argument or value for
    # first and/or last frames are too small/large, reset to defaults:
    # also work out how many frames are going into DCD file

    if numframe<1:
        sys.exit("No trajectory data available in "+histin+" file to write to DCD/PSF files")

    if first>numframe:
        first = numframe

    first = first - 1

    if last==0 or last<first:
        last = numframe

    numframes = (last - first - 1) // step + 1

    # get information from DL_MESO_DPD HISTORY file header, including species,
    # molecule, particle and bond data
    
    nsyst, nusyst, timefirst, timelast, text, keytrj, surfaceprop, speciesprop, moleculeprop, particleprop, bondtable, framesize, headerpos = dlm.read_header(histin, bo, ri, rd, intsize, longintsize, realsize, numframe)

    # assume first frame in HISTORY file is timestep number 0,
    # find number of timesteps between frames and timestep size  
    
    nstepfirst = 0
    nstepfreq = nsteplast // (numframe - 1)
    dt = (float(timelast) - float(timefirst)) / float(nsteplast)

    # determine length and mass scales either based on values provided by user
    # in nm and Daltons, or obtain these from degree of coarse-graining (number
    # of water molecules per bead) and first frame's density

    if args["--water"] != None:
        water = float(args["--water"])
        mscale = 18.01528 * water
        rhowater = 996.95 # density of liquid water at 298.15 K (in kg/m^3)
        _, dimx, dimy, dimz, _, _, _, _ = dlm.read_frame(histin, ri, rd, 0, framesize, headerpos, keytrj)
        # number density for simulation (number of beads per unit volume, volume is lengthscale cubed)
        rho = float(nsyst) / (dimx*dimy*dimz)
        # length scale given in Angstroms
        lscale = 100.0*(rho * water * 0.1801528 / (6.02214076*rhowater))**(1.0/3.0)
    else:
        # mass scale in Daltons, rescale user-provided length scale from nm to angstroms:
        # if using default values, will effectively use DPD units directly in DCD/PSF files
        mscale = float(args["--mscale"])
        lscale = 10.0 * float(args["--lscale"])

    # determine time scale based on length, mass and energy scale 
    # (based on room temperature)

    escale = 8.31446261815324 * 298.15 # energy scale (in J/mol)
    tscale = math.sqrt(0.001*mscale/escale) * lscale * 100.0 # time scale in ps (10^-12 s)

    # determine filename to write DCD file based on user input 
    
    filename = out+'.dcd'
    
    # print some information about HISTORY file and user inputs

    print("Converting {0:s} to {1:s} and {2:s}".format(histin, filename, out+".psf"))
    print("HISTORY file includes {0:d} frames and {1:d} beads per frame".format(numframe, nsyst))
    if step==1:
        print("Writing every frame from frame {0:d} to frame {1:d} to DCD file".format(first+1, last))
    elif step==2:
        print("Writing every other frame from frame {0:d} to frame {1:d} to DCD file".format(first+1, last))
    else:
        print("Writing from frame {0:d} to frame {1:d} with gaps of {2:d} gaps between them to DCD file".format(first+1, last, step))
    if args["--water"] != None:
        print("\nBasing DPD mass, length and time units on {0:f} water molecules per bead".format(water))
        print("DPD mass unit = {0:f} u".format(mscale))
        print("DPD length unit = {0:f} nm ({1:f} angstroms)".format(0.1*lscale, lscale))
        print("DPD time unit = {0:f} ps".format(tscale))
    else:
        if mscale == 1.0 and float(args["--lscale"])==0.1:
            print("\nUsing original DPD mass, length and time units\n")
            tscale = 1.0
        else:
            print("\nUsing DPD mass and length units set by user, calculating time unit accordingly")
            print("DPD mass unit = {0:f} u".format(mscale))
            print("DPD length unit = {0:f} nm ({1:f} angstroms)".format(0.1*lscale, lscale))
            print("DPD time unit = {0:f} ps".format(tscale))
    print("Assumed DPD simulation timestep = {0:f} ps\n".format(dt*tscale))
    
    # start with PSF file: open and write first line and then headers for simulation
    
    fw = open(out+".psf", "w")
    fw.write("PSF EXT\n\n")
    fw.write("{0:10d} !NTITLE\n".format(2))
    fw.write(text+"\n")
    fw.write("Generated by dlm-visualise-dcd.py for DL_MESO_DPD (author: M A Seaton)          \n\n")

    # write particle properties
    
    fw.write("{0:10d} !NATOM\n".format(nsyst))
    
    for i in range(nsyst):
        spec = particleprop[i][1]-1
        mole = particleprop[i][2]-1
        molnum = particleprop[i][3]
        segid = 'M' if mole>=0 else 'S'
        res = moleculeprop[mole] if mole>=0 else 'NOTMOLE '
        move = 1 if speciesprop[spec][4] else 0
        fw.write("{0:10d} {1:8s} {2:8d} {3:8s} {4:8s} {5:4d} {6:14.6f}{7:14.6f}{8:8d}\n".format(i+1, segid, particleprop[i][3], res, speciesprop[spec][0], spec+1, speciesprop[spec][3], speciesprop[spec][1]*mscale, move))
    
    fw.write("\n")
    
    # if available, write bonds to file (four pairs per line)
    
    if len(bondtable)>0:
        fw.write("{0:10d} !NBOND\n".format(len(bondtable)))
        for i in range(len(bondtable)):
            fw.write("{0:10d} {1:10d} ".format(bondtable[i][0], bondtable[i][1]))
            if (i+1) % 4 == 0 or i == len(bondtable):
                fw.write("\n")
        fw.write("\n")
    
    # close PSF file
    
    fw.close()

    # open and write header for DCD file
    
    fw = open(filename, "wb")
    rec1 = ['CORD'.encode('utf-8'),[0,0,0,0,0,0,0,0,0],0.0,[0,0,0,0,0,0,0,0,0,0]]
    rec1[1][0] = numframes                                              # number of frames in DCD file
    rec1[1][1] = nstepfirst + first * nstepfreq                         # timestep number for first frame
    rec1[1][2] = nstepfreq * step                                       # number of timesteps between frames
    rec1[1][3] = nstepfirst + nstepfreq * (first + numframes * step)    # timestep number at last frame
    rec1[2] = 1000.0*tscale*dt/48.8882099                               # timestep size in AKMA-units
    rec1[3][0] = 2                                                      # periodic boundary key (fixed as orthorhombic)
    rec1[3][9] = 410                                                    # CHARMM version number
    
    remark = "REMARK Created with dlm-visualise-dcd.py for DL_MESO_DPD (author: M A Seaton)"
    if len(remark) < 80:
        remark = remark.ljust(80)
        
    rec2 = [2,text[:80].encode('utf-8'),remark[:80].encode('utf-8')]
    
    dcd_write_header(fw, nsyst, rec1, rec2, bo)
    
    # major loop through all required frames in DL_MESO_DPD HISTORY file
    
    for frame in tqdm(range(first, last, step)):
        # get all available information from DL_MESO_DPD HISTORY frame
        time, dimx, dimy, dimz, shrdx, shrdy, shrdz, particledata = dlm.read_frame(histin, ri, rd, frame, framesize, headerpos, keytrj)
        # calculate timestep from specified time
        nstep = nstepfirst + math.floor((time-timefirst)/dt+0.5)
        # prepare cell size and particle positions for writing to DCD file
        cell = [dimx*lscale, 0.0, dimy*lscale, 0.0, 0.0, dimz*lscale]
        xyz = np.array([elem for singleList in particledata for elem in singleList]).reshape(nsyst,4)
        xyz = xyz[:,1:].transpose()
        xyz[0:3] = lscale*xyz[0:3]
        # write frame data to DCD file
        dcd_write_frame(fw, nsyst, cell, xyz, bo)

    fw.close()

