#!/usr/bin/env python3

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2021     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1 (Alpha)"

# system modules (for parsing arguments, options, handling IO/errors)
# import os, sys, getopt

# import typing
# from typing import IO
# import math
# import matplotlib.pyplot as plt
# import struct
# import array as arr

# import numpy as npy
# from numpy import sin, cos, random
# from numpy import exp, log

# local project modules
# import original.globals as org
# from original.globals import *

# all the above is imported by way of the below
from original.functions import *

from smio import iogro
from stage.protovector import Vec3
from stage.protoatom import MoleculeSet as MolSet
from designs.protoshape import Ring, Ball, Rod #, Vesicle, Lattice


print("\n##################################################")
print("#                                                #")
print("#  Shapespyer - soft matter structure generator  #")
print("#                                                #")
print("#  Author: Dr Andrey Brukhno (c) 2020 - 2021     #")
print("#          Daresbury Laboratory, SCD, STFC/UKRI  #")
print("#                                                #")
print("##################################################\n")

sname = sys.argv[0]
nargs = len(sys.argv) - 1

if nargs < 1:
    #print("Too few options / arguments!\n")
    print("At least one option is expected!\n")
    print("Try: " + sys.argv[0] + " --help\n")
    sys.exit(1)

### MAIN ###

def main(argv):

    import argparse

    # DEFAULTS & CONVENTIONS
    dinp = '.'
    dout = '.'
    name = 'config_out'
    sbox = '.box'
    sxyz = '.xyz'
    spdb = '.pdb'
    sgro = '.gro'
    iext = sgro
    oext = sgro

    # GROMACS INPUT / OUTPUT
    #finp = 'molecule.xyz'
    #fout = fcfg
    finp = 'config_inp.gro'
    fout = 'config_out.gro'

    # DL_POLY INPUT / OUTPUT
    fcfg = 'CONFIG'
    # fhst = 'HISTORY'
    # ftrj = 'TRAJOUT'

    # INPUT RELATED
    npick = 1       # number of molecules (residues) to read from input
    molid = 0       # ID of molecule (residue) to pick up from input
    molids= []      # IDs of molecules (residues) to pick up from input
    resnm = 'ANY'   # name of residue (molecule) to pick up from input
    resnms= []      # list of residue (molecule) names to pick up from input

    # OUTPUT RELATED
    shape = 'ring'  # name of the shape to create
    nmols = 1       # number of molecules (residues) in the largest ring within a shape (structure)
    nturn = 1       # number of rings / turns in a structure
    nstep = 0       # number of layer steps per turn in a pitched band
    alpha = 0.0     # initial azimuth for each molecule
    theta = 0.0     # initial altitude for each molecule
    rcav  = 0.1     # cavity radius
    sbuff = BUFF    # solvation buffer size

    # LATTICE NUMBERS
    nlatt = 1  # N (cubic)
    nlatx = 1  # Nx
    nlaty = 1  # Ny
    nlatz = 1  # Nz

    mbeg = -1  # atoms exclusion range - beginning
    mend = -1  # atoms exclusion range - end

    # mext = index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    # mint = index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
    # mext  = 16 # 'C5' # 18 # 'C6'  in CTAB
    # mint  = 58 # 'C19' in CTAB
    mext = []  # 5  # 0  # S1 in SDS (or 5 for 'C1')
    mint = []  # 37  # C(TERM) in SDS

    # SWITCHES
    is_box  = False  # input box file provided
    #is_head = False  # what was it meant for???

    is_flatxz = False  # XZ-flattened initial orientation of each molecule
    is_revert = False  # reverse order of atom counting (as opposed to head-to-tail in amphiphiles)
    is_pinned = False  # pinned-through ball or vesicle (with holes on its sides: +/-X, +/-Y, +/-Z)

    exts = [sgro, sxyz] #, spdb, sdlp, sdlm, sdpd]  # supported file extensions so far

    # SUPPORTED SHAPES
    shapes = ['ring', 'rod', 'band', 'ball', 'ves', 'balp', 'vesp', 'mix', 'lat', 'lat2', 'lat3']

    hlp = help()
    script = os.path.basename(argv[0])

    if argv[1] in ('-g', '--gopt'):
        argv.pop(1)
        print("Using 'getopt' ...\n")

        if argv[1] in ('-h','--help'):
            hlp.show(script)
            print("End of help (nothing done)")
            sys.exit(0)

        try:
            opts, args = getopt.getopt(argv[1:], "d:b:i:o:x:s:p:n:m:r:t:c:",
                         ["rev", "pin", "fxz", "dio=", "box=", "inp=", "out=", "xout=", "shape=", "npick=", "nmols=",
                          "molids=", "rnames=", "turns=", "tstep=", "alpha=", "theta=", "cavr=", "sbuff=",
                          "mint=", "mext=", "rmb=", "rme=", "nl=", "nx=", "ny=", "nz="])
        except getopt.GetoptError:
            #if (str(argv[1]) == '-h'): # AB: '-h' does not appear to work without an argument
            #    print("Option '-h' is not supported by getopt!\n")
            #else :
            #    print("Too few options: " + argv + "\n")
            print("Too few options: " + argv + "\n")
            print("Try: " + script + " --help\n")
            sys.exit(1)

        for opt, arg in opts:
            if opt in ("-d", "--dio"):
                dio = arg.split(',')
                if len(dio) > 1:
                    if len(dio) > 2:
                        print("\nMore than two IO directory names given - only two are taken, the rest is ignored!\n")
                    dinp = str(dio[0].rstrip())
                    dout = str(dio[1].rstrip())
                    print("Got dir_inp = '" + dinp + "' =?= dir_out = '" + dout + "'")
                else:
                    dinp = str(arg.rstrip())
                    dout = dinp
                    print("Got dir_inp = '" + dinp + "' = dir_out = '" + dout + "'")
            elif opt in ("-b", "--box"):
                is_box = True
                fbox = arg.rstrip()
            elif opt in ("-i", "--inp"):
                finp = arg.rstrip()
            elif opt in ("-o", "--out"):
                name = arg.rstrip()
            elif opt in ("-x", "--xout"):
                oext = arg.rstrip()
            elif opt in ("-s", "--shape"):
                shape = arg.rstrip()
            elif opt in ("-p", "--npick"):
                npick = max(abs(int(arg)), 1)
            elif opt in ("-n", "--nmols"):
                nmols = int(arg)
                # nmols = max(abs(int(arg)),1)
            elif opt in ("-m", "--molids"):
                idsl = arg.split(',')
                if len(idsl) > 1:
                    molid = max(abs(int(idsl[0])), 0)
                    for id in idsl:
                        molids.append(max(abs(int(id)), 0))
                else:
                    molid = max(abs(int(arg)), 0)
            elif opt in ("-r", "--rnames"):
                names = arg.split(',')
                if len(names) > 1:
                    resnm = str(names[0].rstrip())
                    for nm in names:
                        resnms.append(str(nm.rstrip()))
                else:
                    resnm = str(arg.rstrip())
                if resnm == '***': resnm = 'ANY'
            elif opt in ("-c", "--cavr"):
                rcav = float(arg)
                if rcav < DMIN:
                    print("Input cavity radius < " + str(DMIN) + " A - reset!\n")
                    rcav = DMIN
            elif opt in ("-t", "--turns"):
                # shape = 'ring'
                nturn = int(arg)
            #elif opt in ("--tstep"):
            #    shape = 'ring'
            #    nstep = int(arg)
            #    if abs(nstep) > 0: shape = 'band'
            elif opt in ("--alpha"):
                alpha = float(arg)
            elif opt in ("--theta"):
                theta = float(arg)
            elif opt in ("--sbuff"):
                sbuff = float(arg)
            elif opt in ("--fxz"):
                is_flatxz = True
            elif opt in ("--pin"):
                is_pinned = True
            elif opt in ("--rev"):
                is_revert = True
            elif opt in ("--mint"):
                nums = arg.split(',')
                for num in nums:
                    mint.append(max(abs(int(num)), 0))
            elif opt in ("--mext"):
                nums = arg.split(',')
                for num in nums:
                    mext.append(max(abs(int(num)), 0))
            #elif opt in ("--rmb"):
            #    mbeg = int(arg)
            #elif opt in ("--rme"):
            #    mend = int(arg)
            elif opt in ("--nl"):
                nlatt = abs(int(arg))
                nlatx = nlatt
                nlaty = nlatt
                nlatz = nlatt
            elif opt in ("--nx"):
                nlatx = abs(int(arg))
            elif opt in ("--ny"):
                nlaty = abs(int(arg))
            elif opt in ("--nz"):
                nlatz = abs(int(arg))
            else:
                print("Unrecognised option(s): " + arg + "\n")
                print("Try: " + script + " --help\n")
                sys.exit(1)

    else:
        #argv.pop(1)
        print("Using 'argparser' ...\n")

        if argv[1] in ('-h','--help'):
            hlp.header()

        parser = argparse.ArgumentParser(prog="shape.py",
                                         usage="shape.py [options]",
                                         description=None,
                                         epilog="End of help (nothing done)")  #, formatter_class=argparse.MetavarTypeHelpFormatter)
        #parser = argparse.ArgumentParser(usage=str(argv[0]) + " [options]")

        # IO
        parser.add_argument('-g','--gopt', action="store_false", required=False,
                            help=hlp.GETOPT) #"switch to use 'getopt' for parsing the script arguments")
        # verbosity
        parser.add_argument("-v","--verbose", action="store_true", required=False,
                            help=hlp.VERBOSE) #"verbosity switch [OFF]") # a switch

        parser.add_argument('-d','--dio', default='.', required=False,
                            help=hlp.DIRIO) #"directory(ies) for input/output files {'.'*}")
        parser.add_argument('-b','--box', default='shape.box', required=False,
                            help=hlp.BOXINP) #"input file specifying box dimensions (3 values) or cell matrix (9 values) "
                                 #"{shape.box*/<name>.box}")
        parser.add_argument('-i','--inp', default='config_inp.gro', required=True,
                            help=hlp.FINAME) #"input configuration file containing molecule(s) coordinates "
                                 #"{config_inp.gro*/<name>.gro/<name>.xyz}")
        parser.add_argument('-o', '--out', default='config_out', required=True,
                            help=hlp.FONAME) #"'base_name' of the output configuration file without extension {config_out*}")
        parser.add_argument('-x', '--xout', default='.gro', required=False,
                            help=hlp.FOEXT) #"output file extension {.gro*/.xyz/.pdb?}")
        # parameters
        #shapes = ['ring', 'rod', 'band', 'ball', 'ves', 'balp', 'vesp', 'mix', 'lat', 'lat2', 'lat3']
        parser.add_argument('-s', '--shape', default='ring', required=True,
                            help=hlp.SHAPE) #"shape of the output structure to create {ring*/rod/band/ball/ves/balp/vesp/mix/lat/lat2/lat3}")
        parser.add_argument("-p", "--npick", type=int, default=1,
                            help=hlp.NPICK) #"number of molecules (residues) to pick up from input")
        parser.add_argument("-m", "--molids", default='1',
                            help=hlp.MOLIDS) #"list of molecule indices to pick up from input {1*/2,5/etc}")
        parser.add_argument('-r', '--rnames', default='ANY', required=False,
                            help=hlp.RNAMES) #"list of molecule names to pick up from input {ANY*/SDS,CTAB/etc}")
        parser.add_argument("-n", "--nmols", type=int, default=1,
                            help=hlp.NMOLS) #"number of molecules in the largest ring within the output structure (>9)")
        parser.add_argument("-c", "--cavr", type=float, default=0.0,
                            help=hlp.CAVR) #"radius of internal cavity {1.0*}")
        parser.add_argument("-t", "--turns", type=int, default=1,
                            help=hlp.TURNS) #"number of full 'turns' in a 'rod', i.e. stack of rings {1*}")
        #parser.add_argument("--tstep", type=int, default=1,
        #                    help=hlp.TSTEP) #"number of 'steps' (open rings) per 'turn' in a 'rod' or a pitched 'band' {1*}")
        parser.add_argument("--alpha", type=float, default=0.0,
                            help=hlp.ALPHA) #"initial azimuth for each molecule in degrees {0.0*}")
        parser.add_argument("--theta", type=float, default=0.0,
                            help=hlp.THETA) #"initial altitude for each molecule in degrees {0.0*}")
        parser.add_argument("--sbuff", type=float, default=0.0,
                            help=hlp.SBUFF) #
        parser.add_argument("--mint", default='', required=False, #type=list,
                            help=hlp.MINT) #
        parser.add_argument("--mext", default='', required=False, #type=list,
                            help=hlp.MEXT) #
        parser.add_argument("--nl", type=int, default=1,
                            help=hlp.NL) #
        parser.add_argument("--nx", type=int, default=1,
                            help=hlp.NX) #
        parser.add_argument("--ny", type=int, default=1,
                            help=hlp.NY) #
        parser.add_argument("--nz", type=int, default=1,
                            help=hlp.NZ) #

        # switches
        parser.add_argument("--rev", action="store_true", required=False,
                            help=hlp.REVERSE) #"use reverse atom indexing, i.e. opposite to the input indexing [OFF]") # a switch!
        parser.add_argument("--pin", action="store_true", required=False,
                            help=hlp.PINNED) #"create a 'pinned-through' vesicle, i.e. with holes on its six sides [OFF]") # a switch!
        parser.add_argument("--fxz", action="store_true", required=False,
                            help=hlp.FLATTEN) #"use 'XZ-flattened' initial molecule orientation to minimise its 'spread' along Y axis "
                                 #"before its further reorientation and adding to a 'ring' formation around Z axis [OFF]") # a switch!

        args = parser.parse_args()

        if args.dio :
            dio = args.dio.split(',')
            if len(dio) > 1:
                if len(dio) > 2:
                    print("\nMore than two IO directory names given - only two are taken, the rest is ignored!\n")
                dinp = str(dio[0].rstrip())
                dout = str(dio[1].rstrip())
                print("Got dir_inp = '" + dinp + "' =?= dir_out = '" + dout + "'")
            else:
                dinp = str(args.dio.rstrip())
                dout = dinp
                print("Got dir_inp = '" + dinp + "' = dir_out = '" + dout + "'")

        if args.box :  # opt in ("-b", "--box"):
            is_box = True
            fbox = args.box.rstrip()

        if args.inp :  # opt in ("-i", "--inp"):
            finp = args.inp

        if args.out :  # opt in ("-o", "--out"):
            name = args.out.rstrip()

        if args.xout : #  opt in ("-x", "--xout"):
            oext = args.xout.rstrip()

        if args.shape :  # elif opt in ("-s", "--shape"):
            shape = args.shape.rstrip()

        if args.npick :  # elif opt in ("-p", "--npick"):
            npick = max(abs(int(args.npick)), 1)

        if args.nmols :  # elif opt in ("-n", "--nmols"):
            nmols = int(args.nmols)
            # nmols = max(abs(int(arg)),1)

        if args.molids :  # elif opt in ("-m", "--molids"):
            idsl = args.molids.split(',')
            if len(idsl)>1:
                molid = max(abs(int(idsl[0])), 0)
                for id in idsl:
                    molids.append(max(abs(int(id)), 0))
            else:
                molid = max(abs(int(args.molids[0])), 0)

        if args.rnames :  # elif opt in ("-r", "--rnames"):
            names = args.rnames.split(',')
            if len(names)>1:
                resnm = str(names[0].rstrip())
                for nm in names:
                    resnms.append(str(nm.rstrip()))
            else:
                resnm = str(args.rnames.rstrip())
            if resnm == '***': resnm = 'ANY'

        if args.cavr :  # elif opt in ("-c", "--cavr"):
            rcav = float(args.cavr)
            if rcav < DMIN:
                print("Input cavity radius < " + str(DMIN) + " A - reset!\n")
                rcav = DMIN

        if args.turns :  # elif opt in ("-t", "--turns"):
            # shape = 'ring'
            nturn = args.turns #  int(args.turns)

        #if args.tstep :  # elif opt in ("--tstep"):
        #    shape = 'ring'
        #    nstep = int(args.tstep)
        #    if abs(nstep) > 0: shape = 'band'

        if args.alpha :  # elif opt in ("--alpha"):
            alpha = float(args.alpha)

        if args.theta :  # elif opt in ("--theta"):
            theta = float(args.theta)

        if args.sbuff :  # elif opt in ("--sbuff"):
            sbuff = float(args.sbuff)

        if args.fxz :  # elif opt in ("--fxz"):
            is_flatxz = True

        if args.pin :  # elif opt in ("--pin"):
            is_pinned = True

        if args.rev :  # elif opt in ("--rev"):
            is_revert = True

        if args.mint :  # elif opt in ("--mint"):
            nums = args.mint.split(',')
            if len(nums)>1:
                for num in nums:
                    mint.append(max(abs(int(num)), 0))
            else:
                mint.append(max(abs(int(args.mint)), 0))

        if args.mext :  # elif opt in ("--mext"):
            nums = args.mext.split(',')
            if len(nums)>1:
                for num in nums:
                    mext.append(max(abs(int(num)), 0))
            else:
                mext.append(max(abs(int(args.mext)), 0))

        #if args.rmb :  # elif opt in ("--rmb"):
        #    mbeg = int(args.rmb)

        #if args.rme :  # elif opt in ("--rme"):
        #    mend = int(args.rme)

        if args.nl :  # elif opt in ("--nl"):
            nlatt = abs(args.nl) #abs(int(args.nl))
            nlatx = nlatt
            nlaty = nlatt
            nlatz = nlatt

        if args.nx :  # elif opt in ("--nx"):
            nlatx = abs(args.nx) #abs(int(args.nx))

        if args.ny :  # elif opt in ("--ny"):
            nlaty = abs(args.ny) #abs(int(args.ny))

        if args.nz :  # elif opt in ("--nz"):
            nlatz = abs(args.nz) #abs(int(args.nz))

        if args.verbose:
            print('Verbose mode is ON\n')
        else:
            print('Verbose mode is OFF\n')

    print("\nParsing the arguments, options and parameters - DONE\n")
    #sys.exit(0)  # exit for debugging

    #if (mbeg > 0) and (mend > 0):
    #    print("Removing part of molecule between atoms: " + str(mbeg) + " " + str(mend) + "\n")
    #    if (mbeg >= mend):
    #        print("Check atom indices: " + str(mbeg) + " => " + str(mend) + "\n")
    #        sys.exit(1)

    if len(molids)==0:
        molids.append(molid)
    if len(resnms)==0:
        resnms.append(resnm)

    if shape not in shapes:
        print("Unrecognised option for shape: " + arg + "\n")
        print("Try: " + script + " --help\n")
        sys.exit(1)

    ishape = 1  # ring
    if shape == 'rod':  ishape = 2
    if shape == 'ball': ishape = 3
    if shape == 'balp': ishape =-3
    if shape == 'mix':  ishape = 4
    if shape == 'ves':  ishape = 5
    if shape == 'vesp': ishape =-5
    if shape == 'lat':  ishape = 6
    if shape == 'lat2': ishape =-6
    if shape == 'lat3': ishape = 7

    # if ishape == 4 :
    #     mext  = 17545 # for stack of 15 rings - CTAB
    #     #mext  = 26845 # for stack of 25 rings - CTAB
    #     mint  = 0     # N1

    if abs(ishape) == 3 or abs(ishape) == 5:
        is_pinned = (ishape < 0)
        ishape = abs(ishape)
        if nmols < 0:
            rcav = max(rcav, DMIN * abs(nmols) / TwoPi)  # min radius of the interior surface
            nmols = int(rcav * TwoPi / DMIN)
        else:
            nmols = max(abs(nmols), 1)
    else:
        nmols = max(abs(nmols), 1)

    iext = finp[-4:]
    print("Input file extension: '" + iext + "'\n")
    if (iext not in exts) and finp != 'CONFIG-MOL':
        if iext[1] == '.':
            print("Unsupported input extension: '" + iext + "' [.xyz/.pdb/.gro; N/A for DL_POLY CONFIG]\n")
        else:
            print("Unsupported input file-name: '" + finp + "' [no extension => DL_POLY 'CONFIG-MOL']\n")
        sys.exit(2)
    # else :
    #   print("Using input file: '"+finp+"'\n")

    print(f"main():: Requested molecule names and ids: {resnms} -> {resnm} & "
          f"{molids} -> {molid} ({npick})\n")

    print(f"main():: Requested molecule 'bone' indices: {mint} ... {mext} & "
          f"({npick})\n")

    if len(molids) != len(resnms):
        print(f"main():: Number of given unique molecule names ({len(resnms)}) =/= "
              f"number of given molecule ids ({len(molids)})")
        sys.exit(1)

    if npick != len(molids):
        print(f"main():: Number of requested molecules ({npick}) =/= "
              f"number of given molecule ids ({len(molids)})")
        sys.exit(1)

    if npick > 1:
        if npick != len(mint):
            print(f"main():: Number of requested molecules ({npick}) =/= "
                  f"number of 'bone' internal indices ({len(mint)})")
            sys.exit(1)
        if npick != len(mext):
            print(f"main():: Number of requested molecules ({npick}) =/= "
                  f"number of 'bone' external indices ({len(mext)})")
            sys.exit(1)
        if abs(ishape) > 5:
            name = name + '_' + shape + '_' + str(nlatx) + 'x' + str(nlaty) + 'x' + str(nlatz)
        else:
            name = name + '_' + shape + '_' + str(npick) + '-' + str(nmols)
    elif abs(ishape) > 5:
        name = name + '_' + shape + '_' + str(nlatx) + 'x' + str(nlaty) + 'x' + str(nlatz)
    else:
        name = name + '_' + shape + '_' + resnm + '-' + str(nmols)

    if is_flatxz:
        name = name + '-fxz'
    if is_revert:
        name = name + '-rev'
    if is_pinned:
        name = name + '-pin'

    if nturn == -1: nturn = 1
    if nturn > 1:
        name = name + '_ndte-' + str(nturn)
    elif nturn < -1:
        name = name + '_ndto-' + str(abs(nturn))
        nstep = 0

    if nstep > 0:
        name = name + '_nstu-' + str(nstep)
    elif nstep < 0:
        name = name + '_nstd-' + str(abs(nstep))

    if alpha > TINY:
        name = name + '_azml-' + str(alpha)
    elif alpha < -TINY:
        name = name + '_azmr-' + str(abs(alpha))
    else:
        alpha = 0.0

    if theta > TINY:
        name = name + '_altu-' + str(theta)
    elif theta < -TINY:
        name = name + '_altd-' + str(abs(theta))
    else:
        theta = 0.0

    fout = name + oext
    if len(oext) < 1:
        oext = fout[-4:]
        if '.' not in oext:
            oext = ''

    # print("Output file extension: '"+oext+"'\n")

    if len(oext) > 0 and (oext not in exts):
        print("Unsupported output extension: '" + oext + "' [.xyz/.pdb/.gro; N/A for DL_POLY CONFIG]\n")
        sys.exit(3)
    elif len(oext) < 1 and fout != 'CONFIG':
        print("Unsupported output file-name: '" + fout + "' [no extension => DL_POLY 'CONFIG']\n")
        sys.exit(3)
    # else :
    #   print("Using output file: '"+fout+"' (extension: '"+oext+"')\n")

    ierr  = 0
    matms = 0
    natms = 0
    mmols = 0

    mnmol.append(npick)
    # mnatm = []
    # molnm = []

    gbox = []
    cell = []

    rems_inp = []
    atms_inp = []
    atms_inp.append([])
    axyz_inp = []
    axyz_inp.append([] * 3)
    atms_out = []
    atms_out.append([])
    axyz_out = []
    axyz_out.append([] * 3)

    print("main():: Created atms_inp of " + str(len(atms_inp)) + " item(s) & axyz_inp of " + str(len(axyz_inp)) + \
          " item(s) x " + str(axyz_inp[len(axyz_inp) - 1]) + "\n")

    setname = ''
    unique = []
    for rnm in resnms:
        if rnm not in unique:
            setname += rnm+'-'
            unique.append(rnm)
    mols_in = MolSet(0, 0, sname=setname[:len(setname)-1], stype='input')
    print(f"main():: Created {mols_in}\n")

    mols_out = []
    for i in range(npick):
        mols_out.append(MolSet(0, 0, sname=setname[:len(setname)-1], stype='output'))
        print(f"main():: Created {mols_out[i]}\n")

    if os.path.isdir(dinp):

        dfinp = str(dinp + '/' + finp)
        dfout = str(dout + '/' + fout)

        if os.path.isfile(dfinp):

            print("Doing: input '" + finp + "' => output '" + fout + "'\n")

            # Reading input for one molecule

            if finp[-4:] == sgro:

                fgro = iogro.groFile(dfinp)

                # just a test
                # fgro.read()
                # sys.exit(0)

                #! deprecated !#
                # def read_mol_gro(fname: str, rems, atms, axyz, box, resname='MOL', resid=1, nmols=[1], mnatms=[], molnm=[]) :
                #read_mol_gro(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resnm, molid)  # , mnmol, mnatm, molnm)

                #fgro.readInMol(rems_inp, atms_inp, axyz_inp, gbox, resnm, molid)
                fgro.readInMols(rems_inp, mols_in, gbox, tuple(resnms), tuple(molids))

                if len(mint) < len(mols_in):
                    mint.clear()
                if len(mext) < len(mols_in):
                    mext.clear()
                for m in range(len(mols_in)):
                    if mols_in[m].name == resnms[m]:
                        if len(mint) < m+1 :  # len(mols_in) :
                            mend = mols_in[m].nitems-1
                            for ia in range(mols_in[m].nitems):
                                if mols_in[m][mend-ia].name[0] in {'C', 'N', 'S'}:
                                    mend -= ia
                                    break
                            mint.append(mend)
                        if len(mext) < m+1 :  # len(mols_in):
                            mbeg = 1
                            for ia in range(mols_in[m].nitems):
                                if mols_in[m][ia].name[0] in {'S','C','N'}:
                                    mbeg = ia
                                    break
                            mext.append(mbeg)
                        if mint[m] < mext[m]:
                            mend = mext[m]
                            mext[m] = mint[m]
                            mint[m] = mend
                            is_revert = not is_revert
                        mols_in[m].setBoneBeg(mext[m])
                        mols_in[m].setBoneEnd(mint[m])
                    elif mols_in[m].name == 'SDS':
                        mols_in[m].setBoneBeg(5)  # for SDS
                        mols_in[m].setBoneEnd(37) # for SDS
                    elif mols_in[m].name == 'CTA':
                        mols_in[m].setBoneBeg(16) # for CTAB10
                        mols_in[m].setBoneEnd(40) # for CTAB10
                    if mols_in[m].getBoneBeg() > mols_in[m].getBoneEnd():
                        mend = mols_in[m].getBoneBeg()
                        mols_in[m].setBoneBeg(mols_in[m].getBoneEnd())
                        mols_in[m].setBoneEnd(mend)
                    mols_in[m].setBoneOrder(is_revert)

                print(f"main():: Read-in molecule 'bone' indices: {mint} ... {mext} ->  "
                      f"{str([mol.getBoneInt() for mol in mols_in[:]])} ... "
                      f"{str([mol.getBoneExt() for mol in mols_in[:]])} & "
                      f"({npick})\n")

                print(f"main():: Read-in {mols_in}")

                #! deprecated !#
                # matms = len(atms_inp)
                # natms = matms
                # mmols = mnmol[1]

                #! deprecated !#
                # print("main():: Read-in atms_inp of " + str(len(atms_inp)) + " item(s) & axyz_inp of " + str(
                #       len(axyz_inp)) + \
                #       " item(s) x " + str(len(axyz_inp[0])) + "\n")
                # " item(s) x "+str(axyz_inp[len(axyz_inp)-1])+"\n")

                #! deprecated !#
                # if mnmol[0] > 0:
                #     print(
                #         "main():: Read-in N_mols = " + str(mnmol[0]) +
                #         ", N_atms = " + str(mnatm) +
                #         ", Mol_Names = " + str(molnm) + "\n")
                #     sys.exit(2)

                mmols = len(mols_in)
                if mmols > 0:
                    print(
                        "main():: Read-in N_mols = " + str(mmols) +
                        ", N_atms = " + str(sum(len(molatms) for molatms in mols_in[:])) +
                        ", Mol_Names = " + str([mol.name for mol in mols_in[:]]) + "\n")
                    #    str(sum(len(mols_in[i]) for i in range(mmols))) + ", Mol_Names = " + str(molnm) + "\n")
                    # sys.exit(2)

                #sys.exit(0)

                #! deprecated !#
                # if mnmol[0] > 1 and len(mnatm) > 1:
                #     matms = mnatm[0]
                # else:
                #     matms = len(atms_inp[0])

                hbox = 0.0
                hmax = 0.0
                if len(gbox) > 0:
                    hbox = npy.array(gbox) * 0.5
                    hmax = npy.amax(hbox)
                    print("Read-in GRO box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox))  # +"\n")
                    is_box = True
                    if not is_box:
                        gbox[0] = 0.0
                        gbox[1] = 0.0
                        gbox[2] = 0.0

                    print("Read-in INI box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox) + "\n")

                # sys.exit(0)

# AB: a special case of removing a range of atoms [mbeg:mend] from the first molecule
# AB: need to refactor to allow molecule index from input
#
#                # numer of atoms in the first molecule
#                matms = len(mols_in[0])
#                natms = matms
#
#                # if (mbeg > 0) and (mbeg < mend) and (mend < len(atms_inp)) :
#                if (mbeg > 0) and (mbeg < mend) and (mend < matms):
#                    dxrm = axyz_inp[0][mbeg][0] - axyz_inp[0][mend][0]
#                    dyrm = axyz_inp[0][mbeg][1] - axyz_inp[0][mend][1]
#                    dzrm = axyz_inp[0][mbeg][2] - axyz_inp[0][mend][2]
#                    for i in range(matms - mend):
#                        axyz_inp[0][mbeg + i][0] = axyz_inp[0][mend + i][0] + dxrm  # gbox[0]*0.5-com0
#                        axyz_inp[0][mbeg + i][1] = axyz_inp[0][mend + i][1] + dyrm  # gbox[1]*0.5-com1
#                        axyz_inp[0][mbeg + i][2] = axyz_inp[0][mend + i][2] + dzrm  # gbox[2]*0.5-com2
#                        atms_inp[0][mbeg + i] = atms_inp[0][mend + i]
#
#                    natms = matms - (mend - mbeg)
#                    del atms_inp[0][-(mend - mbeg):]
#                    del axyz_inp[0][-(mend - mbeg):]
#                    matms = len(atms_inp)

                    # axyz_out = axyz_inp.reshape(natms,3)
                    # atms_out = atms_inp.reshape(natms)
                    # nmolt = int(len(atms_inp)/len(atms_inp))
                    # nmolt = int(len(atms_out)/len(atms_inp))
                    # write_out_gro(name+'_'+str(i)+'.gro', \
                    #              rem, gbox, atms_out, axyz_out, nmolt, matms, res=resnm)

            elif finp[-4:] == sxyz:

                read_mol_xyz(dfinp, rems_inp, atms_inp, axyz_inp)

                matms = len(atms_inp)
                natms = matms

            # elif finp[-4:]==spdb :

            # read_mol_pdb(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resname=resnm, resid=molid)

            # elif finp=='CONFIG-MOL' :

            # read_mol_dlp(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resname=resnm, resid=molid)

            else:
                print("Unrecongnised input format: '" + fout + "' [no extension => DL_POLY CONFIG]\n")
                sys.exit(2)

            # Shaping up and writing output for a set of molecules

            if fout[-4:] == sgro:
                # print("GRO input '"+finp+"' => GRO output '"+fout+"'\n")

                rem = rems_inp[0]
                rmin = max(rcav, DMIN * nmols / TwoPi)  # min radius of the interior surface

                print("Using Dmin = '" + str(DMIN) + "' for min C-atom separation")  # \n")
                print("Using Rmin = '" + str(rmin) + "' for internal radius")  # \n")
                print("Using Rbuf = '" + str(sbuff) + "' for solvation buffer \n")

                # ishape = 0 # shape == 'random' (TO DO)
                # ishape = 1 # shape == 'ring' (default)
                # if shape == 'rod'  : ishape = 2
                # if shape == 'ball' : ishape = 3
                # if shape == 'mix'  : ishape = 4
                # if shape == 'ves'  : ishape = 5

                if ishape == 5:  # spherical vesicle

                    #ntcaps = int(nmols / 2) + 1

                    # AB: new version:
                    Ball(isvesicle=True, rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(nmols=nmols,
                         is_flatxz=is_flatxz, is_invert=is_revert, is_pinned=is_pinned)
                         # irrelevant here: alpha=alpha, theta=theta)

                    mnmol.append(sum(len(mols) for mols in mols_out))
                    print("Total number of molecules = " + str(mnmol[len(mnmol) - 1]) + "\n")
                    print("Molecule distribution = " + str(mnmol) + "\n")

                    bmax = max(gbox)
                    for j in range(len(gbox)): gbox[j] = bmax

                elif ishape == 3:  # ball = micelle

                    #ntcaps = int(nmols / 2) + 1

                    # AB: new version:
                    Ball(rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(nmols=nmols,
                         is_flatxz=is_flatxz, is_invert=is_revert, is_pinned=is_pinned)
                         # irrelevant here: alpha=alpha, theta=theta)

                    mnmol.append(sum(len(mols) for mols in mols_out))
                    print("Total number of molecules = " + str(mnmol[len(mnmol) - 1]) + "\n")
                    print("Molecule distribution = " + str(mnmol) + "\n")

                    bmax = max(gbox)
                    for j in range(len(gbox)): gbox[j] = bmax

                elif ishape == 2:  # rod/cylinder with caps

                    #ntcaps = int(nmols / 2) + 1
                    #if float(ntcaps) % 2.0 < TINY: ntcaps += 1

                    # AB: new version:
                    Rod(nturns=nturn, rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                            mols_inp=mols_in, mols_out=mols_out).make(
                        alpha=alpha, theta=theta, nmols=nmols,
                        is_flatxz=is_flatxz, is_invert=is_revert, is_pinned=is_pinned)

                    mnmol.append(sum(len(mols) for mols in mols_out))
                    print("Total number of molecules = " + str(mnmol[len(mnmol) - 1]) + "\n")
                    print("Molecule distribution = " + str(mnmol) + "\n")

                elif ishape == 4:  # mix of rods # (TO REDO)
                    # rmin = 8.0 # for stack of 15 rings (SDS)
                    rmin = 8.5  # for stack of 15 rings (CTAB)
                    # rmin = 10.0 # for stack of 25 rings (CTAB)
                    gen_disk(gbox, atms_inp[0], axyz_inp[0], atms_out[0], axyz_out[0], rmin, mext, mint, nmols, \
                             nturn, nstep, alpha, theta, 0.0, ishape=4)

                    rmin = 13.5  # for stack of 25 rings (CSDS)
                    # rmin = 14.0 # for stack of 25 rings (CTAB)
                    # rmin = 16.0 # for stack of 25 rings (CTAB)
                    gen_disk(gbox, atms_inp[0], axyz_inp[0], atms_out[0], axyz_out[0], rmin, mext, mint, nmols, \
                             1, nstep, 0.0, 90.0, -10.5, ishape=-4)  # for stack of 15 rings
                    # 1, nstep, 0.0, 90.0, -13.0, ishape=-4) # for stack of 25 rings

                    # print("PY_SSIZE_T_MAX = "+str(PY_SSIZE_T_MAX)+"\n")

                elif abs(ishape) > 5:  # lattice

                    #zdisp = 0.0
                    gen_latticeM(gbox, atms_inp, axyz_inp, atms_out, axyz_out, \
                                 nlatx, nlaty, nlatz, alpha, theta, sbuff, ishape)  # =ishape)

                    mnmol.append(len(mnmol) - 1)
                    #mnmol.append(sum(len(mols) for mols in mols_out))
                    print("Total number of molecules = " + str(mnmol[len(mnmol) - 1]) + "\n")
                    print("Molecule distribution = " + str(mnmol) + "\n")

                else:  # ring/stack/spiral (depending on input)
                    # AB: have to introduce ring object to replicate the action of gen_disk()?
                    #? deprecated ?#
                    # gen_disk(gbox, atms_inp[0], axyz_inp[0], atms_out[0], axyz_out[0], rmin, mext, mint, nmols, \
                    #          nturn, nstep, alpha, theta, 0.0, ishape=1)

                    # AB: new version:
                    Ring(rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp = mols_in, mols_out = mols_out).make(
                         alpha = alpha, theta = theta, nmols = nmols,
                         is_flatxz=is_flatxz, is_invert=is_revert)
                         # irrelevant here: is_pinned = is_pinned)

                    #mnmol.append(nmols)
                    mnmol.append(sum(len(mols) for mols in mols_out))
                    print("Total number of molecules = " + str(mnmol[len(mnmol) - 1]) + "\n")
                    print("Molecule distribution = " + str(mnmol) + "\n")

                #! debug !#
                # NOTE: atms_out[] and axyz_out[]*3 must be deprecated!
                if len(mols_out) > 0:
                    for mt in range(len(mols_out)):
                        if mt > 0:
                            atms_out.append([])
                            axyz_out.append([]*3)
                        for mi in range(len(mols_out[mt].items)):
                            for at in range(len(mols_out[mt].items[mi].items)):
                                axyz_out[mt].append(list(mols_out[mt].items[mi].items[at].rvec))
                                atms_out[mt].append(mols_out[mt].items[mi].items[at].name)

                if sbuff > 0.2:
                    rcom = Vec3()  #npy.array([0.0, 0.0, 0.0])
                    coms = []
                    cmin = npy.array(gbox)
                    cmax = -cmin
                    wtot = 0.0
                    for mt in range(len(mols_out)):  # m-th unique molecule set (molecule type)
                        coms.append(Vec3()) # (npy.array([0.0, 0.0, 0.0]))
                        wmol = 0.0
                        for mi in range(len(mols_out[mt].items)):  # j-th molecule within a molecule set
                            mwgt  = mols_out[mt][mi].getMass(isupdate=True)
                            wmol += mwgt
                            rcom += mols_out[mt][mi].getRvec(isupdate=True) * mwgt
                            coms[mt] += mols_out[mt][mi].rvec * mwgt
                            for at in range(len(mols_out[mt][mi].items)):  # i-th atom within a molecule
                                #rvec  = mols_out[mt].items[mi].items[at].rvec.arr3()
                                rvec  = mols_out[mt][mi][at].rvec.arr3()
                                cmax[0] = max(cmax[0], rvec[0])
                                cmax[1] = max(cmax[1], rvec[1])
                                cmax[2] = max(cmax[2], rvec[2])
                                cmin[0] = min(cmin[0], rvec[0])
                                cmin[1] = min(cmin[1], rvec[1])
                                cmin[2] = min(cmin[2], rvec[2])
                        wtot += wmol
                        coms[mt] /= wmol  # float(mtot)
                        print(f"main(): molset [{mt}] Rcom = {coms[mt]}")
                    rcom /= wtot  # float(ntot)
                    print(f"main(): overall Rcom = {rcom} (new style)")
                    cbox = npy.array([sbuff, sbuff, sbuff])
                    cbox += cmax - cmin
                    print(f"main(): updated gbox {gbox} -> {cbox} (new style)\n")
                    rcom0 = Vec3()
                    ntot = 0
                    for mt in range(len(mols_out)):
                        for mi in range(len(mols_out[mt].items)):
                            for at in range(len(mols_out[mt].items[mi].items)):
                                rvec = mols_out[mt].items[mi].items[at].rvec
                                mols_out[mt].items[mi].items[at].setRvec(rvec-rcom)
                                #mols_out[mt].items[mi].items[at].setRvec(rvec-rcom+cbox*0.5) # only for Gromacs
                                ntot += 1
                                rcom0 += rvec-rcom+cbox*0.5
                    rcom0 /= float(ntot)
                    print(f"main(): overall Rcom = {rcom0} (new style - final)\n")

                    #! deprecated !#
                    com0 = 0.0
                    com1 = 0.0
                    com2 = 0.0
                    xmax = -gbox[0]
                    ymax = -gbox[1]
                    zmax = -gbox[2]
                    xmin = gbox[0]
                    ymin = gbox[1]
                    zmin = gbox[2]
                    ntot = 0
                    for m in range(mnmol[0]):
                        for i in range(len(atms_out[m])):
                            ntot += 1
                            com0 += axyz_out[m][i][0]
                            com1 += axyz_out[m][i][1]
                            com2 += axyz_out[m][i][2]
                            xmax = max(xmax, axyz_out[m][i][0])
                            ymax = max(ymax, axyz_out[m][i][1])
                            zmax = max(zmax, axyz_out[m][i][2])
                            xmin = min(xmin, axyz_out[m][i][0])
                            ymin = min(ymin, axyz_out[m][i][1])
                            zmin = min(zmin, axyz_out[m][i][2])
                    com0 /= float(ntot)  # len(atms_out))
                    com1 /= float(ntot)  # len(atms_out))
                    com2 /= float(ntot)  # len(atms_out))
                    print(f"main(): overall Rcom = {npy.array([com0, com1, com2])} (old style)")
                    gbox[0] = xmax - xmin + sbuff  # BUFF
                    gbox[1] = ymax - ymin + sbuff  # BUFF
                    gbox[2] = zmax - zmin + sbuff  # BUFF
                    print(f"main(): updated gbox = {npy.array(gbox)} (old style)\n")
                    ntot = 0
                    rcom0 = Vec3()
                    for m in range(mnmol[0]):
                        for i in range(len(atms_out[m])):
                            axyz_out[m][i][0] += gbox[0] * 0.5 - com0
                            axyz_out[m][i][1] += gbox[1] * 0.5 - com1
                            axyz_out[m][i][2] += gbox[2] * 0.5 - com2
                            ntot += 1
                            rcom0 += axyz_out[m][i][:]
                    rcom0 /= float(ntot)  # len(atms_out))
                    print(f"main(): overall Rcom = {rcom0} (old style - final)\n")

                if abs(ishape) > 5 or (npick > 1 and (ishape == 3 or ishape == 5)) or ishape < 2:
                    fgrow = iogro.groFile(dfout,'w')
                    fgrow.writeOutMols(rem, cbox, mols_out)  #, atms_out, axyz_out)
                    #! debug !#
                    #fgrow.writeFromM(rem, gbox, atms_out, axyz_out)
                    #! deprecated !#
                    ## write_out_groM(dfout, rem, gbox, atms_out, axyz_out)
                    #write_out_gro2M(dfout, rem, gbox, atms_out, axyz_out)
                else:
                    #! deprecated !#
                    nmolt = int(len(atms_out[0]) / len(mols_in[0].items))  # int(len(atms_out[0]) / len(atms_inp[0]))
                    if ishape == 4:
                        # matms = 62 # for CTAB
                        matms = 42  # for SDS
                        nmolt = int(len(atms_out[0]) / matms)
                    fgrow = iogro.groFile(dfout, 'w')
                    fgrow.writeOutMols(rem, cbox, mols_out)  #, atms_out, axyz_out)

                    #fgrow.writeFrom(rem, gbox, atms_out[0], axyz_out[0], nmolt, matms, res=resnm)
                    #write_out_gro2(dfout, rem, gbox, atms_out[0], axyz_out[0], nmolt, matms, res=resnm)

            elif fout[-4:] == sxyz:
                print("GRO input '" + finp + "' => XYZ output '" + fout + "'\n")

                # gen_disk(atms_inp,axyz_inp,atms_out,axyz_out)
                # write_out()

            elif fout[-4:] == spdb:
                print("GRO input '" + finp + "' => PDB output '" + fout + "'\n")
            elif fout == 'CONFIG':
                print("GRO input '" + finp + "' => DLP output '" + fout + "'\n")
            else:
                print("Unrecongnised output format: '" + fout + "' [no extension => DL_POLY CONFIG]\n")
                sys.exit(3)

        else:
            print("input file not found: '{}'".format(dfinp))
            sys.exit(2)
    else:
        print("directory not found: '{}'".format(dinp))
        sys.exit(2)


# end of main(argv)

### END OF MAIN ###


if __name__ == "__main__":
    main(sys.argv)

sys.exit(0)
