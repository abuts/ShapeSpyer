#!/usr/bin/env python3

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2023     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.4 (Beta)"

# import this to be able to check for the 'installed' status of am external package
# one will also need to import sys (but that's done anyway)
import importlib.util
#import yaml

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
#from original.functions import *
from original.help import *
from original.globals import *
from original.iofiles import *

from smio import iogro
from stage.protovector import Vec3
from stage.protoatom import Atom, Molecule  #, Molecule, MoleculeSet
from stage.protoatom import MoleculeSet as MolSet
from designs.protoshape import Ring, Ball, Rod, Lattice #, Vesicle, Lattice
from designs.smiles import smlFile, Smiles


print("\n##################################################")
print("#                                                #")
print("#  Shapespyer - soft matter structure generator  #")
print("#                                                #")
print("#  Author: Dr Andrey Brukhno (c) 2020 - 2023     #")
print("#          Daresbury Laboratory, SCD, STFC/UKRI  #")
print("#                                                #")
print("##################################################\n")

#sname = "shape.py"
#sname = sys.argv[0]
sname = os.path.basename(sys.argv[0])

nargs = len(sys.argv) - 1

if nargs < 1:
    #print(f"Too few options / arguments!\n")
    print(f"{sname}:: At least one option is expected!\n")
    print(f"{sname}:: Try '{sname} --help'\n")
    sys.exit(1)

### MAIN ###

def main(argv):

    import argparse
    #import yaml

    global Pi    #; Pi = npy.pi
    global TwoPi #; TwoPi = 2.0 * Pi
    global DMIN  #; DMIN = 0.5  # nm - rescale for Angstroems!
    global BUFF  #; BUFF = 2.0  # nm - rescale for Angstroems!

    sname = os.path.basename(argv[0])
    argd = {}
    #sname = "shape.py"

    print(f"{sname}::main(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
          f" TINY = {TINY}, HUGE = {HUGE}\n")

    # DEFAULTS & CONVENTIONS - might be deprecated / replaced by the input dictionary!
    dinp = '.'
    dout = '.'
    name = 'config_out'
    sbox = '.box'
    sxyz = '.xyz'
    spdb = '.pdb'
    sgro = '.gro'
    ssml = '.sml'
    iext = sgro
    oext = sgro

    # GROMACS INPUT / OUTPUT
    finp = 'config_inp.gro'
    fout = 'config_out.gro'
    fwav = 'config_wav.xyz'
    fsml = 'smiles.sml'

    # DL_POLY INPUT / OUTPUT
    fcfg = 'CONFIG'
    #fhst = 'HISTORY'
    #ftrj = 'TRAJOUT'

    exts = [sgro, sxyz, ssml] #, spdb, sdlp, sdlm, sdpd]  # supported file extensions so far

    # INPUT RELATED - must be deprecated / replaced by the input dictionary!
    #npick  = 1       # number of molecular species to pick up from input
    #molid  = -1      # ID of molecule (residue) to pick up from input
    #molids = []      # IDs of molecules (residues) to pick up from input
    #resnm  = 'ANY'   # name of residue (molecule) to pick up from input
    #resnms = []      # list of residue (molecule) names to pick up from input
    mext   = []      # indices of backbone exterior atoms - 0 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    mint   = []      # indices of backbone interior atoms - 38 'C12' for SDS (CHARMM-36)
    fracs  = []      # list of fractions for multicomponent structures
    smiles = []      # SMILES style input for molecules to be generated from scratch (no input config file then!)
    is_smiles = False

    #AB: deprecated - removing atoms between two indices
    #mbeg = -1  # atoms exclusion range - beginning
    #mend = -1  # atoms exclusion range - end

    # OUTPUT RELATED - must be deprecated / replaced by the input dictionary!
    #shape = 'ring'  # name of the shape to create
    #nmols = 1       # number of molecules (residues) in the largest ring within a shape (structure)
    #nturn = 1       # number of rings / turns in a structure
    #nstep = 0       # number of layer steps per turn in a pitched band
    #alpha = 0.0     # initial azimuth for each molecule
    #theta = 0.0     # initial altitude for each molecule
    #rcav  = 0.1     # cavity radius
    #dimin = DMIN    # minimum distance between molecules = 0.5 nm by default
    #sbuff = BUFF    # solvation buffer size = 2.0 nm by default

    # LATTICE NUMBERS
    nlatt = 1  # N (cubic)
    nlatx = 1  # Nx
    nlaty = 1  # Ny
    nlatz = 1  # Nz

    # SWITCHES
    is_wav    = False
    is_box    = False  # read box/cell specs from a separate file (TODO)
    is_flatxz = False  # XZ-flattened initial orientation of each molecule
    is_revert = False  # reverse order of atom counting (as opposed to head-to-tail in amphiphiles)
    is_pinned = False  # pinned-through ball or vesicle (with holes on its sides: +/-X, +/-Y, +/-Z)
    is_random = False  # random placement of molecules in a ball or vesicle

    # DEFAULTS (for all the parameters with no user input):
    inputParams = {'directory' : {'input': '.', 'output': '.'},
                   'input'     : {'file': 'config_inp.gro'},
                   'output'    : {'file': 'config_out', 'extension': '.gro'},
                   'shape'     : {'type': 'ring', 'radius': 0.1, 'turns': 1},
                   'molecule'  : {'number': 1, 'indices': [-1], 'names': [], 'mring': 1},
                   'angle'     : {'alpha': 0.0, 'theta': 0.0},
                   'other'     : {'sbuff': BUFF, 'minDist': DMIN, 'mint': [], 'mext': [],
                                  'nstep': 0, 'nlatt': 1, 'nlatx': 1, 'nlaty': 1, 'nlatz': 1,
                                  'rev': False, 'pin': False, 'fxz': False, 'wav': False,
                                  'box': False, 'random': False}
                  }

    # SUPPORTED SHAPES
    shapes = ['ring', 'rod', 'ball', 'ves', 'balp', 'vesp', 'lat', 'lat2', 'lat3', 'smiles', 'waves']  #, 'band', 'mix'

    # ARGUMENTS & HELP - START

    hlp = help()
    tb  = beauty()

    if argv[1] in ('-g', '--gopt'):
        argv.pop(1)
        print(f"{sname}::main(): Using 'getopt' ...\n")

        if argv[1] in ('-h','--help'):
            hlp.show(sname)
            print(f"End of help (nothing done)")
            sys.exit(0)

        try:
            opts, args = getopt.getopt(argv[1:], "d:b:i:o:x:s:p:n:m:r:t:c:w:",
                         ["rev", "pin", "fxz", "smiles", "dio=", "box=", "inp=", "out=", "xout=", "frc=", "waves=",
                          "shape=", "npick=", "nmols=", "molids=", "rnames=", "turns=", "alpha=", "theta=", "dmin=",
                          "cavr=", "sbuff=", "mint=", "mext=", "rmb=", "rme=", "nl=", "nx=", "ny=", "nz="])  #, "tstep=" - deprecated
        except getopt.GetoptError:
            print(f"{sname}::main(): Too few options: " + argv + "\n")
            print(f"{sname}::main(): Try: " + sname + " --help\n")
            sys.exit(1)

        for opt, arg in opts:
            if opt in ("-d", "--dio"):
                dio = arg.split(',')
                if len(dio) > 1:
                    if len(dio) > 2:
                        print(f"\n{sname}::main(): More than two IO directory names given - only two are taken, the rest is ignored!\n")
                    inputParams['directory']['input'] = str(dio[0].rstrip())
                    inputParams['directory']['output'] = str(dio[1].rstrip())
                    print(f"{sname}::main(): Got dir_inp = '" + inputParams['directory']['input'] + "' =?= dir_out = '" + inputParams['directory']['output'] + "'")
                else:
                    inputParams['directory']['input'] = str(arg.rstrip()) # str(dio[0].rstrip())
                    inputParams['directory']['output'] = inputParams['directory']['input']
                    print(f"{sname}::main(): Got dir_inp = '" + inputParams['directory']['input'] + "' = dir_out = '" + inputParams['directory']['output'] + "'")
            elif opt in ("-b", "--box"):
                is_box = True
                inputParams['other']['box'] = arg.rstrip()  #AB: TODO - reading the box/cell specs from a separate file?
            elif opt in ("-i", "--inp"):
                inputParams['input']['file'] = arg.rstrip()
            elif opt in ("-o", "--out"):
                inputParams['output']['file'] = arg.rstrip()
            elif opt in ("-x", "--xout"):
                inputParams['output']['extension'] = arg.rstrip()
            elif opt in ("-s", "--shape"):
                inputParams['shape']['type'] = arg.rstrip()
            elif opt in ("-p", "--npick"):
                inputParams['molecule']['number'] = max(abs(int(arg)), 1)
            elif opt in ("-n", "--nmols"):
                inputParams['molecule']['mring'] = int(max(abs(int(arg)),1))
            elif opt in ("-m", "--molids"):
                inputParams['molecule']['indices'] = []
                idsl = arg.split(',')
                if len(idsl) > 1:
                    for idm in idsl:
                        inputParams['molecule']['indices'].append(max(abs(int(idm)), 0))
                else:
                    inputParams['molecule']['indices'].append(max(int(idsl[0]), 0))
            elif opt in ("-r", "--rnames"):
                names = arg.split(',')
                if len(names) > 1:
                    for nm in names:
                        inputParams['molecule']['names'].append(str(nm.rstrip()))
                else:
                    inputParams['molecule']['names'].append(str(names[0].rstrip()))
                if names == '***': #resnm = 'ALL'
                    inputParams['molecule']['names'].append('ALL')
            elif opt in ("-c", "--cavr"):
                inputParams['shape']['radius'] = float(arg)
            elif opt in ("-t", "--turns"):
                inputParams['shape']['turns'] = int(arg)

            #AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
            #elif opt in ("--tstep"):
            #    shape = 'ring'
            #    nstep = int(arg)
            #    if abs(nstep) > 0: shape = 'band'

            elif opt in ("--alpha"):
                inputParams['angle']['alpha'] = float(arg)
            elif opt in ("--theta"):
                inputParams['angle']['theta'] = float(arg)
            elif opt in ("--dmin"):
                inputParams['other']['minDist'] = float(arg)
            elif opt in ("--sbuff"):
                 inputParams['other']['sbuff'] = float(arg)
            elif opt in ("--fxz"):
                is_flatxz = True
            elif opt in ("--pin"):
                is_pinned = True
            elif opt in ("--rev"):
                is_revert = True
            elif opt in ("--frc"):
                is_random = True
                frclist = arg.strip().replace('[','').replace(']','').split(';')
                for frcl in frclist:
                    fracs.append([])
                    frcs = frcl.strip().replace('[','').replace(']','').split(',')
                    for frc in frcs:
                        fracs[-1].append(float(frc))
            elif opt in ("--mint"):
                nums = arg.split(',')
                for num in nums:
                    inputParams['other']['mint'].append(max(abs(int(num)), 0))
            elif opt in ("--mext"):
                nums = arg.split(',')
                for num in nums:
                    inputParams['other']['mext'].append(max(abs(int(num)), 0))
            elif opt in ("--nl"):
                inputParams['other']['nlatt'] = abs(int(arg))
                inputParams['other']['nlatx'] = nlatt
                inputParams['other']['nlaty'] = nlatt
                inputParams['other']['nlatz'] = nlatt
            elif opt in ("--nx"):
                inputParams['other']['nlatx'] = abs(int(arg))
            elif opt in ("--ny"):
                inputParams['other']['nlaty'] = abs(int(arg))
            elif opt in ("--nz"):
                inputParams['other']['nlatz'] = abs(int(arg))
            else:
                print(f"{sname}::main(): Unrecognised option(s): " + arg + "\n")
                print(f"{sname}::main(): Try: " + sname + " --help\n")
                sys.exit(1)

        # TODO: do it properly?..
        # AB: have to reassign the global based on the user input
        DMIN = inputParams['other']['minDist']

        if inputParams['shape']['radius'] < DMIN:
            print(f"{sname}::main(): Input cavity radius {inputParams['shape']['radius']} < {DMIN} nm - reset!\n")
            inputParams['shape']['radius'] = DMIN

        print(f"{sname}::main(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
              f" TINY = {TINY}, HUGE = {HUGE}\n")

    ### Mariam's Yaml input parsing code ###
    ### the rest has been adapted for using the input dictionary! ###

    elif argv[1] in ('-y', '--yaml'):

        # AB: making sure the PyYaml module is found and loading correctly!
        pyyaml = 'yaml'
        if pyyaml in sys.modules:
            print(f"{sname}::main(): {pyyaml!r} found in sys.modules - proceeding ...")
        elif (spec := importlib.util.find_spec(pyyaml)) is not None:
            # here we do the actual 'import module'
            #module = importlib.util.module_from_spec(spec)
            #sys.modules[pyyaml] = module
            #spec.loader.exec_module(module)
            yaml = importlib.util.module_from_spec(spec)
            sys.modules[pyyaml] = yaml
            spec.loader.exec_module(yaml)
            print(f"{sname}::main(): {pyyaml!r} has been successfully imported - proceeding ...")
        else:
            print(f"{sname}::main(): {pyyaml!r} module was not found! - FULL STOP!!!")
            print(f"{sname}::main(): Please use command line options instead!..")
            sys.exit(0)

        # Check for flag, and if the third argument is a yaml file, read it
        if ('.yaml') or ('.yml') in argv[2]:
            with open(argv[2], 'r') as file:
                #argd = module.safe_load(file) # don't use same variable names as previous (argv, args, opts)
                argd = yaml.safe_load(file) # don't use same variable names as previous (argv, args, opts)
                if len(argd['directory']) == 1:
                    argd['directory']['output'] = argd['directory']['input']
                print(f"{sname}::main(): argd = {argd}")
        else:
            print(f"{sname}::main(): YAML input file '{argv[2]}' not found")

        # Iterate over each category and option in argd
        # If the category and/or option exist/have a value in inputParams, update the value in inputParams with argd's value
        for categ, opt in argd.items():
            if categ not in inputParams:
                inputParams[categ] = opt
            for opt, val in argd[categ].items():
                if opt not in inputParams[categ]: #May need to alter so that argd cannot add new options that don't exist
                    inputParams[categ][opt] = val
                    print("key", opt, val)
                else:
                    inputParams[categ][opt] = val

        if len(inputParams['molecule']['indices']) == 0:
            inputParams['molecule']['indices'] = list(inputParams['molecule']['indices'])

        inputParams['molecule']['names'] = [inputParams['molecule']['names']]
        print("NAMES:", inputParams['molecule']['names'])

        if inputParams['molecule']['names'] == '***':
            inputParams['molecule']['names'] = 'ALL'

        DMIN = inputParams['other']['minDist']

        inputParams['molecule']['number'] = max(abs(int(inputParams['molecule']['number'])), 1)

        #inputParams['molecule']['mring'] = int(inputParams['molecule']['mring'])

        if inputParams['molecule']['names'] == ['***']:
            inputParams['molecule']['names'] = ['ALL']

        if inputParams['shape']['radius'] < DMIN:
            print(f"{sname}::main(): Input cavity radius < " + str(DMIN) + " nm - reset!\n")
            inputParams['shape']['radius'] = DMIN

        print(f"{sname}::main(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
              f" TINY = {TINY}, HUGE = {HUGE}\n")

### Mariam's Yaml input parsing code ###

    else:
        #argv.pop(1)
        #print(f"{sname}::main(): Using 'argparser' ...\n")

        if argv[1] in ('-h','--help'):
            hlp.header()
        parser = argparse.ArgumentParser(prog=sname,
                                         usage=tb.BOLD + sname + " -i <INP> -o <OUT> -s <SHAPE> [options]" + tb.END,
                                         description=None,
                                         epilog="End of help (nothing done)")

        # IO
        parser.add_argument('-g','--gopt', action="store_false", required=False,
                            help=hlp.GETOPT) #"switch to use 'getopt' for parsing the sname arguments")
        # verbosity
        parser.add_argument("-v","--verbose", action="store_true", required=False,
                            help=hlp.VERBOSE) #"verbosity switch [OFF]") # a switch

        parser.add_argument('-d','--dio', default='.', required=False, metavar='IODIR',
                            help=hlp.DIRIO) #"directory(ies) for input/output files {'.'*}")
        # parser.add_argument('-d','--dio', default=['.', '.'], required=False, metavar='IODIR',
        #                     help=hlp.DIRIO) #"directory(ies) for input/output files {'.'*}")
        parser.add_argument('-b','--box', default='shape.box', required=False, metavar='IBOX',
                            help=hlp.BOXINP) #"input file specifying box dimensions (3 values) or cell matrix (9 values) "
                                 #"{shape.box*/<name>.box}")
        parser.add_argument('-i','--inp', default='config_inp.gro', required=True, metavar='IFILE',
                            help=hlp.FINAME) ##"input configuration file containing molecule(s) coordinates "
                                 #"{config_inp.gro*/<name>.gro/<name>.xyz}")
        parser.add_argument('-o', '--out', default='config_out', required=True, metavar='ONAME',
                            help=hlp.FONAME) #"'base_name' of the output configuration file without extension {config_out*}")
        parser.add_argument('-x', '--xout', default='.gro', required=False, metavar='OEXT',
                            help=hlp.FOEXT) #"output file extension {.gro*/.xyz/.pdb?}")
        # parameters
        #shapes = ['ring', 'rod', 'band', 'ball', 'ves', 'balp', 'vesp', 'mix', 'lat', 'lat2', 'lat3']
        parser.add_argument('-s', '--shape', default='ring', required=True,
                            help=hlp.SHAPE) #"shape of the output structure to create {ring*/rod/band/ball/ves/balp/vesp/mix/lat/lat2/lat3}")
        parser.add_argument("-p", "--npick", type=int, default=1,
                            help=hlp.NPICK) #"number of molecules (residues) to pick up from input")
        parser.add_argument("-m", "--molids", default='-1',
                            help=hlp.MOLIDS) #"list of molecule indices to pick up from input {1*/2,5/etc}")
        parser.add_argument('-r', '--rnames', default='ANY', required=False,
                            help=hlp.RNAMES) #"list of molecule names to pick up from input {ALL/ANY/SDS,CTAB/etc}")
        parser.add_argument("-n", "--nmols", type=int, default=1,
                            help=hlp.NMOLS) #"number of molecules in the largest ring within the output structure (>9)")
        parser.add_argument("-c", "--cavr", type=float, default=0.0,
                            help=hlp.CAVR) #"radius of internal cavity {1.0*}")
        parser.add_argument("-t", "--turns", type=int, default=1,
                            help=hlp.TURNS) #"number of full 'turns' in a 'rod', i.e. stack of rings {1*}")

        #AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
        #parser.add_argument("--tstep", type=int, default=1,
        #                    help=hlp.TSTEP) #"number of 'steps' (open rings) per 'turn' in a 'rod' or a pitched 'band' {1*}")

        parser.add_argument("--alpha", type=float, default=0.0,
                            help=hlp.ALPHA) #"initial azimuth for each molecule in degrees {0.0*}")
        parser.add_argument("--theta", type=float, default=0.0,
                            help=hlp.THETA) #"initial altitude for each molecule in degrees {0.0*}")
        parser.add_argument("--sbuff", type=float, default=2.0,
                            help=hlp.SBUFF) #
        parser.add_argument("--dmin", type=float, default=0.5,
                            help=hlp.DMIN) #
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
                    print(f"\n{sname}::main(): More than two IO directory names given - "
                          f"only two are taken, the rest is ignored!\n")
                inputParams['directory']['input'] = str(dio[0].rstrip())
                inputParams['directory']['output'] = str(dio[1].rstrip())
                print(f"{sname}::main(): Got dir_inp = '" + inputParams['directory']['input'] + "' = dir_out = '" + inputParams['directory']['output'] + "'")
            else:
                inputParams['directory']['input'] = str(args.dio.rstrip())
                inputParams['directory']['output'] = inputParams['directory']['input']
                print(f"{sname}::main(): Got dir_inp = '" + inputParams['directory']['input'] + "' = dir_out = '" + inputParams['directory']['output'] + "'")

        if args.box :  # opt in ("-b", "--box"):
            is_box = True
            fbox = args.box.rstrip()  #AB: TODO - reading the box/cell specs from a separate file?

        if args.inp :  # opt in ("-i", "--inp"):
            inputParams['input']['file'] = args.inp

        if args.out :  # opt in ("-o", "--out"):
            inputParams['output']['file'] = args.out.rstrip()

        if args.xout : #  opt in ("-x", "--xout"):
            inputParams['output']['extension'] = args.xout.rstrip()

        if args.shape :  # elif opt in ("-s", "--shape"):
            inputParams['shape']['type'] = args.shape.rstrip()

        if args.npick :  # elif opt in ("-p", "--npick"):
            inputParams['molecule']['number'] = max(abs(int(args.npick)), 1)

        if args.nmols :  # elif opt in ("-n", "--nmols"):
            inputParams['molecule']['mring'] = max(abs(int(args.nmols)),1)

        if args.molids :  # elif opt in ("-m", "--molids"):
            inputParams['molecule']['indices'] = []
            idsl = args.molids.split(',')

            # original version (upon amending for the input dictionary):
            # if len(idsl)>1:
            #     #molid = max(abs(int(idsl[0])), 0)
            #     for id in idsl:
            #         molids.append(max(abs(int(id)), 0))
            # #else:
            # #    molid = max(abs(int(args.molids[0])), 0)

            if len(idsl) > 1:
                # molid = max(abs(int(idsl[0])), 0)
                for idm in idsl:
                    # molids.append(max(abs(int(idm)), 0))
                    inputParams['molecule']['indices'].append(max(abs(int(idm)), 0))
            else:
                inputParams['molecule']['indices'].append(max(int(idsl[0]), 0))

            print("moldis = ", inputParams['molecule']['indices'], args.molids)

        if args.rnames :  # elif opt in ("-r", "--rnames"):
            names = args.rnames.split(',')
            if len(names) > 1:
                for nm in names:
                    inputParams['molecule']['names'].append(str(nm.rstrip()))
            else:
                inputParams['molecule']['names'].append(str(names[0].rstrip()))
            if names == '***':  # resnm = 'ALL'
                inputParams['molecule']['names'].append('ALL')

        # TODO: do it poprerly?..
        # AB: have to reassign the global based on the user input
        DMIN = args.dmin

        if args.cavr :  # elif opt in ("-c", "--cavr"):
            inputParams['shape']['radius'] = float(args.cavr)
            if inputParams['shape']['radius'] < DMIN:
                print(f"{sname}::main(): Input cavity radius < " + str(DMIN) + " nm - reset!\n")
                inputParams['shape']['radius'] = DMIN

        print(f"{sname}::main(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
              f" TINY = {TINY}, HUGE = {HUGE}\n")

        if args.turns :  # elif opt in ("-t", "--turns"):
            inputParams['shape']['turns'] = args.turns #  int(args.turns)

        # AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
        #if args.tstep :  # elif opt in ("--tstep"):
        #    #shape = 'ring'
        #    nstep = int(args.tstep)
        #    if abs(nstep) > 0: shape = 'band'

        if args.alpha :  # elif opt in ("--alpha"):
            inputParams['angle']['alpha'] = float(args.alpha)

        if args.theta :  # elif opt in ("--theta"):
            inputParams['angle']['theta'] = float(args.theta)

        if args.sbuff :  # elif opt in ("--sbuff"):
            inputParams['other']['sbuff'] = float(args.sbuff)

        if args.fxz :  # elif opt in ("--fxz"):
            is_flatxz = True

        if args.pin :  # elif opt in ("--pin"):
            is_pinned = True

        if args.rev :  # elif opt in ("--rev"):
            is_revert = True

        if args.mint :  # elif opt in ("--mint"):
            inputParams['other']['mint'] = args.mint.split(',')
            # if len(nums)>1:
            #     for num in nums:
            #         mint.append(max(abs(int(num)), 0))
            # else:
            #     mint.append(max(abs(int(args.mint)), 0))

        if args.mext :  # elif opt in ("--mext"):
            inputParams['other']['mext'] = args.mext.split(',')
            # if len(nums)>1:
            #     for num in nums:
            #         mext.append(max(abs(int(num)), 0))
            # else:
            #     mext.append(max(abs(int(args.mext)), 0))

        if args.nl :  # elif opt in ("--nl"):
            inputParams['other']['nlatt'] = abs(args.nl) #abs(int(args.nl))
            inputParams['other']['nlatx'] = inputParams['other']['nlatt']
            inputParams['other']['nlaty'] = inputParams['other']['nlatt']
            inputParams['other']['nlatz'] = inputParams['other']['nlatt']

        if args.nx :  # elif opt in ("--nx"):
            inputParams['other']['nlatx'] = abs(args.nx) #abs(int(args.nx))

        if args.ny :  # elif opt in ("--ny"):
            inputParams['other']['nlaty'] = abs(args.ny) #abs(int(args.ny))

        if args.nz :  # elif opt in ("--nz"):
            inputParams['other']['nlatz'] = abs(args.nz) #abs(int(args.nz))

        if args.verbose:
            print(f"{sname}::main(): Verbose mode is ON")
        else:
            print(f"{sname}::main(): Verbose mode is OFF")

    # ARGUMENTS & HELP - END
    # ARGUMENTS ANALYSIS - START

    print(f"{sname}::main(): Parsing the arguments, options and parameters - DONE\n")

    if inputParams['shape']['type'] not in shapes:
        print(f"{sname}::main(): Unrecognised option for shape: " + inputParams['shape']['type'] + "\n")
        print(f"{sname}::main(): Try: " + sname + " --help\n")
        sys.exit(1)

    ishape = 1  # ring
    if inputParams['shape']['type'] == 'rod':  ishape = 2
    if inputParams['shape']['type'] == 'ball': ishape = 3
    if inputParams['shape']['type'] == 'balp': ishape =-3
    if inputParams['shape']['type'] == 'mix':  ishape = 4
    if inputParams['shape']['type'] == 'ves':  ishape = 5
    if inputParams['shape']['type'] == 'vesp': ishape =-5
    if inputParams['shape']['type'] == 'lat':  ishape = 6
    if inputParams['shape']['type'] == 'lat2': ishape =-6
    if inputParams['shape']['type'] == 'lat3': ishape = 7
    if inputParams['shape']['type'] == 'waves': ishape = -2
    if inputParams['shape']['type'] == 'smiles': ishape = -1
    if abs(ishape) > 5 or ishape in {4, -1}:
        is_random = False
        fracs = []

    if abs(ishape) == 3 or abs(ishape) == 5 or ishape == 2:
        is_pinned = (ishape < 0)
        ishape = abs(ishape)
        if inputParams['molecule']['number'] < 2:
            inputParams['shape']['radius'] = max(inputParams['shape']['radius'], DMIN * abs(inputParams['molecule']['number']) / TwoPi)  # min radius of the interior surface
            inputParams['molecule']['number'] = int(inputParams['shape']['radius'] * TwoPi / DMIN)
        else:
            inputParams['molecule']['number'] = max(abs(inputParams['molecule']['number']), 1)
    else:
        inputParams['molecule']['number'] = max(abs(inputParams['molecule']['number']), 1)

    iext = inputParams['input']['file'][-4:]
    print(f"{sname}::main(): Input file extension: '" + iext + "'\n")
    if (iext not in exts) and inputParams['input']['file'] != 'CONFIG-MOL':
        if iext[1] == '.':
            print(f"{sname}::main(): Unsupported input extension: '" + iext + "' [.xyz/.pdb/.gro; N/A for DL_POLY CONFIG]\n")
        else:
            print(f"{sname}::main(): Unsupported input file-name: '" + inputParams['input']['file'] + "' [no extension => DL_POLY 'CONFIG-MOL']\n")
        sys.exit(2)
    # else :
    #   print(f"{sname}::main(): Using input file: '"+finp+"'\n")

    if iext == ssml:
        if ishape == -1:
            is_smiles = True
        else:
            print(f"{sname}::main(): Unsupported input file-name: '" + inputParams['input']['file'] +
                  "' for shape '"+ inputParams['molecule']['shape'] +"' - try '-i smiles.sml -s smiles' ...\n")
            sys.exit(2)

    print(f"{sname}::main(): Requested molecule names and ids: {inputParams['molecule']['names']} -> {inputParams['molecule']['names']} & "
          f"{inputParams['molecule']['indices']} -> {inputParams['molecule']['indices']} ({inputParams['molecule']['number']})\n")

    print(f"{sname}::main(): Requested molecule 'bone' indices: {mint} ... {mext} & "
          f"({inputParams['molecule']['number']})\n")

    if inputParams['molecule']['number'] != len(inputParams['molecule']['names']) or inputParams['molecule']['number'] != len(inputParams['molecule']['indices']):
        mpick = max(len(inputParams['molecule']['names']), len(inputParams['molecule']['indices']))
        print(f"{sname}::main(): Number of requested unique molecules ({inputParams['molecule']['number']}) =/= "
              f"number of given molecule names ({len(inputParams['molecule']['names'])}) or "
              f"number of given molecule indices ({len(inputParams['molecule']['indices'])}) - setting it to {mpick}")
        inputParams['molecule']['number'] = mpick
        #sys.exit(1)

    fmax  = 0
    msurf = len(fracs)
    if msurf > 2:
        print(f"\n{sname}::main(): Surfaces with {msurf} layers (leaflets) > 2 are not supported yet - FULL STOP!!!")
        sys.exit(1)
    elif msurf > 0:
        fmax = max([ len(frcs) for frcs in fracs ])
        if fmax > inputParams['molecule']['number']:
            print(f"{sname}::main(): Max number of species' fractions ({fmax}) > "
                  f"number of species to be picked ({inputParams['molecule']['number']}) - FULL STOP!!!")
            sys.exit(1)
        fmin = min([ len(frcs) for frcs in fracs ])
        if fmin > 0:
            for frcs in fracs:
                fsum = 0
                for frc in frcs:
                    fsum += frc
                frcs[0] /= fsum
                for i in range(1, len(frcs)):
                    frcs[i] = frcs[i-1] + frcs[i]/fsum
            print(f"{sname}::main(): Species' fractions from input = {fracs} / {[ sum(frcs) for frcs in fracs ]}")
        else:
            print(f"{sname}::main(): Min number of species' fractions ({fmin}) < 2 "
                  f"does not make sense for random placement ({inputParams['molecule']['number']}) - FULL STOP!!!")
            sys.exit(1)
    else:
        msurf = 1
        print(f"\n{sname}::main(): Number of layers to generate msurf = {msurf} {len(fracs)} -> {fracs} ...")
    #print("number:", inputParams['molecule']['number'])
    mpick = inputParams['molecule']['number']-1
    if is_random:
        mpick = -mpick

    setname = ''
    unique = []
    for rnm in inputParams['molecule']['names']:
        if rnm not in unique:
            setname += rnm+'-'
            unique.append(rnm)
    resnm = setname[:-1]
    #inputParams['molecule']['names'] = setname[:-1]

    mols_in = []
    print(f"{sname}::main(): Created {mols_in} - empty input list of species")
    mols_out = []
    print(f"{sname}::main(): Created {mols_out} - empty (output) list of species")
    if not is_smiles:
        for i in range(inputParams['molecule']['number']):
            #mols_out.append(MolSet(0, 0, sname=setname[:-1], stype='output'))
            mols_out.append(MolSet(0, 0, sname=inputParams['molecule']['names'], stype='output'))
            print(f"{sname}::main(): Added {mols_out[i]} to the output list of species")

    if inputParams['molecule']['number'] > 1:
        #if npick != len(mint):
        #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
        #          f"number of 'bone' internal indices ({len(mint)})")
        #    sys.exit(1)
        #if npick != len(mext):
        #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
        #          f"number of 'bone' external indices ({len(mext)})")
        #    sys.exit(1)
        if abs(ishape) > 5:
            name = name + '_' + inputParams['shape']['type'] + '_' + str(nlatx) + 'x' + str(nlaty) + 'x' + str(nlatz)
        elif ishape in {-1,-2}:
            name = name + '_' + inputParams['shape']['type'] + '_' + resnm + '_' + str(inputParams['molecule']['number'])
            #name = name + '_' + inputParams['shape']['type'] + '_' + inputParams['molecule']['names'] + '_' + str(inputParams['molecule']['number'])
        else:
            name = name + '_' + inputParams['shape']['type'] + '_' + resnm + '_' + str(inputParams['molecule']['number']) + '-' + str(inputParams['molecule']['number'])
            #name = name + '_' + inputParams['shape']['type'] + '_' + inputParams['molecule']['names'] + '_' + str(inputParams['molecule']['number']) + '-' + str(inputParams['molecule']['number'])
    elif ishape in {-1,-2}:
        name = name + '_' + inputParams['shape']['type'] + '_' + resnm
        #name = name + '_' + inputParams['shape']['type'] + '_' + inputParams['molecule']['names']
    elif abs(ishape) > 5:
        name = name + '_' + inputParams['shape']['type'] + '_' + str(nlatx) + 'x' + str(nlaty) + 'x' + str(nlatz)
    else:
        name = name + '_' + inputParams['shape']['type'] + '_' + resnm + '-' + str(inputParams['molecule']['number'])
        #name = name + '_' + inputParams['shape']['type'] + '_' + inputParams['molecule']['names'] + '-' + str(inputParams['molecule']['number'])

    if is_flatxz:
        name = name + '-fxz'
    if is_revert:
        name = name + '-rev'
    if is_random:
        name = name + '-frc'
    if is_pinned:
        name = name + '-pin'

    if inputParams['shape']['turns'] == -1: inputParams['shape']['turns'] = 1
    if inputParams['shape']['turns'] > 1:
        name = name + '_ndte-' + str(inputParams['shape']['turns'])
    elif inputParams['shape']['turns'] < -1:
        name = name + '_ndto-' + str(abs(inputParams['shape']['turns']))
        inputParams['other']['nstep'] = 0

    if inputParams['other']['nstep'] > 0:
        name = name + '_nstu-' + str(inputParams['other']['nstep'])
    elif inputParams['other']['nstep'] < 0:
        name = name + '_nstd-' + str(abs(inputParams['other']['nstep']))

    if inputParams['angle']['alpha'] > TINY:
        name = name + '_azml-' + str(inputParams['angle']['alpha'])
    elif inputParams['angle']['alpha'] < -TINY:
        name = name + '_azmr-' + str(abs(inputParams['angle']['alpha']))
    else:
        inputParams['angle']['alpha'] = 0.0

    if inputParams['angle']['theta'] > TINY:
        name = name + '_altu-' + str(inputParams['angle']['theta'])
    elif inputParams['angle']['theta'] < -TINY:
        name = name + '_altd-' + str(abs(inputParams['angle']['theta']))
    else:
        inputParams['angle']['theta'] = 0.0


    fout = str(inputParams['output']['file'] + inputParams['output']['extension'])

    if len(inputParams['output']['extension']) < 1:
        inputParams['output']['extension'] = fout[-4:]
        if '.' not in inputParams['output']['extension']:
            inputParams['output']['extension'] = ''

    if len(inputParams['output']['extension']) > 0 and (inputParams['output']['extension'] not in exts):
        print(f"{sname}::main(): Unsupported output extension: '" + inputParams['output']['extension'] + "' [.xyz/.pdb/.gro; N/A for DL_POLY CONFIG]\n")
        sys.exit(3)
    elif len(inputParams['output']['extension']) < 1 and fout != 'CONFIG':
        print(f"{sname}::main(): Unsupported output file-name: '" + fout + "' [no extension => DL_POLY 'CONFIG']\n")
        sys.exit(3)
    # else :
    #   print(f"{sname}::main(): Using output file: '"+fout+"' (extension: '"+oext+"')\n")

    # ARGUMENTS ANALYSIS - END

    ierr  = 0
    matms = 0
    natms = 0
    mmols = 0
    sbuff = inputParams['other']['sbuff']

    gbox = []
    cell = []
    mesh = []

    rems_inp = []

    if os.path.isdir(inputParams['directory']['input']):

        dfinp = str(inputParams['directory']['input'] + '/' + inputParams['input']['file'])
        dfout = str(inputParams['directory']['output'] + '/' + fout)

        if os.path.isfile(dfinp):

            print(f"{sname}::main(): Doing: input '" + inputParams['input']['file'] + "' => output '" + fout + "'\n")

            # Reading input for molecules

            if is_smiles:
                snames = []

                fsml = smlFile(dfinp)
                fsml.readInSmiles(rems_inp, smiles, snames, gbox, inputParams['molecule']['names'], inputParams['molecule']['indices'])

                #dbkinks = []  # list of elements that can produce 'kinks' due to double bounds
                dbkinks = ['C','O','P']
                if len(dbkinks) > 0:
                    print(f"{sname}::main(): Will generate molecules from scratch with SMILES: {smiles} "
                          f"with double bond 'kinks' for atoms {dbkinks}\n")
                else:
                    print(f"{sname}::main(): Will generate molecules from scratch with SMILES: {smiles} "
                          f"without double bond 'kinks'\n")

                for i in range(len(smiles)):
                    smile = ''
                    if isinstance(smiles[i], list):
                        for j in range(len(smiles[i])):
                            smile = smiles[i][j][0]
                            smlnm = smiles[i][j][1]
                            chemf = smiles[i][j][2]

                            if j == 0:
                                mols_out.append(MolSet(0, 0, sname=smlnm, stype='output'))
                                print(f"{sname}::main(): Added {mols_out[i]} to the output list of species")

                            print(f"\n{sname}::main(): Calling  Smiles().getMolecule('{smile}', '{smlnm}') ...\n")
                            mols_out[i].addItem(Smiles(smile = smile, name = smlnm).getMolecule(smile = smile,
                                                                                                aname = smlnm[:5],
                                                                                                sdkinks = dbkinks,
                                                                                                putHatoms = True,
                                                                                                verbose = False))
                            print(f"\n{sname}::main(): Added new molecule {i} based on SMILES '{smile}' - \n"
                                  f" name = '{mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(mols_out[i][-1])}) ...\n")
                    else:
                        smile = smiles[i][0]
                        smlnm = smiles[i][1]
                        chemf = smiles[i][2]

                        mols_out.append(MolSet(0, 0, sname=smlnm, stype='output'))
                        print(f"{sname}::main(): Added {mols_out[i]} to the output list of species")

                        print(f"\n{sname}::main(): Calling  Smiles().getMolecule('{smile}', '{smlnm}') ...\n")
                        mols_out[i].addItem(Smiles(smile = smile, name = smlnm).getMolecule(smile = smile,
                                                                                            aname = smlnm[:5],
                                                                                            sdkinks = dbkinks,
                                                                                            putHatoms = True,
                                                                                            verbose = False))
                        print(f"\n{sname}::main(): Added new molecule {i} based on SMILES '{smile}' - \n"
                              f" name = '{mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(mols_out[i][-1])}) ...\n")

                if fout[-4:] == sgro:
                    for mset in mols_out:
                        for mol in mset:
                            for atom in mol.items:
                                rvec = atom.getRvec()*0.1
                                atom.setRvec(rvec, be_verbose=True)
                    rem = "GRO coords for molecule set " + setname[:-1] + " from SMILES"
                    cbox = Vec3(10.0, 10.0, 10.0)
                    fgrow = iogro.groFile(dfout, 'w')
                    fgrow.writeOutMols(rem, cbox, mols_out)

                #AB: for now we only read-in SMILES and write-out coords accordingly
                sys.exit(0)

            elif inputParams['input']['file'][-4:] == sgro:

                fgro = iogro.groFile(dfinp)
                fgro.readInMols(rems_inp, mols_in, gbox, tuple(inputParams['molecule']['names']), tuple(inputParams['molecule']['indices']))

                if len(mint) < len(mols_in):
                    mint.clear()
                if len(mext) < len(mols_in):
                    mext.clear()
                if ishape != 4 and abs(ishape) < 6:
                    for m in range(len(mols_in)):
                      for n in range(len(mols_in[m])):
                        if mols_in[m][n].name in inputParams['molecule']['names']:
                            if len(mint) < m+1 :  # len(mols_in) :
                                mend = mols_in[m][n].nitems-1
                                for ia in range(mols_in[m][n].nitems):
                                    if mols_in[m][n][mend-ia].name[0] in {'C', 'N', 'S'}:
                                        mend -= ia
                                        break
                                mint.append(mend)
                            if len(mext) < m+1 :  # len(mols_in):
                                mbeg = 1
                                for ia in range(mols_in[m][n].nitems):
                                    if mols_in[m][ia].name[0] in {'S','C','N'}:
                                        mbeg = ia
                                        break
                                mext.append(mbeg)
                            if mint[m] < mext[m]:
                                mend = mext[m]
                                mext[m] = mint[m]
                                mint[m] = mend
                                is_revert = not is_revert
                            mols_in[m][n].setBoneBeg(mext[m])
                            mols_in[m][n].setBoneEnd(mint[m])
                        elif mols_in[m][n].name == 'SDS':
                            mols_in[m][n].setBoneBeg(5)  # for SDS
                            mols_in[m][n].setBoneEnd(38) # for SDS
                        elif mols_in[m][n].name == 'CTA':
                            mols_in[m][n].setBoneBeg(16) # for CTAB10
                            mols_in[m][n].setBoneEnd(40) # for CTAB10
                        if mols_in[m][n].getBoneBeg() > mols_in[m][n].getBoneEnd():
                            mend = mols_in[m][n].getBoneBeg()
                            mols_in[m][n].setBoneBeg(mols_in[m][n].getBoneEnd())
                            mols_in[m][n].setBoneEnd(mend)
                        mols_in[m][n].setBoneOrder(is_revert)

                    print(f"{sname}::main(): Read-in molecule 'bone' indices: {mint} ... {mext} ->  "
                          f"{str([mol.getBoneInt() for mols in mols_in for mol in mols])} ... "
                          f"{str([mol.getBoneExt() for mols in mols_in for mol in mols])} & "
                          f"({inputParams['molecule']['number']} / {mpick})\n")

                print(f"{sname}::main(): Read-in {mols_in}")

                mmols = len(mols_in)
                if mmols > 0:
                    print(f"{sname}::main(): Read-in M_mols = " + str(mmols) +
                        ", Mol_Names = " + str([mol.name for mol in mols_in[:]]) +
                        ", N_mols = " + str([len(molset) for molset in mols_in]) +
                        ", N_atms = " + str([len(molset[0]) for molset in mols_in]) +
                        ", M_atms = " + str(sum(len(mols) for molset in mols_in for mols in molset)) + "\n")

                hbox = 0.0
                hmax = 0.0
                if len(gbox) > 0:
                    hbox = npy.array(gbox) * 0.5
                    hmax = npy.amax(hbox)
                    print(f"{sname}::main(): Read-in GRO box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox))  # +"\n")
                    is_box = True
                    if not is_box:
                        gbox[0] = 0.0
                        gbox[1] = 0.0
                        gbox[2] = 0.0

                    print(f"{sname}::main(): Read-in INI box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox) + "\n")

            elif inputParams['input']['file'][-4:] == sxyz:
                #TODO - REFACTOR in new style (no arrays but objects)

                # atms_inp = []
                # atms_inp.append([])
                # axyz_inp = []
                # axyz_inp.append([] * 3)
                # atms_out = []
                # atms_out.append([])
                # axyz_out = []
                # axyz_out.append([] * 3)

                atms_inp = []
                atms_inp.append([])
                axyz_inp = []
                axyz_inp.append([] * 3)
                print(f"{sname}::main(): Created atms_inp of " + str(len(atms_inp)) + " item(s) & axyz_inp of " + \
                      str(len(axyz_inp)) + " item(s) x " + str(axyz_inp[len(axyz_inp) - 1]) + "\n")

                read_mol_xyz(dfinp, rems_inp, atms_inp, axyz_inp)

                matms = len(atms_inp)
                natms = matms

            # elif finp[-4:]==spdb :

            # read_mol_pdb(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resname=resnm, resid=molid)

            # elif finp=='CONFIG-MOL' :

            # read_mol_dlp(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resname=resnm, resid=molid)

            else:
                print(f"{sname}::main(): Unrecongnised input format: '" +
                      fout + "' [no extension => DL_POLY CONFIG]\n")
                sys.exit(2)

            # Shaping up and writing output for a set of molecules

            if fout[-4:] == sgro:
                # print(f"{sname}::main(): GRO input '"+finp+"' => GRO output '"+fout+"'\n")

                rem = rems_inp[0]
                rmin = max(inputParams['shape']['radius'], DMIN * inputParams['molecule']['mring'] / TwoPi)  # min radius of the interior surface
                sbuff = inputParams['other']['sbuff']

                print(f"{sname}::main(): Using Dmin = '" + str(DMIN) + "' for min C-atom separation")  # \n")
                print(f"{sname}::main(): Using Rmin = '" + str(rmin) + "' for internal radius")  # \n")
                print(f"{sname}::main(): Using Rbuf = '" + str(sbuff) + "' for solvation buffer \n")

                if ishape == -2:  # surface placement

                    atms_inp = []
                    axyz_inp = []
                    print(f"{sname}::main(): Created atms_inp of " + str(len(atms_inp)) + " item(s) & axyz_inp of " + \
                          str(len(axyz_inp)) + " item(s) x 3\n")

                    dfinp = str(inputParams['directory']['input'] + '/' + fwav)
                    read_mol_xyz(dfinp, rems_inp, atms_inp, axyz_inp)

                    matms = len(atms_inp)
                    natms = len(axyz_inp)

                    print(f"{sname}::main(): Total number of mesh atoms  = {matms} read-in from '{dfinp}'")
                    print(f"{sname}::main(): Total number of mesh points = {natms} read-in from '{dfinp}'")

                    dimin = 7.0  # Angstroem
                    DMIN2 = dimin*dimin
                    DMIN4 = 0.25 # nm
                    atms_inc = []
                    axyz_inc = []
                    mmols = len(mols_in)
                    print(f"\n{sname}::main(): Total # mols = {mmols}  with # atoms = {len(mols_in[m][0].items)} "
                          f"read-in from input")

                    xmin = HUGE
                    ymin = HUGE
                    zmin = HUGE
                    xmax = -HUGE
                    ymax = -HUGE
                    zmax = -HUGE

                    print(f"\n{sname}::main(): Number of layers to generate msurf = {msurf} ...")

                    natms = 0
                    latms = 0
                    for ia in range(0,matms,3):
                        is_inc = True
                        for ib in range(len(axyz_inc)):
                            dxyz2 = (axyz_inp[ia][0]-axyz_inc[ib][0])**2 + \
                                    (axyz_inp[ia][1]-axyz_inc[ib][1])**2 + \
                                    (axyz_inp[ia][2]-axyz_inc[ib][2])**2
                            if is_inc and dxyz2 < DMIN2:
                                is_inc = False
                                break
                        if is_inc:
                            latms += 1
                            atms_inc.append(atms_inp[ia])
                            axyz_inc.append(axyz_inp[ia])
                            for isf in range(msurf):
                                mplace = 1
                                if len(fracs) > 0: mplace = len(fracs[isf])
                                if latms == 1:
                                    print(f"\n{sname}::main(): ... generating layer {isf} with mplace = {mplace} ...")
                                iam = ia
                                iap = ia + isf + 1
                                if isf > 0:
                                    iam  = iap
                                    iap -= 1
                                    atms_inc.append(atms_inp[iam])
                                    axyz_inc.append(axyz_inp[iam])
                                else:
                                    atms_inc.append(atms_inp[iap])
                                    axyz_inc.append(axyz_inp[iap])
                                tvec = Vec3(axyz_inp[iap][0]-axyz_inp[iam][0],
                                            axyz_inp[iap][1]-axyz_inp[iam][1],
                                            axyz_inp[iap][2]-axyz_inp[iam][2])
                                m = 0
                                if mplace > 1:
                                    frnd = random.random()
                                    while frnd > fracs[0][m]:
                                        m += 1

                                mols_in[m][0].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_revert,
                                                               be_verbose=True)
                                mint = mols_in[m][0].bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
                                mext = mols_in[m][0].bone_ext  # index of backbone exterior atom - 0 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
                                vec0 = npy.array([axyz_inp[iap][0],axyz_inp[iap][1],axyz_inp[iap][2]]) / 10.0  # nm

                                vec0 -= tvec.arr3()*DMIN4/tvec.norm()
                                latms2 = latms/2
                                if (latms2 - int(latms2)) > 0.0:
                                    vec0 -= tvec.arr3()*DMIN4*0.5/tvec.norm()

                                mlast = len(mols_out[m].items)
                                mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_in[m].name, atype='output'))
                                iatms = len(mols_in[m][0].items)
                                for i in range(iatms):
                                    vec2 = mols_in[m][0].items[i].rvec.arr3() - mols_in[m][0].items[mext].rvec.arr3()
                                    vec1 = vec2 + vec0
                                    if xmin > vec1[0] : xmin = vec1[0]
                                    if ymin > vec1[1] : ymin = vec1[1]
                                    if zmin > vec1[2] : zmin = vec1[2]
                                    if xmax < vec1[0] : xmax = vec1[0]
                                    if ymax < vec1[1] : ymax = vec1[1]
                                    if zmax < vec1[2] : zmax = vec1[2]
                                    # add new molecule to the output
                                    mols_out[m].items[mlast].addItem(
                                        Atom(aname=mols_in[m][0].items[i].name, atype=mols_in[m][0].items[i].type,
                                             aindx=natms, arvec=list(vec1)))
                                    #print(f"{sname}:: Added {mols_out[m].items[mlast].items[-1]}")
                                    natms += 1

                    matms = len(atms_inc)
                    print(f"\n{sname}::main(): Total number of mesh points = {len(axyz_inc)} included from '{dfinp}'\n")
                    print(f"\n{sname}::main(): Total number of mesh atoms  = {len(atms_inc)} included from '{dfinp}'\n")
                    print(f"\n{sname}::main(): Total number of mols atoms  = {natms} generated for '{dfinp}'\n")

                    fname = 'config-waves_n'+str(natms)+'.xyz'
                    fmode = 'w'
                    fcode = 'utf-8'
                    try:
                        fio = open(fname, fmode, encoding=fcode)
                    except (IOError, EOFError) as err:
                        print(f"{sname}:: Oops! Could not open file '{fname}'"
                              f" in mode '{fmode}' - FULL STOP!!!\n")
                        sys.exit(2)
                    except:
                        print(f"{sname}:: Oops! Unknown error while opening file '{fname}' "
                              f"in mode '{fmode}' - FULL STOP!!!\n")
                        sys.exit(3)
                    ntot = matms
                    fio.write(str(ntot) + "\n")
                    fio.write(f"XYZ coordinates for atoms on a surface'\n")
                    for m in range(ntot):
                        aname = atms_inc[m]
                        line = '{:>4}'.format(aname) + ''.join('{:>14.5f}{:>15.5f}{:>15.5f}'.format(*axyz_inc[m]))
                        fio.write(line + "\n")
                    fio.close()

                    sbuff = 0.0
                    gbox[0] = (xmax-xmin)
                    gbox[1] = (ymax-ymin)
                    gbox[2] = (zmax-zmin)

                    cbox = npy.array(gbox)

                    #sys.exit(0)

                elif ishape == 5:  # spherical vesicle

                    Ball(isvesicle=True, rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(nmols=inputParams['molecule']['mring'], frcl=fracs, # mpick=mpick,
                         is_flatxz=is_flatxz, is_invert=is_revert, is_pinned=is_pinned)
                         # irrelevant here: alpha=alpha, theta=theta)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                    bmax = max(gbox)
                    for j in range(len(gbox)): gbox[j] = bmax

                elif ishape == 3:  # ball = spherical micelle

                    Ball(rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(nmols=inputParams['molecule']['mring'], frcl=fracs, # mpick=mpick,
                         is_flatxz=is_flatxz, is_invert=is_revert, is_pinned=is_pinned)
                         # irrelevant here: alpha=alpha, theta=theta)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                    bmax = max(gbox)
                    for j in range(len(gbox)): gbox[j] = bmax

                elif ishape == 2:  # rod/cylinder with caps

                    frcl = fracs
                    if len(fracs) > 0 : frcl = fracs[0]
                    Rod(nturns=inputParams['shape']['turns'], rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                            mols_inp=mols_in, mols_out=mols_out).make(
                        alpha=inputParams['angle']['alpha'], theta=inputParams['angle']['theta'], nmols=inputParams['molecule']['mring'], frcs=frcl,
                        is_flatxz=is_flatxz, is_invert=is_revert, is_pinned=is_pinned)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                elif abs(ishape) > 5:  # lattice(s)

                    Lattice(nx=nlatx, ny=nlaty, nz=nlatz, ovec=Vec3(0.0, 0.0, 0.0)).make(gbox=gbox,
                            mols_inp=mols_in, mols_out=mols_out,
                            alpha=inputParams['angle']['alpha'], theta=inputParams['angle']['theta'], hbuf=sbuff, ishape=ishape)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                else:  # ring/stack/spiral (depending on input)

                    frcl = fracs
                    if len(fracs) > 0 : frcl = fracs[0]
                    Ring(rint=rmin, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp = mols_in, mols_out = mols_out).make(
                         alpha = inputParams['angle']['alpha'], theta = inputParams['angle']['theta'], nmols = inputParams['molecule']['mring'], frcs=frcl,
                         is_flatxz=is_flatxz, is_invert=is_revert)
                         # irrelevant here: is_pinned = is_pinned)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}\n")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                if sbuff > 0.2:
                    rcom = Vec3()
                    coms = []
                    cmin = npy.array(gbox)
                    cmax = -cmin
                    wtot = 0.0
                    for mt in range(len(mols_out)):  # m-th unique molecule set (molecule type)
                        coms.append(Vec3())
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
                        coms[mt] /= wmol
                        print(f"{sname}::main(): molset [{mt}] Rcom = {coms[mt]}")
                    rcom /= wtot
                    print(f"{sname}::main(): overall Rcom = {rcom}")
                    cbox = npy.array([sbuff, sbuff, sbuff])
                    cbox += cmax - cmin
                    print(f"{sname}::main(): updated gbox {gbox} -> {cbox}\n")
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
                    print(f"{sname}::main(): overall Rcom = {rcom0} (new style - final)\n")

                #AB: output the final structure

                fgrow = iogro.groFile(dfout,'w')
                fgrow.writeOutMols(rem, cbox, mols_out)

            elif fout[-4:] == sxyz:
                print(f"{sname}::main(): GRO input '" + inputParams['input']['file'] + "' => XYZ output '" + fout + "'\n")
            elif fout[-4:] == spdb:
                print(f"{sname}::main(): GRO input '" + inputParams['input']['file'] + "' => PDB output '" + fout + "'\n")
            elif fout == 'CONFIG':
                print(f"{sname}::main(): GRO input '" + inputParams['input']['file'] + "' => DLP output '" + fout + "'\n")
            else:
                print(f"{sname}::main(): Unrecongnised output format: '" + fout + "' [no extension => DL_POLY CONFIG]\n")
                sys.exit(3)

        else:
            print(f"{sname}::main(): input file not found: '{inputParams['input']['file']}'".format(dfinp))
            sys.exit(2)
    else:
        print(f"{sname}::main(): directory not found: '{inputParams['directory']['input']}'".format(inputParams['directory']['input']))
        sys.exit(2)


# end of main(argv)

### END OF MAIN ###


# def mergeDict(dict1, dict2):
#   ''' Update two config dictionaries recursively.
#   Arguments:
#     dict1 (dict): first dictionary to be updated
#     dict2 (dict): second dictionary - entries that should be preferred
#   '''
#
#   if dict2 is None:
#       return
#
#   for k in dict2:
#     if k not in dict1:
#       dict1[k] = dict()
#     if isinstance(v, dict):
#       mergeDict(dict1[k], v)
#     else:
#       dict1[k] = v

#read yaml - which reads in a new dict
#if keys are same, go through keys in dict and update
#Use list/dict comprehension to replace instead of normal for loop?
#Want to replace short name vars, with only yaml

if __name__ == "__main__":
    main(sys.argv)

sys.exit(0)
