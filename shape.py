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
#  Contrib: MSc Mariam Demir (c) Oct - Dec 2023  #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
# (reading input from YAML file via InputParser) #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.5 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by developer's initials as follows:
# AB: This is an insightful comment describing a crucial or difficult to follow piece of code

# import this to be able to check for the 'installed' status of am external package
# one will also need to import sys (but that's done anyway)
# import importlib.util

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
# import basics.globals as org
# from basics.globals import *

# all the above is imported by way of the below
# from basics.functions import *
from basics.help import *
from basics.input import *
from basics.globals import *

from ioports.ioxyz import *
from ioports import iogro
from stage.protovector import Vec3
from stage.protospecies import Atom, Molecule  #, Molecule, MoleculeSet
from stage.protospecies import MoleculeSet as MolSet
from stage.protospecies import MolecularSystem as MolSys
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

    sname = os.path.basename(argv[0])

    # DEFAULTS & CONVENTIONS
    dinp = '.'
    dout = '.'
    sxyz = '.xyz'
    spdb = '.pdb'
    sgro = '.gro'
    ssml = '.sml'

    exts = [sgro, sxyz, ssml] #, spdb, sdlp, sdlm, sdpd]  # supported file extensions so far

    # SUPPORTED SHAPES
    shapes = ['ring', 'rod', 'ball', 'ves', 'balp', 'vesp', 'lat', 'lat2', 'lat3', 'smiles', 'waves']  #, 'band', 'mix'

    # AB: default surface XYZ file
    fwav = 'config_wav.xyz'

    # AB: default GROMACS INPUT / OUTPUT
    # finp = 'config_inp.gro'
    # fout = 'config_out.gro'
    # fsml = 'smiles.sml'

    # AB: default DL_POLY INPUT / OUTPUT
    # fcfg = 'CONFIG'
    # fhst = 'HISTORY'
    # ftrj = 'TRAJOUT'

    # AB: COMMAND-LINE / YAML INPUT / HELP - START

    #print(f"\n{sname}::main(): Initialising input parser ...")
    inpPars = InputParser()  # AB: initialising with defaults

    print(f"\n{sname}::main(): Parsing input parameters (from CLI or YAML) ...")
    inpPars.parseCLI(argv)
    print(f"\n{sname}::main(): Parsing input parameters - DONE\n")

    # AB: COMMAND-LINE / YAML INPUT / HELP - END

    # AB: ARGUMENTS ANALYSIS - START

    BUFF = inpPars.getSolvBuff() # nm - rescale for Angstroems!
    DMIN = inpPars.getMinDist() # nm - rescale for Angstroems!

    if inpPars.getShapeRadius() < DMIN:
        print(f"{sname}::main(): Input cavity radius < " + str(DMIN) + " nm - reset!\n")
        inpPars.setShapeRadius(DMIN)

    print(f"{sname}::main(): Check globals & defaults:\n"
          f"Pi = {Pi}, 2*pi = {TwoPi}, TINY = {TINY}, HUGE = {HUGE}\n"
          f"BUFF = {BUFF}, DMIN = {DMIN}, RMIN = {inpPars.getShapeRadius()},\n")

    if len(inpPars.getMolIDs()) >= 1:
        inpPars.setMolID(inpPars.getMolIDs()[0])
    else:
        inpPars.delMolIDs()
        inpPars.setMolIDs(inpPars.getMolID())

    if len(inpPars.getMolNames()) >= 1:
        inpPars.setMolResnm(inpPars.getMolNames()[0])

    if inpPars.getShapeType() not in shapes:
        print(f"{sname}::main(): Unrecognised option for shape: {inpPars.getShapeType()}\n")
        print(f"{sname}::main(): Try: " + sname + " --help\n")
        sys.exit(1)

    ishape = 1  # ring
    if inpPars.getShapeType() == 'rod':  ishape = 2
    if inpPars.getShapeType() == 'ball': ishape = 3
    if inpPars.getShapeType() == 'balp': ishape =-3
    if inpPars.getShapeType() == 'mix':  ishape = 4
    if inpPars.getShapeType() == 'ves':  ishape = 5
    if inpPars.getShapeType() == 'vesp': ishape =-5
    if inpPars.getShapeType() == 'lat':  ishape = 6
    if inpPars.getShapeType() == 'lat2': ishape =-6
    if inpPars.getShapeType() == 'lat3': ishape = 7
    if inpPars.getShapeType() == 'waves': ishape = -2
    if inpPars.getShapeType() == 'smiles': ishape = -1
    if abs(ishape) > 5 or ishape in {4, -1}:
        inpPars.setFlagRandom(False)
        inpPars.delMolFracs()

    if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        inpPars.setFlagPin(ishape < 0)
        ishape = abs(ishape)
        if inpPars.getShapeLring() > 1:
            # min radius of the interior surface
            inpPars.setShapeRadius(max(inpPars.getShapeRadius(), DMIN * abs(inpPars.getShapeLring()) / TwoPi))
            lring = int(TINY + inpPars.getShapeRadius() * TwoPi / DMIN)
            if lring != inpPars.getShapeLring():
                print(f"\n{sname}::main(): WARNING! resetting largest ring number "
                      f"{inpPars.getShapeLring()} -> {lring} - due to Dmin / Rmin constraints!")
            inpPars.setShapeLring(lring)
            #inpPars.setShapeLring(int(inpPars.getShapeRadius() * TwoPi / DMIN))
        else:
            inpPars.setShapeLring(max(abs(inpPars.getShapeLring()), 1))
    else:
        inpPars.setShapeLring(max(abs(inpPars.getShapeLring()), 1))

    iext = inpPars.getInpFile()[-4:]
    print(f"{sname}::main(): Input file extension: '" + iext + "'\n")
    if (iext not in exts) and inpPars.getInpFile() != 'CONFIG-MOL':
        if iext[1] == '.':
            print(f"{sname}::main(): Unsupported input extension: '" + iext + "' [.xyz/.pdb/.gro; N/A for DL_POLY CONFIG]\n")
        else:
            print(f"{sname}::main(): Unsupported input file-name: '" + inpPars.getInpFile() + "' [no extension => DL_POLY 'CONFIG-MOL']\n")
        sys.exit(2)
    # else :
    #   print(f"{sname}::main(): Using input file: '"+finp+"'\n")

    if iext == ssml:
        if ishape == -1:
            inpPars.setFlagSmiles(True)
        else:
            print(f"{sname}::main(): Unsupported input file-name: '" + inpPars.getInpFile() +
                  "' for shape '"+ inpPars.getShapeType() +"' - try '-i smiles.sml -s smiles' ...\n")
            sys.exit(2)

    print(f"{sname}::main(): Requested molecule names and ids: {inpPars.getMolNames()} -> {inpPars.getMolResnm()} & "
          f"{inpPars.getMolIDs()} -> {inpPars.getMolID()} ({inpPars.getMolNpick()})\n")

    print(f"{sname}::main(): Requested molecule 'bone' indices: {inpPars.getMolMint()} ... {inpPars.getMolMext()} & "
          f"({inpPars.getMolNpick()})\n")

    if inpPars.getMolNpick() != len(inpPars.getMolNames()) or inpPars.getMolNpick() != len(inpPars.getMolIDs()):
        mpick = max(len(inpPars.getMolNames()),len(inpPars.getMolIDs()))
        print(f"{sname}::main(): Number of requested unique molecules ({inpPars.getMolNpick()}) =/= "
              f"number of given molecule names ({len(inpPars.getMolNames())}) or "
              f"number of given molecule indices ({len(inpPars.getMolIDs())}) - "
              f"setting it to {mpick}")
        inpPars.setMolNpick(mpick)

    sfrc  = ''
    fmax  = 0
    msurf = len(inpPars.getMolFracs())
    print(f"{sname}::main(): Species' fractions from input = {inpPars.getMolFracs()}")
    if msurf > 2:
        print(f"\n{sname}::main(): Surfaces with {msurf} layers (leaflets) > 2 "
              f"are not supported yet - FULL STOP!!!")
        sys.exit(1)
    elif msurf > 0:
        fmax = max([ len(frcs) for frcs in inpPars.getMolFracs() ])
        if fmax > inpPars.getMolNpick():
            print(f"{sname}::main(): Max number of species' fractions ({fmax}) > "
                  f"number of species to be picked ({inpPars.getMolNpick()}) - FULL STOP!!!")
            sys.exit(1)
        fmin = min([ len(frcs) for frcs in inpPars.getMolFracs() ])
        if fmin > 0:
            for frcs in inpPars.getMolFracs():
                fsum = 0
                for frc in frcs:
                    fsum += frc
                frcs[0] /= fsum
                sfrc1 = '-'
                for frc in frcs:
                    sfrc += sfrc1+str(int(frc*100.0))
                    sfrc1 = 'x'
                for i in range(1, len(frcs)):
                    frcs[i] = frcs[i-1] + frcs[i]/fsum
            sfrc = sfrc[1:]
            print(f"{sname}::main(): Species' fractions from input = {inpPars.getMolFracs()} / "
                  f"{[ sum(frcs) for frcs in inpPars.getMolFracs() ]} -> '{sfrc}'")
        else:
            print(f"{sname}::main(): Min number of species' fractions ({fmin}) < 2 "
                  f"does not make sense for random placement ({inpPars.getMolNpick()}) - FULL STOP!!!")
            sys.exit(1)
    else:
        msurf = 1
        print(f"{sname}::main(): Number of layers to generate msurf = {msurf} "
              f"{len(inpPars.getMolFracs())} -> {inpPars.getMolFracs()} ...")

    mpick = inpPars.getMolNpick()-1

    if inpPars.getFlagRandom():
        mpick = -mpick

    setname = ''
    unique = []
    for rnm in inpPars.getMolNames():
        if rnm not in unique:
            setname += rnm+'-'
            unique.append(rnm)
    rnames = setname[:-1]
    inpPars.setMolResnm(setname[:-1])

    print(f"\n{sname}::main(): names suffix = '{inpPars.getMolResnm()}' =?= '{rnames}' (rnames) ...")

    mols_in = []
    print(f"{sname}::main(): Created {mols_in} - empty input list of species")
    mols_out = []
    print(f"{sname}::main(): Created {mols_out} - empty (output) list of species\n")

    if not inpPars.getFlagSmiles():
        for i in range(inpPars.getMolNpick()):
            mols_out.append(MolSet(0, 0, sname=inpPars.getMolResnm(), stype='output'))
            print(f"{sname}::main(): Added {mols_out[i]} to the output list of species\n")

    oext = ''
    if isinstance(inpPars.getOutFile(),str):
        if len(inpPars.getOutFile()) > 4:
            oext = inpPars.getOutFile()[-4:]
            print(f"{sname}::main(): User-provided output file name '{inpPars.getOutFile()}' => extension '{oext}'\n")
            if (oext not in exts):  # and inpPars.getOutFile() != 'CONFIG-MOL':
                print(f"{sname}::main(): Unsupported output file extension '{oext}' - FULL STOP!!!")
                sys.exit(0)
            inpPars.setOutBase(inpPars.getOutFile()[:-4])
            inpPars.setOutExt(oext)
    else:
        print(f"{sname}::main(): User did not provide the output file name - will construct it as 'base name' + 'extension'")

    fout = str(inpPars.getOutBase() + inpPars.getOutExt())
    inpPars.setOutFile(fout)

    if len(oext) < 4:  # the extension was provided by user separately => construct the full file name ...
        if isinstance(inpPars.getOutBase(),str) and len(inpPars.getOutBase()) > 0:
            print(f"{sname}::main(): User-provided output file name base '{inpPars.getOutBase()}' (given separately)")
            if isinstance(inpPars.getOutExt(),str) and len(inpPars.getOutExt()) > 0 and inpPars.getOutExt()[0] == '.':
                print(f"{sname}::main(): User-provided output file extension '{inpPars.getOutExt()}' (given separately)")
            else:
                print(f"{sname}::main(): Unsupported output file extension '{inpPars.getOutExt()}' - FULL STOP!!!")
                sys.exit(0)
        else:
            print(f"{sname}::main(): Unsupported output file extension '{inpPars.getOutExt()}' - FULL STOP!!!")
            sys.exit(0)

#    else:  # the extension was not set separately (in CLI), i.e. was determined by the output file name

        if len(inpPars.getOutExt()) > 0 and (inpPars.getOutExt() not in exts):
            print(
                f"{sname}::main(): Unsupported output extension: '" + inpPars.getOutExt() + "' [.xyz/.pdb/.gro; N/A for DL_POLY CONFIG]\n")
            sys.exit(3)
        elif len(inpPars.getOutExt()) < 1 and fout != 'CONFIG':
            print(f"{sname}::main(): Unsupported output file-name: '" + fout + "' [no extension => DL_POLY 'CONFIG']\n")
            sys.exit(3)
        # else :
        #   print(f"{sname}::main(): Using output file: '"+fout+"' (extension: '"+oext+"')\n")

        # AB: add unique solute (residue) names as a suffix to the output file name
        inpPars.setOutBase(inpPars.getOutBase() + '_' + inpPars.getMolResnm() + '_' + inpPars.getShapeType())

        if inpPars.getMolNpick() > 1:
            #if npick != len(mint):
            #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
            #          f"number of 'bone' internal indices ({len(mint)})")
            #    sys.exit(1)
            #if npick != len(mext):
            #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
            #          f"number of 'bone' external indices ({len(mext)})")
            #    sys.exit(1)
            if abs(ishape) > 5:
                inpPars.setOutBase(inpPars.getOutBase() + '_np' + str(inpPars.getMolNpick()) + '_lat' + str(inpPars.getNlatx()) + 'x' + str(inpPars.getNlaty()) + 'x' + str(inpPars.getNlatz()))
            elif ishape in {-1,-2}:
                inpPars.setOutBase(inpPars.getOutBase() + '_np' + str(inpPars.getMolNpick()))
            else:
                inpPars.setOutBase(inpPars.getOutBase() + '_np' + str(inpPars.getMolNpick()) + '_lr' + str(inpPars.getShapeLring()))
        elif ishape in {-1,-2}:
            pass
            #inpPars.setOutBase(inpPars.getOutBase() + '_' + inpPars.getShapeType())
        elif abs(ishape) > 5:
            inpPars.setOutBase(inpPars.getOutBase() + '_lat' + str(inpPars.getNlatx()) + 'x' + str(inpPars.getNlaty()) + 'x' + str(inpPars.getNlatz()))
        else:
            inpPars.setOutBase(inpPars.getOutBase()+ '_lr' + str(inpPars.getShapeLring()))

        if inpPars.getShapeTurns() == -1: inpPars.setShapeTurns(1)

        if abs(inpPars.getShapeTurns()) > 1:  # non-default TURNS (for a 'rod')
            inpPars.setOutBase(inpPars.getOutBase() + '_nt' + str(inpPars.getShapeTurns()))
        # AB: deprecated - ?
        # if inpPars.getShapeTurns() > 1:
        #     inpPars.setOutBase(inpPars.getOutBase() + '_ndte' + str(inpPars.getShapeTurns()))
        # elif inpPars.getShapeTurns() < -1:
        #     inpPars.setOutBase(inpPars.getOutBase() + '_ndto' + str(abs(inpPars.getShapeTurns())))
        #     inpPars.setShapeNstep(0)
        # if inpPars.getShapeNstep() > 0:
        #     inpPars.setOutBase(inpPars.getOutBase() + '_nstu' + str(inpPars.getShapeNstep()))
        # elif inpPars.getShapeNstep() < 0:
        #     inpPars.setOutBase(inpPars.getOutBase() + '_nstd' + str(abs(inpPars.getShapeNstep())))

        if inpPars.getAlpha() > TINY:  # non-default LEFT
            inpPars.setOutBase(inpPars.getOutBase() + '_azml' + str(inpPars.getAlpha()))
        elif inpPars.getAlpha() < -TINY:  # non-default RIGHT
            inpPars.setOutBase(inpPars.getOutBase() + '_azmr' + str(abs(inpPars.getAlpha())))
        else:
            inpPars.setAlpha(0.0)

        if inpPars.getTheta() > TINY:  # non-default UP
            inpPars.setOutBase(inpPars.getOutBase() + '_altu' + str(inpPars.getTheta()))
        elif inpPars.getTheta() < -TINY:  # non-default DOWN
            inpPars.setOutBase(inpPars.getOutBase() + '_altd' + str(abs(inpPars.getTheta())))
        else:
            inpPars.setTheta(0.0)

        if inpPars.getMolFracs():
            inpPars.setOutBase(inpPars.getOutBase() + '_frc' + sfrc)
        if inpPars.getFlagRandom():
            inpPars.setOutBase(inpPars.getOutBase() + '_rnd')
        if inpPars.getFlagFxz():
            inpPars.setOutBase(inpPars.getOutBase() + '_fxz')
        if inpPars.getFlagRev():
            inpPars.setOutBase(inpPars.getOutBase() + '_rev')
        if inpPars.getFlagPin():
            inpPars.setOutBase(inpPars.getOutBase() + '_pin')

        if inpPars.getFlagAlignZ():  # aligning along OZ
            inpPars.setOutBase(inpPars.getOutBase() + '_az')

        if inpPars.getShapeOrigin() != 'cog':  # non-default origin
            inpPars.setOutBase(inpPars.getOutBase() + '_' + inpPars.getShapeOrigin())

        if inpPars.getMinDist() != 0.5:  # non-default DMIN
            dm = DMIN
            if dm < 1.0:
                dm *= 10.0
            sdm = "{:<5}".format(dm).strip().rstrip('0')
            if sdm[-1:] == '.': sdm = sdm[:-1]
            inpPars.setOutBase(inpPars.getOutBase() + '_dm' + sdm + 'A')

        if inpPars.getSolvBuff() != 1.0:  # non-default BUFF
            sb = inpPars.getSolvBuff()*10.0
            sbf = "{:<5}".format(sb).strip().rstrip('0')
            if sbf[-1:] == '.': sbf = sbf[:-1]
            inpPars.setOutBase(inpPars.getOutBase() + '_sb' + sbf + 'A')

        fout = str(inpPars.getOutBase() + inpPars.getOutExt())
        if len(inpPars.getOutExt()) < 1:
            inpPars.setOutExt(fout[-4:])
            if '.' not in inpPars.getOutExt():
                inpPars.setOutExt('')

        print(f"\n{sname}::main(): base name = '{inpPars.getOutBase()}' => '{fout}' (fout) ...")

    if inpPars.getOutFile() != inpPars.getOutBase()+inpPars.getOutExt():
        # if inpPars.getOutFile() != 'config_out.gro':
        #     print(f"\n{sname}::main(): user-provided output file name = '{inpPars.getOutFile()}'")
        # else:
        inpPars.setOutFile(inpPars.getOutBase()+inpPars.getOutExt())
        print(f"\n{sname}::main(): input-based output file name = '{inpPars.getOutFile()}'")

    rmin = inpPars.getShapeRadius()  # min radius of the interior surface
    #rmin = max(inpPars.getShapeRadius(), DMIN * inpPars.getShapeLring() / TwoPi)
    print(f"{sname}::main(): Using Dmin = '" + str(DMIN) + "' for min separation between heavy atoms")  # \n")
    print(f"{sname}::main(): Using Rmin = '" + str(rmin) + "' for internal radius (if applicable)")  # \n")
    print(f"{sname}::main(): Using Rbuf = '" + str(inpPars.getSolvBuff()) + "' for solvation buffer\n")

    # AB: dump the input for reference
    inpPars.dumpYaml()

    # ARGUMENTS ANALYSIS - END

    ierr  = 0
    matms = 0
    natms = 0
    mmols = 0

    gbox = []
    cell = []
    mesh = []

    rems_inp = []

    if os.path.isdir(inpPars.getInpPath()):

        dfinp = str(inpPars.getInpPath() + '/' + inpPars.getInpFile())
        dfout = str(inpPars.getOutPath() + '/' + inpPars.getOutFile())

        if os.path.isfile(dfinp):

            print(f"{sname}::main(): Doing: input '" + inpPars.getInpFile() + "' => output '" + inpPars.getOutFile() + "'\n")

            # Reading input for molecules

            if inpPars.getFlagSmiles():
                snames = []
                smiles = []  # SMILES style input for molecules to be generated from scratch (no input config file then!)

                fsml = smlFile(dfinp)
                fsml.readInSmiles(rems_inp, smiles, snames, gbox,
                                  inpPars.getMolNames(), inpPars.getMolIDs()) #, verbose=True)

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
                        # AB: in case of more than one SMILES string
                        for j in range(len(smiles[i])):
                            # AB: in case of more than one isomer(s) with the same chemical formula
                            smile = smiles[i][j][0]
                            smlnm = smiles[i][j][1]
                            chemf = smiles[i][j][2]

                            if j == 0:  # create only one MoleculeSet per chemical formula
                                mols_out.append(MolSet(i, 0, sname=smlnm, stype='output'))
                                print(f"{sname}::main(): Added {mols_out[i]} to the output list of species")

                            print(f"\n{sname}::main(): Calling  Smiles().getMolecule('{smile}', '{smlnm}') ...\n")
                            mols_out[i].addItem(Smiles(smile = smile, name = smlnm).getMolecule(smile = smile,
                                                                                                aname = smlnm[:5],
                                                                                                sdkinks = dbkinks,
                                                                                                putHatoms = True,
                                                                                                withTopology = False,
                                                                                                alignZ = inpPars.getFlagAlignZ(),
                                                                                                verbose = False))
                            print(f"\n{sname}::main(): Added new molecule {i} based on SMILES '{smile}' - \n"
                                  f" name = '{mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(mols_out[i][-1])}) ...\n")
                            #sys.exit(0)
                    else:
                        # AB: in case of only one SMILES string (seems to be deprecated)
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

                #if inpPars.getOutFile()[-4:] == sgro:
                if inpPars.getOutExt() == sgro:
                    #AB: Rescale to nm and get Rcom & Rcog for the entire molecular system
                    molsys = MolSys(sname='mols_out', stype='output',
                                    molsets=mols_out, vbox=gbox)

                    #rcom = molsys.getRcomScaled(rscale=1.0, isupdate=True)
                    #rcog = molsys.getRcog(isupdate=True)
                    rcom, rcog = molsys.getRvecsScaled(rscale=0.1, isupdate=True)

                    print(f"\n{sname}::main(): MolSys Rcom = {rcom}, Mass = {molsys.getMass()}")
                    print(f"{sname}::main(): MolSys Rcog = {rcog}, Ntot = {len(molsys.items)}\n")

                    #AB: center the system at the origin and apply solvation buffer
                    bmin, bmax = molsys.getDims()
                    cbox = (npy.array(bmax) - npy.array(bmin)
                            + npy.array([inpPars.getSolvBuff(), inpPars.getSolvBuff(), inpPars.getSolvBuff()]))
                    borg = npy.array(bmax) + npy.array(bmin)
                    rcob = Vec3(-borg[0]/2.0, -borg[1]/2.0, -borg[2]/2.0)
                    print(f"\n{sname}::main(): MolSys cbox {gbox} -> {cbox}; rcob = {rcob}")

                    if inpPars.getShapeOrigin() == 'cob':
                        molsys.moveBy(rcob)
                        print(f"\n{sname}::main(): MolSys placing bounding box at origin...")
                    elif inpPars.getShapeOrigin() == 'cog':
                        molsys.moveBy(rcog * (-1.0))
                        print(f"\n{sname}::main(): MolSys placing structure COG at origin...")
                    elif inpPars.getShapeOrigin() == 'com':
                        molsys.moveBy(rcom * (-1.0))
                        print(f"\n{sname}::main(): MolSys placing structure COM at origin...")

                    mtot = molsys.getMass()
                    isElemMass = molsys.setMassElems()
                    if not isElemMass:
                        print(f"\n{sname}::main(): MolSys failed to reset Elem.Mass!.. "
                              f"{mtot} -> {molsys.getMass()} ({molsys.isMassElems})")

                    rcom, rcog = molsys.getRvecs()
                    print(f"\n{sname}::main(): MolSys Rcom = {rcom}, Mass = {molsys.getMass()}")
                    print(f"{sname}::main(): MolSys Rcog = {rcog}, Ntot = {len(molsys.items)}\n")
                    # rcom0 = molsys.getRcom()
                    # print(f"\n{sname}::main(): MolSys Rcom = {rcom0} (new style - final)\n")

                    #AB: store the coordinates in .gro file
                    rem = "GRO coords for molecule set " + setname[:-1] + " from SMILES"
                    fgrow = iogro.groFile(dfout, 'w')
                    fgrow.writeOutMols(rem, cbox, mols_out)
                    #print(f"\n{sname}::main(): Written output file '{dfout}' =?= '{inpPars.getOutFile()}' ...")
                else:
                    print(f"\n{sname}::main(): Output file extension "
                          f"{inpPars.getOutFile()[-4:]} =?= {inpPars.getOutExt()} =?= {sgro} "
                          f"- nothing is stored!!!")

                #AB: for now we only read-in SMILES and write-out coords accordingly
                sys.exit(0)

            elif inpPars.getInpFile()[-4:] == sgro:

                fgro = iogro.groFile(dfinp)
                fgro.readInMols(rems_inp, mols_in, gbox, tuple(inpPars.getMolNames()), tuple(inpPars.getMolIDs()))

#####
                # print(f"\n{sname}::main(): *** Topology guessing based on .gro file (experimental) - START ***")
                #
                # #mols_in[0][0].assignBonds()
                # mols_in[0][0].guessBondsFromDistances()
                # mols_in[0][0].guessBondsFromAtomNames()
                #
                # print(f"\n{sname}::main(): *** Topology guessing based on .gro file (experimental) - END ***\n")
#####
                isreset_mint = False
                if len(inpPars.getMolMint()) < len(mols_in):
                    print(f"{sname}::main(): WARNING! number of mint indices {len(inpPars.getMolMint())} "
                          f"< {len(mols_in)} (number of species read in) - resetting ...")
                    inpPars.delMolMint()
                    isreset_mint = True
                isreset_mext = False
                if len(inpPars.getMolMext()) < len(mols_in):
                    print(f"{sname}::main(): WARNING! number of mext indices {len(inpPars.getMolMext())} "
                          f"< {len(mols_in)} (number of species read in) - resetting ...")
                    inpPars.delMolMext()
                    isreset_mext = True
                if ishape != 4 and abs(ishape) < 6:
                    for m in range(len(mols_in)):
                        mbeg = 0
                        mend = mols_in[m][0].nitems - 1
                        if isreset_mext:
                            # if mols_in[m][0].name == 'SDS':
                            #     mbeg = 5  # the first C(H2) on SDS
                            # elif mols_in[m][0].name in {'CTA', 'DTA'}:
                            #     mbeg = 13  # the first C(H2) on CTAB(s)
                            # elif ...
                            if mols_in[m][0].name in inpPars.getMolNames():
                                for ia in range(mols_in[m][0].nitems):
                                    if mols_in[m][0][ia].name[0:1] in ['S', 'N', 'C']:
                                        mbeg = ia
                                        break
                            inpPars.setMolMext(mbeg)
                        else:
                            mbeg = inpPars.getMolMext()[m]
                        if isreset_mint:
                            if mols_in[m][0].name == 'SDS':
                                mend = 38  # terminal C(H3) on SDS
                            elif mols_in[m][0].name == 'CTA':
                                mend = 40  # terminal C(H3) on C(10)TAB
                            elif mols_in[m][0].name == 'DTA':
                                mend = 46  # terminal C(H3) on C(12)TAB=DTAB
                            elif mols_in[m][0].name in inpPars.getMolNames():
                                for ia in range(mols_in[m][0].nitems):
                                    if mols_in[m][0][mend - ia].name[0:1] in ['C', 'N', 'S']:
                                        mend -= ia
                                        break
                            inpPars.setMolMint(mend)
                        else:
                            mend = inpPars.getMolMint()[m]

                        isBackOrder = False
                        #if inpPars.getMolMint()[m] < inpPars.getMolMext()[m]:
                        if mend < mbeg:
                            isBackOrder = True
                            mend = inpPars.getMolMext()[m]
                            mbeg = inpPars.getMolMint()[m]
                            #inpPars.setMolMext(mbeg, m)
                            #inpPars.setMolMint(mend, m)

                        for n in range(len(mols_in[m])):
                            mols_in[m][n].setBoneBeg(mbeg)
                            mols_in[m][n].setBoneEnd(mend)
                            mols_in[m][n].setBoneOrder(isBackOrder)
                            # if not isreset_mext: mols_in[m][n].setBoneBeg(inpPars.getMolMext()[m])
                            # if not isreset_mint: mols_in[m][n].setBoneEnd(inpPars.getMolMint()[m])

                    # #if (isreset_mint or isreset_mext):
                    # for m in range(len(mols_in)):
                    #     for n in range(len(mols_in[m])):
                    #         if mols_in[m][n].name == 'SDS':
                    #             if isreset_mext :
                    #                 mols_in[m][n].setBoneBeg(0)  # S-atom # 5 for the first C(H2) on SDS
                    #                 inpPars.setMolMext(0)
                    #             if isreset_mint :
                    #                 mols_in[m][n].setBoneEnd(38) # terminal C(H3)
                    #                 inpPars.setMolMint(38)
                    #         elif mols_in[m][n].name == 'CTA':
                    #             if isreset_mext :
                    #                 mols_in[m][n].setBoneBeg(0)  # N-atom # 13 for the first C(H2) on C(10)TAB
                    #                 inpPars.setMolMext(0)
                    #             if isreset_mint :
                    #                 mols_in[m][n].setBoneEnd(40) # terminal C(H3) on C(10)TAB
                    #                 inpPars.setMolMint(40)
                    #         elif mols_in[m][n].name == 'DTA':
                    #             if isreset_mext :
                    #                 mols_in[m][n].setBoneBeg(0)  # N-atom # 13 for the first C(H2) on C(12)TAB=DTAB
                    #                 inpPars.setMolMext(0)
                    #             if isreset_mint :
                    #                 mols_in[m][n].setBoneEnd(46) # terminal C(H3) on C(12)TAB=DTAB
                    #                 inpPars.setMolMint(46)
                    #         elif mols_in[m][n].name in inpPars.getMolNames():
                    #             #if len(inpPars.getMolMint()) < m+1 or isreset_mint:  # len(mols_in) :
                    #             if isreset_mint:
                    #                 mend = mols_in[m][n].nitems-1
                    #                 for ia in range(mols_in[m][n].nitems):
                    #                     if mols_in[m][n][mend-ia].name[0:1] in ['C', 'N', 'S']:
                    #                         mend -= ia
                    #                         break
                    #                 inpPars.setMolMint(mend)
                    #             #if len(inpPars.getMolMext()) < m+1 or isreset_mext:  # len(mols_in):
                    #             if isreset_mext:
                    #                 mbeg = 1
                    #                 for ia in range(mols_in[m][n].nitems):
                    #                     if mols_in[m][n][ia].name[0:1] in ['S', 'N', 'C']:
                    #                         mbeg = ia
                    #                         break
                    #                 inpPars.setMolMext(mbeg)
                    #             if inpPars.getMolMint()[m] < inpPars.getMolMext()[m]:
                    #                 mend = inpPars.getMolMext()[m]
                    #                 inpPars.setMolMext(inpPars.getMolMint()[m], m) #Need to be able to change items @ Mint and Mex indices
                    #                 inpPars.setMolMint(mend, m)
                    #                 inpPars.setFlagRev(not inpPars.getFlagRev())
                    #             mols_in[m][n].setBoneBeg(inpPars.getMolMext()[m])
                    #             mols_in[m][n].setBoneEnd(inpPars.getMolMint()[m])
                    #         if mols_in[m][n].getBoneBeg() > mols_in[m][n].getBoneEnd():
                    #             mend = mols_in[m][n].getBoneBeg()
                    #             mols_in[m][n].setBoneBeg(mols_in[m][n].getBoneEnd())
                    #             mols_in[m][n].setBoneEnd(mend)
                    #         mols_in[m][n].setBoneOrder(inpPars.getFlagRev())

                    print(f"{sname}::main(): Setting molecule 'bone' indices: {inpPars.getMolMint()} ... {inpPars.getMolMext()} ->  "
                          f"{str([mol.getBoneInt() for mols in mols_in for mol in mols])} ... "
                          f"{str([mol.getBoneExt() for mols in mols_in for mol in mols])} & "
                          f"({inpPars.getMolNpick()} / {mpick})\n")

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

                    inpPars.setFlagBox(True)
                    if not inpPars.getFlagBox():
                        gbox[0] = 0.0
                        gbox[1] = 0.0
                        gbox[2] = 0.0

                    print(f"{sname}::main(): Read-in INI box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox) + "\n")

            elif inpPars.getInpFile()[-4:] == sxyz:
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
                      inpPars.getOutFile() + "' [no extension => DL_POLY CONFIG]\n")
                sys.exit(2)

            # Shaping up and writing output for a set of molecules

            if inpPars.getOutFile()[-4:] == sgro:
                # print(f"{sname}::main(): GRO input '"+finp+"' => GRO output '"+fout+"'\n")

                rem = rems_inp[0]
                # rmin = max(inpPars.getShapeRadius(), DMIN * inpPars.getShapeLring() / TwoPi)  # min radius of the interior surface
                # print(f"{sname}::main(): Using Dmin = '" + str(DMIN) + "' for min C-atom separation")  # \n")
                # print(f"{sname}::main(): Using Rmin = '" + str(rmin) + "' for internal radius")  # \n")
                # print(f"{sname}::main(): Using Rbuf = '" + str(inpPars.getSolvBuff()) + "' for solvation buffer \n")

                if ishape == -2:  # surface placement

                    atms_inp = []
                    axyz_inp = []
                    print(f"{sname}::main(): Created atms_inp of " + str(len(atms_inp)) + " item(s) & axyz_inp of " + \
                          str(len(axyz_inp)) + " item(s) x 3\n")

                    dfinp = str(inpPars.getInpPath() + '/' + fwav)
                    read_mol_xyz(dfinp, rems_inp, atms_inp, axyz_inp)

                    matms = len(atms_inp)
                    natms = len(axyz_inp)

                    print(f"{sname}::main(): Total number of mesh atoms  = {matms} read-in from '{dfinp}'")
                    print(f"{sname}::main(): Total number of mesh points = {natms} read-in from '{dfinp}'")

                    # dimin = 7.0  # Angstroem
                    # DMIN2 = dimin*dimin
                    # DMIN4 = 0.25 # nm
                    inpPars.setMinDist(7.0)  # Angstroem
                    DMIN2 = inpPars.getMinDist() * inpPars.getMinDist()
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
                                if len(inpPars.getMolFracs()) > 0: mplace = len(inpPars.getMolFracs()[isf])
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
                                    while frnd > inpPars.getMolFracs()[0][m]:
                                        m += 1

                                mols_in[m][0].alignBoneWithVec(tvec,
                                                               is_flatxz=inpPars.getFlagFxz(),
                                                               is_invert=inpPars.getFlagRev(),
                                                               be_verbose=True)
                                inpPars.delMolMint()
                                inpPars.delMolMext() #Next two lines append to list:
                                inpPars.setMolMint(mols_in[m][0].bone_int) # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
                                inpPars.setMolMext(mols_in[m][0].bone_ext)  # index of backbone exterior atom - 0 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
                                vec0 = npy.array([axyz_inp[iap][0],axyz_inp[iap][1],axyz_inp[iap][2]]) / 10.0  # nm

                                vec0 -= tvec.arr3()*DMIN4/tvec.norm()
                                latms2 = latms/2
                                if (latms2 - int(latms2)) > 0.0:
                                    vec0 -= tvec.arr3()*DMIN4*0.5/tvec.norm()

                                mlast = len(mols_out[m].items)
                                mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_in[m].name, atype='output'))
                                iatms = len(mols_in[m][0].items)
                                for i in range(iatms):
                                    vec2 = mols_in[m][0].items[i].rvec.arr3() - mols_in[m][0].items[inpPars.getMolMext()].rvec.arr3()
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

                    inpPars.setSolvBuff(0.0)
                    gbox[0] = (xmax-xmin)
                    gbox[1] = (ymax-ymin)
                    gbox[2] = (zmax-zmin)

                    cbox = npy.array(gbox)

                    #sys.exit(0)

                elif ishape == 5:  # spherical vesicle

                    Ball(isvesicle=True, rint=rmin, dmin=DMIN, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(
                                                              nmols=inpPars.getShapeLring(),
                                                              frcl=inpPars.getMolFracs(),
                                                              is_flatxz=inpPars.getFlagFxz(),
                                                              is_invert=inpPars.getFlagRev(),
                                                              is_pinned=inpPars.getFlagPin())
                                                              # AB: irrelevant here: alpha=alpha, theta=theta)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                    bmax = max(gbox)
                    for j in range(len(gbox)): gbox[j] = bmax

                elif ishape == 3:  # ball = spherical micelle

                    Ball(rint=rmin, dmin=DMIN, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(
                                                              nmols=inpPars.getShapeLring(),
                                                              frcl=inpPars.getMolFracs(),
                                                              is_flatxz=inpPars.getFlagFxz(),
                                                              is_invert=inpPars.getFlagRev(),
                                                              is_pinned=inpPars.getFlagPin())
                                                              # AB: irrelevant here: alpha=alpha, theta=theta)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                    bmax = max(gbox)
                    for j in range(len(gbox)): gbox[j] = bmax

                elif ishape == 2:  # rod/cylinder with caps

                    Rod(nturns=inpPars.getShapeTurns(), rint=rmin, dmin=DMIN, ovec=Vec3(0.0, 0.0, 0.0),
                        mols_inp=mols_in, mols_out=mols_out).make(
                                                             alpha=inpPars.getAlpha(),
                                                             theta=inpPars.getTheta(),
                                                             nmols=inpPars.getShapeLring(),
                                                             frcs=inpPars.getMolFracs(),
                                                             is_flatxz=inpPars.getFlagFxz(),
                                                             is_invert=inpPars.getFlagRev(),
                                                             is_pinned=inpPars.getFlagPin())

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                elif abs(ishape) > 5:  # lattice(s)

                    Lattice(nx=inpPars.getNlatx(), ny=inpPars.getNlaty(), nz=inpPars.getNlatz(),
                            ovec=Vec3(0.0, 0.0, 0.0)).make(gbox=gbox,
                            mols_inp=mols_in, mols_out=mols_out,
                            alpha=inpPars.getAlpha(), theta=inpPars.getTheta(),
                            hbuf=inpPars.getSolvBuff(), ishape=ishape)

                    for mols in mols_out:
                        print(mols, len(mols))
                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                else:  # ring/stack/spiral (depending on input)

                    Ring(rint=rmin, dmin=DMIN, ovec=Vec3(0.0, 0.0, 0.0),
                         mols_inp=mols_in, mols_out=mols_out).make(
                                                              alpha=inpPars.getAlpha(),
                                                              theta=inpPars.getTheta(),
                                                              nmols=inpPars.getShapeLring(),
                                                              frcs=inpPars.getMolFracs(),
                                                              is_flatxz=inpPars.getFlagFxz(),
                                                              is_invert=inpPars.getFlagRev(),
                                                              is_pinned=inpPars.getFlagPin())
                                                              # AB: irrelevant here: is_pinned = is_pinned)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}\n") ###
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                #cbox = gbox  # was set above!
                #if inpPars.getSolvBuff() > 0.2:
                cbox = npy.array([inpPars.getSolvBuff(), inpPars.getSolvBuff(), inpPars.getSolvBuff()])

                # rcom = Vec3()
                # coms = []
                # cmin = npy.array(gbox)
                # cmax = -cmin
                # wtot = 0.0
                # for mt in range(len(mols_out)):  # m-th unique molecule set (molecule type)
                #     coms.append(Vec3())
                #     wmol = 0.0
                #     for mi in range(len(mols_out[mt].items)):  # j-th molecule within a molecule set
                #         mwgt  = mols_out[mt][mi].getMass(isupdate=True)
                #         wmol += mwgt
                #         rcom += mols_out[mt][mi].getRvec(isupdate=True) * mwgt
                #         coms[mt] += mols_out[mt][mi].rvec * mwgt
                #         for at in range(len(mols_out[mt][mi].items)):  # i-th atom within a molecule
                #             #rvec  = mols_out[mt].items[mi].items[at].rvec.arr3()
                #             rvec  = mols_out[mt][mi][at].rvec.arr3()
                #             cmax[0] = max(cmax[0], rvec[0])
                #             cmax[1] = max(cmax[1], rvec[1])
                #             cmax[2] = max(cmax[2], rvec[2])
                #             cmin[0] = min(cmin[0], rvec[0])
                #             cmin[1] = min(cmin[1], rvec[1])
                #             cmin[2] = min(cmin[2], rvec[2])
                #     wtot += wmol
                #     coms[mt] /= wmol
                #     print(f"{sname}::main(): molset [{mt}] Rcom = {coms[mt]}")
                # rcom /= wtot
                # print(f"{sname}::main(): overall Rcom = {rcom}")
                # #cbox = npy.array([inpPars.getSolvBuff(), inpPars.getSolvBuff(), inpPars.getSolvBuff()])
                # cbox += cmax - cmin
                # print(f"{sname}::main(): updated gbox {gbox} -> {cbox}\n")
                # rcom0 = Vec3()
                # ntot = 0
                # for mt in range(len(mols_out)):
                #     for mi in range(len(mols_out[mt].items)):
                #         for at in range(len(mols_out[mt].items[mi].items)):
                #             rvec = mols_out[mt].items[mi].items[at].rvec
                #             mols_out[mt].items[mi].items[at].setRvec(rvec-rcom)
                #             #mols_out[mt].items[mi].items[at].setRvec(rvec-rcom+cbox*0.5) # only for Gromacs
                #             ntot += 1
                #             rcom0 += rvec-rcom+cbox*0.5
                # rcom0 /= float(ntot)
                # print(f"{sname}::main(): overall Rcom = {rcom0} (new style - final)\n")
                #
                # #AB: output the final structure
                # rem = "GRO coords for molecule set " + setname[:-1]
                # dfout0 = str(inpPars.getOutPath() + '/' + inpPars.getOutBase()
                #              + '0' + inpPars.getOutExt())
                # fgrow = iogro.groFile(dfout0,'w')
                # fgrow.writeOutMols(rem, cbox, mols_out)

                #AB: Rescale to nm and get Rcom & Rcog for the entire molecular system
                molsys = MolSys(sname='mols_out', stype='output',
                                molsets=mols_out, vbox=gbox)

                mtot = molsys.getMass()
                isElemMass = molsys.setMassElems()
                if not isElemMass:
                    print(f"\n{sname}::main(): MolSys failed to reset Elem.Mass!.. "
                          f"{mtot} -> {molsys.getMass()} ({molsys.isMassElems})")
                else:
                    print(f"\n{sname}::main(): MolSys resetting Elem.Mass... "
                          f"{mtot} -> {molsys.getMass()} ({molsys.isMassElems})")

                #rcom = molsys.getRcomScaled(rscale=1.0, isupdate=True)
                #rcog = molsys.getRcog(isupdate=True)
                rcom, rcog = molsys.getRvecs(isupdate=True)

                print(f"\n{sname}::main(): MolSys Rcom = {rcom}, Mass = {molsys.getMass()}")
                print(f"{sname}::main(): MolSys Rcog = {rcog}, Ntot = {len(molsys.items)}\n")

                #AB: center the system at the origin and apply solvation buffer
                bmin, bmax = molsys.getDims()
                cbox = (npy.array(bmax) - npy.array(bmin)
                        + npy.array([inpPars.getSolvBuff(), inpPars.getSolvBuff(), inpPars.getSolvBuff()]))
                borg = npy.array(bmax) + npy.array(bmin)
                rcob = Vec3(-borg[0]/2.0, -borg[1]/2.0, -borg[2]/2.0)
                print(f"\n{sname}::main(): MolSys cbox {gbox} -> {cbox}; rcob = {rcob}")

                if inpPars.getShapeOrigin() == 'cob':
                    molsys.moveBy(rcob)
                    print(f"\n{sname}::main(): MolSys placing bounding box at origin...")
                elif inpPars.getShapeOrigin() == 'cog':
                    molsys.moveBy(rcog*(-1.0))
                    print(f"\n{sname}::main(): MolSys placing structure COG at origin...")
                elif inpPars.getShapeOrigin() == 'com':
                    molsys.moveBy(rcom*(-1.0))
                    print(f"\n{sname}::main(): MolSys placing structure COM at origin...")

                rcom, rcog = molsys.getRvecs()
                print(f"\n{sname}::main(): MolSys Rcom = {rcom}, Mass = {molsys.getMass()}")
                print(f"{sname}::main(): MolSys Rcog = {rcog}, Ntot = {len(molsys.items)}\n")
                # rcom0 = molsys.getRcom()
                # print(f"\n{sname}::main(): MolSys Rcom = {rcom0} (new style - final)\n")

                #AB: output the final structure
                rem = "GRO coords for molecule set " + setname[:-1]
                fgrow = iogro.groFile(dfout,'w')
                fgrow.writeOutMols(rem, cbox, mols_out)
                #print(f"\n{sname}::main(): Written output file '{dfout}' =?= '{inpPars.getOutFile()}' ...")

            elif inpPars.getOutFile()[-4:] == sxyz:
                print(f"{sname}::main(): GRO input '" + inpPars.getInpFile() + "' => XYZ output '" + inpPars.getOutFile() + "'\n")
            elif inpPars.getOutFile()[-4:] == spdb:
                print(f"{sname}::main(): GRO input '" + inpPars.getInpFile() + "' => PDB output '" + inpPars.getOutFile() + "'\n")
            elif inpPars.getOutFile() == 'CONFIG':
                print(f"{sname}::main(): GRO input '" + inpPars.getInpFile() + "' => DLP output '" + inpPars.getOutFile() + "'\n")
            else:
                print(f"{sname}::main(): Unrecongnised output format: '" + inpPars.getOutFile() + "' [no extension => DL_POLY CONFIG]\n")
                sys.exit(3)

        else:
            print(f"{sname}::main(): input file not found: '{inpPars.getInpFile()}'".format(dfinp))
            sys.exit(2)
    else:
        print(f"{sname}::main(): directory not found: '{inpPars.getInpPath()}'".format(inpPars.getInpPath()))
        sys.exit(2)

# end of main(argv)

### END OF MAIN ###


if __name__ == "__main__":
    main(sys.argv)

sys.exit(0)
