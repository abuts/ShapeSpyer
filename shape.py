#!/usr/bin/env python3

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#               ver. 0.1.7 (beta)                #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
#  Contrib: MSc Mariam Demir (c) Oct - Dec 2023  #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#      (YAML IO, InputParser, topology analyses) #
#                                                #
#  Contrib: Dr Michael Seaton (c) 2024           #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#          (DL_POLY/DL_MESO DPD w-flows, tests)  #
#                                                #
#  Contrib: Dr Valeria Losasso (c) 2024          #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#        (PDB IO, Bilayer, NAMD w-flows, tests)  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.7 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by developer's initials as follows:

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

# import numpy as np
# from numpy import sin, cos, random
# from numpy import exp, log

# local project modules
# import shapes.basics.globals as org
# from shapes.basics.globals import *

import logging
import os
import sys

from shapes.basics.defaults import Fill, ResNM, ShapeOrigin
from shapes.basics.functions import pbc

# all the above is imported by way of the below
#from shapes.basics.help import *
#from shapes.basics.globals import *
from shapes.basics.input import InputParser
from shapes.basics.options import (
    InputOptions,
    MoleculeOptions,
    OptionsSerDes,
    OutputOptions,
    ShapeOptions,
)
from shapes.designs.protolattice import Lattice
from shapes.designs.protolayer import Bilayer
from shapes.designs.protoshape import Ball, Ring, Rod
from shapes.designs.smiles import Smiles, smlFile
from shapes.ioports import ioconfig, iofield, iogro, iopdb
from shapes.ioports.ioxyz import *
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecularsystem import MolecularSystem as MolSys
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet as MolSet
from shapes.stage.protovector import Vec3

print("\n##################################################")
print("#                                                #")
print("#  Shapespyer - soft matter structure generator  #")
print("#               ver. 0.1.7 (beta)                #")
print("#                                                #")
print("#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #")
print("#          Daresbury Laboratory, SCD, STFC/UKRI  #")
print("#                                                #")
print("##################################################\n")

#sname = "shape.py"
#sname = sys.argv[0]
sname = os.path.basename(sys.argv[0])

logger = logging.getLogger(__name__)

nargs = len(sys.argv) - 1

if nargs < 1:
    #print(f"Too few options / arguments!\n")
    print(f"{sname}:: At least one option is expected!\n")
    print(f"{sname}:: Try '{sname} --help'\n")
    sys.exit(1)


#generate_shape


### MAIN ###

def main(argv):

    sname = os.path.basename(argv[0])

    # Molecule.readSF(argv[1])
    # sys.exit(0)

    # DEFAULTS & CONVENTIONS
    dinp = '.'
    dout = '.'
    sxyz = '.xyz'
    spdb = '.pdb'
    sdlp = '.dlp'
    sdlm = '.dlm'
    sgro = '.gro'
    ssml = '.sml'

    exts = [sgro, sxyz, ssml, spdb, sdlp, sdlm] #, spdb, sdpd]  # supported file extensions so far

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

##### - COMMAND-LINE / YAML INPUT / HELP - START

    shape_options = ShapeOptions()
    input_options = InputOptions()
    output_options = OutputOptions()
    molecule_options = MoleculeOptions()

    inpPars = InputParser(
        shape_options, input_options, output_options, molecule_options
    )
    
    logger.info("Parsing input parameters (from CLI or YAML) ...")
    try:
        inpPars.parseCLI(argv)
    except Exception as e:
        logger.exception(e)
        logger.error("FULL STOP!!!")
        sys.exit(1)
    logger.info("Parsing input parameters - DONE")

##### - COMMAND-LINE / YAML INPUT / HELP - END

##### - ARGUMENTS ANALYSIS - START
    # AB: retain the sign only in shape_options.slv_buff
    BUFF = abs(shape_options.slv_buff) # nm - rescale for Angstroems!

    print(f"{sname}::main(): Check globals & defaults:\n"
          f"Pi = {Pi}, 2*pi = {TwoPi}, TINY = {TINY}, HUGE = {HUGE}\n"
          f"BUFF = {BUFF}, DMIN = {shape_options.dmin}, RMIN = {shape_options.cavr},\n")

    if len(molecule_options.molids) > 0:
        molecule_options.molid = molecule_options.molids[0]
    else:
        molecule_options.molids = [molecule_options.molid]

    if len(molecule_options.names) >= 1:
        molecule_options.resnm = ResNM[molecule_options.names[0]]

    shape = shape_options.shape
    if shape_options.layers[0] > 1:
        if shape.is_ball:
            shape.name = 'ves' # TODO check if pinned ball SHOULD reset to ves
            print(f"\n{sname}::main(): Requested number of layers {shape_options.layers[0]} > 1 "
                  f" for 'ball' shape -> reset to 'ves' (vesicle) shape!..")
        if not (shape.is_vesicle and not shape.is_pinned):
            shape_options.layers = 1
    elif shape.is_vesicle and not shape.is_pinned:
        shape_options.layers = 2

    iext = input_options.file[-4:]
    if input_options.file[:6] != 'CONFIG' and input_options.file[:5] != 'FIELD':
        print(f"{sname}::main(): Input file extension: '" + iext + "'\n")
    if (iext not in exts) and input_options.file[:6] != 'CONFIG' and input_options.file[:5] != 'FIELD':
        if iext[1] == '.':
            print(f"{sname}::main(): Unsupported input extension: '" + iext + "' [.xyz/.pdb/.gro; optional .dlp/.dlm for DL_POLY/DL_MESO CONFIG/FIELD]\n")
        else:
            print(f"{sname}::main(): Unsupported input file-name: '" + input_options.file + "' [no extension => DL_POLY/DL_MESO 'CONFIG', DL_MESO 'FIELD']\n")
        sys.exit(2)
    # else :
    #   print(f"{sname}::main(): Using input file: '"+finp+"'\n")

    if iext == ssml:
        if shape.is_smiles:
            shape_options.smiles = True
        else:
            print(f"{sname}::main(): Unsupported input file-name: '" + input_options.file +
                  "' for shape '"+ str(shape) +"' - try '-i smiles.sml -s smiles' ...\n")
            sys.exit(2)
    molecule_options.npick
    print(f"{sname}::main(): Requested molecule names and ids: { molecule_options.names} -> {molecule_options.resnm.name} & "
          f"{molecule_options.molids} -> {molecule_options.molid} ({molecule_options.npick})\n")

    print(f"{sname}::main(): Requested molecule 'bone' indices: {molecule_options.mint} ... {molecule_options.mext} & "
          f"({molecule_options.npick})\n")

    if molecule_options.npick != len(molecule_options.names) or molecule_options.npick != len(molecule_options.molids):
        mpick = max(len(molecule_options.names),len(molecule_options.molids))
        print(f"{sname}::main(): Number of requested unique molecules ({molecule_options.npick}) =/= "
              f"number of given molecule names ({len(molecule_options.names)}) or "
              f"number of given molecule indices ({len(molecule_options.molids)}) - "
              f"setting it to {mpick}")
        molecule_options.npick = mpick

    sfrc  = ''
    fmax  = 0
    # AB: get a copy of the input for fractions as it's going to be adjusted below!
    if not shape.can_have_fracs:
        molecule_options.fracs = []
    inpFracs = []

    for frcs in molecule_options.fracs:
        inpFracs.append(frcs.copy())
    msurf = len(inpFracs)
    print(f"{sname}::main(): Species' fractions from input = {molecule_options.fracs}")
    if msurf > shape_options.layers[0]:  # 2:
        # print(f"\n{sname}::main(): Surfaces with {msurf} layers (leaflets) > 2 "
        #       f"are not supported yet - FULL STOP!!!")
        print(f"\n{sname}::main(): Number of fraction sets {msurf} > {shape_options.layers[0]} "
              f"number of (mono-)layers - FULL STOP!!!")
        sys.exit(1)
    elif msurf > 0:
        fmax = max([ len(frcs) for frcs in molecule_options.fracs ])
        if fmax > molecule_options.npick:
            print(f"{sname}::main(): Max number of species' fractions ({fmax}) > "
                  f"number of species to be picked ({molecule_options.npick}) - FULL STOP!!!")
            sys.exit(1)
        fmin = min([ len(frcs) for frcs in molecule_options.fracs ])
        if fmin > 0:
            for frcs in inpFracs:
                fsum = 0
                for frc in frcs:
                    fsum += frc
                sfrc1 = '-'
                for i in range(0, len(frcs)):
                    frcs[i] /= fsum
                    sfrc += sfrc1+str(int(frcs[i]*100.0))
                    sfrc1 = 'x'
                for i in range(1, len(frcs)):
                    frcs[i] = frcs[i-1] + frcs[i]
            sfrc = sfrc[1:]
            print(f"{sname}::main(): Species' fractions from input = {inpFracs} / "
                  f"{[ sum(frcs) for frcs in inpFracs ]} -> '{sfrc}'")
            # print(f"{sname}::main(): Species' fractions from input = {molecule_options.fracs} / "
            #       f"{[ sum(frcs) for frcs in molecule_options.fracs ]} -> '{sfrc}'")
        else:
            print(f"{sname}::main(): Min number of species' fractions ({fmin}) < 2 "
                  f"does not make sense for random placement ({molecule_options.npick}) - FULL STOP!!!")
            sys.exit(1)
    else:
        msurf = 1
        print(f"{sname}::main(): Number of layers to generate msurf = {msurf} "
              f"{len(molecule_options.fracs)} -> {molecule_options.fracs} ...")

    mpick = molecule_options.npick-1

    if shape_options.random:
        mpick = -mpick

    setname = ''
    unique = []
    for rnm in molecule_options.names:
        if rnm not in unique:
            setname += rnm+'-'
            unique.append(rnm)
    rnames = setname[:-1]
    molecule_options.resnm = ResNM[setname[:-1].upper()]
    molecule_options.names = unique

    print(f"\n{sname}::main(): names suffix = '{molecule_options.resnm.name}' =?= '{rnames}' (rnames) "
          f" based on unique names '{molecule_options.names}' ...")

    mols_in = []
    print(f"{sname}::main(): Created {mols_in} - empty input list of species")
    mols_out = []
    print(f"{sname}::main(): Created {mols_out} - empty (output) list of species\n")

    if not shape_options.smiles:
        for i in range(molecule_options.npick):
            mols_out.append(MolSet(i, 0, sname=molecule_options.names[i], stype='output'))
            print(f"{sname}::main(): Added {mols_out[i]} to the output list of species\n")

### - Output file naming - START
    
    oext = ''
    print(f"{sname}::main(): Initial user-provided output name = {output_options.file}")
    if isinstance(output_options.file,str):
        if len(output_options.file) > 4:
            # MS: if directly calling file CONFIG or starts as such, assume it is DL_POLY or DL_MESO
            if output_options.file[:6] == 'CONFIG':
                print(f"{sname}::main(): User-provided output file name '{output_options.file}' => DL_POLY/DL_MESO format")
                # MS: 'dummy' extension added here to avoid full file name construction below
                #     but distinguishing between DL_POLY/DL_MESO based on any specified DPD length unit 
                oext = sdlp if shape_options.ldpd == 0.1 else sdlm
                output_options.base = output_options.file
            else:
                oext = output_options.file[-4:]
                print(f"{sname}::main(): User-provided output file name '{output_options.file}' => extension '{oext}'\n")
                output_options.base = output_options.file[:-4]
            if (oext not in exts):
                print(f"{sname}::main(): Unsupported output file extension '{oext}' - FULL STOP!!!")
                sys.exit(0)
            output_options.ext = oext
    else:
        if output_options.ext == sdlp or output_options.ext == sdlm:
            print(f"{sname}::main(): User did not provide the output file name - will construct it as 'CONFIG_' + 'base name'")
            fout = 'CONFIG_' + str(output_options.base)
            
        else: 
            print(f"{sname}::main(): User did not provide the output file name - will construct it as 'base name' + 'extension'")
            fout = str(output_options.base + output_options.ext)
        output_options.file = fout

    if len(oext) < 4:  # the extension was provided by user separately => construct the full file name ...
        if isinstance(output_options.base,str) and len(output_options.base) > 0:
            print(f"{sname}::main(): User-provided output file name base "
                  f"'{output_options.base}' (given separately)")
            if isinstance(output_options.ext,str) and len(output_options.ext) > 0 and output_options.ext[0] == '.':
                if output_options.ext == sdlp or output_options.ext == sdlm:
                    print(f"{sname}::main(): User-provided output file extension "
                          f"'{output_options.ext}' (given separately: will append 'CONFIG_' to beginning of file name)")
                else: 
                    print(f"{sname}::main(): User-provided output file extension "
                          f"'{output_options.ext}' (given separately or by default)")
            else:
                print(f"{sname}::main(): Unsupported output file extension '{output_options.ext}' - FULL STOP!!!")
                sys.exit(0)
        else:
            print(f"{sname}::main(): Unsupported output file extension '{output_options.ext}' - FULL STOP!!!")
            sys.exit(0)

        if len(output_options.ext) > 0 and (output_options.ext not in exts):
            print(
                f"{sname}::main(): Unsupported output extension: '" + output_options.ext + "' [.xyz/.pdb/.gro; optional .dlp/.dlm for DL_POLY/DL_MESO CONFIG]\n")
            sys.exit(3)
        # else :
        #   print(f"{sname}::main(): Using output file: '"+fout+"' (extension: '"+oext+"')\n")

        # AB: add unique solute (residue) names as a suffix to the output file name
        
        output_options.base = output_options.base + '_' + molecule_options.resnm.name

        if len(molecule_options.mint) > 0:
            smint = ''
            for m in molecule_options.mint:
                smint +=str(m) + '-'
            smint = smint[:-1]
            output_options.base = output_options.base + '_mi' + smint
        if len(molecule_options.mext) > 0:
            smext = ''
            for m in molecule_options.mext:
                smext +=str(m) + '-'
            smext = smext[:-1]
            output_options.base = output_options.base + '_mx' + smext

        if molecule_options.fracs:
            output_options.base = output_options.base + '_frc' + sfrc
        if shape_options.random:
            output_options.base = output_options.base + '_rnd'

        # AB: add unique solute (residue) names as a suffix to the output file name
        output_options.base = output_options.base + '_' + str(shape)

        # AB: commenting this out because npick should be deprecated as an input parameter
        # AB: npick is now determined from the lengths of input lists, so is still used 'internally'
        # if molecule_options.npick > 1:
        #     #if npick != len(mint):
        #     #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
        #     #          f"number of 'bone' internal indices ({len(mint)})")
        #     #    sys.exit(1)
        #     #if npick != len(mext):
        #     #    print(f"{sname}::main(): Number of requested molecules ({npick}) =/= "
        #     #          f"number of 'bone' external indices ({len(mext)})")
        #     #    sys.exit(1)
        #     if abs(ishape) > 5:
        #         output_options.base = output_options.base + '_np' + str(molecule_options.npick) + '_lat' + str(shape_options.nlatx) + 'x' + str(shape_options.nlaty) + 'x' + str(shape_options.nlatz))
        #     elif ishape in {-1,-2}:
        #         output_options.base = output_options.base + '_np' + str(molecule_options.npick))
        #     else:
        #         output_options.base = output_options.base + '_np' + str(molecule_options.npick) + '_lr' + str(shape_options.lring))
        # elif ishape in {-1,-2}:
        
        if shape.is_smiles or shape.is_waves:
            pass
        elif shape.is_bilayer:
            output_options.base = output_options.base + '_ns' + str(shape_options.nside) + '_zsep' + str(shape_options.zsep)
        elif shape.is_lattice:
            output_options.base = output_options.base + '_lat' + str(shape_options.nlatx) + 'x' + str(shape_options.nlaty) + 'x' + str(shape_options.nlatz)
        elif shape_options.lring + shape_options.nmols > 1:
            if shape_options.lring > 1:
                output_options.base = output_options.base+ '_lr' + str(shape_options.lring)
            if shape_options.layers[0] > 2:
                output_options.base = output_options.base + '_ml' + str(shape_options.layers[0])
            elif not shape.is_vesicle and shape_options.layers[0] > 1:
                output_options.base = output_options.base + '_ml' + str(shape_options.layers[0])
        else:
            rm = round(shape_options.cavr * 10., 2)
            srm = "{:<5}".format(rm).strip().rstrip('0')
            if srm[-1:] == '.': srm = srm[:-1]
            output_options.base = output_options.base + '_cr' + srm + 'A'

        if shape_options.turns == -1: 
            shape_options.turns = 1

        if abs(shape_options.turns) > 1:  # non-default TURNS (for a 'rod')
            output_options.base = output_options.base + '_nt' + str(shape_options.turns)
        # AB: deprecated - ?
        # if shape_options.turns > 1:
        #     output_options.base = output_options.base + '_ndte' + str(shape_options.turns)
        # elif shape_options.turns < -1:
        #     output_options.base = output_options.base + '_ndto' + str(abs(shape_options.turns))
        #     shape_options.nstep = 0
        
        # if shape_options.nstep > 0:
        #     output_options.base = output_options.base + '_nstu' + str(shape_options.nstep)
        # elif shape_options.nstep < 0:
        #     output_options.base = output_options.base + '_nstd' + str(abs(shape_options.nstep))

        if shape_options.alpha > TINY:  # non-default LEFT
            output_options.base = output_options.base + '_azml' + str(shape_options.alpha)
        elif shape_options.alpha < -TINY:  # non-default RIGHT
            output_options.base = output_options.base + '_azmr' + str(abs(shape_options.alpha))

        if shape_options.theta > TINY:  # non-default UP
            output_options.base = output_options.base + '_altu' + str(shape_options.theta)
        elif shape_options.theta < -TINY:  # non-default DOWN
            output_options.base = output_options.base + '_altd' + str(abs(shape_options.theta))

        if shape_options.fxz:
            output_options.base = output_options.base + '_fxz'
        if shape_options.rev:
            output_options.base = output_options.base + '_rev'
        if shape_options.pin:
            output_options.base = output_options.base + '_pin'

        if shape_options.alignz:  # aligning along OZ
            output_options.base = output_options.base + '_az'

        if shape_options.origin is not ShapeOrigin.COG:  # non-default origin
            output_options.base = output_options.base + '_' + shape_options.origin.name
        
        if len(shape_options.offset) > 1:
            print(f"{sname}::main(): Required origin offset = {shape_options.offset}\n")
            soff = ''
            for val in shape_options.offset:
                sval = "{:<5}".format(val).strip().rstrip('0')
                soff += sval + '-'
            soff = soff[:-1]
            output_options.base = output_options.base + '_off'

        #if shape_options.dmin != 0.5:  # non-default shape_options.dmin
        if abs(shape_options.dmin - 0.5) > TINY:  # non-default shape_options.dmin
            dm = shape_options.dmin
            if dm < 1.0:
                dm *= 10.0
            sdm = "{:<5}".format(dm).strip().rstrip('0')
            if sdm[-1:] == '.': sdm = sdm[:-1]
            output_options.base = output_options.base + '_dm' + sdm + 'A'

        #if shape_options.slv_buff != 1.0:  # non-default BUFF
        #    sb = shape_options.slv_buff * 10.0
        if abs(BUFF - 1.0) > TINY:  # non-default BUFF
            sb = BUFF * 10.0
            sbf = "{:<5}".format(sb).strip().rstrip('0')
            if sbf[-1:] == '.': sbf = sbf[:-1]
            output_options.base = output_options.base + '_sb' + sbf + 'A'

        # MS: add 'CONFIG_' to beginning of output file name if for DL_POLY/DL_MESO (don't use extension in filename)
        if output_options.ext == sdlp or output_options.ext == sdlm:
            if output_options.base[:6] != 'CONFIG':
                output_options.base = 'CONFIG_'+str(output_options.base)
            fout = str(output_options.base)
        else:
            fout = str(output_options.base + output_options.ext)
            if len(output_options.ext) < 1:
                output_options.ext = fout[-4:]
                if '.' not in output_options.ext:
                    output_options.ext = ""

        print(f"\n{sname}::main(): base name = '{output_options.base}' => '{fout}' (fout) ...")

        if output_options.file != output_options.base+output_options.ext:
        # if output_options.file != 'config_out.gro':
        #     print(f"\n{sname}::main(): user-provided output file name = '{output_options.file}'")
        # else:
            # MS: omit file extension if .dlp or .dlm is selected and add 'CONFIG_' to beginning instead
            if output_options.ext == sdlp or output_options.ext==sdlm:
                output_options.file = output_options.base
            else:
                output_options.file = output_options.base + output_options.ext
            print(f"\n{sname}::main(): input-based output file name = '{output_options.file}'")

    ### - Output file naming - DONE

    rmin = shape_options.cavr  # min radius of the interior surface
    #rmin = max(shape_options.cavr, shape_options.dmin * shape_options.lring / TwoPi)
    print(f"{sname}::main(): Using Nmol = " + str(max(shape_options.lring, shape_options.nmols)))  # \n")
    print(f"{sname}::main(): Using Nlay = " + str(shape_options.layers[0]))  # \n")
    print(f"{sname}::main(): Using Dmin = " + str(shape_options.dmin) + " for min separation between heavy atoms")  # \n")
    print(f"{sname}::main(): Using Rmin = " + str(rmin) + " for target internal radius (if applicable)")  # \n")
    print(f"{sname}::main(): Using Rbuf = " + str(shape_options.slv_buff) + " for solvation buffer\n")

    # AB: dump the input for reference
    OptionsSerDes.dump_validated_yaml(
        shape_options, input_options, output_options, molecule_options
    )

##### - ARGUMENTS ANALYSIS - DONE

    matms = 0
    natms = 0
    mmols = 0

    gbox = []
    cbox = []

    # Remark / comment lines from the input file if any
    rems_inp = []
    rems_add = ""

    # SMILES style input for molecules to be generated from scratch
    smiles = []
    snames = []

    # Length / distance scaling factor (seems only needed for SMILES: A -> nm)
    #rscale = 1.0

    if os.path.isdir(input_options.path):

        dfinp = str(input_options.path + '/' + input_options.file)
        dfout = str(output_options.path + '/' + output_options.file)

        if os.path.isfile(dfinp):

            print(f"{sname}::main(): Doing: input '" + input_options.file + "' => output '" + output_options.file + "'\n")

            # Reading input for molecules

            if input_options.file[-4:] == ssml:
            #if shape_options.smiles:

                fsml = smlFile(dfinp)
                fsml.readInSmiles(rems_inp, smiles, snames, gbox,
                                  molecule_options.names, molecule_options.molids) #, verbose=True)
                rems_add = " from SMILES"

                # if output_options.ext == sgro:
                #    rscale = 0.1  # angstrom -> nm

                dbkinks = []  # list of elements that can produce 'kinks' due to double bounds
                #dbkinks = ['C'] #  ['C','O','P'] # ['C','O','P']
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
                                                                                                withTopology = False, #True,
                                                                                                alignZ = shape_options.alignz,
                                                                                                verbose = False))
                            print(f"\n{sname}::main(): Added new molecule {i} based on SMILES '{smile}' \n"
                                  f" {mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(mols_out[i][-1])} ...\n")
                            #mols_out[i][-1].refresh() #updateRvecs()
                            #print(f"\n{sname}::main(): Refreshed molecule {i} based on SMILES '{smile}' \n"
                            #      f" {mols_out[i][-1]}', chemf = '{chemf}', natoms = {len(mols_out[i][-1])} ...\n")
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
                              f" name = '{mols_out[i][-1].name}', chemf = '{chemf}', natoms = {len(mols_out[i][-1])} ...\n")

            elif input_options.file[-4:] == sgro:

                fgro = iogro.groFile(dfinp)
                fgro.readInMols(rems_inp, mols_in, gbox, tuple(molecule_options.names), tuple(molecule_options.molids))

                hbox = 0.0
                hmax = 0.0
                if len(gbox) > 0:
                    hbox = np.array(gbox) * 0.5
                    hmax = np.amax(hbox)
                    print(f"{sname}::main(): Read-in GRO box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox))  # +"\n")

                    cbox = np.array(gbox)

                    shape_options.inpbox = True
                    if not shape_options.inpbox:
                        gbox[0] = 0.0
                        gbox[1] = 0.0
                        gbox[2] = 0.0

                    print(f"{sname}::main(): Read-in INI box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox) + \
                          "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox) + "\n")

            elif input_options.file[-4:] == sxyz:
                #TODO: REFACTOR in new style:
                #TODO: object lists to replace arrays
                #TODO: reading template molecules for each species from separate files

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

            elif input_options.file[:6] == 'CONFIG' or input_options.file[-4:] == sdlp or input_options.file[-4:] == sdlm:
                #MS: currently assumes entire CONFIG file contains a single template molecule
                #MS: molecule name either taken from user input (if provided) or given default name
                #TODO: REFACTOR to use after reading in FIELD file to separate out and name individual molecules

                fconf = ioconfig.CONFIGFile(dfinp)
                mol_name = tuple(molecule_options.names) if len(molecule_options.names)>0 else ('MOLECULE')

                # rescale positions to nm according to user input (default 0.1 for angstroms in DL_POLY, user selects for DL_MESO/DPD)


                lenscale = shape_options.ldpd
                fconf.readInMols(rems_inp, mols_in, gbox, mol_name, lenscale)

            elif input_options.file[:5] == 'FIELD':
                #MS: reads DL_MESO FIELD file to find template molecule
                #MS: currently rejects DL_POLY FIELD files as these can only be used with a CONFIG file
                #TODO: REFACTOR to use contents of either type of FIELD file with a CONFIG file (see above)

                ffld = iofield.FIELDFile(dfinp)

                # rescale positions to nm according to user input

                lenscale = shape_options.ldpd
                ffld.readInMols(rems_inp, mols_in, gbox, tuple(molecule_options.names), lenscale)

            elif input_options.file[-4:]==spdb:

                fpdb = iopdb.pdbFile(dfinp)
                
                # MS: automatically rescales positions and box size from angstroms to nm
                #     (removes restriction to only use PDB files for bilayers)
                
                fpdb.readInMols(rems_inp, mols_in, gbox, tuple(molecule_options.names), tuple(molecule_options.molids))

                #if ishape != 8:  # AB: any better solution?
                #    shape_options.dmin *= 10.0
                #    rmin *= 10.0
                
                #     for mols in mols_in:
                #         for mol in mols:
                #             for atm in mol.items:
                #                 atm.setRvec(atm.getRvec()*0.1)
                #     if isinstance(gbox, list) and len(gbox) > 2:
                #         gbox[0] *= 0.1
                #         gbox[1] *= 0.1
                #         gbox[2] *= 0.1
                #         cbox = np.array(gbox)
                #         shape_options.inpbox = True
                #         if not shape_options.inpbox:
                #             gbox[0] = 0.0
                #             gbox[1] = 0.0
                #             gbox[2] = 0.0

            else:
                print(f"{sname}::main(): Unrecongnised input format: '" +
                      output_options.file + "' [no extension => DL_POLY/DL_MESO CONFIG]\n")
                sys.exit(2)

            if not shape_options.smiles:

##### - Ordering species - START
                # AB: making sure the order of species is as specified in the input
                slen = -1
                if output_options.ext == spdb: slen = 4
                mols_inp = []
                for i in range(len(molecule_options.names)):
                    for j in range(len(mols_in)):
                        if slen == 4:
                            if (molecule_options.names[i])[:slen] == (mols_in[j][0].getName())[:slen]:
                                mols_inp.append(mols_in[j])
                                mols_inp[-1].indx = i
                                break
                        elif molecule_options.names[i] == mols_in[j][0].getName():
                            mols_inp.append(mols_in[j])
                            mols_inp[-1].indx = i
                            break
                if len(mols_in) != len(mols_inp):
                    print(f"\n{sname}::main(): Numbers of read-in and expected "
                          f"distinct molecules (species) differ - FULL STOP!!! ")
                    sys.exit(1)

                print(f"{sname}::main(): Read-in {mols_in}")

                mols_in = mols_inp
##### - Ordering species - DONE

                print(f"{sname}::main(): Ordered {mols_inp}")

                mmols = len(mols_in)
                if mmols > 0:
                    print(f"{sname}::main(): Read-in M_mols = " + str(mmols) +
                          ", Mol_Names = " + str([mol.name for mol in mols_in[:]]) +
                          ", N_mols = " + str([len(molset) for molset in mols_in]) +
                          ", N_atms = " + str([len(molset[0]) for molset in mols_in]) +
                          ", M_atms = " + str(sum(len(mols) for molset in mols_in for mols in molset)) + "\n")
                
##### - Figuring out bonding connections within molecule(s) - experimental!
                # print(f"\n{sname}::main(): *** Topology guessing based on .gro file (experimental) - START ***")
                #
                # #mols_in[0][0].assignBonds()
                # mols_in[0][0].guessBondsFromDistances()
                # mols_in[0][0].guessBondsFromAtomNames()
                #
                # print(f"\n{sname}::main(): *** Topology guessing based on .gro file (experimental) - END ***\n")
##### - Figuring out bonding connections within molecule(s) - DONE

##### - Density calculation - START
                if shape.is_dens:
                    #and isinstance(shape_options.density_names, list) \
                    #and len(shape_options.density_names) > 0:
                    

                    print(f"\n{sname}::main(): DensNames = {shape_options.density_names} - "
                          f"doing density calcs ...")

                    rgrid = shape_options.dens_range

                    rlen = 1.0
                    molsys = MolSys(sname='mols_inp', stype='input',
                                    molsets=mols_in, vbox=list(gbox[:3]))

                    mtot = molsys.getMass()
                    isElemMass = molsys.setMassElems()
                    if not isElemMass:
                        print(f"\n{sname}::main(): MolSys failed to reset mass (a.u.) of all "
                              f"{int(mtot)} atoms -> {molsys.getMass()} "
                              f"(isMassElems = {molsys.isMassElems})")
                    else:
                        print(f"\n{sname}::main(): MolSys resetting mass (a.u.) of all "
                              f"{int(mtot)} atoms -> {molsys.getMass()} "
                              f"(isMassElems = {molsys.isMassElems})")

                    #if input_options.file[-4:] == sgro:
                    #rcom, rcog = molsys.getRvecs(isupdate=True)
                    rcom = molsys.items[0].getRcom(isupdate=True)
                    rcog = molsys.items[0].getRcog(isupdate=True)
                    print(f"\n{sname}::main(): MolSys(inp) initial Rcom[0] = {rcom}")
                    print(f"{sname}::main(): MolSys(inp) initial Rcog[0] = {rcog}")

                    rcom, rcog = molsys.getRvecs(isupdate=True)
                    print(f"\n{sname}::main(): MolSys(inp) initial Rcom[:] = {rcom}")
                    print(f"{sname}::main(): MolSys(inp) initial Rcog[:] = {rcog}")

                    # AB: center the system at the origin
                    bmin, bmax = molsys.getDims()
                    bbox = np.array(bmax) - np.array(bmin)
                    borg = (np.array(bmax) + np.array(bmin))*0.5
                    rcob = Vec3(*borg)

                    # cbox = bbox.copy()
                    # box0 = cbox.copy()
                    hbox = Vec3(*gbox)*0.5

                    molsys.moveBy(-hbox)

                    rcom = molsys.items[0].getRcom(isupdate=True)
                    rcog = molsys.items[0].getRcog(isupdate=True)
                    print(f"\n{sname}::main(): MolSys(inp) initial Rcom[0] = {rcom}")
                    print(f"{sname}::main(): MolSys(inp) initial Rcog[0] = {rcog}")

                    rcom, rcog = molsys.getRvecs(isupdate=True)
                    print(f"\n{sname}::main(): MolSys(inp) initial Rcom[:] = {rcom}")
                    print(f"{sname}::main(): MolSys(inp) initial Rcog[:] = {rcog}")

                    if molecule_options.names[-1] == 'TIP3':
                        rcom_pbc = Vec3()
                        rcog_pbc = Vec3()
                        mass_mset= 0.0
                        for im, molset in enumerate(molsys.items[:-1]):
                            # AB: testing / debugging
                            # rcom_mset = Vec3()
                            # rcog_mset = Vec3()
                            # for mol in molset:
                            #     rcom_mol, rcog_mol = mol.getRvecs(isupdate=True, box=cbox)
                            #     rcom_mset += rcom_mol * mol.getMass()
                            #     rcog_mset += rcog_mol
                            # rcom_mset /= molset.getMass()
                            # rcog_mset /= float(len(molset.items))

                            rcom0, rcog0 = molset.items[0].getRvecs(isupdate=True, box=cbox, isMolPBC=True)
                            rcom_mset = rcom0.copy() * molset.items[0].getMass()
                            rcog_mset = rcog0.copy()
                            for mol in molset[1:]:
                                rcom, rcog = mol.getRvecs(isupdate=True, box=cbox, isMolPBC=True)
                                rvec = rcom0 + pbc(rcom - rcom0, cbox)
                                rcom0 = rcom.copy()
                                mol.moveBy(rvec - rcom)
                                rcom_mset += rcom * mol.getMass()
                                rcog_mset += rcog
                            rcom_mset /= molset.getMass()
                            rcog_mset /= float(len(molset.items))

                            #rcom_mset, rcog_mset = molset.getRvecs(isupdate=True, box=cbox, isMolPBC=True)
                            print(f"\n{sname}::main(): MolSet *PBC* Rcom[{im}] = {rcom_mset} "
                                  f"for {molset.name} of {molset.getMass()} m.a.u.- initial")
                            print(f"{sname}::main(): MolSet *PBC* Rcog[{im}] = {rcog_mset} "
                                  f"for {molset.name} of {molset.nitems} atoms  - initial")

                            mass_mset+= molset.getMass()
                            rcom_pbc += rcom_mset * molset.getMass()
                            rcog_pbc += rcog_mset
                        rcom_pbc /= mass_mset
                        rcog_pbc /= float(len(molsys.items[:-1]))
                        print(f"\n{sname}::main(): MolSet *PBC* Rcom[:] = {rcom_pbc} - initial")
                        print(f"{sname}::main(): MolSet *PBC* Rcog[:] = {rcog_pbc} - initial")
                    else:
                        rcom_pbc, rcog_pbc = molsys.getRvecs(isupdate=True, box=cbox)#, isMolPBC=True)
                        print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rcom_pbc} - initial")
                        print(f"{sname}::main(): MolSys *PBC* Rcog = {rcog_pbc} - initial")

                    # AB: just a test
                    rpbc = molsys.getRcomPBC(cbox)
                    print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc} "
                          f"<-> Rcom[0] = {molsys.items[0].getRcomPBC(cbox)} ")
                    rpbc = molsys.getRcogPBC(cbox)
                    print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc} "
                          f"<-> Rcog[0] = {molsys.items[0].getRcogPBC(cbox)} ")

                    if shape_options.origin is ShapeOrigin.COB:
                        org = hbox
                    elif shape_options.origin == ShapeOrigin.COM:
                        org = rcom_pbc
                    else:
                        org = rcog_pbc

                    molsys.moveBy(-org)
                    org = Vec3()

                    # AB: just a test
                    rpbc = molsys.getRcomPBC(cbox)
                    print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc} "
                          f"<-> Rcom[0] = {molsys.items[0].getRcomPBC(cbox)} ")
                    rpbc = molsys.getRcogPBC(cbox)
                    print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc} "
                          f"<-> Rcog[0] = {molsys.items[0].getRcogPBC(cbox)} ")

                    if molecule_options.names[-1] == 'TIP3':
                        rcom_pbc = Vec3()
                        rcog_pbc = Vec3()
                        mass_mset= 0.0
                        for im, molset in enumerate(molsys.items[1:]):
                            rcom_mset, rcog_mset = molset.getRvecs(isupdate=True, box=cbox, isMolPBC=True)
                            print(f"\n{sname}::main(): MolSet *PBC* Rcom[{im}] = {rcom_mset} "
                                  f"for {molset.name} of {molset.getMass()} m.a.u.- final")
                            print(f"{sname}::main(): MolSet *PBC* Rcog[{im}] = {rcog_mset} "
                                  f"for {molset.name} of {molset.nitems} atoms - final")
                            mass_mset+= molset.getMass()
                            rcom_pbc += rcom_mset * molset.getMass()
                            rcog_pbc += rcog_mset
                        rcom_pbc /= mass_mset
                        rcog_pbc /= float(len(molsys.items))
                        print(f"\n{sname}::main(): MolSet *PBC* R'com[:] = {rcom_pbc} - final")
                        print(f"{sname}::main(): MolSet *PBC* R'cog[:] = {rcog_pbc} - final")
                    else:
                        rcom_pbc, rcog_pbc = molsys.getRvecs(isupdate=True, box=cbox, isMolPBC=True)
                        print(f"\n{sname}::main(): MolSys *PBC* R'com = {rcom_pbc} - final")
                        print(f"{sname}::main(): MolSys *PBC* R'cog = {rcog_pbc} - final")

                    # AB: just a test
                    rpbc = molsys.getRcomPBC(cbox)
                    print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc} - total")
                    rpbc = molsys.getRcogPBC(cbox)
                    print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc} - total")

                    inpName = input_options.file[:-4]
                    sframe  = ''
                    if 'frame' in inpName:
                        iframe = inpName.find('frame')
                        sframe = '_'+inpName[iframe:]
                        inpName= inpName[:iframe]

                    fsfx = 'Rc'+str(rgrid[0])+'-'+str(rgrid[1])+'-'+str(rgrid[2])+'nm_' + shape_options.origin.name
                    if 'msys' in shape_options.density_names:
                        inpName += fsfx+'_msys'+sframe
                        shape_options.density_names.remove('msys')
                        molsys.radialDensities(rorg=org, rmin=rgrid[1], rmax=rgrid[0], dbin=rgrid[2],
                                               clist=molecule_options.names,
                                               dlist=shape_options.density_names,
                                               bname=inpName)
                                               #bname=input_options.file[:-4]+fsfx+'_msys')
                    if 'mset' in shape_options.density_names:
                        inpName += fsfx+'_mset_' #+molset.name+sframe
                        shape_options.density_names.remove('mset')
                        for molset in molsys.items:
                            inpNameSet = inpName + molset.name + sframe
                            molsys.radialDensities(rorg=org, rmin=rgrid[1], rmax=rgrid[0], dbin=rgrid[2],
                                                   clist=molecule_options.names,
                                                   dlist=shape_options.density_names,
                                                   bname=inpNameSet)
                                                   #bname=input_options.file[:-4]+fsfx+'_mset_'+molset.name)

                    # AB: output initial PBC config
                    mols_out = molsys.items
                    rems = "GRO coords for molecule set " + setname[:-1] + rems_add
                    fout = dfout
                    fout = fout.replace('.gro', '_PBCmols.gro')
                    fgrow = iogro.groFile(fout, 'w')
                    fgrow.writeOutMols(rems, cbox, mols_out)

                    # AB: Exit for now
                    sys.exit(0)
##### - Density calculation - DONE

##### - Backbone directors - START
                # AB: check for the (back-)bone specs (mint/mext) and reset if needed
                isreset_mint = False
                if len(molecule_options.mint) < len(mols_in):
                    print(f"{sname}::main(): WARNING! number of mint indices {len(molecule_options.mint)} "
                          f"< {len(mols_in)} (number of species read in) - resetting ...")
                    molecule_options.mint = []
                    isreset_mint = True
                isreset_mext = False
                if len(molecule_options.mext) < len(mols_in):
                    print(f"{sname}::main(): WARNING! number of mext indices {len(molecule_options.mext)} "
                          f"< {len(mols_in)} (number of species read in) - resetting ...")
                    molecule_options.mext = []
                    isreset_mext = True
                if shape.is_backboned: 

                    # AB: figure out the (back-)bone vectors for all species where needed
                    for m in range(len(mols_in)):
                        # AB: assuming atom indexing starts from 'head-group'
                        # AB: take the first (usually 'heavy') atom as (back-)bone 'head'
                        mbeg = 0
                        mend = mols_in[m][0].nitems - 1
                        if isreset_mext:
                            # AB: alternative 'defaults'
                            # if mols_in[m][0].name == 'SDS':
                            #     mbeg = 5  # the first C(H2) on SDS
                            # elif mols_in[m][0].name in {'CTA', 'DTA'}:
                            #     mbeg = 13  # the first C(H2) on CTAB(s)
                            # elif ...
                            if mols_in[m][0].name in molecule_options.names:
                                for ia in range(mols_in[m][0].nitems):
                                    if mols_in[m][0][ia].name[0:1] in ['S', 'N', 'C']:
                                        mbeg = ia
                                        break
                            molecule_options.mext.append(mbeg)
                        else:
                            mbeg = molecule_options.mext[m]
                        # MS: if using full atom model of known molecules, can immediately identify last
                        #     'heavy' atom in (back)-bone - otherwise (especially for CG representations)
                        #     need to scan through particles (backwards) to find last one with a 'heavy' atom
                        if isreset_mint:
                            mlen = len(mols_in[m][0])
                            if mols_in[m][0].name == 'SDS' and mlen == 42:
                                mend = 38 # terminal C(H3) on SDS
                            elif mols_in[m][0].name == 'CTA' and mlen == 44:
                                mend = 40  # terminal C(H3) on C(10)TAB
                            elif mols_in[m][0].name == 'DTA' and mlen == 50:
                                mend = 46  # terminal C(H3) on C(12)TAB=DTAB
                            elif mols_in[m][0].name in molecule_options.names:
                                for ia in range(mols_in[m][0].nitems):
                                    if mols_in[m][0][mend - ia].name[0:1] in ['C', 'N', 'S']:
                                        mend -= ia
                                        break
                            molecule_options.mint.append(mend)
                        else:
                            mend = molecule_options.mint[m]

                        isBackOrder = shape_options.rev
                        if mend < mbeg:
                            isBackOrder = not isBackOrder
                            mend = molecule_options.mext[m]
                            mbeg = molecule_options.mint[m]

                        for n in range(len(mols_in[m])):
                            mols_in[m][n].setBoneBeg(mbeg)
                            mols_in[m][n].setBoneEnd(mend)
                            mols_in[m][n].setBoneOrder(isBackOrder)

                    print(
                        f"{sname}::main(): Setting molecule 'bone' indices: {molecule_options.mint} ... {molecule_options.mext} ->  "
                        f"{str([mol.getBoneInt() for mols in mols_in for mol in mols])} ... "
                        f"{str([mol.getBoneExt() for mols in mols_in for mol in mols])} & "
                        f"({molecule_options.npick} / {mpick})\n")
##### - Backbone directors - DONE

##### - Shape generation - START
                # rmin = max(shape_options.cavr, shape_options.dmin * shape_options.lring / TwoPi)  # min radius of the interior surface
                # print(f"{sname}::main(): Using Dmin = '" + str(shape_options.dmin) + "' for min C-atom separation")  # \n")
                # print(f"{sname}::main(): Using Rmin = '" + str(rmin) + "' for internal radius")  # \n")
                # print(f"{sname}::main(): Using Rbuf = '" + str(shape_options.slv_buff) + "' for solvation buffer \n")

                if shape.is_waves:  # surface placement
                # TODO: rework to use any input file (not just .xyz) for atom coordinates (and put into shapes.designs/protoshapes.py as a class)
                # TODO: coordinate with reworking of shapes.ioports/ioxyz.py into similar form as other input files

                    atms_inp = []
                    axyz_inp = []
                    print(f"{sname}::main(): Created atms_inp of " + str(len(atms_inp)) + " item(s) & axyz_inp of " + \
                          str(len(axyz_inp)) + " item(s) x 3\n")

                    dfinp = str(input_options.path + '/' + fwav)
                    read_mol_xyz(dfinp, rems_inp, atms_inp, axyz_inp)

                    matms = len(atms_inp)
                    natms = len(axyz_inp)

                    print(f"{sname}::main(): Total number of mesh atoms  = {matms} read-in from '{dfinp}'")
                    print(f"{sname}::main(): Total number of mesh points = {natms} read-in from '{dfinp}'")

                    # dimin = 7.0  # angstrom
                    # DMIN2 = dimin*dimin
                    # DMIN4 = 0.25 # nm
                    
                    # MS: all distances now in nm (including coordinates read in from xyz file)
                    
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
                            if is_inc and dxyz2 < (shape_options.dmin ** 2):
                                is_inc = False
                                break
                        if is_inc:
                            latms += 1
                            atms_inc.append(atms_inp[ia])
                            axyz_inc.append(axyz_inp[ia])
                            for isf in range(msurf):
                                mplace = 1
                                if len(inpFracs) > 0: mplace = len(inpFracs[isf])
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
                                    while frnd > inpFracs[0][m]:
                                        m += 1

                                mols_in[m][0].alignBoneToVec(tvec,
                                                             is_flatxz=shape_options.fxz,
                                                             is_invert=shape_options.rev,
                                                             be_verbose=True)
                                molecule_options.mint = []
                                molecule_options.mext = [] # Next two lines append to list:
                                molecule_options.mint.append(mols_in[m][0].bone_int)  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
                                molecule_options.mext.append(mols_in[m][0].bone_ext)  # index of backbone exterior atom - 0 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
                                vec0 = np.array([axyz_inp[iap][0],axyz_inp[iap][1],axyz_inp[iap][2]])  # nm

                                vec0 -= tvec.arr3()*DMIN4/tvec.norm()
                                latms2 = latms/2
                                if (latms2 - int(latms2)) > 0.0:
                                    vec0 -= tvec.arr3()*DMIN4*0.5/tvec.norm()

                                mlast = len(mols_out[m].items)
                                mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_in[m].name, atype='output'))
                                iatms = len(mols_in[m][0].items)
                                for i in range(iatms):
                                    vec2 = mols_in[m][0].items[i].rvec.arr3() - mols_in[m][0].items[molecule_options.mext].rvec.arr3()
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

                    shape_options.slv_buff = 0.0
                    gbox[0] = (xmax-xmin)
                    gbox[1] = (ymax-ymin)
                    gbox[2] = (zmax-zmin)

                    cbox = np.array(gbox)

                    #sys.exit(0)

                # elif ishape == 5:  # spherical vesicle - ORIGINAL
                #
                #     Ball(isvesicle=True, rint=rmin, dmin=shape_options.dmin, ovec=Vec3(),
                #          mols_inp=mols_in, mols_out=mols_out).make(
                #                                               nlring=shape_options.lring,
                #                                               frcl=inpFracs,
                #                                               is_flatxz=shape_options.fxz,
                #                                               is_invert=shape_options.rev,
                #                                               is_pinned=shape_options.pin)
                #                                               # AB: irrelevant here: alpha=alpha, theta=theta)
                #
                #     print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                #     print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")
                #
                #     bmax = max(gbox[:3])
                #     for j in range(min(3,len(gbox))): gbox[j] = bmax

                elif shape.is_vesicle:  # spherical vesicle - NEW

                    sfx = 'nmr'
                    if shape_options.fill is Fill.RINGS or shape_options.fill is Fill.RINGS0:
                        rmin0 = rmin
                        ballO = Ball(isvesicle=True, layers=shape_options.layers,
                                     rint=rmin0, dmin=shape_options.dmin, ovec=Vec3(),
                                     mols_inp=mols_in, mols_out=mols_out)
                        ballO.makeRings(nlring=shape_options.lring,
                                        frcl=inpFracs,
                                        fill=shape_options.fill.name.lower(),
                                        is_flatxz=shape_options.fxz,
                                        is_invert=shape_options.rev,
                                        is_pinned=shape_options.pin)

                    elif shape_options.fill is Fill.FIBO:
                        rmin0 = rmin
                        ballO = Ball(isvesicle=True, layers=shape_options.layers,
                                     rint=rmin0, dmin=shape_options.dmin, ovec=Vec3(),
                                     mols_inp=mols_in, mols_out=mols_out)
                        ballO.makeFibo(nmols=shape_options.nmols,
                                       frcl=inpFracs,
                                       is_flatxz=shape_options.fxz,
                                       is_invert=shape_options.rev,
                                       is_pinned=shape_options.pin)
                        sfx = 'nmf'


                    sub = '_' + str(shape) # + '_'
                    sfx += str(sum([len(ms) for ms in mols_out]))
                    dfout = dfout.replace(sub, sub + '_' + sfx) # )
                    print(f"\n{sname}::main(): Replacing '{sub}' -> '{sub + '_' + sfx}' "
                          f"in the output file name ...")

                    rmin = ballO.getRint()
                    if abs(rmin - rmin0) > TINY and shape_options.lring < 2:
                    # AB: in case '--cavr' option was provided and rmin changed
                        subr = '_'+str(shape)+'_cr'
                        if subr in dfout:
                            rm = round(rmin * 10., 2)
                            srm = "{:<5}".format(rm).strip().rstrip('0')
                            if srm[-1:] == '.': srm = srm[:-1]
                            sfr = '_cr' + srm + 'A'
                            idx0 = dfout.index(subr)
                            idx1 = dfout[idx0+1:].index('_')+idx0+1
                            idx2 = dfout[idx1+1:].find('A')+idx1+2
                            if idx2 > len(dfout):
                                idx2 = -1
                            elif idx2 < 0:
                                idx2 = dfout[idx1+1:].rfind('.')+idx1+1
                            subr = dfout[idx1:idx2]
                            subn = '_cr'+srm+'A'
                            print(f"\n{sname}::main(): Replacing '{subr}' -> '{subn}' "
                                  f"in the output file name ...")
                            dfout = dfout.replace(subr, subn)

                    nmball = sum([len(ms) for ms in mols_out])
                    if ballO.getNmols() != nmball:
                        print(f"\n{sname}::main(): Inconsistent Nmols = {ballO.getNmols()} != {nmball} !..")

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}")

                    bmax = max(gbox[:3])
                    for j in range(min(3,len(gbox))): gbox[j] = bmax
                    
                # elif ishape == 3:  # ball = spherical micelle - ORIGINAL
                #
                #     Ball(rint=rmin, dmin=shape_options.dmin, ovec=Vec3(),
                #          mols_inp=mols_in, mols_out=mols_out).make(
                #                                               nlring=shape_options.lring,
                #                                               frcl=inpFracs,
                #                                               is_flatxz=shape_options.fxz,
                #                                               is_invert=shape_options.rev,
                #                                               is_pinned=shape_options.pin)
                #                                               # AB: irrelevant here: alpha=alpha, theta=theta)
                #
                #     print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                #     print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")
                #
                #     bmax = max(gbox[:3])
                #     for j in range(min(3,len(gbox))): gbox[j] = bmax
                #     #for j in range(len(gbox)): gbox[j] = bmax

                elif shape.is_ball:  # ball = spherical micelle - NEW

                    sfx = 'nmr'
                    if shape_options.fill is Fill.RINGS or shape_options.fill is Fill.RINGS0:
                        rmin0 = rmin
                        ballO = Ball(rint=rmin0, dmin=shape_options.dmin, ovec=Vec3(),
                                     mols_inp=mols_in, mols_out=mols_out)
                        ballO.makeRings(nlring=shape_options.lring,
                                        frcl=inpFracs,
                                        fill=shape_options.fill.name.lower(),
                                        is_flatxz=shape_options.fxz,
                                        is_invert=shape_options.rev,
                                        is_pinned=shape_options.pin)

                    elif shape_options.fill is Fill.FIBO:
                        rmin0 = rmin
                        ballO = Ball(rint=rmin0, dmin=shape_options.dmin, ovec=Vec3(),
                                     mols_inp=mols_in, mols_out=mols_out)
                        ballO.makeFibo(nmols=shape_options.nmols,
                                       frcl=inpFracs,
                                       is_flatxz=shape_options.fxz,
                                       is_invert=shape_options.rev,
                                       is_pinned=shape_options.pin)
                        sfx = 'nmf'

                    sub = '_' + str(shape) # + '_'
                    sfx += str(sum([len(ms) for ms in mols_out]))
                    dfout = dfout.replace(sub, sub + '_' + sfx) #)
                    print(f"\n{sname}::main(): Replacing '{sub}' -> '{sub + '_' + sfx}' "
                          f"in the output file name ...")

                    rmin = ballO.getRint()
                    if abs(rmin - rmin0) > TINY and shape_options.lring < 2:
                    # AB: in case '--cavr' option was provided and rmin changed
                        subr = '_'+str(shape)+'_cr'
                        #print(f"\n{sname}::main(): Replacing '{rmin0}' -> '{rmin}' "
                        #      f" in {subr}")
                        if subr in dfout:
                            rm = round(rmin * 10., 2)
                            srm = "{:<5}".format(rm).strip().rstrip('0')
                            if srm[-1:] == '.': srm = srm[:-1]
                            sfr = '_cr' + srm + 'A'
                            idx0 = dfout.index(subr)
                            idx1 = dfout[idx0+1:].index('_')+idx0+1
                            idx2 = dfout[idx1+1:].find('A')+idx1+2
                            if idx2 > len(dfout):
                                idx2 = -1
                            elif idx2 < 0:
                                idx2 = dfout[idx1+1:].rfind('.')+idx1+1
                            subr = dfout[idx1:idx2]
                            subn = '_cr'+srm+'A'
                            print(f"\n{sname}::main(): Replacing '{subr}' -> '{subn}' "
                                  f"in the output file name ...")
                            dfout = dfout.replace(subr, subn)

                    nmball = sum([len(ms) for ms in mols_out])
                    if ballO.getNmols() != nmball:
                        print(f"\n{sname}::main(): Inconsistent Nmols = {ballO.getNmols()} != {nmball} !..")

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                    bmax = max(gbox[:3])
                    for j in range(min(3,len(gbox))): gbox[j] = bmax
                    #for j in range(len(gbox)): gbox[j] = bmax

                elif shape.is_rod:  # rod/cylinder with caps

                    # Rod(nturns=shape_options.turns, rint=rmin, dmin=shape_options.dmin, ovec=Vec3(),
                    #     mols_inp=mols_in, mols_out=mols_out).makeNew(
                    Rod(nturns=shape_options.turns, rint=rmin, dmin=shape_options.dmin, ovec=Vec3(),
                        mols_inp=mols_in, mols_out=mols_out).makeNew(
                                                             nlring=shape_options.lring,
                                                             frcs=inpFracs,
                                                             is_flatxz=shape_options.fxz,
                                                             is_invert=shape_options.rev)
                                                             # AB: irrelevant here: alpha, theta, is_pinned = is_pinned)
                    sfx   = 'nmr'
                    sub   = '_'+str(shape) # +'_'
                    sfx  += str(sum([len(ms) for ms in mols_out]))
                    dfout = dfout.replace(sub, sub + '_' + sfx)  #)
                    print(f"\n{sname}::main(): Replacing '{sub}' -> '{sub + '_' + sfx}' "
                          f"in the output file name ...")

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                elif shape.is_bilayer:
                    Bilayer(mols_inp=mols_in, mols_out=mols_out,nside=shape_options.nside).make(zsep=shape_options.zsep, dmin=shape_options.dmin)
                    print(f"\n{sname}::main(): Total number of molecules OUT = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                elif shape.is_lattice: #and (ishape != 8):  # lattice(s)

                    Lattice(nx=shape_options.nlatx, ny=shape_options.nlaty, nz=shape_options.nlatz,
                            ovec=Vec3()).make(gbox=gbox,
                            mols_inp=mols_in, mols_out=mols_out,
                            alpha=shape_options.alpha, theta=shape_options.theta,
                            hbuf=shape_options.slv_buff, ishape=shape.ishape)

                    for mols in mols_out:
                        print(mols, len(mols))
                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")

                else: #elif shape.is_ring_or_mix_or_smile  # ring/stack/spiral (depending on input)
                    Ring(rint=rmin, dmin=shape_options.dmin, ovec=Vec3(),
                         mols_inp=mols_in, mols_out=mols_out).makeNew(
                                                              alpha=shape_options.alpha,
                                                              theta=shape_options.theta,
                                                              nmols=shape_options.lring,
                                                              frcs=inpFracs,
                                                              is_flatxz=shape_options.fxz,
                                                              is_invert=shape_options.rev)
                                                              #is_pinned=shape_options.pin)
                                                              # AB: irrelevant here: is_pinned = is_pinned)

                    print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}\n") ###
                    print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")
##### - Shape generation - DONE

##### - Structure placement - START
            if not shape.is_lattice: # not for the lattice cases (???)
                cbox = np.array([0.0, 0.0, 0.0])
                rlen = 1.0

                molsys = MolSys(sname='mols_out', stype='output',
                                molsets=mols_out, vbox=gbox)

                mtot = molsys.getMass()
                isElemMass = molsys.setMassElems()
                if not isElemMass:
                    print(f"\n{sname}::main(): MolSys failed to reset mass (a.u.) of all "
                          f"{int(mtot)} atoms -> {molsys.getMass()} "
                          f"(isMassElems = {molsys.isMassElems})")
                else:
                    print(f"\n{sname}::main(): MolSys resetting mass (a.u.) of all "
                          f"{int(mtot)} atoms -> {molsys.getMass()} "
                          f"(isMassElems = {molsys.isMassElems})")

                # AB: Rescale to nm and get Rcom & Rcog for the entire molecular system
                if shape_options.smiles:
                    # MS: convert angstroms used for SMILES creation to appropriate lengthscale for
                    #     required output file - nm for GRO files, DPD lengthscales for DL_MESO CONFIG
                    #     (lenscale will retain angstroms for xyz, PDB and DL_POLY CONFIG)
                    if output_options.file[-4:]==sgro:
                        rcom, rcog = molsys.getRvecsScaled(rscale=0.1, isupdate=True)
                    else:
                        lenscale = shape_options.ldpd  # defaults to 0.1 (nm)
                        rlen = 1.0/lenscale
                        rcom, rcog = molsys.getRvecsScaled(rscale=0.1*rlen, isupdate=True)
                elif output_options.file[-4:] != sgro:
                    # MS: if not using GRO file as output, convert nm to angstroms
                    #     (xyz, PDB, DL_POLY CONFIG) or DPD lengthscales (DL_MESO CONFIG)
                    lenscale = shape_options.ldpd
                    rlen = 1.0/lenscale
                    rcom, rcog = molsys.getRvecsScaled(rscale=rlen, isupdate=True)
                else:
                    # MS: if using GRO file as output, retain nm as lengthscale
                    #     but still calculate Rcom and Rcog for entire system
                    # rcom = molsys.items[0].getRcom(isupdate=True)
                    # rcog = molsys.items[0].getRcog(isupdate=True)
                    # print(f"\n{sname}::main(): MolSys initial Rcom[0] = {rcom}")
                    # print(f"{sname}::main(): MolSys initial Rcog[0] = {rcog}")
                    # if len(molsys) > 1:
                    #     rcom = molsys.items[1].getRcom(isupdate=True)
                    #     rcog = molsys.items[1].getRcog(isupdate=True)
                    #     print(f"\n{sname}::main(): MolSys initial Rcom[1] = {rcom}")
                    #     print(f"{sname}::main(): MolSys initial Rcog[1] = {rcog}")
                    rcom, rcog = molsys.getRvecs(isupdate=True)

                # MS: all distances and box sizes from this point onwards using and reporting
                # in correct units for output file
                print(f"\n{sname}::main(): MolSys initial Rcom = {rcom}")
                print(f"{sname}::main(): MolSys initial Rcog = {rcog}")

                # AB: center the system at the origin and apply solvation buffer
                bmin, bmax = molsys.getDims()
                bbox = np.array(bmax) - np.array(bmin)
                borg = (np.array(bmax) + np.array(bmin))*0.5
                rcob = Vec3(*borg)

                cbox = bbox.copy()
                box0 = cbox.copy()

                # AB: allow for BUFF=0.0 (exactly)
                sbuf = BUFF  # abs(shape_options.slv_buff)
                if sbuf > 0.00001:
                    if shape.is_bilayer:
                        cbox[2] += sbuf*rlen
                    else:
                        cbox += np.array([sbuf, sbuf, sbuf])*rlen

                    box0 = cbox.copy()
                    if shape_options.slv_buff < -TINY:
                        # AB: set box size(s) to max (only if max differs < 1%)
                        maxb = max(cbox)
                        maxr = 1.01
                        if maxb / cbox[0] < maxr:
                            cbox[0] = maxb
                        if maxb / cbox[1] < maxr:
                            cbox[1] = maxb
                        if maxb / cbox[2] < maxr:
                            cbox[2] = maxb

                hbox = cbox * 0.5
                obox = hbox  # set to [0.,0.,0.] in non-Gromacs cases
                if rlen > 1.0 : obox = np.array([0.0]*3)

                if len(shape_options.offset) == 3:
                    rvoff = shape_options.offset
                    if abs(rvoff[0])+abs(rvoff[1])+abs(rvoff[2]) < TINY:
                        shift =-Vec3(*obox)
                    else:
                        shift = Vec3(*rvoff)
                    # print(f"\n{sname}::main(): MolSys will move structure "
                    #       f"by offset {np.array(shift)} ...")
                else:
                    shift = Vec3()

                print(f"\n{sname}::main(): MolSys rcob = {list(rcob)}\n"
                      f"{sname}::main(): MolSys bbox = {bbox}\n"
                      f"{sname}::main(): MolSys sbox = {box0} -> {cbox}\n"
                      f"{sname}::main(): MolSys hbox = {hbox}\n"
                      f"{sname}::main(): MolSys orig = {obox} + {list(shift)}")

                # AB: output initial config
                # rems = "GRO coords for molecule set " + setname[:-1] + rems_add
                # fout = dfout
                # fout = fout.replace('.gro', '_ini.gro')
                # fgrow = iogro.groFile(fout,'w')
                # fgrow.writeOutMols(rems, cbox, mols_out)

                # AB: just a test
                rcom_pbc, rcog_pbc = molsys.getRvecs(isupdate=True, box=cbox, isMolPBC=True)
                print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rcom_pbc}")
                print(f"{sname}::main(): MolSys *PBC* Rcog = {rcog_pbc}")

                # AB: output initial PBC config
                # rems = "GRO coords for molecule set " + setname[:-1] + rems_add
                # fout = dfout
                # fout = fout.replace('.gro', '_pbc0.gro')
                # fgrow = iogro.groFile(fout, 'w')
                # fgrow.writeOutMols(rems, cbox, mols_out)

                if shape_options.origin == 'cob':
                    molsys.moveBy(shift-rcob)
                    print(f"\n{sname}::main(): MolSys placing bounding box "
                          f"at {np.array(shift+obox)} ...")
                    rcom += shift-rcob
                    rcog += shift-rcob
                elif shape_options.origin == 'cog':
                    molsys.moveBy(shift-rcog)
                    print(f"\n{sname}::main(): MolSys placing structure COG "
                          f"at {np.array(shift+obox)} ...")
                    rcob += shift-rcog
                    rcom += shift-rcog
                elif shape_options.origin == 'com':
                    molsys.moveBy(shift-rcom)
                    print(f"\n{sname}::main(): MolSys placing structure COM "
                          f"at {np.array(shift+obox)} ...")
                    rcob += shift-rcom
                    rcog += shift-rcom

                rcom, rcog = molsys.getRvecs(isupdate=True, box=cbox, isMolPBC=True)

                # AB: output final PBC config
                # rems = "GRO coords for molecule set " + setname[:-1] + rems_add
                # fout = dfout
                # fout = fout.replace('.gro', '_pbc1.gro')
                # fgrow = iogro.groFile(fout, 'w')
                # fgrow.writeOutMols(rems, cbox, mols_out)

                # AB: just a test
                rpbc = molsys.getRcomPBC(cbox)
                print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc}")
                rpbc = molsys.getRcogPBC(cbox)
                print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc}")

                print(f"\n{sname}::main(): MolSys final Rcob = {rcob+obox}")
                print(f"{sname}::main(): MolSys final Rcom = {rcom+obox}")
                print(f"{sname}::main(): MolSys final Rcog = {rcog+obox}\n")
##### - Structure placement - DONE

##### - Output - START
            if output_options.file[-4:] == sgro:
                # print(f"{sname}::main(): GRO input '"+finp+"' => GRO output '"+fout+"'\n")
###
# AB: Shape generation and structure placement bits have been moved above!
###
                # AB: output the final structure
                # rems = rems_inp[0]
                rems = "GRO coords for molecule set " + setname[:-1] + rems_add
                fgrow = iogro.groFile(dfout,'w')
                fgrow.writeOutMols(rems, cbox, mols_out)
                #print(f"\n{sname}::main(): Written output file '{dfout}' =?= '{output_options.file}' ...")

            elif output_options.file[-4:] == sxyz:
                print(f"{sname}::main(): GRO input '" + input_options.file + "' => XYZ output '" + output_options.file + "'\n")
            elif output_options.file[-4:] == spdb:
                rems = "PDB coords for molecule set " + setname[:-1] + rems_add
                fpdb = iopdb.pdbFile(dfout,'w')
                fpdb.writeOutMols(rems, cbox, mols_out)
            elif output_options.file[:6] == 'CONFIG' or output_options.file[-4:] == sdlp or output_options.file[-4:] == sdlm:
                rem = "CONFIG coords for molecule set " + setname[:-1] + rems_add
                fconfw = ioconfig.CONFIGFile(dfout,'w')
                fconfw.writeOutMols(rem, cbox, mols_out)
            else:
                print(f"{sname}::main(): Unrecognised output format: '" + output_options.file + "' [no extension => DL_POLY/DL_MESO CONFIG]\n")
                sys.exit(3)
##### - Output - DONE

        else:
            print(f"{sname}::main(): input file not found: '{input_options.file}'".format(dfinp))
            sys.exit(2)
    else:
        print(f"{sname}::main(): directory not found: '{input_options.path}'".format(input_options.path))
        sys.exit(2)

# end of main(argv)


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s! %(name)s.%(funcName)s:%(lineno)s:: %(message)s",
    )
    main(sys.argv)

sys.exit(0)

### END OF SCRIPT ###
