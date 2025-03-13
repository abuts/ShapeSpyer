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
from typing import List

from shapes.basics.defaults import (
    SDLM,
    SDLP,
    SGRO,
    SPDB,
    SSML,
    SXYZ,
    ShapeOrigin,
)
from shapes.basics.functions import pbc

# all the above is imported by way of the below
#from shapes.basics.help import *
#from shapes.basics.globals import *
from shapes.basics.input import InputParser
from shapes.basics.options import OptionsSerDes
from shapes.basics.utils import (
    Box,
    ShapeGenerator,
    StructurePlacer,
    WriterHandler,
    backbone_director,
    order_species,
)

from shapes.designs.smiles import Smiles, smlFile
from shapes.ioports import ioconfig, iofield, iogro, iopdb
from shapes.ioports.ioxyz import *
from shapes.stage.protomolecularsystem import MolecularSystem as MolSys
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

logger = logging.getLogger(__name__)

### MAIN ###

def main(argv: List[str]):

    sname = os.path.basename(argv[0])

    # Molecule.readSF(argv[1])
    # sys.exit(0)

##### - COMMAND-LINE / YAML INPUT / HELP - START

    inpPars = InputParser()
    
    logger.info("Parsing input parameters (from CLI or YAML) ...")
    try:
        options = inpPars.parseCLI(argv)
        options.validate()
    except Exception as e:
        logger.exception(e)
        logger.error("FULL STOP!!!")
        logger.error(f"Try '{sname} --help'\n")
        sys.exit(1)
    logger.info("Parsing input parameters - DONE")

##### - COMMAND-LINE / YAML INPUT / HELP - END

##### - ARGUMENTS ANALYSIS - START
    # AB: retain the sign only in options.shape.slv_buff
    # options.shape.abs_slv_buff = abs(options.shape.slv_buff) # nm - rescale for Angstroems!

    logger.info(f"Check globals & defaults:\n"
          f"Pi = {Pi}, 2*pi = {TwoPi}, TINY = {TINY}, HUGE = {HUGE}\n"
          f"BUFF = {options.shape.abs_slv_buff}, DMIN = {options.shape.dmin}, "
          f"RMIN = {options.shape.cavr},\n")

    logger.info(
        f"Requested molecule names and ids: { options.molecule.names} -> "
        f"{options.molecule.resnm} & {options.molecule.molids} -> "
        f"{options.molecule.molid} ({options.molecule.npick})\n"
    )

    logger.info(
        f"Requested molecule 'bone' indices: {options.molecule.mint} ... "
        f"{options.molecule.mext} & ({options.molecule.npick})\n"
    )

    shape = options.shape.shape

    options.output.construct_output_name(options.shape, options.molecule)

    rmin = options.shape.cavr  # min radius of the interior surface
    #rmin = max(options.shape.cavr, options.shape.dmin * options.shape.lring / TwoPi)
    logger.info(f"Using Nmol = {max(options.shape.lring, options.shape.nmols)}")
    logger.info(f"Using Nlay = {options.shape.layers[0]}")
    logger.info(f"Using Dmin = {options.shape.dmin} for min separation between heavy atoms")
    logger.info(f"Using Rmin = {rmin} for target internal radius (if applicable)")
    logger.info(f"Using Rbuf = {options.shape.slv_buff} for solvation buffer\n")

    # AB: dump the input for reference
    OptionsSerDes.dump_validated_yaml(options)

##### - ARGUMENTS ANALYSIS - DONE

    dfout = options.output.full_path
    dfinp = options.input.full_path

    mols_in = []
    print(f"{sname}::main(): Created {mols_in} - empty input list of species")

    mols_out = []
    print(f"{sname}::main(): Created {mols_out} - empty (output) list of species\n")

    if not options.input.smiles:
        for i in range(options.molecule.npick):
            mols_out.append(MolSet(i, 0, sname=options.molecule.names[i], stype='output'))
            print(f"{sname}::main(): Added {mols_out[i]} to the output list of species\n")

    matms = 0

    box = Box([], [])

    # Remark / comment lines from the input file if any
    rems_inp = []
    rems_add = ""

    # SMILES style input for molecules to be generated from scratch
    smiles = []
    snames = []

    # Length / distance scaling factor (seems only needed for SMILES: A -> nm)
    #rscale = 1.0


    logger.info(f"Doing: input '{options.input.file}' => output '{options.output.file}'\n")

    # Reading input for molecules

    if options.input.file[-4:] == SSML:
    #if options.input.smiles:

        fsml = smlFile(dfinp)
        fsml.readInSmiles(rems_inp, smiles, snames, box.gbox,
                            options.molecule.names, options.molecule.molids) #, verbose=True)
        rems_add = " from SMILES"

        # if options.output.ext == SGRO:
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
                                                                                        alignZ = options.shape.alignz,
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

    elif options.input.file[-4:] == SGRO:

        fgro = iogro.groFile(dfinp)
        fgro.readInMols(rems_inp, mols_in, box.gbox, tuple(options.molecule.names), tuple(options.molecule.molids))

        hbox = 0.0
        if len(box.gbox) > 0:
            hbox = np.array(box.gbox) * 0.5
            print(f"{sname}::main(): Read-in GRO box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*box.gbox) + \
                    "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox))  # +"\n")

            box.cbox = np.array(box.gbox)

            options.shape.inpbox = True
            if not options.shape.inpbox:
                box.gbox[0] = 0.0
                box.gbox[1] = 0.0
                box.gbox[2] = 0.0

            print(f"{sname}::main(): Read-in INI box: " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*box.gbox) + \
                    "; " + '({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox) + "\n")

    elif options.input.file[-4:] == SXYZ:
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

    elif options.input.file[:6] == 'CONFIG' or options.input.file[-4:] == SDLP or options.input.file[-4:] == SDLM:
        #MS: currently assumes entire CONFIG file contains a single template molecule
        #MS: molecule name either taken from user input (if provided) or given default name
        #TODO: REFACTOR to use after reading in FIELD file to separate out and name individual molecules

        fconf = ioconfig.CONFIGFile(dfinp)
        mol_name = tuple(options.molecule.names) if len(options.molecule.names)>0 else ('MOLECULE')

        # rescale positions to nm according to user input (default 0.1 for angstroms in DL_POLY, user selects for DL_MESO/DPD)


        lenscale = options.shape.ldpd
        fconf.readInMols(rems_inp, mols_in, box.gbox, mol_name, lenscale)

    elif options.input.file[:5] == 'FIELD':
        #MS: reads DL_MESO FIELD file to find template molecule
        #MS: currently rejects DL_POLY FIELD files as these can only be used with a CONFIG file
        #TODO: REFACTOR to use contents of either type of FIELD file with a CONFIG file (see above)

        ffld = iofield.FIELDFile(dfinp)

        # rescale positions to nm according to user input

        lenscale = options.shape.ldpd
        ffld.readInMols(rems_inp, mols_in, box.gbox, tuple(options.molecule.names), lenscale)

    elif options.input.file[-4:] == SPDB:

        fpdb = iopdb.pdbFile(dfinp)
        
        # MS: automatically rescales positions and box size from angstroms to nm
        #     (removes restriction to only use PDB files for bilayers)
        
        fpdb.readInMols(rems_inp, mols_in, box.gbox, tuple(options.molecule.names), tuple(options.molecule.molids))

        #if ishape != 8:  # AB: any better solution?
        #    options.shape.dmin *= 10.0
        #    rmin *= 10.0
        
        #     for mols in mols_in:
        #         for mol in mols:
        #             for atm in mol.items:
        #                 atm.setRvec(atm.getRvec()*0.1)
        #     if isinstance(box.gbox, list) and len(box.gbox) > 2:
        #         box.gbox[0] *= 0.1
        #         box.gbox[1] *= 0.1
        #         box.gbox[2] *= 0.1
        #         box.cbox = np.array(box.gbox)
        #         options.shape.inpbox = True
        #         if not options.shape.inpbox:
        #             box.gbox[0] = 0.0
        #             box.gbox[1] = 0.0
        #             box.gbox[2] = 0.0

    else:
        print(f"Unrecongnised input format: '" +
                options.output.file + "' [no extension => DL_POLY/DL_MESO CONFIG]\n")
        sys.exit(2)

    writer = WriterHandler(options, dfout, rems_inp, rems_add)

    if not options.input.smiles:
        order_species(options, mols_in)
        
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
            #and isinstance(options.shape.density_names, list) \
            #and len(options.shape.density_names) > 0:
            

            print(f"\n{sname}::main(): DensNames = {options.shape.density_names} - "
                    f"doing density calcs ...")

            rgrid = options.shape.dens_range

            rlen = 1.0
            molsys = MolSys(sname='mols_inp', stype='input',
                            molsets=mols_in, vbox=list(box.gbox[:3]))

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

            #if options.input.file[-4:] == SGRO:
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

            # box.cbox = bbox.copy()
            # box0 = box.cbox.copy()
            hbox = Vec3(*box.gbox)*0.5

            molsys.moveBy(-hbox)

            rcom = molsys.items[0].getRcom(isupdate=True)
            rcog = molsys.items[0].getRcog(isupdate=True)
            print(f"\n{sname}::main(): MolSys(inp) initial Rcom[0] = {rcom}")
            print(f"{sname}::main(): MolSys(inp) initial Rcog[0] = {rcog}")

            rcom, rcog = molsys.getRvecs(isupdate=True)
            print(f"\n{sname}::main(): MolSys(inp) initial Rcom[:] = {rcom}")
            print(f"{sname}::main(): MolSys(inp) initial Rcog[:] = {rcog}")

            if options.molecule.names[-1] == 'TIP3':
                rcom_pbc = Vec3()
                rcog_pbc = Vec3()
                mass_mset= 0.0
                for im, molset in enumerate(molsys.items[:-1]):
                    # AB: testing / debugging
                    # rcom_mset = Vec3()
                    # rcog_mset = Vec3()
                    # for mol in molset:
                    #     rcom_mol, rcog_mol = mol.getRvecs(isupdate=True, box=box.cbox)
                    #     rcom_mset += rcom_mol * mol.getMass()
                    #     rcog_mset += rcog_mol
                    # rcom_mset /= molset.getMass()
                    # rcog_mset /= float(len(molset.items))

                    rcom0, rcog0 = molset.items[0].getRvecs(isupdate=True, box=box.cbox, isMolPBC=True)
                    rcom_mset = rcom0.copy() * molset.items[0].getMass()
                    rcog_mset = rcog0.copy()
                    for mol in molset[1:]:
                        rcom, rcog = mol.getRvecs(isupdate=True, box=box.cbox, isMolPBC=True)
                        rvec = rcom0 + pbc(rcom - rcom0, box.cbox)
                        rcom0 = rcom.copy()
                        mol.moveBy(rvec - rcom)
                        rcom_mset += rcom * mol.getMass()
                        rcog_mset += rcog
                    rcom_mset /= molset.getMass()
                    rcog_mset /= float(len(molset.items))

                    #rcom_mset, rcog_mset = molset.getRvecs(isupdate=True, box=box.cbox, isMolPBC=True)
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
                rcom_pbc, rcog_pbc = molsys.getRvecs(isupdate=True, box=box.cbox)#, isMolPBC=True)
                print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rcom_pbc} - initial")
                print(f"{sname}::main(): MolSys *PBC* Rcog = {rcog_pbc} - initial")

            # AB: just a test
            rpbc = molsys.getRcomPBC(box.cbox)
            print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc} "
                    f"<-> Rcom[0] = {molsys.items[0].getRcomPBC(box.cbox)} ")
            rpbc = molsys.getRcogPBC(box.cbox)
            print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc} "
                    f"<-> Rcog[0] = {molsys.items[0].getRcogPBC(box.cbox)} ")

            if options.shape.origin is ShapeOrigin.COB:
                org = hbox
            elif options.shape.origin == ShapeOrigin.COM:
                org = rcom_pbc
            else:
                org = rcog_pbc

            molsys.moveBy(-org)
            org = Vec3()

            # AB: just a test
            rpbc = molsys.getRcomPBC(box.cbox)
            print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc} "
                    f"<-> Rcom[0] = {molsys.items[0].getRcomPBC(box.cbox)} ")
            rpbc = molsys.getRcogPBC(box.cbox)
            print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc} "
                    f"<-> Rcog[0] = {molsys.items[0].getRcogPBC(box.cbox)} ")

            if options.molecule.names[-1] == 'TIP3':
                rcom_pbc = Vec3()
                rcog_pbc = Vec3()
                mass_mset= 0.0
                for im, molset in enumerate(molsys.items[1:]):
                    rcom_mset, rcog_mset = molset.getRvecs(isupdate=True, box=box.cbox, isMolPBC=True)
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
                rcom_pbc, rcog_pbc = molsys.getRvecs(isupdate=True, box=box.cbox, isMolPBC=True)
                print(f"\n{sname}::main(): MolSys *PBC* R'com = {rcom_pbc} - final")
                print(f"{sname}::main(): MolSys *PBC* R'cog = {rcog_pbc} - final")

            # AB: just a test
            rpbc = molsys.getRcomPBC(box.cbox)
            print(f"\n{sname}::main(): MolSys *PBC* Rcom = {rpbc} - total")
            rpbc = molsys.getRcogPBC(box.cbox)
            print(f"{sname}::main(): MolSys *PBC* Rcog = {rpbc} - total")

            inpName = options.input.file[:-4]
            sframe  = ''
            if 'frame' in inpName:
                iframe = inpName.find('frame')
                sframe = '_'+inpName[iframe:]
                inpName= inpName[:iframe]

            fsfx = 'Rc'+str(rgrid[0])+'-'+str(rgrid[1])+'-'+str(rgrid[2])+'nm_' + options.shape.origin.name.lower()
            if 'msys' in options.shape.density_names:
                inpName += fsfx+'_msys'+sframe
                options.shape.density_names.remove('msys')
                molsys.radialDensities(rorg=org, rmin=rgrid[1], rmax=rgrid[0], dbin=rgrid[2],
                                        clist=options.molecule.names,
                                        dlist=options.shape.density_names,
                                        bname=inpName)
                                        #bname=options.input.file[:-4]+fsfx+'_msys')
            if 'mset' in options.shape.density_names:
                inpName += fsfx+'_mset_' #+molset.name+sframe
                options.shape.density_names.remove('mset')
                for molset in molsys.items:
                    inpNameSet = inpName + molset.name + sframe
                    molsys.radialDensities(rorg=org, rmin=rgrid[1], rmax=rgrid[0], dbin=rgrid[2],
                                            clist=options.molecule.names,
                                            dlist=options.shape.density_names,
                                            bname=inpNameSet)
                                            #bname=options.input.file[:-4]+fsfx+'_mset_'+molset.name)

            # AB: output initial PBC config
            mols_out = molsys.items
            rems = "GRO coords for molecule set " + options.molecule.setname[:-1] + rems_add
            fout = dfout
            fout = fout.replace('.gro', '_PBCmols.gro')
            fgrow = iogro.groFile(fout, 'w')
            fgrow.writeOutMols(rems, box.cbox, mols_out)

            # AB: Exit for now
            sys.exit(0)
##### - Density calculation - DONE

##### - Backbone directors - START
        backbone_director(options, mols_in)
##### - Backbone directors - DONE

##### - Shape generation - START
        # rmin = max(options.shape.cavr, options.shape.dmin * options.shape.lring / TwoPi)  # min radius of the interior surface
        # print(f"{sname}::main(): Using Dmin = '" + str(options.shape.dmin) + "' for min C-atom separation")  # \n")
        # print(f"{sname}::main(): Using Rmin = '" + str(rmin) + "' for internal radius")  # \n")
        # print(f"{sname}::main(): Using Rbuf = '" + str(options.shape.slv_buff) + "' for solvation buffer \n")

        shape_gen = ShapeGenerator(writer, box, options)

        # elif ishape == 5:  # spherical vesicle - ORIGINAL
        #
        #     Ball(isvesicle=True, rint=rmin, dmin=options.shape.dmin, ovec=Vec3(),
        #          mols_inp=mols_in, mols_out=mols_out).make(
        #                                               nlring=options.shape.lring,
        #                                               frcl=options.molecule.norm_fracs,
        #                                               is_flatxz=options.shape.fxz,
        #                                               is_invert=options.shape.rev,
        #                                               is_pinned=options.shape.pin)
        #                                               # AB: irrelevant here: alpha=alpha, theta=theta)
        #
        #     print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
        #     print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")
        #
        #     bmax = max(box.gbox[:3])
        #     for j in range(min(3,len(box.gbox))): box.gbox[j] = bmax
            
        # elif ishape == 3:  # ball = spherical micelle - ORIGINAL
        #
        #     Ball(rint=rmin, dmin=options.shape.dmin, ovec=Vec3(),
        #          mols_inp=mols_in, mols_out=mols_out).make(
        #                                               nlring=options.shape.lring,
        #                                               frcl=options.molecule.norm_fracs,
        #                                               is_flatxz=options.shape.fxz,
        #                                               is_invert=options.shape.rev,
        #                                               is_pinned=options.shape.pin)
        #                                               # AB: irrelevant here: alpha=alpha, theta=theta)
        #
        #     print(f"\n{sname}::main(): Total number of molecules = {sum(len(mols) for mols in mols_out)}")
        #     print(f"{sname}::main(): Molecule distribution = {[len(mols) for mols in mols_out]}\n")
        #
        #     bmax = max(box.gbox[:3])
        #     for j in range(min(3,len(box.gbox))): box.gbox[j] = bmax
        #     #for j in range(len(box.gbox)): box.gbox[j] = bmax

        shape_gen.generate(mols_in, mols_out, rmin, rems_inp)
        # in waves case it generates a new box.cbox
        # but it's possibly overriden further by the StructurePlacer

##### - Shape generation - DONE

##### - Structure placement - START

    if not shape.is_lattice:
        # AB: output initial config
        # rems = "GRO coords for molecule set " + options.molecule.setname[:-1] + rems_add
        # fout = dfout
        # fout = fout.replace('.gro', '_ini.gro')
        # fgrow = iogro.groFile(fout,'w')
        # fgrow.writeOutMols(rems, box.cbox, mols_out)

        # AB: output initial PBC config
        # rems = "GRO coords for molecule set " + options.molecule.setname[:-1] + rems_add
        # fout = dfout
        # fout = fout.replace('.gro', '_pbc0.gro')
        # fgrow = iogro.groFile(fout, 'w')
        # fgrow.writeOutMols(rems, box.cbox, mols_out)
        
        placer = StructurePlacer(mols_out, box, options)
        placer.place()
        

        # AB: output final PBC config
        # rems = "GRO coords for molecule set " + options.molecule.setname[:-1] + rems_add
        # fout = dfout
        # fout = fout.replace('.gro', '_pbc1.gro')
        # fgrow = iogro.groFile(fout, 'w')
        # fgrow.writeOutMols(rems, box.cbox, mols_out)


##### - Structure placement - DONE

    writer.write_output(box, mols_out)

# end of main(argv)


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.DEBUG,
        format="%(levelname)s! %(filename)s.%(funcName)s:%(lineno)s:: %(message)s",
        stream=sys.stdout
    )
    main(sys.argv)

sys.exit(0)

### END OF SCRIPT ###
