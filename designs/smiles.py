"""
.. module:: smiles
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction classes for generating molecular compounds from/in smiles format

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

"""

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

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:
# AB: This is an insightful comment describing a crucial or difficult to follow piece of code

import os, sys, re, yaml
import importlib.util

import numpy as np
from numpy import array, dot, set_printoptions, random, cross, double
from numpy.linalg import norm
#numpy.set_printoptions(threshold=sys.maxsize)

from math import sqrt, sin, cos  #, acos

from basics.globals import TINY, DMIN, Pi, TwoPi, InvM1
from basics.functions import vec_align_matrix, get_mins, get_maxs
from stage.protovector import Vec3
from stage.protospecies import Atom, Molecule

from ioports.iofiles import ioFile


class smlFile(ioFile):

    """
    Class smlFile(ioFile) abstracts I/O operations on Smiles files.

    Parameters
    ----------
    fname : string
        Full name of the file, possibly including the path to it
    fmode : string
        Mode for file operations, must be in ['r','w','a']
    try_open : boolean
        Flag to open the file upon creating the file object

    """

    def __init__(self, *args, **keys):
    # def __init__(self, fname: str, fmode='r', try_open=False):
        super(smlFile, self).__init__( *args, **keys)
        if self._ext != '.sml':
            print("{self.__class__.__name__}:: Wrong extension '" +
                  self._ext + "' for Smiles file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        self._lnum = 0
        self._lfrm = 0
        self._remark = ''
        if self._fmode not in ['r','w','a']:
            print(f"{self.__class__.__name__}.readInSmiles(): Oops! Unkown mode '{self._fmode}' "
                  f"for file '{self._fname}' - FULL STOP!!!")
            sys.exit(1)

    def readInSmiles(self, rems=[], mols=[], molnm=[], box=[], smlnames=[], smlids=[], verbose=False):
        if not self.is_open():
            self.open(fmode='r')
            if verbose:
                print(f"{self.__class__.__name__}.readInSmiles(): Ready for reading Smiles file '{self._fname}' ...")
        if not self.is_rmode():
            print(f"{self.__class__.__name__}.readInSmiles(): Oops! Wrong mode '{self._fmode}' "
                  f"(file in rmode = {self._is_rmode}) for reading file '{self._fname}' - FULL STOP!!!")
            sys.exit(1)

        print(f"{self.__class__.__name__}.readInSmiles(): Reading Smiles file '{self._fname}' "
              f"from line # {str(self._lnum)} (file is_open = {self.is_open()})...")

        if self._lnum == 0:
            line = self._fio.readline().strip()
            self._remark = line
            self._lnum += 1
            if verbose:
                print(f"{self.__class__.__name__}.readInSmiles(): Smiles title: '{self._remark}'\n")
            rems.append(line)
        line = self._fio.readline().strip()
        self._lnum += 1
        control = line.split()
        #matms = int(control[0])

        mpick = max(len(smlnames),len(smlids))
        print(f"{self.__class__.__name__}.readInSmiles(): reading in {mpick} SMILES strings ...")

        ierr = 0
        nout = 1
        nrems = 1
        #natms = 0
        mmols = 0
        nmols = 0
        mspec = 0
        smlip = 0
        smlix = 0
        smlnp = "none"
        smlnm = "none"
        chemp = "none"
        chemf = "none"

        smlname = smlnames[0]
        smlid = smlids[0]

        msml = len(smlnames)
        mids = len(smlids)
        mfound = 0

        # AB: helper lists for molecular species
        # previously declared in globals.py, now only used locally here, in iogro.readInSmiles()
        # mnatm = []  # helper list of atom numbers per molecule
        # molnm = []  # helper list of molecule names
        mnmol = []  # helper list of molecular species to be read in

        # arrange for abnormal EOF handling
        if self._lnum == nrems + 1:
            is_molin = False
            mlast = 0
            #for i in range(matms):
            while self._fio:
                # do not lstrip here - relaying on field widths in Smiles files!
                line = self._fio.readline().rstrip()
                if not line:  # or len(line.split())!=4 :
                    break
                self._lnum += 1

                record = line.split()

                #if verbose:
                #    print(f"{self.__class__.__name__}.readInSmiles(): Read-in record '{record}'\n")

                if record[0] == 'Box' or record[0] == 'Cell':
                    break

                if record[0][0]=='#': # or mfound == mpick:
                    continue

                smlip = smlix
                if record[0].isnumeric():
                    smlix = int(record[0]) # int(line[0:5].lstrip().rstrip())
                    record.pop(0)
                else:
                    smlix += 1

                chemp = chemf
                chemf = record[0] #[1]
                smlnp = smlnm
                smlnm = record[1] #[2] # line[5:10].lstrip().rstrip()
                smile = record[2] #[3]

                #is_molin = chemf in smlnames or smlnm in smlnames or smlix in smlids or smlname == 'ALL'
                is_molin = chemf in smlnames or smlnm in smlnames or smlname == 'ALL'

                is_present = (len(molnm) > 0 and chemf in molnm)
                is_variant = (smlnm != smlnp and is_present)
                #is_variant = (smlnm != smlnp and is_samespc) or (len(molnm) > 0 and chemf in molnm)
                #is_another = (smlnm != smlnp and chemf != chemp)

                if smlname not in ("ALL") and mfound == mpick and not is_variant:
                    continue

                #if verbose:
                #    print(f"{self.__class__.__name__}.readInSmiles(): Read-in smlix = {str(smlix)} '{chemf} {smlnm}' "
                #          f"- '{smile}' (is_another = {is_another} : is_variant = {is_variant})\n")

                if is_molin:
                    # AB: the molecule is identified as 'included'

                    if is_present:
                    #if is_variant:
                        # AB: a variant, i.e. confo-isomer, of a previously found chemical compound is encountered
                        #mpick += 1
                        if is_variant:
                        #if len(molnm) > 0 and chemf in molnm:
                            # AB: a previously encountered molecular species
                            mspec = molnm.index(chemf)
                            nmols = mnmol[mspec]
                            if verbose:
                                print(f"{self.__class__.__name__}.readInSmiles(): Added an isomer for species: "
                                      f"'{chemf} {smlnm} {smile}' - {len(mols)}, mspec = {mspec+1}, nmols = {nmols+1}")
                                      #f"'{chemf} {smlnm} {smile}'\n {mols}\n mspec = {mspec}, nmols = {nmols+1}")
                            mspec += 1
                            #nmols += 1
                            #mfound += 1
                        else:  # i.e. is_another
                            print(f"{self.__class__.__name__}.readInSmiles(): Found another SMILES string for compound {smlnm}"
                                  f" with chemical formula {chemf} - duplicates are not allowed! skipping ... ")
                                  #f" with chemical formula {chemf} - but it is not found in the existing list! skipping ... ")
                            continue
                    else:
                        # AB: a species different from the previous one
                        #if verbose:
                        #    print(f"{self.__class__.__name__}.readInSmiles(): Adding new molecular species: "
                        #          f"'{chemf} {smlnm} {smile}' - {len(mols)}, mspec = {mspec}, nmols = 1")
                        molnm.append(chemf)
                        mnmol.append(nmols)
                        nmols = 0
                        mspec += 1
                        mfound += 1
                        mols.append([]) # (smile) # (MolSet(mspec, 0, sname=smlnm, stype='input'))
                        if verbose:
                            print(f"{self.__class__.__name__}.readInSmiles(): Added new molecular species: "
                                  f"'{chemf} {smlnm} {smile}' - {len(mols)}, mspec = {mspec}, nmols = 1")

                    #else:
                    if nmols > 0:
                        if verbose:
                            print(f"{self.__class__.__name__}.readInSmiles(): In total {nmols+1} "
                                  f"'{chemp}' molecule(s) found ... ")
                    nmols += 1
                    #mols[mspec-1].append(smile)
                    mols[mspec-1].append(tuple([smile, smlnm, chemf]))
                    #TODO: perhaps, add molecule creation based on the just read-in smiles spec?
                    #mlast = len(mols[mspec-1])-1
                    mmols += 1
                else:
                    if verbose:
                        print(f"{self.__class__.__name__}.readInSmiles(): Found a SMILES string for compound {smlnm}"
                              f" with chemical formula {chemf} - not requested, skipping ... ")
                #    print(f"{self.__class__.__name__}.readInSmiles(): Found another SMILES string for compound {smlnm}"
                #          f" with chemical formula {chemf} - only the first entry is taken (considered 'canonical'), skipping ... ")
                    continue

            if mmols > 0:
                mnmol[0] = len(mnmol[0:])
                #if natms > 0:
                #    mnatm.append(natms)
                #    print(f"{self.__class__.__name__}.readInSmiles(): In total {nmols + 1} '{smlnp}' "
                #          f"of {natms} atom(s) found ... ")
                #natms = sum(mnatm)

                print(f"\n{self.__class__.__name__}.readInSmiles(): Read-in Mmols = {str(mfound)}, "
                      f"Msmiles = {str(mmols)}, MolNames = {str(molnm)}")
            else:
                print(f"\n{self.__class__.__name__}.readInSmiles(): Read-in Mmols = {str(mfound)}, "
                      f"no molecule name in {smlnames} with index(ices) in {str(smlids)} found - FULL STOP!!!")
                sys.exit(2)

            line = self._fio.readline().rstrip()
            lbox = line.split()
            box.append(float(lbox[0]))
            box.append(float(lbox[1]))
            box.append(float(lbox[2]))

            # arrange for abnormal EOF handling
            #if self._lnum != nrems + matms + 1:
            #    ierr = 1
            #    print(f"\n{self.__class__.__name__}.readInSmiles(): Oops! Unexpected EOF or format in '{self._fname}' "
            #          f"(line {str(self._lnum + 1)}) - FULL STOP!!!")
            #    sys.exit(4)
        else:  # self._lnum != nrems+1
            ierr = 1
            print(f"\n{self.__class__.__name__}.readInSmiles(): Oops! Unexpected EOF or empty line in '{self._fname}' "
                  f"(line {str(self._lnum + 1)}) - FULL STOP!!!")
            sys.exit(4)

        #natms = len([a for mset in mols for mol in mset.items for a in mol.items])
        #if matms != natms:
        #    print(f"\n{self.__class__.__name__}.readInSmiles(): Oops! Inconsistent number of atoms: {matms} =/= {natms}"
        #          f" - FULL STOP!!!")
        #    sys.exit(4)

        if ierr == 0:
            print(f"{self.__class__.__name__}.readInSmiles(): File '{self._fname}' successfully read: "
                  f"lines = {str(self._lnum)} & Mmols = {str(mnmol[0])}\n")

        return (ierr == 0)
#   end of readInSmiles(...)

    def close(self):
        super(smlFile, self).close()
        #self._fio.close()
        self._lnum = 0
        self._lfrm = 0
        self._remark = ''

    def __del__(self):
        #super(ioFile, self).__del__()
        self.close()

# end of Class smlFile


class Smiles(object):
    """
    Class **Smiles** - a set of molecules arranged in a 'ring' configuration.

    Parameters
    ----------
    natoms : int
        Number of atoms in a molecule 'smile'
    smile : string
        Smile string representing a molecule
    ovec : [float,float,float]
        Radius-vector for the *origin* (centre) of the generated molecule

    """

    __features = ['bonds', #'sbonds',
                  'dbonds',
                  'tbonds',
                  'qbonds',
                  'nobond',
                  'elements',
                  'branches',
                  'rings',
                  'charges',
                  'hccw',
                  'hcw',
                  'runits']
    __criteria = ["-\/:",
                  '=',
                  '#',
                  '$',
                  '.',
                  '[]',
                  '()',
                  '0123456789',
                  '@',
                  '@@',
                  '+-',
                  '{}']

    __elems = ['C','O','N','P','F','S','B','H','NA','CL','BR','AL','FE']

    __btypes = dict(single=1.0, aromatic=1.5, double=2.0, triple=3.0, quadruple=4.0, nobond=0.0, sccw=1.0, scw=1.0)

    __enames = dict(
                    Hydrogen   = dict( element='H',  valency = (1,),    mau=1.0078, r=1, c=1 ),
                    Helium     = dict( element='He', valency = (0,),    mau=4.0026, r=1, c=8 ),
                    Lithium    = dict( element='Li', valency = (1,),    mau=6.9410, r=2, c=1 ),
                    Beryllium  = dict( element='Be', valency = (2,),    mau=9.0122, r=2, c=2 ),
                    Boron      = dict( element='B',  valency = (3,),    mau=10.811, r=2, c=3 ),
                    Carbon     = dict( element='C',  valency = (4,),    mau=12.011, r=2, c=4 ),
                    Nitrogen   = dict( element='N',  valency = (-3,),   mau=14.007, r=2, c=5 ),
                    Oxygen     = dict( element='O',  valency = (-2,),   mau=15.999, r=2, c=6 ),
                    Fluorine   = dict( element='F',  valency = (-1,),   mau=18.998, r=2, c=7 ),
                    Neon       = dict( element='Ne', valency = (0,),    mau=20.180, r=2, c=8 ),
                    Sodium     = dict( element='Na', valency = (1,),    mau=22.990, r=3, c=1 ),
                    Magnesium  = dict( element='Mg', valency = (2,),    mau=24.305, r=3, c=2 ),
                    Aluminium  = dict( element='Al', valency = (3,),    mau=26.982, r=3, c=3 ),
                    Silicon    = dict( element='Si', valency = (4,),    mau=28.086, r=3, c=4 ),
                    Phosphorus = dict( element='P',  valency = (-5,-3), mau=30.974, r=3, c=5 ),
                    Sulfur     = dict( element='S',  valency = (-6,-4,-2), mau=32.065, r=3, c=6 ),
                    Chlorine   = dict( element='Cl', valency = (-1,),   mau=35.453, r=3, c=7 ),
                    Argon      = dict( element='Ar', valency = (0,),    mau=39.948, r=3, c=8 ),
                    Potassium  = dict( element='K',  valency = (1,),    mau=39.098, r=4, c=1 ),
                    Calcium    = dict( element='Ca', valency = (2,),    mau=40.078, r=4, c=2 ),
                    Scandium   = dict( element='Sc', valency = (0,),    mau=44.956, r=4, c=21 ),
                    Titanium   = dict( element='Ti', valency = (4,),    mau=47.867, r=4, c=22 ),
                    Vanadium   = dict( element='V',  valency = (5,4),   mau=50.942, r=4, c=23 ),
                    Chromium   = dict( element='Cr', valency = (2,),    mau=51.996, r=4, c=24 ),
                    Manganese  = dict( element='Mn', valency = (7,4,2), mau=54.938, r=4, c=25 ),
                    Iron       = dict( element='Fe', valency = (2,3),   mau=55.845, r=4, c=26 ),
                    Cobalt     = dict( element='Co', valency = (3,2),   mau=58.933, r=4, c=27 ),
                    Nickel     = dict( element='Ni', valency = (2,),    mau=58.693, r=4, c=28 ),
                    Copper     = dict( element='Cu', valency = (2,1),   mau=63.546, r=4, c=29 ),
                    Zinc       = dict( element='Zn', valency = (2,),    mau=65.380, r=4, c=30 ),
                    Gallium    = dict( element='Ga', valency = (3,),    mau=69.723, r=4, c=3 ),
                    Germanium  = dict( element='Ge', valency = (4,),    mau=72.640, r=4, c=4 ),
                    Arsenic    = dict( element='As', valency = (-3,),   mau=74.922, r=4, c=5 ),
                    Selenium   = dict( element='Se', valency = (-2,),   mau=78.960, r=4, c=6 ),
                    Bromine    = dict( element='Br', valency = (-1,),   mau=79.904, r=4, c=7 ),
                    Krypton    = dict( element='Kr', valency = (0,),    mau=83.798, r=4, c=8 ),
                    Silver     = dict( element='Ag', valency = (0,),    mau=107.87, r=5, c=47 ),
                    Gold       = dict( element='Au', valency = (0,),    mau=196.97, r=4, c=79 )
                    # = dict( element='', valency= 0, mau=, r=4, c=22 ),
                    # = dict( element='', valency= 0, mau=, r=4, c=22 ),
                   )

    __etable = dict(  # ref for r_VdW: https://en.wikipedia.org/wiki/Van_der_Waals_radius
                      # see also: https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf (slightly larger rvdw's - ???)
                    H  = dict( name = 'Hydrogen',   valency = (1,),    mau=1.0078, rvdw = 1.20, r=1, c=1 ),
                    He = dict( name = 'Helium',     valency = (0,),    mau=4.0026, rvdw = 1.40, r=1, c=8 ),
                    Li = dict( name = 'Lithium',    valency = (1,),    mau=6.9410, rvdw = 1.82, r=2, c=1 ),
                    Be = dict( name = 'Beryllium',  valency = (2,),    mau=9.0122, rvdw = 1.53, r=2, c=2 ),
                    B  = dict( name = 'Boron',      valency = (3,),    mau=10.811, rvdw = 1.92, r=2, c=3 ),
                    C  = dict( name = 'Carbon',     valency = (4,),    mau=12.011, rvdw = 1.70, r=2, c=4 ),
                    N  = dict( name = 'Nitrogen',   valency =(-3,),    mau=14.007, rvdw = 1.55, r=2, c=5 ),
                    O  = dict( name = 'Oxygen',     valency =(-2,),    mau=15.999, rvdw = 1.52, r=2, c=6 ),
                    F  = dict( name = 'Fluorine',   valency =(-1,),    mau=18.998, rvdw = 1.47, r=2, c=7 ),
                    Ne = dict( name = 'Neon',       valency = (0,),    mau=20.180, rvdw = 1.54, r=2, c=8 ),
                    Na = dict( name = 'Sodium',     valency = (1,),    mau=22.990, rvdw = 2.27, r=3, c=1 ),
                    Mg = dict( name = 'Magnesium',  valency = (2,),    mau=24.305, rvdw = 1.73, r=3, c=2 ),
                    Al = dict( name = 'Aluminium',  valency = (3,),    mau=26.982, rvdw = 1.84, r=3, c=3 ),
                    Si = dict( name = 'Silicon',    valency = (4,),    mau=28.086, rvdw = 2.10, r=3, c=4 ),
                    P  = dict( name = 'Phosphorus', valency = (-5,-3), mau=30.974, rvdw = 1.80, r=3, c=5 ),
                    S  = dict( name = 'Sulfur',     valency = (-6,-4,-2), mau=32.065, rvdw = 1.80, r=3, c=6 ),
                    Cl = dict( name = 'Chlorine',   valency = (-1,),   mau=35.453, rvdw = 1.75, r=3, c=7 ),
                    Ar = dict( name = 'Argon',      valency = (0,),    mau=39.948, rvdw = 1.88, r=3, c=8 ),
                    K  = dict( name = 'Potassium',  valency = (1,),    mau=39.098, rvdw = 2.75, r=4, c=1 ),
                    Ca = dict( name = 'Calcium',    valency = (2,),    mau=40.078, rvdw = 2.31, r=4, c=2 ),
                    Sc = dict( name = 'Scandium',   valency = (0,),    mau=44.956, rvdw = 2.11, r=4, c=21 ),
                    Ti = dict( name = 'Titanium',   valency = (4,),    mau=47.867, rvdw = 2.30, r=4, c=22 ), # https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf
                    V  = dict( name = 'Vanadium',   valency = (5,4),   mau=50.942, rvdw = 2.16, r=4, c=23 ), # https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf
                    Cr = dict( name = 'Chromium',   valency = (2,),    mau=51.996, rvdw = 2.14, r=4, c=24 ), # https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf
                    Mn = dict( name = 'Manganese',  valency = (7,4,2), mau=54.938, rvdw = 2.15, r=4, c=25 ), # https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf
                    Fe = dict( name = 'Iron',       valency = (2,3),   mau=55.845, rvdw = 2.16, r=4, c=26 ), # https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf
                    Co = dict( name = 'Cobalt',     valency = (3,2),   mau=58.933, rvdw = 2.12, r=4, c=27 ), # https://physlab.lums.edu.pk/images/f/f6/Franck_ref2.pdf
                    Ni = dict( name = 'Nickel',     valency = (2,),    mau=58.693, rvdw = 1.63, r=4, c=28 ),
                    Cu = dict( name = 'Copper',     valency = (2,1),   mau=63.546, rvdw = 1.40, r=4, c=29 ),
                    Zn = dict( name = 'Zinc',       valency = (2,),    mau=65.380, rvdw = 1.39, r=4, c=30 ),
                    Ga = dict( name = 'Gallium',    valency = (3,),    mau=69.723, rvdw = 1.87, r=4, c=3 ),
                    Ge = dict( name = 'Germanium',  valency = (4,),    mau=72.640, rvdw = 2.11, r=4, c=4 ),
                    As = dict( name = 'Arsenic',    valency = (-3,),   mau=74.922, rvdw = 1.85, r=4, c=5 ),
                    Se = dict( name = 'Selenium',   valency = (-2,),   mau=78.960, rvdw = 1.90, r=4, c=6 ),
                    Br = dict( name = 'Bromine',    valency = (-1,),   mau=79.904, rvdw = 1.85, r=4, c=7 ),
                    Kr = dict( name = 'Krypton',    valency = (0,),    mau=83.798, rvdw = 2.02, r=4, c=8 ),
                    Ag = dict( name = 'Silver',     valency = (0,),    mau=107.87, rvdw = 1.72, r=5, c=47 ),
                    Au = dict( name = 'Gold',       valency = (0,),    mau=196.97, rvdw = 1.66, r=4, c=79 )
                    # = dict( name = '', valency= 0, mau=, rvdw = 1.0, r=4, c=22 ),
                    # = dict( name = '', valency= 0, mau=, rvdw = 1.0, r=4, c=22 ),
                   )

    __elinks = dict(  # ref: https://chem.libretexts.org/Bookshelves/Organic_Chemistry/Book%3A_Basic_Principles_of_Organic_Chemistry_(Roberts_and_Caserio)/02%3A_Structural_Organic_Chemistry/2.02%3A_The_Sizes_and_Shapes_of_Organic_Molecules
                    CH4   = dict( name = 'CH4',   angle = (109.5), bond = (1.09) ),
                    CH3C  = dict( name = 'CH3-C', angle = (109.5), bond = (1.09, 1.54) ),  # ???
                    CH2CS = dict( name = 'CH2-C', angle = (117.3, 121.4), bond = (1.10, 1.54) ),  # ???
                    CH2CD = dict( name = 'CH2=C', angle = (117.3, 121.4), bond = (1.09, 1.34) ),
                    CH2CT = dict( name = 'CH=-C', angle = (117.3, 121.4), bond = (1.06, 1.205) ),
                    CH2OS = dict( name = 'CH2-O', angle = (118.0, 121.0), bond = (1.10, 1.43) ),
                    CH2OD = dict( name = 'CH2=O', angle = (118.0, 121.0), bond = (1.12, 1.23) ),
                    CH1 = dict( name = 'CH3', angle = 109.5, bond = 1.086 ),
                    CH2 = dict( name = 'CH3', angle = 109.5, bond = 1.086 ),
                    CH3 = dict( name = 'CH3', angle = 109.5, bond = 1.086 ),
                    CH5 = dict( name = 'CH3', angle = 109.5, bond = 1.086 )
                   )

    __ebonds = dict(  # lower-case symbols in between element names: 's'=single,'d'=double,'t'=triple etc
                      # ref: https://www.chegg.com/homework-help/questions-and-answers/table-92-average-bond-energies-kj-mol-bond-lengths-pm-bond-energy-length-bond-energy-lengt-q80336462
                    HsH   = dict( view = 'H-H',   atoms = {'H', 'H'},   rank = 1.0, dist = 0.75 ),  # H-bonds
                    HsO   = dict( view = 'H-O',   atoms = {'H', 'O'},   rank = 1.0, dist = 0.96 ),  # in water H2O
                    HsC   = dict( view = 'H-C',   atoms = {'H', 'C'},   rank = 1.0, dist = 1.09 ),
                    HsN   = dict( view = 'H-N',   atoms = {'H', 'N'},   rank = 1.0, dist = 1.01 ),
                    HsF   = dict( view = 'H-F',   atoms = {'H', 'F'},   rank = 1.0, dist = 0.92 ),
                    HsI   = dict( view = 'H-I',   atoms = {'H', 'I'},   rank = 1.0, dist = 1.61 ),
                    HsCL  = dict( view = 'H-Cl',  atoms = {'H', 'Cl'},  rank = 1.0, dist = 1.27 ),
                    HsBR  = dict( view = 'H-Br',  atoms = {'H', 'Br'},  rank = 1.0, dist = 1.41 ),
                    CsC   = dict( view = 'C-C',   atoms = {'C', 'C'},   rank = 1.0, dist = 1.54 ),  # C-bonds
                    CaC   = dict( view = 'C:C',   atoms = {'C', 'C'},   rank = 1.5, dist = 1.39 ),
                    CdC   = dict( view = 'C=C',   atoms = {'C', 'C'},   rank = 2.0, dist = 1.34 ),
                    CtC   = dict( view = 'C#C',   atoms = {'C', 'C'},   rank = 3.0, dist = 1.21 ),
                    CsH   = dict( view = 'C-H',   atoms = {'C', 'H'},   rank = 1.0, dist = 1.09 ),
                    CsP   = dict( view = 'C-P',   atoms = {'C', 'P'},   rank = 1.0, dist = 1.87 ),
                    CsS   = dict( view = 'C-S',   atoms = {'C', 'S'},   rank = 1.0, dist = 1.81 ),
                    CsF   = dict( view = 'C-F',   atoms = {'C', 'F'},   rank = 1.0, dist = 1.33 ),
                    CsI   = dict( view = 'C-I',   atoms = {'C', 'I'},   rank = 1.0, dist = 2.13 ),
                    CsCL  = dict( view = 'C-Cl',  atoms = {'C', 'Cl'},  rank = 1.0, dist = 1.77 ),
                    CsBR  = dict( view = 'C-Br',  atoms = {'C', 'Br'},  rank = 1.0, dist = 1.94 ),
                    CsSI  = dict( view = 'C-Si',  atoms = {'C', 'Si'},  rank = 1.0, dist = 1.86 ),
                    CsO   = dict( view = 'C-O',   atoms = {'C', 'O'},   rank = 1.0, dist = 1.43 ),
                    CdO   = dict( view = 'C=O',   atoms = {'C', 'O'},   rank = 2.0, dist = 1.23 ),
                    CtO   = dict( view = 'C#O',   atoms = {'C', 'O'},   rank = 3.0, dist = 1.13 ),
                    CsN   = dict( view = 'C-N',   atoms = {'C', 'N'},   rank = 1.0, dist = 1.47 ),
                    CdN   = dict( view = 'C=N',   atoms = {'C', 'N'},   rank = 2.0, dist = 1.27 ),
                    CtN   = dict( view = 'C#N',   atoms = {'C', 'N'},   rank = 3.0, dist = 1.15 ),
                    OsO   = dict( view = 'O-O',   atoms = {'O', 'O'},   rank = 1.0, dist = 1.48 ),  # O-bonds
                    OdO   = dict( view = 'O=O',   atoms = {'O', 'O'},   rank = 2.0, dist = 1.21 ),  # in oxygen O2
                    OsH   = dict( view = 'O-H',   atoms = {'O', 'H'},   rank = 1.0, dist = 0.96 ),  # in -OH
                    OsC   = dict( view = 'O-C',   atoms = {'O', 'C'},   rank = 1.0, dist = 1.43 ),
                    OdC   = dict( view = 'O=C',   atoms = {'O', 'C'},   rank = 2.0, dist = 1.23 ),
                    OtC   = dict( view = 'O#C',   atoms = {'O', 'C'},   rank = 3.0, dist = 1.13 ),
                    OsN   = dict( view = 'O-N',   atoms = {'O', 'N'},   rank = 1.0, dist = 1.44 ),
                    OdN   = dict( view = 'O=N',   atoms = {'O', 'N'},   rank = 2.0, dist = 1.20 ),
                    OtN   = dict( view = 'O#N',   atoms = {'O', 'N'},   rank = 3.0, dist = 1.06 ),
                    OsP   = dict( view = 'O-P',   atoms = {'O', 'P'},   rank = 1.0, dist = 1.60 ),
                    OdP   = dict( view = 'O=P',   atoms = {'O', 'P'},   rank = 2.0, dist = 1.50 ), # just a guess!
                    OsS   = dict( view = 'O-S',   atoms = {'O', 'S'},   rank = 1.0, dist = 1.55 ), # dist = 1.51
                    OdS   = dict( view = 'O=S',   atoms = {'O', 'S'},   rank = 2.0, dist = 1.45 ),
                    OsF   = dict( view = 'O-F',   atoms = {'O', 'F'},   rank = 1.0, dist = 1.42 ),
                    OsI   = dict( view = 'O-I',   atoms = {'O', 'I'},   rank = 1.0, dist = 1.94 ),
                    OsCL  = dict( view = 'O-Cl',  atoms = {'O', 'Cl'},  rank = 1.0, dist = 1.64 ),
                    OsBR  = dict( view = 'O-Br',  atoms = {'O', 'Br'},  rank = 1.0, dist = 1.72 ),
                    NsN   = dict( view = 'N-N',   atoms = {'N', 'N'},   rank = 1.0, dist = 1.46 ),  # N-bonds
                    NdN   = dict( view = 'N=N',   atoms = {'N', 'N'},   rank = 2.0, dist = 1.22 ),
                    NtN   = dict( view = 'N#N',   atoms = {'N', 'N'},   rank = 3.0, dist = 1.10 ),
                    NsC   = dict( view = 'N-C',   atoms = {'N', 'C'},   rank = 1.0, dist = 1.47 ),
                    NdC   = dict( view = 'N=C',   atoms = {'N', 'C'},   rank = 2.0, dist = 1.27 ),
                    NtC   = dict( view = 'N#C',   atoms = {'N', 'C'},   rank = 3.0, dist = 1.15 ),
                    NsH   = dict( view = 'N-H',   atoms = {'N', 'H'},   rank = 1.0, dist = 1.01 ),
                    NsO   = dict( view = 'N-O',   atoms = {'N', 'O'},   rank = 1.0, dist = 1.44 ),
                    NdO   = dict( view = 'N=O',   atoms = {'N', 'O'},   rank = 2.0, dist = 1.20 ),
                    NtO   = dict( view = 'N#O',   atoms = {'N', 'O'},   rank = 3.0, dist = 1.06 ),
                    NsP   = dict( view = 'N-P',   atoms = {'N', 'P'},   rank = 1.0, dist = 1.77 ),
                    NsF   = dict( view = 'N-F',   atoms = {'N', 'F'},   rank = 1.0, dist = 1.39 ),
                    NsI   = dict( view = 'N-I',   atoms = {'N', 'I'},   rank = 1.0, dist = 2.22 ),
                    NsCL  = dict( view = 'N-Cl',  atoms = {'N', 'Cl'},  rank = 1.0, dist = 1.91 ),
                    NsBR  = dict( view = 'N-Br',  atoms = {'N', 'Br'},  rank = 1.0, dist = 2.14 ),
                    PsP   = dict( view = 'P-P',   atoms = {'P', 'P'},   rank = 1.0, dist = 2.21 ),  # P-bonds
                    PsH   = dict( view = 'P-H',   atoms = {'P', 'H'},   rank = 1.0, dist = 1.42 ),
                    PsO   = dict( view = 'P-O',   atoms = {'P', 'O'},   rank = 1.0, dist = 1.60 ),
                    PdO   = dict( view = 'P=O',   atoms = {'O', 'P'},   rank = 2.0, dist = 1.50),  # just a guess!
                    PsC   = dict( view = 'P-C',   atoms = {'P', 'C'},   rank = 1.0, dist = 1.87 ),
                    PsF   = dict( view = 'P-F',   atoms = {'P', 'F'},   rank = 1.0, dist = 1.56 ),
                    PsI   = dict( view = 'P-I',   atoms = {'P', 'I'},   rank = 1.0, dist = 2.46 ),
                    PsCL  = dict( view = 'P-Cl',  atoms = {'P', 'Cl'},  rank = 1.0, dist = 2.04 ),
                    PsBR  = dict( view = 'P-Br',  atoms = {'P', 'Br'},  rank = 1.0, dist = 2.22 ),
                    PsSI  = dict( view = 'P-Si',  atoms = {'P', 'Si'},  rank = 1.0, dist = 2.27 ),
                    SsS   = dict( view = 'S-S',   atoms = {'S', 'S'},   rank = 1.0, dist = 2.04 ),  # S-bonds
                    SsH   = dict( view = 'S-H',   atoms = {'S', 'H'},   rank = 1.0, dist = 1.34 ),
                    SsO   = dict( view=  'S-O',   atoms = {'S', 'O'},   rank = 1.0, dist = 1.55),  # dist = 1.51
                    SdO   = dict( view=  'S=O',   atoms = {'S', 'O'},   rank = 2.0, dist = 1.45),
                    SsF   = dict( view = 'S-F',   atoms = {'S', 'F'},   rank = 1.0, dist = 1.58 ),
                    SsI   = dict( view = 'S-I',   atoms = {'S', 'I'},   rank = 1.0, dist = 2.34 ),
                    SsCL  = dict( view = 'S-Cl',  atoms = {'S', 'Cl'},  rank = 1.0, dist = 2.01 ),
                    SsBR  = dict( view = 'S-Br',  atoms = {'S', 'Br'},  rank = 1.0, dist = 2.25 ),
                    FsF   = dict( view = 'F-F',   atoms = {'F', 'F'},   rank = 1.0, dist = 1.43 ),  # F-bonds
                    FsI   = dict( view = 'F-I',   atoms = {'F', 'I'},   rank = 1.0, dist = 1.87 ),
                    FsCL  = dict( view = 'F-Cl',  atoms = {'F', 'Cl'},  rank = 1.0, dist = 1.66 ),
                    FsBR  = dict( view = 'F-Br',  atoms = {'F', 'Br'},  rank = 1.0, dist = 1.78 ),
                    CLsCL = dict( view = 'Cl-Cl', atoms = {'Cl', 'Cl'}, rank = 1.0, dist = 1.99 ),  # Cl-bonds
                    CLsBR = dict( view = 'Cl-Br', atoms = {'Cl', 'Br'}, rank = 1.0, dist = 2.14 ),
                    CLsI  = dict( view = 'Cl-I',  atoms = {'Cl', 'I'},  rank = 1.0, dist = 2.43 ),
                    SIsSI = dict( view = 'Si-Si', atoms = {'Si', 'Si'}, rank = 1.0, dist = 2.34 ), # Si-bonds ...
                    SIsH  = dict( view = 'Si-H',  atoms = {'Si', 'H'},  rank = 1.0, dist = 1.48 ),
                    SIsO  = dict( view = 'Si-O',  atoms = {'Si', 'O'},  rank = 1.0, dist = 1.61 ),
                    SIsS  = dict( view = 'Si-S',  atoms = {'Si', 'S'},  rank = 1.0, dist = 2.10 ),
                    SIsF  = dict( view = 'Si-F',  atoms = {'Si', 'F'},  rank = 1.0, dist = 1.56 ),
                    SIsI  = dict( view = 'Si-I',  atoms = {'Si', 'I'},  rank = 1.0, dist = 2.40 ),
                    SIsCL = dict( view = 'Si-Cl', atoms = {'Si', 'Cl'}, rank = 1.0, dist = 2.04 ),
                    SIsBR = dict( view = 'Si-Br', atoms = {'Si', 'Br'}, rank = 1.0, dist = 2.16 ),
                    BRsBR = dict( view = 'Br-Br', atoms = {'Br', 'Br'}, rank = 1.0, dist = 2.28 ), # Br-bonds ...
                    BRsI  = dict( view = 'Br-I',  atoms = {'Br', 'I'},  rank = 1.0, dist = 2.48 ),
                    IsI   = dict( view = 'I-I',   atoms = {'I', 'I'},   rank = 1.0, dist = 2.66 ) #, # I-bonds ...
                    #Some  = dict( view = 'SoMe',  atoms = {'So', 'Me'}, rank = 1.0, dist = 1.00 )
                   )

    def __init__(self, smile: str = '', name: str = ''): #, natoms: int = 0
        #self.natoms = natoms
        self._spc = smile
        self._mol = name
        self._fio = None
        # AB: molecule topology
        self.molecule  = None
        self.topology  = []
        self.molatoms  = []
        self.molrvecs  = []
        self.molbonds  = []
        self.molangles = []
        self.moldiheds = []
        # AB: auxilary / intermediary collections
        self.bonds = []
        self.bondsAll = None
        self.sbonds = []
        self.dbonds = []
        self.tbonds = []
        self.qbonds = []
        self.nobond = []
        self.angles = []
        self.charges = []
        self.atoms = []
        self.elements = []
        self.branches = []
        self.numbers = []
        self.rings = []
        self.runits = []
        self.hccws = []
        self.hcws = []
    # end of __init__()

    def __parseSbonds__(self, ips: int = 0):
        ipc = [ips,ips,ips,ips]
        while True:
            nend = len(self.sbonds)
            for ic in range(len(self.__criteria[0])):
                sc = self.__criteria[0][ic]
                ipos = self._spc.find(sc, ipc[ic])
                if ipos > 0 and ipos < len(self._spc)-1:
                    sp = self._spc[ipos-1]
                    sn = self._spc[ipos+1]
                    if sc == '-':
                        if sp == '-' or sn in ['-',']'] or sn.isnumeric():  # this is not a bond designation but charge sign!
                            ipos = -1
                        elif not sp.isalnum() and sp !='(':
                            print(f"{self.__class__.__name__}.parseSbonds(): Found symbol '{sc}' (not a letter) following '{sp}' "
                              f"(not allowed) at position {ipos} in SMILES '{self._spc}' - FULL STOP!")
                            sys.exit(-8)
                    if ipos > -1:
                        ipc[ic] = ipos + 1
                        ip = -1
                        for ipe in range(len(self.sbonds)):
                            if sc in self.sbonds[ipe]:
                                ip = ipe
                                break
                        if ip == -1:
                            self.sbonds.append([sc,ipos])
                        else:
                            self.sbonds[ip].append(ipos)
                elif ipos == 0 or ipos == len(self._spc)-1:
                    print(f"{self.__class__.__name__}.parseSbonds(): Found symbol '{sc}' at wrong position "
                          f"{ipos} (beginning or end) in smiles '{self._spc}' - FULL STOP!")
                    sys.exit(-9)
            if nend == len(self.sbonds):
                break
        return len(self.sbonds)
    # end of __parseSbonds__()

    def __parseDbonds__(self, ips: int = 0):
        ip = ips - 1
        while True:
            #ip = self._spc.find(self.__criteria[1],ip+1)
            sc = self.__criteria[1]
            ip = self._spc.find(sc, ip+1)
            if ip == 0 or ip == len(self._spc)-1:
                print(f"{self.__class__.__name__}.parseDbonds(): Found symbol '{sc}' at wrong position "
                      f"{ip} (beginning or end) in smiles '{self._spc}' - FULL STOP!")
                sys.exit(-9)
            elif ip > 0:
                sp = self._spc[ip - 1]
                sn = self._spc[ip + 1]
                if not sp.isalnum() and sp not in {'(',')'}:
                    print(f"{self.__class__.__name__}.parseDbonds(): Found symbol '{sc}' following '{sp}' "
                    f"(not allowed) at position {ip} in SMILES '{self._spc}' - FULL STOP!")
                    sys.exit(-8)
                elif not sn.isalnum():
                    print(f"{self.__class__.__name__}.parseDbonds(): Found symbol '{sc}' preceding '{sn}' "
                          f"(not allowed) at position {ip} in SMILES '{self._spc}' - FULL STOP!")
                    sys.exit(-8)
            #if ip == -1:
            else:
                return len(self.dbonds)
            self.dbonds.append(ip)
    # end of __parseDbonds__()

    def __parseTbonds__(self, ips: int = 0):
        ip = ips - 1
        while True:
            #ip = self._spc.find(self.__criteria[2],ip+1)
            sc = self.__criteria[2]
            ip = self._spc.find(sc, ip + 1)
            if ip == 0 or ip == len(self._spc)-1:
                print(f"{self.__class__.__name__}.parseTbonds(): Found symbol '{sc}' at wrong position "
                      f"{ip} (beginning or end) in smiles '{self._spc}' - FULL STOP!")
                sys.exit(-9)
            elif ip > 0:
                sp = self._spc[ip - 1]
                sn = self._spc[ip + 1]
                if not sp.isalnum() and sp != '(':
                    print(f"{self.__class__.__name__}.parseTbonds(): Found symbol '{sc}' following '{sp}' "
                          f"(not allowed) at position {ip} in SMILES '{self._spc}' - FULL STOP!")
                    sys.exit(-8)
                elif not sn.isalnum():
                    print(f"{self.__class__.__name__}.parseTbonds(): Found symbol '{sc}' preceding '{sn}' "
                          f"(not allowed) at position {ip} in SMILES '{self._spc}' - FULL STOP!")
                    sys.exit(-8)
            #if ip == -1:
            else:
                return len(self.tbonds)
            self.tbonds.append(ip)
    # end of __parseTbonds__()

    def __parseQbonds__(self, ips: int = 0):
        ip = ips - 1
        while True:
            #ip = self._spc.find(self.__criteria[3], ip+1)
            sc = self.__criteria[3]
            ip = self._spc.find(sc, ip + 1)
            if ip == 0 or ip == len(self._spc)-1:
                print(f"{self.__class__.__name__}.parseQbonds(): Found symbol '{sc}' at wrong position "
                      f"{ip} (beginning or end) in smiles '{self._spc}' - FULL STOP!")
                sys.exit(-9)
            elif ip > 0:
                sp = self._spc[ip - 1]
                sn = self._spc[ip + 1]
                if not sp.isalnum() and sp != '(':
                    print(f"{self.__class__.__name__}.parseQbonds(): Found symbol '{sc}' following '{sp}' "
                          f"(not allowed) at position {ip} in SMILES '{self._spc}' - FULL STOP!")
                    sys.exit(-8)
                elif not sn.isalnum():
                    print(f"{self.__class__.__name__}.parseQbonds(): Found symbol '{sc}' preceding '{sn}' "
                          f"(not allowed) at position {ip} in SMILES '{self._spc}' - FULL STOP!")
                    sys.exit(-8)
            #if ip == -1:
            else:
                return len(self.qbonds)
            self.qbonds.append(ip)
    # end of __parseQbonds__()

    def __parseNonbonded__(self, ips: int = 0):
        ip = ips - 1
        while True:
            ip = self._spc.find(self.__criteria[4], ip+1)
            if ip == -1:
                return len(self.nobond)
            self.nobond.append(ip)
    # end of __parseNonbonded__()

    def __setBond__(self, iac=0, ian=0): #, bond=''):
        if iac > ian:
            iat = iac
            iac = ian
            ian = iat
        atc = self.atoms[iac]
        atn = self.atoms[ian]

        if len(self.bonds) > 0:
            ib01 = [(bond[1][0], bond[1][1]) for bond in self.bonds]
            if (iac, ian) in ib01:
                return

        if atc[0] == 'c' and atn[0] == 'c':
            atc[1]["bonds"].append((ian, 1.5))
            self.bonds.append([1.5, (iac, ian)])
            return

        ipc = atc[-1]
        ipn = atn[-1]
        sb = self._spc[ipn-1]
        if sb == '[' and ipn > 2:  # in case of 'no bond'
            sb = self._spc[ipn-1]
        if sb.isalnum() or sb in {'(',')','[',']','{','}'}:  # in case no specific bond symbol is used
            sb = '-'
        bt = self.__btypes["single"]
        if sb in self.__criteria[0]:
            if sb == self.__criteria[0][0]:
                bt = self.__btypes["single"]
            elif sb == self.__criteria[0][1]:
                bt = self.__btypes["sccw"]
            elif sb == self.__criteria[0][2]:
                bt = self.__btypes["scw"]
            elif sb == self.__criteria[0][3]:
                bt = self.__btypes["aromatic"]
        elif sb == self.__criteria[1]:
            bt = self.__btypes["double"]
        elif sb == self.__criteria[2]:
            bt = self.__btypes["triple"]
        elif sb == self.__criteria[3]:
            bt = self.__btypes["quadruple"]
        elif sb == self.__criteria[4]:
            bt = self.__btypes["nobond"]
            return
        else:
            print(f"{self.__class__.__name__}.setBonds(): Could not find a bond of known type "
                  f"for atom pair '{atc[0]} -?- {atn[0]}' ({iac}, {ian}) - FULL STOP!")
            sys.exit(-8)

        atc[1]["bonds"].append((ian, bt))
        self.bonds.append([bt, (iac, ian)])
        return
    # end of __setBond__()

    def __parseBonds__(self, ips: int = 0):  # list of self.atoms must be collected first!
        ibeg = 0
        #iend = len(self.atoms)-1
        if len(self.branches) > 0:
            for br in self.branches:
                iac = br[0]-1
                #iac = br[0]
                iab = br[1][0]
                iend = iac
                print(f"{self.__class__.__name__}.parseBonds(): On branch {br}")

                print(f"{self.__class__.__name__}.parseBonds(): Setting consecutive bonds "
                      f"ibeg = {ibeg} ... iend = {iend} ")
                for ia in range(ibeg, iend):
                    self.__setBond__(ia, ia+1)

                ibeg = br[1][-1] + 1
                print(f"{self.__class__.__name__}.parseBonds(): Setting outmost(?) bonds "
                      f"iac = {iac} ... iab = {iab} ... ibegN = {ibeg}")
                self.__setBond__(iac, iab)
                self.__setBond__(iac, ibeg)
                print(f"{self.__class__.__name__}.parseBonds(): Setting consecutive bonds "
                      f"ib = {br[1][0]} ... ie = {br[1][-1]} ")
                for ib in range(len(br[1])-1):
                    self.__setBond__(br[1][ib], br[1][ib + 1])
        if len(self.rings) > 0:
            #for rg in self.rings:
            for ir in range(len(self.rings)):
                rg = self.rings[ir]
                irb = rg[1][0]
                ire = rg[1][-1]
                self.__setBond__(irb, ire)

        iend = len(self.atoms)-1
        for ia in range(ibeg, iend):
            self.__setBond__(ia, ia+1)
        print(f"{self.__class__.__name__}.parseBonds(): Setting consecutive bonds "
              f"ibeg = {ibeg} ... iend = {iend} off branch")

        # not clear yet if it's necessary to do anything extra for r-units
        #if len(self.runits) > 0:
        #    ibs = [ bnd[1][0] for bnd in self.bonds ]
        #    ies = [ bnd[1][0] for bnd in self.bonds ]
        #    for ru in self.runits:
        #        iac = ru[0]
        #        iab = ru[1][0]
        #        self.__setBond__(iac, iab)

        # sorting bonds out (necessary!)
        for ib in range(len(self.bonds)-1):
            for ic in range(ib+1, len(self.bonds)):
                if self.bonds[ic][1][0] < self.bonds[ib][1][0]:
                    bondT = self.bonds[ib]
                    self.bonds[ib] = self.bonds[ic]
                    self.bonds[ic] = bondT
                elif self.bonds[ic][1][1] < self.bonds[ib][1][1]:
                    bondT = self.bonds[ib]
                    self.bonds[ib] = self.bonds[ic]
                    self.bonds[ic] = bondT

        return len(self.bonds)
    # end of __parseBonds__()

    def __parseAtoms__(self, ibeg: int = 0, iend: int = 0):
        for ipc in range(ibeg, iend):
            if self._spc[ipc].isalpha():
                self.atoms.append([self._spc[ipc],
                                   dict( #valency=val[0], charge=0.0, hatoms=0, cbonds=0, geometry=0, isaroma=isAroma,
                                        bonds=[], branch=[], rings=[], runits=[]), ipc])
                #self.topology.append([se, dict(valency=val[0], charge=0.0, hatoms=0, cbonds=0, geometry=0, isaroma=isAroma,
                #                              bonds=None, branch=None, rings=None)])
        return self.atoms
    # end of __parseAtoms__()

    def __parseElements__(self, ips: int = 0):
        ipb = ips - 1
        while True:
            ip0 = max(ipb,0)
            ipb = self._spc.find(self.__criteria[5][0], ipb+1)  # position of opening '['
            if ipb == -1:
                ipe = ip0
                break
            self.__parseAtoms__(ip0, ipb)
            ipe = self._spc.find(self.__criteria[5][1], ipb+1)  # position of closing ']'
            if ipe == -1:
                print(f"{self.__class__.__name__}.parseElements(): Invalid specs for elements, "
                      f" mismatch in numbers of '[' and ']' - FULL STOP!")
                sys.exit(1)
                break
            self.elements.append((self._spc[ipb:ipe+1],[ipb,ipe]))
            self.atoms.append([self._spc[ipb+1:ipe],
                               dict(  # valency=val[0], charge=0.0, hatoms=0, cbonds=0, geometry=0, isaroma=isAroma,
                                    bonds=[], branch=[], rings=[], runits=[]), ipb+1])
            ipb = ipe
        self.__parseAtoms__(ipe, len(self._spc))

        return len(self.atoms) # len(self.elements)
    # end of __parseElements__()

    def __parseBranches__(self, ips: int = 0):
        ipe = ips - 1
        smile = self._spc
        atpos = [atom[-1] for atom in self.atoms]
        while True:
            ipe = smile.find(self.__criteria[6][1], ipe+1)  # position of closing ')'
            if ipe == -1:
                break
            ipb = smile.rfind(self.__criteria[6][0], 0, ipe)  # position of opening '('
            if ipb == -1:
                print(f"{self.__class__.__name__}.parseBranches(): Invalid specs for branches, "
                      f" mismatch in numbers of '(' and ')' - FULL STOP!")
                sys.exit(1)
                break
            # now find the root element for the branch
            ipc = self._spc.rfind(self.__criteria[6][0], 0, ipb+1)

            #print(f"{self.__class__.__name__}.parseBranches(): Found branch(0) # {len(self.branches)} = "
            #      f" {[ipb, ipe, ipc]} -> {smile[:ipc] + '*' + smile[ipc + 1:]}")

            npc = 0
            npp = 0
            while not (self._spc[ipc-1].isalnum() or self._spc[ipc-1] == ']') or npp != npc:
                ipc = self._spc.rfind(self.__criteria[6][0], 0, ipc-1)
                npc = self._spc[ipc:ipb+1].count(self.__criteria[6][0])-1
                npp = self._spc[ipc:ipb+1].count(self.__criteria[6][1])
                #print(f"{self.__class__.__name__}.parseBranches(): while {smile[:ipc] + '*' + smile[ipc + 1:]}"
                #      f" => {npc} ? {npp}")

            #print(f"{self.__class__.__name__}.parseBranches(): Found branch(1) # {len(self.branches)} = "
            #      f" {[ipb, ipe, ipc]} -> {smile[:ipc] + '^' + smile[ipc + 1:]}")

            if self._spc[ipc-1] == ']':
                ipc = self._spc.rfind('[', 0, ipc)+2
            else:
                while self._spc[ipc-1].isnumeric():
                    ipc -= 1
            ipc = atpos.index(ipc-1)
            # finally, add the data to the branches
            self.atoms[ipc][1]["branch"].append(len(self.branches)+1)
            iatoms = [atpos.index(atom[-1]) for atom in self.atoms if atom[-1] in range(ipb+1, ipe)]

            for branch in self.branches:
                for ja in branch[1]:
                    if ja in iatoms:
                        iatoms.pop(iatoms.index(ja))

            self.branches.append([ipc+1, iatoms, #self.atoms[ipc],
                                  (ipb, ipe, self._spc[ipb:ipe+1])]) #-1])
            smile = smile[:ipb] + '~' + smile[ipb + 1:]  # replace the last '(' to skip it next time

            print(f"{self.__class__.__name__}.parseBranches(): Added branch # {len(self.branches)-1} = "
                  f" {self.branches[-1]}")

        # sorting out branches (not necessary)
        # for ib in range(len(self.branches)-1):
        #     for ic in range(ib+1, len(self.branches)):
        #         if self.branches[ic][0] < self.branches[ib][0]:
        #             branchT = self.branches[ib]
        #             self.branches[ib] = self.branches[ic]
        #             self.branches[ic] = branchT
        #sys.exit(1)

        return len(self.branches)
    # end of __parseBranches__()

    def __listNumbers__(self, record: str = '', be_verbose = False):
        if len(record) < 1:
            if len(self._spc) > 0:
                record = self._spc
            #else:
            elif be_verbose:
                print(f"\n{self.__class__.__name__}.listNumbers(): No digit in empty record '{record}'\n")
                return []
        if record[0].isdigit():
            print(f"\n{self.__class__.__name__}.listNumbers(): Invalid SMILES '{record}'; "
                  f"cannot start with a digit - FULL STOP!")
            sys.exit(-11)

        self.numbers = [ [i, c, record[i-1]] for i, c in enumerate(record) if c.isdigit()]
        #print(f"\n{self.__class__.__name__}.listNumbers(): Positions of digits in '{record}' =\n {self.numbers} \n")
        idc = 0
        idn = idc + 1
        idp = 1
        while idn < len(self.numbers):
            if self.numbers[idn][0]-self.numbers[idc][0] == idp:
                self.numbers[idc][1] += self.numbers[idn][1]
                self.numbers.remove(self.numbers[idn])
                idp += 1
                #print(f"\n{self.__class__.__name__}.listNumbers(): Current positions of numbers in '{record}' =\n"
                #      f" {self.numbers} \n")
            else:
                idc += 1
                idn = idc+1
                idp = 1
        if be_verbose:
            print(f"\n{self.__class__.__name__}.listNumbers(): Positions of numbers in '{record}' =\n"
                  f" {self.numbers} \n")
        return self.numbers
    # end of __listNumbers__()

    def __parseRings__(self, ips: int = 0):
        if len(self.numbers) < 1:
            if len(self.__listNumbers__(be_verbose=True)) < 1:  # no numbers => no rings
                return 0
            #if len(self.__listNumbers__(be_verbose=True)) % 2 != 0:
            #    print(f"{self.__class__.__name__}.parseRings(): Invalid specs for rings - "
            #          f"odd number of rings found - FULL STOP!")
            #    sys.exit(1)

        # make sure all possible criteria for ring indexing are recognised - some might be not included yet!
        # current implementation only allows ring indices after an element (letter or ']') or '%' (if more than one digit)
        prings = [ num for num in self.numbers if num[2].isalpha() or num[2] in {']','%'} ]

        if len(prings) < 1:
            return 0

        print(f"\n{self.__class__.__name__}.parseRings(): Positions of ring joints in '{self._spc}' =\n"
              f" {prings} \n")

        for irc in range(len(prings)-1):
            ipc = prings[irc][0]-1
            scr = prings[irc][1]
            spr = prings[irc][2]
            if spr == '%' :
                scrl = [ scr ]
            else:
                scrl = [ c for c in scr ]
            for scr in scrl:
                for irn in range(irc+1, len(prings)):
                    ipn = prings[irn][0]
                    scn = prings[irn][1]
                    spn = prings[irn][2]
                    if spn == '%':
                        scnl = [ scn ]
                    else:
                        scnl = [ c for c in scn ]
                    for scn in scnl:
                        if scr == scn:
                            if self._spc[ipc] == ']':
                                while self._spc[ipc] != '[':
                                    ipc -= 1
                            else:
                                while not self._spc[ipc].isalpha():
                                    ipc -= 1
                            while ipn < len(self._spc) and self._spc[ipn].isdigit():
                                ipn += 1
                            self.rings.append([scr, (ipc, ipn, self._spc[ipc:ipn])])

        print(f"\n{self.__class__.__name__}.parseRings(): Initial ring positions = {self.rings} ...",
              f"{len(self.rings)} in total\n")

        # rings pre-sorting is necessary!
        for ir1 in range(len(self.rings)-1):
            for ir2 in range(ir1+1, len(self.rings)):
                #if self.rings[ir1][2] - self.rings[ir1][1] > self.rings[ir2][2] - self.rings[ir2][1]:
                if self.rings[ir1][1][1] - self.rings[ir1][1][0] > self.rings[ir2][1][1] - self.rings[ir2][1][0]:
                    ring = self.rings[ir2]
                    self.rings.pop(ir2)
                    self.rings.insert(ir1,ring)

        print(f"{self.__class__.__name__}.parseRings(): Semifinal ring positions = {self.rings} ...",
              f"{len(self.rings)} in total\n")

        # sort out rings
        atpos  = [atom[-1] for atom in self.atoms]
        for ir in range(len(self.rings)):
            iatoms = [atpos.index(atom[-1]) for atom in self.atoms
                      if atom[-1] in range(self.rings[ir][1][-3], self.rings[ir][1][-2])]
                      #if atom[-1] in range(self.rings[ir][-3], self.rings[ir][-2])]
            for branch in self.branches:
                if iatoms[0] not in branch[1]:  # otherwise all atoms of the ring are excluded!
                    for ja in branch[1]:
                        if ja in iatoms:
                            iatoms.pop(iatoms.index(ja))

            # exclude repetitions - depends on proper initial pre-sorting above!
            if ir > 0:
                irb = ir-1
                while irb > -1:
                    #jatoms = [atpos.index(atom[-1]) for atom in self.atoms
                    #          if atom[-1] in range(self.rings[irb][-3], self.rings[irb][-2])]
                    jatoms = self.rings[irb][1]
                    if len(iatoms) > len(jatoms):
                        for ja in jatoms[1:-1]: # range(len(self.rings[irb][1])):
                            if ja in iatoms:
                                iatoms.pop(iatoms.index(ja))
                                #self.rings[irb][1] = iatoms
                    elif len(jatoms) > len(iatoms):
                        for ia in iatoms[1:-1]:
                            if ia in jatoms:
                                jatoms.pop(jatoms.index(ia))
                                self.rings[irb][1] = jatoms
                    irb -= 1
            self.rings[ir].insert(1,iatoms)

            print(f"{self.__class__.__name__}.parseRings(): Ring # {ir} positions = {self.rings[ir]} ...",
                  f"and members = {iatoms}; {len(iatoms)} in total (after branch removal)\n")

        print(f"{self.__class__.__name__}.parseRings(): Pre-final ring positions = ",  # {self.rings} ...",
              *self.rings, sep="\n")
        print(f"{len(self.rings)} in total\n")

        for ir1 in range(len(self.rings)-1):
            for ir2 in range(ir1+1, len(self.rings)):
                if self.rings[ir1][1][0] > self.rings[ir2][1][0]:
                    ring = self.rings[ir1]
                    self.rings[ir1] = self.rings[ir2]
                    self.rings[ir2] = ring

        for ir in range(len(self.rings)):
            for ia in self.rings[ir][1]:
                #if len(self.atoms[ia][1]["rings"]) == 0:
                self.atoms[ia][1]["rings"].append(ir)

        return len(self.rings)
    # end of __parseRings__()

    def __parseRings0__(self, ips: int = 0):
        ipc = [ips,ips,ips,ips,ips,ips,ips,ips,ips,ips]
        while True:
            nend = len(self.rings)
            for ic in range(len(self.__criteria[7])):
                sc = self.__criteria[7][ic]
                ipos = self._spc.find(sc, ipc[ic])
                if ipos > 0:
                    if (not self._spc[ipos-1].isalpha() and not self._spc[ipos-1] in self.__criteria[7]) or \
                      self._spc[ipos-1] in self.__criteria[11]:
                        ipos = -1
                        continue
                    ipc[ic] = ipos + 1
                    ip = -1
                    for ipe in range(len(self.rings)):
                        if sc in self.rings[ipe]:
                            ip = ipe
                            break
                    if ip == -1:
                        while self._spc[ipos].isdigit():
                            ipos -= 1
                        self.rings.append([sc,ipos])
                    else:
                        self.rings[ip].append(ipos)
                        self.rings[ip].append(self._spc[self.rings[ip][1]:ipos+1])
                elif ipos == 0:
                    print(f"{self.__class__.__name__}.parseRings(): Invalid specs for rings - "
                          f" a ring index {sc} found before any element symbol - FULL STOP!")
                    sys.exit(1)
            if nend == len(self.rings):
                break

        print(f"\n{self.__class__.__name__}.parseRings(): Initial ring positions = {self.rings} ...",
              f"{len(self.rings)} in total\n")

        # rings pre-sorting is necessary!
        for ir1 in range(len(self.rings)-1):
            for ir2 in range(ir1+1, len(self.rings)):
                if self.rings[ir1][2] - self.rings[ir1][1] > self.rings[ir2][2] - self.rings[ir2][1]:
                    ring = self.rings[ir2]
                    self.rings.pop(ir2)
                    self.rings.insert(ir1,ring)

        print(f"{self.__class__.__name__}.parseRings(): Semifinal ring positions = {self.rings} ...",
              f"{len(self.rings)} in total\n")

        # sort out rings
        atpos  = [atom[-1] for atom in self.atoms]
        for ir in range(len(self.rings)):
            iatoms = [atpos.index(atom[-1]) for atom in self.atoms
                      if atom[-1] in range(self.rings[ir][-3], self.rings[ir][-2])]
            for branch in self.branches:
                for ja in branch[1]:
                    if ja in iatoms:
                        iatoms.pop(iatoms.index(ja))

            # exclude repetitions - depends on proper initial pre-sorting above!
            if ir > 0:
                irb = ir-1
                while irb > -1:
                    #jatoms = [atpos.index(atom[-1]) for atom in self.atoms
                    #          if atom[-1] in range(self.rings[irb][-3], self.rings[irb][-2])]
                    jatoms = self.rings[irb][1]
                    if len(iatoms) > len(jatoms):
                        for ja in jatoms[1:-1]: # range(len(self.rings[irb][1])):
                            if ja in iatoms:
                                iatoms.pop(iatoms.index(ja))
                                #self.rings[irb][1] = iatoms
                    elif len(jatoms) > len(iatoms):
                        for ia in iatoms[1:-1]:
                            if ia in jatoms:
                                jatoms.pop(jatoms.index(ia))
                                self.rings[irb][1] = jatoms
                    irb -= 1
            self.rings[ir].insert(1,iatoms)

            print(f"{self.__class__.__name__}.parseRings(): Ring # {ir} positions = {self.rings[ir]} ...",
                  f"and members = {iatoms}; {len(iatoms)} in total (after branch removal)\n")

        print(f"{self.__class__.__name__}.parseRings(): Pre-final ring positions = ",  # {self.rings} ...",
              *self.rings, sep="\n")
        print(f"{len(self.rings)} in total\n")

        for ir1 in range(len(self.rings)-1):
            for ir2 in range(ir1+1, len(self.rings)):
                if self.rings[ir1][1][0] > self.rings[ir2][1][0]:
                    ring = self.rings[ir1]
                    self.rings[ir1] = self.rings[ir2]
                    self.rings[ir2] = ring

        for ir in range(len(self.rings)):
            for ia in self.rings[ir][1]:
                #if len(self.atoms[ia][1]["rings"]) == 0:
                self.atoms[ia][1]["rings"].append(ir)

        return len(self.rings)
    # end of __parseRings0__()

    # TODO: add chirality parser
    def __parseChirality__(self):
        pass
    # end of __parseChirality__()

    def __parseRunits__(self, ips: int = 0):
        ipe = ips - 1
        smile = self._spc
        atpos = [atom[-1] for atom in self.atoms]
        while True:
            ipe = smile.find(self.__criteria[11][1], ipe+1)  # position of closing '}'
            if ipe == -1:
                break
            if ipe+1 < len(smile):  # and smile[ipe+1] == self.__criteria[11][2]:
                ipn = ipe+1
                if smile[ipn] not in self.__criteria[7]:
                    #scurly = "'}_'"
                    scurly = "'}'"
                    print(f"{self.__class__.__name__}.parseRunits(): Invalid specs for repeat-units, "
                          f" missing number of R-units after {scurly} - FULL STOP!")
                    sys.exit(1)
                    break
                while ipn < len(smile) and smile[ipn] in self.__criteria[7]:
                    ipn += 1
                nreps = int(smile[ipe+1:ipn])
            else:
                ipe = -1
                scurly = "'}'"
                print(f"{self.__class__.__name__}.parseRunits(): Invalid specs for repeat-units, "
                      f" missing number of R-units after closing {scurly} - FULL STOP!")
            #    print(f"{self.__class__.__name__}.parseRunits(): Invalid specs for repeat-units, "
            #          f" missing '_' (underscore) after closing {scurly} - FULL STOP!")
                sys.exit(1)
                break
            ipb = smile.rfind(self.__criteria[11][0], 0, ipe)  # position of opening '{'
            if ipb == -1:
                scurly = "'{' and '}'"
                print(f"{self.__class__.__name__}.parseRunits(): Invalid specs for repeat-units, "
                      f" mismatch in numbers of {scurly} - FULL STOP!")
                sys.exit(1)
                break

            # now find the root element for the r-unit - original version
            ipc = self._spc.rfind(self.__criteria[11][0], 0, ipb+1)
            while not (self._spc[ipc-1].isalnum() or self._spc[ipc-1] == ']'
                    or self._spc[ipc-1] == ')'
                    or self._spc[ipc-1] == '}'):
                ipc = self._spc.rfind(self.__criteria[11][0], 0, ipc)
                print(f"{self.__class__.__name__}.parseRunits(): while {smile[:ipc] + '*' + smile[ipc + 1:]}")
                      #f" => {npc} ? {npp}")

            print(f"{self.__class__.__name__}.parseRunits(): Found repeat-unit # {len(self.runits)} = "
                  f" {[ipb, ipe, ipc, nreps]}")

            if ipc < 0: ipc = ipb-1

            print(f"{self.__class__.__name__}.parseRunits(): Found repeat-unit # {len(self.runits)} = "
                  f" {[ipb, ipe, ipc, nreps]}")

            #while not self._spc[ipc-1].isalnum() or self._spc[ipc-1] == ')':
            #    ipc = self._spc.rfind('(', 0, ipc)

            # npc = 0
            # npp = 0
            # while not (self._spc[ipc-1].isalnum() or self._spc[ipc-1] == ']') or self._spc[ipc-1] == ')' : # or npp != npc:
            #     ipc = self._spc.rfind(self.__criteria[6][0], 0, ipc-1)
            #     npc = self._spc[ipc:ipb+1].count(self.__criteria[6][0])-1
            #     npp = self._spc[ipc:ipb+1].count(self.__criteria[6][1])
            #     print(f"{self.__class__.__name__}.parseRunits(): while {smile[:ipc] + '*' + smile[ipc + 1:]}"
            #           f" => {npc} ? {npp}")

            #print(f"{self.__class__.__name__}.parseRunits(): Found repeat-unit # {len(self.runits)} = "
            #      f" {[ipb, ipe, ipc, nreps]}")

            if self._spc[ipc-1] == ']':
                ipc = self._spc.rfind('[', 0, ipc)+2
            #elif self._spc[ipc-1] == ')':
            #    ipc = self._spc.rfind('(', 0, ipc)+2
            else:
                while self._spc[ipc-1].isnumeric():
                    ipc -= 1
                if self._spc[ipc-1] == '}':
                    ipc -= 1
            ipc = atpos.index(ipc-1)

            # finally, remove duplicates and add the data to the repeat-units
            iatoms = [atpos.index(atom[-1]) for atom in self.atoms if atom[-1] in range(ipb+1, ipe)]
            for runit in self.runits:
                for ja in runit[1]:
                    if ja in iatoms:
                        iatoms.pop(iatoms.index(ja))

            #self.atoms[ipc][1]["runits"].append(-len(self.runits)-1)
            for ia in iatoms:
                self.atoms[ia][1]["runits"].append(len(self.runits) + 1)
            #iend = iatoms[-1]
            #if iend < len(self.atoms)-1:
            #    self.atoms[iend+1][1]["runits"].append(-len(self.runits)-1)

            self.runits.append([ipc, iatoms, #self.atoms[ipc],
                                (ipb, ipe, self._spc[ipb:ipe+1]), nreps, 0])
            smile = smile[:ipb] + '~' + smile[ipb + 1:]  # replace the last '(' to skip it next time

            #print(f"{self.__class__.__name__}.parseRunits(): Added repeat-unit # {len(self.runits)-1} = "
            #      f" {self.runits[-1]}")

        # check the consistency of repeat units - still too restrictive vs BigSMILES convention
        # TODO: adhear to BigSMILES (too much ado unless stochastic / polydisperse chemistry is needed)
        isStop = False
        for ib in range(len(self.runits)-1):
            ibg0 = self.runits[ib][0]
            ibeg = self.runits[ib][1][0]
            iend = self.runits[ib][1][-1]
            if ibg0 != ibeg-1:
                print(f"{self.__class__.__name__}.parseRunits(): Inconsistency in bonding of repeat-unit # {ib},"
                      f" check the entry atom index {ibg0} =/= {ibeg} - 1 "
                      f" - FULL STOP!")
                isStop = True
            if self.atoms[ibg0][0].upper() != self.atoms[iend][0].upper():
                print(f"{self.__class__.__name__}.parseRunits(): Inconsistency in bonding of repeat-unit # {ib},"
                      f" different entry and ending atoms,"
                      f" '{self.atoms[ibg0][0]}' =/= '{self.atoms[iend][0]}' ({ibg0} & {iend})"
                      f" - FULL STOP!")
                isStop = True
            if iend < len(self.atoms)-1 and self.atoms[ibeg][0].upper() != self.atoms[iend+1][0].upper():
                print(f"{self.__class__.__name__}.parseRunits(): Inconsistency in bonding of repeat-unit # {ib},"
                      f" different first and follow-up atoms,"
                      f" '{self.atoms[ibeg][0]}' =/= '{self.atoms[iend+1][0]}' ({ibeg} & {iend+1})"
                      f" - FULL STOP!")
                isStop = True

        if isStop:
            sys.exit(0)

        return len(self.runits)
    # end of __parseRunits__()

    def __parseProperty__(self, type = None):
        if isinstance(type,str):
            if type in self.__features:
                it = self.__features.index(type)
                if it == 0:
                    self.__parseBonds__()
                    return len(self.bonds)
                elif it == 1:
                    self.__parseDbonds__()
                    return len(self.dbonds)
                elif it == 2:
                    self.__parseTbonds__()
                    return len(self.tbonds)
                elif it == 3:
                    self.__parseQbonds__()
                    return len(self.qbonds)
                elif it == 4:
                    self.__parseNonbonded__()
                    return len(self.nobond)
                elif it == 5:
                    self.__parseElements__()
                    return len(self.atoms)
                elif it == 6:
                    self.__parseBranches__()
                    return len(self.branches)
                elif it == 7:
                    self.__parseRings__()
                    return len(self.rings)
                elif it == 8:
                    self.__parseChirality__()
                    return len(self.hccws)+len(self.hcws)
                elif it == 11:
                    self.__parseRunits__()
                    return len(self.runits)
                else:
                    print(f"{self.__class__.__name__}.find_Feature(): Unknown feature '{type}' (should not happen here!) - FULL STOP!")
                    sys.exit(1)
                    return -1
            else:
                print(f"{self.__class__.__name__}.find_Feature(): Unrecognised feature '{type}' - FULL STOP!")
                sys.exit(1)
                return -1
        else:
            print(f"{self.__class__.__name__}.find_Feature(): Missing feature spec in this call - FULL STOP!")
            sys.exit(1)
            return -1
    # end of __parseProperty__()

    def getTopology(self, smile: str = '', name: str = '', withHatoms=True, verbose=False):
        import copy

        iatsh = 1  # shift in the atom indices due to adding hydrogens later on

        if len(name) > 0:
            if len(self._mol) > 0:
                if verbose:
                    print(f"{self.__class__.__name__}.getTopology(): SMILES molecule name (re)set to '{name}'")
                self._mol = name
        elif len(self._mol) < 1:
            print(
                f"{self.__class__.__name__}.getTopology(): No SMILES molecule name given nor set in the object specs!..")
            sys.exit(1)
        if len(smile) > 0:
            if len(self._spc) > 0:
                if verbose:
                    print(
                        f"{self.__class__.__name__}.getTopology(): SMILES specs for molecule '{name}' (re)set to '{smile}'")
                self._spc = smile
        elif len(self._spc) < 1:
            print(f"{self.__class__.__name__}.getTopology(): No SMILES string given nor set in the object specs!..")
            sys.exit(1)

        if len(self.topology) > 0:  # the topology has been determined already
            return self.topology

        ### Parsing the SMILES string ###

        # Order is important below!
        if self.__parseProperty__(type="elements") > 0:
            print(f"{self.__class__.__name__}.getTopology(): Elements = {self.elements} ...",
                  f"{len(self.elements)} in total\n")
            atoms = [(ia, self.atoms[ia]) for ia in range(len(self.atoms))]
            print(f"{self.__class__.__name__}.getTopology(): Atoms = ",
                  *atoms, sep="\n")
                  #*self.atoms,sep="\n")
            print(f"{len(self.atoms)} in total\n")

        if self.__parseProperty__(type="branches") > 0:
            print(f"{self.__class__.__name__}.getTopology(): Branches = ",
                  *self.branches, sep="\n")
            print(f"{len(self.branches)} in total\n")
            #for ip in range(len(self.branches)):
            #    print(f"{self.__class__.__name__}.getTopology(): branch {ip} = "
            #          f"'{self._spc[self.branches[ip][-1][0]:self.branches[ip][-1][1] + 1]}'\n")

        if self.__parseProperty__(type="rings") > 0:
            print(f"{self.__class__.__name__}.getTopology(): Rings = ",  # {self.rings} ...",
                  *self.rings, sep="\n")
            print(f"{len(self.rings)} in total\n")
            #for ip in range(len(self.rings)):
            #    print(f"{self.__class__.__name__}.getTopology(): ring {ip} / {self.rings[ip][0]} = "
            #          f"'{self._spc[self.rings[ip][-3]:self.rings[ip][-2] + 1]}'\n")

        if self.__parseProperty__(type="runits") > 0:
            print(f"{self.__class__.__name__}.getTopology(): R-units = ",
                  *self.runits, sep="\n")
            print(f"{len(self.runits)} in total\n")
            #for ip in range(len(self.runits)):
            #    print(f"{self.__class__.__name__}.getTopology(): r-unit {ip} = "
            #          f"'{self._spc[self.runits[ip][-3][0]:self.runits[ip][-3][1] + 1]}'\n")

        if self.__parseProperty__(type="bonds") > 0:
            print(f"{self.__class__.__name__}.getTopology(): Bonds = ",  # {self.bonds}, "
                  *self.bonds, sep="\n")
            print(f"{len(self.bonds)} in total\n")

        atoms = [(ia, self.atoms[ia]) for ia in range(len(self.atoms))]
        print(f"{self.__class__.__name__}.getTopology(): Updated atoms = ",
              *atoms, sep="\n")
        # *self.atoms,sep="\n")
        print(f"{len(self.atoms)} in total\n")

        if self.__parseProperty__(type="dbonds") > 0:
            print(f"{self.__class__.__name__}.getTopology(): D-bonds = {self.dbonds}, "
                  f"{len(self.dbonds)} in total\n")

        if self.__parseProperty__(type="tbonds") > 0:
            print(f"{self.__class__.__name__}.getTopology(): T-bonds = {self.tbonds}, "
                  f"{len(self.tbonds)} in total\n")

        if self.__parseProperty__(type="qbonds") > 0:
            print(f"{self.__class__.__name__}.getTopology(): Q-bonds = {self.qbonds}, "
                  f"{len(self.qbonds)} in total\n")

        if self.__parseProperty__(type="nobond") > 0:
            print(f"{self.__class__.__name__}.getTopology(): No-bond = {self.nobond}, "
                  f"{len(self.nobond)} in total\n")

        # collect molecule topology meta-data
        for ia in range(len(self.atoms)):
            se = self.atoms[ia][0]
            isAroma = (se == 'c')
            if isAroma:
                se = se.upper()
            cnum = 0
            if '+' in se:
                cnum += se.count('+')
                se = se[0:se.index('+')]
            elif '-' in se:
                cnum -= se.count('-')
                se = se[0:se.index('-')]
            if se[-1].isnumeric():
                if abs(cnum) == 1:
                    cnum *= int(se[-1])
                else:  # not allowed!
                    pass
            acharge = float(cnum)

            key = tuple(self.__etable.keys()).index(se)
            val = self.__etable[se]['valency']
            abonds  = self.atoms[ia][1]['bonds']
            abranch = self.atoms[ia][1]['branch']
            arings  = self.atoms[ia][1]['rings']
            arunits = self.atoms[ia][1]['runits']

            self.topology.append([se, dict(valency=val[0], charge=acharge, hatoms=0, cbonds=0, geometry=0, isaroma=isAroma,
                                           bonds=abonds, angles=[], branch=abranch, rings=arings, runits=arunits)])

        # figure out the number of hydrogens and bond types
        if len(self.bonds) > 0:
            meL = [me[0] for me in self.bonds]
            meS = {me[0] for me in self.bonds}
            print(f"\n{self.__class__.__name__}.getTopology(): Initial list of bonds for SMILES '{self._spc}' = ",
                  *self.bonds, sep='\n')
            print(f"with counts = {[(me, meL.count(me)) for me in meS]}, {len(self.bonds)} in total")

            central = -1
            for mi in range(len(self.topology)):
                me = self.topology[mi] #iterator over every atom/line in topology

                if me[0] in {'C', 'O', 'N', 'P', 'S'}:
                #if me[0] in {'C', 'O', 'N', 'P'}: #, 'S'}:
                    valency = int(abs(me[1]["valency"]) + me[1]["charge"])
                    mbonds = valency
                    hatoms = 0
                    haroma = 0
                    cbonds = 0
                    tbonds = 0.0
                    lbonds = []
                    angles = []

                    for mb in self.bonds:
                        if mi == mb[1][0]:
                            lbonds.append((mi,mb[1][1]))
                            cbonds += 1
                            tbonds += mb[0]
                            if mb[0] == 1.5:
                                haroma += 1
                        elif mi == mb[1][1]:
                            lbonds.append((mi,mb[1][0]))
                            cbonds += 1
                            tbonds += mb[0]
                            if mb[0] == 1.5:
                                haroma += 1

                    if me[0] not in {'P', 'S'}:
                        hatoms = mbonds - round(tbonds)

                    if cbonds > 0:
                        mbonds = cbonds + hatoms
                    vals = [ abs(v) for v in self.__etable[se]['valency'] ]
                    #if (round(tbonds)+hatoms != valency and valency not in vals ) or hatoms < 0:
                    if round(tbonds)+hatoms != valency:  # or hatoms < 0:
                        print(f"{self.__class__.__name__}.getTopology(): Inconsistent number of bonds for atom "
                              f"'{me[0]}' ({mi}) : cbonds + hatoms = {round(tbonds)}({tbonds}) + {hatoms} =?= "
                              f"{valency} {vals} (its valency); lbonds = {lbonds} - FULL STOP!!!")
                        sys.exit(-10)
                    else:
                        print(f"{self.__class__.__name__}.getTopology(): Check out number of bonds for atom "
                              f"'{me[0]}' ({mi}) : cbonds + hatoms = {round(tbonds)} + {hatoms} =?= {valency} "
                              f"(its valency) ...")

                    me[1]["hatoms"] = hatoms

                me[1]["cbonds"] = cbonds
                me[1]["geometry"] = mbonds

                # *** MARIAM's code for angles amended by Andrey - START ***

                ang_mean = 0.0
                ang_func = -1

                if me[1]["isaroma"] and mbonds > 3:
                    print(
                        f"{self.__class__.__name__}.getTopology(): Incorrect bond number {mbonds} for atom '{me[0]}' "
                        f"({mi}) that seems to belong to an 'aromatic' ring (isAroma = True)!..")
                if mbonds == 4 or (len(me[1]["rings"]) > 0 and not me[1]["isaroma"]):  # tetrahedral bonds arrangement
                    # if hatoms in {3,4}:  # tetrahedral bonds arrangement
                    print(f"{self.__class__.__name__}.getTopology(): Tetrahedral bonding for atom '{me[0]}' "
                          f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")
                    ang_mean = 109.5
                elif mbonds == 3:  # in-plane triplet (equilateral triangle)
                    # elif hatoms == 2:   # in-plane triplet (equilateral triangle)
                    print(f"{self.__class__.__name__}.getTopology(): In-plane triplet bonding for atom '{me[0]}' "
                          f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")
                    ang_mean = 120.0
                elif mbonds == 2:  # linear bonding
                    # elif hatoms == 1:  # linear bonding
                    if me[0] in {'O', 'S'}:  # -O- bonds are 'tetrahedral'
                        print(f"{self.__class__.__name__}.getTopology(): Tetrahedral bonding for atom '{me[0]}' "
                              f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")
                        ang_mean = 109.5
                    else:
                        print(f"{self.__class__.__name__}.getTopology(): Linear bonding for atom '{me[0]}' "
                              f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")
                        ang_mean = 180.0
                elif mbonds == 1:  # final atom without hydrogens
                    print(f"{self.__class__.__name__}.getTopology(): Terminal bonding for atom '{me[0]}' "
                          f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")
                # elif mbonds > 0:
                #    print(f"{self.__class__.__name__}.getTopology(): Branch bonding for atom '{me[0]}' "
                #          f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")
                #    pass
                else:  # loose atom - ion?
                    print(f"{self.__class__.__name__}.getTopology(): No bonding for atom '{me[0]}' "
                          f"({mi}), mbonds / cbonds / hatoms = {mbonds} / {cbonds} / {hatoms} ...")

                # AB: collect the angles list to define the molecule topology for FF
                mish = mi + iatsh
                mhat = me[1]["hatoms"]
                if withHatoms and mhat > 0:
                    for ih1 in range(mhat-1):
                        for ih2 in range(ih1+1, mhat):
                            mipsh = mish + ih1 + 1
                            mifsh = mish + ih2 + 1
                            ang_name = 'H' + str(mi+1) + str(ih1+1)\
                                       + '-' + me[0] + str(mi+1) \
                                       + '-H' + str(mi+1) + str(ih2+1) #+ ' (Hcur)'
                            self.molangles.append( dict(indices=(mipsh, mish, mifsh),
                                                        function=ang_func,
                                                        mean=109.5,
                                                        view=ang_name ))
                            me[1]["angles"].append((mipsh, mish, mifsh, 109.5))
                            #self.molangles.append(((mipsh, mish, mifsh, ang_func), 109.5, ang_name))
                            #me[1]["angles"].append(((mipsh, mish, mifsh, ang_func), 109.5))

                if ang_mean > 0.0:
                    bnd_hat = []
                    bnd_bkw = []
                    bnd_frw = [ bnd[0] for bnd in me[1]["bonds"] ]

                    #if 0 < mi < len(self.topology) and len(bnd_frw) > 0:
                    if len(bnd_frw) > 0:
                        #print(f"\nAtom in focus(1): {mi} -> Forward bonds  = {bnd_frw}")
                        for mip in range(mi):
                            mebkw = self.topology[mip][0]
                            mipsh = mip + iatsh - self.topology[mip][1]["hatoms"]
                            bnd_bkw = [bnd[0] for bnd in self.topology[mip][1]["bonds"]]
                            #print(f"\nAtom in focus(0): {mip} -> Backward bonds = {bnd_bkw}")
                            if mi in bnd_bkw:
                                #print(f"Including angles for backward bond with {mip}")
                                for mif in bnd_frw:
                                    mefrw = self.topology[mif][0]
                                    mifsh = mish + mhat + 1
                                    ang_name = mebkw + str(mip + 1) \
                                               + '-' + me[0] + str(mi + 1) \
                                               + '-' + mefrw + str(mif + 1) #+ ' (Cbkw-Cfrw)'
                                    self.molangles.append(dict(indices=(mipsh, mish, mifsh),
                                                               function=ang_func,
                                                               mean=ang_mean,
                                                               view=ang_name))
                                    me[1]["angles"].append((mipsh, mish, mifsh, ang_mean))
                                    #self.molangles.append(((mipsh, mish, mifsh, ang_func), ang_mean, ang_name))
                                    #me[1]["angles"].append(((mipsh, mish, mifsh, ang_func), ang_mean))
                                if withHatoms and mhat > 0:
                                    for ihat in range(mhat):
                                        mifsh = mish + ihat + 1
                                        ang_name = mebkw + str(mip + 1) \
                                                   + '-' + me[0] + str(mi + 1) \
                                                   + '-H' + str(mi + 1) + str(ihat + 1) #+ ' (Cbkw-Hcur)'
                                        self.molangles.append(dict(indices=(mipsh, mish, mifsh),
                                                                   function=ang_func,
                                                                   mean=109.5,
                                                                   view=ang_name))
                                        me[1]["angles"].append((mipsh, mish, mifsh, 109.5))
                                        #self.molangles.append(((mipsh, mish, mifsh, ang_func), 109.5, ang_name))
                                        #me[1]["angles"].append(((mipsh, mish, mifsh, ang_func), 109.5))

                        for ib1 in range(len(bnd_frw)):
                            mip = bnd_frw[ib1]
                            mebkw = self.topology[mip][0]
                            mipsh = mip + iatsh + self.topology[mi][1]["hatoms"]
                            if withHatoms and mhat > 0:
                                for ihat in range(mhat):
                                    mifsh = mish + ihat + 1
                                    ang_name = 'H' + str(mi + 1) + str(ihat + 1) \
                                               + '-' + me[0] + str(mi + 1) \
                                               + '-' + mebkw + str(mip + 1) #+ ' (Hcur-Cfrw)'
                                    self.molangles.append(dict(indices=(mifsh, mish, mipsh),
                                                               function=ang_func,
                                                               mean=109.5,
                                                               view=ang_name))
                                    me[1]["angles"].append((mipsh, mish, mifsh, 109.5))
                                    #self.molangles.append(((mifsh, mish, mipsh, ang_func), 109.5, ang_name))
                                    #me[1]["angles"].append(((mipsh, mish, mifsh, ang_func), 109.5))
                            if ib1 < len(bnd_frw):
                                for ib2 in range(ib1+1, len(bnd_frw)):
                                    mif = bnd_frw[ib2]
                                    mefrw = self.topology[mif][0]
                                    mipsh = mip + iatsh + mhat #+ 1
                                    mifsh = mif + iatsh + mhat #+ 1
                                    ang_name = mebkw + str(mip + 1) \
                                               + '-' + me[0] + str(mi + 1) \
                                               + '-' + mefrw + str(mif + 1) #+ ' (Cfrw-Cfrw)'
                                    self.molangles.append(dict(indices=(mipsh, mish, mifsh),
                                                               function=ang_func,
                                                               mean=ang_mean,
                                                               view=ang_name))
                                    me[1]["angles"].append((mipsh, mish, mifsh, ang_mean))
                                    #self.molangles.append(((mipsh, mish, mifsh, ang_func), ang_mean, ang_name))
                                    #me[1]["angles"].append(((mipsh, mish, mifsh, ang_func), ang_mean))

                if withHatoms: iatsh += me[1]['hatoms']

                # *** MARIAM's code for angles amended by Andrey - END ***

            meL = [me[0] for me in self.bonds]
            meS = {me[0] for me in self.bonds}
            print(f"\n{self.__class__.__name__}.getTopology(): List of bonds for SMILES '{self._spc}' = ",
                  *self.bonds, sep='\n')
            print(f"with counts = {[(me, meL.count(me)) for me in meS]}, {len(self.bonds)} in total")

        meL = [me[0] for me in self.topology]
        meS = {me[0] for me in self.topology}
        mhL = [me[1]['hatoms'] for me in self.topology]
        mhS = {me[1]['hatoms'] for me in self.topology}
        print(f"\n{self.__class__.__name__}.getTopology(): List of elements for SMILES '{self._spc}' =",
                *self.topology, sep='\n')
        print(f"with counts = {[(me, meL.count(me)) for me in meS]}, {len(self.topology)} in total")
        print(f"and H-atoms = {[(mh, mhL.count(mh)) for mh in mhS]}, {sum(mhL)} in total")

        #atoms = [(ia+1, self.topology[ia]) for ia in range(len(self.topology))]
        #print(f"\n{self.__class__.__name__}.getTopology(): Final list of atoms for SMILES '{self._spc}' =",
        #      *atoms, sep='\n')
        #sys.exit(0)

        #self.atoms = [ [self.topology[ia][0], self.topology[ia].copy()] for ia in range(len(self.topology))]
        self.molatoms = [ dict( element=self.topology[ia][0],
                                retinue='',
                                type=self.topology[ia][0],
                                charge=self.topology[ia][1]['charge'],
                                geometry=self.topology[ia][1]['geometry'],
                                valency=self.topology[ia][1]['valency'],
                                hatoms=self.topology[ia][1]['hatoms'],
                                bonds=self.topology[ia][1]['bonds'],
                                angles=self.topology[ia][1]['angles']
                                )
                                for ia in range(len(self.topology))]

        # MARIAM's code for the bond list (amended by Andrey) - START
        # ANDREY also added renaming atoms to reflect their bonding environment => atom types

        bondFunc = -1
        top = self.topology
        self.bondsAll = [ [ bond[1], bondFunc, bond[0],
                            (top[bond[1][0]][0], top[bond[1][1]][0]) ] for bond in self.bonds ]
        #print(f"\nRefactored bonds =\n{array(self.bondsAll)}")
        #sys.exit(0)

        idBoneAtoms = list([bond[0][0] for bond in self.bondsAll])
        ibShift = 0
        for ia in range(len(self.molatoms)):
            atom = self.molatoms[ia]
            hbonds = atom['hatoms']
            atomType = atom['element']
            bndEnv = ''
            # AB: figure out the bonding environment for atoms not bonded with hydrogens
            # AB: and amend atom name to reflect that => atom type
            batoms = []
            banums = []
            baindx = -1
            if ia > 0:
                for ib in range(ia):
                    iab = ia-ib-1
                    abonds = [bnd[0] for bnd in self.molatoms[iab]["bonds"]]
                    if ia in abonds:
                        abname = self.topology[iab][0]
                        if abname in batoms:
                            banums[baindx] += 1
                        else:
                            batoms.append(abname)
                            banums.append(1)
                            baindx += 1
            if ia < len(self.topology)-1:
                abonds = [ bnd[0] for bnd in atom["bonds"] ]
                for iab in abonds:
                    abname = self.topology[iab][0]
                    if abname in batoms:
                        banums[baindx] += 1
                    else:
                        batoms.append(abname)
                        banums.append(1)
                        baindx += 1
            for iab in range(len(batoms)):
                bndEnv += '^' + batoms[iab]
                if banums[iab] > 1:
                    bndEnv += str(banums[iab])

            if hbonds > 0:
                # AB: add hydrogen number to the atom name => atom type
                bndEnv += ':H'
                if hbonds > 1:
                    bndEnv += str(hbonds)
                if ia in idBoneAtoms:
                    idBondAtom1 = idBoneAtoms.index(ia) + ibShift
                    idBondAtomN = self.bondsAll[idBondAtom1][0][0]
                    for idh in range(1, hbonds + 1):
                        self.bondsAll.insert(idBondAtom1 + idh,
                                             [(idBondAtomN, idBondAtomN + idh + 1), bondFunc,
                                              1.0, (self.bondsAll[idBondAtom1][-1][0], 'H') ] )
                        ibShift += 1
                    for p in range(idBondAtom1 + hbonds + 1, len(self.bondsAll)):
                        new1 = self.bondsAll[p][0][0] + hbonds
                        new2 = self.bondsAll[p][0][1] + hbonds
                        self.bondsAll[p][0] = (new1, new2)
                # else:
                #     print(f"\n{self.__class__.__name__}.getTopology(): Atom {ia} '{atop[0]}' "
                #           f"is not found among bonded atom pairs - perhaps, it's an ion?.. ")
            # else:
                # AB: figure out the bonding environment for atoms not bonded with hydrogens
                # AB: and amend atom name to reflect that => atom type (moved up - out of 'else')
            atom['retinue'] = bndEnv
            if ':' in bndEnv:
                ibeg = bndEnv.find(':') + 1
                atom['type'] += bndEnv[ibeg:]
            else:
                atom['type'] += bndEnv.replace('^', '')

        print(f"\n{self.__class__.__name__}.getTopology(): Final list of atoms ({len(self.molatoms)}) =",
              *self.molatoms, sep='\n')
        #print(f"\n{self.__class__.__name__}.getTopology(): List of elements for SMILES '{self._spc}' =",
        #        *self.topology, sep='\n')

        #print(f"\n{self.__class__.__name__}.getTopology(): Final list of bonds({len(self.bondsAll)}) = \n{array(self.bondsAll)}")
        #sys.exit(0)

        # MARIAM's code for the bond list (amended by Andrey) - END

        return self.topology
    # end of getTopology()

    def getTetraC(self, xsign=1.0, is_norm=True):
        rvecs = []  # [Vec3(0.0,0.0,0.0)]
        rvecs.append(Vec3( xsign,-1.0,-1.0))  # the 'core' bond looking backwards
        rvecs.append(Vec3(-xsign,-1.0, 1.0))
        rvecs.append(Vec3(-xsign, 1.0,-1.0))
        rvecs.append(Vec3( xsign, 1.0, 1.0))  # the 'core' bond looking forwards
        if is_norm:
            norm = 2.0*sqrt(2.0)
            rvecs[0] /= norm
            rvecs[1] /= norm
            rvecs[2] /= norm
            rvecs[3] /= norm
            #rvecs[4] /= norm
        return rvecs
    # end of getTetraC(self):

    def getTetraT(self, zsign=1.0, xsign=1.0, ysign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        xtetra = 1.0/3.0
        ytetra = sqrt(2.0*xtetra)
        ztetra = sqrt(2.0)*xtetra*zsign
        xtetra *= xsign
        ytetra *= ysign
        rvecs.append(Vec3(-xtetra,     0.0,  ztetra*2.0))  # the 'core' bond looking backwards
        rvecs.append(Vec3(-xtetra,  ytetra, -ztetra))
        rvecs.append(Vec3(-xtetra, -ytetra, -ztetra))
        rvecs.append(Vec3( xsign, 0.0, 0.0))               # the 'core' bond looking forwards
        return rvecs
    # end of getTetraT()

    def getTetraO(self, zsign=1.0, xsign=1.0, ysign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        xtetra = 1.0/3.0
        ytetra = sqrt(2.0*xtetra)
        ztetra = sqrt(2.0)*xtetra*zsign
        xtetra *= xsign
        ytetra *= ysign
        rvecs.append(Vec3(-xtetra,     0.0,  ztetra*2.0))  # the 'core' bond looking backwards
        rvecs.append(Vec3(  xsign,     0.0,         0.0))  # the 'core' bond looking forwards
        rvecs.append(Vec3(-xtetra,  ytetra, -ztetra))
        rvecs.append(Vec3(-xtetra, -ytetra, -ztetra))
        return rvecs
    # end of getTetraI()

    def getTetraI(self, zsign=1.0, xsign=1.0, ysign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        xtetra = 1.0/3.0
        ytetra = sqrt(2.0*xtetra)
        ztetra = sqrt(2.0)*xtetra*zsign
        xtetra *= xsign
        ytetra *= ysign
        rvecs.append(Vec3( -xsign,    0.0,         0.0))  # the 'core' bond looking forwards
        rvecs.append(Vec3( xtetra,    0.0, -ztetra*2.0))  # the 'core' bond looking backwards
        rvecs.append(Vec3( xtetra, ytetra,  ztetra))
        rvecs.append(Vec3( xtetra,-ytetra,  ztetra))
        return rvecs
    # end of getTetraI()

    def getTetraP(self, zsign=1.0, xsign=1.0, ysign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        xpenta = xsign*cos(108.0*Pi/180.0) # 1.0/3.0
        zpenta = zsign*sin(108.0*Pi/180.0)
        xtetra = 1.0/3.0
        ytetra = sqrt(2.0*xtetra)
        ztetra = sqrt(2.0)*xtetra*zsign
        xtetra *= xsign
        ytetra *= ysign
        #rvecs.append(Vec3(-xtetra,     0.0,  ztetra*2.0))  # the 'core' bond looking backwards
        rvecs.append(Vec3( xpenta,     0.0,  zpenta))  # the 'core' bond looking backwards
        rvecs.append(Vec3(  xsign,     0.0,     0.0))  # the 'core' bond looking forwards
        rvecs.append(Vec3(-xtetra,  ytetra, -ztetra))
        rvecs.append(Vec3(-xtetra, -ytetra, -ztetra))
        return rvecs
    # end of getTetraI()

    def getTriplet(self, zsign=1.0, xsign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        Pi2o3 = Pi*2.0/3.0  # 120 degrees
        rvecs.append(Vec3(xsign*cos(Pi2o3), 0.0,  zsign*sin(Pi2o3)))  # the default 'core' bond looking backwards
        rvecs.append(Vec3(xsign*cos(Pi2o3), 0.0, -zsign*sin(Pi2o3)))
        rvecs.append(Vec3(xsign, 0.0, 0.0))  # the default 'core' bond looking forwards
        return rvecs
    # end of getTriplet()

    def getTripletO(self, zsign=1.0, xsign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        Pi2o3 = Pi*2.0/3.0  # 120 degrees
        rvecs.append(Vec3(xsign*cos(Pi2o3), 0.0,  zsign*sin(Pi2o3)))  # the default 'core' bond looking backwards
        rvecs.append(Vec3(xsign, 0.0, 0.0))  # the default 'core' bond looking forwards
        rvecs.append(Vec3(xsign*cos(Pi2o3), 0.0, -zsign*sin(Pi2o3)))
        return rvecs
    # end of getTriplet()

    def getTripletI(self, zsign=1.0, xsign=1.0):
        rvecs = []  # [Vec3(0.0, 0.0, 0.0)]
        Pi2o3 = Pi*2.0/3.0  # 120 degrees
        rvecs.append(Vec3(-xsign, 0.0, 0.0))  # the default 'core' bond looking forwards
        rvecs.append(Vec3(-xsign*cos(Pi2o3), 0.0, -zsign*sin(Pi2o3)))  # the default 'core' bond looking backwards
        rvecs.append(Vec3(-xsign*cos(Pi2o3), 0.0,  zsign*sin(Pi2o3)))
        return rvecs
    # end of getTriplet()

    def idBondPair(self, atype: str = '', btype: str = '', brank: float = 1.0, verbose=False):
        apair = atype + ", " + btype
        if verbose:
            pairs = [pl["atoms"] for pl in self.__ebonds.values()]
            print(f"\n{self.__class__.__name__}.idBondPair(): Seeking bonded atom pair '{apair}' in "
                  f"{pairs}")
        ipair = -1
        for ip in range(len(self.__ebonds)):
            pairs = list(self.__ebonds.values())[ip]["atoms"]
            crank = list(self.__ebonds.values())[ip]["rank"]
            if {atype, btype} == pairs and brank == crank:
                ipair = ip
                break
        if ipair < 0:
            print(f"\n{self.__class__.__name__}.idBondPair(): Atom bond '{apair}' with rank = {brank}, "
                  f" not found in the bonds table - FULL STOP!")
            sys.exit(-10)
        return ipair
    # end of idBondPair()

    def getBondRank(self, ia: int = 0, ib: int = 0):
        if ia > ib:
            ic = ib
            ib = ia
            ia = ic
        bonds = [mb[1] for mb in self.bonds]
        ibond = bonds.index((ia,ib))
        brank = 0
        if ibond > -1:
            brank = self.bonds[ibond][0]
        else:
            print(f"\n{self.__class__.__name__}.getBondRank(): Bonded pair ({ia},{ib}) "
                  f" not found amongst the molecule bonds - FULL STOP!")
            sys.exit(-10)
        return brank
    # end of getBondRank()

    def getBondFeatures(self, ia: int = 0, ja: int = 0, verbose=False):
        typei = self.topology[ia][0]
        typej = self.topology[ja][0]
        brank = self.getBondRank(ia, ja)
        nbond = self.idBondPair(typei, typej, brank)
        bview = list(self.__ebonds.values())[nbond]["view"]
        bdist = list(self.__ebonds.values())[nbond]["dist"]
        if verbose:
            tpair = typei + ", " + typej
            print(f"\n{self.__class__.__name__}.getBondFeatures(): Found forward bonded atom pair "
                  f"'[{typei},{typej}'] ({ia},{ja}) as {bview} with rank = {brank} & dist = {bdist}")
        return typei, typej, brank, bdist
    # end of getBondFeatures()

    def genMolRing(self, ir: int = 0):
        ringmol  = Molecule(ir, aname=self.rings[ir][-1], atype='RING')
        ringvecs = []
        xsign = 1.0
        zsign = 1.0
        #zflip = 1.0
        ibond = 0
        nring = 0

        mi = self.rings[ir][1][0]
        atype = self.topology[mi][0]

        mring = len(self.rings[ir][1])
        isPenta = (mring == 5)
        isAroma = self.topology[mi][1]["isaroma"]
        if isAroma:
            if mring != 6:
                print(f"\n{self.__class__.__name__}.genMolRing(): Atom # {mi} ({nring + 1}) of type '{atype}' "
                      f"defined as a member of a {mring}-membered aromatic ring (not allowed) "
                      f"- FULL STOP!")
                sys.exit(-12)
        #elif mring == 6:
        #    zsign = 1.0
        #    zflip = 1.0
        elif mring < 3 or mring > 6:
            print(f"\n{self.__class__.__name__}.genMolRing(): Atom # {mi} ({nring + 1}) of type '{atype}' "
                  f"found to be a member of a {mring}-membered ring (not allowed) "
                  f"- FULL STOP!")
            sys.exit(-12)
        rvecO = Vec3(0.0, 0.0, 0.0)
        rvecP = Vec3(1.0, 0.0, 0.0)
        #for mi in self.rings[ir][1]:
        for im in range(len(self.rings[ir][1])):
            mi = self.rings[ir][1][im]
            mj = self.rings[ir][1][0]
            if im < len(self.rings[ir][1])-1:
                mj = self.rings[ir][1][im+1]
            me = self.topology[mi]
            atype  = me[0]
            aname  = atype + str(im+1)
            mbonds = 4 #me[1]["geometry"]
            if isAroma:
                mbonds = 3
            #bonds  = me[1]["bonds"]

            ibond += 1
            nring += 1
            arank = 1
            adist = 1.0
            if mj < len(self.topology):
                atype, btype, brank, adist = self.getBondFeatures(mi, mj, verbose=True)
            else:
                print(f"\n{self.__class__.__name__}.genMolRing(): Atom index {mj} > {len(self.topology)-1}) "
                      f"(not member of SMILES topology) - FULL STOP!")

            print(f"\n{self.__class__.__name__}.genMolRing(): Setting coords for atom # {mi} ({nring}), "
                  f"name = {aname}, type = {atype}, ibond = {ibond} rvecO = {rvecO}")

            ringvecs.append(rvecO)  # first, put in the current 'core' atom
            ringmol.addItem(Atom(aname, atype, aindx=nring, arvec=rvecO))

            if mbonds == 4 or not isAroma:  # tetrahedral bonding
                #rvecsT = self.getTetraO(zsign, xsign, zsign)
                rvecsT = self.getTetraO(zsign, xsign)
                print(f"\n{self.__class__.__name__}.genMolRing(): Initial  rvecsT = {rvecsT}")

                if mring == 6 and not isAroma:
                    if (ibond % 2) != 0:
                        rvecsT = self.getTetraO(-1.0,-1.0)
                    else:
                        rvecs0 = rvecsT[2]
                        rvecsT[2] = rvecsT[3]
                        rvecsT[3] = rvecs0

                    if ibond in {1,4}:
                        rvecs0 = rvecsT[0]
                        rvecsT[0] = rvecsT[2]
                        rvecsT[2] = rvecsT[1]
                        rvecsT[1] = rvecs0
                elif isPenta:
                    #TODO:
                    rvecsT = self.getTetraP()
                    # if (im % 2) == 0:
                    #     rvecs0 = rvecsT[2]
                    #     rvecsT[2] = rvecsT[3]
                    #     rvecsT[3] = rvecs0

            elif mbonds == 3:  # in-plane triplet bonding
                rvecsT = self.getTripletO(zsign, xsign)
                if isAroma and ibond == 1:
                    #rvecsT = self.getTripletO(-zsign, -xsign)
                    rvecsT = self.getTripletO(-1.0, -1.0)
                    # if mi == 0:
                    rvecs0 = rvecsT[0]
                    rvecsT[0] = rvecsT[2]
                    rvecsT[2] = rvecsT[1]
                    rvecsT[1] = rvecs0
                    # else:
                    #     rvecs0 = rvecsT[0]
                    #     rvecsT[0] = rvecsT[2]
                    #     rvecsT[2] = rvecsT[1]
                    #     rvecsT[1] = rvecs0
            elif mbonds == 2:  # linear bonding - might be terminal with hydrogens
                rvecsT = [Vec3(-1.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0)]
                #if atype == 'O':  # -O- angle is 'tetrahedral'
                if atype in {'O', 'S'}:  # -O- angle is 'tetrahedral'
                    rvecsT = [Vec3(-1.0/3.0, 0.0, zsign*2.0*sqrt(2.0)/3.0), Vec3(1.0, 0.0, 0.0) ]
                else:
                    print(f"\n{self.__class__.__name__}.genMolRing(): Atom # {mi} ({nring}) of type '{atype}' "
                          f"(not 'O') with 2 'core' bonds is a member of a {mring}-membered ring (not allowed) "
                          f"- FULL STOP!")
                    sys.exit(-12)
            else:
                print(f"\n{self.__class__.__name__}.genMolRing(): Atom # {mi} ({nring}) of type '{atype} "
                      f"found to be a member of a {mring}-membered ring has less than 2 'core' bonds (not allowed) "
                      f"- FULL STOP!")
                sys.exit(-12)

            print(f"\n{self.__class__.__name__}.genMolRing(): Intermediate  rvecsT = {rvecsT}")

            rvecB = rvecsT[0]

            if im > 0:
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for iv in range(len(rvecsT)):
                    vec1 = rvecsT[iv] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[iv] = Vec3(vec2[0], vec2[1], vec2[2])

            if isAroma:
                if rvecsT[1][0] == -1.0:
                    rvecsT[1][2] *= -1.0
                    rvecsT[2][2] *= -1.0
            elif mring == 6:
                if ibond in {3,6}:
                    rvecsT[1][2] *= -1.0
                    rvecsT[2][2] *= -1.0
                    rvecsT[3][2] *= -1.0
                    rvecs0 = rvecsT[1]
                    rvecsT[1] = rvecsT[2]
                    rvecsT[2] = rvecs0
            elif isPenta:
                #TODO:
                # rvecs0 = ???
                pass

            print(f"\n{self.__class__.__name__}.genMolRing(): Final rvecsT = {rvecsT}")

            ih = 0
            rvec0 = rvecO
            for ib in range(mbonds-1):  # fill in all the bond vectors, including 'stubs' for H-atoms
                irc = ib+1
                if irc < 2:  # the first bond vector always points at the position of the next 'core' atom
                    rvecO = rvecsT[irc] * adist + rvecO
                    rvecP = rvecsT[irc]
                else:  # if ib < hatoms:  # all the bond vectors except the first are 'stubs' for H-toms or branches
                    ih += 1
                    ringvecs.append(rvecsT[irc] + rvec0)
                    ringmol.addItem(Atom('H'+str(im+1)+str(ih), 'H', aindx=nring+ih, arvec=ringvecs[-1]))

        # -> for mi in self.rings[ir][1]:

        print(f"\n# {self._mol} GRO coords for ring {ir+1}: {self.rings[ir][-1]}")
        print(f"{len(ringvecs)}")
        resid = str(ir+1)
        resnm = 'RING'
        gbox = Vec3(5.0,5.0,5.0)
        for ia in range(len(ringmol.items)):
            aname = ringmol.items[ia].getName()
            rvec  = ringmol.items[ia].getRvec()*0.1 + gbox*0.5
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
            print(line)
        print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        return ringvecs
    # end of genMolRing()

    # Generate a generic in-plane 6 membered ring
    def genRingC6P(self, ir: int = 0):
        ringmol  = Molecule(ir, aname=self.rings[ir][-1], atype='ARNG')
        ringvecs = []

        atype = 'C'
        btype = 'C'
        brank = 1
        bdist = 1.0
        hdist = 1.0
        mbond = 3
        mring = 6
        rvecO = Vec3(0.0, 0.0, 0.0)
        rvecP = Vec3(1.0, 0.0, 0.0)
        for im in range(len(self.rings[ir][1])):
            aname  = atype + str(im+1)

            print(f"\n{self.__class__.__name__}.genRingC6P(): Setting coords for on-ring atom # {im}, "
                  f"name = {aname}, type = {atype}, ibond = {im+1}, rvecO = {rvecO}")

            ringvecs.append(rvecO)  # first, put in the current 'core' atom
            ringmol.addItem(Atom(aname, atype, aindx=im, arvec=rvecO))

            rvecsT = self.getTripletO()

            # print(f"\n{self.__class__.__name__}.genRingC6P(): Initial  rvecsT = {rvecsT}")

            if im == 0:
                rvecsT = self.getTripletO(-1.0, -1.0)
                rvecs0 = rvecsT[0]
                rvecsT[0] = rvecsT[2]
                rvecsT[2] = rvecsT[1]
                rvecsT[1] = rvecs0

            # print(f"\n{self.__class__.__name__}.genRingC6P(): Intermediate  rvecsT = {rvecsT}")

            rvecB = rvecsT[0]

            if im > 0:
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for iv in range(len(rvecsT)):
                    vec1 = rvecsT[iv] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[iv] = Vec3(vec2[0], vec2[1], vec2[2])

            if rvecsT[1][0] == -1.0:
                rvecsT[1][2] *= -1.0
                rvecsT[2][2] *= -1.0

            print(f"\n{self.__class__.__name__}.genRingC6P(): Final rvecsT = {rvecsT}")

            ih = 0
            rvec0 = rvecO
            for ib in range(mbond-1):  # fill in all the bond vectors, including 'stubs' for H-atoms
                irc = ib+1
                if irc < 2:  # the first bond vector always points at the position of the next 'core' atom
                    rvecO = rvecsT[irc] * bdist + rvecO
                    rvecP = rvecsT[irc]
                # skip H-atom stubs - to be populated later on
                # else:  # if ib < hatoms:  # all the bond vectors except the first are 'stubs' for H-toms or branches
                #     ih += 1
                #     ringvecs.append(rvecsT[irc] * hdist + rvec0)
                #     ringmol.addItem(Atom('H'+str(im+1)+str(ih), 'H', aindx=im+ih, arvec=ringvecs[-1]))
        # -> for mi in self.rings[ir][1]:

        print(f"\n# {self._mol} GRO coords for C6 (generic planar) ring {ir+1}: {self.rings[ir][-1]}")
        print(f"{len(ringvecs)}")
        resid = str(ir+1)
        resnm = 'ARNG'
        gbox = Vec3(5.0,5.0,5.0)
        for ia in range(len(ringmol.items)):
            aname = ringmol.items[ia].getName()
            rvec  = ringmol.items[ia].getRvec()*0.1 + gbox*0.5
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
            print(line)
        print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        return ringvecs
    # end of genRingC6P()

    def genRingC6A(self, ir: int = 0):
        ringmol  = Molecule(ir, aname=self.rings[ir][-1], atype='ARNG')
        ringvecs = []

        atype = 'C'
        btype = 'C'
        brank = 1
        bdist = 1.54
        mbond = 3
        mring = 6
        rvecO = Vec3(0.0, 0.0, 0.0)
        rvecP = Vec3(1.0, 0.0, 0.0)
        for im in range(len(self.rings[ir][1])):
            aname  = atype + str(im+1)

            print(f"\n{self.__class__.__name__}.genRingC6A(): Setting coords for atom # {im}, "
                  f"name = {aname}, type = {atype}, ibond = {im+1}, rvecO = {rvecO}")

            ringvecs.append(rvecO)  # first, put in the current 'core' atom
            ringmol.addItem(Atom(aname, atype, aindx=im, arvec=rvecO))

            rvecsT = self.getTripletO()

            # print(f"\n{self.__class__.__name__}.genRingC6A(): Initial  rvecsT = {rvecsT}")

            if im == 0:
                rvecsT = self.getTripletO(-1.0, -1.0)
                rvecs0 = rvecsT[0]
                rvecsT[0] = rvecsT[2]
                rvecsT[2] = rvecsT[1]
                rvecsT[1] = rvecs0

            # print(f"\n{self.__class__.__name__}.genRingC6A(): Intermediate  rvecsT = {rvecsT}")

            rvecB = rvecsT[0]

            if im > 0:
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for iv in range(len(rvecsT)):
                    vec1 = rvecsT[iv] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[iv] = Vec3(vec2[0], vec2[1], vec2[2])

            if rvecsT[1][0] == -1.0:
                rvecsT[1][2] *= -1.0
                rvecsT[2][2] *= -1.0

            print(f"\n{self.__class__.__name__}.genRingC6A(): Final rvecsT = {rvecsT}")

            ih = 0
            rvec0 = rvecO
            for ib in range(mbond-1):  # fill in all the bond vectors, including 'stubs' for H-atoms
                irc = ib+1
                if irc < 2:  # the first bond vector always points at the position of the next 'core' atom
                    rvecO = rvecsT[irc] * bdist + rvecO
                    rvecP = rvecsT[irc]
                else:  # if ib < hatoms:  # all the bond vectors except the first are 'stubs' for H-toms or branches
                    ih += 1
                    ringvecs.append(rvecsT[irc] + rvec0)
                    ringmol.addItem(Atom('H'+str(im+1)+str(ih), 'H', aindx=im+ih, arvec=ringvecs[-1]))

        # -> for mi in self.rings[ir][1]:

        print(f"\n# {self._mol} GRO coords for C6 'aroma' ring {ir+1}: {self.rings[ir][-1]}")
        print(f"{len(ringvecs)}")
        resid = str(ir+1)
        resnm = 'ARNG'
        gbox = Vec3(5.0,5.0,5.0)
        for ia in range(len(ringmol.items)):
            aname = ringmol.items[ia].getName()
            rvec  = ringmol.items[ia].getRvec()*0.1 + gbox*0.5
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
            print(line)
        print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        return ringvecs
    # end of genRingC6A()

    def genRingC6B(self, ir: int = 0):
        ringmol  = Molecule(ir, aname=self.rings[ir][-1], atype='BRNG')
        ringvecs = []

        atype = 'C'
        btype = 'C'
        brank = 1
        bdist = 1.54
        mbond = 4
        mring = 6
        rvecO = Vec3(0.0, 0.0, 0.0)
        rvecP = Vec3(1.0, 0.0, 0.0)
        for im in range(len(self.rings[ir][1])):
            aname  = atype + str(im+1)

            print(f"\n{self.__class__.__name__}.genRingC6B(): Setting coords for atom # {im}, "
                  f"name = {aname}, type = {atype}, ibond = {im+1}, rvecO = {rvecO}")

            ringvecs.append(rvecO)  # first, put in the current 'core' atom
            ringmol.addItem(Atom(aname, atype, aindx=im, arvec=rvecO))

            rvecsT = self.getTetraO()

            # print(f"\n{self.__class__.__name__}.genRingC6B(): Initial  rvecsT = {rvecsT}")

            # if im in {0,2}:
            #     rvecsT = self.getTetraO(-1.0,-1.0)

            if im == 0:
                rvecsT = self.getTetraO(-1.0,-1.0)
                rvecs0 = rvecsT[0]
                rvecsT[0] = rvecsT[2]
                rvecsT[2] = rvecsT[1]
                rvecsT[1] = rvecs0
            elif im == 1:  # in {1,2}:
                rvecs0 = rvecsT[2]
                rvecsT[2] = rvecsT[3]
                rvecsT[3] = rvecs0
            elif im == 2:
                rvecsT = self.getTetraO(-1.0,-1.0)
                rvecs0 = rvecsT[2]
                rvecsT[2] = rvecsT[3]
                rvecsT[3] = rvecs0
            elif im == 3:
                rvecsT = self.getTetraO(-1.0,1.0)
                rvecs0 = rvecsT[1]
                rvecsT[1] = rvecsT[2]
                rvecsT[2] = rvecs0
            elif im == 4:
                rvecsT = self.getTetraO(1.0,-1.0)
                rvecs0 = rvecsT[0]
                rvecsT[0] = rvecsT[3]
                rvecsT[3] = rvecsT[2]
                rvecsT[2] = rvecs0
            elif im == 5:
                rvecs0 = rvecsT[0]
                rvecsT[0] = rvecsT[1]
                rvecsT[1] = rvecsT[3]
                rvecsT[3] = rvecsT[2]
                rvecsT[2] = rvecs0

            # print(f"\n{self.__class__.__name__}.genRingC6B(): Intermediate  rvecsT = {rvecsT}")

            rvecB = rvecsT[0]

            if im > 0:
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for iv in range(len(rvecsT)):
                    vec1 = rvecsT[iv] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[iv] = Vec3(vec2[0], vec2[1], vec2[2])

                rvecs0 = rvecsT[2]
                rvecsT[2] = rvecsT[3]
                rvecsT[3] = rvecs0

            print(f"\n{self.__class__.__name__}.genRingC6B(): Final rvecsT = {rvecsT}")

            ih = 0
            rvec0 = rvecO
            for ib in range(mbond-1):  # fill in all the bond vectors, including 'stubs' for H-atoms
                irc = ib+1
                if irc < 2:  # the first bond vector always points at the position of the next 'core' atom
                    rvecO = rvecsT[irc] * bdist + rvecO
                    rvecP = rvecsT[irc]
                else:  # if ib < hatoms:  # all the bond vectors except the first are 'stubs' for H-toms or branches
                    ih += 1
                    ringvecs.append(rvecsT[irc] + rvec0)
                    ringmol.addItem(Atom('H'+str(im+1)+str(ih), 'H', aindx=im+ih, arvec=ringvecs[-1]))

        # -> for mi in self.rings[ir][1]:

        print(f"\n# {self._mol} GRO coords for C6 'boat' ring {ir+1}: {self.rings[ir][-1]}")
        print(f"{len(ringvecs)}")
        resid = str(ir+1)
        resnm = 'BRNG'
        gbox = Vec3(5.0,5.0,5.0)
        for ia in range(len(ringmol.items)):
            aname = ringmol.items[ia].getName()
            rvec  = ringmol.items[ia].getRvec()*0.1 + gbox*0.5
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
            print(line)
        print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        return ringvecs
    # end of genRingC6B()

    def genRingC6C(self, ir: int = 0):
        ringmol  = Molecule(ir, aname=self.rings[ir][-1], atype='CRNG')
        ringvecs = []

        atype = 'C'
        btype = 'C'
        brank = 1
        bdist = 1.54
        mbond = 4
        mring = 6
        rvecO = Vec3(0.0, 0.0, 0.0)
        rvecP = Vec3(1.0, 0.0, 0.0)
        for im in range(len(self.rings[ir][1])):
            aname  = atype + str(im+1)

            print(f"\n{self.__class__.__name__}.genRingC6C(): Setting coords for atom # {im}, "
                  f"name = {aname}, type = {atype}, ibond = {im+1}, rvecO = {rvecO}")

            ringvecs.append(rvecO)  # first, put in the current 'core' atom
            ringmol.addItem(Atom(aname, atype, aindx=im, arvec=rvecO))

            rvecsT = self.getTetraO()

            # print(f"\n{self.__class__.__name__}.genRingC6C(): Initial  rvecsT = {rvecsT}")

            if (im % 2) == 0:
                rvecsT = self.getTetraO(-1.0,-1.0)
            else:
                rvecs0 = rvecsT[2]
                rvecsT[2] = rvecsT[3]
                rvecsT[3] = rvecs0

            if im in {0,3}:  # ibond in {1,4}:
                rvecs0 = rvecsT[0]
                rvecsT[0] = rvecsT[2]
                rvecsT[2] = rvecsT[1]
                rvecsT[1] = rvecs0

            # print(f"\n{self.__class__.__name__}.genRingC6C(): Intermediate  rvecsT = {rvecsT}")

            rvecB = rvecsT[0]

            if im > 0:
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for iv in range(len(rvecsT)):
                    vec1 = rvecsT[iv] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[iv] = Vec3(vec2[0], vec2[1], vec2[2])

            if im in {2,5}:  # ibond in {3,6}:
                rvecsT[1][2] *= -1.0
                rvecsT[2][2] *= -1.0
                rvecsT[3][2] *= -1.0
                rvecs0 = rvecsT[1]
                rvecsT[1] = rvecsT[2]
                rvecsT[2] = rvecs0

            if im > 0:
                rvecs0 = rvecsT[2]
                rvecsT[2] = rvecsT[3]
                rvecsT[3] = rvecs0

            print(f"\n{self.__class__.__name__}.genRingC6C(): Final rvecsT = {rvecsT}")

            ih = 0
            rvec0 = rvecO
            for ib in range(mbond-1):  # fill in all the bond vectors, including 'stubs' for H-atoms
                irc = ib+1
                if irc < 2:  # the first bond vector always points at the position of the next 'core' atom
                    rvecO = rvecsT[irc] * bdist + rvecO
                    rvecP = rvecsT[irc]
                else:  # if ib < hatoms:  # all the bond vectors except the first are 'stubs' for H-toms or branches
                    ih += 1
                    ringvecs.append(rvecsT[irc] + rvec0)
                    ringmol.addItem(Atom('H'+str(im+1)+str(ih), 'H', aindx=im+ih, arvec=ringvecs[-1]))

        # -> for mi in self.rings[ir][1]:

        print(f"\n# {self._mol} GRO coords for C6 'chair' ring {ir+1}: {self.rings[ir][-1]}")
        print(f"{len(ringvecs)}")
        resid = str(ir+1)
        resnm = 'CRNG'
        gbox = Vec3(5.0,5.0,5.0)
        for ia in range(len(ringmol.items)):
            aname = ringmol.items[ia].getName()
            rvec  = ringmol.items[ia].getRvec()*0.1 + gbox*0.5
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
            print(line)
        print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        return ringvecs
    # end of genRingC6C()

    def genRingC5P(self, ir: int = 0):
        ringmol  = Molecule(ir, aname=self.rings[ir][-1], atype='PENT')
        ringvecs = []

        atype = 'C'
        btype = 'C'
        brank = 1
        bdist = 1.54

        mbond = 4
        mring = 5
        rvecO = Vec3(0.0, 0.0, 0.0)
        rvecP = Vec3(1.0, 0.0, 0.0)
        for im in range(len(self.rings[ir][1])):
            aname  = atype + str(im+1)

            print(f"\n{self.__class__.__name__}.genRingC5P(): Setting coords for atom # {im}, "
                  f"name = {aname}, type = {atype}, ibond = {im+1}, rvecO = {rvecO}")

            ringvecs.append(rvecO)  # first, put in the current 'core' atom
            ringmol.addItem(Atom(aname, atype, aindx=im, arvec=rvecO))

            rvecsT = self.getTetraP()

            #print(f"\n{self.__class__.__name__}.genRingC5P(): Initial  rvecsT = {rvecsT}")

            rvecB = rvecsT[0]

            # if (im % 2) == 0:
            #     rvecs0 = rvecsT[2]
            #     rvecsT[2] = rvecsT[3]
            #     rvecsT[3] = rvecs0

            if im > 0:
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for iv in range(len(rvecsT)):
                    vec1 = rvecsT[iv] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[iv] = Vec3(vec2[0], vec2[1], vec2[2])

            print(f"\n{self.__class__.__name__}.genRingC5P(): Final rvecsT = {rvecsT}")

            ih = 0
            rvec0 = rvecO
            for ib in range(mbond-1):  # fill in all the bond vectors, including 'stubs' for H-atoms
                irc = ib+1
                if irc < 2:  # the first bond vector always points at the position of the next 'core' atom
                    rvecO = rvecsT[irc] * bdist + rvecO
                    rvecP = rvecsT[irc]
                else:  # if ib < hatoms:  # all the bond vectors except the first are 'stubs' for H-toms or branches
                    ih += 1
                    ringvecs.append(rvecsT[irc] + rvec0)
                    ringmol.addItem(Atom('H'+str(im+1)+str(ih), 'H', aindx=im+ih, arvec=ringvecs[-1]))

        # -> for mi in self.rings[ir][1]:

        print(f"\n# {self._mol} GRO coords for C5 'penta' ring {ir+1}: {self.rings[ir][-1]}")
        print(f"{len(ringvecs)}")
        resid = str(ir+1)
        resnm = 'PRNG'
        gbox = Vec3(5.0,5.0,5.0)
        for ia in range(len(ringmol.items)):
            aname = ringmol.items[ia].getName()
            rvec  = ringmol.items[ia].getRvec()*0.1 + gbox*0.5
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
            print(line)
        print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        return ringvecs
    # end of genRingC5P()

    def genBranch(self, ioff: int = 0, ib: int = 0, ie: int = 0, rvecO: Vec3 = None, rvecP: Vec3 = None,
                  branches = None, dbkinks = [], withHatoms = False, verbose = False, zflip = -1.0):  # do nothing by default!
        #AB: this is the latest variant of the method, pre-generating each ring prior aligning it - more robust but still may fail!
        molrings = []
        withKinks = (len(dbkinks) > 0)
        ioffset = ioff
        natoms  = len(self.molrvecs)
        #ralign = Vec3(-1.0, 0.0, 0.0)
        xsign = 1.0
        zsign = -zflip  # 1.0
        #zflip =-1.0
        adist = 1.0
        pring = -1
        iring = -1
        ibond = 0
        prank = 0
        pdatm = ''
        isAlter = False

        ipu = -1
        iru = -1
        mi = ib
        while mi < ie:
            mip = mi + 1
            mio = mip + ioffset

            me = self.topology[mi]
            element = me[0]
            valency = int(abs(me[1]["valency"]))
            hatoms  = me[1]["hatoms"]
            mbonds  = me[1]["geometry"]
            cbonds  = me[1]["cbonds"]
            bonds   = me[1]["bonds"]
            nbonds  = len(bonds)
            rings   = me[1]["rings"]
            mring   = 0
            isAroma = me[1]["isaroma"]
            isAlign = False
            #ralign = Vec3(-1.0, 0.0, 0.0)

            runits  = me[1]["runits"]
            if len(runits) > 0:
                ipu    = iru
                iru    = runits[0]-1
                #isAlter = ( ipu != iru )
                crunit = self.runits[iru][1]
                nrunit = len(crunit)
                mreps  = self.runits[iru][-2]
                nreps  = self.runits[iru][-1]+1
                if mi == crunit[-1] and nreps < mreps:   # this is the last atom in a repeating unit
                    mip = crunit[0]
                    ioffset += nrunit
                    self.runits[iru][-1] += 1
                    #if iru+1 == len(runits) and hatoms > 0:
                    if mi == len(self.atoms)-1 and hatoms > 0:
                        hatoms -= 1
                        cbonds += 1
                    for ibr in range(len(branches)):
                        br = abs(branches[ibr][0])
                        if br in crunit:
                            branches[ibr][0] = br

            natoms += 1
            atype = element
            aname = element + str(mio)

            if len(rings) > 0:
                isAlter = False
                ic = 1
                if iring != rings[-1]:
                    pring = iring
                    iring = rings[0]
                    mring = len(self.rings[iring][1])

                    #zsign = 1.0
                    #zflip = 1.0
                    #zflip *= -1.0

                    orings = [mr[0] for mr in molrings]
                    # TODO: ???
                    if iring in orings:  # getting back onto a previously open ring
                        ip = molrings[pring][1]
                        ir = molrings[iring][1]
                        ia = self.rings[iring][1][ir]
                        print(f"\n{self.__class__.__name__}.genBranch(): Looking at back-on-ring atom # {ia} "
                              f"({ip} / {ir} on rings {pring} / {iring}) : isAroma = {self.topology[ia][1]['isaroma']}")
                        # isAlign = True
                        # if iring > 0:  #pring:
                        #    lring = len(self.rings[iring][1])  # length of the current ring set
                        #    kring = int(len(molrings[iring][2])/lring)  # number of atoms per ring member (group)
                        #    crprv = molrings[iring][1] #-1
                        #    rvecP = molrings[iring][2][crprv*kring] - molrings[iring][2][(crprv-1)*kring]
                        #    rvecP /= rvecP.norm()
                        # if iring > 0:  #pring:
                        #    lring = len(self.rings[pring][1])  # length of the current ring set
                        #    kring = int(len(molrings[pring][2])/lring)  # number of atoms per ring member (group)
                        #    crprv = molrings[pring][1] #-1
                        #    rvecP = molrings[pring][2][crprv*kring] - molrings[pring][2][(crprv-1)*kring]
                        #    rvecP /= rvecP.norm()
                        pass
                    else:
                        ic1 = 0
                        if pring > -1:
                            molrings[pring][1] += 1
                        if isAroma:
                            allAroma = True
                            for ir in range(len(self.rings[iring][1])):
                                ia = self.rings[iring][1][ir]
                                allAroma = allAroma and self.topology[ia][1]['isaroma']
                                print(f"\n{self.__class__.__name__}.genBranch(): Looking at atom # {ia} "
                                      f"({ir} on ring {iring}) : isAroma = {self.topology[ia][1]['isaroma']} / {allAroma}")
                            if not allAroma:
                                print(f"\n{self.__class__.__name__}.genBranch(): Not all atoms in ring # {iring} "
                                      f"{self.rings[iring]} are defined as 'aromatic' (not allowed) "
                                      f"- FULL STOP!")
                                sys.exit(-12)
                            elif mring != 6:
                                print(f"\n{self.__class__.__name__}.genBranch(): Atom # {mi} ({natoms}) defined as "
                                      f"a member of a {mring}-membered aromatic ring (not allowed) "
                                      f"- FULL STOP!")
                                sys.exit(-12)
                            #zflip *= -1.0
                            #ringvecs = self.genRingC6A(iring)  # generate out-of-plane C6 ring of 'chair' type
                            molrings.append([iring, ic1, self.genRingC6A(iring)])  # generate planar C6 ring of 'aromatic' type
                        elif mring == 6:
                            #zsign = 1.0
                            #zflip = 1.0
                            #TODO:
                            # if what condition?:  self.genRingC6B(iring)  # generate out-of-plane C6 ring of 'boat' type
                            mpring = self.rings[pring][1]
                            if len(mpring) < 6 or self.topology[mpring[0]][1]['isaroma']:
                                # the adjacent ring is planar
                                #ringvecs = self.genRingC6B(iring)  # generate out-of-plane C6 ring of 'boat' type
                                molrings.append([iring, ic1, self.genRingC6B(iring)])  # generate C6 ring of 'boat' type
                                pass
                            else:
                                #ringvecs = self.genRingC6C(iring)  # generate out-of-plane C6 ring of 'chair' type
                                molrings.append([iring, ic1, self.genRingC6C(iring)])  # generate C6 ring of 'chair' type
                        elif mring == 5:
                            #zsign = 1.0
                            #zflip = 1.0
                            #ringvecs = self.genRingC5P(iring)  # generate planar C5 ring of 'pentagon' type
                            molrings.append([iring, ic1, self.genRingC5P(iring)])  # generate planar C6 ring of 'aromatic' type
                        # elif mring < 3 or mring > 6:
                        #     print(f"\n{self.__class__.__name__}.genBranch(): Atom # {mi} ({natoms}) found to be "
                        #           f"a member of a {mring}-membered ring (not allowed) "
                        #           f"- FULL STOP!")
                        #     sys.exit(-12)
                        else:  # currently, only 6- or 5- membered rings are supported
                            #ringvecs = self.genMolRing(iring)
                            print(f"\n{self.__class__.__name__}.genBranch(): Atom # {mi} ({natoms}) found to be "
                                  f"a member of a {mring}-membered ring (not supported) "
                                  f"- FULL STOP!")
                            sys.exit(-12)

                        #mring = len(self.rings[iring][1])  # length of the current ring vector set
                        #nring = int(len(molrings[iring][2]) / mring)  # number of atoms per ring member (group)
                        #cring = molrings[iring][1]  # index of 'core' atom in focus on the current ring
                        #catom = cring * nring  # index of 'core' atom vector in the ring vector set
                        #ralign = molrings[iring][2][1] - molrings[iring][2][0]

                        #if pring < 0:
                        isAlign = True
                        ibond = 0
                    # -> if iring != rings[0]:
                    #elif not isAroma and ibond == 1:
                    #    zflip = -1.0
                    #else:
                        #zsign = 1.0
                        #xsign = 1.0
                        #zflip = 1.0

                #isAlign = True
                mring = len(self.rings[iring][1])           # length of the current ring set
                nring = int(len(molrings[iring][2])/mring)  # number of atoms per ring member (group)
                cring = molrings[iring][1]                  # index of 'core' atom in focus on the current ring
                catom = cring*nring                         # index of 'core' atom vector in the ring vector set
                #ralign = molrings[iring][2][catom+1] - molrings[iring][2][catom]
                molrings[iring][1] = cring + 1              # index of 'core' atom to get in focus next (or bond)

                ibond += 1
                if mip < ie:
                    atype, btype, brank, adist = self.getBondFeatures(mi, mip, verbose=True)
                    if brank == 2:
                        pdatm = element
                    prank = brank

                print(f"\n{self.__class__.__name__}.genBranch(): Setting coords for on-ring atom # {natoms} "
                      f"[{mi}; {iring}, {cring}] : name = {aname}, type = {atype}, ibond = {ibond} rvecO = {rvecO}")

                self.molrvecs.append(rvecO)  # first, put in the current 'core' atom
                self.molecule.addItem(Atom(aname, atype, aindx=natoms, arvec=rvecO))

                rvecsT = []
                if cring == 0:
                    #rvecsT.append(molrings[iring][2][catom+1] - molrings[iring][2][catom])
                    if mi==0 or iring > 0:  #pring:
                        ralign = molrings[iring][2][(mring-1)*nring] - molrings[iring][2][catom]
                        rvecsT.append(ralign/ralign.norm())
                    for ib in range(nring):
                        #rvecsT.append(molrings[iring][2][catom+ib+1] - molrings[iring][2][catom])
                        ralign = molrings[iring][2][catom+ib+1] - molrings[iring][2][catom]
                        rvecsT.append(ralign/ralign.norm())
                elif cring == mring-1:
                    #rvecsT.append(molrings[iring][2][catom] - molrings[iring][2][catom-nring])
                    ralign = molrings[iring][2][catom] - molrings[iring][2][catom-nring]
                    rvecsT.append(ralign/ralign.norm())
                    for ib in range(nring-1):
                        #rvecsT.append(molrings[iring][2][catom+ib+1] - molrings[iring][2][catom])
                        ralign = molrings[iring][2][catom+ib+1] - molrings[iring][2][catom]
                        rvecsT.append(ralign/ralign.norm())
                    ralign = molrings[iring][2][0] - molrings[iring][2][catom]
                    rvecsT.append(ralign/ralign.norm())
                else:
                    #rvecsT.append(molrings[iring][2][catom] - molrings[iring][2][catom-nring])
                    ralign = molrings[iring][2][catom] - molrings[iring][2][catom-nring]
                    rvecsT.append(ralign/ralign.norm())
                    for ib in range(nring):
                        #rvecsT.append(molrings[iring][2][catom+ib+1] - molrings[iring][2][catom])
                        ralign = molrings[iring][2][catom+ib+1] - molrings[iring][2][catom]
                        rvecsT.append(ralign/ralign.norm())
                #rvecsT.append(molrings[iring][2][catom+nring] - molrings[iring][2][catom])

            #TODO:
            # elif iring > -1:  # getting off a previously closed ring
            else:  # treatment of off-ring atoms
                ic = 0
                mring = 0
                iring = -1
                ibond = 0

                if ipu != iru:
                    if ipu > -1:
                        zflip = 1.0
                else:
                    zflip = -1.0

                if mip < ie:
                    #atype, btype, brank, adist = self.getBondFeatures(mi, mip, verbose=True)
                    if mip < mi:
                        print(f"Looking at bond between atoms {mip-1} & {mip} ({mi}) ...")
                        atype, btype, brank, adist = self.getBondFeatures(mip-1, mip, verbose=True)
                    else:
                        print(f"Looking at bond between atoms {mi} & {mip} ...")
                        atype, btype, brank, adist = self.getBondFeatures(mi, mip, verbose=True)
                    if withKinks:
                        if prank == 2 and pdatm in dbkinks and element in dbkinks:  # make a 'kink' around a double bond
                            zsign *= zflip
                    if brank == 2:
                        pdatm = element
                    prank = brank

                if mi > 0 and not isAlter:
                    isAlter = (len(self.topology[mi-1][1]["branch"]) > 0)

                print(f"\n{self.__class__.__name__}.genBranch(): Setting coords for off-ring atom # {natoms} "
                      f"[mi] : name = {aname}, type = {atype}, ibond = {ibond} rvecO = {rvecO}")

                self.molrvecs.append(rvecO)  # first, put in the current 'core' atom
                self.molecule.addItem(Atom(aname, atype, aindx=natoms, arvec=rvecO))

                if mbonds == 4:  # tetrahedral bonding
                    rvecsT = self.getTetraT(zsign, xsign, zsign)
                    #rvecsT = self.getTetraT(zsign)
                    # xtetra = 1.0 / 3.0
                    # ytetra = sqrt(2.0 * xtetra)
                    # ztetra = sqrt(2.0) * xtetra * zsign
                    # rvecs.append(Vec3(-xtetra, 0.0, ztetra * 2.0))  # the 'core' bond looking backwards
                    # rvecs.append(Vec3(-xtetra, ytetra, -ztetra))
                    # rvecs.append(Vec3(-xtetra, -ytetra, -ztetra))
                    # rvecs.append(Vec3(1.0, 0.0, 0.0))  # the 'core' bond looking forwards
                elif mbonds == 3:  # in-plane triplet bonding
                    rvecsT = self.getTriplet(zsign, xsign)
                    # Pi2o3 = Pi * 2.0 / 3.0  # 120 degrees
                    # rvecs.append(Vec3(cos(Pi2o3), 0.0, zsign * sin(Pi2o3)))  # the default 'core' bond looking backwards
                    # rvecs.append(Vec3(cos(Pi2o3), 0.0, -zsign * sin(Pi2o3)))
                    # rvecs.append(Vec3(1.0, 0.0, 0.0))  # the default 'core' bond looking forwards
                elif mbonds == 2:  # linear bonding - might be terminal with hydrogens
                    rvecsT = [Vec3(-1.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0)]
                    #if atype == 'O':  # -O- bonds are 'tetrahedral'
                    if atype in {'O', 'S'}:  # -O- angle is 'tetrahedral'
                        rvecsT = [Vec3(-1.0/3.0, 0.0, zsign*2.0*sqrt(2.0)/3.0), Vec3(1.0, 0.0, 0.0) ]
                elif mbonds == 1:  # terminal bond without hydrogens
                    rvecsT = [Vec3(-1.0, 0.0, 0.0)]
                else:  # no bonds for this atom - ion?
                    pass
            # -> if len(rings) > 0: ... else:  # treatment of off-ring atoms

            rvecB = rvecsT[0]  # the current 'core' bond looking backwards

            print(f"\n{self.__class__.__name__}.genBranch(): Initial  rvecsT = {rvecsT}")

            if mi > 0:
                #if isAlign and abs(rvecP[0]-1.0) > TINY:
                if isAlign and (rvecP + rvecB).norm() > TINY:
                    if abs(rvecB[0])-1.0 > TINY:
                        print(f"\n{self.__class__.__name__}.genBranch(): Target rvecB = {rvecB} is not X-aligned! "
                              f"- FULL STOP!")
                        sys.exit(-10)
                    avecB = rvecP         # the vector to be aligned (target) = the current backward 'core' bond
                    avecP = rvecB*(-1.0)  # the alignment vector (director) = the previous forward 'core' bond
                    rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                    vec1 = rvecP
                    vec2 = dot(rotM, vec1)
                    #print(f"\n{self.__class__.__name__}.genBranch(): Initial rvecP: {vec1} -> {rvecP} "
                    #      f"(X-aligned?) ...")
                    rvecP = Vec3(vec2[0], vec2[1], vec2[2])
                    if abs(rvecP[0])-1.0 > TINY:
                        print(f"\n{self.__class__.__name__}.genBranch(): Adjusted rvecP = {rvecP} is not X-aligned! "
                              f"- FULL STOP!")
                        sys.exit(-10)
                    print(f"\n{self.__class__.__name__}.genBranch(): Adjusting rvecP: {vec1} -> {rvecP} "
                          f"(X-aligned?) ...")
                    vorg = self.molrvecs[-1]
                    for ia in range(len(self.molrvecs)-1):
                        vec1 = self.molrvecs[ia] - vorg
                        vec2 = dot(rotM, vec1)
                        vec1 = Vec3(vec2[0], vec2[1], vec2[2]) + vorg
                        self.molrvecs[ia] = vec1
                        self.molecule[ia].setRvec(vec1)

                    if iring > pring:
                        ica = []
                        irp = pring #iring-1  # len(molrings)-2
                        vorg = molrings[irp][2][0]
                        for ia in range(len(molrings[irp][2])):
                            vec1 = molrings[irp][2][ia] - vorg
                            vec2 = dot(rotM, vec1)
                            vec1 = Vec3(vec2[0], vec2[1], vec2[2]) + vorg
                            molrings[irp][2][ia] = vec1

                        # if not isAroma:
                        #     for ia in range(len(self.rings[irp][1])):
                        #         for ib in range(len(self.rings[iring][1])):
                        #             if self.rings[iring][1][ib] == self.rings[irp][1][ia]:
                        #                 ica.append((self.rings[iring][1][ib], ia, ib))
                        #     if len(ica) > 0:
                        #         icp = molrings[irp][1]
                        #         icr = molrings[iring][1]
                        #         iap = [ iac[1] for iac in ica ]
                        #         iar = [ iac[2] for iac in ica ]
                        #         if icp-1 not in iap:
                        #             print(f"\n{self.__class__.__name__}.genBranch(): Mismatch in atoms on shared rings # "
                        #                   f"{irp} & {iring} : atom # {mi}, {icp-1} not in {iap} / {ica} "
                        #                   f"(previous ring)...")
                        #         else:
                        #             print(f"\n{self.__class__.__name__}.genBranch(): Atom shared between rings # "
                        #                   f"{irp} & {iring} : atom # {mi}, {icp-1} found in {iap} / {ica} "
                        #                   f"(previous ring)...")
                        #         if icr-1 not in iar:
                        #             print(f"\n{self.__class__.__name__}.genBranch(): Mismatch in atoms on shared rings # "
                        #                   f"{irp} & {iring} : atom # {mi}, {icr-1} not in {iar} / {ica} "
                        #                   f"(current ring)...")
                        #         else:
                        #             print(f"\n{self.__class__.__name__}.genBranch(): Atom shared between rings # "
                        #                   f"{irp} & {iring} : atom # {mi}, {icr-1} found in {iar} / {ica} "
                        #                   f"(current ring)...")
                        #
                        #         lring = len(self.rings[pring][1])           # length of the current ring set
                        #         kring = int(len(molrings[pring][2])/lring)  # number of atoms per ring member (group)
                        #         crprv = molrings[pring][1]-1
                        #         #mring = len(self.rings[iring][1])           # length of the current ring set
                        #         #nring = int(len(molrings[iring][2])/mring)  # number of atoms per ring member (group)
                        #         #cring = molrings[iring][1]-1
                        #         cring = iar[1]
                        #         print(f"\n{self.__class__.__name__}.genBranch(): avecB = molrings[{pring}][2][{crprv*kring}]"
                        #               f" - molrings[{pring}][2][{(crprv-1)*kring}]")
                        #         print(f"\n{self.__class__.__name__}.genBranch(): avecP = molrings[{iring}][2][{cring*nring}]"
                        #               f" - molrings[{iring}][2][{(icr-1)*nring}]")
                        #
                        #         avecB = molrings[pring][2][crprv*kring] - molrings[pring][2][(crprv-1)*kring] # the vector to be aligned (target) = the current backward 'core' bond
                        #         avecP = molrings[iring][2][cring*nring] - molrings[iring][2][(icr-1)*nring] # the alignment vector (director) = the previous forward 'core' bond
                        #         #avecB /= avecB.norm()
                        #         #avecP /= avecP.norm()
                        #         #avecB = avecB.vecProd(rvecP)
                        #         #avecP = avecP.vecProd(rvecP)
                        #         rotM = vec_align_matrix(avecP, avecB, InvM1)  # rotation matrix to align avecB -> avecP
                        #         vorg = molrings[pring][2][(crprv-1)*kring]
                        #         for ia in range(len(molrings[pring][2])):
                        #             vec1 = molrings[pring][2][ia] - vorg
                        #             vec2 = dot(rotM, vec1)
                        #             vec1 = Vec3(vec2[0], vec2[1], vec2[2]) + vorg
                        #             molrings[pring][2][ia] = vec1
                        #         vorg = self.molrvecs[-3]
                        #         for ia in range(len(self.molrvecs)-3):
                        #             vec1 = self.molrvecs[ia] - vorg
                        #             vec2 = dot(rotM, vec1)
                        #             vec1 = Vec3(vec2[0], vec2[1], vec2[2]) + vorg
                        #             self.molrvecs[ia] = vec1
                        #             self.molecule[ia].setRvec(vec1)

                # -> if isAlign and abs(rvecP[0]-1.0) > TINY:

                ic = 1 #cbonds - nbonds #1
                if iring < 0:
                    avecB = rvecB         # the vector to be aligned (target) = the current backward 'core' bond
                    avecP = rvecP*(-1.0)  # the alignment vector (director) = the previous forward 'core' bond
                    rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                    for ir in range(len(rvecsT)):
                        vec1 = rvecsT[ir] # - vorg
                        vec2 = dot(rotM, vec1)
                        rvecsT[ir] = Vec3(vec2[0], vec2[1], vec2[2])
                        if verbose:  # check the norm of the rotated vector for consistency
                            diff = norm(vec1) - norm(vec2)
                            if diff * diff > TINY:
                                print("\n{self.__class__.__name__}.genBranch(): Warning! vector diff upon rotation "
                                      "(" + str(ir) + ") = " + str(diff) + "\n")
            # -> if mi > 0:

            if isAlter:
                isAlter = False
                if len(rvecsT) == 4:
                    rvec1 = rvecsT[2]
                    rvecsT[2] = rvecsT[1]
                    rvecsT[1] = rvecsT[3]
                    rvecsT[3] = rvec1
                elif len(rvecsT) == 3:
                    rvec1 = rvecsT[1]
                    rvecsT[1] = rvecsT[2]
                    rvecsT[2] = rvec1
            # -> if isAlter:

            print(f"\n{self.__class__.__name__}.genBranch(): Final rvecsT = {rvecsT}")

            ih = 0
            for ir in range(mbonds - ic):
                irc = ir + ic
                if ir < hatoms:  # second, fill in the H-atoms (after the current 'core' atom)
                    if withHatoms:
                        ih += 1
                        natoms += 1
                        btype = 'H'
                        bname = 'H' + str(mio) + str(ir + 1)
                        bpair = atype + ", " + btype
                        ipair = self.idBondPair(atype, btype)
                        bview = list(self.__ebonds.values())[ipair]["view"]
                        bdist = list(self.__ebonds.values())[ipair]["dist"]
                        print(f"\n{self.__class__.__name__}.genBranch(): Found bonded atom pair '{bpair}' as "
                              f"{bview} ... dist = {bdist}")
                        print(f"\n{self.__class__.__name__}.genBranch(): Setting coords for atom # {natoms}, "
                              f"name = {bname}, type = {btype}, rvec = {rvecsT[irc] * bdist + rvecO}")
                        self.molrvecs.append(rvecsT[irc] * bdist + rvecO)
                        self.molecule.addItem(Atom(bname, btype, aindx=natoms, arvec=self.molrvecs[-1]))
                        if len(self.molrvecs) > 1:
                            dist = (self.molrvecs[-1] - self.molrvecs[-1 - ih]).norm()
                            print(
                                f"\n{self.__class__.__name__}.genBranch(): Distance for atom pair "
                                f"({len(self.molrvecs)}, {len(self.molrvecs)-ih}) '{bpair}' = {dist}")
                elif ir >= hatoms:  # third, store the position of the next 'core' atom
                    rvecO0 = rvecO
                    rvecP0 = rvecP
                    rvecO = rvecsT[irc] * adist + rvecO
                    rvecP = rvecsT[irc]
                    if len(branches) > 0:
                        #flist = [br[0]-1 for br in branches]
                        flist = [br[0] for br in branches]
                        print(f"\n{self.__class__.__name__}.genBranch(): Current branches = {branches} - "
                              f" {mi+1} in {flist} ?.. {mi+1 in flist}; {ir} < {mbonds - ic} ?..")
                        indx = -1
                        #if len(flist) > 0 and mi in flist:
                        if len(flist) > 0 and mi+1 in flist:
                            indx = flist.index(mi+1)
                            ibeg = branches[indx][1][0]
                            iend = branches[indx][1][-1]+1
                            print(f"\n{self.__class__.__name__}.genBranch(): Getting onto branch # {indx} - "
                                  f" between ({ibeg}, {iend-1}), then {iend} -> ")

                            self.genBranch(ioffset, ibeg, iend, rvecO, rvecP, branches,
                                           dbkinks, withHatoms, verbose, -zflip)

                            rvecO = rvecO0
                            rvecP = rvecP0
                            natoms = len(self.molrvecs)
                            print(f"\n{self.__class__.__name__}.genBranch(): Got back from branch # {indx} - "
                                  f"rooted on atom {mi} -> next {iend} (natoms = {natoms})")
                            branches[indx][0] *= -1
                            #branches[indx][0] = -1 #-mi
                            #flist = [br[0]-1 for br in branches]
                            flist = [br[0] for br in branches]
                            print(f"\n{self.__class__.__name__}.genBranch(): Updated branches = {branches} ({indx}) -> "
                                  f" {mi+1} in {flist} ?.. {mi+1 in flist}; {ir} < {mbonds - ic} ?..")
                            #if len(flist) < 1 or mi not in flist:
                            if len(flist) < 1 or mi+1 not in flist:
                                mp = iend - mi
                                if iring < 0 and mp > 2:
                                    isAlter = True
                                natoms = len(self.molrvecs)
                                print(f"\n{self.__class__.__name__}.genBranch(): Got back from branch # {indx} - "
                                      f" connecting atoms {mi} -> {mi + mp} (natoms = {natoms})")
                                if iend < ie:
                                    atype, btype, brank, adist = self.getBondFeatures(mi, iend, verbose)
                                    if withKinks: # make a 'kink' around a double bond
                                        pdatm = self.topology[iend][0]
                                        if prank == 2 and pdatm in dbkinks and element in dbkinks:  # make a 'kink' around a double bond
                                            zsign *= zflip
                                    if brank == 2:
                                        pdatm = element
                                    prank = brank
                                    mip = iend
                                    #mi = iend-1
                                    #break
                        elif nbonds > 0 and irc >= nbonds + hatoms - ic:
                            print(f"\n{self.__class__.__name__}.genBranch(): No valid branch found for atom # {mi} "
                                  f"({natoms}), plus irc = {irc} > {nbonds+hatoms-ic} "
                                  f"(hatoms = {hatoms} + nbonds = {nbonds} - ic = {ic}) "
                                  f"- bond search done!..")
                            break
                    elif nbonds > 0 and irc >= nbonds + hatoms - ic:
                        print(f"\n{self.__class__.__name__}.genBranch(): No branch is rooted on atom # {mi}, "
                              f"({natoms}), plus irc = {irc} > {nbonds+hatoms-ic} "
                              f"(hatoms = {hatoms} + nbonds = {nbonds} - ic = {ic}) "
                              f"- bond search done!..")
                        break


                    #print(f"\n{self.__class__.__name__}.genBranch(): Getting bond # {indx} - "
                    #           f" between ({ibeg}, {iend - 1}), then {iend} -> ")

                # if mi > 0 and len(self.molrvecs) > 1:
                #         dist = (rvecO - self.molrvecs[-ih-1]).norm()
                #         print(f"\n{self.__class__.__name__}.genBranch(): Distance for atom pair "
                #               f"'({atype}, {btype})' = {dist} for irc = {irc} < {mbonds - ic} ({mbonds} - {ic}) ")

            #mi += 1
            mi = mip
            zsign *= zflip
        return self.molrvecs
    # end of genBranch()

    def genMolBranch(self, ioff: int = 0, ib: int = 0, ie: int = 0, rvecO: Vec3 = None, rvecP: Vec3 = None,
                     branches = None, dbkinks = [], withHatoms = False, verbose = False, zflip = -1.0):  # do nothing by default!
        #AB: this is the original variant of the method, attempting to generate rings 'on the fly' - may fail!
        withKinks = (len(dbkinks) > 0)
        ioffset = ioff
        natoms  = len(self.molrvecs)
        xsign = 1.0
        zsign = -zflip  # 1.0
        #zflip =-1.0
        adist = 1.0
        iring = -1
        ibond = 0
        prank = 0
        pdatm = ''
        isAlter = False

        ipu = -1
        iru = -1
        mi = ib
        while mi < ie:
            mip = mi + 1
            mio = mip + ioffset

            me = self.topology[mi]
            element = me[0]
            valency = int(abs(me[1]["valency"]))
            hatoms  = me[1]["hatoms"]
            mbonds  = me[1]["geometry"]
            cbonds  = me[1]["cbonds"]
            bonds   = me[1]["bonds"]
            nbonds  = len(bonds)
            rings   = me[1]["rings"]
            isAroma = me[1]["isaroma"]
            isAlign = False
            mring   = 0

            runits  = me[1]["runits"]
            if len(runits) > 0:
                ipu     = iru
                iru     = runits[0]-1
                #isAlter = ( ipu != iru )
                crunit  = self.runits[iru][1]
                nrunit  = len(crunit)
                mreps   = self.runits[iru][-2]
                nreps   = self.runits[iru][-1]+1
                if mi == crunit[-1] and nreps < mreps:   # this is the last atom in a repeating unit
                    mip = crunit[0]
                    ioffset += nrunit
                    self.runits[iru][-1] += 1
                    #if iru+1 == len(runits) and hatoms > 0:
                    if mi == len(self.atoms)-1 and hatoms > 0:
                        hatoms -= 1
                        cbonds += 1
                    for ibr in range(len(branches)):
                        br = abs(branches[ibr][0])
                        if br in crunit:
                            branches[ibr][0] = br

            if len(rings) > 0:
                isAlter = False
                ic = 1
                if iring != rings[0]:
                    iring = rings[0]
                    mring = len(self.rings[iring][1])
                    zflip *= -1.0
                    if isAroma:
                        if mring != 6:
                            print(f"\n{self.__class__.__name__}.genMolBranch(): Atom # {mi} ({natoms+1}) defined as "
                                  f"a member of a {mring}-membered aromatic ring (not allowed) "
                                  f"- FULL STOP!")
                            sys.exit(-12)
                        #zflip *= -1.0
                    elif mring == 6:
                        zsign = 1.0
                        zflip = 1.0
                    elif mring < 3 or mring > 6:
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Atom # {mi} ({natoms + 1}) found to be "
                              f"a member of a {mring}-membered ring (not allowed) "
                              f"- FULL STOP!")
                        sys.exit(-12)
                    isAlign = True
                    ibond = 0
                elif not isAroma and ibond == 1:
                    zflip = -1.0
                else:
                    zflip = 1.0
                    xsign = 1.0
                ibond += 1
            else:
                ic = 0
                iring = -1
                mring = 0
                ibond = 0

                if ipu != iru:
                    if ipu > -1:
                        zflip = 1.0
                else:
                    zflip = -1.0

            natoms += 1
            atype = element
            aname = element + str(mio)  # + str(mi + 1)

            if mip < ie:
                if mip < mi:
                    print(f"Looking at bond between atoms {mip-1} & {mip} ({mi}) ...")
                    atype, btype, brank, adist = self.getBondFeatures(mip-1, mip, verbose=True)
                else:
                    print(f"Looking at bond between atoms {mi} & {mip} ...")
                    atype, btype, brank, adist = self.getBondFeatures(mi, mip, verbose=True)
                if withKinks:
                    if prank == 2 and pdatm in dbkinks and element in dbkinks:  # make a 'kink' around a double bond
                        zsign *= zflip
                    if brank == 2:
                        pdatm = element
                prank = brank
            if iring < 0 and mi > 0 and not isAlter:
                isAlter = (len(self.topology[mi-1][1]["branch"]) > 0)

            print(f"\n{self.__class__.__name__}.genMolBranch(): Setting coords for atom # {natoms}, "
                  f"name = {aname}, type = {atype}, ibond = {ibond} rvecO = {rvecO}")

            self.molrvecs.append(rvecO)  # first, put in the current 'core' atom
            self.molecule.addItem(Atom(aname, atype, aindx=natoms, arvec=rvecO))

            if mbonds == 4:  # tetrahedral bonding
                rvecsT = self.getTetraT(zsign, 1.0, zsign)
                # xtetra = 1.0 / 3.0
                # ytetra = sqrt(2.0 * xtetra)
                # ztetra = sqrt(2.0) * xtetra * zsign
                # rvecs.append(Vec3(-xtetra, 0.0, ztetra * 2.0))  # the 'core' bond looking backwards
                # rvecs.append(Vec3(-xtetra, ytetra, -ztetra))
                # rvecs.append(Vec3(-xtetra, -ytetra, -ztetra))
                # rvecs.append(Vec3(1.0, 0.0, 0.0))  # the 'core' bond looking forwards
                if iring > -1 and not isAroma:
                    if ibond == 4:
                        rvecsT = self.getTetraT(1.0)
                        rvecs0 = rvecsT[0]
                        rvecsT[0] = rvecsT[2]
                        #rvecsT[2] = rvecsT[1]
                        rvecsT[2] = rvecsT[3]
                        rvecsT[3] = rvecs0
                    elif ibond == 5:
                        rvecsT = self.getTetraT(1.0)
                        rvecsT[0] *= -1.0
                        rvecsT[1] *= -1.0
                        rvecsT[2] *= -1.0
                        rvecsT[3] *= -1.0
                    elif ibond == 1:
                        rvecsT = self.getTetraT(-1.0,-1.0)
                        if mi == 0:
                            rvecs0 = rvecsT[0]
                            rvecsT[0] = rvecsT[1]
                            rvecsT[1] = rvecsT[2]
                            rvecsT[2] = rvecsT[3]
                            rvecsT[3] = rvecs0
                        else:
                            rvecs0 = rvecsT[0]
                            rvecsT[0] = rvecsT[3]
                            rvecsT[3] = rvecsT[1]
                            rvecsT[1] = rvecsT[2]
                            rvecsT[2] = rvecs0
            elif mbonds == 3:  # in-plane triplet bonding
                rvecsT = self.getTriplet(zsign, xsign)
                # Pi2o3 = Pi * 2.0 / 3.0  # 120 degrees
                # rvecs.append(Vec3(cos(Pi2o3), 0.0, zsign * sin(Pi2o3)))  # the default 'core' bond looking backwards
                # rvecs.append(Vec3(cos(Pi2o3), 0.0, -zsign * sin(Pi2o3)))
                # rvecs.append(Vec3(1.0, 0.0, 0.0))  # the default 'core' bond looking forwards
                if iring > -1 and isAroma and ibond == 1:
                    rvecsT = self.getTriplet(-zsign, -xsign)
                    #rvecsT = self.getTriplet(-1.0, -1.0)
                    if mi == 0:
                        rvecs0 = rvecsT[0]
                        rvecsT[0] = rvecsT[1]
                        rvecsT[1] = rvecsT[2]
                        rvecsT[2] = rvecs0  #rvecsT[3]
                        #rvecsT[3] = rvecs0
                    else:
                        rvecs0 = rvecsT[0]
                        rvecsT[0] = rvecsT[2]  # rvecsT[3]
                        rvecsT[2] = rvecsT[1]
                        rvecsT[1] = rvecs0  #rvecsT[2]
                        #rvecsT[2] = rvecs0

            elif mbonds == 2:  # linear bonding - might be terminal with hydrogens
                rvecsT = [Vec3(-1.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0)]
                #if atype == 'O' or btype == 'O':  # -O- bonds are 'tetrahedral'
                if atype in {'O', 'S'} or btype in {'O', 'S'}:  # -O- bonds are 'tetrahedral'
                    rvecsT = [Vec3(-1.0/3.0, 0.0, zsign*2.0*sqrt(2.0)/3.0), Vec3(1.0, 0.0, 0.0) ]
            elif mbonds == 1:  # terminal bond without hydrogens
                rvecsT = [Vec3(-1.0, 0.0, 0.0)]
            else:  # no bonds for this atom - ion?
                pass

            #rvecB = rvecsT[0].arr3()  # the current 'core' bond looking backwards
            rvecB = rvecsT[0]

            print(f"\n{self.__class__.__name__}.genMolBranch(): Initial  rvecsT = {rvecsT}")

            if mi > 0:
                if isAlign and abs(rvecP[0]-1.0) > TINY:
                    if abs(rvecB[0])-1.0 > TINY:
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Target rvecB = {rvecB} is not X-aligned! "
                              f"- FULL STOP!")
                        sys.exit(-10)
                    avecB = rvecP  # the vector to be aligned (target) = the current backward 'core' bond
                    avecP = rvecB * (-1.0)  # .arr3()  # the alignment vector (director) = the previous forward 'core' bond
                    rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                    vec1 = rvecP
                    vec2 = dot(rotM, vec1)
                    rvecP = Vec3(vec2[0], vec2[1], vec2[2])
                    if abs(rvecP[0])-1.0 > TINY:
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Adjusted rvecP = {rvecP} is not X-aligned! "
                              f"- FULL STOP!")
                        sys.exit(-10)
                    print(f"\n{self.__class__.__name__}.genMolBranch(): Adjusted rvecP: {vec1} -> {rvecP} "
                          f"(X-aligned?) ...")
                    vorg = self.molrvecs[-1]
                    for ia in range(len(self.molrvecs)-1):
                        vec1 = self.molrvecs[ia] - vorg
                        vec2 = dot(rotM, vec1)
                        vec1 = Vec3(vec2[0], vec2[1], vec2[2]) + vorg
                        self.molrvecs[ia] = vec1
                        self.molecule[ia].setRvec(vec1)
                ic = 1 #cbonds - nbonds #1
                avecB = rvecB  # the vector to be aligned (target) = the current backward 'core' bond
                avecP = rvecP*(-1.0) #.arr3()  # the alignment vector (director) = the previous forward 'core' bond
                rotM = vec_align_matrix(avecB, avecP, InvM1)  # rotation matrix to align avecB -> avecP
                for ir in range(len(rvecsT)):
                    vec1 = rvecsT[ir] #.arr3()  # - vorg
                    vec2 = dot(rotM, vec1)
                    rvecsT[ir] = Vec3(vec2[0], vec2[1], vec2[2])
                    if verbose:  # check the norm of the rotated vector for consistency
                        diff = norm(vec1) - norm(vec2)
                        if diff * diff > TINY:
                            print("\n{self.__class__.__name__}.genMolBranch(): Warning! vector diff upon rotation "
                                  "(" + str(ir) + ") = " + str(diff) + "\n")
            #if iring > -1:
            if iring > -1 and element != 'O':
                if isAroma:
                    if rvecsT[2][0] == -1.0:
                        rvecsT[0][2] *= -1.0
                        rvecsT[1][2] *= -1.0
                else:
                    if ibond == 3:
                        rvecs0 = rvecsT[3]
                        rvecsT[3] = rvecsT[1]
                        rvecsT[1] = rvecsT[2]
                        rvecsT[2] = rvecs0
                    elif ibond == 6:
                        rvecs0 = rvecsT[3]
                        rvecsT[3] = rvecsT[2]
                        #rvecsT[2] = rvecsT[1]
                        rvecsT[2] = rvecs0
            elif isAlter:
                isAlter = False
                if len(rvecsT) == 4:
                    rvec1 = rvecsT[2]
                    rvecsT[2] = rvecsT[1]
                    rvecsT[1] = rvecsT[3]
                    rvecsT[3] = rvec1
                elif len(rvecsT) == 3:
                    rvec1 = rvecsT[1]
                    rvecsT[1] = rvecsT[2]
                    rvecsT[2] = rvec1

            print(f"\n{self.__class__.__name__}.genMolBranch(): Final rvecsT = {rvecsT}")

            ih = 0
            for ir in range(mbonds - ic):
                irc = ir + ic
                if ir < hatoms:  # second, fill in the H-atoms (after the current 'core' atom)
                    if withHatoms:
                        ih += 1
                        natoms += 1
                        btype = 'H'
                        bname = 'H' + str(mio) + str(ir + 1)  # + str(mi + 1) + str(ir + 1)
                        bpair = atype + ", " + btype
                        ipair = self.idBondPair(atype, btype)
                        bview = list(self.__ebonds.values())[ipair]["view"]
                        bdist = list(self.__ebonds.values())[ipair]["dist"]
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Found bonded atom pair '{bpair}' as "
                              f"{bview} ... dist = {bdist}")
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Setting coords for atom # {natoms}, "
                              f"name = {bname}, type = {btype}, rvec = {rvecsT[irc] * bdist + rvecO}")
                        self.molrvecs.append(rvecsT[irc] * bdist + rvecO)
                        self.molecule.addItem(Atom(bname, btype, aindx=natoms, arvec=self.molrvecs[-1]))
                        if len(self.molrvecs) > 1:
                            dist = (self.molrvecs[-1] - self.molrvecs[-1 - ih]).norm()
                            print(
                                f"\n{self.__class__.__name__}.genMolBranch(): Distance for atom pair "
                                f"({len(self.molrvecs)}, {len(self.molrvecs)-ih}) '{bpair}' = {dist}")
                            print(len(self.molrvecs), len(self.molrvecs)-ih) #!!!!!!!

                elif ir >= hatoms:  # third, store the position of the next 'core' atom
                    rvecO0 = rvecO
                    rvecP0 = rvecP
                    rvecO = rvecsT[irc] * adist + rvecO
                    rvecP = rvecsT[irc]
                    if len(branches) > 0:
                        #flist = [br[0]-1 for br in branches]
                        flist = [br[0] for br in branches]
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Current branches = {branches} - "
                              f" {mi+1} in {flist} ?.. {mi+1 in flist}; {ir} < {mbonds - ic} ?..")
                        indx = -1
                        #if len(flist) > 0 and mi in flist:
                        if len(flist) > 0 and mi+1 in flist:
                            indx = flist.index(mi+1)
                            ibeg = branches[indx][1][0]
                            iend = branches[indx][1][-1]+1
                            print(f"\n{self.__class__.__name__}.genMolBranch(): Getting onto branch # {indx} - "
                                  f" between ({ibeg}, {iend-1}), then {iend} -> ")

                            self.genMolBranch(ioffset, ibeg, iend, rvecO, rvecP, branches,
                                              dbkinks, withHatoms, verbose, -zflip)

                            rvecO = rvecO0
                            rvecP = rvecP0
                            natoms = len(self.molrvecs)
                            print(f"\n{self.__class__.__name__}.genMolBranch(): Got back from branch # {indx} - "
                                  f"rooted on atom {mi} -> next {iend} (natoms = {natoms})")
                            branches[indx][0] *= -1
                            #branches[indx][0] = -mi
                            #flist = [br[0]-1 for br in branches]
                            flist = [br[0] for br in branches]
                            print(f"\n{self.__class__.__name__}.genMolBranch(): Updated branches = {branches} ({indx}) -> "
                                  f" {mi+1} in {flist} ?.. {mi+1 in flist}; {ir} < {mbonds - ic} ?..")
                            #if len(flist) < 1 or mi not in flist:
                            if len(flist) < 1 or mi+1 not in flist:
                                mp = iend - mi
                                if iring < 0 and mp > 2:
                                    isAlter = True
                                natoms = len(self.molrvecs)
                                print(f"\n{self.__class__.__name__}.genMolBranch(): Got back from branch # {indx} - "
                                      f" connecting atoms {mi} -> {mi + mp} (natoms = {natoms})")
                                if iend < ie:
                                    atype, btype, brank, adist = self.getBondFeatures(mi, iend, verbose)
                                    if withKinks: # make a 'kink' around a double bond
                                        pdatm = self.topology[iend][0]
                                        if prank == 2 and pdatm in dbkinks and element in dbkinks:  # make a 'kink' around a double bond
                                            zsign *= zflip
                                        if brank == 2:
                                            pdatm = element
                                    prank = brank
                                    mip = iend
                                    #mi = iend-1
                        elif nbonds > 0 and irc >= nbonds+hatoms-ic:
                            print(f"\n{self.__class__.__name__}.genMolBranch(): No valid branch found for atom # {mi} "
                                  f"({natoms}), plus irc = {irc} > {nbonds+hatoms-ic} "
                                  f"(hatoms = {hatoms} + nbonds = {nbonds} - ic = {ic}) "
                                  f"- bond search done!..")
                            break
                    elif nbonds > 0 and irc >= nbonds + hatoms - ic:
                        print(f"\n{self.__class__.__name__}.genMolBranch(): No branch is rooted on atom # {mi}, "
                              f"({natoms}), plus irc = {irc} > {nbonds+hatoms-ic} "
                              f"(hatoms = {hatoms} + nbonds = {nbonds} - ic = {ic}) "
                              f"- bond search done!..")
                        break
                    #     print(f"\n{self.__class__.__name__}.genMolBranch(): Getting bond # {indx} - "
                    #           f" between ({ibeg}, {iend - 1}), then {iend} -> ")

                if mi > 0 and len(self.molrvecs) > 1:
                        dist = (rvecO - self.molrvecs[-ih-1]).norm()
                        print(f"\n{self.__class__.__name__}.genMolBranch(): Distance for atom pair "
                              f"'({atype}, {btype})' = {dist} for irc = {irc} < {mbonds - ic} ({mbonds} - {ic}) ")
            #mi += 1
            mi = mip
            zsign *= zflip

        return self.molrvecs
    # end of genMolBranch()

    def getMolecule(self, smile: str = '', aname: str = '', sdkinks = [], putHatoms = False, verbose = False):

        #import importlib.util
        #import yaml

        if self.molecule is not None:
            return self.molecule

        self.getTopology(smile=smile, name=aname, verbose=False)

        if len(self.rings) > 0:
            for iring in range(len(self.rings)):
                if iring == 0 and len(self.rings[iring][1]) == 6 \
                and not self.topology[self.rings[iring][1][0]][1]['isaroma']:
                    self.genRingC6B(iring)
                elif len(self.rings[iring][1]) == 6:
                    if self.topology[self.rings[iring][1][0]][1]['isaroma']:
                        self.genRingC6A(iring)
                    else:
                        self.genRingC6C(iring)
                elif len(self.rings[iring][1]) == 5:
                    self.genRingC5P(iring)
                else:
                    self.genMolRing(iring)

        if len(self.rings) > 5:
            print(f"\n{self.__class__.__name__}.getMolecule(): Species with more than 5 rings not supported yet "
                  f"- FULL STOP!")
            sys.exit(-1)
            return molrvecs

        # TODO: VERIFY!
        #if len(self.bonds) < 1:
        #    print(f"\n{self.__class__.__name__}.getMolecule(): Species without bonds not supported yet "
        #          f"- FULL STOP!")
        #    sys.exit(-1)
        #    return molrvecs

        mhL = [me[1]['hatoms'] for me in self.topology]
        mcL = [me[1]['cbonds'] for me in self.topology]
        mgL = [me[1]['geometry'] for me in self.topology]

        matoms = sum(mhL) + sum(mcL)-1
        print(f"\n{self.__class__.__name__}.getMolecule(): Number of atoms to generate is matoms = {matoms} ...")

        rvecOrg = Vec3(0.0, 0.0, 0.0)
        rvecPrv = Vec3(1.0, 0.0, 0.0)

        self.molecule = Molecule(0, aname=self._mol, atype='smiles')

        blist = self.branches
        #self.genMolBranch(0, 0, len(self.topology), rvecOrg, rvecPrv, blist,
        self.genBranch(0, 0, len(self.topology), rvecOrg, rvecPrv, blist,
                          sdkinks, withHatoms=putHatoms, verbose=False)

        print(f"\n{self.__class__.__name__}.getMolecule(): Obtained molecule '{self._mol}' coords ...")

        # *** MARIAM's code for bonds and angles (amended by Andrey) - START ***

# AB: reference from GROMACS .itp
#       [bonds]
#       ; ai    aj  funct^def=1^   b0  Kb
#       ; ...
#       [ pairs ]
#       ; ai    aj  funct^def=1^   c6  c12
#       ; ...
#       [angles]
#       ; ai	aj^central^	ak	funct^def=5?^	{th0	cth	S0	Kub}^auxilary^
#       ; ...

        # AB: collect the bonds list to define the molecule topology for FF

        ebonds = [ (pl["view"], pl["rank"], pl["dist"]) for pl in self.__ebonds.values() ]
        #print(f"\n{self.__class__.__name__}.getMolecule(): ebonds = \n{ebonds} ")

        bnd_func = -1
        for ib in range(len(self.bondsAll)):
            bond  = self.bondsAll[ib]
            bdist = 0.0
            brank = bond[-2]
            abnd1 = bond[-1][0]
            abnd2 = bond[-1][1]
            bdash = '-'
            if brank == 1.5:
                bdash = self.__criteria[0][-1]  # ':'
            elif brank == 2.0:
                bdash = self.__criteria[1]  # '='
            elif brank == 3.0:
                bdash = self.__criteria[2]  # '#'
            elif brank == 4.0:
                bdash = self.__criteria[3]  # '$'
            abond = abnd1+bdash+abnd2
            isFound = False
            for eb in ebonds:
                if abond == eb[0] and brank == eb[1]:
                    bdist = eb[2]
                    isFound = True
                    break
            if isFound:
                self.molbonds.append( dict( indices=(bond[0][0]+1,bond[0][1]+1),
                                            function=bnd_func,
                                            mean=bdist,
                                            rank=brank,
                                            view=abond ))
            else:
                print(f"{self.__class__.__name__}.getMolecule(): WARNING! Bond '{abond}' "
                      f"of rank {brank} not found in ebonds table! - skipping ...")

        # AB: for now using numpy.array below to make the ooutput better structured
        # but this appears to be considered 'deprecated'
        set_printoptions(threshold=sys.maxsize)

        #print(f"\n{self.__class__.__name__}.getMolecule(): Found bonds ({len(self.molbonds)}) = \n{array(self.molbonds)}")
        #print(f"\n{self.__class__.__name__}.getMolecule(): Found angles ({len(self.molangles)}) = \n{array(self.molangles)}")

        self.molecule.setTopology(self.molatoms, True)
        self.molecule.setBonds(self.molbonds, True)
        self.molecule.setAngles(self.molangles, True)

        # *** MARIAM's code for bonds and angles (amended by Andrey) - END ***

        # Align molecule with the OZ axis
        ovec = self.molecule[-1].getRvec().arr3()
        bvec = self.molecule[0].getRvec().arr3() - ovec
        zvec = np.array([0.0, 0.0, 1.0])
        rotM = vec_align_matrix(bvec, zvec, InvM1)  # rotation matrix to align bvec -> zvec
        for ia in range(len(self.molecule.items)):
            vec1 = self.molecule[ia].getRvec().arr3() - ovec
            vec2 = dot(rotM, vec1)
            self.molecule[ia].setRvec(list(vec2))

        # Output the coordinates to stdout
        # print(f"# {self.molecule.name} GRO coords from SMILES: {self._spc}")
        # print(f"{len(self.molecule.items)}")
        # resid = self.molecule.indx+1
        # resnm = self.molecule.name
        # gbox = Vec3(10.0,10.0,10.0)
        # for ia in range(len(self.molecule.items)):
        #     aname = self.molecule.items[ia].name
        #     rvec  = self.molecule.items[ia].rvec*0.1 + gbox*0.5
        #     line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm[:5], aname, ia+1) + \
        #            ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
        #     print(line)
        # print('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")

        # AB: making sure the PyYaml module is found and loading correctly!
        #yaml = None
        pyyaml = 'yaml'
        if pyyaml in sys.modules:
            print(f"{self.__class__.__name__}.getMolecule(): {pyyaml!r} found in sys.modules sys.modules - proceeding ...")
            #print(f"{self.__class__.__name__}.getMolecule(): {pyyaml!r} found in sys.modules \n{array(sys.modules)}\n - proceeding ...")
        elif (spec := importlib.util.find_spec(pyyaml)) is not None:
            # here we do the actual 'import module'
            # module = importlib.util.module_from_spec(spec)
            # sys.modules[pyyaml] = module
            # spec.loader.exec_module(module)
            mod_yaml = importlib.util.module_from_spec(spec)
            sys.modules[pyyaml] = mod_yaml
            spec.loader.exec_module(mod_yaml)
            print(
                f"\n{self.__class__.__name__}.getMolecule(): {pyyaml!r} has been successfully imported - proceeding ...\n")
        else:
            print(f"\n{self.__class__.__name__}.getMolecule(): {pyyaml!r} module was not found! - skipping ...\n")
            #print(f"{self.__class__.__name__}.getMolecule(): Please use command line options instead!..")
            #sys.exit(0)
            return self.molecule

        yamlName = self.molecule.getName()+"-top.yaml"
        if os.path.isfile(yamlName):
            print(f"\n{self.__class__.__name__}.getMolecule(): File '{yamlName}' exists - overwriting!..")

        with open(yamlName, 'w') as yamlFile:
            #yamlTop = dict( bonds=self.molbonds, angles=self.molangles)
            #yaml.dump(yamlTop, yamlFile)
            #yaml.dump(yamlTop['bonds'], yamlFile)
            #yaml.dump(yamlTop['angles'], yamlFile)
            yaml_bonds = yaml.dump(self.molbonds) #, yamlFile) #, default_flow_style=False)
            yaml_angles = yaml.dump(self.molangles) #, yamlFile) #, default_flow_style=False)
            yamlFile.write("---\nbonds :\n" + yaml_bonds)
            yamlFile.write("---\nangles :\n" + yaml_angles)
            #print(f"\n YAML bonds = {yaml_bonds}")
            #print(f"\n YAML angles = {yaml_angles}")

        self.molecule.writeTop()

        return self.molecule
    # end of getMolecule()

# end of class Smiles
