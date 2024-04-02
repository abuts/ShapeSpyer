"""
.. module:: iofield
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction classes for Gromacs oriented input/output

.. moduleauthor:: Dr Michael Seaton <michael.seaton[@]stfc.ac.uk>

"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2024     #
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

#import os
#import sys

#import array
#import time
#import struct
#import math

from basics.globals import *
from ioports.iofiles import ioFile
from stage.protospecies import Atom, Molecule
from stage.protospecies import MoleculeSet as MolSet
# from stage.protovector import Vec3, Point3, PointArr3


#class FIELDFile(object):
class FIELDFile(ioFile):

    """
    Class **FIELDFile(ioFile)** abstracts I/O operations on DL_POLY/DL_MESO FIELD files.

    Parameters
    ----------
    fname : string
        Full name of the file, possibly including the path to it
    fmode : string
        Mode for file operations, must be in ['r','w','a']
    try_open : boolean
        Flag to open the file upon creating the file object

    """
    #def __init__(self, fname: str, fmode='r', try_open=False):
    def __init__(self, *args, **keys):
        super(FIELDFile, self).__init__( *args, **keys)
        self._lnum = 0
        self._lfrm = 0
        self._remark = ''
        if self._fmode not in ['r','w','a']:
            print(f"{self.__class__.__name__}.readInMols(): Oops! Unknown mode '{self._fmode}' "
                  f"for file '{self._fname}' - FULL STOP!!!")
            sys.exit(1)


    def readInMols(self, lenscale, rems=[], mols=[], box=[], resnames=()):
        if not self.is_open():
            self.open(fmode='r')
            print(f"{self.__class__.__name__}.readInMols(): Ready for reading FIELD file '{self._fname}' ...")
        if not self.is_rmode():
            print(f"{self.__class__.__name__}.readInMols(): Oops! Wrong mode '{self._fmode}' "
                  f"(file in rmode = {self._is_rmode}) for reading file '{self._fname}' - FULL STOP!!!")
            sys.exit(1)

        print(f"{self.__class__.__name__}.readInMols(): Reading FIELD file '{self._fname}' "
              f"from line # {str(self._lnum)} (file is_open = {self.is_open()})...")

        # read in all lines

        content = self._fio.readlines()
        self._lnum = len(content)

        # first line is simulation name (remark) to identify file contents

        simname = content[0][0:80]
        self._remark = simname
        rems.append(simname)

        print(f"{self.__class__.__name__}.readInMols(): FIELD title: '{self._remark}'\n")

        # go through remaining lines in file: (1) see if FIELD file is for
        # DL_POLY or DL_MESO based on available keywords, (2) look for 
        # "close" directive and ignore all lines beyond that point, and
        # (3) check that FIELD file actually has any molecule definitions
        # and otherwise just use particle species as effective
        # single-particle molecules 

        endline = 0
        dlmeso = False
        molecules = False
        for i in range(1, self._lnum):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if len(words)>0:
                if words[0].startswith('close'):
                    endline = i + 1
                    break
                elif words[0].startswith('species') or words[0].startswith('interact'):
                    dlmeso = True
                elif words[0].startswith('molecul'):
                    molecules = True
        
        content = content[1:endline]

        if not molecules:
            print(f"\n{self.__class__.__name__}.readInMols(): Cannot find molecule definitions in '{self._fname}' - searching through single particle species")


        if dlmeso:
            print(f"{self.__class__.__name__}.readInMols(): FIELD file formatted for DL_MESO - using molecular coordinates supplied")
        else:
            print(f"{self.__class__.__name__}.readInMols(): FIELD file formatted for DL_POLY, would need CONFIG file for molecular coordinates - FULL STOP!!!")
            sys.exit(1)

        # look for molecule definitions and then try and find required
        # molecules based on user inputs

        ierr  = 0
        resname = resnames[0]
        mres   = len(resnames)
        mspec = 0

        is_molin = False
        for i in range(len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if len(words)>0:
                if words[0].startswith('molecul'):
                    moldef = int(words[1])
                    startmol = i+1
                    break
        
        line = startmol
        for j in range(moldef):
            resnm = content[line][0:8]
            is_molin = resnm in resnames or resname == 'ALL'
            if is_molin:
                mspec += 1
                mols.append(MolSet(mspec, 0, sname=resnm, stype='input'))
                mols[mspec-1].addItem(Molecule(1, resnm, 'input'))
            line += 1
            while True:
                words = content[line].replace(',',' ').replace('\t',' ').split()
                if words[0].lower().startswith('nummol'):
                    molpop = int(words[1]) # number of molecules of given type in FIELD file (ignoring for now)
                    line += 1
                elif words[0].lower().startswith('bead'):
                    numbead = int(words[1])
                    line += 1
                    x0 = y0 = z0 = 0.0
                    for k in range(numbead):
                        words = content[line+k].replace(',',' ').replace('\t',' ').split()
                        x0 += float(words[1])*lenscale if len(words)>1 else 0.0
                        y0 += float(words[2])*lenscale if len(words)>2 else 0.0
                        z0 += float(words[3])*lenscale if len(words)>3 else 0.0
                    for k in range(numbead):
                        words = content[line+k].replace(',',' ').replace('\t',' ').split()
                        aname = words[0][0:8]
                        x = float(words[1])*lenscale if len(words)>1 else 0.0
                        y = float(words[2])*lenscale if len(words)>2 else 0.0
                        z = float(words[3])*lenscale if len(words)>3 else 0.0
                        if is_molin:
                            mols[mspec-1].items[0].addItem(Atom(aname, resnm, aindx=k+1, arvec=[x-x0, y-y0, z-z0]))
                    line += numbead
                    if is_molin:
                        print(f"{self.__class__.__name__}.readInMols(): Molecule type '{resnm}' "
                                      f"with {numbead} particle(s) found ... ")

                elif words[0].lower().startswith('finish'):
                    line +=1
                    break

        # if need all possible molecule types or not yet found all required types,
        # have a look through particle species as one-particle molecules 
                
        if resname == 'ALL' or mspec<mres:
            for i in range(len(content)):
                words = content[i].replace(',',' ').replace('\t',' ').lower().split()
                if len(words)>0:
                    if words[0].startswith('species'):
                        numspe = int(words[1])
                        for j in range(numspe):
                            words = content [i+j+1].replace(',',' ').replace('\t',' ').split()
                            aname = words[0][0:8]
                            is_molin = aname in resnames or resname == 'ALL'
                            if is_molin:
                                mspec += 1
                                mols.append(MolSet(mspec, 0, sname=aname, stype='input'))
                                mols[mspec-1].addItem(Molecule(1, aname, 'input'))
                                mols[mspec-1].items[0].addItem(Atom(aname, aname, aindx=1, arvec=[0.0, 0.0, 0.0]))
                                print(f"{self.__class__.__name__}.readInMols(): Molecule type '{aname}' "
                                      f"with 1 particle found ... ")
                        break

        # check number of molecule types read in matches those required

        if resname != 'ALL' and mspec<mres:
                ierr = 1
                print(f"\n{self.__class__.__name__}.readInMols(): Oops! Could not find all '{mres}' "
                      f"molecule types in FIELD file - FULL STOP!!!")
                sys.exit(4)

        if ierr == 0:
            print(f"{self.__class__.__name__}.readInMols(): File '{self._fname}' successfully read: "
                  f"lines = {str(self._lnum)} & mspec = {str(mspec)}\n")

        return (ierr == 0)

#   end of readInMols(...)


#    def writeOutMols(self, rem, gbox, mols):
#    not included here as not really required! 
    
    #end of writeOutMols()


    def close(self):
        super(FIELDFile, self).close()
        #self._fio.close()
        self._lnum = 0
        self._lfrm = 0
        self._remark = ''

    def __del__(self):
        #super(ioFile, self).__del__()
        self.close()

#end of Class FIELDFile