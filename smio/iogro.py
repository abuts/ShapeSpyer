"""
.. module:: iogro
   :platform: Linux - tested, Windows - not tested
   :synopsis: I/O module for Gromacs files

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

"""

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

#import os
#import sys

#import array
#import time
#import struct
#import math

from original.globals import *
# from stage.protovector import Vec3, Point3, PointArr3
from stage.protoatom import Atom, Molecule  #, AtomSet, MoleculeSet


class groFile(object):
    """
    Class groFile(object) does every I/O operation with Gromacs files.
    """
    def __init__(self, fname: str, fmode='r', fopen=False):
        self._fio = None
        self._is_open = False
        self._is_rmode = False
        self._is_wmode = False
        self._is_amode = False
        self._lnum = 0
        self._lfrm = 0
        self._remark = ''
        self._fname = fname
        self._name, self._ext = os.path.splitext(os.path.basename(fname))
        if self._ext != '.gro':
            print("Wrong extension '" + self._ext + "' for GRO file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        self._fmode = fmode
        if fmode == 'r':
            self._is_rmode = True
        elif fmode == 'w':
            self._is_wmode = True
        elif fmode == 'a':
            self._is_amode = True
        else:
            print("Oops! Unknown mode '" + self._fmode + "' for file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if fopen:
            self.open()

    def open(self):
        try:
            self._fio = open(self._fname, self._fmode, encoding='utf-8')
        except (IOError, EOFError) as err:
            print("Oops! Could not open file '" + self._fname + "' in mode '" + self._fmode +
                  "' - FULL STOP!!!\n")
            sys.exit(2)
        except:
            print("Oops! Unknown error while opening file '" + self._fname + "' in mode '" + self._fmode +
                  "' - FULL STOP!!!\n")
            sys.exit(3)
        self._is_open = True

    def read(self): #, atms, axyz, box, resname='MOL', resid=1):
        if not self._is_rmode:
            print("Oops! Wrong mode '" + self._fmode + "' for reading file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if not self._is_open:
            self.open()
            print("Ready for reading GRO file '" + self._fname + "' ...")
        print("Reading GRO file '" + self._fname + "' from line # " + str(self._lnum) + "...")
        if self._lnum == 0:
            line = self._fio.readline().strip()
            self._remark = line
            self._lnum += 1
            print("GRO title: '" + self._remark + "'\n")
        line = self._fio.readline().strip()
        self._lnum += 1
        control = line.split()
        matms = int(control[0])
        print("Stopped reading GRO file '" + self._fname + "' at line # " + str(self._lnum) + " ...")
    ### NEED TO FINISH ###

    #def readInMol(self, rems, atms, axyz, box, resname='MOL', resid=1):
    def readInMols(self, rems, mols, box, resnames=(), resids=()):
    ### NEED TO REFACTOR - ??? ###
        if not self._is_rmode:
            print("Oops! Wrong mode '" + self._fmode + "' for reading file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if not self._is_open:
            self.open()
            print("Ready for reading GRO file '" + self._fname + "' ...")
        print("Reading GRO file '" + self._fname + "' from line # " + str(self._lnum) + "...")
        if self._lnum == 0:
            line = self._fio.readline().strip()
            self._remark = line
            self._lnum += 1
            print("GRO title: '" + self._remark + "'\n")
            rems.append(line)
        line = self._fio.readline().strip()
        self._lnum += 1
        control = line.split()
        matms = int(control[0])
        #print("Stopped reading GRO file '" + self._fname + "' at line # " + str(self._lnum) + " ...")

        ierr  = 0
        nrems = 1
        natms = 0
        mmols = 0
        resip = 0
        resix = 0
        resnp = "none"
        resnm = "none"

        resname = resnames[0]
        resid   = resids[0]

        mres   = len(resnames)
        mids   = len(resids)
        mfind  = max(mres, mids)
        mfound = 0

        #if len(resids) == 1:
        #mols_in = []  #Molecule(resid, resname, 'input')

        #atom_set = AtomSet(resname, 'input')
        #atoms_in = []

        # arrange for abnormal EOF handling
        if self._lnum == nrems + 1:
            ismolin = False
            mlast = 0
            for i in range(matms):
                # do not lstrip here - relaying on field widths in GRO files!
                line = self._fio.readline().rstrip()
                if not line:  # or len(line.split())!=4 :
                    break
                self._lnum += 1

                resip = resix
                resix = int(line[0:5].lstrip().rstrip())
                resnp = resnm
                resnm = line[5:10].lstrip().rstrip()

                # print("Read-in resix = "+str(resix)+", resnm = "+resnm+"\n")

                #if mnmol[0] > 1 or resname == 'ANY':
                if mres > 1 or mids > 1:  # resname == 'ANY':
                    if resnm != resnp or resix != resip:
                        # new molecule found in input
                        #if mfound >= mfind:
                        #    break

                        if ismolin and mmols > 0:
                            mnatm.append(natms)

                        ismolin = False
                        if resnm in resnames and resix in resids:
                            molnm.append(resnm)
                            mols.addItem(Molecule(resix, resnm, 'input'))
                            mlast = len(mols.items)-1
                            mmols  += 1
                            mfound += 1
                            ismolin = True

                        natms = 0

                    if ismolin:
                        natms += 1

                        atmix = int(line[15:20].lstrip().rstrip())

                        # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                        #      ", atmid = "+str(atmix)+"\n")

                        latm = line[20:].split()

                        # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                        #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i])+"\n")

                        atype = line[5:10].strip()
                        aname, aindx = line[10:20].strip().split()

                        #mlast = len(mols.items)-1
                        #mols.items[mlast].addItem(Atom(aname, atype, aindx=aindx, arvec=[float(latm[0]), float(latm[1]), float(latm[2])]))
                        mols.items[mlast].addItem(Atom(aname, atype, aindx=natms, arvec=[float(latm[0]), float(latm[1]), float(latm[2])]))
                        print(f"Read-in:  {mols.items[mlast].items[len(mols.items[mlast].items)-1]}")

                        #mlast = len(mols_in)-1
                        #mols_in[mlast].addItem(Atom(aname, atype, aindx=aindx, arvec=[float(latm[0]), float(latm[1]), float(latm[2])]))
                        #print(f"Read-in:  {mols_in[mlast].items[len(mols_in[mlast].items)-1]}")

                elif resnm == resname and (resid == 0 or resix == resid):

                    if natms == 0:
                        #mols_in.append(Molecule(resid, resname, 'input'))
                        mols.addItem(Molecule(resid, resname, 'input'))
                        molnm.append(resnm)
                        mmols += 1

                    natms += 1

                    atmix = int(line[15:20].lstrip().rstrip())

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", atmid = "+str(atmix)+"\n")

                    latm = line[20:].split()

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[0][i])+"\n")

                    atype = line[5:10].strip()
                    aname, aindx = line[10:20].strip().split()

                    mlast = len(mols.items)-1
                    mols.items[mlast].addItem(Atom(aname, atype, aindx=natms, arvec=[float(latm[0]), float(latm[1]), float(latm[2])]))
                    #mols.items[mlast].addItem(Atom(aname, atype, aindx=aindx, arvec=[float(latm[0]), float(latm[1]), float(latm[2])]))
                    print(f"Read-in:  {mols.items[mlast].items[len(mols.items[mlast].items)-1]}")

                    #mlast = len(mols_in)-1
                    #mols_in[mlast].addItem(Atom(aname, atype, aindx=aindx, arvec=[float(latm[0]), float(latm[1]), float(latm[2])]))
                    #print(f"Read-in:  {mols_in[mlast].items[len(mols_in[mlast].items)-1]}")
            if mmols > 0:
                mnmol[0] = mmols  # .append(mmols)
                if natms > 0 :
                    mnatm.append(natms)
                natms = sum(mnatm)

                # print("read_mol_gro():: Read-in atms_inp of "+str(len(atms))+" item(s) & axyz_inp of "+\
                #       str(len(axyz))+" item(s) x "+str(axyz[len(axyz)-1])+"\n")
                print("read_mol_gro():: Read-in Mmols = " + str(mmols) + ", Matms = " + str(
                    mnatm) + ", MolNames = " + str(molnm) + "\n")
                # sys.exit(2)
            else:
                print(
                    "read_mol_gro():: Read-in Mmols = " + str(mmols) + ", no molecule '" + resname + "' with resid in " + str(
                        resids) + " found - FULL STOP! \n")
                sys.exit(2)

            line = self._fio.readline().rstrip()
            lbox = line.split()
            box.append(float(lbox[0]))
            box.append(float(lbox[1]))
            box.append(float(lbox[2]))
            # arrange for abnormal EOF handling
            if self._lnum != nrems + matms + 1:
                ierr = 1
                print("Oops! Unexpected EOF or format in '" + self._fname + "' (line " + \
                      str(self._lnum + 1) + ") - FULL STOP!!!\n")
                sys.exit(4)
        else:  # self._lnum != nrems+1
            ierr = 1
            print("Oops! Unexpected EOF or empty line in '" + self._fname + "' (line " + \
                  str(self._lnum + 1) + ") - FULL STOP!!!\n")
            sys.exit(4)

        if ierr == 0:
            #mols.items = mols_in
            #for id in range(len(mols_in)):
            #    mols.items.append(mols_in[id])
            print("File '" + self._fname + "' successfully read: lines = " + str(self._lnum) + \
                  " & natms = " + str(natms) + "\n")

        return (ierr == 0)
    ### NEED TO REFACTOR - ??? ###

    def readInMol(self, rems, atms, axyz, box, resname='MOL', resid=1):
    ### NEED TO REFACTOR - ??? ###
        if not self._is_rmode:
            print("Oops! Wrong mode '" + self._fmode + "' for reading file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if not self._is_open:
            self.open()
            print("Ready for reading GRO file '" + self._fname + "' ...")
        print("Reading GRO file '" + self._fname + "' from line # " + str(self._lnum) + "...")
        if self._lnum == 0:
            line = self._fio.readline().strip()
            self._remark = line
            self._lnum += 1
            print("GRO title: '" + self._remark + "'\n")
            rems.append(line)
        line = self._fio.readline().strip()
        self._lnum += 1
        control = line.split()
        matms = int(control[0])
        #print("Stopped reading GRO file '" + self._fname + "' at line # " + str(self._lnum) + " ...")

        ierr  = 0
        nrems = 1
        natms = 0
        mmols = 0
        resip = 0
        resix = 0
        resnp = "nomol"
        resnm = "nomol"

        # arrange for abnormal EOF handling
        if self._lnum == nrems + 1:
            for i in range(matms):
                # do not lstrip here - relaying on field widths in GRO files!
                line = self._fio.readline().rstrip()
                if not line:  # or len(line.split())!=4 :
                    break
                self._lnum += 1

                resip = resix
                resix = int(line[0:5].lstrip().rstrip())
                resnp = resnm
                resnm = line[5:10].lstrip().rstrip()

                # print("Read-in resix = "+str(resix)+", resnm = "+resnm+"\n")

                if mnmol[0] > 1 or resname == 'ANY':

                    if resnm != resnp or resix != resip:
                        # new molecular species found in input
                        if mmols > 0:
                            # more than one molecular species found
                            atms.append([])
                            axyz.append([] * 3)
                            # axyz[mmols].append([]*3)
                            mnatm.append(natms)
                            natms = 0
                        molnm.append(resnm)
                        mmols += 1

                    natms += 1
                    atms[mmols - 1].append(line[10:15].lstrip().rstrip())
                    atmix = int(line[15:20].lstrip().rstrip())

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", atmid = "+str(atmix)+"\n")

                    latm = line[20:].split()
                    axyz[mmols - 1].append([float(latm[0]), float(latm[1]), float(latm[2])])

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i])+"\n")

                elif resnm == resname and (resid == 0 or resix == resid):

                    if natms == 0:
                        molnm.append(resnm)
                        mmols += 1

                    natms += 1
                    atms[0].append(line[10:15].lstrip().rstrip())
                    atmix = int(line[15:20].lstrip().rstrip())

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", atmid = "+str(atmix)+"\n")

                    latm = line[20:].split()
                    axyz[0].append([float(latm[0]), float(latm[1]), float(latm[2])])

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                    #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i])+"\n")
            if mmols > 0:
                mnmol[0] = mmols  # .append(mmols)
                mnatm.append(natms)
                natms = sum(mnatm)

                #             print("read_mol_gro():: Read-in atms_inp of "+str(len(atms))+" item(s) & axyz_inp of "+str(len(axyz))+\
                #                   " item(s) x "+str(axyz[len(axyz)-1])+"\n")
                print("read_mol_gro():: Read-in Mmols = " + str(mmols) + ", Matms = " + str(
                    mnatm) + ", MolNames = " + str(molnm) + "\n")
                # sys.exit(2)
            else:
                print(
                    "read_mol_gro():: Read-in Mmols = " + str(mmols) + ", no molecule '" + resname + "' with resid = " + str(
                        resid) + " found - FULL STOP! \n")
                sys.exit(2)

            line = self._fio.readline().rstrip()
            lbox = line.split()
            box.append(float(lbox[0]))
            box.append(float(lbox[1]))
            box.append(float(lbox[2]))
            # arrange for abnormal EOF handling
            if self._lnum != nrems + matms + 1:
                ierr = 1
                print("Oops! Unexpected EOF or format in '" + self._fname + "' (line " + \
                      str(self._lnum + 1) + ") - FULL STOP!!!\n")
                sys.exit(4)
        else:  # self._lnum != nrems+1
            ierr = 1
            print("Oops! Unexpected EOF or empty line in '" + self._fname + "' (line " + \
                  str(self._lnum + 1) + ") - FULL STOP!!!\n")
            sys.exit(4)
        if ierr == 0:
            print("File '" + self._fname + "' successfully read: lines = " + str(self._lnum) + \
                  " & natms = " + str(natms) + "\n")

        return (ierr == 0)
    ### NEED TO REFACTOR - ??? ###

    def writeFrom(self, rem, gbox, atms, axyz, nmols, matms, res='MOL'):
    ### NEED TO REFACTOR - ??? ###
        if not self._is_wmode:
            print("Oops! Wrong mode '" + self._fmode + "' for writing file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if not self._is_open:
            self.open()
            print("Ready for writing GRO file '" + self._fname + "' ...")
        print("Writing GRO file '" + self._fname + "' from line # " + str(self._lnum) + "...")
        ierr   = 0
        nlines = 0
        natms  = 0
        nout   = matms * nmols
        is_fin = False
        for k in range(nmols):
            resid = k + 1
            if resid == 1:
                print("Writing molecule " + str(resid) + res + " into GRO file '" + self._fname + "' ...")
                self._fio.write(rem + "\n")
                self._fio.write(str(nout) + "\n")
                nlines += 2
                rem = None
            elif resid < 10 or (resid < 100 and resid % 10 == 0) or (resid < 1000 and resid % 100 == 0) or (
                    resid % 1000 == 0):
                print("Appending molecule " + str(resid) + res + " to GRO file '" + self._fname + "' ...")

            nbeg = k * matms
            nend = nbeg + matms

            for i in range(matms):
                itot = i + nbeg
                iprn = (itot + 1) % 100000
                line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, res, atms[itot], iprn) + \
                       ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[itot]))
                self._fio.write(line + "\n")
                nlines += 1
                natms += 1

                # print("File '"+self._fname+"' : successfully written n_lines = "+str(nlines)+ \
                #      " : n_mols = " + str(int(natms/matms)) + " & n_atms = "+str(natms)+" / "+str(nout)+"\n")

            if k == nmols - 1:
                self._fio.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")
                is_fin = True

        if ierr == 0 and is_fin:
            print("File '" + self._fname + "' successfully written: n_lines = " + str(nlines) + \
                  " : n_mols = " + str(int(natms / matms)) + " & n_atms = " + str(natms) + " / " + str(nout) + "\n")
        return (ierr == 0)
    ### NEED TO REFACTOR - ??? ###

    def writeFromM(self, rem, gbox, atms, axyz):
    ### NEED TO REFACTOR - ??? ###
        if not self._is_wmode:
            print("Oops! Wrong mode '" + self._fmode + "' for writing file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if not self._is_open:
            self.open()
            print("Ready for writing GRO file '" + self._fname + "' ...")
        print("Writing GRO file '" + self._fname + "' from line # " + str(self._lnum) + "...")
        imols = mnmol[0]
        mmols = mnmol[len(mnmol) - 1]
        nout  = 0
        for m in range(imols):
            nout += len(atms[m])
        ierr  = 0
        nlines = 0
        natms  = 0
        resid  = 0
        is_fin = False
        for m in range(imols):
            matms = mnatm[m]
            nmols = int(len(atms[m]) / matms)
            resnm = molnm[m]
            for k in range(nmols):
                resid += 1
                if resid == 1:
                    print("Writing molecule " + str(resid) + resnm + " into GRO file '" + self._fname + "' ...")
                    self._fio.write(rem + "\n")
                    self._fio.write(str(nout) + "\n")
                    nlines += 2
                    rem = None
                elif resid < 10 or (resid < 100 and resid % 10 == 0) or \
                        (resid < 1000 and resid % 100 == 0) or (resid % 1000 == 0) or resid == mmols:
                    print("Appending molecule " + str(resid) + resnm + " to GRO file '" + self._fname + "' ...")

                nbeg = k * matms

                for i in range(matms):
                    itot = i + nbeg
                    nlines += 1
                    natms += 1
                    iprn = natms % 100000
                    line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm, atms[m][itot], iprn) + \
                           ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[m][itot]))
                    self._fio.write(line + "\n")

                    # print("File '"+self._fname+"' : successfully written n_lines = "+str(nlines)+ \
                    #      " : n_mols = " + str(resid) + " & n_atms = "+str(natms)+" / "+str(nout)+"\n")

                if resid == mmols:
                    self._fio.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")
                    nlines += 1
                    is_fin = True

        if ierr == 0 and is_fin:
            print("File '" + self._fname + "' successfully written: lines = " + str(nlines) + \
                  " : n_mols = " + str(resid) + " & n_atms = " + str(natms) + " / " + str(nout) + "\n")
        return (ierr == 0)
    ### NEED TO REFACTOR - ??? ###

    def writeOutMols(self, rem, gbox, mols):
    ### NEED TO REFACTOR - ??? ###
        if not self._is_wmode:
            print("Oops! Wrong mode '" + self._fmode + "' for writing file '" + self._fname + "' - FULL STOP!!!")
            sys.exit(1)
        if not self._is_open:
            self.open()
            print("Ready for writing GRO file '" + self._fname + "' ...")
        print("Writing GRO file '" + self._fname + "' from line # " + str(self._lnum) + "...")

        imols = len(mols)                    # mnmol[0] - number of molecule types / sets of unique molecules
        mmols = sum(len(ms) for ms in mols)  # mnmol[len(mnmol) - 1] - total number of molecules in all sets

        nout = 0  # total number of atoms to output
        for mts in mols:
            for mol in mts:
                nout += len(mol)

        ierr  = 0
        nlines = 0
        natms  = 0
        resid  = 0
        is_fin = False
        for m in range(imols):
            matms = len(mols[m][0])  # mnatm[m] - number of atoms per molecule of type m
            nmols = len(mols[m])     # int(len(atms[m]) / matms) - number of molecules of type / in set m
            for k in range(nmols):
                resnm = mols[m][k].name  # molnm[m] - name of molecules of type m / in set m
                resid += 1
                if resid == 1:
                    print("Writing molecule " + str(resid) + resnm + " into GRO file '" + self._fname + "' ...")
                    self._fio.write(rem + "\n")
                    self._fio.write(str(nout) + "\n")
                    nlines += 2
                    rem = None
                elif resid < 10 or (resid < 100 and resid % 10 == 0) or \
                    (resid < 1000 and resid % 100 == 0) or (resid % 1000 == 0) or resid == mmols:
                    print("Appending molecule " + str(resid) + resnm + " to GRO file '" + self._fname + "' ...")

                for i in range(matms):
                    nlines += 1
                    natms += 1
                    iprn = natms % 100000

                    #rvec = mols[m][k][i].rvec.arr3() + npy.array(gbox)*0.5
                    rvec = mols[m][k][i].rvec + gbox*0.5
                    line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm, mols[m][k][i].name, iprn) + \
                           ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))

                    self._fio.write(line + "\n")

                    # print("File '"+self._fname+"' : successfully written n_lines = "+str(nlines)+ \
                    #      " : n_mols = " + str(resid) + " & n_atms = "+str(natms)+" / "+str(nout)+"\n")

                if resid == mmols:
                    self._fio.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")
                    nlines += 1
                    is_fin = True

        if ierr == 0 and is_fin:
            print("File '" + self._fname + "' successfully written: lines = " + str(nlines) + \
                  " : n_mols = " + str(resid) + " & n_atms = " + str(natms) + " / " + str(nout) + "\n")
        return (ierr == 0)
    ### NEED TO REFACTOR - ??? ###

    def __del__(self):
        self._fio.close()
