"""
.. module:: protospecies
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction classes for atoms, molecules and sets thereof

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

import os, sys, re #, yaml
import importlib.util

from math import sqrt, sin, cos #, acos
from numpy import array, dot, sum #, cross, random, double
from numpy.linalg import norm

from basics.globals import TINY, Pi, InvM1
from basics.functions import vec_align_matrix
from basics.mendeleyev import Chemistry
from stage.protovector import Vec3


class Atom(object):

    # def __init__(self, aname='none', atype='none', amass=1.0, achrg=0.0, arvec=Vec3D(0.0, 0.0, 0.0)):
    def __init__(self, aname='none', atype='none', amass=1.0, achrg=0.0, aindx=-1, arvec=None, be_verbose=False):
        self.name = aname
        self.type = atype
        self.mass = amass
        self.chrg = achrg
        self.indx = aindx
        self.rvec = None
        self.setRvec(arvec, be_verbose)

    def __del__(self):
        del self.rvec

    def __repr__(self):
        return '{self.__class__.__name__} => {{ index: {self.indx}, name: \'{self.name}\', type: \'{self.type}\', '\
               'mass: {self.mass}, charge: {self.chrg}; rvec: {self.rvec} }}'.format(self=self)

    def copy(self):
        return Atom(self.name, self.type, self.mass, self.chrg, self.indx, self.rvec)

    def setIndex(self, aindx: int):
        self.indx = aindx

    def getIndex(self):
        return self.indx

    def setName(self, aname: str):
        self.name = aname

    def getName(self):
        return self.name

    def setType(self, atype: str):
        self.type = atype

    def getType(self):
        return self.type

    def setMass(self, amass: float):
        self.mass = amass

    def getMass(self):
        return self.mass

    def setCharge(self, achrg: float):
        self.chrg = achrg

    def getCharge(self):
        return self.chrg

    # def setRvec(self, arvec: [] * 3):
    #    self.rvec = Vec3(arvec[0], arvec[1], arvec[2])

    def setRvec(self, arvec=None, be_verbose=False):
        if arvec is not None:
            if isinstance(arvec,Vec3):
                self.rvec = arvec.copy()
            elif isinstance(arvec,list) and len(arvec) == 3:
                self.rvec = Vec3(arvec[0], arvec[1], arvec[2])
            else:
                try:
                    iterator = iter(arvec)
                except TypeError:
                    print(f"{self.__class__.__name__}.setRvec(): Attempted to assign rvec='scalar' "
                          f"to atom - skipped!")
                else:
                    print(f"{self.__class__.__name__}.setRvec(): Attempted to assign rvec=[]*{len(arvec)} "
                          f"to atom - use list [float, float, float] or Vec3(float, float, float)")
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvec(): Attempted to assign rvec=None "
                  f"to atom '{self.name}' - skipped!")

    def getRvec(self, be_verbose=False):
        if self.rvec is None and be_verbose:
            print(f"{self.__class__.__name__}.getRvec(): position vector not set yet - skipped!")
        return self.rvec

# end of class Atom


class AtomSet(Atom):

    # def __init__(self, aname='none', atype='none', amass=1.0, achrg=0.0, arvec=Vec3(0.0, 0.0, 0.0)):
    def __init__(self, aname='none', atype='none', amass=0.0, achrg=0.0, nitems=0,
                 atoms=None, arvecs=None, be_verbose=False):
        self.name = aname
        self.type = atype
        self.mass = 0.0
        self.chrg = 0.0
        self.rvec = None
        self.nitems = 0
        self.items = []

        if atoms is not None:
            try:
                iterator = iter(atoms)
            except TypeError:  # non-iterable => add just one atom if it qualifies
                if isinstance(atoms, Atom):
                    self.items.append(atoms.copy())
            else:
                if isinstance(atoms[0], Atom):
                    for i in range(len(atoms)):
                        self.items.append(atoms[i].copy())
        elif arvecs is not None:
            if isinstance(arvecs, Vec3) or ( isinstance(arvecs, list) and
               len(arvecs)==3 and isinstance(arvecs[0], float) ):  # add just one atom if arvecs qualifies
                self.items.append(Atom(aname, atype, amass, achrg, aindx=0, arvec=arvecs, be_verbose=be_verbose))
            elif isinstance(arvecs, list) and ( isinstance(arvecs[0], Vec3) or
                (isinstance(arvecs[0], list) and len(arvecs[0])==3 and isinstance(arvecs[0][0], float)) ):
                if nitems > len(arvecs) : nitems = len(arvecs)
                for i in range(nitems):  # create a set of same atoms at different positions
                    self.items.append(Atom(aname, atype, amass, achrg, aindx=i, arvec=arvecs[i], be_verbose=be_verbose))
        else:  # create a set of same atoms with unspecified positions
            for i in range(nitems):
                self.items.append(Atom(aname, atype, amass, achrg, aindx=i, be_verbose=be_verbose))
        self.nitems = len(self.items)
        mass = 0.0
        chrg = 0.0
        ntot = 0
        rcur = Vec3()
        for i in range(self.nitems):
            if isinstance(self.items[i].rvec, Vec3):
                rcur = rcur + self.items[i].rvec * self.items[i].mass
                mass += self.items[i].mass
                chrg += self.items[i].chrg
                ntot += 1
            elif be_verbose:
                print(f"{self.__class__.__name__}.init('{aname}'): atom '{self.items[i].name}' "
                      f"does not have rvec assigned - skipped!")
        if ntot < self.nitems and be_verbose:
            print(f"{self.__class__.__name__}.init('{aname}'): {self.nitems-ntot} atoms are incomplete!")
        if mass > 0.0:
            rcur = rcur / mass
        elif be_verbose:
            print(f"{self.__class__.__name__}.init('{aname}'): atom masses sum up to zero!")
        self.mass = mass
        self.chrg = chrg
        super(AtomSet, self).__init__(self.name, self.type, self.mass, self.chrg, aindx=0,
                                      arvec=rcur, be_verbose=be_verbose)
        self.bone_beg = 0
        self.bone_end = self.nitems-1

    def __del__(self):
        while len(self.items) > 0:
            del self.items[len(self)-1]
        del self.items
        del self.rvec

    def getBoneBeg(self, ib : int = 0):
        return self.bone_beg

    def getBoneEnd(self, ib : int = 0):
        return self.bone_end

    def setBoneBeg(self, ib : int = 0):
        if -1 < ib < len(self.items):
            self.bone_beg = ib
        else:
            self.bone_beg = 0

    def setBoneEnd(self, ie : int = 0):
        if -1 < ie < len(self.items):
            self.bone_end = ie
        else:
            self.bone_end = len(self.items) - 1

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        return self.items[i]

    def copy(self):
        return AtomSet(self.name, self.type, self.mass, self.chrg, self.nitems, self.items)

    def addItem(self, atom: Atom, do_refresh=True) -> None: #*args, **keys):
        self.items.append(atom) #(*args, **keys)
        self.nitems = len(self.items)
        if do_refresh:
            self.rvec *= self.mass
            self.mass += atom.mass
            self.chrg += atom.chrg
            self.rvec += atom.rvec * atom.mass
            self.rvec /= self.mass

    def popItem(self, indx: int, do_refresh=True): #*args, **keys):
        self.nitems = len(self.items)
        if do_refresh and self.nitems > 0:
            atom = self.items[indx]
            self.rvec *= self.mass
            self.mass -= atom.mass
            self.chrg -= atom.chrg
            self.rvec -= atom.rvec * atom.mass
            self.rvec /= self.mass
        self.nitems -= 1
        return self.items.pop(indx) #(*args, **keys)

    def __delslice__(self, i, j, do_refresh=True, be_verbose=True):  # not the most efficient way (for the time being)
        if j < len(self.items)-1 and i < j:
            for k in range(len(self.items[i:j+1])):
                self.popItem(i, do_refresh)
        elif be_verbose:
            print(f"{self.__class__.__name__}.delslice(): cannot remove items [{i}:{j}] "
                  f"outside range [0,{len(self.items)-1}] - skipped!" )

    def setMass(self, amass=None) -> None:
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for atom in self.items:
                self.mass += atom.mass

    def getMass(self, isupdate=False):
        if isupdate:
            self.setMass()
        return self.mass

    def setCharge(self, achrg=None) -> None:
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for atom in self.items:
                self.chrg += atom.chrg

    def getCharge(self, isupdate=False):
        if isupdate:
            self.setCharge()
        return self.chrg

    def refresh(self) -> None:
        #self.rvec[0] = 0.0
        #self.rvec[1] = 0.0
        #self.rvec[2] = 0.0
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            for atom in self.items:
                self.mass += atom.mass
                self.chrg += atom.chrg
                self.rvec += atom.rvec * atom.mass
            self.rvec = self.rvec / self.mass

    def updateRvec(self) -> None:
        # self.rvec[0] = 0.0
        # self.rvec[1] = 0.0
        # self.rvec[2] = 0.0
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            for atom in self.items:
                self.mass += atom.mass
                self.rvec += atom.rvec * atom.mass
            self.rvec = self.rvec / self.mass

    def getRvec(self, isupdate=False):
        if isupdate:
            self.updateRvec()
        return self.rvec

    def getRvecBetween(self, i: int, j: int, be_verbose=False):
        rvec = None  # Vec3()
        lmax = len(self.items)
        if -1 < j < lmax and -1 < i < lmax:
            rvec = self.items[j].getRvec(be_verbose) - self.items[i].getRvec(be_verbose)
        elif be_verbose:
            print(f"{self.__class__.__name__}.getRvecBetween(): cannot calculate Rvec between items {i} & {j} "
                  f"outside range [0,{len(self.items)-1}] - skipped!" )
        return rvec

    def getBoneRvec(self, be_verbose=False):
        rvec = None  # Vec3()
        if len(self.items) > 0:
            rvec = self.items[self.bone_end].getRvec(be_verbose) - self.items[self.bone_beg].getRvec(be_verbose)
        elif be_verbose:
            print(f"{self.__class__.__name__}.getBoneRvec(): no items set yet"
                  f" - skipped!" )
        return rvec

    def setRvecAt(self, arvec=None, be_verbose=False) -> None:
        if isinstance(arvec, Vec3):
            rcur = Vec3()
            if isinstance(self.rvec,Vec3):
                rcur = self.rvec
            super(AtomSet, self).setRvec(arvec, be_verbose)
            rcur = self.rvec - rcur
            for i in range(len(self.items)):
                self.items[i].rvec += rcur
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvecAt(): The input (list?) does not qualify "
                  f"as Vec3(float, float, float) - skipped!")

    def setRvecFor(self, aindx, arvec=None, be_verbose=False) -> None:
        if isinstance(arvec, Vec3):
            if isinstance(self.items[aindx].rvec, Vec3):
                self.items[aindx].setRvec(arvec, be_verbose)
                self.updateRvec()
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvecFor(): The input for atom # {aindx} "
                  f"does not qualify as Vec3(float, float, float) - skipped!")

    def setRvecsFor(self, first, last, arvecs=None, be_verbose=False) -> None:
        if isinstance(arvecs, list) and len(arvecs) >= (last - first + 1) and isinstance(arvecs[0], Vec3):
            for i in range(last - first + 1):
                self.items[first + i].setRvec(arvecs[i], be_verbose)
            self.updateRvec()
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvecsFor(): The input for atoms # {first} ... {last} "
                  f"does not qualify as [Vec3(float, float, float)]*{last-first+1} - skipped!")

    def __repr__(self):
        #return "{self.__class__.__name__} => {{ ids: {self.items[0].indx} ... {self.items[self.nitems-1].indx}, " \
        return "{self.__class__.__name__} => {{ name: '{self.name}', type: '{self.type}', " \
               "mass: {self.mass}, charge: {self.chrg}, nitems: {self.nitems}; rvec: {self.rvec} }}".format(self=self)

# end of class AtomSet


class Molecule(AtomSet):

    def __init__(self, mindx: int = 0, *args, **keys):
        super(Molecule, self).__init__( *args, **keys)
        # AB: molecule index (in a Molecule set)
        self.indx = mindx
        # AB: backbone topology
        self.smileTop = None
        self.bonesTop = None
        self.bonesBnd = []
        self.bonesAng = []
        self.bonesDih = []
        # AB: total topology
        self.topology = None
        self.totalBnd = []
        self.totalAng = []
        self.totalDih = []
        # AB: atom indices (deprecate?)
        self.heavyIDs = []
        self.totalIDs = {}
        #self.name = super(Molecule, self).name
        #self.type = super(Molecule, self).type

    def __del__(self):
        super(Molecule,self).__del__()  # unresolved for class 'Object'
        # for reference:
        #while len(self.items) > 0:
        #    del self.items[len(self)-1]
        #del self.items
        #del self.rvec

    # *** MARIAM's code (amended by Andrey, still needs testing!) - START ***

    def guessBondsFromDistances(self, crdScale: float = 1.0):
        #class_method = f"{self.__class__.__name__}.guessBondsFromDistances()"
        class_method = f"{self.guessBondsFromDistances.__qualname__}()"

        atomRvecs = []
        atomElems = []
        atomValen = []
        atomBonds = []
        atomGroup = []
        molBonds = []

        listBonds = list(Chemistry.ebonds.items())
        listAtomDist = [(list(eb)[1]['atoms'], list(eb)[1]['dist'], list(eb)[1]['rank']) for eb in listBonds]
        dictValences = dict(((eb)[0], (eb)[1]['valency']) for eb in list(Chemistry.etable.items()))
        distMax = max([adist[1] for adist in listAtomDist])

        # print(f"\n{class_method}: "
        #      f"listAtomDist ({len(listAtomDist)}) = {distMax} ", *listAtomDist, sep='\n')
        # print(f"\n{class_method}: "
        #      f"dictValences ({len(dictValences)}) =\n", array(dictValences))
        # print(f"\n{class_method}: "
        #      f"atomGroup ({len(atomGroup)}) = ", *atomGroup, sep='\n')
        # sys.exit(0)

        for atom in self.items:
            atomName = re.sub(r'[0-9]', '', atom.getName())
            atomElem = atomName
            bondElem = ''
            if len(atomName) > 1:
                atomElem = atomName[:2]
                bondElem = atomName[2:]
                if atomElem not in dictValences:
                    atomElem = atomName[0]
                    bondElem = atomName[1:]
                    if atomElem not in dictValences:
                        print(f"\n{class_method}: "
                              f"Atom element '{atomElem}' (in atom name '{atomName}') "
                              f"is not recognised (not based on chemical element?) "
                              f"- bond assignment failed!")
                        return
                if len(bondElem) > 1 and bondElem not in dictValences:
                    print(f"\n{class_method}: "
                          f"Bond element '{bondElem}' (in atom name '{atomName}') "
                          f"is not recognised (not based on chemical element?) "
                          f"- bond assignment failed!")
                    return
            atomRvecs.append(atom.getRvec())
            atomElems.append(atomElem)
            atomValen.append(dictValences[atomElem])
            atomGroup.append([])
            atomBonds.append(0)

        # AB: Assigning bonds between atoms based purely on distances between them,
        # and finding the best match among the known standard bond distances.
        # The procedure also allows for assigning bond ranks based on the same criteria.
        #
        # NOTE: The assumption here is that non-bonded atom pairs are not found within
        # the range of standard bond distances, otherwise misnomer bonds are included!

        distMax = 2.7
        distVar = 0.1  # for CTAB10 from CHARMM-GUI (to include the lengthy 'N-C(H2)' bond)
        # distVar = 0.055 # for SDS from CHARMM-GUI (to exclude the misnomer 'O-O' bond)
        for ia1 in range(len(self.items) - 1):
            pairDist1 = [pdist for pdist in listAtomDist if atomElems[ia1] == pdist[0][0]]
            for ia2 in range(ia1 + 1, len(self.items)):
                pairList2 = [pdist for pdist in pairDist1 if atomElems[ia2] == pdist[0][1]]
                pairDist2 = [pdist[1] for pdist in pairDist1 if atomElems[ia2] == pdist[0][1]]
                if len(pairDist2) > 0:
                    dist12 = self.getBondDist(ia1, ia2)*10. #crdScale
                    distMax = max(pairDist2) + distVar
                    distMin = min(pairDist2) - distVar
                    if distMin < dist12 < distMax:
                        brank = 1.0
                        minVar = 10.0
                        for pdist in pairList2:
                            var12 = abs(dist12 - pdist[1])
                            if var12 < minVar:
                                minVar = var12
                                brank = float(pdist[-1])
                        atomGroup[ia1].append(
                            [ia1, ia2, dist12, atomElems[ia1], atomElems[ia2], brank, distMin, distMax, minVar])
                        # atomGroup[ia2].append([ia2,ia1,dist12,atomElems[ia2],atomElems[ia1],brank,distMin, distMax, minVar])
                        molBonds.append([(ia1, ia2), -1, brank, (atomElems[ia1], atomElems[ia2])])

        # print(f"\n{class_method}: "
        #       f"atomGroup ({len(atomGroup)}) = ", *atomGroup, sep='\n')

        #print(f"\n{class_method}: atomGroup ({len(atomGroup)}) =")

        # for agrp0 in atomGroup:
        for iagrp0 in range(len(atomGroup)):
            agrp0 = atomGroup[iagrp0]

            # AB: Attempted indentifying and excluding misnomer bonds based on atom valencies
            # - does not work in general (without info on charged atoms, like 'N+' or 'O-')!
            #
            # print(f"\nCheck atomValen[{iagrp0}]: {atomValen[iagrp0]}")
            # maxVal = max([ abs(val) for val in atomValen[iagrp0] ])
            # branks = sum([ agrp[5] for agrp in agrp0 ])
            # if branks > maxVal:
            #     distVars0 = [ agrp[-1] for agrp in agrp0 ]
            #     distVarsN = sorted(distVars0)
            #     agrpN = []
            #     bsumN = 0
            #     for idv in range(len(distVarsN)):
            #         dvar = distVarsN[idv]
            #         iagr = distVars0.index(dvar)
            #         bsumN += agrp0[iagr][5]
            #         if bsumN <= maxVal:
            #             agrpN.append(agrp0[iagr])
            #         elif (bsumN - maxVal) == 2:
            #             bsumN += 1 - agrp0[iagr][5]
            #             agrpN.append(agrp0[iagr])
            #             ia1 = iagrp0
            #             ia2 = agrpN[-1][1]
            #             agrpN[-1][5] = 1
            #             pairDist12 = [ plist[1] for plist in listAtomDist
            #             #pairList1 = [ plist for plist in listAtomDist
            #                           if  atomElems[ia1] == plist[0][0]
            #                           and atomElems[ia2] == plist[0][1]
            #                           and plist[-1]==1 ][0]
            #             #print(f"\nCheck pairDist12[{iagrp0}]: {pairList1}")
            #             #pdistN = pairList1[1]
            #             print(f"\nCheck pairDist12[{iagrp0}]: {pairDist12}")
            #             pdistN = pairDist12
            #             agrpN[-1][-1] = abs(pdistN - agrpN[-1][2])
            #             print(''.join('{:>5}{:>5}{:>8.3f}{:>5}{:>5}{:>5}{:>8.3f}{:>8.3f}{:>8.3f}'.format(*agrpN[-1]))
            #                   +' {:>5}'.format(bsumN) + ' (new) ')
            #
            #     bsumN = sum([ agrp[5] for agrp in agrpN ])
            #     if bsumN == maxVal:
            #         atomGroup[iagrp0] = agrpN
            #         for agrp1 in atomGroup[iagrp0]:
            #             print(''.join('{:>5}{:>5}{:>8.3f}{:>5}{:>5}{:>5}{:>8.3f}{:>8.3f}{:>8.3f}'.format(*agrp1))
            #                   + ' {:>5}'.format(bsumN) + ' (updated) ')

            # agrp0 = atomGroup[iagrp0]
            bsum = 0
            # for agrp1 in agrp0:
            for iagrp1 in range(len(agrp0)):
                agrp1 = atomGroup[iagrp0][iagrp1]
                bsum += agrp1[5]
                #print(''.join('{:>5}{:>5}{:>8.3f}{:>5}{:>5}{:>5}{:>8.3f}{:>8.3f}{:>8.3f}'.format(*agrp1))
                #      + ' {:>5}'.format(bsum))

        # print(f"\n{class_method}: "
        #      f"Found atom groups ({len(atomGroup)}) = ", *atomGroup, sep='\n')

        print(f"\n\n{class_method}: "
              f"Found bonds ({len(molBonds)}) = ", *molBonds, sep='\n')
    # end of guessBondsFromDistances()

    # *** MARIAM's code (refactored by Andrey) - START ***

    def guessBondsFromAtomNames(self, crdScale: float = 1.0):
        #class_method = f"{self.__class__.__name__}.guessBondsFromAtomNames()"
        class_method = f"{self.guessBondsFromAtomNames.__qualname__}()"

        atomNames = []
        atomRvecs = []
        atomElems = []
        atomValen = []
        atomBonds = []
        # atomGroup = []
        molGroups = []
        molBonds = []

        listBonds = list(Chemistry.ebonds.items())
        listAtomDist = [(list(eb)[1]['atoms'], list(eb)[1]['dist'], list(eb)[1]['rank']) for eb in listBonds]
        dictValences = dict(((eb)[0], (eb)[1]['valency']) for eb in list(Chemistry.etable.items()))
        distMax = max([adist[1] for adist in listAtomDist])

        # print(f"\n{class_method}: "
        #      f"listAtomDist ({len(listAtomDist)}) = {distMax} ", *listAtomDist, sep='\n')
        # print(f"\n{class_method}: "
        #      f"dictValences ({len(dictValences)}) =\n", array(dictValences))
        # print(f"\n{class_method}: "
        #      f"atomGroup ({len(atomGroup)}) = ", *atomGroup, sep='\n')
        # sys.exit(0)

        # AB: collecting atom details into lists
        for atom in self.items:
            atomNames.append(atom.getName())
            atomName = re.sub(r'[0-9]', '', atom.getName())
            atomElem = atomName
            bondElem = ''
            if len(atomName) > 1:
                atomElem = atomName[:2]
                bondElem = atomName[2:]
                if atomElem not in dictValences:
                    atomElem = atomName[0]
                    bondElem = atomName[1:]
                    if atomElem not in dictValences:
                        print(f"\n{class_method}: "
                              f"Atom element '{atomElem}' (in atom name '{atomName}') "
                              f"is not recognised (not based on chemical element?) "
                              f"- bond assignment failed!")
                        return
                if len(bondElem) > 1 and bondElem not in dictValences:
                    print(f"\n{class_method}: "
                          f"Bond element '{bondElem}' (in atom name '{atomName}') "
                          f"is not recognised (not based on chemical element?) "
                          f"- bond assignment failed!")
                    return
            atomRvecs.append(atom.getRvec())
            atomElems.append(atomElem)
            atomValen.append(dictValences[atomElem])
            # atomGroup.append([])
            atomBonds.append(0)

        # AB: Indentifying bonded atomic groups within molecule:
        # one group per heavy atom (i.e. non-hydrogen) based on the assumption that
        # a heavy atom name (atomName) contains not only its element name (atomElem)
        # but also its bonded heavy atom element name (bondElem) pertaining to
        # the nearest preceding atom with that element name (bondElem).
        #
        # NOTE1: If the above assumption for naming heavy atoms is not satisfied,
        # then the routine will fail!
        #
        # NOTE2: Hydrogens are supposed to be bonded to the nearest preceding heavy atom
        # (most often carbon) and their 'indices' within the atom name include
        # the heavy atom index followed by the H-atom's 'local index' within the atomic group.
        #
        # NOTE3: The assumed convention does not allow for consistent (& generic) atom naming
        # within 'heavily branched' molecules, like lipids and fats (for example),
        # because heavy atoms with the same element name might be found on a branch
        # that starts on a heavy atom of the same chemical nature (element) found earlier.
        # So bonds will (potentially) only be attributed correctly within a branch,
        # but not for bonds connecting branches together (due to the 'nearest preceding' atom assumption)
        #
        # NOTE4: The distance criteria for bonding are only used here for 'chemical sanity' checks
        # TODO: possibly include also 'valency sanity' checks (but a charge on atom affects its valency!)

        prevElem = ''
        for iatm, gatomName in enumerate(atomNames):
            atomName = re.sub(r'[0-9]', '', gatomName)
            atomNums = re.sub('\D', '', gatomName)
            aprvNums = ''
            if iatm > 0:
                aprvNums = re.sub('\D', '', atomNames[iatm - 1])
            if atomNums == '':
                atomNums = 0
                aprvNums = -1
            elif aprvNums == '':
                aprvNums = -1
                atomNums = int(atomNums)
            else:
                atomNums = int(atomNums)
                aprvNums = int(aprvNums)

            for eb in listAtomDist:
                atomElem = atomName
                bondElem = ''
                if len(atomName) > 1:
                    atomElem = atomName[:2]
                    bondElem = atomName[2:]
                    if atomElem not in dictValences:
                        atomElem = atomName[0]
                        bondElem = atomName[1:]
                        if atomElem not in dictValences:
                            print(f"\n{class_method}: "
                                  f"Atom element '{atomElem}' (in atom name '{atomName}') "
                                  f"is not recognised (not based on chemical element?) "
                                  f"- bond assignment failed!")
                            return
                    if bondElem not in dictValences:
                        print(f"\n{class_method}: "
                              f"Bond element '{bondElem}' (in atom name '{atomName}') "
                              f"is not recognised (not based on chemical element?) "
                              f"- bond assignment failed!")
                        return
                if atomElem in eb[0]:
                    if prevElem == 'H':
                        aprvNums = int(str(aprvNums)[:-1])
                    if atomElem == 'H':
                        atomNums = int(str(atomNums)[:-1])
                    # print(f"\n{class_method}: Recognised "
                    #       f"atom {iatm} '{atomName}' -> '{atomElem}' + '{bondElem}' + '{str(atomNums)}' "
                    #       f"('{prevElem}' + '{str(aprvNums)}') ...")
                    if atomElem != 'H':
                        if bondElem == '':
                            if atomNums != aprvNums:
                                molGroups.append([])
                                molGroups[-1].append((iatm, atomElem))
                            else:
                                molGroups[-1].append((iatm, atomElem))
                            prevElem = atomElem
                            break
                        # elif bondElem == prevElem:
                        #    #prevElem = bondElem
                        #    molGroups[-1].append((iatm, atomElem))
                        else:
                            # molGroups.append([])
                            # molGroups[-1].append((iatm, atomElem))
                            # prevElem = atomElem
                            # if len(molGroups[-1]) > 0:
                            if len(molGroups) > 0:
                                # print(f"Looking for bondElem '{bondElem}' in molGroup = \n{molGroups}")
                                ielem = len(molGroups) - 1
                                isFound = False
                                for igr in range(len(molGroups)):
                                    ielem -= 1
                                    # print(f"ielem = {ielem} ...")
                                    if molGroups[ielem][0][1] == bondElem:
                                        isFound = True
                                        break
                                if isFound:
                                    molGroups[ielem].append((iatm, atomElem))
                                    molGroups.append([])
                                    molGroups[-1].append((iatm, atomElem))
                                    prevElem = bondElem
                            else:
                                molGroups.append([])
                                molGroups[-1].append((iatm, atomElem))
                                prevElem = atomElem
                        break
                    else:  # AB: the case of hydrogen
                        if atomNums >= aprvNums:
                            molGroups[-1].append((iatm, atomElem))
                            prevElem = atomElem
                            break
                        else:
                            molGroups.append([])
                            molGroups[-1].append((iatm, atomElem))
                            prevElem = atomElem
                            break
                    prevElem = atomElem

        # print(f"\n{class_method}: "
        #      f"Found atom groups 1 ({len(molGroups)}) = ",*molGroups, sep='\n')

        distMax = 2.7
        distVar = 0.1
        for igrp in range(len(molGroups)):
            group = molGroups[igrp]
            ilast = group[-1][0]
            hgrps = []
            for ig in range(igrp + 1):
                hgrps.append([grp for grp in molGroups[ig] if grp[1] != 'H'])
            # print(f"Non-H atoms passed for group {igrp}:", hgrps)
            igrps = []
            for ig in range(igrp + 1):
                igrps.extend([grp[0] for grp in hgrps[ig][:-1]])
            # print(f"Collected atoms passed for group {igrp}:", igrps)
            if molGroups[igrp][0][0] not in igrps:
                if igrp < len(molGroups) - 1:
                    group.append(molGroups[igrp + 1][0])

            ia1 = group[0][0]
            # for ia1 in range(len(self.items) - 1):
            pairDist1 = [pdist for pdist in listAtomDist if atomElems[ia1] == pdist[0][0]]
            # for ia2 in range(ia1 + 1, len(self.items)):
            for ig2 in range(1, len(group)):
                ia2 = group[ig2][0]
                pairList2 = [pdist for pdist in pairDist1 if atomElems[ia2] == pdist[0][1]]
                pairDist2 = [pdist[1] for pdist in pairDist1 if atomElems[ia2] == pdist[0][1]]
                if len(pairDist2) > 0:
                    dist12 = self.getBondDist(ia1, ia2)*10. #crdScale
                    distMax = max(pairDist2) + distVar
                    distMin = min(pairDist2) - distVar
                    brank = 1.0
                    if distMin < dist12 < distMax:
                        minVar = 10.0
                        for pdist in pairList2:
                            var12 = abs(dist12 - pdist[1])
                            if var12 < minVar:
                                minVar = var12
                                brank = float(pdist[-1])
                        molBonds.append([(ia1, ia2), -1, brank, (atomElems[ia1], atomElems[ia2])])
                    else:
                        molBonds.append([(ia1, ia2), -1, brank, (atomElems[ia1], atomElems[ia2])])
                        print(f"\n{class_method}: for atoms "
                              f"{ia1} '{atomElems[ia1]}' & {ia2} '{atomElems[ia2]}' "
                              f"distance = {dist12} is out of expected range: ({distMin},{distMax}) "
                              f"- assuming single bond (perhaps, check/ammend atom names etc!)")
                else:
                    print(f"\n{class_method}: for atoms "
                          f"{ia1} '{atomElems[ia1]}' & {ia2} '{atomElems[ia2]}' the putative bond list "
                          f"(pairDist2) = {pairDist2} is empty(?)")

        print(f"\n{class_method}: "
              f"Found atom groups 2 ({len(molGroups)}) = ", *molGroups, sep='\n')

        print(f"\n{class_method}: "
              f"Found bonds ({len(molBonds)}) =", *molBonds, sep='\n')
    # end of guessBondsFromAtomNames()

    # *** MARIAM's original code (only slightly amended by Andrey) - START ***

    def setSmlBonds(self, topology: list):
        #class_method = f"{self.__class__.__name__}.setSmlBonds()"
        class_method = f"{self.setSmlBonds.__qualname__}()"

        # MD: Obtaining bonds to hydrogen and their average distances
        allBonds = []
        inserts = 0
        bondCount = 0
        self.heavyIDs = []
        self.totalIDs = {}
        rankNms = {1: 's', 1.5: 'a', 2: 'd', 3: 't'}

        for mi in range(len(topology)):
            me = topology[mi]
            heavyAtm = mi + inserts
            hatoms = me[1]['hatoms']
            atmNm1 = me[0]
            self.totalIDs[mi] = heavyAtm

            if hatoms > 0:
                for h in range(0, hatoms):
                    pairNm = atmNm1 + rankNms[1] + 'H'
                    avgDist = Chemistry.ebonds[pairNm]['dist']
                    allBonds.append([[heavyAtm, heavyAtm + h + 1], 1, 1.0, avgDist])
                inserts += hatoms

                if len(me[1]['bonds']) > 0:
                    # MD: Dealing with existing bonds to heavy atoms
                    for bndList in me[1]['bonds']:
                        atmNm2 = topology[bndList[0]][0]
                        pairNm = atmNm1 + rankNms[1] + atmNm2
                        avgDist = Chemistry.ebonds[pairNm]['dist']
                        rank = bndList[1]
                        allBonds.append([[heavyAtm, bndList[0] + inserts], 1, rank, avgDist])

                        self.heavyIDs.insert(bondCount, [len(allBonds) - 1, mi])
                        bondCount += 1

                for origIdx, newIdx in enumerate(self.heavyIDs[:mi]):
                    # MD: Updating original heavy bonds to reflect new indices
                    origHvy = newIdx[1]
                    hvyBnds = [x[0] for x in topology[origHvy][1]['bonds']]
                    partner = allBonds[newIdx[0]][0][1]
                    if partner == mi and mi in hvyBnds:
                        allBonds[newIdx[0]][0][1] = heavyAtm
            else:
                if len(me[1]['bonds']) > 0:
                    # MD: Adding bonds to heavy atoms where no hydrogens are present
                    for bndList in me[1]['bonds']:
                        atmNm2 = topology[bndList[0]][0]
                        pairNm = atmNm1 + rankNms[1] + atmNm2
                        avgDist = Chemistry.ebonds[pairNm]['dist']
                        rank = bndList[1]
                        allBonds.append([[heavyAtm, bndList[0]], 1, rank, avgDist])
                        if mi < len(topology) - 1:
                            self.heavyIDs.insert(bondCount, [len(allBonds) - 1, mi])
                            bondCount += 1
        self.totalBnd = allBonds

        print(f"\n{class_method}: Found bonds ({len(self.totalBnd)}) =",
              *self.totalBnd, sep='\n')
    # end of setSmlBonds()

    def getSmlBonds(self):
        return self.totalBnd

    def setSmlAngles(self, topology: list):
        #class_method = f"{self.__class__.__name__}.setSmlAngles()"
        class_method = f"{self.setSmlAngles.__qualname__}()"

        if self.totalBnd is not None:
            # MD: Obtaining Angle Triplets
            inserts = 0

            for mi in range(len(topology)):
                me = topology[mi]
                mbonds = me[1]["geometry"]
                hatoms = me[1]['hatoms']
                updatedAtm = mi + inserts
                inserts += hatoms
                bnd_prv = []
                bnd_fwd = []
                ang_triplet = []

                if updatedAtm > 0:
                    for i in range(updatedAtm):
                        if self.totalBnd[i][0][1] == updatedAtm:
                            bnd_prv.append(self.totalBnd[i][0][0])
                else:
                    pass
                    #print(f"\n{class_method}: Atom {mi} is the first atom in the molecule. Cannot be central atom in angle.")
                for i in range(updatedAtm, len(self.totalBnd)):
                    if self.totalBnd[i][0][0] == updatedAtm and self.totalBnd[i][0][1] not in bnd_fwd:
                        bnd_fwd.append(self.totalBnd[i][0][1])

                for i in bnd_prv:
                    for j in bnd_fwd:
                        ang_triplet.append((i, updatedAtm, j))
                if len(bnd_prv) > 1:
                    for i in range(len(bnd_prv) - 1):
                        for j in range(i + 1, len(bnd_prv)):
                            ang_triplet.append((bnd_prv[i], updatedAtm, bnd_prv[j]))
                if len(bnd_fwd) > 1:
                    for i in range(len(bnd_fwd) - 1):
                        for j in range(i + 1, len(bnd_fwd)):
                            ang_triplet.append((bnd_fwd[i], updatedAtm, bnd_fwd[j]))

                #print(f"\n{class_method}: Angle Triplets for atom '{me[0]}' ({mi}): {ang_triplet}")

                ####### Determining Atom triplet names (e.g. H-C-H, C-H-C..) ######
                # if there are hydrogens in the triplet, the name is e.g. H(21)-C(2)-H(22)
                for tpl in range(len(ang_triplet)):
                    trplt = ang_triplet[tpl]  # Gives atom in triplet (i.e. 1, 0 and 5)
                    #print(trplt)

                    atm1 = trplt[0]
                    atm2 = trplt[1]
                    atm3 = trplt[2]

                    atmNm1 = ''
                    atmNm2 = ''
                    atmNm3 = ''

                    if me[1]['hatoms'] > 0:
                        if len(me[1]['bonds']) > 0:

                            for h in range(1,hatoms + 1):
                                # First get the hydrogens, which will = previous 2 numbers in the bondpair
                                atmPartner = self.totalBnd[mi + inserts - h][0][1]
                                # The triplet atm corresponding to atmPartner = 'H'
                                # Name1 = H
                                if atm1 == atmPartner:
                                    atmNm1 = 'H'
                                if atm2 == atmPartner:
                                    atmNm2 = 'H'
                                elif atm2 == mi:
                                    atmNm2 = me[0]
                                if atm3 == atmPartner:
                                    atmNm3 = 'H'

                        else:
                            for h in range(0, hatoms):
                                if mi < len(topology) - 1:
                                    atmPartner = self.totalBnd[mi + inserts + h][0][1]
                                else:
                                    atmPartner = self.totalBnd[-1 - h][0][1]
                                # Looking for all 3 hatoms

                                if atm1 == atmPartner:
                                    atmNm1 = 'H'
                                if atm2 == atmPartner:
                                    atmNm2 = 'H'
                                if atm3 == atmPartner:
                                    atmNm3 = 'H'

                        # else - no heavy bonds, then all of updatedInd bonds (which are itself and the ones after?) will be hatoms

                    else:
                        # if this mi has bonds to heavy atoms, we get each of those heavy atom's new indices
                        # If the atom in the triplet == newIdx,
                        # Atom letter = topology[partner][0]

                        if len(me[1]['bonds']) > 0:
                            for prtnr in range(len(me[1]['bonds'])):
                                partner = me[1]['bonds'][prtnr][0]  # e.g. 2
                                newIdx = self.totalIDs[partner]  # e.g. 5

                                if atm1 == newIdx:
                                    atmNm1 = topology[partner][0]
                                if atm2 == newIdx:
                                    atmNm2 = topology[partner][0]
                                if atm3 == newIdx:
                                    atmNm3 = topology[partner][0]

                    ang_name = str(atmNm1) + '-' + str(atmNm2) + '-' + str(atmNm3)
                    # ang_triplet[tpl].append(ang_name)

                # Determining avg bond angles:
                if me[1]["isaroma"] and mbonds > 3:
                    print(
                        f"{class_method}: Incorrect bond number {mbonds} for atom '{me[0]}' "
                        f"({mi}) that seems to belong to an 'aromatic' ring (isAroma = True)!..")
                if mbonds == 4 or (
                        len(me[1]["rings"]) > 0 and not me[1]["isaroma"]):  # tetrahedral bonds arrangement
                    # if hatoms in {3,4}:  # tetrahedral bonds arrangement
                    #print(f"{class_method}: Tetrahedral bonding for atom '{me[0]}'")
                    for triplet in ang_triplet:
                        self.totalAng.append([triplet, 5, 109.5])

                elif mbonds == 3:  # in-plane triplet (equilateral triangle)
                    # elif hatoms == 2:   # in-plane triplet (equilateral triangle)
                    #print(f"{class_method}: In-plane triplet bonding for atom '{me[0]}'")
                    for triplet in ang_triplet:
                        self.totalAng.extend([triplet, 5, 120.0])

                elif mbonds == 2:  # linear bonding
                    # elif hatoms == 1:  # linear bonding
                    if me[0] in {'O', 'S'}:  # -O- bonds are 'tetrahedral'
                        #print(f"{class_method}: Tetrahedral bonding for atom '{me[0]}'")
                        for triplet in ang_triplet:
                            self.totalAng.extend([triplet, 5, 109.5])
                    else:
                        #print(f"{class_method}: Linear bonding for atom '{me[0]}'")
                        self.totalAng.extend([triplet, 5, 180.0])
                elif mbonds == 1:  # final atom without hydrogens
                    #print(f"{class_method}: Terminal bonding for atom '{me[0]}'")
                    self.totalAng.extend([triplet, 5, 109.5])
                else:  # loose atom - ion?
                    print(f"{class_method}: No bonding for atom '{me[0]}'")

        else:
            print(f"\n{class_method}: No bonds set for molecule")

        print(f"\n{class_method}: Found angles ({len(self.totalAng)}) =",
              *self.totalAng, sep='\n')
    # end of setSmlAngles()

    def getSmlAngles(self):
        # if self.totalAng is not None:
        return self.totalAng

    def assignBonds(self, crdScale: float = 1.0):
        #class_method = f"{self.__class__.__name__}.assignBonds()"
        class_method = f"{self.assignBonds.__qualname__}()"

        molAtoms = []
        molChain = []
        molVec = []
        molValence = []
        bonds = []

        listBonds = list(Chemistry.ebonds.items())
        listAtomDist = [(list(eb)[1]['atoms'], list(eb)[1]['dist'], list(eb)[1]['rank']) for eb in listBonds]
        dictValency = dict(((eb)[0], (eb)[1]['valency'][0]) for eb in list(Chemistry.etable.items()))
        # print(f"\n{class_method}: listAtomDist = ", listAtomDist)
        # sys.exit(0)

        for i in self.items:
            molAtoms.append(i.getName())
            molVec.append(i.getRvec())

        for idx, gname in enumerate(molAtoms):
            atom = re.sub(r'[0-9]', '', gname)
            digit = re.sub('\D', '', gname)
            prevDigit = re.sub('\D', '', molAtoms[idx-1])
            if digit == '':
                digit = 0
                prevDigit = 100
            elif prevDigit == '':
                prevDigit = 0
                digit = int(digit)
            else:
                digit = int(digit)
                prevDigit = int(prevDigit)

            # MD: if the next item's digit is not larger than the previous,
            # create a new list

            for eb in listAtomDist:
                if atom[:1] in eb[0]:
                    val = dictValency[atom[:1]]
                    molValence.append([idx, atom[:1], abs(val)])
                    if digit > prevDigit:
                        molChain[-1].append((idx, atom[:1]))
                        break
                    else:
                        molChain.append([])
                        molChain[-1].append((idx, atom[:1]))
                        break
                elif atom[0] in eb[0]:
                    val = dictValency[atom:1]
                    molValence.append([idx, atom[:1], abs(val)])
                    molChain.append((idx, atom[0]))
                    break
                else:
                    continue

        for grp in range(len(molChain)):
            group = molChain[grp]
            if grp < len(molChain)-1:
                group.append(molChain[grp+1][0])

            #print(f"\n{class_method}: Atom group, len(group), grp = ", group, len(group), grp)

            for indx1 in [0, len(group)-1]:
                for indx2 in range(1, len(group)):
                    apair = [str(group[indx1][1]), str(group[indx2][1])]

                    aindx1 = group[indx1][0]
                    aindx2 = group[indx2][0]

                    valency1 = molValence[aindx1][2]
                    valency2 = molValence[aindx2][2]

                    #print(f"\n{class_method}: valency1, valency2 = ", valency1, valency2)
                    #print(f"\n{class_method}: Now looking at indx1, indx2 = ", indx1, indx2)

                    for eb in listAtomDist:
                        if apair == list(eb[0]): #if the pair is in setBondPairs
                            dist = self.getBondDist(aindx1, aindx2)*10.0 #crdScale
                            bondDiff = dist - eb[1]

                            closestBondDist = 10 #What if no bond is a mathc
                            #if the valencies are not 0
                                #find the closest distance
                                #and if the distance for this atom pair is within 0.2 A, then assign it as a bond

                            if eb[1]-0.1 <= dist <= eb[1]+0.1 and valency1 > 0 and valency2 > 0:
                                bonds.append((aindx1, aindx2))
                                if bondDiff < closestBondDist:
                                    closestBondDist = bondDiff
                                    #Here can set/update bond type

                                #check the minimum distance between dist + eb[1]
                                #if dist - current_eb[1] < dist - prev_eb[1],
                                #match = bond type of current_eb
                                #then, we minus match's rank (i.e. 2 for double bond) from the atom pair's valencies

                                molValence[aindx1][2] -= eb[2]
                                molValence[aindx2][2] -= eb[2]

                                break
                            else:
                                continue
                        else:
                            continue

        for grp in range(len(molChain)-1):
            group = molChain[grp]
            atom1 = group[0]
            aindx1 = atom1[0]
            valency1 = molValence[aindx1][2]

            for grp2 in range(grp+1, len(molChain)):
                group2 = molChain[grp2]
                atom2 = group2[0]
                aindx2 = atom2[0]
                apair = [str(atom1[1]), str(atom2[1])]
                valency2 = molValence[aindx2][2]
                minRank = 0

                # MD: iterate through to see if they're in eb
                #print(f"\n{class_method}: Valencies = \n", valency1, valency2)

                for eb in listAtomDist:
                    minRank = eb[2]
                    if valency1 > 0 and valency2 > 0:

                        if apair == list(eb[0]): #if the pair is in setBondPairs
                            dist = self.getBondDist(aindx1, aindx2)*10.0 #crdScale
                            #bondDiff = dist - eb[1]
                            closestBondDist = 10
                            ebInds = [i for i, x in enumerate(listAtomDist) if list(x[0]) == apair] #All for this pair

                            print(f"\n{class_method}: apair, minRank, molValence[aindx1][2], molValence[aindx2][2] = \n",
                                  apair, minRank, molValence[aindx1][2], molValence[aindx2][2])

                            for ind in ebInds: #get bond diff for each rank
                                if listAtomDist[ind][1]-0.1 <= dist <= listAtomDist[ind][1]+0.1:
                                    bondDiff = dist - listAtomDist[ind][1] #Typical bond length for this pair
                                    if bondDiff < closestBondDist:
                                        closestBondDist = bondDiff
                                        #Need the minRank
                                        minRank = listAtomDist[ind][2]
                            if molValence[aindx1][2] > 0 and molValence[aindx2][2] > 0:
                                bonds.append((aindx1, aindx2))
                                molValence[aindx1][2] -= minRank
                                molValence[aindx2][2] -= minRank
                            else:
                                continue
                                        #print(f"{class_method}: Min Rank for atom pair = \n", apair, aindx1, aindx2, minRank)
                        else:
                            continue
                    else:
                        continue

                #print(f"\n{class_method}: Min Rank for atom pair = \n", aindx1, aindx2, molValence[aindx1][2], molValence[aindx2][2])

        print(f"\n{class_method}: Found bonds ({len(bonds)}) = ",
              *bonds, sep='\n')
        #sys.exit()
    # end of assignBonds()

    def getBondDist(self, aid1, aid2):
        dist = self.getRvecBetween(aid1, aid2).norm()
        return dist

    def setBonds(self, bondList: list, verbose=False):
        self.totalBnd = bondList
        if verbose:
            print(f"\n{self.__class__.__name__}.setBonds({len(self.totalBnd)}): \n{array(self.totalBnd)}")

    def getBonds(self):
        #if self.totalBnd is not None:
        return self.totalBnd

    def setAngles(self, angleList: list, verbose=False):
        self.totalAng = angleList
        if verbose:
            print(f"\n{self.__class__.__name__}.setAngles({len(self.totalAng)}): \n{array(self.totalAng)}")

    def getAngles(self):
        #if self.totalAng is not None:
        return self.totalAng

    # *** MARIAM's original code (only slightly amended by Andrey) - END ***

    def setBonesFromSmiles(self, smilesTopology: list, verbose=False):
        #class_method = f"{self.__class__.__name__}.setBonesFromSmiles()"
        class_method = f"{self.setBonesFromSmiles.__qualname__}()"
        if smilesTopology is None:
            print(f"\n{class_method}: Input SMILES topology is None! - skipping ...\n")
            return
        else:
            if self.smileTop is not None and verbose:
                print(f"\n{class_method}: Redefining SMILES topology for molecule "
                      f"'{self.getName()}' # {self.getIndex} ...")
            self.smileTop = smilesTopology
            if verbose:
                print(f"\n{class_method}: Setting SMILES topology ({len(self.smileTop)}) = ",
                      *self.smileTop, sep='\n')
        if verbose:
            print(f"\n{class_method}: Working out bonds, angles, etc ...")

        # AB: The input for this method is the backbone topology generated upon
        # parsing molecule's SMILES string, i.e. a list of heavy (non-hydrogen) atoms:
        # [ element, { valency: int, charge: int, hatoms: int, cbonds: int, geometry: int,
        #              isaroma: bool, bonds: [], angles: [], branch: [], rings: [], runits: [] } ) ],
        # where all lists, except 'angles', are supposed to be correctly filled in.

        if self.bonesBnd is not None and len(self.bonesBnd) > 0:  self.bonesBnd = []
        if self.bonesAng is not None and len(self.bonesAng) > 0:  self.bonesAng = []
        if self.bonesDih is not None and len(self.bonesDih) > 0:  self.bonesDih = []
        if self.totalBnd is not None and len(self.totalBnd) > 0:  self.totalBnd = []
        if self.totalAng is not None and len(self.totalAng) > 0:  self.totalAng = []
        if self.totalDih is not None and len(self.totalDih) > 0:  self.totalDih = []

        topol = self.smileTop
        #bonesAtoms = [dict( indices=(ia, [atm[0] for atm in topol[:ia+1]].count(atop[0])),
        self.bonesTop = [ dict( indices=(ia, [atm[0] for atm in topol[:ia+1]].count(atop[0])),
                                element=atop[0],
                                retinue='',
                                type=atop[0],
                                name=atop[0],
                                charge=atop[1]['charge'],
                                geometry=atop[1]['geometry'],
                                valency=atop[1]['valency'],
                                hatoms=atop[1]['hatoms'],
                                bonds=atop[1]['bonds'],
                                angles=atop[1]['angles']
                                )
                                for ia, atop in enumerate(topol) ]

        if verbose:
            print(f"\n{class_method}: Initial list of bone atoms ({len(self.bonesTop)}) =",
                  *self.bonesTop, sep='\n')

        bondFunc = -1
        self.bonesBnd = []
        for ia, atop in enumerate(topol):
            #print(f"\n{class_method}: For atom {ia} found bond list = {atop[1]['bonds']}")
            ib = 0
            for tbond in atop[1]['bonds']:
                ib += 1
                #print(f"{class_method}: For atom {ia} bond # {ib} to  atom {tbond[0]}")
                self.bonesBnd.append([ (ia, tbond[0]),  bondFunc, tbond[1],
                                     (atop[0], topol[tbond[0]][0]) ])

        if verbose:
            print(f"\n{class_method}: Initial list of bone bonds ({len(self.bonesBnd)}) =",
                  *self.bonesBnd, sep='\n')

    # end of setBonesFromSmiles

    def setSmilesTopology(self, smilesTopology: list, verbose=False):
        #class_method = f"{self.__class__.__name__}.setSmilesTopology()"
        class_method = f"{self.setSmilesTopology.__qualname__}()"

        # AB: The input for this method is the backbone topology generated upon
        # parsing molecule's SMILES string, i.e. a list of heavy (non-hydrogen) atoms:
        # [ element, { valency: int, charge: int, hatoms: int, cbonds: int, geometry: int,
        #              isaroma: bool, bonds: [], angles: [], branch: [], rings: [], runits: [] } ) ],
        # where all lists, except 'angles', are supposed to be correctly filled in.
        #
        # The method creates a full list of atoms, including hydrogens, in a similar format
        # but skipping details of 'branch', 'rings' and 'runits'.

        # AB: the commented block below has been promoted to a method (setBonesFromSmiles)
        #
        # if smilesTopology is None:
        #     print(f"\n{class_method}: Input SMILES topology is None! - skipping ...\n")
        #     return
        # else:
        #     self.smileTop = smilesTopology
        #     if verbose:
        #         print(f"\n{class_method}: Setting SMILES topology ({len(self.smileTop)}) = ",
        #               *self.smileTop, sep='\n')
        # if verbose:
        #     print(f"\n{class_method}: Working out bonds, angles, etc ...")
        #
        # if self.totalBnd is not None and len(self.totalBnd) > 0:  self.totalBnd = []
        # if self.totalAng is not None and len(self.totalAng) > 0:  self.totalAng = []
        # if self.totalDih is not None and len(self.totalDih) > 0:  self.totalDih = []
        #
        # topol = self.smileTop
        # bonesAtoms = [dict( indices=(ia, [atm[0] for atm in topol[:ia+1]].count(atop[0])),
        #                     element=atop[0],
        #                     retinue='',
        #                     type=atop[0],
        #                     name=atop[0],
        #                     charge=atop[1]['charge'],
        #                     geometry=atop[1]['geometry'],
        #                     valency=atop[1]['valency'],
        #                     hatoms=atop[1]['hatoms'],
        #                     bonds=atop[1]['bonds'],
        #                     angles=atop[1]['angles']
        #                     )
        #                     for ia, atop in enumerate(topol)]
        #
        # print(f"\n{class_method}: Initial list of bone atoms ({len(bonesAtoms)}) =",
        #       *bonesAtoms, sep='\n')
        #
        # bondFunc = -1
        # # bonds = [ [ bond[1], bondFunc, bond[0],
        # #                (topol[bond[1][0]][0], topol[bond[1][1]][0]) ]
        # #                for bond in self.totalBnd ]
        # bonesBnd = []
        # for ia, atop in enumerate(topol):
        #     #print(f"\n{class_method}: For atom {ia} found bond list = {atop[1]['bonds']}")
        #     ib = 0
        #     for tbond in atop[1]['bonds']:
        #         ib += 1
        #         #print(f"{class_method}: For atom {ia} bond # {ib} to  atom {tbond[0]}")
        #         bonesBnd.append([ (ia, tbond[0]),  bondFunc, tbond[1], \
        #                        (atop[0], topol[tbond[0]][0]) ])
        #
        # print(f"\n{class_method}: Initial list of bone bonds ({len(bonesBnd)}) =",
        #       *bonesBnd, sep='\n')
        #sys.exit(0)

        if smilesTopology is None:
            print(f"\n{class_method}: Input SMILES topology is None! - skipping ...\n")
            return
        else:
            self.setBonesFromSmiles(smilesTopology, verbose)

        #topol = self.smileTop
        bonesAtoms = self.bonesTop
        bonesBnd = self.bonesBnd

        molAtoms = []
        molBonds = []
        molAngls = []
        molDihds = []

        bondsTot = []
        anglesTot = []
        atmTypes = []
        atmStyle = 1
        bondFunc = -1
        ibShift  = 0
        for ia in range(len(bonesAtoms)):
            atom = bonesAtoms[ia]
            hbonds = atom['hatoms']
            atomType = atom['element']
            atmIndex = 1
            atypes = [ tp[0] for tp in atmTypes]
            if atomType not in atypes:
                atmTypes.append([atomType,1])
                atmIndex = len(atmTypes)-1
            else:
                atmIndex = atypes.index(atomType)
                atmTypes[atmIndex][1] += 1
            # AB: figure out bonding environment for atoms not bonded with hydrogens
            # AB: and amend atom name to reflect it in atom type
            bndEnv = ''
            batoms = []
            banums = []
            baindx = -1
            if ia > 0:
                for ib in range(ia):
                    iab = ia-ib-1
                    abonds = [bond[0] for bond in bonesAtoms[iab]["bonds"]]
                    if ia in abonds:
                        abname = self.bonesTop[iab]['element'] # topol[iab][0]
                        if abname in batoms:
                            banums[baindx] += 1
                        else:
                            batoms.append(abname)
                            banums.append(1)
                            baindx += 1
            if ia < len(self.bonesTop): # len(topol)-1:
                abonds = [ bond[0] for bond in atom["bonds"] ]
                for iab in abonds:
                    abname = self.bonesTop[iab]['element'] # topol[iab][0]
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

            atomName = atomType
            if atmStyle != 1:
                atomName += str(atmTypes[atmIndex][1]+1)
            else:
                atomName += str(ia+1)
            atom['name'] = atomName

            # AB: collect the total bonds list, including bonds with hydrogens
            molAtoms.append( dict( indices=(ia+ibShift, ia, atmTypes[atmIndex][1]),
                                   element=atomType, #topol[ia][0],
                                   retinue='',
                                   type=atomType, #topol[ia][0],
                                   name=atomName, #topol[ia][0],
                                   charge= self.bonesTop[ia]['charge'], # topol[ia][1]['charge'],
                                   geometry= self.bonesTop[ia]['geometry'], # topol[ia][1]['geometry'],
                                   valency= self.bonesTop[ia]['valency'], # topol[ia][1]['valency'],
                                   hatoms= self.bonesTop[ia]['hatoms'], # topol[ia][1]['hatoms'],
                                   bonds=[],
                                   angles=[]
                                   ))
            ib = ia + ibShift
            if hbonds > 0:
                for idh in range(hbonds):
                    atomNameH = 'H'
                    if atmStyle != 1:
                        atomNameH += str(atmTypes[atmIndex][1]+1)
                    else:
                        atomNameH += str(ia+1)
                    atomNameH += str(idh+1)
                    bondsTot.append([(ib, ib+idh+1), bondFunc, 1.0, (atomType, 'H')])
                    molAtoms.append( dict( indices=(ib+idh+1,-(ia+idh+1),-(atmTypes[atmIndex][1]+idh+1)),
                                           element='H',
                                           retinue='-' + self.bonesTop[ia]['element'], # topol[ia][0],
                                           type='H' + self.bonesTop[ia]['element'], # topol[ia][0],
                                           name=atomNameH,
                                           charge=0.0,
                                           geometry= self.bonesTop[ia]['geometry'], # topol[ia][1]['geometry'],
                                           valency=1,
                                           hatoms=0,
                                           bonds=[],
                                           angles=[]
                                           ))
                    molAtoms[-idh-2]['bonds'].append((ib+idh+1, 1.0))

                ibShift += hbonds
                # AB: add hydrogen number to the atom name => atom type
                bndEnv += ':H'
                if hbonds > 1:
                    bndEnv += str(hbonds)
            for bond in atom['bonds']:
                ibhShift = 0
                for iab in range(ia + 1,bond[0]):
                    ibhShift += bonesAtoms[iab]['hatoms']
                bondsTot.append([(ib, bond[0] + ibShift + ibhShift), bondFunc, bond[1],
                                      (atomType, bonesAtoms[bond[0]]['element'])])
                molAtoms[-hbonds-1]['bonds'].append((bond[0] + ibShift + ibhShift, bond[1]))

            atom['retinue'] = bndEnv
            molAtoms[-hbonds-1]['retinue'] = bndEnv
            if ':' in bndEnv:
                ibeg = bndEnv.find(':') + 1
                atom['type'] += bndEnv[ibeg:]
                molAtoms[-hbonds-1]['type'] += bndEnv[ibeg:]
            else:
                atom['type'] += bndEnv.replace('^', '')
                molAtoms[-hbonds-1]['type'] += bndEnv.replace('^', '')

        #print(f"\n{class_method}: List of bone atoms ({len(bonesAtoms)}) =",
        #      *bonesAtoms, sep='\n')

        print(f"\n{class_method}: Total list of atoms ({len(molAtoms)}) =",
              *molAtoms, sep='\n')

        print(f"\n{class_method}: Total list of bonds({len(bondsTot)}) =",
              *bondsTot, sep='\n')
        #sys.exit(0)

        topol = self.smileTop
        abonds = [bond[0] for bond in bondsTot]
        angFunc = -1
        for ia in range(len(molAtoms)):
            atom  = molAtoms[ia]
            atype = atom['element']
            aname = atom['name']
            angMean = 109.5  # default (tetrahedral geometry)
            if atype != 'H':
                mi = molAtoms[ia]['indices'][1]
                me = topol[mi]
                mbonds = atom['geometry']
                #cbonds = topol[mi][1]['cbonds']
                #hatoms = topol[mi][1]['hatoms']
                # isAroma = topol[molAtoms[ia]['indices'][1]][1]["isaroma"]
                if (mbonds == 4 or
                        (len(me[1]["rings"]) > 0 and not me[1]["isaroma"]) ):
                    # tetrahedral bonds arrangement
                    angMean = 109.5
                    atom['geometry'] = 4
                elif mbonds == 3:  # in-plane triplet (equilateral triangle)
                    angMean = 120.0
                    atom['geometry'] = 3
                elif mbonds == 2:  # linear bonding
                    if me[0] in {'O', 'S'}:  # -O- & -S- bonds are 'tetrahedral'
                        angMean = 109.5
                        atom['geometry'] = 4
                    else:
                        angMean = 180.0
                        atom['geometry'] = 2
                elif mbonds == 1:  # final atom without hydrogens
                    angMean = 0.0
                    atom['geometry'] = 1
                else:
                    angMean = 0.0
                    atom['geometry'] = 0

            bondsF = [ bond[0] for bond in atom["bonds"] ]
            bondsB = []
            for ib in range(ia):
                bondsB.extend([ ib for bond in molAtoms[ib]["bonds"] if ia == bond[0]])
                #bonds = [ bond[0] for bond in molAtoms[ib]["bonds"]]
                #if ia in bonds:
                #    bondsB.append(ib)
            bondsB.extend(bondsF)
            for ib1 in range(len(bondsB)-1):
                ia1 = bondsB[ib1]
                # bpair1  = (ia,ia1)
                # if ia > ia1: bpair1 = (ia1,ia)
                bpair1 = tuple(sorted([ia, ia1]))
                ibond1 = abonds.index(bpair1)
                brank1 = bondsTot[ibond1][-2]
                bdash1 = Chemistry.brank2dash[brank1]

                for ib2 in range(ib1+1,len(bondsB)):
                    ia2 = bondsB[ib2]
                    #if ia2 > ia1:
                    atype1 = molAtoms[ia1]['element']
                    atype2 = molAtoms[ia2]['element']
                    anglesTot.append([(ia1, ia, ia2), angFunc, (atype1, atype, atype2)])

                    #bpair2  = (ia,ia2)
                    #if ia > ia2: bpair2 = (ia2,ia)
                    bpair2 = tuple(sorted([ia,ia2]))
                    ibond2 = abonds.index(bpair2)
                    brank2 = bondsTot[ibond2][-2]
                    bdash2 = Chemistry.brank2dash[brank2]

                    aname1 = molAtoms[ia1]['name']
                    aname2 = molAtoms[ia2]['name']
                    angName = aname1 + bdash1 + aname + bdash2 + aname2
                    #angName = aname1 + '-' + aname + '-' + aname2

                    molAngls.append( dict( indices=(ia1, ia, ia2),
                                           function=angFunc,
                                           mean=angMean,
                                           view=angName) )
                    molAtoms[ia]['angles'].append((ia1, ia, ia2, angMean))

                    #if 'H' not in angName:
                    if angName.find('H') < 0:
                        ab0 = abs(molAtoms[ia]['indices'][1])
                        ab1 = abs(molAtoms[ia1]['indices'][1])
                        ab2 = abs(molAtoms[ia2]['indices'][1])
                        me[1]["angles"].append((ab1, ab0, ab2, angMean)) #, angName))
                        #me[1]["angles"].append((ab1-1, ab0-1, ab2-1, angMean)) #, angName))

        print(f"\n{class_method}: Total list of angles({len(anglesTot)}) =",
                *anglesTot, sep='\n')
        #sys.exit(0)

        ebonds = [(pl["view"], pl["rank"], pl["dist"]) for pl in Chemistry.ebonds.values()]
        # print(f"\n{class_method}: ebonds = \n{ebonds} ")

        bnd_func = -1
        for ib in range(len(bondsTot)):
            bond = bondsTot[ib]
            bdist = 0.0
            brank = bond[-2]
            abnd1 = bond[-1][0]
            abnd2 = bond[-1][1]
            bdash = Chemistry.brank2dash[brank]
            abond = abnd1 + bdash + abnd2
            aname1 = molAtoms[bond[0][0]]['name']
            aname2 = molAtoms[bond[0][1]]['name']
            bname = aname1 + bdash + aname2
            isFound = False
            for eb in ebonds:
                if abond == eb[0] and brank == eb[1]:
                    bdist = eb[2]
                    isFound = True
                    break
            if isFound:
                #molBonds.append(dict(indices=(bond[0][0] + 1, bond[0][1] + 1),
                molBonds.append(dict( indices=(bond[0][0], bond[0][1]),
                                      function=bnd_func,
                                      mean=bdist,
                                      rank=brank,
                                      view=bname))
                                      #view=abond))
            else:
                print(f"{class_method}: WARNING! Bond '{abond}' "
                      f"of rank {brank} not found in ebonds table! - skipping ...")

        self.topology = molAtoms
        self.totalBnd = molBonds
        self.totalAng = molAngls

        if verbose:
            #set_printoptions(threshold=sys.maxsize)
            print(f"\n{class_method}: Final list of bonds* ({len(molBonds)}) =",
                  *self.totalBnd, sep='\n') # *molBonds, sep='\n')
            print(f"\n{class_method}: Final list of angles* ({len(molAngls)}) =",
                  *self.totalAng, sep='\n') # *molAngls, sep='\n')
            print(f"\n{class_method}: Final molecule topology ({len(self.topology)}) =",
                  *self.topology, sep='\n') # *molAtoms, sep='\n')
            # print(f"\n{class_method}: Final SMILES topology ({len(self.smileTop)}) =",
            #         *self.smileTop, sep='\n')
            #sys.exit(0)

        #return self.topology
    # end of setSmilesTopology()

    def getTopology(self):
        #if self.topology is not None:
        return self.topology

    # AB: reference from GROMACS .itp
    # [ moleculetype ]
    # ; name	nrexcl
    # ; ...
    # [ atoms ]
    # ; nr	type	resnr	residue	atom	cgnr	charge	mass
    # ; ...
    # [bonds]
    # ; ai    aj  funct^def=1^   b0  Kb
    # ; ...
    # [ pairs ]
    # ; ai    aj  funct^def=1^   c6  c12
    # ; ...
    # [angles]
    # ; ai	aj^central^	ak	funct^def=5?^	{th0	cth	S0	Kub}^auxilary^
    # ; ...
    # [ dihedrals ]
    # ; ai	aj	ak	al	funct	phi0	cp	mult
    # ; ...

    def writeITP(self, fname: str = '') -> None:
        tplName = self.getName() + ".tpl"
        if len(fname) > 0:
            tplName = fname  # self.molecule.getName()+".tpl"
        if os.path.isfile(tplName):
            print(f"\n{self.__class__.__name__}.writeTop(): File '{tplName}' exists - overwriting!..")
        with open(tplName, 'w') as tplFile:
            tplFile.write(";\n; GROMACS style topology file\n;")
            tplFile.write("\n\n[ moleculetype ]")
            tplFile.write("\n; name	nrexcl")
            tplFile.write("\n" + self.getName() + "   3")
            tplFile.write("\n\n[ atoms ]")
            tplFile.write("\n;a# atype res# resnm aname cgnr charge mass ; qtot")
            ia = 0
            ib = 0
            ic = 1
            qtot = 0.0
            for atom in self.items:
                ia += 1
                atomType = atom.getType()
                atomName = atom.getName()
                atomMass = atom.getMass()
                atomCharge = atom.getCharge()
                if self.topology is not None:
                    atomType = self.topology[ia - 1]['type']
                    atomName = self.topology[ia - 1]['name']
                    atomCharge = self.topology[ia - 1]['charge']
                    #atomMass = self.topology[ia - 1]['mass']
                    # else:
                    #     atomType += self.topology[ia - 1]['element']  # +str(ib)
                # AB: below is a 'fix' for self.topology not containing hydrogens (i.e. from SMILES)
                # if atomType != 'H':
                #     ib += 1
                #     if self.topology is not None:
                #         atomType = self.topology[ia-1]['type']
                #         atomCharge = self.topology[ia-1]['charge']
                # else:
                #     atomType += self.topology[ia-1]['element'] #+str(ib)
                qtot += atomCharge
                # AB: Gromacs .gro formatting (for reference)
                # groline = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm, mols[m][k][i].name, iprn) + \
                #           ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
                # AB: Gromacs .itp formatting
                itpline = '{:>6}{:>11}{:>7}{:>9}{:>7}{:>7}{:>13}{:>11}'.format(ia, atomType,
                          self.getIndex()+1, self.getName(), atomName, ic, atomCharge, atomMass)
                tplFile.write('\n' + itpline + '  ; qtot = ' + str(qtot))
                # AB: free formatting
                # tplFile.write('\n' + str(ia)
                #               + '   ' + str(atomType)
                #               + '   ' + str(self.getIndex()+1)
                #               + '   ' + str(self.getName())
                #               + '   ' + str(atomName)
                #               + '   ' + str(ic)
                #               + '   ' + str(atomCharge)
                #               + '   ' + str(atomMass) #)
                #               + '  ; qtot = ' + str(qtot))
                if qtot == 0.0: ic += 1
            tplFile.write("\n\n[ bonds ]")
            tplFile.write("\n; ai	aj	funct	b0	Kb")
            for bond in self.getBonds():
                bndFunction = bond['function']
                if bndFunction < 1: bndFunction = 1
                # AB: Gromacs .itp formatting
                tplFile.write('\n'+''.join('{:>5}{:>6}'.format(*map(str,
                                [iab+1 for iab in bond['indices']]))+'{:>6}'.format(bndFunction)))
                # AB: free formatting
                #tplFile.write('\n'+'   '.join(map(str,bond['indices']))+'   '+str(bond['function']))
            tplFile.write("\n\n;[ pairs ]")
            tplFile.write("\n; ai	aj	funct	c6	c12")
            tplFile.write("\n\n[ angles ]")
            tplFile.write("\n; ai	aj	ak	funct	th0	cth	S0	Kub")
            for angle in self.getAngles():
                angFunction = angle['function']
                if angFunction < 1: angFunction = 5
                # AB: Gromacs .itp formatting
                tplFile.write('\n'+''.join('{:>5}{:>6}{:>6}'.format(*map(str,
                                [ iab+1 for iab in angle['indices']]))+'{:>6}'.format(angFunction)))
                # AB: free formatting
                #tplFile.write('\n' + '   '.join(map(str, angle['indices'])) + '   ' + str(angle['function']))
            tplFile.write("\n\n;[ dihedrals ]")
            tplFile.write("\n; ai	aj	ak	al	funct	phi0	cp	mult")
    # end of writeITP()

    def writeTop2YAML(self, fname: str = '') -> None:
        class_method = f"{self.writeTop2YAML.__qualname__}()"
        if self.getTopology() is not None:
            # AB: making sure the PyYaml module is found and loading correctly!
            #yaml = None
            pyyaml = 'yaml'
            if pyyaml in sys.modules:
                print(f"{class_method}: {pyyaml!r} found in sys.modules sys.modules - proceeding ...")
                #print(f"{class_method}: {pyyaml!r} found in sys.modules \n{array(sys.modules)}\n - proceeding ...")
            elif (spec := importlib.util.find_spec(pyyaml)) is not None:
                # here we do the actual 'import module'
                # module = importlib.util.module_from_spec(spec)
                # sys.modules[pyyaml] = module
                # spec.loader.exec_module(module)
                mod_yaml = importlib.util.module_from_spec(spec)
                sys.modules[pyyaml] = mod_yaml
                spec.loader.exec_module(mod_yaml)
                print(
                    f"\n{class_method}: {pyyaml!r} has been successfully imported - proceeding ...\n")
            else:
                print(f"\n{class_method}: {pyyaml!r} module was not found! - skipping ...\n")
                #print(f"{class_method}: Please use command line options instead!..")
                #sys.exit(0)
                return

            yaml = sys.modules[pyyaml]

            yamlName = self.getName()+"-top.yaml"
            if fname != '':
                yamlName = fname
            if os.path.isfile(yamlName):
                print(f"\n{class_method}: File '{yamlName}' exists - overwriting!..")

            with open(yamlName, 'w') as yamlFile:
                yaml_bonds = yaml.dump(self.totalBnd) #, yamlFile) #, default_flow_style=False)
                yaml_angles = yaml.dump(self.totalAng) #, yamlFile) #, default_flow_style=False)
                yamlFile.write("---\nbonds :\n" + yaml_bonds)
                yamlFile.write("---\nangles :\n" + yaml_angles)
                #yamlTop = dict( bonds=self.molbonds, angles=self.molangles)
                #yaml.dump(yamlTop, yamlFile)
                #yaml.dump(yamlTop['bonds'], yamlFile)
                #yaml.dump(yamlTop['angles'], yamlFile)
                #print(f"\n YAML bonds = {yaml_bonds}")
                #print(f"\n YAML angles = {yaml_angles}")

    def copy(self, mindx: int = -1):
        if mindx > -1:
            return Molecule(mindx, self.name, self.type, self.mass, self.chrg, self.nitems, self.items)
        else:
            return Molecule(self.indx, self.name, self.type, self.mass, self.chrg, self.nitems, self.items)

    def setBoneIntAsBegAt(self, bi: int = 0):
        if -1 < bi < len(self.items):
            self.bone_int = bi
        else:
            self.bone_int = 0
        if self.bone_beg != self.bone_int:
            self.bone_beg = self.bone_int

    def setBoneIntAsEndAt(self, bi: int = 0):
        if -1 < bi < len(self.items):
            self.bone_int = bi
        else:
            self.bone_int = 0
        if self.bone_end != self.bone_int:
            self.bone_end = self.bone_int

    def setBoneIntAtBeg(self):
        self.bone_int = self.bone_beg

    def setBoneIntAtEnd(self):
        self.bone_int = self.bone_end

    def getBoneInt(self):
        return self.bone_int

    def setBoneExtAsBegAt(self, bx: int = 0):
        if -1 < bx < len(self.items):
            self.bone_ext = bx
        else:
            self.bone_ext = len(self.items)-1
        if self.bone_beg != self.bone_ext:
            self.bone_beg = self.bone_ext

    def setBoneExtAsEndAt(self, bx: int = 0):
        if -1 < bx < len(self.items):
            self.bone_ext = bx
        else:
            self.bone_ext = len(self.items)-1
        if self.bone_end != self.bone_ext:
            self.bone_end = self.bone_ext

    def setBoneExtAtBeg(self):
        self.bone_ext = self.bone_beg

    def setBoneExtAtEnd(self):
        self.bone_ext = self.bone_end

    def getBoneExt(self):
        return self.bone_ext

    def setBoneOrderEndToBeg(self):
        self.bone_int = self.bone_end
        self.bone_ext = self.bone_beg

    def setBoneOrderBegToEnd(self, is_inverted=False):
        self.bone_int = self.bone_beg
        self.bone_ext = self.bone_end

    def setBoneOrder(self, is_inverted=False):
        self.setBoneOrderEndToBeg()
        if is_inverted:  # invert the bone vector
            self.setBoneOrderBegToEnd()

    def getBoneRvecIntToExt(self, be_verbose=False):
        rvec = None  # Vec3()
        if len(self.items) > 0:
            rvec = self.items[self.bone_ext].getRvec(be_verbose) - self.items[self.bone_int].getRvec(be_verbose)
        elif be_verbose:
            print(f"{self.__class__.__name__}.getBoneRvecIntExt(): no items set yet - skipping ..." )
        return rvec

    #def alignBoneWithVec(self, avec=(1.0, 0.0, 0.0), norms=0.0, is_invert=False, be_verbose=False):
    def alignBoneWithVec(self, avec=(1.0, 0.0, 0.0), is_flatxz=False, is_invert=False, be_verbose=False):
        # avec must be (cosa * cost, sina * cost, sint), i.e. it is supposed to be normalised!
        # get the bone internal and external atom indices
        # mint = self.bone_end  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
        # mext = self.bone_beg  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
        # if is_invert:  # invert the bone vector if required
        #     mint = self.bone_beg
        #     mext = self.bone_end
        self.setBoneOrder(is_invert)
        mint = self.bone_int
        mext = self.bone_ext
        vorg = self.items[mint].rvec.arr3()
        vec0 = self.getBoneRvecIntToExt(be_verbose=True).arr3()
        #vec0 = self.items[mext].rvec.arr3() - vorg  # the bone vector
        #if isinstance(norms, list): norms.append(norm(vec0))
        #norms= norm(vec0)
        vec2 = array([1.0, 0.0, 0.0])  # ([cos(0.0), sin(0.0), 0.0]) i.e. the OX axis
        rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)
        # prepare for calculating max deviation from the OX axis
        pmax = 0.0
        vmax = array([0.0, 0.0, 0.0])
        # align with the OX axis
        matms = len(self.items)
        for i in range(matms):
            vec1 = self.items[i].rvec.arr3() - vorg
            vec2 = dot(rotM, vec1)
            if be_verbose:
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
            # find the max deviation from the OX axis
            pox2 = vec2[1] ** 2 + vec2[2] ** 2
            if pox2 > pmax:
                pmax = pox2
                vmax[1] = vec2[1]
                vmax[2] = vec2[2]
        if is_flatxz:
            # cos & sin of rotation angle towards OZ, to reorient the molecule as flat in the XZ plane as possible
            cmax = dot(vmax, [0.0, 0.0, 1.0]) / norm(vmax)
            smax = sqrt(1.0 - cmax**2)
            rotM = array([[1.0, 0.0, 0.0], [0.0, cmax, smax], [0.0, smax, -cmax]])
            # rotate molecule so its bone vector is aligned with the OX axis while it max 'thickness' is in XZ plane
            for i in range(matms):
                vec1 = self.items[i].rvec.arr3() - vorg
                vec2 = dot(rotM, vec1)
                if be_verbose:
                    # check the norm of the rotated vector for consistency
                    diff = norm(vec1) - norm(vec2)
                    if diff * diff > TINY:
                        print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
                self.items[i].setRvec(list(vec2))
        # place the first molecule in correct orientation
        vorg = self.items[mint].rvec.arr3()
        vec0 = self.getBoneRvecIntToExt(be_verbose=True).arr3()
        # vec0 = self.items[mext].rvec.arr3() - vorg  # the bone vector for molecule
        # vec2 = array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
        vec2 = array(avec)  # the alignment vector (director)
        rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)
        for i in range(matms):
            vec1 = self.items[i].rvec.arr3() - vorg
            vec2 = dot(rotM, vec1)
            if be_verbose:
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
            self.items[i].setRvec(list(vec2))

    # debugging: output a single molecules sample
    # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
    #              resname='SDS', resid=1, start=0, ntot=matms)

    # def rotateBoneTo(self, alpha=0.0, theta=0.0, norms: [] = None, is_flatxz=False, is_invert=False, be_verbose=False):
    def rotateBoneTo(self, alpha=0.0, theta=0.0, is_flatxz=False, is_invert=False, be_verbose=False):
        a = alpha * Pi / 180.0  # angle on XY plane         (azimuth)  [radians]
        t = theta * Pi / 180.0  # angle to OZ from XY plane (altitude) [radians]
        cosa = cos(a)
        sina = sin(a)
        cost = cos(t)
        sint = sin(t)
        rvec = (cosa * cost, sina * cost, sint)  # the alignment vector (director) as tuple
        self.alignBoneWithVec(rvec, is_flatxz, is_invert, be_verbose)
        # self.alignBoneWithVec(rvec, is_flatxz, norms, is_invert, be_verbose)z

    def __repr__(self):
        return '{self.__class__.__name__} => {{ index: {self.indx}, name: \'{self.name}\', type: \'{self.type}\', '\
               'mass: {self.mass}, charge: {self.chrg}, nitems: {self.nitems}; rvec: {self.rvec} }}'.format(self=self)

# end of class Molecule


class MoleculeSet(object):

    def __init__(self, sindx: int = 0, sitems: int = 0, sname='empty', stype='empty', mols=None, iscopy=True,
                 *args, **keys):
        self.indx = sindx
        self.mass = 0.0
        self.chrg = 0.0
        self.items = []
        self.nitems = 0
        self.rvec   = None
        self.sample = None
        if mols is not None:
            try:
                iterator = iter(mols)
            except TypeError: # non-iterable => use a sample / template molecule
                if isinstance(mols, Molecule):
                    self.sample = mols.copy()
                    if sitems > 0:  # create a set of same molecules (copies of sample)
                        for i in range(sitems):
                            self.items.append(mols.copy(i))
                        self.nitems = len(self.items)
                        self.name = self.items[0].name
                        self.type = self.items[0].type
            else:  # iterable
                if isinstance(mols[0], Molecule): # use the given set of molecules
                    self.sample = mols[0].copy()
                    if iscopy:
                        mitems = min(sitems, len(mols))
                        for i in range(mitems):
                            self.items.append(mols[i].copy())
                    else:
                        self.items = mols[:min(sitems, len(mols))]
                    self.nitems = len(self.items)
                    self.name = self.items[0].name
                    self.type = self.items[0].type
        elif sitems > 0: # create a set of same molecules defined by (*args, **keys)
            self.sample = Molecule(0, *args, **keys)
            for i in range(sitems):
                self.items.append(Molecule(i, *args, **keys))
            self.nitems = len(self.items)
            self.name = self.items[0].name
            self.type = self.items[0].type
        else:
            self.name = sname  # 'empty'
            self.type = stype  # 'empty'
        self.refresh()

    def __del__(self):
        # super(MoleculeSet,self).__del__()  # unresolved method for class 'Object'
        while len(self.items) > 0:
            del self.items[len(self)-1]
        del self.items
        del self.rvec

    def __repr__(self):
        return '{self.__class__.__name__} => {{ index: {self.indx}, name: \'{self.name}\', type: \'{self.type}\', '\
               'nitems: {self.nitems} }}'.format(self=self)
               #'mass: {self.mass}, charge: {self.chrg}, nitems: {self.nitems}; rvec: {self.rvec} }}'.format(self=self)

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        return self.items[i]

    #def __getitems__(self):
    #    return self.items

    def addItem(self, mol=None, be_verbose=False):
        if isinstance(mol, Molecule):
            self.items.append(mol)  # .copy()
            self.nitems = len(self.items)
            if self.name == 'empty':
                self.name = mol.name
            if self.type == 'empty':
                self.type = mol.type
        elif be_verbose:
            print(f"{self.__class__.__name__}.addItem(): The input does not qualify as "
                  f"Molecule(AtomSet) - skipped!")

    def setSample(self, mol=None, be_verbose=False):
        if isinstance(mol, Molecule):
            if self.sample is not None:
                del self.sample
            self.sample = mol.copy()
            if self.name == 'empty':
                self.name = mol.name
            if self.type == 'empty':
                self.type = mol.type
        elif be_verbose:
            print(f"{self.__class__.__name__}.addItem(): The input does not qualify as "
                  f"Molecule(AtomSet) - skipped!")

    def refresh(self) -> None:
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            for mol in self.items:
                mol.refresh()
                self.mass += mol.mass
                self.chrg += mol.chrg
                self.rvec += mol.rvec * mol.mass
            self.rvec /= self.mass

    def setMass(self, isupdate=False):
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for mol in self.items:
                self.mass += mol.getMass(isupdate)

    def getMass(self, isupdate=False):
        if isupdate:
            self.setMass(isupdate)
        return self.mass

    def setCharge(self, isupdate=False):
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for mol in self.items:
                self.chrg += mol.getCharge(isupdate)

    def getCharge(self, isupdate=False):
        if isupdate:
            self.setCharge(isupdate)
        return self.chrg

    def updateRvec(self):
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            for mol in self.items:
                mol.updateRvec()
                self.mass += mol.mass
                self.rvec += mol.rvec * mol.mass
            self.rvec /= self.mass

    def getRvec(self, isupdate=False):
        if isupdate:
            self.updateRvec()
        return self.rvec

# end of class MoleculeSet
