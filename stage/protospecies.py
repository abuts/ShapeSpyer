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

# Mariam's add-on's - needed???
#import itertools
#import math
import os #, sys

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
        self.indx = mindx
        self.bonds = []
        self.angles = []
        self.topology = None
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

    def assignBonds(self, crdScale: float = 1.0):
        import re

        molAtoms = []
        molChain = []
        molVec = []
        molValence = []
        bonds = []

        listBonds = list(Chemistry.ebonds.items())
        listAtomDist = [(list(eb)[1]['atoms'], list(eb)[1]['dist'], list(eb)[1]['rank']) for eb in listBonds]
        dictValency = dict(((eb)[0], (eb)[1]['valency'][0]) for eb in list(Chemistry.etable.items()))
        # print(f"\n{self.__class__.__name__}.assignBonds(): listAtomDist = ", listAtomDist)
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

            #print(f"\n{self.__class__.__name__}.assignBonds(): Atom group, len(group), grp = ", group, len(group), grp)

            for indx1 in [0, len(group)-1]:
                for indx2 in range(1, len(group)):
                    apair = [str(group[indx1][1]), str(group[indx2][1])]

                    aindx1 = group[indx1][0]
                    aindx2 = group[indx2][0]

                    valency1 = molValence[aindx1][2]
                    valency2 = molValence[aindx2][2]

                    #print(f"\n{self.__class__.__name__}.assignBonds(): valency1, valency2 = ", valency1, valency2)
                    #print(f"\n{self.__class__.__name__}.assignBonds(): Now looking at indx1, indx2 = ", indx1, indx2)

                    for eb in listAtomDist:
                        if apair == list(eb[0]): #if the pair is in setBondPairs
                            #dist = self.getBondDistM(aindx1, aindx2, molVec)
                            dist = self.getBondDist(aindx1, aindx2)*crdScale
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
                #print(f"\n{self.__class__.__name__}.assignBonds(): Valencies = \n", valency1, valency2)

                for eb in listAtomDist:
                    minRank = eb[2]
                    if valency1 > 0 and valency2 > 0:

                        if apair == list(eb[0]): #if the pair is in setBondPairs
                            #dist = self.getBondDistM(aindx1, aindx2, molVec)
                            dist = self.getBondDist(aindx1, aindx2)*crdScale

                            #bondDiff = dist - eb[1]
                            closestBondDist = 10
                            ebInds = [i for i, x in enumerate(listAtomDist) if list(x[0]) == apair] #All for this pair

                            print(f"\n{self.__class__.__name__}.assignBonds(): apair, minRank, molValence[aindx1][2], molValence[aindx2][2] = \n",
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
                                        #print(f"{self.__class__.__name__}.assignBonds(): Min Rank for atom pair = \n", apair, aindx1, aindx2, minRank)
                        else:
                            continue
                    else:
                        continue

                #print(f"\n{self.__class__.__name__}.assignBonds(): Min Rank for atom pair = \n", aindx1, aindx2, molValence[aindx1][2], molValence[aindx2][2])

        # AB: for now using numpy.array below to make the ooutput better structured
        # but this appears to be considered 'deprecated'
        print(f"\n{self.__class__.__name__}.assignBonds(): Found & assigned bonds = \n{array(bonds)}\n")
        #sys.exit()

    def getBondDistM(self, aid1, aid2, molVec):
        import numpy as npy
        p1 = npy.array(molVec[aid1]*10.0)
        p2 = npy.array(molVec[aid2]*10.0)
        sqrDist = npy.sum((p1-p2)**2, axis=0)
        dist = npy.sqrt(sqrDist)
        return dist

    def getBondDist(self, aid1, aid2):
        dist = (self.getRvec(aid1) - self.getRvec(aid2)).norm()
        return dist

    def setBonds(self, bondList: list, verbose=False):
        self.bonds = bondList
        if verbose:
            print(f"\nMolecule.setBonds({len(self.bonds)}): \n{array(self.bonds)}")

    def getBonds(self):
        #if self.bonds is not None:
        return self.bonds

    def setAngles(self, angleList: list, verbose=False):
        self.angles = angleList
        if verbose:
            print(f"\nMolecule.setAngles({len(self.angles)}): \n{array(self.angles)}")

    def getAngles(self):
        #if self.angles is not None:
        return self.angles

    # *** MARIAM's code (amended by Andrey) - END ***

    def setTopology(self, topol: list, verbose=False):
        self.topology = topol
        if verbose:
            print(f"\nMolecule.setTopology({len(self.topology)}): \n{array(self.topology)}")

    def getTopology(self):
        #if self.topology is not None:
        return self.topology

    # AB: reference from GROMACS .itp
    # [ moleculetype ]
    # ; name	nrexcl
    # ; ...
    # [ atoms ]
    # ; nr	type	resnr	residu	atom	cgnr	charge	mass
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

    def writeTop(self, fname: str = '') -> None:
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
            tplFile.write("\n; nr	type	resnr	residu	atom	cgnr	charge	mass")
            ia = 0
            ib = 0
            qtot = 0.0
            for atom in self.items:
                ia += 1
                atomCharge = atom.getCharge()
                atomType = atom.getType()
                # AB: below is a 'fix' for self.topology not containing hydrogens (i.e. from SMILES)
                if atomType != 'H':
                    ib += 1
                    if self.topology is not None:
                        atomType = self.topology[ib-1]['type']
                        atomCharge = self.topology[ib-1]['charge']
                else:
                    atomType += self.topology[ib-1]['element'] #+str(ib)
                qtot += atomCharge
                tplFile.write('\n' + str(ia)
                              + '   ' + str(atomType)
                              + '   ' + str(self.getIndex()+1)
                              + '   ' + str(self.getName())
                              + '   ' + str(atom.getName())
                              + '   ' + str(atomCharge)
                              + '   ' + str(atom.getMass()) #)
                              + '  ; qtot = ' + str(qtot))
            tplFile.write("\n\n[ bonds ]")
            tplFile.write("\n; ai	aj	funct	b0	Kb")
            for bond in self.getBonds():
                tplFile.write('\n'+'   '.join(map(str,bond['indices']))+'   '+str(bond['function']))
            tplFile.write("\n\n;[ pairs ]")
            tplFile.write("\n; ai	aj	funct	c6	c12")
            tplFile.write("\n\n[ angles ]")
            tplFile.write("\n; ai	aj	ak	funct	th0	cth	S0	Kub")
            for angle in self.getAngles():
                tplFile.write('\n'+'   '.join(map(str,angle['indices']))+'   '+str(angle['function']))
            tplFile.write("\n\n;[ dihedrals ]")
            tplFile.write("\n; ai	aj	ak	al	funct	phi0	cp	mult")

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

        #print(f"\n{self.__class__.__name__}.getBoneRvecIntExt(): no items set yet - skipping ...")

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
            print(f"{self.__class__.__name__}.getBoneRvecIntExt(): no items set yet"
                  f" - skipped!" )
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
