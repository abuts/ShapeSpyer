"""
.. module:: protospecies
       :platform: Linux - tested, Windows [WSL Ubuntu] - tested
       :synopsis: contains hierarchy of classes: Atom > AtomSet > Molecule > MoleculeSet > MolecularSystem

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

The module contains the hierarchy of the following classes: Atom > AtomSet > Molecule > MoleculeSet > MolecularSystem
where `>` denotes inheritance relations: Parent > Child.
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
#  Contrib: MSc Mariam Demir (c) Oct - Dec 2023  #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#          (bond & angle topology assignments)   #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.6 (Beta)"

# TODO: unify the coding style:
# TODO: CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
# TODO: hint on method/function return data type(s), same for the interface arguments
# TODO: one empty line between functions/methods & groups of interrelated imports
# TODO: two empty lines between Classes & after all the imports done
# TODO: classes and (lengthy) methods/functions must finish with a closing comment: '# end of <its name>'
# TODO: meaningful DocStrings right after the definition (def) of Class/method/function/module
# TODO: comments must be meaningful and start with '# ' (hash symbol followed by a space)
# TODO: insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:

import os, sys, re #, yaml
import importlib.util

from math import sqrt, sin, cos #, acos
from numpy import array, dot, sum #, cross, random, double
from numpy.linalg import norm

from basics.globals import TINY, Pi, InvM1
from basics.mendeleyev import Chemistry
#from basics.functions import vec_align_matrix, get_mins, get_maxs

from stage.protovector import Vec3


class Atom(object):

    """
    Class **Atom** - defines attributes and methods for `atom` objects

    Parameters
    ----------
    aname : str
            atom name - to appear in configuration file(s)
    atype : str
            atom type - to appear in topology file(s)
    amass : float
            atom mass {1 a.u.} - set by look up in either periodic table or topology file(s)
    achrg : float
            atom electrical charge {0 e} - set by look up in either periodic table or topology file(s)
    aindx : int
            atom index in AtomSet or Molecule object it belongs to
    arvec : Vec3(x, y, z)
            atom Cartesian coordinates
    be_verbose : bool
            flag to toggle output verbosity [**TODO: check for consistency**]
    """

    def __init__(self, aname: str = 'none', atype: str = 'none', amass: float = 1.0, achrg: float = 0.0,
                 aindx: int = -1, arvec: Vec3 = None, be_verbose: bool = False):
        self.name = aname
        self.type = atype
        self.mass = amass
        self.chrg = achrg
        self.indx = aindx
        self.rvec = None
        self.setRvec(arvec, be_verbose)
        self.isMassElem = False

    def __del__(self):
        del self.rvec

    def __repr__(self):
        return '{self.__class__.__name__} => {{ index: {self.indx}, name: \'{self.name}\', type: \'{self.type}\', '\
               'mass: {self.mass}, charge: {self.chrg};\n rvec: {self.rvec} }}'.format(self=self)

    def copy(self):
        """
        **Returns** a new Atom object with the same attributes as `self`
        """
        return Atom(self.name, self.type, self.mass, self.chrg, self.indx, self.rvec)

    def setIndex(self, aindx: int) -> None:
        self.indx = aindx

    def getIndex(self) -> int:
        return self.indx

    def setName(self, aname: str) -> None:
        self.name = aname

    def getName(self) -> str:
        return self.name

    def setType(self, atype: str) -> None:
        self.type = atype

    def getType(self) -> str:
        return self.type

    def setMassElem(self) -> bool:
        """
        Attempts to assign atom masse from the periodic table (see module mendeleyev.Chemistry).
        If atom is not found in the periodic table (by the first one or two letters of its name),
        the atom mass remains the same, as it was prior to the call.

        Returns
        -------
        True - if the atom mass has been successfully (re-)set to the corresponding element's mass
        False - otherwise
        """
        atype = self.name
        if len(atype) > 1:
            atype = atype[0:2].capitalize()
            if atype not in Chemistry.etypes:
                atype = atype[0]
        self.isMassElem = False
        if atype in Chemistry.etypes:
            self.mass = Chemistry.etable[atype]['mau']
            self.isMassElem = True
        return self.isMassElem

    def setMass(self, amass: float) -> None:
        self.mass = amass

    def getMass(self) -> float:
        return self.mass

    def setCharge(self, achrg: float) -> None:
        self.chrg = achrg

    def getCharge(self) -> float:
        return self.chrg

    # def setRvec(self, arvec: [] * 3):
    #    self.rvec = Vec3(arvec[0], arvec[1], arvec[2])

    def setRvec(self, arvec=None, be_verbose=False) -> None:
        if arvec is not None:
            if isinstance(arvec,Vec3):
                self.rvec = arvec.copy()
            elif isinstance(arvec,list) and len(arvec) == 3:
                self.rvec = Vec3(*arvec)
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

    def getRvec(self, be_verbose=False) -> Vec3:
        if self.rvec is None and be_verbose:
            print(f"{self.__class__.__name__}.getRvec(): position vector not set yet - skipped!")
        return self.rvec

# end of class Atom


class AtomSet(Atom):

    """
    Class **AtomSet** - defines attributes and methods for an `atom set` object.
    It extends class **Atom** by providing an iterable collection (list) of atoms,
    each with its own attributes.

    **AtomSet** is also a *parent* class for class **Molecule** (see below).
    In contrast to Molecule, AtomSet does not assume any internal structure
    or bonding between atoms, so no intrinsic geometrical topology can be
    imposed within an AtomSet object.

    Most of the AtomSet attributes extend the Atom attributes appropriately 'promoted',
    e.g. by summation over all the atoms present (see `mass`, `charge`, `rvec`).

    **NOTE 1:** AtomSet object can be initiated in four different scenarios:

    1) with a single atom (`atoms` = `Atom`), then `nitems` -> 1 (i.e. reset to 1),
    more atoms can be added and their positions (re-)set later on. In this case
    the created AtomSet object and all atom objects added to it can have distinct attributes.

    2) with a list of atoms (`atoms` = [`Atom`, `Atom`, ...],
    then `nitems` -> len(`atoms`)). In this case the created AtomSet object and all atom objects
    added to it can have distinct attributes.

    3) with a list of atom positions (`arvecs` = [`Vec3`, `Vec3`, ...] and `atoms = None`),
    then `nitems` -> len(`arvecs`) and all initially populated atoms will have the same attributes
    (i.e. `aname`, `atype`, `amass` and `achrg` as in the AtomSet initialisation call);
    more atoms can be added later on.

    4) if `atoms` = `None` and `arvecs` = `None`, while `nitems` > 0, then
    all initially populated atoms will have the same attributes (i.e. `aname`, `atype`,
    `amass` and `achrg` as in the AtomSet initialisation call); more atoms can be added
    and their positions (re-)set later on.

    **NOTE 2:** AtomSet *rvec* is equivalent to its center of mass (COM),
    see **getRvec()** and **getRcom()** methods, whereas *rcog* is the center
    of geometry (COG) which is equivalent to COM with masses of all atoms set
    to unity, see **getRcog()** and **getRvecs()** methods.

    Parameters
    ----------
    aname : str
            atom (set) name - *either* atom name for the entire set *or* equivalent to `resname` / `molname` for Molecule
    atype : str
            atom (set) type - *either* atom type for the entire set *or* equivalent to `restype` / `moltype` for Molecule
    amass : float
            atom set mass (a.u.) - sum of atom masses
    achrg : float
            atom electrical charge (e) - sum of atom charges
    nitems: int
            number of atoms to populate with the same attributes (`atoms = None` and `arvecs = None`)
    atoms : list / Atom
            either list of Atom objects or a single Atom object (then `nitems` -> `len(atoms)` or 1)
    arvecs : list
            list of *Vec3* objects holding atoms' Cartesian coordinates (`atoms = None`, then `nitems` -> `len(arvecs)`)
    aindx : int
            atom set index in a higher level molecular (sub-) set or system it belongs to
    be_verbose : bool
            flag to toggle output verbosity [**TODO: check for consistency**]
    """

    def __init__(self, aname='none', atype='none', amass=0.0, achrg=0.0, nitems=0,
                 atoms=None, arvecs=None, aindx: int = -1, be_verbose=False):
        self.name = aname
        self.type = atype
        self.mass = 0.0
        self.chrg = 0.0
        self.indx = aindx
        self.rvec = None
        self.rcog = None
        self.nitems = 0
        self.items = []
        self.isMassElems = False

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
        rcog = Vec3()
        rcom = Vec3()
        for i in range(self.nitems):
            if isinstance(self.items[i].rvec, Vec3):
                rcog = rcog + self.items[i].rvec
                rcom = rcom + self.items[i].rvec * self.items[i].mass
                mass += self.items[i].mass
                chrg += self.items[i].chrg
                ntot += 1
            elif be_verbose:
                print(f"{self.__class__.__name__}('{aname}', '{atype}'): "
                      f"atom '{self.items[i].name}' "
                      f"with undefined 'rvec' does not contribute to totals!")
        if ntot < self.nitems and be_verbose:
            print(f"{self.__class__.__name__}('{aname}', '{atype}'): "
                  f"{self.nitems-ntot} atoms incomplete and do not contribute totals!")
        if ntot > 0:
            rcog = rcog / float(ntot)
        if mass > 0.0:
            rcom = rcom / mass
        elif be_verbose:
            print(f"{self.__class__.__name__}('{aname}', '{atype}'): "
                  f"atom masses sum up to zero!")
        self.mass = mass
        self.chrg = chrg
        self.rcog = rcog
        super(AtomSet, self).__init__(self.name, self.type, self.mass, self.chrg, aindx=0,
                                      arvec=rcom, be_verbose=be_verbose)
        self.bone_beg = 0
        self.bone_end = self.nitems-1
        if be_verbose:
            print(f"{self.__class__.__name__}('{aname}', '{atype}'):"
                  f" Check mass = {self.mass},"
                  f" charge = {self.chrg};"
                  f" beg = {self.bone_beg},"
                  f" end = {self.bone_end}\n"
                  f" Rcom = {self.rvec}\n"
                  f" Rcog = {self.rcog}\n")

    def __repr__(self):
        return "{self.__class__.__name__} => {{ name: '{self.name}', type: '{self.type}', " \
               "mass: {self.mass}, charge: {self.chrg}, nitems: {self.nitems};\n " \
               "rvec: {self.rvec};\n rcog: {self.rcog} }}".format(self=self)

    def __del__(self):
        while len(self.items) > 0:
            del self.items[len(self)-1]
        del self.items
        del self.rvec
        del self.rcog

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        return self.items[i]

    def copy(self):
        """
        **Returns** a new AtomSet object with the same attributes as `self`
        """
        return AtomSet(self.name, self.type, self.mass, self.chrg, self.nitems, self.items)

    def addItem(self, atom: Atom, do_refresh=True) -> None:
        """
        **Appends new Atom object** `atom` to the end of `self.items` list;
        if `do_refresh=True`, then also updates all cumulative attributes:
        `self.mass`, `self.charge`, `self.rvec` (COM) and `self.rcog` (COG).
        """
        self.items.append(atom)
        self.nitems = len(self.items)
        if do_refresh:
            self.rvec *= self.mass
            self.mass += atom.mass
            self.chrg += atom.chrg
            self.rvec += atom.rvec * atom.mass
            self.rvec /= self.mass
            self.rcog *= self.nitems-1
            self.rcog += atom.rvec
            self.rcog /= self.nitems

    def popItem(self, indx: int, do_refresh=True):
        """
        **Removes Atom object** with index `indx` from `self.items` list;
        if `do_refresh=True`, then also updates all cumulative attributes:
        `self.mass`, `self.charge`, `self.rvec` (COM) and `self.rcog` (COG).
        """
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

    def setBoneBeg(self, ib : int = 0) -> None:
        """
        **Sets atom index** for the `beginning` of AtomSet *bone vector*.
        """
        if -1 < ib < len(self.items):
            self.bone_beg = ib
        else:
            self.bone_beg = 0

    def getBoneBeg(self) -> int:
        return self.bone_beg

    def setBoneEnd(self, ie : int = 0) -> None:
        """
        **Sets atom index** for the `end` of AtomSet *bone vector*.
        """
        if -1 < ie < len(self.items):
            self.bone_end = ie
        else:
            self.bone_end = len(self.items) - 1

    def getBoneEnd(self) -> int:
        return self.bone_end

    def setMass(self, *args, **kwargs) -> None:
        """
        **Sets the total mass** of an AtomSet object to the sum of atom masses.
        """
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for atom in self.items:
                self.mass += atom.mass

    def setMassElems(self) -> bool:
        """
        **Attempts to assign atom masses** from the periodic table (see module mendeleyev.Chemistry).
        If any atom is not found in the periodic table (by the first one or two letters of its name),
        the total mass of AtomSet remains the same, as it was prior to the call.

        If successful, total mass of AtomSet `self.mass` is updated
        (`self.rvec` and `self.rcog` still need to be updated!).

        Returns
        -------
        True - if the total mass has been successfully (re-)set by summing up the corresponding elements' masses.
        False - otherwise.
        """
        success = False
        self.nitems = len(self.items)
        if self.nitems > 0:
            success = True
            mass = 0.0
            for atom in self.items:
                if not atom.setMassElem():
                    success = False
                    break
                mass += atom.getMass()
            if success:
                self.mass = mass
        self.isMassElems = success
        return success

    def getMass(self, isupdate=False) -> float:
        if isupdate:
            self.setMass()
        return self.mass

    def setCharge(self, *args, **kwargs) -> None:
        """
        **Sets the total charge** of an AtomSet object to the sum of atom charges.
        """
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for atom in self.items:
                self.chrg += atom.chrg

    def getCharge(self, isupdate=False) -> float:
        if isupdate:
            self.setCharge()
        return self.chrg

    def refresh(self) -> None:
        """
        **Recalculates** the cumulative attributes:
        `self.mass`, `self.charge`, `self.rvec` (COM) & `self.rcog` (COG).
        """
        if self.rcog is not None:
            del self.rcog
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            self.rcog = Vec3()
            for atom in self.items:
                self.mass += atom.mass
                self.chrg += atom.chrg
                self.rcog += atom.rvec
                self.rvec += atom.rvec * atom.mass
            self.rvec = self.rvec / self.mass
            self.rcog = self.rcog / float(self.nitems)

    def updateRcom(self) -> None: # center of mass
        """
        **Updates Vec3 object:** `self.rvec` (COM),
        which entails recalculating `self.mass` too.
        """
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

    def getRvec(self, isupdate=False) -> Vec3: # center of mass
        """
        **Returns Vec3 object:** `self.rvec` (COM).

        Parameters
        ----------
        isupdate: bool
            flag to invoke updating `self.rvec`
        """
        if isupdate:
            self.updateRcom()
        return self.rvec

    def getRcom(self, isupdate=False) -> Vec3: # center of mass
        """
        **Calls** self.getRvec(`isupdate`)
        """
        return self.getRvec(isupdate)

    def updateRcog(self) -> None: # center of geometry
        """
        **Updates Vec3 object:** `self.rcog` (COG) only.
        """
        if self.rcog is not None:
            del self.rcog
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rcog = Vec3()
            for atom in self.items:
                self.rcog += atom.rvec
            self.rcog = self.rcog / float(self.nitems)

    def getRcog(self, isupdate=False) -> Vec3: # center of geometry
        """
        **Returns Vec3 object:** `self.rcog` (COG).

        Parameters
        ----------
        isupdate: bool
            flag to invoke updating `self.rcog`
        """
        if isupdate:
            self.updateRcog()
        return self.rcog

    def updateRvecs(self) -> None: # centers of mass / geometry
        """
        **Updates two Vec3 objects:** `self.rvec` (COM) and `self.rcog` (COG) in one go,
        which entails recalculating `self.mass` too.
        """
        if self.rcog is not None:
            del self.rcog
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            self.rcog = Vec3()
            for atom in self.items:
                self.mass += atom.mass
                self.rcog += atom.rvec
                self.rvec += atom.rvec * atom.mass
            self.rvec = self.rvec / self.mass
            self.rcog = self.rcog / float(self.nitems)

    def getRvecs(self, isupdate=False): # centers of mass / geometry
        """
        **Returns two Vec3 objects:** `self.rvec`, `self.rcog` (COM & COG).

        Parameters
        ----------
        isupdate: bool
            flag to invoke updating `self.rvec` and `self.rcog`.
        """
        if isupdate:
            self.updateRvecs()
        return self.rvec, self.rcog

    def getRvecBetween(self, i: int, j: int, be_verbose=False) -> Vec3:
        """
        **Returns Vec3 object** for the vector connecting `i`-th and `j`-th atoms
        """
        rvec = None  # Vec3()
        lmax = len(self.items)
        if -1 < j < lmax and -1 < i < lmax:
            rvec = self.items[j].getRvec(be_verbose) - self.items[i].getRvec(be_verbose)
        elif be_verbose:
            print(f"{self.__class__.__name__}.getRvecBetween(): cannot calculate Rvec "
                  f"between items {i} & {j} outside range [0,{len(self.items)-1}]"
                  f" - skipped!" )
        return rvec

    def getBoneRvec(self, be_verbose=False) -> Vec3:
        """
        **Returns Vec3 object** for the `bone` vector of AtomSet
        defined by atom indices `self.bone_beg` -> `self.bone_end`
        """
        rvec = None  # Vec3()
        if len(self.items) > 0:
            rvec = self.items[self.bone_end].getRvec(be_verbose) - self.items[self.bone_beg].getRvec(be_verbose)
        elif be_verbose:
            print(f"{self.__class__.__name__}.getBoneRvec(): no items set yet"
                  f" - skipped!" )
        return rvec

    def setRvecAt(self, arvec=None, be_verbose=False) -> None:
        """
        **Translates AtomSet** by (`arvec - self.rvec`) thereby setting COM to `arvec`
        (also updates `self.rcog` accordingly)
        """
        if isinstance(arvec, Vec3):
            rcur = Vec3()
            if isinstance(self.rvec, Vec3):
                rcur = self.rvec
                dvec = arvec - rcur
                self.rvec += dvec
            else:
                #super(AtomSet, self).setRvec(arvec, be_verbose)
                self.rvec = arvec
                dvec = arvec
            if isinstance(self.rcog, Vec3):
                self.rcog += dvec
            for atom in self.items:
                if isinstance(atom.rvec, Vec3):
                    atom.rvec += dvec
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvecAt(): The input (list?) does not qualify "
                  f"as Vec3(float, float, float) - skipped!")

    def setRcogAt(self, arcog=None, be_verbose=False) -> None:
        """
        **Translates AtomSet** by (`arcog - self.rcog`) thereby setting COG to `arcog`
        (also updates `self.rvec` accordingly)
        """
        if isinstance(arcog, Vec3):
            rcur = Vec3()
            if isinstance(self.rcog,Vec3):
                rcur = self.rcog
                dvec = arcog - rcur
                self.rcog += dvec
            else:
                self.rcog = arcog
                dvec = arcog
            if isinstance(self.rvec,Vec3):
                self.rvec += dvec
            for atom in self.items:
                if isinstance(atom.rvec, Vec3):
                    atom.rvec += dvec
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRcogAt(): Input 'arcog' "
                  f"does not qualify as Vec3(float, float, float) - skipped!")

    def setRvecFor(self, ai, arvec=None, be_verbose=False) -> None:
        """
        **Sets atom coordinates** for `ai`-th atom to `arvec`
        and updates `self.rvec` and `self.rcog` (COM and COG) accordingly
        """
        if isinstance(arvec, Vec3):
            if isinstance(self.items[ai].rvec, Vec3):
                self.items[ai].setRvec(arvec, be_verbose)
                self.updateRvecs()
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvecFor(): The input for atom # {ai} "
                  f"does not qualify as Vec3(float, float, float) - skipped!")

    def setRvecsFor(self, first, last, arvecs=None, be_verbose=False) -> None:
        """
        **Sets atom coordinates** for atoms [`first`,..., `last`] to `arvecs`
        (list of Vec3 objects) and updates `self.rvec` and `self.rcog` (COM and COG) accordingly
        """
        if isinstance(arvecs, list) and len(arvecs) >= (last - first + 1) and isinstance(arvecs[0], Vec3):
            for i in range(last - first + 1):
                self.items[first + i].setRvec(arvecs[i], be_verbose)
            self.updateRvecs()
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvecsFor(): The input for atoms # {first} ... {last} "
                  f"does not qualify as [Vec3(float, float, float)]*{last-first+1} - skipped!")

    def moveBy(self, dvec=None, be_verbose=False) -> None:
        """
        **Translates AtomSet** by `dvec` and updates `self.rvec` and `self.rcog` accordingly
        """
        if isinstance(dvec, Vec3):
            self.rcog += dvec
            self.rvec += dvec
            for atom in self.items:
                atom.rvec += dvec
        elif be_verbose:
            print(f"{self.__class__.__name__}.moveBy(): The input (list?) does not qualify "
                  f"as Vec3(float, float, float) - skipped!")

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
        self.topBonds = None
        self.topAngls = None
        self.topDihds = None
        # AB: atom indices (deprecate?)
        #self.heavyIDs = []
        #self.totalIDs = {}
        #self.name = super(Molecule, self).name
        #self.type = super(Molecule, self).type

    def __del__(self):
        super(Molecule,self).__del__()  # unresolved for class 'Object'
        # for reference:
        #while len(self.items) > 0:
        #    del self.items[len(self)-1]
        #del self.items
        #del self.rvec

    # def updateRvec(self):
    #     super(Molecule,self).updateRcom()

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
            nbonds = 0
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
                        bdist = pairList2[0][1]
                        minVar = abs(dist12 - bdist)
                        if (nbonds + brank) < abs(atomValen[ia1][0]):
                            minVar = 10.0
                            for pdist in pairList2:
                                var12 = abs(dist12 - pdist[1])
                                if var12 < minVar:
                                    minVar = var12
                                    brank = float(pdist[-1])
                                    bdist = pdist[1] # pairDist2[pairList2.index(pdist)]
                        nbonds += brank
                        atomGroup[ia1].append([ia1, ia2, dist12, atomElems[ia1], atomElems[ia2],
                                               brank, distMin, distMax, minVar])
                        molBonds.append([(ia1, ia2), -1, bdist, brank,
                                         (atomElems[ia1], atomElems[ia2]), dist12])

        # print(f"\n{class_method}: "
        #       f"atomGroups ({len(atomGroup)}) = ", *atomGroup, sep='\n')

        # for iagrp0 in range(len(atomGroup)):
        #     agrp0 = atomGroup[iagrp0]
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

        for iagrp0 in range(len(atomGroup)):
            agrp0 = atomGroup[iagrp0]
            bsum = 0
            for iagrp1 in range(len(agrp0)):
                agrp1 = atomGroup[iagrp0][iagrp1]
                bsum += agrp1[5]
                print(''.join('{:>5}{:>5}{:>8.3f}{:>5}{:>5}{:>5}{:>8.3f}{:>8.3f}{:>8.3f}'.format(*agrp1))
                      + ' {:>5}'.format(bsum))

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
        molGroups = []
        molBonds  = []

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

        # AB: collecting atoms' details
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
            atomNums = re.sub(r'\D', '', gatomName)
            aprvNums = ''
            if iatm > 0:
                aprvNums = re.sub(r'\D', '', atomNames[iatm - 1])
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
        #      f"Found atom groups 0 ({len(molGroups)}) = ",*molGroups, sep='\n')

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
            pairDist1 = [pdist for pdist in listAtomDist if atomElems[ia1] == pdist[0][0]]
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
              f"Found atom groups ({len(molGroups)}) = ", *molGroups, sep='\n')

        print(f"\n{class_method}: "
              f"Found bonds ({len(molBonds)}) =", *molBonds, sep='\n')
    # end of guessBondsFromAtomNames()

    # *** MARIAM's original code (somewhat amended by Andrey) - START ***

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
            digit = re.sub(r'\D', '', gname)
            prevDigit = re.sub(r'\D', '', molAtoms[idx-1])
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

    # AB: The two (Mariam's) methods below - setSmlBonds() & setSmlAngles() -
    # produce the same lists as the more elaborate (Andrey's) method setSmilesTopology():
    # self.totalBnd & self.totalAng and set self.smileTop = topology obtained from Smiles
    # However, setSmilesTopology() also creates dictionaries: self.topBonds & self.topAngls
    # and self.topology which contain extra info/details and are more convenient
    # for printing out the molecular topology in YAML and Gromacs .itp formats (see below)

    def setSmlBonds(self, topology: list):
        #class_method = f"{self.__class__.__name__}.setSmlBonds()"
        class_method = f"{self.setSmlBonds.__qualname__}()"

        # bondChar = {1.0: ('s','-'), 1.5: ('a',':'), 2.0: ('d','='), 3.0: ('t','#'), 4.0: ('q','$')}
        bondChar = Chemistry.brank2char
        bondFunc = 1
        bondsTot = []
        insertsH = 0
        for mi in range(len(topology)):
            me = topology[mi]
            atomElem1 = me[0]
            hatoms = me[1]['hatoms']
            mindex = mi + insertsH
            if hatoms > 0:
                # MD: Dealing with missing hydrogen atoms to be added
                bondRank  = 1.0
                bondChar0 = bondChar[bondRank][0]
                bondChar1 = bondChar[bondRank][1]
                for ih in range(0, hatoms):
                    bondType = atomElem1 + bondChar0 + 'H'
                    bondDist = Chemistry.ebonds[bondType]['dist']
                    bondsTot.append([[mindex, mindex + ih + 1], bondFunc, bondDist, bondRank,
                                     bondType.replace(bondChar0, bondChar1)])
                insertsH += hatoms
            if len(me[1]['bonds']) > 0:
                # MD: Dealing with backbone bonds between heavy atoms
                for bondList in me[1]['bonds']:
                    atomElem2 = topology[bondList[0]][0]
                    insertsH2 = insertsH + \
                                int(sum([topology[ib][1]['hatoms'] for ib in range(mi+1,bondList[0])]))
                    bondRank = bondList[1]
                    bondType = atomElem1 + bondChar[bondRank][0] + atomElem2
                    bondDist = Chemistry.ebonds[bondType]['dist']
                    bondsTot.append([[mindex, bondList[0] + insertsH2], bondFunc, bondDist, bondRank,
                                     bondType.replace(bondChar[bondRank][0], bondChar[bondRank][1])])
        self.smileTop = topology
        #self.totalBnd = bondsTot
        self.setBonds(bondsTot)  #, True)

        print(f"\n{class_method}: Found bonds ({len(self.totalBnd)}) =",
              *self.totalBnd, sep='\n')
    # end of setSmlBonds()

    def getSmlBonds(self):
        return self.totalBnd

    def setSmlAngles(self, topology: list):
        #class_method = f"{self.__class__.__name__}.setSmlAngles()"
        class_method = f"{self.setSmlAngles.__qualname__}()"

        # bondChar = {1.0: ('s','-'), 1.5: ('a',':'), 2.0: ('d','='), 3.0: ('t','#'), 4.0: ('q','$')}
        bondChar = Chemistry.brank2char

        if self.totalBnd is not None:
            # MD: Obtaining Angle Triplets
            insertsH = 0

            for mi in range(len(topology)):
                me = topology[mi]
                mbonds = me[1]["geometry"]
                hatoms = me[1]['hatoms']
                mindex = mi + insertsH
                insertsH  += hatoms
                bondsBckwd = []
                bondsForwd = []
                angTriplet = []

                atomElem1 = ''
                atomElem2 = me[0]
                atomElem3 = ''

                if mindex > 0:
                    for i in range(mindex):
                        if self.totalBnd[i][0][1] == mindex:
                            bchar = bondChar[self.totalBnd[i][3]][1]
                            bondsBckwd.append([self.totalBnd[i][0][0], bchar,
                                               self.totalBnd[i][-1][:self.totalBnd[i][-1].index(bchar)]])

                for i in range(mindex, len(self.totalBnd)):
                    if self.totalBnd[i][0][0] == mindex: #and self.totalBnd[i][0][1] not in bondsForwd:
                        bchar = bondChar[self.totalBnd[i][3]][1]
                        bondsForwd.append([self.totalBnd[i][0][1], bchar,
                                           self.totalBnd[i][-1][self.totalBnd[i][-1].index(bchar)+1:]])

                # if len(bondsBckwd) > 1:
                #     for i in range(len(bondsBckwd) - 1):
                #         for j in range(i + 1, len(bondsBckwd)):
                #             atomElem1 = bondsBckwd[i][-1] + bondsBckwd[i][1]
                #             atomElem3 = bondsBckwd[j][1] + bondsBckwd[j][-1]
                #             angTriplet.append([(bondsBckwd[i][0], mindex, bondsBckwd[j][0]),
                #                                atomElem1 + atomElem2 + atomElem3])

                if len(bondsBckwd) > 1:
                    i = -1
                    for ib in bondsBckwd[:-1]:
                        i += 1
                        atomElem1 = ib[-1] + ib[1]
                        for jb in bondsBckwd[i+1:]:
                            atomElem3 = jb[1] + jb[-1]
                            angTriplet.append([(ib[0], mindex, jb[0]),
                                               atomElem1 + atomElem2 + atomElem3])

                for ib in bondsBckwd:
                    atomElem1 = ib[-1] + ib[1]
                    for jb in bondsForwd:
                        atomElem3 = jb[1] + jb[-1]
                        angTriplet.append([(ib[0], mindex, jb[0]),
                                           atomElem1 + atomElem2 + atomElem3])

                if len(bondsForwd) > 1:
                    i = -1
                    for ib in bondsForwd[:-1]:
                        i += 1
                        atomElem1 = ib[-1] + ib[1]
                        for jb in bondsForwd[i+1:]:
                            atomElem3 = jb[1] + jb[-1]
                            angTriplet.append([(ib[0], mindex, jb[0]),
                                               atomElem1 + atomElem2 + atomElem3])

                # if len(bondsForwd) > 1:
                #     for i in range(len(bondsForwd) - 1):
                #         for j in range(i + 1, len(bondsForwd)):
                #             atomElem1 = bondsForwd[i][-1] + bondsForwd[i][1]
                #             atomElem3 = bondsForwd[j][1] + bondsForwd[j][-1]
                #             angTriplet.append([(bondsForwd[i][0], mindex, bondsForwd[j][0]),
                #                                atomElem1 + atomElem2 + atomElem3])

                # print(f"\n{class_method}: Angle Triplets for atom '{me[0]}' ({mi}): {angTriplet}")

                # MD: Determining mean bond angles:
                if me[1]["isaroma"] and mbonds > 3:
                    print(
                        f"{class_method}: Incorrect bond number {mbonds} for atom '{me[0]}' "
                        f"({mi}) that seems to belong to an 'aromatic' ring (isAroma = True)!..")
                if mbonds == 4 or (
                        len(me[1]["rings"]) > 0 and not me[1]["isaroma"]):  # tetrahedral bonds arrangement
                    # if hatoms in {3,4}:  # tetrahedral bonds arrangement
                    #print(f"{class_method}: Tetrahedral bonding for atom '{me[0]}'")
                    for triplet in angTriplet:
                        self.totalAng.append([triplet[0], 5, 109.5, triplet[1]])

                elif mbonds == 3:  # in-plane triplet (equilateral triangle)
                    # elif hatoms == 2:   # in-plane triplet (equilateral triangle)
                    #print(f"{class_method}: In-plane triplet bonding for atom '{me[0]}'")
                    for triplet in angTriplet:
                        self.totalAng.append([triplet[0], 5, 120.0, triplet[1]])

                elif mbonds == 2:  # linear bonding
                    # elif hatoms == 1:  # linear bonding
                    if me[0] in {'O', 'S'}:  # -O- bonds are 'tetrahedral'
                        #print(f"{class_method}: Tetrahedral bonding for atom '{me[0]}'")
                        for triplet in angTriplet:
                            self.totalAng.append([triplet[0], 5, 109.5, triplet[1]])
                    else:
                        #print(f"{class_method}: Linear bonding for atom '{me[0]}'")
                        for triplet in angTriplet:
                            self.totalAng.append([triplet[0], 5, 180.0, triplet[1]])
                elif mbonds == 1:  # final atom without hydrogens
                    #print(f"{class_method}: Terminal bonding for atom '{me[0]}'")
                    for triplet in angTriplet:
                        self.totalAng.append([triplet[0], 5, 109.5, triplet[1]])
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

    def setBonds(self, bondList: list, verbose=False):
        self.totalBnd = bondList
        if verbose:
            print(f"\n{self.__class__.__name__}.setBonds({len(self.totalBnd)}): ",
                  *self.totalBnd, sep='\n')

    def getBonds(self):
        #if self.totalBnd is not None:
        return self.totalBnd

    def setTopBonds(self, bndDictList: list, verbose=False):
        self.topBonds = bndDictList
        if verbose:
            print(f"\n{self.__class__.__name__}.setTopBonds({len(self.topBonds)}): ",
                  *self.topBonds, sep='\n')

    def getTopBonds(self):
        #if self.totalAng is not None:
        return self.topBonds

    def setAngles(self, angleList: list, verbose=False):
        self.totalAng = angleList
        if verbose:
            print(f"\n{self.__class__.__name__}.setAngles({len(self.totalAng)}): ",
                  *self.totalAng, sep='\n')

    def getAngles(self):
        #if self.totalAng is not None:
        return self.totalAng

    def setTopAngles(self, angDictList: list, verbose=False):
        self.topAngls = angDictList
        if verbose:
            print(f"\n{self.__class__.__name__}.setTopAngles({len(self.topAngls)}): ",
                  *self.topAngls, sep='\n')

    def getTopAngles(self):
        #if self.totalAng is not None:
        return self.topAngls

    # *** MARIAM's original code (somewhat amended by Andrey) - END ***

    def setBonesFromSmiles(self, smilesTopology: list, verbose=False):
        #class_method = f"{self.__class__.__name__}.setBonesFromSmiles()"
        class_method = f"{self.setBonesFromSmiles.__qualname__}()"
        if smilesTopology is None:
            print(f"\n{class_method}: Input SMILES topology is None! - skipping ...\n")
            return
        else:
            if self.smileTop is not None and verbose:
                print(f"\n{class_method}: New SMILES topology for molecule "
                      f"'{self.getName()}' # {self.getIndex()} ...")
            self.smileTop = smilesTopology
            if verbose:
                print(f"\n{class_method}: Setting SMILES topology ({len(self.smileTop)}) = ",
                      *self.smileTop, sep='\n')
        # if verbose:
        #     print(f"\n{class_method}: Working out bonds, angles, etc ...")

        # AB: The input for this method is the backbone topology generated upon
        # parsing molecule's SMILES string, i.e. a list of heavy (non-hydrogen) atoms:
        # [ element, { valency: int, charge: int, hatoms: int, cbonds: int, geometry: int,
        #              isaroma: bool, bonds: [], angles: [], branch: [], rings: [], runits: [] } ) ],
        # where all lists, except 'angles', are supposed to be correctly filled in.

        if self.bonesBnd is not None and len(self.bonesBnd) > 0:  self.bonesBnd = []
        if self.bonesAng is not None and len(self.bonesAng) > 0:  self.bonesAng = []
        if self.bonesDih is not None and len(self.bonesDih) > 0:  self.bonesDih = []

        topol = self.smileTop
        self.bonesTop = [ dict( indices=(ia, [atm[0] for atm in topol[:ia+1]].count(atop[0])),
                                element=atop[0], # atom's base chemical element
                                retinue='',   # atom's bonding environment (used internally)
                                type=atop[0], # atom's type in .itp and .gro files
                                name=atop[0], # atom's name in .itp and .gro files
                                isaroma=atop[1]['isaroma'], # flag for 'aromatic' neighbourhood
                                charge=atop[1]['charge'],
                                valency=atop[1]['valency'],
                                geometry=atop[1]['geometry'],
                                hatoms=atop[1]['hatoms'],
                                bonds=atop[1]['bonds'],
                                angles=atop[1]['angles']
                                )
                                for ia, atop in enumerate(topol) ]

        if verbose:
            print(f"\n{class_method}: Initial list of backbone atoms ({len(self.bonesTop)}) =",
                  *self.bonesTop, sep='\n')
    # end of setBonesFromSmiles

    def setBonesBnd(self, verbose=False):
        # class_method = f"{self.__class__.__name__}.setBonesFromSmiles()"
        class_method = f"{self.setBonesBnd.__qualname__}()"
        if self.bonesTop is None:
            print(f"\n{class_method}: Backbone topology has not been set yet, "
                  f"so no bonding info! - skipping ...\n")
            return
        if self.bonesBnd is not None and len(self.bonesBnd) > 0:  self.bonesBnd = []

        bondFunc = -1
        for ia, atop in enumerate(self.bonesTop):
            element1 = atop['element']
            ib = 0
            for tbond in atop['bonds']:
                ib += 1
                element2 = self.bonesTop[tbond[0]]['element']
                bondRank = tbond[1]
                bondType = element1 + Chemistry.brank2char[bondRank][0] + element2
                bondDist = Chemistry.ebonds[bondType]['dist']
                self.bonesBnd.append([ (ia, tbond[0]),  bondFunc, bondDist, bondRank,
                                       bondType.replace(Chemistry.brank2char[bondRank][0],
                                                        Chemistry.brank2char[bondRank][1]) ])
                #atop['bonds'][ib-1]=(tbond[0], tbond[1], bondDist)

        #if verbose:
        print(f"\n{class_method}: Backbone bonds ({len(self.bonesBnd)}) =",
              *self.bonesBnd, sep='\n')
    # end of setBonesBnd

    def _AtomGeometry(self, mi: int = 0):
        #mi = atop['indices'][1]
        #atom = self.bonesTop[mi]
        me = self.smileTop[mi]
        if me[0] == 'H':
            return 1, 0.0
        isAroma = me[1]['isaroma']
        mbonds = me[1]['geometry']
        # cbonds = me[1]['cbonds']
        # hatoms = me[1]['hatoms']
        if (mbonds == 4 or # AB: 'aromatic' atoms correspond to mbonds == 3
                (len(me[1]['rings']) > 0 and not me[1]['isaroma'])):
            # tetrahedral bonds arrangement
            angMean = 109.5
            #atom['geometry'] = 4
        elif mbonds == 3:  # in-plane triplet
            angMean = 120.0
            #atom['geometry'] = 3
        elif mbonds == 2:  # linear bonding
            if me[0] in {'O', 'S'}:  # -O- & -S- bonds are 'tetrahedral'
                angMean = 109.5
                #atom['geometry'] = 4
            else:
                angMean = 180.0
                #atom['geometry'] = 2
        elif mbonds == 1:  # final atom without hydrogens
            angMean = 0.0
            #atom['geometry'] = 1
        else:
            angMean = 0.0
            #atom['geometry'] = 0
        return mbonds, angMean
    # end of _AtomGeometry():

    def setBonesAng(self, verbose=False):
        # class_method = f"{self.__class__.__name__}.setBonesFromSmiles()"
        class_method = f"{self.setBonesAng.__qualname__}()"
        if self.bonesTop is None:
            print(f"\n{class_method}: Backbone topology has not been set yet, "
                  f"so no bonding info! - skipping ...\n")
            return
        if self.bonesBnd is None:
            print(f"\n{class_method}: Backbone bonds have not been set yet, "
                  f"so no bonding nor angles info! - skipping ...\n")
            return
        elif len(self.bonesBnd) < 1:
            print(f"\n{class_method}: Backbone bonds have not been set yet, "
                  f"so no bonding nor angles info! - skipping ...\n")
            return
        if self.bonesAng is not None and len(self.bonesAng) > 0:  self.bonesAng = []
        #if self.bonesDih is not None and len(self.bonesDih) > 0:  self.bonesDih = []

        angFunc = -1
        bondList = [bond[0] for bond in self.bonesBnd]
        for ia, atom in enumerate(self.bonesTop):
            atype = atom['element']
            mbonds, angMean = self._AtomGeometry(ia)

            bondsT = []
            for ib in range(ia):
                bondsT.extend([ ib for bond in self.bonesTop[ib]["bonds"] if ia == bond[0]])
            bondsT.extend([ bond[0] for bond in atom["bonds"] ])

            for ib1 in range(len(bondsT)-1):
                ia1 = bondsT[ib1]
                bpair1 = tuple(sorted([ia, ia1]))
                ibond1 = bondList.index(bpair1)
                brank1 = self.bonesBnd[ibond1][3]
                bchar1 = Chemistry.brank2char[brank1][-1]

                for ib2 in range(ib1+1,len(bondsT)):
                    ia2 = bondsT[ib2]
                    atype1 = self.bonesTop[ia1]['element']
                    atype2 = self.bonesTop[ia2]['element']
                    bpair2 = tuple(sorted([ia,ia2]))
                    ibond2 = bondList.index(bpair2)
                    brank2 = self.bonesBnd[ibond2][3]
                    bchar2 = Chemistry.brank2char[brank2][-1]
                    # aname1 = self.bonesTop[ia1]['name']
                    # aname2 = self.bonesTop[ia2]['name']
                    # angName = aname1 + bchar1 + aname + bchar2 + aname2
                    angtype= atype1 + bchar1 + atype + bchar2 + atype2
                    self.bonesAng.append([(ia1, ia, ia2), angFunc, angMean, angtype])
                    atom["angles"].append((ia1, ia, ia2, angMean))  # , angName))

        #if verbose:
        print(f"\n{class_method}: Backbone angles ({len(self.bonesAng)}) =",
              *self.bonesAng, sep='\n')
    # end of setBonesAng

    def setSmilesTopology(self, smilesTopology: list, atomStyle: int = 0, verbose=False):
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

        if smilesTopology is None:
            print(f"\n{class_method}: Input SMILES topology is None! - skipping ...\n")
            return
        else:
            self.setBonesFromSmiles(smilesTopology, verbose)
            self.setBonesBnd(verbose)
            self.setBonesAng(verbose)
            print(f"\n{class_method}: Backbone atoms ({len(self.bonesTop)}) =",
                  *self.bonesTop, sep='\n')

        if verbose:
            print(f"\n{class_method}: Working out bonds, angles, etc ...")

        if self.totalBnd is not None and len(self.totalBnd) > 0:  self.totalBnd = []
        if self.totalAng is not None and len(self.totalAng) > 0:  self.totalAng = []
        if self.totalDih is not None and len(self.totalDih) > 0:  self.totalDih = []

        #topol = self.smileTop
        bonesAtm = self.bonesTop
        bonesBnd = self.bonesBnd

        # AB: lists of dictionaries (for topology representation)
        molAtoms = []
        molBonds = []
        molAngls = []
        molDihds = []

        # AB: ordinary lists (possibly mixed)
        bondsTot  = []
        anglesTot = []
        atomElems = []

        atomStyle = 0 # 2 #1
        bondFunc = -1
        ibShift  = 0
        for ia in range(len(bonesAtm)):
            atom = bonesAtm[ia]
            hbonds = atom['hatoms']
            atomElem = atom['element']
            elemIndx = 1
            molElems = [ elem[0] for elem in atomElems]

            # AB: keep track of elements' indexing within the molecule
            if atomElem not in molElems:
                atomElems.append([atomElem, 1])
                elemIndx = len(atomElems) - 1
            else:
                elemIndx = molElems.index(atomElem)
                atomElems[elemIndx][1] += 1

            # AB: figure out bonding environment for atoms not bonded with hydrogens
            bndAtm = ''
            bndEnv = ''
            bondsB = []
            batoms = []
            banums = []
            baindx = -1
            if ia > 0:
                for ib in range(ia):
                    iab = ia-ib-1
                    bondList = [bond[0] for bond in self.bonesTop[iab]["bonds"]]
                    bondsB.extend(bondList)
                    if ia in bondList:
                        abname = self.bonesTop[iab]['element']
                        if ia-iab > 1 or abname != 'C':
                            if atomStyle == 2:
                                bndAtm+= abname+str(self.bonesTop[iab]['indices'][1])
                            elif atomStyle == 1:
                                bndAtm+= abname+str(iab+1)
                        if abname in batoms:
                            banums[baindx] += 1
                        else:
                            batoms.append(abname)
                            banums.append(1)
                            baindx += 1
            if ia < len(self.bonesTop):
                bondList = [ bond[0] for bond in atom["bonds"] ]
                for iab in bondList:
                    abname = self.bonesTop[iab]['element']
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

            atomName = atomElem
            if atomStyle == 0:
                atomName += str(ia+1)
            elif atomStyle == 1:
                atomName += str(atomElems[elemIndx][1])
            elif atomStyle == 2:
                atomName += str(atomElems[elemIndx][1]) + bndAtm
            else:
                atomName += str(ia+1)

            # AB: create an extended (total) list of atoms, including hydrogens
            molAtoms.append( dict( indices=(ia+ibShift, ia, atomElems[elemIndx][1]),
                                   element=atomElem, #topol[ia][0],
                                   retinue='',
                                   type=atomElem, #topol[ia][0],
                                   name=atomName, #topol[ia][0],
                                   isaroma=self.bonesTop[ia]['isaroma'],
                                   charge= self.bonesTop[ia]['charge'], # topol[ia][1]['charge'],
                                   valency= self.bonesTop[ia]['valency'], # topol[ia][1]['valency'],
                                   geometry= self.bonesTop[ia]['geometry'], # topol[ia][1]['geometry'],
                                   hatoms= self.bonesTop[ia]['hatoms'], # topol[ia][1]['hatoms'],
                                   bonds=[],
                                   angles=[]
                                   ))
            
            # AB: collect the total bonds list, including bonds with hydrogens
            ib = ia + ibShift
            if hbonds > 0:
                for idh in range(hbonds):
                    atomNameH = 'H'
                    if atomStyle == 0:
                        atomNameH += str(ia + 1)
                    elif atomStyle == 1:
                        atomNameH += str(atomElems[elemIndx][1])  # +1)
                    elif atomStyle == 2:
                        atomNameH += atomElems[elemIndx][0]+str(atomElems[elemIndx][1]) #+1)
                    else:
                        atomNameH += str(ia + 1)
                    atomNameH += str(idh+1)
                    #bondsTot.append([(ib, ib+idh+1), bondFunc, 1.0, (atomElem, 'H')])
                    bondType = atomElem + Chemistry.brank2char[1.0][0] + 'H'
                    bondDist = Chemistry.ebonds[bondType]['dist']
                    bondType = bondType.replace(Chemistry.brank2char[1.0][0],
                                                Chemistry.brank2char[1.0][1])
                    bondsTot.append([(ib, ib+idh+1), bondFunc, bondDist, 1.0,bondType])
                                      # bondType.replace(Chemistry.brank2char[1.0][0],
                                      #                  Chemistry.brank2char[1.0][1])])
                    molBonds.append(dict( indices=(ib, ib+idh+1),
                                          function=bondFunc,
                                          mean=bondDist,
                                          rank=1.0,
                                          view=bondType ))

                    molAtoms.append( dict( indices=(ib+idh+1,-(ia+idh+1),-(atomElems[elemIndx][1]+idh+1)),
                                           element='H',
                                           retinue='-' + self.bonesTop[ia]['element'],
                                           type='H' + self.bonesTop[ia]['element'],
                                           name=atomNameH,
                                           charge=0.0,
                                           isaroma=False,
                                           valency=1,
                                           geometry=1,
                                           hatoms=0,
                                           bonds=[],
                                           angles=[]
                                           ))
                    molAtoms[-idh-2]['bonds'].append((ib+idh+1, 1.0, bondDist))

                ibShift += hbonds
                # AB: add hydrogen number to the atom name => atom type
                bndEnv += ':H'
                if hbonds > 1:
                    bndEnv += str(hbonds)
            
            for bond in atom['bonds']:
                ibhShift = ibShift
                for iab in range(ia + 1,bond[0]):
                    ibhShift += bonesAtm[iab]['hatoms']
                #bondsTot.append([(ib, bond[0] + ibhShift), bondFunc, bond[1],
                #                (atomElem, bonesAtm[bond[0]]['element'])])
                bondRank = bond[1]
                bondType = atomElem + Chemistry.brank2char[bondRank][0] + bonesAtm[bond[0]]['element']
                bondDist = Chemistry.ebonds[bondType]['dist']
                bondType = bondType.replace(Chemistry.brank2char[bondRank][0],
                                            Chemistry.brank2char[bondRank][1])
                bondsTot.append([(ib, bond[0] + ibhShift), bondFunc, bondDist, bondRank, bondType ])
                                 # bondType.replace(Chemistry.brank2char[bondRank][0],
                                 #                  Chemistry.brank2char[bondRank][1])])
                molBonds.append(dict( indices=(ib, bond[0] + ibhShift),
                                      function=bondFunc,
                                      mean=bondDist,
                                      rank=bondRank,
                                      view=bondType ))
                molAtoms[-hbonds-1]['bonds'].append((bond[0] + ibhShift, bond[1], bondDist))

            atom['retinue'] = bndEnv
            molAtoms[-hbonds-1]['retinue'] = bndEnv
            if ':' in bndEnv:
                ibeg = bndEnv.find(':') + 1
                atom['type'] += bndEnv[ibeg:]
                molAtoms[-hbonds-1]['type'] += bndEnv[ibeg:]
            else:
                atom['type'] += bndEnv.replace('^', '')
                molAtoms[-hbonds-1]['type'] += bndEnv.replace('^', '')

        #print(f"\n{class_method}: List of bone atoms ({len(bonesAtm)}) =",
        #      *bonesAtm, sep='\n')

        if verbose:
            print(f"\n{class_method}: Total list of atoms ({len(molAtoms)}) =",
                  *molAtoms, sep='\n')
            print(f"\n{class_method}: Total list of bonds({len(bondsTot)}) =",
                  *bondsTot, sep='\n')
        #sys.exit(0)

        topol = self.smileTop
        bondList = [bond[0] for bond in bondsTot]
        angFunc = -1
        for ia in range(len(molAtoms)):
            atom  = molAtoms[ia]
            atype = atom['element']
            aname = atom['name']
            if atomStyle == 2:
                aname = re.match(r'([A-Z]+)\d', aname).group()

            mbonds  = 1
            angMean = 0.0  # 109.5  # default (tetrahedral geometry)
            if atype != 'H':
                mi = atom['indices'][1]  # molAtoms[ia]['indices'][1]
                me = topol[mi]
                mbonds, angMean = self._AtomGeometry(atom['indices'][1])

            bondsT = []
            for ib in range(ia):
                bondsT.extend([ ib for bond in molAtoms[ib]["bonds"] if ia == bond[0]])
            bondsT.extend([ bond[0] for bond in atom["bonds"] ])

            for ib1 in range(len(bondsT)-1):
                ia1 = bondsT[ib1]
                bpair1 = tuple(sorted([ia, ia1]))
                ibond1 = bondList.index(bpair1)
                brank1 = bondsTot[ibond1][3]
                bchar1 = Chemistry.brank2char[brank1][-1]
                aname1 = molAtoms[ia1]['name']
                if atomStyle == 2:
                    aname1 = re.match(r'([A-Z]+)\d', aname1).group()
                if ia > ia1:
                    molBonds[ibond1]['view'] = aname1 + bchar1 + aname
                else:
                    molBonds[ibond1]['view'] = aname + bchar1 + aname1
                isLast = ( ib1 == len(bondsT)-2 )

                for ib2 in range(ib1+1,len(bondsT)):
                    ia2 = bondsT[ib2]
                    atype1 = molAtoms[ia1]['element']
                    atype2 = molAtoms[ia2]['element']
                    #anglesTot.append([(ia1, ia, ia2), angFunc, (atype1, atype, atype2)])
                    bpair2 = tuple(sorted([ia,ia2]))
                    ibond2 = bondList.index(bpair2)
                    brank2 = bondsTot[ibond2][3]
                    bchar2 = Chemistry.brank2char[brank2][-1]
                    aname2 = molAtoms[ia2]['name']
                    if atomStyle == 2:
                        aname2 = re.match(r'([A-Z]+)\d', aname2).group()
                    if isLast:
                        molBonds[ibond2]['view'] = aname + bchar2 + aname2

                    angName = aname1 + bchar1 + aname + bchar2 + aname2
                    angtype = atype1 + bchar1 + atype + bchar2 + atype2
                    anglesTot.append([(ia1, ia, ia2), angFunc, angMean, angtype])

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

        if verbose:
            print(f"\n{class_method}: Total list of angles({len(anglesTot)}) =",
                    *anglesTot, sep='\n')

        self.totalBnd = bondsTot
        self.totalAng = anglesTot
        self.topology = molAtoms
        self.topBonds = molBonds
        self.topAngls = molAngls

        #if verbose:
        print(f"\n{class_method}: Final list of bonds ({len(self.topBonds)}) =",
              *self.getTopBonds(), sep='\n') # *molBonds, sep='\n')
              #*self.topBonds, sep = '\n')  # *molBonds, sep='\n')
        print(f"\n{class_method}: Final list of angles ({len(self.topAngls)}) =",
              *self.topAngls, sep='\n') # *molAngls, sep='\n')
        print(f"\n{class_method}: Final molecule topology ({len(self.topology)}) =",
              *self.topology, sep='\n') # *molAtoms, sep='\n')
        # print(f"\n{class_method}: Final SMILES topology ({len(self.smileTop)}) =",
        #         *self.smileTop, sep='\n')
        #sys.exit(0)

        if atomStyle > 0:
            self.resetAtomNamesFromTop()
        #return self.topology
    # end of setSmilesTopology()

    def getTopology(self):
        #if self.topology is not None:
        return self.topology

    def resetAtomNamesFromTop(self):
        #class_method = f"{self.__class__.__name__}.resetAtomNamesFromTop()"
        class_method = f"{self.resetAtomNamesFromTop.__qualname__}()"
        if self.topology is None:
            print(f"\n{class_method}: Molecule topology has not been set yet! - skipping ...\n")
            return
        if len(self.items) != len(self.topology):
            print(f"\n{class_method}: Number of atoms in molecule is different from topology! - skipping ...\n")
            return

        for ia in range(len(self.items)):
            self.items[ia].name = self.topology[ia]['name']
    # end of resetAtomNamesFromTop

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
            print(f"\n{self.__class__.__name__}.writeITP(): File '{tplName}' exists - overwriting!..")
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
                ic += 1  # comment out if charge groups are needed
                #if qtot == 0.0: ic += 1  # uncomment if charge groups are needed

            tplFile.write("\n\n[ bonds ]")
            tplFile.write("\n; ai	aj	funct	b0	Kb")
            for bond in self.getTopBonds(): # self.getBonds():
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
            for angle in self.getTopAngles(): # self.getAngles():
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
            pyyaml = 'yaml'
            if pyyaml in sys.modules:
                print(f"{class_method}: {pyyaml!r} found in sys.modules sys.modules - proceeding ...")
            else:
                spec = importlib.util.find_spec(pyyaml)
                if spec is not None:
                    mod_yaml = importlib.util.module_from_spec(spec)
                    sys.modules[pyyaml] = mod_yaml
                    spec.loader.exec_module(mod_yaml)
                    print(
                        f"\n{class_method}: {pyyaml!r} has been successfully imported - proceeding ...\n")
                else:
                    print(f"\n{class_method}: {pyyaml!r} module was not found! - skipping ...\n")
                    return

            yaml = sys.modules[pyyaml]

            yamlName = self.getName()+"-top.yaml"
            if fname != '':
                yamlName = fname
            if os.path.isfile(yamlName):
                print(f"\n{class_method}: File '{yamlName}' exists - overwriting!..")

            with open(yamlName, 'w') as yamlFile:
                #topol = [ dict(atom=atop['name'], props=atop) for atop in self.topology ]
                topol = [ dict(atom=re.match(r'([A-Z]+)\d',atop['name']).group(),
                               props=atop) for atop in self.topology ]
                yaml_topol = yaml.dump(topol) #, yamlFile) #, default_flow_style=False)
                yaml_bonds = yaml.dump(self.topBonds) #, yamlFile) #, default_flow_style=False)
                yaml_angles = yaml.dump(self.topAngls) #, yamlFile) #, default_flow_style=False)
                yamlFile.write("---\ntopology :\n" + yaml_topol)
                yamlFile.write("---\nbonds :\n" + yaml_bonds)
                yamlFile.write("---\nangles :\n" + yaml_angles)
                #yaml.dump(self.topology, yamlFile, default_flow_style=False)
                #yaml.dump(self.topBonds, yamlFile, default_flow_style=False)
                #yaml.dump(self.topAngls, yamlFile, default_flow_style=False)
                #yaml_topol = yaml.dump(self.topology) #, yamlFile) #, default_flow_style=False)
                #yamlTop = dict( bonds=self.molbonds, angles=self.molangles)
                #yaml.dump(yamlTop, yamlFile)
                #yaml.dump(yamlTop['bonds'], yamlFile)
                #yaml.dump(yamlTop['angles'], yamlFile)
                #print(f"\n YAML bonds = {yaml_bonds}")
                #print(f"\n YAML angles = {yaml_angles}")
    # end of writeTop2YAML()

    def readSF(self, fname: str = '') -> None:
        #sfName = self.getName() + ".sf"
        if len(fname) > 0:
            sfName = fname  # self.molecule.getName()+".dlf"
        else:
            sfName = "CHARMM36_lipid.sf0"
        if os.path.isfile(sfName):
            print(f"\n{self.__class__.__name__}.readSF(): File '{sfName}' found - reading ...")
        else:
            print(f"\n{self.__class__.__name__}.readSF(): File '{sfName}' not found - FULL STOP!!!")
            sys.exit(1)
        elems = {}
        molAtoms = {}
        with open(sfName, 'r') as sfFile:
            #lines = []
            isMolecule = False
            molName = ""
            molAtms = -1
            molChrg = 0.0
            atmIndx = -1
            for sfLine in sfFile:
                sfLine = sfLine.strip()
                #lines.append(sfLine)
                sfList = sfLine.split()
                if len(sfList) < 2:
                    #print(f"... too few values ...")
                    continue
                # if len(sfList) < 3:
                #     print(f"... too few values: {sfList} ...")
                #     continue
                if sfList[0] == 'MOLECULE':
                    isMolecule = True
                    molName = sfList[1]
                    molAtms = int(sfList[2])
                    molChrg = float(sfList[3])
                    atmIndx = 0
                    molAtoms = {}
                    print(f"\n{self.__class__.__name__}.readSF(): Molecule {molName} - "
                          f"reading ({isMolecule}) ...")
                elif sfList[0]=='END' and sfList[1] == 'MOLECULE':
                    print(f"\n{self.__class__.__name__}.readSF(): Molecule {molName} "
                          f"- read-in atoms: {molAtoms}")
                          #*molAtoms, sep="\n")
                    isMolecule = False
                    molName = ""
                    molAtms =-1
                    molChrg = 0.0
                    atmIndx =-1
                    molAtoms = {}
                elif isMolecule:
                    if -1 < atmIndx < molAtms:  # AB: atom specs
                        atmSpec = sfList[:3]
                        atmSpec[2] = float(atmSpec[2])
                        isElem, element = Chemistry.isElement(atmSpec[0])
                        if isElem:
                            #elemKeys = [ elem.keys() for elem in elems ]
                            #if element in elemKeys:
                            if element in elems.keys():
                                elemTypes = [ elem['type'] for elem in elems[element]]
                                if atmSpec[1] in elemTypes:
                                #if atmSpec[1] in elems[element][:]['type']:
                                    sameTypeIDs = [ ie for ie in range(len(elems[element]))
                                                    if atmSpec[1] == elems[element][ie]['type'] ]
                                    elemTypeID = sameTypeIDs[0]
                                    if len(sameTypeIDs) > 1:
                                        elemType = elems[element][elemTypeID]['type']
                                        print(f"\n{self.__class__.__name__}.readSF(): WARNING! "
                                              f"Atom '{atmSpec[0]}' -> {element} -> {elemType} "
                                              f"found {len(sameTypeIDs)} times - only one/first instance used ...")
                                    if atmSpec[2] not in elems[element][elemTypeID]['charge']:
                                        elems[element][elemTypeID]['charge'].append(atmSpec[2])
                                    elems[element][elemTypeID]['natoms'] += 1
                                    atmName = atmSpec[0]
                                    #molAtoms.append(dict(atmName=
                                    molAtoms[atmName] =  dict(elem  = (element, elemTypeID),
                                                              type  = (atmSpec[1], atmSpec[2]),
                                                              bonds = [] )
                                else:
                                    atmName = atmSpec[0]
                                    #molAtoms.append(dict(atmName=
                                    molAtoms[atmName] =  dict(elem  = (element, len(elems[element])),
                                                              type  = (atmSpec[1], atmSpec[2]),
                                                              bonds = [] )
                                    #elems[element] = dict(type   = atmSpec[1],
                                    elems[element].append(dict(type   = atmSpec[1],
                                                               charge = [atmSpec[2]],
                                                               bonds  = [],
                                                               natoms = 1 ))
                            else:
                                #elems.append(dict(element =
                                elems[element] = [ dict(type   = atmSpec[1],
                                                        charge = [atmSpec[2]],
                                                        bonds  = [],
                                                        natoms = 1 ) ]
                                atmName = atmSpec[0]
                                #molAtoms.append(dict(atmName =
                                molAtoms[atmName] =  dict( elem  = (element, 0),
                                                           type  = (atmSpec[1], atmSpec[2]),
                                                           bonds = [] )
                            #pass
                        else:
                            print(f"\n{self.__class__.__name__}.readSF(): WARNING! "
                                  f"Atom '{atmSpec[0]}' is not recognised as an element! - skipping ...")
                        atmIndx+= 1
                    elif sfList[0] == "CONNECT":  # AB: bonding specs for atom
                        atmName = sfList[1]
                        isElem, element = Chemistry.isElement(atmName)
                        if isElem:
                            if element != molAtoms[atmName]['elem'][0]:
                                print(f"\n{self.__class__.__name__}.readSF(): WARNING! "
                                      f"Atom '{atmName}' -> {element} =?= "
                                      f"{molAtoms[atmName]['elem'][0]} "
                                      f"(earlier defined element) ...")
                            atmElemID = molAtoms[atmName]['elem'][1]
                            atmBonds  = sfList[3:]
                            #elems[element][atmElemID]['bonds'].append([])
                            elemBonds = []
                            for bndAtom in atmBonds:
                                isElemB, elemB = Chemistry.isElement(bndAtom)
                                if isElemB:
                                    molAtoms[atmName]['bonds'].append(bndAtom)
                                    if elemB != molAtoms[bndAtom]['elem'][0]:
                                        print(f"\n{self.__class__.__name__}.readSF(): WARNING! "
                                              f"Bonded atom '{bndAtom}' -> {elemB} =?= "
                                              f"{molAtoms[bndAtom]['elem'][0]} "
                                              f"(earlier defined element) ...")
                                    bndElemID = molAtoms[bndAtom]['elem'][1]
                                    elemBonds.append(elemB)
                                    #elems[element][atmElemID]['bonds'][-1].append(elemB)
                            if elemBonds not in elems[element][atmElemID]['bonds']:
                                elems[element][atmElemID]['bonds'].append(elemBonds)
                        else:
                            print(f"\n{self.__class__.__name__}.readSF(): WARNING! "
                                  f"Atom '{atmSpec[0]}' is not recognised as an element! - skipping ...")
                        pass
                    elif sfList[0] == "IMPROPER":  # improper dihedral quartet
                        pass
                    elif sfList[0] == "RIGID":
                        pass

        #print(f"\n{self.__class__.__name__}.readSF(): Read-in elements: {elems}")
        print("\n{self.__class__.__name__}.readSF(): Read-in elements: \n")
        for elem in elems.keys():
            print(f"\n{self.__class__.__name__}.readSF(): Read-in element {elem}:")
            for ie in range(len(elems[elem])):
                print(f"\n{self.__class__.__name__}.readSF(): {elem}[{ie}] types: "
                      f"{elems[elem][ie]['type']} <-> {elems[elem][ie]['charge']}"
                      f"\n{self.__class__.__name__}.readSF(): {elem}[{ie}] "
                      f"atoms: {elems[elem][ie]['natoms']}")
                # if elems[elem][ie]['natoms'] != len(elems[elem][ie]['bonds']):
                #     print(f"\n{self.__class__.__name__}.readSF(): WARNING! Element instances # "
                #           f"{elems[elem][ie]['natoms']} =/= {len(elems[elem][ie]['bonds'])} # bond lists")
                for ib, bonds in enumerate(elems[elem][ie]['bonds']):
                    print(f"{self.__class__.__name__}.readSF(): Bonds {ib}: {bonds}")
        # *molAtoms, sep="\n")

    # end of readSF()

    # def writeDLF(self, fname: str = '') -> None:
    #     tplName = self.getName() + ".dlf"
    #     if len(fname) > 0:
    #         tplName = fname  # self.molecule.getName()+".dlf"
    #     if os.path.isfile(tplName):
    #         print(f"\n{self.__class__.__name__}.writeDLF(): File '{tplName}' exists - overwriting!..")
    #     with open(tplName, 'w') as tplFile:
    #         tplFile.write("#\n; DL_FIELD style topology \n;")
    #         tplFile.write("\n\nMOLECULE "+self.getName()+"  "+str(self.nitems)+"  "+
    #                       str(self.getCharge()))
    #         tplFile.write("\n; name	nrexcl")
    #         tplFile.write("\n;a# atype res# resnm aname cgnr charge mass ; qtot")
    #         ia = 0
    #         ib = 0
    #         ic = 1
    #         qtot = 0.0
    #         for atom in self.items:
    #             ia += 1
    #             atomType = atom.getType()
    #             atomName = atom.getName()
    #             atomMass = atom.getMass()
    #             atomCharge = atom.getCharge()
    #             if self.topology is not None:
    #                 atomType = self.topology[ia - 1]['type']
    #                 atomName = self.topology[ia - 1]['name']
    #                 atomCharge = self.topology[ia - 1]['charge']
    #                 #atomMass = self.topology[ia - 1]['mass']
    #                 # else:
    #                 #     atomType += self.topology[ia - 1]['element']  # +str(ib)
    #             # AB: below is a 'fix' for self.topology not containing hydrogens (i.e. from SMILES)
    #             # if atomType != 'H':
    #             #     ib += 1
    #             #     if self.topology is not None:
    #             #         atomType = self.topology[ia-1]['type']
    #             #         atomCharge = self.topology[ia-1]['charge']
    #             # else:
    #             #     atomType += self.topology[ia-1]['element'] #+str(ib)
    #             qtot += atomCharge
    #             # AB: Gromacs .gro formatting (for reference)
    #             # groline = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm, mols[m][k][i].name, iprn) + \
    #             #           ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*rvec))
    #             # AB: Gromacs .itp formatting
    #             itpline = '{:>6}{:>11}{:>7}{:>9}{:>7}{:>7}{:>13}{:>11}'.format(ia, atomType,
    #                       self.getIndex()+1, self.getName(), atomName, ic, atomCharge, atomMass)
    #             tplFile.write('\n' + itpline + '  ; qtot = ' + str(qtot))
    #             ic += 1  # comment out if charge groups are needed
    #             #if qtot == 0.0: ic += 1  # uncomment if charge groups are needed
    #
    #         tplFile.write("\n\n[ bonds ]")
    #         tplFile.write("\n; ai	aj	funct	b0	Kb")
    #         for bond in self.getTopBonds(): # self.getBonds():
    #             bndFunction = bond['function']
    #             if bndFunction < 1: bndFunction = 1
    #             # AB: Gromacs .itp formatting
    #             tplFile.write('\n'+''.join('{:>5}{:>6}'.format(*map(str,
    #                             [iab+1 for iab in bond['indices']]))+'{:>6}'.format(bndFunction)))
    #             # AB: free formatting
    #             #tplFile.write('\n'+'   '.join(map(str,bond['indices']))+'   '+str(bond['function']))
    #         tplFile.write("\n\n;[ pairs ]")
    #         tplFile.write("\n; ai	aj	funct	c6	c12")
    #         tplFile.write("\n\n[ angles ]")
    #         tplFile.write("\n; ai	aj	ak	funct	th0	cth	S0	Kub")
    # end of writeDLF()

    def copy(self, mindx: int = -1):
        molIndex = mindx
        if molIndex < 0:
            molIndex = self.indx
        return Molecule(molIndex, self.name, self.type, self.mass, self.chrg, self.nitems, self.items)
        # if mindx > -1:
        #     return Molecule(mindx, self.name, self.type, self.mass, self.chrg, self.nitems, self.items)
        # else:
        #     return Molecule(self.indx, self.name, self.type, self.mass, self.chrg, self.nitems, self.items)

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

    def revBoneOrder(self):
        mint = self.bone_int
        self.bone_int = self.bone_ext
        self.bone_ext = mint

    def getBoneRvecIntToExt(self, be_verbose=False):
        rvec = None  # Vec3()
        if len(self.items) > 0:
            rvec = self.items[self.bone_ext].getRvec(be_verbose) - self.items[self.bone_int].getRvec(be_verbose)
            if be_verbose:
                print(f"\n{self.__class__.__name__}.getBoneRvecIntToExt({self.bone_int} -> {self.bone_ext}): Rvec[{self.indx}] = {rvec}")
        elif be_verbose:
            print(f"\n{self.__class__.__name__}.getBoneRvecIntToExt({self.bone_int} -> {self.bone_ext}): no items set yet - skipping ..." )
        return rvec

    def getBoneRvecExtToInt(self, be_verbose=False):
        rvec = None  # Vec3()
        if len(self.items) > 0:
            rvec = self.items[self.bone_int].getRvec(be_verbose) - self.items[self.bone_ext].getRvec(be_verbose)
            if be_verbose:
                print(f"\n{self.__class__.__name__}.getBoneRvecExtToInt({self.bone_ext} <- {self.bone_int}): Rvec[{self.indx}] = {rvec}")
        elif be_verbose:
            print(f"\n{self.__class__.__name__}.getBoneRvecExtToInt({self.bone_ext} <- {self.bone_int}): no items set yet - skipping ..." )
        return rvec

    def alignBoneWithVec(self, avec=(1.0, 0.0, 0.0), is_flatxz=False, is_invert=False, be_verbose=False):
        # avec must be (cosa * cost, sina * cost, sint), i.e. it is supposed to be normalised!
        mint = self.bone_int
        mext = self.bone_ext
        vorg = self.items[mint].rvec.arr3()
        vec0 = self.getBoneRvecIntToExt() #.arr3()
        vec2 = array([1.0, 0.0, 0.0])  # the OX axis
        rotM = vec0.getMatrixAligningTo(vec2)  # rotation matrix to align vec0 || vec2 (no stretching)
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
                    print(f"\n{self.__class__.__name__}.alignBoneWithVec(): Warning! Vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
            # find the max deviation from the OX axis
            pox2 = vec2[1] ** 2 + vec2[2] ** 2
            if pox2 - pmax > TINY:
                pmax = pox2
                vmax[1] = vec2[1]
                vmax[2] = vec2[2]
        if be_verbose:
            print(f"\n{self.__class__.__name__}.alignBoneWithVec(): Vmax = {vmax}; Pmax = {sqrt(pmax)}")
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
                        print(f"\n{self.__class__.__name__}.alignBoneWithVec(): Warning! Vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
                self.items[i].setRvec(list(vec2))
        # place the first molecule in correct orientation
        vorg = self.items[mint].rvec.arr3()
        vec0 = self.getBoneRvecIntToExt() #.arr3()
        vec2 = array(avec)  # the alignment vector (director)
        rotM = vec0.getMatrixAligningTo(vec2)  # rotation matrix to align vec0 || vec2 (no stretching)
        for i in range(matms):
            vec1 = self.items[i].rvec.arr3() - vorg
            vec2 = dot(rotM, vec1)
            if be_verbose:
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print(f"\n{self.__class__.__name__}.alignBoneWithVec(): Warning! Vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
            self.items[i].setRvec(list(vec2))

    def rotateBoneTo(self, alpha=0.0, theta=0.0, is_flatxz=False, is_invert=False, be_verbose=False):
        a = alpha * Pi / 180.0  # angle on XY plane         (azimuth)  [radians]
        t = theta * Pi / 180.0  # angle to OZ from XY plane (altitude) [radians]
        cosa = cos(a)
        sina = sin(a)
        cost = cos(t)
        sint = sin(t)
        rvec = (cosa * cost, sina * cost, sint)  # the alignment vector (director) as tuple
        self.alignBoneWithVec(rvec, is_flatxz, is_invert, be_verbose)

    def __repr__(self):
        return '{self.__class__.__name__} => {{ index: {self.indx}, name: \'{self.name}\', type: \'{self.type}\', '\
               'mass: {self.mass}, charge: {self.chrg}, nitems: {self.nitems};\n rvec: {self.rvec};\n rcog: {self.rcog} }}'.format(self=self)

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
        self.rcog   = None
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
               'mass: {self.mass}, charge: {self.chrg}, nitems: {self.nitems};\n rvec: {self.rvec};\n rcog: {self.rcog} }}'.format(self=self)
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
        if self.rcog is not None:
            del self.rcog
        self.mass = 0.0
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            self.rcog = Vec3()
            for mol in self.items:
                mol.refresh()
                self.mass += mol.mass
                self.chrg += mol.chrg
                self.rcog += mol.rcog
                self.rvec += mol.rvec * mol.mass
            self.rvec /= self.mass
            self.rcog /= float(self.nitems)

    def setMass(self, isupdate=False):
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            for mol in self.items:
                self.mass += mol.getMass(isupdate)

    def setMassElems(self) -> bool:
        success = False
        self.nitems = len(self.items)
        if self.nitems > 0:
            success = True
            mass = 0.0
            for mol in self.items:
                if not mol.setMassElems():
                    success = False
                    break
                mass += mol.getMass()
            if success:
                self.mass = mass
        self.isMassElems = success
        return success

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

    def updateRcom(self): # center of mass
        if self.rvec is not None:
            del self.rvec
        self.mass = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rvec = Vec3()
            for mol in self.items:
                mol.updateRcom()
                self.mass += mol.mass
                self.rvec += mol.rvec * mol.mass
            self.rvec /= self.mass

    def getRvec(self, isupdate=False): # center of mass
        if isupdate:
            self.updateRcom()
        return self.rvec

    def getRcom(self, isupdate=False): # center of mass
        return self.getRvec(isupdate)

    def updateRcog(self): # center of geometry
        if self.rcog is not None:
            del self.rcog
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rcog = Vec3()
            for mol in self.items:
                mol.updateRcog()
                self.rcog += mol.rcog
            self.rcog /= float(self.nitems)

    def getRcog(self, isupdate=False): # center of geometry
        if isupdate:
            self.updateRcog()
        return self.rcog

    def radialDensities(self, rorg=Vec3(), rmin=0.0, rmax=0.0, dbin=0.0, clist=[],
                        dlist=[], bname = None, is_com=True):
        if rmax < TINY or rmax-rmin < TINY or dbin < TINY:
            print(f"{self.__class__.__name__}.radialDensities(): ill-defined range "
                  f"[{rmin}, {rmax}; {dbin}] - skipping calculation ...")
            return
        nbins = round((rmax-rmin)/dbin)
        if nbins < 5:
            print(f"{self.__class__.__name__}.radialDensities(): too few points ({nbins} < 5) "
                  f"in [{rmin}, {rmax}; {dbin}] - skipping calculation ...")
            return

        #digits = { '0', '1', '2', '3', '4', '5', '6', '7', '8', '9' }
        #elems  = ( 'D', 'H', 'C', 'N', 'O', 'P', 'S' )
        emass  = dict( D=2.014, H=1.0078, C=12.011, N=14.007, O=15.999, P=30.974, S=32.065 )
        elems_csl = dict( D=6.674, H=-3.741, C=6.648, N=9.360, O=5.805, P=5.130, S=2.847 )
        elems_sld = dict( D=2.823, H=-1.582, C=7.000, N=3.252, O=2.491, P=1.815, S=1.107 )

        alist  = list(set(dlist))
        flist = [name.casefold() for name in alist]
        if 'all'.casefold() in flist:
            alist.pop(flist.index('all'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will calculate "
                  f"ALL density contributions ...")
        if 'hist'.casefold() in flist:
            alist.pop(flist.index('hist'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"histogram(s) ...")
        if 'nden'.casefold() in flist:
            alist.pop(flist.index('nden'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"N-density(ies) ...")
        if 'mden'.casefold() in flist:
            alist.pop(flist.index('mden'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"M-density(ies) ...")
        if 'nsld'.casefold() in flist:
            alist.pop(flist.index('nsld'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"SLD(s) ...")

        not_found = [ atom[0] for atom in alist if atom[0] not in emass.keys() ]
        if len(not_found) > 0:
            if len(not_found) > 0:
                print(f"{self.__class__.__name__}.radialDensities(): Unsupported atoms {not_found} "
                      f"in requested atom list {dlist} - skipping calculation ...")
                return

        import numpy as np
        dbin2 = dbin/2.0
        drange= np.arange(0, nbins, dtype=float) * dbin + dbin2 + rmin
        dbinV = 4.0 * Pi * drange**2 * dbin # * 1.e3
        dbinM = dbinV * 602.2 # 0.6022  # 6.022e23 / 1.e24  # 1.e21
        print(f"Will collect histograms in range [{drange[0]} ... {drange[-1]}] "
              f"with dbin = {dbin} -> {nbins} bins...\n")
        hwater = np.zeros(nbins)
        # rorg = np.array([0.0, 0.0, 0.0])
        # if is_com:
        #     rorg = self.getRcom().arr3()
        # else:
        #     rorg = self.getRcog().arr3()
        atms = [a for mol in self.items for a in mol.items if mol.name in clist]
        anms = [a.getName() for a in atms]
        axyz = [a.getRvec().arr3()-rorg.arr3() for a in atms]
        matm = len(anms)

        print(f"\nCollecting histograms for {len(atms)} atoms on species {clist}:\n")
              #f"{axyz[:10]}")

        halst = []
        hlist = []
        rxyz = np.array([0.0, 0.0, 0.0])
        aprev = ''
        gprev = ''
        gmass = 0.0
        aother = []
        nother = []
        for ia, aname in enumerate(anms):
            atmlist = [hatm[0][0] for hatm in halst]
            if aname[0] in atmlist:
                la = atmlist.index(aname[0])
                ibin = int(np.linalg.norm(axyz[ia])/dbin)
                #ibin = int(np.linalg.norm(axyz[ia]-rorg)/dbin)
                if -1 < ibin < nbins:
                    halst[la][0][0]  = aname[0]
                    halst[la][0][1] += 1
                    halst[la][1][ibin] += 1.0
            else:
                halst.append([[aname[0], 1], np.zeros(nbins)])
                ibin = int(np.linalg.norm(axyz[ia])/dbin)
                #ibin = int(np.linalg.norm(axyz[ia]-rorg)/dbin)
                if -1 < ibin < nbins:
                    halst[-1][1][ibin] = 1.0

            if aname[0] == 'H':  # add hydrogen to the COM group
                if 'H' in aother:
                    nother[aother.index('H')] += 1
                else:
                    aother.append('H')
                    nother.append(1)
                mass = atms[ia].getMass()  # getMass(aname[0])
                gmass += mass
                rxyz += axyz[ia]*mass
            elif len(aname)>1 and len(gprev)>0 and aname[1] == gprev[0]:
                #pass  # found another atom in the previous COM group
                if aname[0] in aother:
                   nother[aother.index(aname[0])] += 1
                else:
                   aother.append(aname[0])
                   nother.append(1)
                mass = atms[ia].getMass()  # getMass(aname[0])
                gmass += mass
                rxyz += axyz[ia]*mass
            else:
            #elif aname != gprev: # increment the count in histogram
                #pass  # initiate Rvec for new COM group
                atmlist = [hatm[0][0] for hatm in hlist]
                if len(gprev) > 0:
                    agrp = gprev[0]
                    if len(aother) > 0:
                        for io, ao in enumerate(aother):
                            agrp = agrp + ao + str(nother[io])
                    #print(f"Counting for atom group {gprev} {ia}...")
                    if gprev in atmlist:
                        la = atmlist.index(gprev)
                        ibin = int(np.linalg.norm(rxyz/gmass)/dbin)
                        #ibin = int(np.linalg.norm(rxyz/gmass-rorg)/dbin)
                        if -1 < ibin < nbins:
                            hlist[la][0][1] = agrp
                            hlist[la][1][ibin] += 1.0
                if aname not in atmlist:
                    print(f"Seeding a new atom group {aname} {ia}...")
                    hlist.append([[aname,aname], np.zeros(nbins)])
                gmass = atms[ia].getMass()  # getMass(aname[0])
                rxyz  = axyz[ia]*gmass
                gprev = aname
                aother = []
                nother = []

            if ia == len(anms)-1:  # increment the count in histogram
                agrp = gprev[0]
                if len(aother)>0:
                    for io, ao in enumerate(aother):
                        agrp = agrp + ao + str(nother[io])
                atmlist = [hatm[0][0] for hatm in hlist]
                if gprev in atmlist:
                    la = atmlist.index(gprev)
                    ibin = int(np.linalg.norm(rxyz/gmass)/dbin)
                    #ibin = int(np.linalg.norm(rxyz/gmass-rorg)/dbin)
                    if -1 < ibin < nbins:
                        hlist[la][0][1] = agrp
                        hlist[la][1][ibin] += 1.0

        ntot  = 0
        antot = []
        hatot = []
        gntot = []
        hgtot = []
        for ih, hist in enumerate(hlist):
            if ih > 0:
                if hist[0][1] == hlist[ih-1][0][1]:
                    hgtot[-1] += hist[1]
                else:
                    gntot.append(hist[0][1])
                    hgtot.append(hist[1])
            else:
                gntot.append(hist[0][1])
                hgtot.append(hist[1])
            ntot += sum(hist[1])
            print(f"\nHistogram for group '{hist[0][1]}' @ atom {hist[0][0]} "
                  f"on species {self.name} => {sum(hist[1])} counts:\n",
                  f"{hist[1].T}\n")

        is_all = 'ALL'  in dlist or 'All' in dlist or 'all' in dlist
        printH = 'hist' in dlist
        printN = 'nden' in dlist
        printS = 'nsld' in dlist #or is_all
        printM = True #'mden' in dlist or is_all
        checkA = [is_all]
        checkA.extend([ True for aname in anms if aname[0] in dlist])
        countA = checkA.count(True) > 1 or is_all
        #print(f"\ncountA = {checkA} -> {countA} (for all = {is_all})")
        checkG = [is_all]
        checkG.extend([ True for gname in gntot if gname in dlist])
        countG = checkG.count(True) > 1 or is_all
        #print(f"\ncountG = {checkG} -> {countG} (for all = {is_all})")

        histSG = np.zeros(nbins)
        histMG = np.zeros(nbins)
        if any(checkG):  # AB: Group contributions
            for ih, hist in enumerate(hgtot):
                gchsl = 0.0
                chsl  = 0.0
                gmass = 0.0
                mass  = 0.0
                edigs = ''
                elems = gntot[ih]
                for ic in range(len(elems)):
                    if elems[ic].isdigit():
                    #if elems[ic] in digits:
                        edigs += elems[ic]
                        if ic == len(elems)-1:
                            gchsl += chsl*float(edigs)
                            gmass += mass*float(edigs)
                        elif not elems[ic+1].isdigit():
                        #elif elems[ic+1] not in digits:
                            gchsl += chsl*float(edigs)
                            gmass += mass*float(edigs)
                            edigs = ''
                    elif elems[ic] in emass.keys():
                    #elif elems[ic] in Chemistry.etable.keys():
                        if ic == len(elems)-1:
                            gchsl += elems_csl[elems[ic]]
                            gmass += emass[elems[ic]]
                            #gmass += Chemistry.etable[elems[ic]].mau
                        elif not elems[ic+1].isdigit():
                        #elif elems[ic+1] not in digits:
                            gchsl += elems_csl[elems[ic]]
                            gmass += emass[elems[ic]]
                            #gmass += Chemistry.etable[elems[ic]].mau
                        else:
                            chsl = elems_csl[elems[ic]]
                            mass = emass[elems[ic]]
                            #mass = Chemistry.etable[elems[ic]].mau
                print(f"\nHistogram for group '{gntot[ih]}' of {sum(hist)} counts, "
                      f"mass = {gmass}, CSL = {gchsl}:\n",
                      *np.column_stack((drange, hist+0.0)), sep='\n')
                      #f"{np.column_stack((drange, hist+0.0))}\n")
                      #f"{hist}\n")

                #if bname is not None:
                if isinstance(bname, str):
                    gname = gntot[ih]
                    if is_all or gname in dlist:
                        if printH:
                            np.savetxt(bname+'_hist_'+gntot[ih]+'.dat',
                                        np.column_stack((drange, hist+0.0)), fmt='%-0.3f %10.7f')
                        histN = hist / dbinV
                        if printN:
                            np.savetxt(bname + '_nden_' + gntot[ih] + '.dat',
                                        np.column_stack((drange, histN+0.0)), fmt='%-0.3f %10.7f')
                        histS   = histN * gchsl * 0.01
                        histSG += histS
                        if printS:
                            np.savetxt(bname + '_nsld_' + gntot[ih] + '.dat',
                                        np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
                        histM   = hist * gmass / dbinM
                        histMG += histM
                        if printM:
                            np.savetxt(bname + '_mden_' + gntot[ih] + '.dat',
                                        np.column_stack((drange, histM+0.0)), fmt='%-0.3f %10.7f')
                        # histS = histM * gchsl * 6.022  / gmass
                        # np.savetxt(bname + '_msld_' + gntot[ih] + '.dat',
                        #             np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
            print(f"\nOverall number of groups = {ntot} \n")

        if isinstance(bname,str):
            if countG:  # AB: Groups totals
                if printS:
                    np.savetxt(bname + '_nsld_GRP.dat',
                              np.column_stack((drange, histSG+0.0)), fmt='%-0.3f %10.7f')
                if printM:
                    np.savetxt(bname + '_mden_GRP.dat',
                                np.column_stack((drange, histMG+0.0)), fmt='%-0.3f %10.7f')

            if any(checkA):  # AB: Atom contributions
                natot = 0
                histSA = np.zeros(nbins)
                histMA = np.zeros(nbins)
                for ih, hist in enumerate(halst):
                    natot += sum(hist[1])
                    print(f"\nHistogram for atoms '{hist[0]}' of {sum(hist[1])} counts:\n",
                          *np.column_stack((drange, hist[1]+0.0)), sep='\n')
                    aname = hist[0][0]
                    if is_all or aname in dlist:
                        if printH:
                            np.savetxt(bname+'_hist_'+hist[0][0]+'.dat',
                                        np.column_stack((drange, hist[1]+0.0)), fmt='%-0.3f %10.7f')
                        histN = hist[1] / dbinV
                        if printN:
                            np.savetxt(bname+'_nden_' + hist[0][0] + '.dat',
                                        np.column_stack((drange, histN+0.0)), fmt='%-0.3f %10.7f')
                        histS   = histN * elems_csl[hist[0][0]] * 0.01
                        histSA += histS
                        if printS:
                            np.savetxt(bname + '_nsld_' + hist[0][0] + '.dat',
                                        np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
                        histM   = hist[1] * emass[hist[0][0]] / dbinM
                        histMA += histM
                        if printM:
                            np.savetxt(bname + '_mden_' + hist[0][0] + '.dat',
                                        np.column_stack((drange, histM+0.0)), fmt='%-0.3f %10.7f')

                if countA:  # Atoms totals
                    if printS:
                        np.savetxt(bname + '_nsld_ATM.dat',
                                    np.column_stack((drange, histSA+0.0)), fmt='%-0.3f %10.7f')
                    if printM:
                        np.savetxt(bname + '_mden_ATM.dat',
                                    np.column_stack((drange, histMA+0.0)), fmt='%-0.3f %10.7f')
                print(f"\nOverall number of atoms in (sub-)system {self.name} = {natot} \n")

# end of class MoleculeSet


class MolecularSystem(object):

    def __init__(self, sname='empty', stype='empty', molsets=[], vbox=Vec3()) -> None:
        self.name = sname
        self.type = stype
        self.mass = 0.0
        self.chrg = 0.0
        self.vbox = None
        self.rcom = None
        self.rcog = None
        self.items = molsets
        self.nitems = len(self.items)
        self.refresh()
        self.isMassElems = False
        self.isBoxSet = False
        if isinstance(vbox, Vec3):
            self.vbox = vbox
            self.isBoxSet = True
        elif isinstance(vbox, list):
            if len(vbox) == 3:
                self.vbox = Vec3(vbox[0],vbox[1],vbox[2])
                self.isBoxSet = True
        if not self.isBoxSet:
            print(f"{self.__class__.__name__}.init(): Input for box does not qualify as Vec3() - skipping ...")

    def getNitems(self):
        self.nitems = len(self.items)
        return self.nitems

    def getNspecies(self):
        return self.getNitems()

    def getSpecies(self, i: int = 0) -> list:  # i-th unique Mol. Set
        if i > len(self.items)-1:
            print(f"\n{self.__class__.__name__}.getSpecies(): Species index {i} > {len(self.items)} - 1")
        return self.items[i]

    def getMass(self, isupdate: bool = False):
        if isupdate:
            self.mass = sum([ mol.getMass() for mol in self.items ])
        return self.mass

    def setMassElems(self) -> bool:
        success = False
        self.nitems = len(self.items)
        if self.nitems > 0:
            success = True
            mass = 0.0
            for molset in self.items:
                if not molset.setMassElems():
                    success = False
                    break
                mass += molset.getMass()
            if success:
                self.mass = mass
        self.isMassElems = success
        return success

    def getCharge(self, isupdate: bool = False):
        if isupdate:
            self.chrg = sum([ mol.getCharge() for mol in self.items ])
        return self.chrg

    def refresh(self) -> None:
        if self.rcog is not None:
            del self.rcog
        if self.rcom is not None:
            del self.rcom
        self.mass = 0.0
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rcog = Vec3()
            self.rcom = Vec3()
            for molset in self.items:
                molset.refresh()
                self.mass += molset.getMass()
                self.chrg += molset.getCharge()
                self.rcog += molset.getRcog()
                self.rcom += molset.getRvec() * molset.getMass()
            self.rcom /= self.mass
            self.rcog /= float(self.nitems)

    def refreshScaled(self, rscale: float = 1.0) -> None:
        if self.rcog is not None:
            del self.rcog
        if self.rcom is not None:
            del self.rcom
        self.mass = 0.0
        self.chrg = 0.0
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rcog = Vec3()
            self.rcom = Vec3()
            ntot = 0
            for molset in self.items:
                for mol in molset.items:
                    for atom in mol.items:
                        self.mass += atom.getMass()
                        self.chrg += atom.getCharge()
                        rvec = atom.getRvec() * rscale
                        atom.setRvec(rvec)
                        self.rcom += atom.getRvec() * atom.getMass()
                        self.rcog += atom.getRvec()
                        ntot += 1
            self.rcom /= self.mass
            self.rcog /= float(ntot)

    def moveBy(self, dvec: Vec3 = Vec3(), be_verbose: bool = False) -> None:
        if isinstance(dvec, Vec3):
            self.nitems = len(self.items)
            if self.nitems > 0:
                for molset in self.items:
                    for mol in molset.items:
                        for atom in mol.items:
                            rvec  = atom.getRvec() + dvec
                            atom.setRvec(rvec)
                        #mol.updateRvecs()
                    #molset.refresh()
                self.refresh()
        elif be_verbose:
            print(f"{self.__class__.__name__}.moveBy(): The input (list?) does not qualify "
                  f"as Vec3(float, float, float) - skipped!")

    def updateRcom(self) -> None:
        if self.rcom is not None:
            del self.rcom
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rcom = Vec3()
            self.mass = 0.0
            for molset in self.items:
                molset.updateRcom()
                self.mass += molset.getMass()
                self.rcom += molset.getRcom() * molset.getMass()
            self.rcom = self.rcom / self.mass

    def updateRcomScaled(self, rscale: float = 1.0) -> None:
        if self.rcom is not None:
            del self.rcom
        self.nitems = len(self.items)
        if self.nitems > 0:
            rcom = Vec3()
            mass = 0.0
            for molset in self.items:
                for mol in molset.items:
                    for atom in mol.items:
                        mass += atom.getMass()
                        rvec  = atom.getRvec() * rscale
                        atom.setRvec(rvec)
                        rcom += atom.getRvec() * atom.getMass() # * rscale
                molset.updateRcom()
            self.mass = mass
            self.rcom = rcom / mass

    def getRcom(self, isupdate: bool = False) -> Vec3:
        if isupdate:
            self.updateRcom()
        return self.rcom

    def getRcomScaled(self, rscale: float = 1.0, isupdate: bool = False) -> Vec3:
        if isupdate:
            self.updateRcomScaled(rscale)
        return self.rcom

    def updateRcog(self) -> None:
        if self.rcog is not None:
            del self.rcog
        self.nitems = len(self.items)
        if self.nitems > 0:
            self.rcog = Vec3()
            for molset in self.items:
                molset.updateRcog()
                self.rcog += molset.getRcog()
            self.rcog = self.rcog / float(self.nitems)

    def updateRcogScaled(self, rscale: float = 1.0) -> None:
        if self.rcog is not None:
            del self.rcog
        self.nitems = len(self.items)
        if self.nitems > 0:
            rcog = Vec3()
            ntot = 0.0
            for molset in self.items:
                for mol in molset.items:
                    for atom in mol.items:
                        ntot += 1
                        rvec  = atom.getRvec() * rscale
                        atom.setRvec(rvec)
                        rcog += atom.getRvec() # * rscale
                molset.updateRcog()
            self.rcog = rcog / float(ntot)

    def getRcog(self, isupdate: bool = False) -> Vec3:
        if isupdate:
            self.updateRcog()
        return self.rcog

    def getRcogScaled(self, rscale: float = 1.0, isupdate: bool = False) -> Vec3:
        if isupdate:
            self.updateRcogScaled(rscale)
        return self.rcog

    def getRvecs(self, isupdate: bool = False):
        if isupdate:
            self.refresh()
        return self.rcom, self.rcog

    def getRvecsScaled(self, rscale: float = 1.0, isupdate: bool = False):
        if isupdate:
            self.refreshScaled(rscale)
        return self.rcom, self.rcog

    def getDims(self):
        arvecs = [a.getRvec() for molset in self.items for mol in molset.items for a in mol.items]
        rvecs0 = [rv[0] for rv in arvecs]
        rvecs1 = [rv[1] for rv in arvecs]
        rvecs2 = [rv[2] for rv in arvecs]
        rvmins = [min(rvecs0), min(rvecs1), min(rvecs2)]
        idsmin = (rvecs0.index(rvmins[0]), rvecs1.index(rvmins[1]), rvecs2.index(rvmins[2]))
        print(f"\n{self.__class__.__name__}.getDims(): min_xyz, min_ids = {rvmins} @ {idsmin}")
        rvmaxs = [max(rvecs0), max(rvecs1), max(rvecs2)]
        idsmax = (rvecs0.index(rvmaxs[0]), rvecs1.index(rvmaxs[1]), rvecs2.index(rvmaxs[2]))
        print(f"{self.__class__.__name__}.getDims(): min_xyz, min_ids = {rvmaxs} @ {idsmax}")
        return rvmins, rvmaxs

    def radialDensities(self, rorg=Vec3(), rmin=0.0, rmax=0.0, dbin=0.0, clist=[],
                        dlist=[], bname = None, is_com=True):
        if rmax < TINY or rmax-rmin < TINY or dbin < TINY:
            print(f"{self.__class__.__name__}.radialDensities(): ill-defined range "
                  f"[{rmin}, {rmax}; {dbin}] - skipping calculation ...")
            return
        nbins = round((rmax-rmin)/dbin)
        if nbins < 5:
            print(f"{self.__class__.__name__}.radialDensities(): too few points ({nbins} < 5) "
                  f"in [{rmin}, {rmax}; {dbin}] - skipping calculation ...")
            return

        #digits = { '0', '1', '2', '3', '4', '5', '6', '7', '8', '9' }
        #elems  = ( 'D', 'H', 'C', 'N', 'O', 'P', 'S' )
        emass  = dict( D=2.014, H=1.0078, C=12.011, N=14.007, O=15.999, P=30.974, S=32.065 )
        elems_csl = dict( D=6.674, H=-3.741, C=6.648, N=9.360, O=5.805, P=5.130, S=2.847 )
        elems_sld = dict( D=2.823, H=-1.582, C=7.000, N=3.252, O=2.491, P=1.815, S=1.107 )

        alist = list(set(dlist))
        flist = [name.casefold() for name in alist]
        #print(f"\n alist = {alist}")
        #print(f"\n flist = {flist}")
        if 'all'.casefold() in flist:
            alist.pop(flist.index('all'.casefold()))
            flist.pop(flist.index('all'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will calculate "
                  f"ALL density contributions ...")
        if 'hist'.casefold() in flist:
            alist.pop(flist.index('hist'.casefold()))
            flist.pop(flist.index('hist'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"histogram(s) ...")
        if 'nden'.casefold() in flist:
            alist.pop(flist.index('nden'.casefold()))
            flist.pop(flist.index('nden'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"N-density(ies) ...")
        if 'mden'.casefold() in flist:
            alist.pop(flist.index('mden'.casefold()))
            flist.pop(flist.index('mden'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"M-density(ies) ...")
        if 'nsld'.casefold() in flist:
            print(f"\n Index of {'nsld'.casefold()} = {flist.index('nsld'.casefold())}")
            alist.pop(flist.index('nsld'.casefold()))
            flist.pop(flist.index('nsld'.casefold()))
            print(f"\n{self.__class__.__name__}.radialDensities(): Will output "
                  f"SLD(s) ...")
        #print(f"\n alist' = {alist}")

        not_found = [ atom[0] for atom in alist if atom[0] not in emass.keys() ]
        if len(not_found) > 0:
            print(f"{self.__class__.__name__}.radialDensities(): Unsupported atoms {not_found} "
                  f"in requested atom list {dlist} - skipping calculation ...")
            return

        import numpy as np
        dbin2 = dbin/2.0
        drange= np.arange(0, nbins, dtype=float) * dbin + dbin2 + rmin
        dbinV = 4.0 * Pi * drange**2 * dbin # * 1.e3
        dbinM = dbinV * 602.2 # 0.6022  # 6.022e23 / 1.e24  # 1.e21
        print(f"Will collect histograms in range [{drange[0]} ... {drange[-1]}] "
              f"with dbin = {dbin} -> {nbins} bins...\n")
        hwater = np.zeros(nbins)
        # rorg = np.array([0.0, 0.0, 0.0])
        # if is_com:
        #     rorg = self.getRcom().arr3()
        # else:
        #     rorg = self.getRcog().arr3()
        #atms = [a for mol in self.items for a in mol.items if mol.name in clist]
        atms = [a for molset in self.items for mol in molset.items for a in mol.items if mol.name in clist]
        anms = [a.getName() for a in atms]
        axyz = [a.getRvec().arr3()-rorg.arr3() for a in atms]
        matm = len(anms)

        print(f"\nCollecting histograms for {len(atms)} atoms on species {clist}:\n")
              #f"{axyz[:10]}")

        halst = []
        hlist = []
        rxyz = np.array([0.0, 0.0, 0.0])
        aprev = ''
        gprev = ''
        gmass = 0.0
        aother = []
        nother = []
        for ia, aname in enumerate(anms):
            atmlist = [hatm[0][0] for hatm in halst]
            if aname[0] in atmlist:
                la = atmlist.index(aname[0])
                ibin = int(np.linalg.norm(axyz[ia])/dbin)
                #ibin = int(np.linalg.norm(axyz[ia]-rorg)/dbin)
                if -1 < ibin < nbins:
                    halst[la][0][0]  = aname[0]
                    halst[la][0][1] += 1
                    halst[la][1][ibin] += 1.0
            else:
                halst.append([[aname[0], 1], np.zeros(nbins)])
                ibin = int(np.linalg.norm(axyz[ia])/dbin)
                #ibin = int(np.linalg.norm(axyz[ia]-rorg)/dbin)
                if -1 < ibin < nbins:
                    halst[-1][1][ibin] = 1.0

            if aname[0] == 'H':  # add hydrogen to the COM group
                if 'H' in aother:
                    nother[aother.index('H')] += 1
                else:
                    aother.append('H')
                    nother.append(1)
                mass = atms[ia].getMass()  # getMass(aname[0])
                gmass += mass
                rxyz += axyz[ia]*mass
            elif len(aname)>1 and len(gprev)>0 and aname[1] == gprev[0]:
                #pass  # found another atom in the previous COM group
                if aname[0] in aother:
                   nother[aother.index(aname[0])] += 1
                else:
                   aother.append(aname[0])
                   nother.append(1)
                mass = atms[ia].getMass()  # getMass(aname[0])
                gmass += mass
                rxyz += axyz[ia]*mass
            else:
            #elif aname != gprev: # increment the count in histogram
                #pass  # initiate Rvec for new COM group
                atmlist = [hatm[0][0] for hatm in hlist]
                if len(gprev) > 0:
                    agrp = gprev[0]
                    if len(aother) > 0:
                        for io, ao in enumerate(aother):
                            agrp = agrp + ao + str(nother[io])
                    #print(f"Counting for atom group {gprev} {ia}...")
                    if gprev in atmlist:
                        la = atmlist.index(gprev)
                        ibin = int(np.linalg.norm(rxyz/gmass)/dbin)
                        #ibin = int(np.linalg.norm(rxyz/gmass-rorg)/dbin)
                        if -1 < ibin < nbins:
                            hlist[la][0][1] = agrp
                            hlist[la][1][ibin] += 1.0
                if aname not in atmlist:
                    print(f"Seeding a new atom group {aname} {ia}...")
                    hlist.append([[aname,aname], np.zeros(nbins)])
                gmass = atms[ia].getMass()  # getMass(aname[0])
                rxyz  = axyz[ia]*gmass
                gprev = aname
                aother = []
                nother = []

            if ia == len(anms)-1:  # increment the count in histogram
                agrp = gprev[0]
                if len(aother)>0:
                    for io, ao in enumerate(aother):
                        agrp = agrp + ao + str(nother[io])
                atmlist = [hatm[0][0] for hatm in hlist]
                if gprev in atmlist:
                    la = atmlist.index(gprev)
                    ibin = int(np.linalg.norm(rxyz/gmass)/dbin)
                    #ibin = int(np.linalg.norm(rxyz/gmass-rorg)/dbin)
                    if -1 < ibin < nbins:
                        hlist[la][0][1] = agrp
                        hlist[la][1][ibin] += 1.0

        ntot  = 0
        antot = []
        hatot = []
        gntot = []
        hgtot = []
        for ih, hist in enumerate(hlist):
            if ih > 0:
                if hist[0][1] == hlist[ih-1][0][1]:
                    hgtot[-1] += hist[1]
                else:
                    gntot.append(hist[0][1])
                    hgtot.append(hist[1])
            else:
                gntot.append(hist[0][1])
                hgtot.append(hist[1])
            ntot += sum(hist[1])
            print(f"\nHistogram for group '{hist[0][1]}' @ atom {hist[0][0]} "
                  f"of {sum(hist[1])} counts:\n",
                  f"{hist[1].T}\n")

        is_all = 'ALL'  in dlist or 'All' in dlist or 'all' in dlist
        printH = 'hist' in dlist
        printN = 'nden' in dlist
        printS = 'nsld' in dlist #or is_all
        printM = True #'mden' in dlist or is_all

        checkA = [is_all]
        checkA.extend([ True for aname in anms if aname[0] in dlist])
        countA = checkA.count(True) > 1 or is_all
        #print(f"\ncountA = {checkA} -> {countA} (for all = {is_all})")
        checkG = [is_all]
        checkG.extend([ True for gname in gntot if gname in dlist])
        countG = checkG.count(True) > 1 or is_all
        #print(f"\ncountG = {checkG} -> {countG} (for all = {is_all})")

        histSG = np.zeros(nbins)
        histMG = np.zeros(nbins)
        if any(checkG):  # AB: Group contributions
            for ih, hist in enumerate(hgtot):
                gchsl = 0.0
                chsl  = 0.0
                gmass = 0.0
                mass  = 0.0
                edigs = ''
                elems = gntot[ih]
                for ic in range(len(elems)):
                    if elems[ic].isdigit():
                    #if elems[ic] in digits:
                        edigs += elems[ic]
                        if ic == len(elems)-1:
                            gchsl += chsl*float(edigs)
                            gmass += mass*float(edigs)
                        elif not elems[ic+1].isdigit():
                        #elif elems[ic+1] not in digits:
                            gchsl += chsl*float(edigs)
                            gmass += mass*float(edigs)
                            edigs = ''
                    elif elems[ic] in emass.keys():
                    #elif elems[ic] in Chemistry.etable.keys():
                        if ic == len(elems)-1:
                            gchsl += elems_csl[elems[ic]]
                            gmass += emass[elems[ic]]
                            #gmass += Chemistry.etable[elems[ic]].mau
                        elif not elems[ic+1].isdigit():
                        #elif elems[ic+1] not in digits:
                            gchsl += elems_csl[elems[ic]]
                            gmass += emass[elems[ic]]
                            #gmass += Chemistry.etable[elems[ic]].mau
                        else:
                            chsl = elems_csl[elems[ic]]
                            mass = emass[elems[ic]]
                            #mass = Chemistry.etable[elems[ic]].mau
                print(f"\nHistogram for group '{gntot[ih]}' of {sum(hist)} counts, "
                      f"mass = {gmass}, CSL = {gchsl}:\n",
                      *np.column_stack((drange, hist+0.0)), sep='\n')
                      #f"{np.column_stack((drange, hist+0.0))}\n")
                      #f"{hist}\n")

                #if bname is not None:
                if isinstance(bname, str):
                    gname = gntot[ih]
                    if is_all or gname in dlist:
                        if printH:
                            np.savetxt(bname+'_hist_'+gntot[ih]+'.dat',
                                        np.column_stack((drange, hist+0.0)), fmt='%-0.3f %10.7f')
                        histN = hist / dbinV
                        if printN:
                            np.savetxt(bname + '_nden_' + gntot[ih] + '.dat',
                                        np.column_stack((drange, histN+0.0)), fmt='%-0.3f %10.7f')
                        histS   = histN * gchsl * 0.01
                        histSG += histS
                        if printS:
                            np.savetxt(bname + '_nsld_' + gntot[ih] + '.dat',
                                        np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
                        histM   = hist * gmass / dbinM
                        histMG += histM
                        if printM:
                            np.savetxt(bname + '_mden_' + gntot[ih] + '.dat',
                                        np.column_stack((drange, histM+0.0)), fmt='%-0.3f %10.7f')
                        # histS = histM * gchsl * 6.022  / gmass
                        # np.savetxt(bname + '_msld_' + gntot[ih] + '.dat',
                        #             np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
            print(f"\nOverall number of groups = {ntot} \n")

        if isinstance(bname,str):
            if countG:  # AB: Groups totals
                if printS:
                    np.savetxt(bname + '_nsld_GRP.dat',
                              np.column_stack((drange, histSG+0.0)), fmt='%-0.3f %10.7f')
                if printM:
                    np.savetxt(bname + '_mden_GRP.dat',
                                np.column_stack((drange, histMG+0.0)), fmt='%-0.3f %10.7f')

            if any(checkA):  # AB: Atom contributions
                natot = 0
                histSA = np.zeros(nbins)
                histMA = np.zeros(nbins)
                for ih, hist in enumerate(halst):
                    natot += sum(hist[1])
                    print(f"\nHistogram for atoms '{hist[0]}' of {sum(hist[1])} counts:\n",
                          *np.column_stack((drange, hist[1]+0.0)), sep='\n')
                    aname = hist[0][0]
                    if is_all or aname in dlist:
                        if printH:
                            np.savetxt(bname+'_hist_'+hist[0][0]+'.dat',
                                        np.column_stack((drange, hist[1]+0.0)), fmt='%-0.3f %10.7f')
                        histN = hist[1] / dbinV
                        if printN:
                            np.savetxt(bname+'_nden_' + hist[0][0] + '.dat',
                                        np.column_stack((drange, histN+0.0)), fmt='%-0.3f %10.7f')
                        histS   = histN * elems_csl[hist[0][0]] * 0.01
                        histSA += histS
                        if printS:
                            np.savetxt(bname + '_nsld_' + hist[0][0] + '.dat',
                                        np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
                        histM   = hist[1] * emass[hist[0][0]] / dbinM
                        histMA += histM
                        if printM:
                            np.savetxt(bname + '_mden_' + hist[0][0] + '.dat',
                                        np.column_stack((drange, histM+0.0)), fmt='%-0.3f %10.7f')

                if countA:  # Atoms totals
                    if printS:
                        np.savetxt(bname + '_nsld_ATM.dat',
                                    np.column_stack((drange, histSA+0.0)), fmt='%-0.3f %10.7f')
                    if printM:
                        np.savetxt(bname + '_mden_ATM.dat',
                                    np.column_stack((drange, histMA+0.0)), fmt='%-0.3f %10.7f')
                print(f"\nOverall number of atoms in (sub-)system {self.name} = {natot} \n")

            # AB: water
            # print(f"\nHistogram for waters of {sum(hwater)} counts:\n",
            #       *np.column_stack((drange, hwater)), sep='\n')
            #
            # np.savetxt(bname+'_hist_W.dat',
            #             np.column_stack((drange, hwater+0.0)), fmt='%-0.3f %10.7f')
            #
            # histN = hwater / dbinV
            # np.savetxt(bname+'_nden_W.dat',
            #             np.column_stack((drange, histN+0.0)), fmt='%-0.3f %10.7f')
            #
            # histS = histN * (2.0*elems_csl['H'] + elems_csl['O']) * 0.01
            # np.savetxt(bname + '_nsld_H2O.dat',
            #             np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
            # np.savetxt(bname + '_nsld_GRP-H2O.dat',
            #             np.column_stack((drange, histSG+histS+0.0)), fmt='%-0.3f %10.7f')
            # np.savetxt(bname + '_nsld_ATM-H2O.dat',
            #             np.column_stack((drange, histSA+histS+0.0)), fmt='%-0.3f %10.7f')
            #
            # histS = histN * (2.0*elems_csl['D'] + elems_csl['O']) * 0.01
            # np.savetxt(bname + '_nsld_D2O.dat',
            #             np.column_stack((drange, histS+0.0)), fmt='%-0.3f %10.7f')
            # np.savetxt(bname + '_nsld_GRP-D2O.dat',
            #             np.column_stack((drange, histSG+histS+0.0)), fmt='%-0.3f %10.7f')
            # np.savetxt(bname + '_nsld_ATM-D2O.dat',
            #             np.column_stack((drange, histSA+histS+0.0)), fmt='%-0.3f %10.7f')
            #
            # histM = hwater * (2.0*emass['H'] + emass['O']) / dbinM
            # np.savetxt(bname+'_mden_H2O.dat',
            #             np.column_stack((drange, histM+0.0)), fmt='%-0.3f %10.7f')
            # histM = hwater * (2.0*emass['D'] + emass['O']) / dbinM
            # np.savetxt(bname+'_mden_D2O.dat',
            #             np.column_stack((drange, histM+0.0)), fmt='%-0.3f %10.7f')
            #
            # print(f"\nOverall number of water atoms = {3*sum(hwater)} \n")

# end of class MolecularSystem
