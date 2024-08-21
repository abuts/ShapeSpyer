"""
.. module:: protoshape
   :platform: Linux - tested, Windows [WSL Ubuntu] - tested
   :synopsis: contains classes for generating molecular structures in various shapes

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

The module contains the following classes: Ring > Ball, Lattice, Bilayer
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
#  Contrib: Dr Valeria Losasso (c) 2024          #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#          (Bilayer class and relevant tests)    #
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

import sys
from math import sqrt, sin, cos  #, acos, asin
from numpy import arange, array, ndarray, dot, random, arccos  #, cross, double
from numpy.linalg import norm

from basics.globals import TINY, Pi, TwoPi, Degs2Rad, PiOver2  #, Rad2Degs
from basics.functions import get_mins, get_maxs
from stage.protovector import Vec3
from stage.protospecies import Atom, Molecule, MoleculeSet

class Bilayer (object):

    """
    Class **Bilayer(object)** - generates a set of molecules arranged in a 'bilayer' configuration.

    If `zsep = 0` (default), the two leaflets are separated by distance `dmin` (nm)
    between the *interior* atoms defined by `mint` indices for each species.

    In contrast, if `zsep > 0`, the two leaflets are arranged so that distance `zsep` (nm)
    is maintained between their exterior atoms defined by `mext` indices for each species.

    Parameters
    ----------
    zsep : float
        z distance between the two layers of a bilayer
    dmin : float
        spacing in x-y between bilayer molecules
    nside : int
        Number of molecules on each side of the bilayer
    mols_inp : MoleculeSet list
        A minimal set of *distinct* molecular species (input)
    mols_out : MoleculeSet list
        The *final* set (list) of molecules arranged in a bilayer configuration in XY plane (output)
    """

    def __init__(self, zsep: float = 0.0, dmin: float = 0.5, nside: int = 0,
                 mols_inp: [] = None, mols_out: [] = None):
        self.zsep  = zsep
        self.dmin  = dmin
        self.nside = nside
        self.mols_inp = mols_inp
        self.mols_out = mols_out
        self.zsep = zsep 
        self.dmin = dmin

    def __del__(self):
        if self.mols_inp is not None: del self.mols_inp
        if self.mols_out is not None: del self.mols_out

    def make(self, zsep: float = 0.0, nside: int = 0, dmin: float = 0.0,
             mols_inp: [] = None, mols_out: [] = None, invVec = [1., -1., -1.]):
        """
        Takes a minimal set of distinct molecules as input and populates
        a Bilayer object (``self``) with molecules placed accordingly.

        :param nside: as above
        :param dmin: as above
        :param zsep: as above
        :param mols_inp: as above
        :param mols_out: as above

        :return: None (`mols_out = self.mols_out`)
        """

        # AB: reset attributes of self if meaningful input is provided
        # AB: otherwise attempt using attributes of self (if meaningful)

        if isinstance(mols_inp, list) and len(mols_inp) > 0:  # reset self.mols_inp with the current input
            self.mols_inp = mols_inp
        elif isinstance(self.mols_inp, list) and len(self.mols_inp) > 0:  # reset local mols_inp
            mols_inp = self.mols_inp
        else:  # AB: raise Exception(message) and halt execution
            raise Exception(f"{self.__class__.__name__}.make(): "
                            f"Incorrect type of 'mols_inp' - must be non-empty list")

        if isinstance(mols_out, list) and len(mols_out) > 0:  # reset self.mols_out with the current input
            self.mols_out = mols_out
        elif isinstance(self.mols_out, list) and len(self.mols_out) > 0:  # reset local mols_out
            mols_out = self.mols_out
        else:  # AB: raise Exception(message) and halt execution
            raise Exception(f"{self.__class__.__name__}.make(): "
                            f"Incorrect type of 'mols_out' - must be non-empty list")

        if zsep > TINY:
            self.zsep = zsep
        elif self.zsep > TINY:
            zsep = self.zsep
        # AB: zsep can be 0!
        # else:
        #     raise Exception(f"{self.__class__.__name__}.make(): "
        #                     f"Incorrect input for 'zsep' = {zsep} - must be > 0")

        if nside > 0:
           self.nside = nside
        elif self.nside > 0:
           nside = self.nside
        else:
            raise Exception(f"{self.__class__.__name__}.make(): "
                            f"Incorrect input for 'nside' = {nside} - must be > 0")

        if dmin > TINY:
           self.dmin = dmin
        elif self.dmin > TINY:
           dmin = self.dmin
        else:
            raise Exception(f"{self.__class__.__name__}.make(): "
                            f"Incorrect input for 'dmin' = {dmin} - must be > 0")

        # AB: make sure the inversion list (or array) is suitable
        if (isinstance(invVec, list) or isinstance(invVec, ndarray)) and len(invVec) == 3:
            for iv in invVec:
                if iv > TINY:    iv = 1.0
                elif iv < -TINY: iv =-1.0
                else:            iv = 0.0
            invVec[2] = -1.0
            if isinstance(invVec, list):
                invVec = array(invVec)
        else:
            invVec = array([1.0, 1.0, -1.0])

        isZext = False
        zini = 0.0
        if zsep < TINY:
            zini = 0.5*dmin
        else:
            zini = 0.5*zsep
            isZext = True

        z_axis = array([0.0, 0.0, 1.0])
        for m in range(len(mols_inp)):
            # AB: get reference atom index
            mref = mols_inp[m][0].getBoneInt()
            if isZext:
                mref = mols_inp[m][0].getBoneExt()
            for n in range(len(mols_inp[m])):
                # align the molecule to the z axis
                # upon alignment mint-th atom is placed at the origin
                mols_inp[m][n].alignBoneToVec(z_axis)
                # AB: get the Z shift
                z_mint = zini - mols_inp[m][n].items[mref].rvec[2]
                # AB: translate the molecule
                mols_inp[m][n].moveBy(Vec3(0.0, 0.0, z_mint))

        # create upper monolayer from single molecule input
        # MS: converting all distances from angstroms to nm
        self.create_monolayer(nside, dmin, mols_inp, mols_out)

        mols_inp_inv = mols_inp.copy()

        for m in range(len(mols_inp_inv)):
            for n in range(len(mols_inp_inv[m])):
                # AB: apply coordinates inversion
                for i in range (len(mols_inp_inv[m][n])):
                    mols_inp_inv[m][n][i].rvec[0] = invVec[0]*mols_inp_inv[m][n][i].rvec[0]
                    mols_inp_inv[m][n][i].rvec[1] = invVec[1]*mols_inp_inv[m][n][i].rvec[1]
                    mols_inp_inv[m][n][i].rvec[2] = invVec[2]*mols_inp_inv[m][n][i].rvec[2]

        # create second layer
        self.create_monolayer(nside, dmin, mols_inp_inv, mols_out)
    # end of make()

    def create_monolayer(self, nside, dmin, mols_inp, mols_out):
        natms = 0
        for m in range(len(mols_inp)):
            # AB: in general, all template molecules in list mols_inp[m] must be the same (except their positions)
            # AB: but for the bilayer scenario there is only one template molecule per species
            matms = len(mols_inp[m][0])
            for k in range(nside):  # iterate over molecules on each side of the monolayer
                mlast = mols_out[m].nitems
                mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))
                for i in range(matms):
                    vec0 = mols_inp[m][0].items[i].getRvec()
                    # replicate over x
                    #vec1 = array([(k+1)*dmin, 0, 0])
                    vec1 = Vec3((k+1)*dmin, 0.0, 0.0)
                    vec2 = vec0 + vec1
                    mols_out[m].items[mlast].addItem(
                        Atom(aname=mols_inp[m][0].items[i].name,
                             atype=mols_inp[m][0].items[i].type,
                             aindx=natms,
                             arvec=Vec3(*vec2)))
                             #arvec=[vec2[0], vec2[1], vec2[2]]))
                    natms += 1
                for k1 in range (nside-1):  # expand along y
                    mlast = mols_out[m].nitems  # len(mols_out[m].items)
                    mols_out[m].addItem(Molecule(mindx=mlast,
                                                 aname=mols_inp[m].name,
                                                 atype='output'))
                    for i in range(matms):
                        vec0 = mols_inp[m][0].items[i].getRvec()
                        # replicate all the molecules in x over y
                        #vec1 = array([(k+1)*dmin, (k1+1)*dmin, 0])
                        vec1 = Vec3((k+1)*dmin, (k1+1)*dmin, 0.0)
                        vec2 = vec0 + vec1
                        mols_out[m].items[mlast].addItem(
                             Atom(aname=mols_inp[m][0].items[i].name,
                                  atype=mols_inp[m][0].items[i].type,
                                  aindx=natms,
                                  arvec=Vec3(*vec2)))
                                  #arvec = [vec2[0], vec2[1], vec2[2]]))
                        natms += 1
    # end of create_monolayer()

# end of class Bilayer(object)


class Ring(object):

    """
    Class **Ring(object)** - generates a set of molecules arranged in a 'ring' configuration.

    Parameters
    ----------
    nmols : int
        Number of molecules in a ring
    rint : float
        Radius of the *interior* circle on which each molecule's 'bone' *internal* atoms are placed
    ovec : [float,float,float]
        Radius-vector for the *origin* (centre) of the created 'ring'
    mols_inp : MoleculeSet list
        A minimal set of *distinct* molecular species (input)
    mols_out : MoleculeSet list
        The *final* set (list) of molecules arranged in a ring configuration in XY plane (output)
    """

    def __init__(self, nmols: int = 0, rint: float = 0.0, dmin: float = 0.5, ovec: Vec3 = None,
                 mols_inp: [] = None, mols_out: [] = None):
        self.nmols = nmols
        self.rint  = rint
        self.dmin  = dmin
        self.rvorg = ovec
        self.mols_inp = mols_inp
        self.mols_out = mols_out
        self.rblen = []

 
    def __del__(self):
        if self.mols_inp is not None: del self.mols_inp
        if self.mols_out is not None: del self.mols_out
    
    def sortMolsInserts(self, mols_order: [] = None, frcs: [] = None):
        if mols_order is None or frcs is None:
            print(f"{self.__class__.__name__}.sortMolsInserts(): Nothing to do! - skipping ...")
            return
        mtot = len(mols_order)
        mspc = len(frcs)
        frcd = [frcs[0]]
        frcd.extend([ frcs[mf+1] - frcs[mf] for mf in range(mspc - 1) ])
        ftot = sum(frcd)
        frcd = [ frc/ftot for frc in frcd ]
        mols_ins = [ int(round(frcd[ms]*mtot)) for ms in range(mspc) ]
        ntot = sum(mols_ins)
        nvar = ntot - mtot
        ftotN = float(sum(mols_ins))
        frcdN = [float(mols_ins[ms]) / ftotN for ms in range(mspc)]
        print(f"{self.__class__.__name__}.sortMolsInserts(*): "
              f"Check estimated and actual molecule numbers: {ntot} =?= {mtot}\n"
              f"frcd0 = {frcd} -> counts = {mols_ins} -> \nfrcdN = {frcdN}\n ")

        if nvar != 0:  # AB: in case mols' numbers sum up to 'different total'
            fdiff = []
            # ndiff = []  # AB: for testing only
            for ms in range(mspc):
                fdiff.append(abs(float(mols_ins[ms])/float(ntot)-frcd[ms]))
            # AB: for testing only
            #     ndiff.append(0)
            #     for ns in range(0,mspc):
            #         if mols_ins[ns] != mols_ins[ms]:
            #             ndiff[-1] += 1
            # mdiff = max(ndiff)
            # idiff = ndiff.index(mdiff)
            # cdiff = ndiff.count(mdiff)
            # print(f"{self.__class__.__name__}.sortMolsInserts(*): "
            #       f"Check ndiff = {ndiff} -> mdiff = {mdiff} -> idiff = {idiff}, cdiff = {cdiff}\n")

            mdiff = max(fdiff)
            idiff = fdiff.index(mdiff)
            cdiff = fdiff.count(mdiff)
            print(f"fdiff = {fdiff} \n"
                  f"mdiff = {mdiff} -> idiff = {idiff} : cdiff = {cdiff}\n")
            if cdiff > 1:
                idiffs = [ ms for ms in range(mspc) if abs(fdiff[ms] - mdiff) < TINY ]
                ndiffs = sum(idiffs)
                print(f"{self.__class__.__name__}.sortMolsInserts(*): "
                      f"Check idiffs = {idiffs} -> {len(idiffs)} : {ndiffs}\n")
                idiff = idiffs[ random.randint(len(idiffs)) ]
            ninc = 1
            if nvar > 0: ninc = -1
            mols_ins[idiff] += ninc
            ntot += ninc
            while ntot != mtot:
                ir = random.randint(mspc)
                mols_ins[ir] += ninc
                ntot += ninc
            ftotN = float(sum(mols_ins))
            frcdN = [ float(mols_ins[ms]) / ftotN for ms in range(mspc)]
            fdiff = []
            for ms in range(mspc):
                fdiff.append(abs(frcdN[ms]-frcd[ms]))
            print(f"{self.__class__.__name__}.sortMolsInserts(*): "
                  f"Check updated and actual molecule numbers: {ntot} =?= {mtot}\n"
                  f"frcdN = {frcdN} <- mols_ins = {mols_ins }\n"
                  f"fdiff = {fdiff}\n ")
        ntot = 0
        mols_idord = [io for io in range(len(mols_order)) if mols_order[io] < 0]
        for m in range(mspc):
            for im in range(mols_ins[m]):
                ir = random.randint(mtot-ntot)
                ntot +=1
                mols_order[mols_idord[ir]] = m
                mols_idord.pop(ir)
        mins = sum([ 1 for mo in mols_order if mo > -1 ])
        if mins != ntot:
            print(f"{self.__class__.__name__}.sortMolsInserts({im}): # inserted mols "
                  f"{mins} =?= {ntot} # filled in places")
            print(f"{self.__class__.__name__}.sortMolsInserts({im}): check\n"
                  f"mols_order = {mols_order} ({mtot})\n"
                  f"mols_ins   = {mols_ins} ({mspc})\n")
            sys.exit(1)
        # else:
        #     print(f"{self.__class__.__name__}.sortMolsInserts(*): Molecule counts = "
        #           f"{mols_ins} ({len(mols_ins)})\n")
        #     print(f"{self.__class__.__name__}.sortMolsInserts(*): Finished with \n"
        #           f"mols_order = {mols_order} ({len(mols_order)} =?= {mins})\n"
        #           f"mols_ins   = {mols_ins} ({len(mols_ins)})\n")
    # end of Ring.sortMolsInserts()

    def make(self, rint: float = 0.0, alpha: float = 0.0, theta: float = 0.0,
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False,
             mols_order: [] = None, be_verbose=False):
             #, dzmove=0.0):  # for Z-stepping
        """
        Takes a minimal set of distinct molecules as input and populates a Ring object (``self``)
        with molecules placed accordingly.

        :param rint: as above
        :param alpha: azimuth angle
        :param theta: altitude angle
        :param nmols: as above
        :param mols_inp: as above
        :param mols_out: as above
        :param is_invert: **True** inverts the molecule 'bone' orientation
        :param is_pinned: **True** creates holes through the structure along axes
        :return: None (``mols_out = self.mols_out``)
        """
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        if nmols < 1 :
            if self.nmols < 1 :
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Max number of molecules in a ring {nmols} too small - reset to 1")
                self.nmols = 1
            nmols = self.nmols
        else :
            self.nmols = nmols
        # internal radius of a ring = distance from the origin to the centre of the nearest 'bone' atom
        rmin = self.rint
        if rint > TINY: rmin = rint
        arad = alpha * Degs2Rad  # initial rotation angle on XY plane     (azimuth)  [radians]
        trad = theta * Degs2Rad  # initial rotation angle out of XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)
        tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
        rblen = []   # 'bone' length(s) for input molecule(s)
        mmols = len(mols_inp)
        for m in range(mmols):
            rblen.append(norm(mols_inp[m][0].getBoneRvecIntToExt()))
            for n in range(len(mols_inp[m])):
                mols_inp[m][n].alignBoneToVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert) #, be_verbose=True)
        rbmax = max(rblen)

        # generate the shape (ring)
        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if isinstance(self.rvorg, Vec3): vecz = self.rvorg.arr3()  # array([0.0, 0.0, zshift])
        dphi = TwoPi / float(nmols)
        # rotation angle in the XY plane
        aphi0 = 0.0
        natms = 0

        # flatten the fraction list, if necessary
        if isinstance(frcs,list) and len(frcs) > 0:
            if isinstance(frcs[0],list):
                frcs = frcs[0]
        mplace = len(frcs)
        mpick  = len(mols_inp)
        #dzstp = dzmove / float(nmols)  # Z-step per molecule

        ntot = 0
        mtot = nmols
        if mplace > 0:
            if isinstance(mols_order, list):
                ntot = len(mols_order)
                if ntot > nmols:
                    mtot = ntot
                ntot = sum([1 for mo in mols_order if mo < 0])
            else:
                # mols_order = []
                mols_order = [-1 for m in range(mtot)]
                self.sortMolsInserts(mols_order=mols_order, frcs=frcs)

        # the loop produces one ring of molecules (each rotated around Z axis)
        for k in range(nmols):
            aphi = aphi0 + float(k) * dphi
            m = 0
            # AB: new version - random molecule placement within the entire shape (not a ring only)
            if mplace > 1:
                m = mols_order[ntot]
                mols_order[ntot] = -m-1
                #frnd = random.random()
                #while frnd > frcs[m]:
                #    m += 1
            elif mpick > 1:
                m = k % mpick
            ntot +=1

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            mint = mols_inp[m][0].getBoneInt()  # bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            #mext = mols_inp[m][0].getBoneExt()  # bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            # vector along radial direction + Z-shift
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * rmin + vecz

            if mpick > 1:
                # AB: if more than one species, make sure the head atoms are placed on the outer surface
                if not is_invert:
                    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + (rbmax - rblen[m])*cost) + vecz \
                         + array([0.0, 0.0,  (rbmax - rblen[m])*sint])

            # merely rotate about Z axis
            cosa = cos(aphi)
            sina = sin(aphi)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

            # if is_pinned:
            #     vec1 = mols_inp[m][0].items[0].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
            #     vec2 = dot(rotM, vec1)
            #     vec1 = vec2 + vec0
            #     #AB: ad hoc implementation for now
            #     if is_invert:
            #         if (vec1[0]**2 + vec1[1]**2 < 7.29) or (vec1[0]**2 + vec1[2]**2 < 7.29) \
            #             or (vec1[1]**2 + vec1[2]**2 < 7.29): continue
            #     else:
            #         if (vec1[0]**2 + vec1[1]**2 < 9.0) or (vec1[0]**2 + vec1[2]**2 < 9.0) \
            #             or (vec1[1]**2 + vec1[2]**2 < 9.0): continue

            matms = len(mols_inp[m][0].items)
            for i in range(matms):
                vec1 = mols_inp[m][0].items[i].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print(f"{self.__class__.__name__}.make(warn): "
                          f"Vector difference upon rotation about Z: ({i}) = {diff}\n")
                # add new molecule to the output
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m][0].items[i].name, atype=mols_inp[m][0].items[i].type,
                         aindx=natms, arvec=list(vec2 + vec0)))
                natms += 1
    # end of Ring.make()

    def alignMolTo(self, tvec = (1.0, 0.0, 0.0), mol_inp=None,
                    is_flatxz=False, is_invert=False, be_verbose=False):
        if mol_inp is not None:
            mol_inp.alignBoneToVec(tvec, is_flatxz=is_flatxz,
                                     is_invert=is_invert, be_verbose=be_verbose)
    # end of Ring.alignMolTo()

    def alignMolsTo(self, tvec = (1.0, 0.0, 0.0), mols_inp=[],
                    is_flatxz=False, is_invert=False, be_verbose=False):
        #tvec = (cosa * cost, sina * cost, sint)
        self.rblen = []   # 'bone' length(s) for input molecule(s)
        mmols = len(mols_inp)
        for m in range(mmols):
            self.rblen.append(norm(mols_inp[m][0].getBoneRvecIntToExt()))
            for n in range(len(mols_inp[m])):
                mols_inp[m][n].alignBoneToVec(tvec, is_flatxz, is_invert, be_verbose)
    # end of Ring.alignMolsTo()

    def alignMolsToAngs(self, alpha = 0.0, theta = 0.0, mols_inp=[],
                        is_flatxz=False, is_invert=False, be_verbose=False):
        arad = alpha * Degs2Rad  # initial rotation angle on XY plane     (azimuth)  [radians]
        trad = theta * Degs2Rad  # initial rotation angle out of XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)
        tvec = (cosa*cost, sina*cost, sint)
        self.alignMolsTo(tvec, mols_inp, is_flatxz, is_invert, be_verbose)
    # end of Ring.alignMolsToAngs()

    def makeNew(self, rint: float = 0.0, alpha: float = 0.0, theta: float = 0.0,
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False,
             mols_order: [] = None, be_verbose=False):  #, dzmove=0.0):  # for Z-stepping
        """
        Takes a minimal set of distinct molecules as input and populates a Ring object (``self``)
        with molecules placed accordingly.

        :param rint: as above
        :param alpha: azimuth angle
        :param theta: altitude angle
        :param nmols: as above
        :param mols_inp: as above
        :param mols_out: as above
        :param is_invert: **True** inverts the molecule 'bone' orientation
        :param is_pinned: **True** creates holes through the structure along axes
        :return: None (``mols_out = self.mols_out``)
        """
        # use internal references to molecule sets
      
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        if nmols < 1 :
            if self.nmols < 1 :
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Number of molecules in a ring is too small - reset: "
                      f"{self.nmols} -> 1")
                      #f"Max number of molecules in a ring {nmols} too small - reset to 1")
                self.nmols = 1
            nmols = self.nmols
        else :
            self.nmols = nmols

        # internal radius of a ring = distance from the origin to the centre of the nearest 'bone' atom
        rmin = self.rint
        if rint > TINY:
            rmin = rint
            self.rint

        arad = alpha * Degs2Rad  # initial rotation angle on XY plane     (azimuth)  [radians]
        trad = theta * Degs2Rad  # initial rotation angle out of XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)
        tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)

        self.alignMolsTo(tvec, mols_inp, is_flatxz, is_invert)
        rbmax = max(self.rblen)

        # generate the shape (ring)
        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if isinstance(self.rvorg, Vec3): vecz = self.rvorg.arr3()
        dphi = TwoPi / float(nmols)
        # flatten the fraction list, if necessary
        if isinstance(frcs,list) and len(frcs) > 0:
            if isinstance(frcs[0],list):
                frcs = frcs[0]
        mplace = len(frcs)
        mpick  = len(mols_inp)

        # rotation angle in the XY plane
        aphi0 = 0.0  # arad
        natms = 0
        ntot  = 0
        mtot  = nmols
        if mplace > 0:
            if isinstance(mols_order, list):
                ntot = len(mols_order)
                if ntot > nmols:
                    mtot = ntot
                ntot = sum([ 1 for mo in mols_order if mo < 0 ])
            else:
                mols_order = [ -1 for m in range(mtot)]
                self.sortMolsInserts(mols_order=mols_order, frcs=frcs)

        # AB: for testing only
        # frcd = [frcs[0]]
        # frcd.extend([ frcs[mf + 1] - frcs[mf] for mf in range(mplace - 1) ])
        # print(f"{self.__class__.__name__}.makeNew(): Current fractions = {frcd}")

        #dzstp = dzmove / float(nmols)  # Z-step per molecule
        # the loop produces one ring of molecules (each rotated around Z axis)
        for k in range(nmols):
            aphi = aphi0 + float(k) * dphi

            m = 0
            # AB: new version - random molecule placement within the entire shape (not a ring only)
            if mplace > 1:
                m = mols_order[ntot]
                mols_order[ntot] = -m - 1
            elif mpick > 1:
                m = k % mpick
            ntot +=1

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            mint = mols_inp[m][0].getBoneInt()  # bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            #mext = mols_inp[m][0].getBoneExt()  # bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            # vector along radial direction + Z-shift
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * rmin + vecz

            if mpick > 1:
                # AB: if more than one species, make sure the head atoms are placed on the outer surface
                if not is_invert:
                    dr = rbmax - self.rblen[m]
                    vec0 += array([cos(aphi)*cost*dr, sin(aphi)*cost*dr, sint*dr])

            # merely rotate about Z axis
            cosa = cos(aphi)
            sina = sin(aphi)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

            # if is_pinned:
            #     vec1 = mols_inp[m][0].items[0].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
            #     vec2 = dot(rotM, vec1)
            #     vec1 = vec2 + vec0
            #     #AB: ad hoc implementation for now
            #     if is_invert:
            #         if (vec1[0]**2 + vec1[1]**2 < 7.29) or (vec1[0]**2 + vec1[2]**2 < 7.29) \
            #             or (vec1[1]**2 + vec1[2]**2 < 7.29): continue
            #     else:
            #         if (vec1[0]**2 + vec1[1]**2 < 9.0) or (vec1[0]**2 + vec1[2]**2 < 9.0) \
            #             or (vec1[1]**2 + vec1[2]**2 < 9.0): continue

            matms = len(mols_inp[m][0].items)
            for i in range(matms):
                vec1 = mols_inp[m][0].items[i].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print(f"{self.__class__.__name__}.makeNew(warn): "
                          f"Vector difference upon rotation about Z: ({i}) = {diff}\n")
                # add new molecule to the output
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m][0].items[i].name, atype=mols_inp[m][0].items[i].type,
                         aindx=natms, arvec=list(vec2 + vec0)))
                natms += 1
    # end of Ring.makeNew()

# end of class Ring


class Ball(Ring):

    """
    Class **Ball(Ring)** - generates a set of molecules arranged in a 'ball' configuration (a.k.a. spherical micelle).

    Note
    ----
    As a derivative of the 'Ring' class, the 'Ball' class inherits the properties of the 'Ring'
    and extends it with extra features (so refer also to the 'Ring' class):

    Parameters
    ----------
    isvesicle : bool
        **True** redefines the 'Ball' as a spherical *vesicle* rather than a micelle,
        in which case `layers = [2, 1.0, 1.0]` is set automatically.
    layers : [int, float, float]
        int is the number of (mono-)layers (or shells) making up a ball,
        the two floats are scaling factors for dmin and layer radii, respectively,
        in the case of more than one layer.

    Note
    ----
    With `fill="rings"` or unspecified, Ball.makeRings() method accepts `nlring` as input,
    which is the number of molecules fitting on the 'equator' ring. In this case(s)
    the total number of molecules (`self.nmols`) will be reported upon creation of the ball.

    By default, when `fill` parameter is not specified (`="rings0"`), molecules are placed
    equidistantly on a number, `int(nlring/2)+1`, of equidistant rings parallel to
    the XY plane, which include 'rings' comprised of a single molecule at each pole.
    This corresponds to uniform latitude-longitude filling of the ball, with symmetrical
    placement and population of the rings, over either even or odd number of latitudes.
    If the number of latitudes is odd, the central one coincides with the equator;
    otherwise the equator remains unoccupied.

    Note
    ----
    When `fill="rings"`, the latitudes are chosen differently. In this case the objective
    is to equate the latitudal and longitudal distances between the molecules. That is,
    when the number of molecules fitting the equator, `nlring = int(2 Pi rmin / dmin)`, is
    even, the method will produce identical molecule distribution as the above.
    However, when `nlring` is odd, the method will start by populating the South pole with
    one molecule and then placing rings at latitudes separated by exactly `dmin` - the target
    min distance between molecules. The the last ring placed will then be half the `dmin`
    distance from the North pole (and the latter remains unoccupied, of course).

    Note
    ----
    With 'fill=fibo', Ball.makeFibo() method accepts 'nmols' as input which specifies
    the total number of molecules in the generated ball structure. In this case molecules
    are placed on the inner surface following the Fibonacci 'spiral'.
    """

    # def __init__(self, nturns: int = 1, rint: float = 0.0, ovec: Vec3 = None,
    #              mols_inp=None, mols_out=None):
    def __init__(self, isvesicle=False, layers: [] = [1, 1.0, 1.0], *args, **keys):
        super(Ball, self).__init__(*args, **keys)
        self.isvesicle = isvesicle
        if isvesicle and layers[0] < 2:
            layers = 2
        self.lnring = [self.nmols]  # <- Ring class
        self.lradii = [self.rint]   # <- Ring class
        self.layers = layers       # for multilayered vesicles
        self.ilayer = 0
        self.lturns = [0]
        self.lnmols = [0]
        self.nmols  = 0

    def __del__(self):
        super(Ball, self).__del__()

    def isVesicle(self):
        return self.isvesicle

    def getRint(self):
        return self.rint

    def getLradii(self):
        return self.lradii

    def getLayers(self):
        return self.layers

    def getLayersN(self):
        return self.layers[0]

    def getLayersScaleDmin(self):
        return self.layers[1]

    def getLayersScaleRadii(self):
        return self.layers[2]

    def getNmols(self):
        return self.nmols

    def getLmols(self):
        return self.lnmols

    def getLrings(self):
        return self.lnring

    def getLturns(self):
        return self.lturns

    def make(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nturns: int = 0,
             nlring: int = 0, mols_inp: [] = None, mols_out: [] = None, frcl=[],
             is_flatxz=False, is_invert=False, is_pinned=False, be_verbose=False):
        # use internal references to molecule sets
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out

        # if rmin < TINY: rmin = self.rint
        # if nlring < 10:
        #     print(f"{self.__class__.__name__}.make(ERROR): "
        #           f"Requested number of molecules on 'equator' {nlring} < 10 (unsupported) "
        #           f"- FULL STOP!!!")
        #     sys.exit(1)
        # use the initial values of self in case the input is irrelevant
        # and then amend if necessary
        if self.ilayer == 0:
            if rmin < TINY :
                rmin = self.lradii[0]
            else:
                self.lradii[0] = rmin
            if nlring < 1 :
                nlring = self.lnring[0]
            else:
                self.lnring[0] = nlring
            self.nmols = 0

        if nlring < 2 and (rmin - self.dmin) > TINY:
            nring0 = nlring
            nlring = int(TINY + TwoPi * rmin / self.dmin)
            # print(f"{self.__class__.__name__}.makeNew(WARN): "
            #       f"Number of molecules on 'equator' lring = "
            #       f"{nring0} -> {nlring} based on Rmin = {rmin}")
                  #f"{self.lnring} -> {nlring}; Rmin -> {rmin} (adjusted)")
        if nlring < 10:
            print(f"{self.__class__.__name__}.make(ERROR): "
                  f"Requested number of molecules on 'equator' {nlring} < 10 (unsupported) "
                  f"- FULL STOP!!!")
            sys.exit(1)
        elif (self.dmin - rmin) > TINY:
            rmin0 = rmin
            rmin = float(nlring) * self.dmin / TwoPi
            print(f"{self.__class__.__name__}.makeNew(WARN): "
                  f"Internal radius of layer {self.ilayer} Rmin = "
                  f"{rmin0} -> {rmin} based on lring = {nlring}")

        if nturns < 1:
            nturns = int(nlring / 2) + 1
            # if float(nturns) % 2.0 < TINY: nturns += 1  # make nturns odd
            if nturns < 5:
                print(f"{self.__class__.__name__}.make(ERROR): "
                      f"Requested number of rings (turns) in a ball {nturns} < 5 (unsupported) "
                      f"- FULL STOP!!!")
                sys.exit(1)

        if self.ilayer > 0:
            if self.ilayer >= self.getLayersN():
                print(f"{self.__class__.__name__}.make(info): "
                      f"Ball is complete with {self.ilayer-1} =?= {self.getLayersN()} (monolayers)")
                return
            self.lnring.append(nlring)
            self.lturns.append(nturns)
            self.lradii.append(rmin)
        else:
            self.lnring[0] = nlring
            self.lturns[0] = nturns
            self.lradii[0] = rmin

        print(f"{self.__class__.__name__}.makeNew(info): "
              f"Number of molecules on 'equator':  lring = {nlring} <-> "
              f"Rmin = {rmin}")
        print(f"{self.__class__.__name__}.makeNew(info): "
              f"Number of rings (turns) in a ball: turns = {nturns}")

        # start from the bottom with just one molecule and build up to the top symmetrically if possible
        zsorg = -rmin
        alpha = 0.0  # initial rotation angle of molecule bones on XY plane   (azimuth)
        theta = -90.0  # initial rotation angle of molecule bones from XY plane (altitude)
        dthet = 180.0 / float(nturns - 1)  # increment of theta between turns
        rminc = 0.0
        mmols = 1
        ipick = 0

        fracs = frcl
        # flatten the fractions list if necessary
        if isinstance(frcl, list) and len(frcl) > 0:
            if isinstance(frcl[0], list):
                fracs = frcl[0]

        for i in range(nturns):
            print(f"{self.__class__.__name__}.make(inner): "
                  f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned)
            theta += dthet
            zsorg = rmin * sin(theta * Degs2Rad)
            rminc = rmin * cos(theta * Degs2Rad)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

        # add the outer layer in the case of vesicle
        if self.ilayer < self.getLayersN() - 1:
        #if self.isvesicle:
            self.ilayer += 1
            #self.isvesicle = (self.ilayer < self.getLayersN()-1)
            arad = alpha * Degs2Rad  # initial rotation angle on XY plane     (azimuth)  [radians]
            trad = theta * Degs2Rad  # initial rotation angle out of XY plane (altitude) [radians]
            cosa = cos(arad)
            sina = sin(arad)
            cost = cos(trad)
            sint = sin(trad)
            tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
            rblen = []  # 'bone' length(s) for input molecule(s)
            mmols = len(mols_inp)
            for m in range(mmols):
                rblen.append(norm(mols_inp[m][0].getBoneRvecIntToExt()))
                for n in range(len(mols_inp[m])):
                    mols_inp[m][n].revBoneOrder()
                    #mols_inp[m][n].alignBoneToVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert) #, be_verbose=True)
            rbmax = max(rblen)

            print(f"{self.__class__.__name__}.make(outer): rmin = {rmin} "
                  f"+ {rbmax} + {self.dmin} = {rmin + rbmax + self.dmin}")
            rmin = rmin + rbmax + self.dmin
            nlring = int(rmin * TwoPi / self.dmin)
            nturns = int(nlring / 2) + 1

            alpha = 0.0  # initial rotation angle on XY plane   (azimuth)
            theta = -90.0  # initial rotation angle from XY plane (altitude)
            dthet = 180.0 / float(nturns - 1)
            zsorg = -rmin
            rminc = 0.0
            mmols = 1
            ipick = 1

            # flatten the fractions list if necessary
            if isinstance(frcl, list) and len(frcl) > 1:
                if isinstance(frcl[1], list):
                    fracs = frcl[1]

            for i in range(nturns):
                print(f"{self.__class__.__name__}.make(outer): "
                      f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
                Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                     alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                     is_flatxz=is_flatxz, is_invert=(not is_invert), is_pinned=is_pinned)
                theta += dthet
                zsorg = rmin * sin(theta * Degs2Rad)
                rminc = rmin * cos(theta * Degs2Rad)
                mmols = 1
                if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
    # end of Ball.make()

    def makeRings(self, rmin: float = 0.0, nlring: int = 0, mols_inp: [] = None, mols_out: [] = None,
                  frcl=[], fill='rings0', is_flatxz=False, is_invert = False, is_pinned = False, be_verbose=False):
        # use internal references to molecule sets
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        is_rings0 = (fill == 'rings0')
        # use the initial values of self in case the input is irrelevant
        # and then amend if necessary
        if self.ilayer == 0:
            if rmin < TINY :
                rmin = self.lradii[0]
            else:
                self.lradii[0] = rmin
            if nlring < 1 :
                nlring = self.lnring[0]
            else:
                self.lnring[0] = nlring
            self.nmols = 0

        if nlring < 2 and (rmin - self.dmin) > TINY:
            nring0 = nlring
            nlring = int(TINY + TwoPi * rmin / self.dmin)
            # print(f"{self.__class__.__name__}.makeNew(WARN): "
            #       f"Number of molecules on 'equator' lring = "
            #       f"{nring0} -> {nlring} based on Rmin = {rmin}")
                  #f"{self.lnring} -> {nlring}; Rmin -> {rmin} (adjusted)")
        if nlring < 10:
            print(f"{self.__class__.__name__}.make(ERROR): "
                  f"Requested number of molecules on 'equator' {nlring} < 10 (unsupported) "
                  f"- FULL STOP!!!")
            sys.exit(1)
        elif (self.dmin - rmin) > TINY:
            rmin0 = rmin
            rmin = float(nlring) * self.dmin / TwoPi
            print(f"{self.__class__.__name__}.makeNew(WARN): "
                  f"Internal radius of layer {self.ilayer} Rmin = "
                  f"{rmin0} -> {rmin} based on lring = {nlring}")

        if is_rings0:
            # AB: odl style:
            nturns = int(nlring / 2) + 1
            #if mturns % 2 < TINY: mturns += 1  # ensure nturns is odd
        else:
            # AB: new style
            nturns = nlring

        if self.ilayer > 0:
            if self.ilayer >= self.getLayersN():
                print(f"{self.__class__.__name__}.make(info): "
                      f"Ball is complete with {self.ilayer} =?= {self.getLayersN()} (monolayers)")
                return
            self.lnmols.append(nlring)
            self.lnring.append(nlring)
            self.lturns.append(nturns)
            self.lradii.append(rmin)
        else:
            self.lnmols[0] = nlring
            self.lnring[0] = nlring
            self.lturns[0] = nturns
            self.lradii[0] = rmin

        print(f"{self.__class__.__name__}.makeNew(info): "
              f"Number of molecules on 'equator':  lring = {nlring} <-> "
              f"Rmin = {rmin}")
        print(f"{self.__class__.__name__}.makeNew(info): "
              f"Number of rings (turns) in a ball: turns = {nturns}")
        print(f"{self.__class__.__name__}.makeNew(info): "
              f"Number of (mono-)layers in a ball: layers = {self.ilayer} / {self.getLayersN()}")

        nmols = 0
        if is_rings0:
            # AB: old style
            #nturns = int(nlring / 2) + 1
            #if mturns % 2 < TINY: mturns += 1  # ensure nturns is odd
            dthet = Pi / float(nturns-1)  # increment of theta between turns
            theta =-PiOver2  # initial rotation angle of molecule bones from XY plane (altitude)
            for mt in range(nturns):
                rmint = rmin * cos(theta)
                mmols = 1
                if rmint > TINY: mmols = int(TINY + TwoPi * rmint / self.dmin)
                nmols += mmols
                theta += dthet
        else:
            # AB: new style
            #nturns = nlring
            dthet = Pi / float(nturns)  # increment of theta between turns
            theta =-PiOver2  # initial rotation angle of molecule bones from XY plane (altitude)
            ins = True
            for mt in range(nturns+1):
                if ins:
                    rmint  = rmin * cos(theta)
                    mmols  = 1
                    if rmint > TINY: mmols = int(TINY + TwoPi * rmint / self.dmin)
                    nmols += mmols
                theta += dthet
                ins = not ins
        print(f"\n{self.__class__.__name__}.makeNew(info): "
              f"Estimated molecule number = {nmols}")
        self.nmols += nmols
        self.lnmols[-1] = nmols

        mols_order = None
        fracs = frcl
        if isinstance(frcl, list):
            lfrc = len(frcl)
            if lfrc > self.ilayer:
                if isinstance(frcl[self.ilayer], list):
                    fracs = frcl[self.ilayer]
            elif lfrc > 0:
                if isinstance(frcl[-1], list):
                    fracs = frcl[-1]

        if len(fracs) > 0:
            mols_order = [ -1 for m in range(nmols)]
            self.sortMolsInserts(mols_order=mols_order, frcs=fracs)

        # start from the bottom with just one molecule and build up to the top symmetrically if possible
        alpha = 0.0   # initial rotation angle of molecule bones on XY plane   (azimuth)
        theta =-90.0  # initial rotation angle of molecule bones from XY plane (altitude)

        if is_rings0:
            dthet = 180.0 / float(nturns - 1)  # increment of theta between turns (old style)
            for k in range(nturns):
                zsorg = rmin * sin(theta * Degs2Rad)
                rminc = rmin * cos(theta * Degs2Rad)
                mmols = 1
                if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
                print(f"{self.__class__.__name__}.makeNew(info): "
                      f"Placing {k}-th ring of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
                Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                     alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                     is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned, mols_order=mols_order)
                theta += dthet
        else:
            dthet = 180.0 / float(nturns)  # increment of theta between turns (new style)
            i = 0
            ins = True
            for k in range(nturns+1):
                if ins:
                    zsorg = rmin * sin(theta * Degs2Rad)
                    rminc = rmin * cos(theta * Degs2Rad)
                    mmols = 1
                    if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
                    print(f"{self.__class__.__name__}.makeNew(info): "
                          f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
                    Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                         alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                         is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned, mols_order=mols_order)
                    i += 1
                theta += dthet
                ins = not ins

        # add the outer layer in the case of vesicle
        if self.ilayer < self.getLayersN() - 1:
            self.ilayer += 1

            rblen = []  # 'bone' length(s) for input molecule(s)
            mmols = len(mols_inp)
            for m in range(mmols):
                rblen.append(norm(mols_inp[m][0].getBoneRvecIntToExt()))
                for n in range(len(mols_inp[m])):
                    mols_inp[m][n].revBoneOrder()
            rbmax = max(rblen)

            # # AB: adjustment for multicomponent vesicles (hard-coded for now)
            # dscl = 1.2 #1.25 #1.5
            # # AB: scaling dmin as a means to reduce the nmols mismatch between layers
            # self.dmin *= dscl
            # print(f"\n{self.__class__.__name__}.makeNew(info): "
            #       f"Outer layer ({self.ilayer}) rmin -> {rmin} "
            #       f"+ {rbmax} + {self.dmin} * {dscl} = {rmin + rbmax + self.dmin}")
            #       #f"+ {rbmax} + {self.dmin} * {dscl} = {rmin + rbmax + self.dmin * dscl}")
            # rmin = rmin + rbmax + self.dmin #*dscl

            # AB: adjustments for multilayered vesicles
            # AB: scaling dmin to (possibly) reduce mismatch in nmols between layers
            self.dmin *= self.getLayersScaleDmin() # 1.2 #1.25 #1.5
            # AB: scaling the next layer radius to (possibly) compensate for dmin scaling
            rmin0 = rmin
            rmin  = (rmin0 + rbmax + self.dmin) * self.getLayersScaleRadii()
            print(f"\n{self.__class__.__name__}.makeFibo(info): "
                  f"Outer layer ({self.ilayer}) rmin -> ({rmin0} "
                  f"+ {rbmax} + {self.dmin}) * {self.getLayersScaleRadii()} = {rmin}\n")

            self.makeRings(rmin, 0, mols_inp, mols_out, frcl, fill,
                           is_flatxz, is_invert, is_pinned)
    # end of Ball.makeRings()

    def makeFibo(self, rmin: float = 0.0, nmols: int = 0,
                 mols_inp: [] = None, mols_out: [] = None, frcl=[],
                 is_flatxz=False, is_invert = False, is_pinned = False, be_verbose=False):

        # use internal references to molecule sets
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out

        # use the initial values of self in case the input is irrelevant
        if self.ilayer == 0:
            if rmin < TINY:
                rmin = self.lradii[0]
            else:
                self.lradii[0] = rmin
            self.nmols = 0
        isnew = False
        if nmols < 2 and (rmin - self.dmin) > TINY:
            isnew = True
            nmols0 = nmols
            nmols = int(TINY + 3.04 * Pi * rmin ** 2 / self.dmin ** 2)
            print(f"{self.__class__.__name__}.makeFibo(warn): "
                  f"Estimated number of molecules for 'ball' of Rmin = {rmin} : {nmols0} -> {nmols}")
        if nmols < 10:
            print(f"{self.__class__.__name__}.make(ERROR): "
                  f"Requested number of molecules for 'ball' {nmols} < 10 (unsupported) "
                  f"- FULL STOP!!!")
            sys.exit(1)
        elif (self.dmin - rmin) > TINY:
            rmin0 = rmin
            rmin = sqrt(self.dmin**2 * float(nmols) / (3.05 * Pi))
            print(f"{self.__class__.__name__}.makeNew(WARN): "
                  f"Internal radius of layer {self.ilayer} Rmin = "
                  f"{rmin0} -> {rmin} based on nmols = {nmols}")
        if not isnew:
            print(f"{self.__class__.__name__}.makeFibo(info): "
                  f"Requested number of molecules for 'ball' = {nmols}")

        if self.ilayer > 0:
            self.lnmols.append(nmols)
            self.lnring.append(nmols)
            self.lturns.append(1)
            self.lradii.append(rmin)
        else:
            # consider a whole spiral as one 'ring' = 'turn'
            self.lnmols[0] = nmols
            self.lnring[0] = nmols  # nlring
            self.lturns[0] = 1      # nturns
            self.lradii[0] = rmin
        self.nmols += nmols

        iRange = arange(0, nmols, dtype=float) + 0.5
        tRange = arccos(1 - 2.0*iRange/float(nmols))
        aRange = Pi * (1 + sqrt(5)) * iRange
        #x,y,z  = cos(aRange) * sin(tRange), sin(aRange) * sin(tRange), cos(tRange)
        #xyz = np.vstack([x, y, z]).T

        fracs = frcl
        # flatten the fractions list if necessary
        if isinstance(frcl, list):
            lfrc = len(frcl)
            if lfrc > self.ilayer:
                if isinstance(frcl[self.ilayer], list):
                    fracs = frcl[self.ilayer]
            elif lfrc > 0:
                if isinstance(frcl[-1], list):
                    fracs = frcl[-1]

        if len(fracs) > 0:
            mols_order = [ -1 for m in range(nmols)]
            self.sortMolsInserts(mols_order=mols_order, frcs=fracs)

        mplace = len(fracs)
        mpick  = len(mols_inp)

        # Z-shift
        # vecz = array([0.0, 0.0, 0.0])
        # if isinstance(self.rvorg, Vec3): vecz = self.rvorg.arr3()

        natms  = 0
        ntot   = 0
        dRange = []
        mVecs  = []
        sdmin2 = (1.25*self.dmin)**2

        # initial alignment of molecules
        self.alignMolsTo((1.0, 0.0, 0.0), mols_inp, is_flatxz, is_invert) #, be_verbose)
        rbmax = max(self.rblen)

        # generate the Fibonacci 'spiral'
        for imol in range(len(iRange)):
            theta = PiOver2 - tRange[imol]
            alpha = aRange[imol]

            sint = sin(theta)
            cost = cos(theta)
            cosa = cos(alpha)
            sina = sin(alpha)

            m = 0
            if mplace > 1:
                m = mols_order[ntot]
                mols_order[ntot] = -m-1
                # frnd = random.random()
                # while frnd > fracs[m]:
                #      m += 1
            elif mpick > 1:
                m = imol % mpick
            ntot += 1

            # initial alignment of molecule
            self.alignMolTo((cost, 0.0, sint), mols_inp[m][0], is_flatxz, is_invert) #, be_verbose)

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            mint = mols_inp[m][0].getBoneInt()  # bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            # mext = mols_inp[m][0].getBoneExt()  # bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            x, y, z = cos(aRange[imol]) * sin(tRange[imol]), sin(aRange[imol]) * sin(tRange[imol]), cos(tRange[imol])
            vec0 = array([x, y, z])*rmin
            #vec0 = xyz[imol]*rmin
            # if imol > 0:
            #     #dVecs = mVecs-vec0
            #     for vecD in (mVecs-vec0):
            #         norm2 = vecD[0]*vecD[0] + vecD[1]*vecD[1] + vecD[2]*vecD[2]
            #         if norm2 < sdmin2:
            #             dRange.append(norm2)
            # mVecs.append(vec0)

            if mpick > 1:
                # AB: if more than one species, make sure the head atoms are placed on the outer surface
                if not is_invert:
                    dr = rbmax - self.rblen[m]
                    vec0 += array([cosa*cost*dr, sina*cost*dr, sint*dr])

            # merely rotate about Z axis
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

            matms = len(mols_inp[m][0].items)
            for i in range(matms):
                vec1 = mols_inp[m][0].items[i].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print(f"{self.__class__.__name__}.makeFibo(warn): "
                          f"Vector difference upon rotation about Z: ({i}) = {diff}\n")
                # add new molecule to the output
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m][0].items[i].name, atype=mols_inp[m][0].items[i].type,
                         aindx=natms, arvec=list(vec2 + vec0)))
                natms += 1

        # izero = -1
        # if 0.0 in dRange:
        #     izero = dRange.index(0.0)
        # if izero > -1:
        #     print(f"\n{self.__class__.__name__}.makeFibo(warn): Found {dRange[izero]} distance "
        #           f"for molecule pair {izero}!!!")
        # else:

        # minSep = min(dRange)
        # minIdx = dRange.index(minSep)
        # minSep = sqrt(minSep)
        # maxSep = max(dRange)
        # maxIdx = dRange.index(maxSep)
        # maxSep = sqrt(maxSep)
        # rmin1 = rmin  # * self.dmin / minSep
        # #self.rint = rmin1

        # print(f"\n{self.__class__.__name__}.makeFibo({nmols}): "
        #       f"Rmin = {rmin:.5f} ~> {rmin1:.5f}\n"
        #       f"Distances = {minSep} ({minIdx}) ~ {maxSep} ({maxIdx})")

        # add the outer layer in the case of vesicle
        if self.ilayer < self.getLayersN() - 1:
            self.ilayer += 1

            rblen = []  # 'bone' length(s) for input molecule(s)
            mmols = len(mols_inp)
            for m in range(mmols):
                rblen.append(norm(mols_inp[m][0].getBoneRvecIntToExt()))
                for n in range(len(mols_inp[m])):
                    mols_inp[m][n].revBoneOrder()
            rbmax = max(rblen)

            # AB: adjustments for multilayered vesicles
            # AB: scaling dmin to (possibly) reduce mismatch in nmols between layers
            self.dmin *= self.getLayersScaleDmin() # 1.2 #1.25 #1.5
            # AB: scaling the next layer radius to (possibly) compensate for dmin scaling
            rmin0 = rmin
            rmin  = (rmin0 + rbmax + self.dmin) * self.getLayersScaleRadii()
            print(f"\n{self.__class__.__name__}.makeFibo(info): "
                  f"Outer layer ({self.ilayer}) rmin -> ({rmin0} "
                  f"+ {rbmax} + {self.dmin}) * {self.getLayersScaleRadii()} = {rmin}\n")

            self.makeFibo(rmin, 0, mols_inp, mols_out, frcl,
                          is_flatxz, is_invert, is_pinned)
    # end of Ball.makeFibo()

# end of class Ball


class Rod(Ring):

    """
    Class **Rod(Ring)** - generates a set of molecules arranged in a 'rod' configuration (a.k.a. cylindrical micelle).

    Note
    ----
    As a derivative of the 'Ring' class, the 'Rod' class inherits the properties of the 'Ring'
    and extends it with extra features (so refer also to the 'Ring' class):

    Parameters
    ----------
    nturns : int
        Number of circular turns, i.e. stacked rings, making up the cylindrical body of a rod
    ntcaps : int
        Number of turns, i.e. stacked rings (with reducing radius), for the caps of a rod

    Note
    ----
    If ``ntcaps`` = 0 (or not specified), its value is determined automatically in
    `Rod.make()` method, based on ``self.nmols`` - the number of molecules fitting on each ring in the body.
    """

    def __init__(self, ntcaps: int = 0, nturns: int = 0, *args, **keys):
        self.ntcaps = ntcaps
        self.nturns = nturns
        super(Rod, self).__init__(*args, **keys)

    def __del__(self):
        super(Rod, self).__del__()

    def make(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nlring: int = 0,
             ntcaps: int = 0, nturns: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False, be_verbose=False):
        # use internal references to molecule sets
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out

        # use the initial values of self in case the input is irrelevant
        if nlring < 10 :
            if self.lnring < 10 :
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Max number of molecules per ring in a rod {nlring} too small - reset to 10")
                self.lnring = 10
            nlring = self.lnring
        else :
            self.lnring = nlring
        if ntcaps < 1 :  # ntcaps = self.ntcaps
            if self.ntcaps < 1 :
                ntcaps = int(nlring / 2) + 1
                if float(ntcaps) % 2.0 < TINY: ntcaps += 1  # ensure ntcaps is odd
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Number of turns per cap in a rod {self.ntcaps} too small - reset to {ntcaps}")
                self.ntcaps = ntcaps
            else :
                ntcaps = self.ntcaps
        else :
            self.ntcaps = ntcaps
        if nturns < 1 :
            if self.nturns < 1 :
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Number of rings in a rod {nturns} too small - reset to 1")
                self.nturns = 1
            nturns = self.nturns
        else :
            self.nturns = nturns
        if rmin < TINY : rmin   = self.rint

        # flatten the fractions list if necessary
        if isinstance(frcs,list) and len(frcs) > 0:
            if isinstance(frcs[0],list):
                frcs = frcs[0]

        # start from the bottom with just one molecule and build up to the top symmetrically if possible

        # add the outer layer in the case of vesicle
        # TODO: add a double layer option like for vesicles above
        #if self.isdouble:
        #    print(f"{self.__class__.__name__}.make(outer): rmin = {rmin} "
        #          f"+ {norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3())} + {self.dmin}")
        #    ....

        # create a bottom semi-sphere cap
        alpha = 0.0    # initial rotation angle on XY plane   (azimuth)
        theta = -90.0  # initial rotation angle from XY plane (altitude)
        dthet = 180.0 / float(ntcaps - 1)
        zorg0 = -self.dmin * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 - rmin
        rminc = 0.0
        mmols = 1
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.make(cap1): "
                  f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            dzorg = rmin * sin((theta+dthet) * Degs2Rad)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=mmols,
                 mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg  # zorg0 + rmin * sin(theta * Degs2Rad)
            rminc = rmin * cos(theta * Degs2Rad)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

        # create a cylinder in the middle
        for i in range(nturns):  # -1) :
            print(f"{self.__class__.__name__}.make(tube): "
                  f"Placing {i}-th ring of {nlring} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rmin}")
            Ring(rint=rmin, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=nlring,
                 mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=self.dmin)
            zsorg = zsorg + self.dmin

        # create a top semi-sphere cap
        alpha = 0.0  # initial rotation angle on XY plane   (azimuth)
        theta += dthet
        zorg0 = self.dmin * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 + rmin * sin(theta * Degs2Rad)
        rminc = rmin * cos(theta * Degs2Rad)
        mmols = 1
        if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.make(cap2): "
                  f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            dzorg = rmin * sin((theta+dthet) * Degs2Rad)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=mmols,
                 mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg # rmin * sin(theta * Degs2Rad)
            rminc = rmin * cos(theta * Degs2Rad)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
    # end of Rod.make()

    def makeNew(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nlring: int = 0,
             ntcaps: int = 0, nturns: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False, be_verbose=False):
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        if nlring < 10 :
            if self.lnring < 10 :
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Max number of molecules per ring in a rod {nlring} too small - reset to 10")
                self.lnring = 10
            nlring = self.lnring
        else :
            self.lnring = nlring
        if ntcaps < 1 :  # ntcaps = self.ntcaps
            if self.ntcaps < 1 :
                ntcaps = int(nlring / 2) + 1
                if float(ntcaps) % 2.0 < TINY: ntcaps += 1  # ensure ntcaps is odd
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Number of turns per cap in a rod {self.ntcaps} too small - reset to {ntcaps}")
                self.ntcaps = ntcaps
            else :
                ntcaps = self.ntcaps
        else :
            self.ntcaps = ntcaps
        if nturns < 1 :
            if self.nturns < 1 :
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Number of rings in a rod {nturns} too small - reset to 1")
                self.nturns = 1
            nturns = self.nturns
        else :
            self.nturns = nturns
        if rmin < TINY : rmin   = self.rint

        # flatten the fractions list if necessary
        if isinstance(frcs,list) and len(frcs) > 0:
            if isinstance(frcs[0],list):
                frcs = frcs[0]

        # start from the bottom with just one molecule and build up to the top symmetrically if possible

        # add the outer layer in the case of vesicle
        # TODO: add a double layer option like for vesicles above
        #if self.isdouble:
        #    print(f"{self.__class__.__name__}.makeNew(outer): rmin = {rmin} "
        #          f"+ {norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3())} + {self.dmin}")
        #    ....

        # create a bottom semi-sphere cap
        alpha = 0.0    # initial rotation angle on XY plane   (azimuth)
        theta = -90.0  # initial rotation angle from XY plane (altitude)
        dthet = 180.0 / float(ntcaps - 1)
        zorg0 = -self.dmin * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 - rmin
        rminc = 0.0
        mmols = 1
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.makeNew(cap1): "
                  f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            dzorg = rmin * sin((theta+dthet) * Degs2Rad)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                 alpha=alpha, theta=theta, nmols=mmols,
                 mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg  # zorg0 + rmin * sin(theta * Degs2Rad)
            rminc = rmin * cos(theta * Degs2Rad)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

        # create a cylinder in the middle
        for i in range(nturns):  # -1) :
            print(f"{self.__class__.__name__}.makeNew(tube): "
                  f"Placing {i}-th ring of {nlring} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rmin}")
            Ring(rint=rmin, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                 alpha=alpha, theta=theta, nmols=mmols,
                 mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=self.dmin)
            zsorg = zsorg + self.dmin

        # create a top semi-sphere cap
        alpha = 0.0  # initial rotation angle on XY plane   (azimuth)
        theta += dthet
        zorg0 = self.dmin * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 + rmin * sin(theta * Degs2Rad)
        rminc = rmin * cos(theta * Degs2Rad)
        mmols = 1
        if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.makeNew(cap2): "
                  f"Placing {i}-th ring of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            dzorg = rmin * sin((theta+dthet) * Degs2Rad)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                 alpha=alpha, theta=theta, nmols=mmols,
                 mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg # rmin * sin(theta * Degs2Rad)
            rminc = rmin * cos(theta * Degs2Rad)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
    # end of Rod.makeNew()

# end of class Rod


class Lattice(object):

    """
    Class **Lattice(object)** - generates a set of molecules or molecular shapes arranged in a lattice.

    Parameters
    ----------
    nx, ny, nz : int
        Number of nodes on three primary axes
    ovec : float
        Radius-vector for the *origin* (centre) of the created 'ring'
    mols_inp : MoleculeSet
        A minimal set of *distinct* molecular species (input)
    mols_out : list
        The *final* set (list) of molecules arranged in a ring configuration in XY plane (output)
    """

    def __init__(self, nx: int = 0, ny: int = 0, nz: int = 0,
                 ovec: Vec3 = None, mols_inp: [] = None, mols_out: [] = None):
        self.nx = 1
        self.ny = 1
        self.nz = 1
        if nx > 0 : self.nx = nx
        if ny > 0 : self.ny = ny
        if nz > 0 : self.nz = nz
        self.mols_inp = mols_inp
        self.mols_out = mols_out

    def __del__(self):
        if self.mols_inp is not None: del self.mols_inp
        if self.mols_out is not None: del self.mols_out

    def make(self, gbox: [] = None, nx: int = 0, ny: int = 0, nz: int = 0,
             mols_inp: [] = None, mols_out: [] = None,
             alpha: float = 0.0, theta: float = 0.0,
             hbuf: float = 0.0, ishape: int = 6, be_verbose=False):

        mmols = sum(mols.nitems for mols in mols_inp)
        matms = sum(mol.nitems for mols in mols_inp for mol in mols)

        print(f"{self.__class__.__name__}.make(): Got {mmols} molecules of {len(mols_inp)} two species "
              f"with {matms} atoms in total ...\n")

        atoms = [a for molset in mols_inp for mol in molset.items for a in mol.items]
        atms0 = [a.getName() for a in atoms]
        axyz0 = [a.getRvec() for a in atoms]
        matms = len(atms0)

        print(f"{self.__class__.__name__}.make(): Got {matms} =?= {len(atoms)} atoms with {len(atms0)} names "
              f" and {len(axyz0)} positions ...\n")

        hbox = 0.0
        if len(gbox) > 0:
            hbox = array(gbox) * 0.5
        else:
            print(f"{self.__class__.__name__}.make(): Missing box dimensions - FULL STOP!!!\n")
            sys.exit(5)

        if nx > 0 : self.nx = nx
        if ny > 0 : self.ny = ny
        if nz > 0 : self.nz = nz

        dbx = gbox[0] / float(self.nx)
        dby = gbox[1] / float(self.ny)
        dbz = gbox[2] / float(self.nz)
        hbx = dbx / 2.0
        hby = dby / 2.0
        hbz = dbz / 2.0

        vmin = []
        imin = []
        vmax = []
        imax = []

        if abs(alpha) > TINY or abs(theta) > TINY:
            alpha = alpha * Degs2Rad  # initial rotation angle on XY plane   (azimuth)
            theta = theta * Degs2Rad  # initial rotation angle from XY plane (altitude)
            cosa = cos(alpha)
            sina = sin(alpha)
            cost = cos(theta)
            sint = sin(theta)

            vmin, imin = get_mins(axyz0)
            vmax, imax = get_maxs(axyz0)

            print(f"{self.__class__.__name__}.make(): Box(xyz) = {gbox}")
            print(f"{self.__class__.__name__}.make(): Hbx(xyz) = {hbox}")
            print(f"{self.__class__.__name__}.make(): Min(xyz) = {vmin} @ {imin}")
            print(f"{self.__class__.__name__}.make(): Max(xyz) = {vmax} @ {imax}\n")

            mint = imin[2]
            mext = imax[2]

            vec0 = array(axyz0[mext]) - array(axyz0[mint])  # the primary alignment vector for molecule
            vec2 = array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
            rotM = vec0.getMatrixAligningTo(vec2)  # rotation matrix to align vec0 || vec2 (no scaling)

            # the 'origin' is midway between the tips
            vorg = (array(axyz0[mext]) + array(axyz0[mint])) * 0.5

            # place the read-in molecule(s) in correct orientation
            for i in range(matms) :
                vec1 = array(axyz0[i]) #-vorg
                vec3 = dot(rotM,vec1)
                diff = norm(vec1) - norm(vec3)
                if diff*diff > TINY :
                   print(f"{self.__class__.__name__}.make(): Vector diff upon rotation ({i}) = {diff}\n")
                axyz0[i] = list(vec3)

        vmin, imin = get_mins(axyz0)
        vmax, imax = get_maxs(axyz0)

        print(f"{self.__class__.__name__}.make(): Box(xyz) = {gbox}")
        print(f"{self.__class__.__name__}.make(): Hbx(xyz) = {hbox}")
        print(f"{self.__class__.__name__}.make(): Min(xyz) = {vmin} @ {imin}")
        print(f"{self.__class__.__name__}.make(): Max(xyz) = {vmax} @ {imax}\n")

        # put first COM in the box origin (i.e. subtract from all the coordinates)

        vcom = array([0.0, 0.0, 0.0])
        for i in range(matms):
            vcom += array(axyz0[i])
        vcom = vcom / float(matms)

        for i in range(matms):
            axyz0[i][0] = axyz0[i][0] - vcom[0]
            axyz0[i][1] = axyz0[i][1] - vcom[1]
            axyz0[i][2] = axyz0[i][2] - vcom[2]

        vmin, imin = get_mins(axyz0)
        vmax, imax = get_maxs(axyz0)

        cbox = array([vmax[0] - vmin[0] + hbuf, vmax[1] - vmin[1] + hbuf, vmax[2] - vmin[2] + hbuf])
        lbox = array([cbox[0] * float(self.nx), cbox[1] * float(self.ny), cbox[2] * float(self.nz)])

        gbox[0] = lbox[0]
        gbox[1] = lbox[1]
        gbox[2] = lbox[2]

        print(f"{self.__class__.__name__}.make(): Lbox(xyz) = {list(lbox)}")
        print(f"{self.__class__.__name__}.make(): Cbox(xyz) = {list(cbox)}")
        print(f"{self.__class__.__name__}.make(): Min(xyz) = {vmin} @ {imin}")
        print(f"{self.__class__.__name__}.make(): Max(xyz) = {vmax} @ {imax}\n")

        mmols = len(mols_inp)

        # generate the lattice
    
        if abs(ishape) == 6:
    
            dxyz = array(-(lbox - cbox) * 0.5)
            for i in range(self.nx):
                dxyz[0] += cbox[0]
                dxyz[1] = -(lbox[1] - cbox[1]) * 0.5
                for j in range(self.ny):
                    dxyz[1] += cbox[1]
                    dxyz[2] = -(lbox[2] - cbox[2]) * 0.5
                    for k in range(self.nz):
                        dxyz[2] += cbox[2]
                        l = 0
                        #for m in range(len(mols_inp)):
                        for m in range(mmols):
                            if m >= len(mols_out):
                                mols_out.append(MoleculeSet(m, 0,
                                                            sname=mols_inp[m].name,
                                                            stype='output'))
                            for n in range(len(mols_inp[m])):
                                mlast = len(mols_out[m])
                                mols_out[m].addItem(Molecule(mindx=mlast,
                                                             aname=mols_inp[m][n].name,
                                                             atype='output'))
                                matms = mols_inp[m][0].nitems
                                for ia in range(matms):
                                    #l += 1
                                    mols_out[m].items[mlast].addItem(
                                        Atom(aname=mols_inp[m][n][ia].name,
                                             atype=mols_inp[m][n][ia].type,
                                             aindx=ia,
                                             #arvec=list(array(mols_inp[m][n][ia].getRvec() + dxyz))))
                                             arvec=list(array(axyz0[l]) + dxyz)))
                                    l += 1

            if ishape < 0:
                dxyz = array(-lbox * 0.5)
                for i in range(self.nx):
                    dxyz[0] += cbox[0]
                    dxyz[1] = -lbox[1] * 0.5
                    for j in range(self.ny):
                        dxyz[1] += cbox[1]
                        dxyz[2] = -lbox[2] * 0.5
                        for k in range(self.nz):
                            dxyz[2] += cbox[2]
                            l = 0
                            #for m in range(len(mols_inp)):
                            for m in range(mmols):
                                if m >= len(mols_out):
                                    mols_out.append(MoleculeSet(m, 0,
                                                                sname=mols_inp[m].name,
                                                                stype='output'))
                                for n in range(len(mols_inp[m])):
                                    mlast = len(mols_out[m])
                                    mols_out[m].addItem(Molecule(mindx=mlast,
                                                                 aname=mols_inp[m][n].name,
                                                                 atype='output'))
                                    matms = mols_inp[m][0].nitems
                                    for ia in range(matms):
                                        #l += 1
                                        mols_out[m].items[mlast].addItem(
                                            Atom(aname=mols_inp[m][n][ia].name,
                                                 atype=mols_inp[m][n][ia].type,
                                                 aindx=ia,
                                                 #arvec=list(array(mols_inp[m][n][ia].getRvec() + dxyz))))
                                                 arvec=list(array(axyz0[l]) + dxyz)))
                                        l += 1

        else:
    
            cos30 = 0.866025403784
    
            cell = min(cbox)
            cbox[0] = cell
            cbox[1] = cell
            cbox[2] = cell
            lbox = array([cbox[0]*float(self.nx), cbox[1]*float(self.ny)*cos30, cbox[2]*float(self.nz)*cos30])
    
            gbox[0] = lbox[0]
            gbox[1] = lbox[1]
            gbox[2] = lbox[2]
    
            dxyz = array(-cbox * 0.5)
    
            dxyz[2] = -cbox[2] * cos30 * 0.5
            for k in range(self.nz):
                dxyz[2] += cbox[2] * cos30
                dxyz[1] = -cbox[1] * cos30 * 0.5
                dx = 0.0
                nyd = k % 2
                if nyd == 0:
                    dxyz[1] += cbox[1] * cos30 / 3.0  # *0.25
                    # dx = cbox[0]*0.25
                else:
                    dxyz[1] -= cbox[1] * cos30 / 3.0  # *0.25
                    # dx = -cbox[0]*0.25
                for j in range(self.ny):
                    dxyz[1] += cbox[1] * cos30
    
                    dxyz[0] = -cbox[0] * 0.5
                    nxd = j % 2
                    if nxd == 0:
                        dxyz[0] += cbox[0] * 0.25
                    else:
                        dxyz[0] -= cbox[0] * 0.25
                    for i in range(self.nx):  # range(self.nx+nxd) :
                        dxyz[0] += cbox[0]
    
                        l = 0
                        #for m in range(len(mols_inp)):
                        for m in range(mmols):
                            if m >= len(mols_out):
                                mols_out.append(MoleculeSet(m, 0,
                                                            sname=mols_inp[m].name,
                                                            stype='output'))
                            for n in range(len(mols_inp[m])):
                                mlast = len(mols_out[m])
                                mols_out[m].addItem(Molecule(mindx=mlast,
                                                             aname=mols_inp[m][n].name,
                                                             atype='output'))
                                matms = mols_inp[m][0].nitems
                                for ia in range(matms):
                                    #l += 1
                                    mols_out[m].items[mlast].addItem(
                                        Atom(aname=mols_inp[m][n][ia].name,
                                             atype=mols_inp[m][n][ia].type,
                                             aindx=ia,
                                             #arvec=list(array(mols_inp[m][n][ia].getRvec() + dxyz))))
                                             arvec = list(array(axyz0[l]) + dxyz)))
                                    l += 1

    # end Lattice.make(...)

# end of class Lattice()


