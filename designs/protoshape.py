"""
.. module:: protoshape
   :platform: Linux - tested, Windows - not tested
   :synopsis: classes for generating molecular shapes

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

from math import sqrt, sin, cos  #, acos
from numpy import array, dot, random  #, ndarray, cross, double
from numpy.linalg import norm

from original.globals import TINY, DMIN, Pi, TwoPi, InvM1, mnmol  #, BUFF
from original.functions import vec_align_matrix
from stage.protovector import Vec3
from stage.protoatom import Atom, Molecule, MoleculeSet


class Ring(object):
    """
    **Molecular ring** - a set of molecules arranged in a 'ring' configuration.

    Parameters
    ----------
    nmols : int
        Number of molecules in a ring
    rint : float
        Radius of the *interior* circle on which each molecule's 'bone' *internal* atoms are placed
    ovec : float
        Radius-vector for the *origin* (centre) of the created 'ring'
    mols_inp : MoleculeSet
        A minimal set of *distinct* molecular species (input)
    mols_out : list
        The *final* set (list) of molecules arranged in a ring configuration in XY plane (output)

    """

    def __init__(self, nmols: int = 0, rint: float = 0.0,
                 ovec: Vec3 = None, mols_inp: MoleculeSet = None, mols_out: [] = None):
        self.nmols = nmols
        self.rint  = rint
        self.rvorg = ovec
        self.mols_inp = mols_inp
        self.mols_out = mols_out

    def __del__(self):
        if self.mols_inp is not None: del self.mols_inp
        if self.mols_out is not None: del self.mols_out

    #! decrecated !#
    # AB: keeping this method (for the time being) only for reference
    def shape(self, rint: float = 0.0, alpha: int = 0.0, theta: int = 0.0,
              nmols: int = 0, mols_inp: MoleculeSet = None, mols_out: [] = None,
              is_invert = False, is_pinned = False):
        """
        Old variant of the **make** method (deprecated - to be removed)
        """
        # use internal references to molecule sets
        if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        if nmols < 1 :
            if self.nmols < 1 :
                print(f"{self.__class__.__name__}.shape(): number of molecules in a ring {nmols} too small - "
                      f"reset to 1")
                self.nmols = 1
            nmols = self.nmols
        else :
            self.nmols = nmols
        rmin = rint
        arad = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)  [radians]
        trad = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)
        rvec = []
        rmax = 0.0

        # matms = len(atms0)
        # matms = mnatm[0]
        mmols = len(mols_inp)  # mnmol[0]
        for m in range(mmols):

            matms = len(mols_inp[m].items)  # mnatm[m]

            mint = mols_inp[m].bone_end  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            mext = mols_inp[m].bone_beg  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            if is_invert:
                mint = mols_inp[m].bone_beg
                mext = mols_inp[m].bone_end

            mmint = mint
            mmext = mext

            #! deprecated !#
            masum = 0
            # if m > 0:
            #     atms1.append([])
            #     axyz1.append([] * 3)

            print("gen_ring(): aligning molecule " + str(m) + " '" + str(mols_inp[m].name) + "' of " +
                  str(len(mols_inp[m].items)) + " atoms starting at " + str(masum) +
                  "; mint = " + str(mmint) + ", mext = " + str(mmext))

            print("gen_ring(): Using mols_inp(" + str(m) + ") of " + str(len(mols_inp[m].items)) +
                  " item(s) x " + str(len(mols_inp[m].items[0].rvec)) + "\n")

            # print("gen_ring(): Using atms0(" + str(m) + ") of " + str(len(atms0[m])) + " item(s) & axyz0(" + str(
            #     m) + ") of " + str(len(axyz0[m])) + \
            #       " item(s) x " + str(len(axyz0[m][0])) + "\n")

            # vorg = array(axyz0[m][mmint])
            # vec0 = array(axyz0[m][mmext]) - vorg  # array(axyz0[mint]) # the primary alignment vector for molecule
            vorg = mols_inp[m].items[mmint].rvec.arr3()
            vec0 = mols_inp[m].items[mmext].rvec.arr3() - vorg  # array(axyz0[mint]) # the primary alignment vector for molecule

            rvec.append(norm(vec0))
            if rmax < rvec[len(rvec) - 1]:
                rmax = rvec[len(rvec) - 1]

            vec2 = array([1.0, 0.0, 0.0])  # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
            rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

            pmax = 0.0
            vmax = array([0.0, 0.0, 0.0])
            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - vorg
                vec1 = mols_inp[m].items[i + masum].rvec.arr3() - vorg
                vec2 = dot(rotM, vec1)
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
                # find the max deviation from the OX axis
                pox2 = vec2[1]**2 + vec2[2]**2
                if pox2 > pmax:
                    pmax = pox2
                    vmax[1] = vec2[1]
                    vmax[2] = vec2[2]

            # cos / sin of rotation angle towards OZ
            cmax = dot(vmax, [0.0, 0.0, 1.0]) / norm(vmax)
            smax = sqrt(1.0 - cmax**2)
            rotM = array([[1.0, 0.0, 0.0], [0.0, cmax, -smax], [0.0, smax, cmax]])

            # rotate molecule so its max 'thickness' is in XZ plane
            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - vorg
                vec1 = mols_inp[m].items[i + masum].rvec.arr3() - vorg
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
                mols_inp[m].items[i + masum].setRvec(list(vec2))
                # axyz0[m][i + masum] = list(vec2)

            # place the first molecule in correct orientation

            # vorg = array(axyz0[m][mmint])
            # vec0 = array(axyz0[m][mmext]) - array(axyz0[m][mmint])
            vorg = mols_inp[m].items[mmint].rvec.arr3()
            vec0 = mols_inp[m].items[mmext].rvec.arr3() - vorg  # array(axyz0[mint]) # the primary alignment vector for molecule

            vec2 = array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
            rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - vorg
                vec1 = mols_inp[m].items[i + masum].rvec.arr3() - vorg
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
                mols_inp[m].items[i + masum].setRvec(list(vec2))
                # axyz0[m][i + masum] = list(vec2)

            vorg = mols_inp[m].items[mmint].rvec.arr3()
            # vorg = array(axyz0[m][mmint])

            # vec0 = array(axyz0[m][mmext])-vorg  #array(axyz0[m][mmint])
        # END OF for m in range(mmols):

        # debugging: output a single molecules sample
        # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
        #              resname='SDS', resid=1, start=0, ntot=matms)

        # generate the shape (ring/disk)

        natms = 0

        dphi = TwoPi / float(nmols)

        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if self.rvorg is not None:
            vecz = self.rvorg.arr3()  # array([0.0, 0.0, zshift])

        # rotation angle in the XY plane
        aphi0 = 0.0

        mlast = 0
        # the loop produces one ring (disk) of molecules (each rotated around Z axis)
        for k in range(nmols):

            aphi = aphi0 + float(k) * dphi
            m = 0
            if mmols > 1:
                m = random.randint(mmols)

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            #! deprecated !#
            # if float(natms) % 2.0 > 0.0 :
            # #if natms % 2 > 0 :
            #     m = 1
            # else :
            #     m = 0

            mint = mols_inp[m].bone_end  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            mext = mols_inp[m].bone_beg  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            if is_invert:
                mint = mols_inp[m].bone_beg
                mext = mols_inp[m].bone_end

            mmint = mint
            mmext = mext

            #! deprecated !#
            masum = 0
            # if m > 0 :
            #     masum = sum(mnatm[0:m])
            #     mmint = mmint + masum
            #     mmext = mmext + masum

            # vorg = array(axyz0[m][mmint])
            # rvec = norm(vec0)

            # shift vector along radial direction + Z-shift
            #if is_invert:
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rmax - rvec[m]) + vecz
            #else:
            #    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rmax - rvec[m] - DMIN * 0.5) + vecz

            # merely rotate about Z axis
            cosa = cos(aphi + alpha)
            sina = sin(aphi + alpha)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

            if is_pinned:
                # vec1 = array(axyz0[m][masum]) - array(axyz0[m][mmint])  # vorg
                vec1 = mols_inp[m].items[masum].rvec.arr3() - mols_inp[m].items[mmint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                vec1 = vec2 + vec0
                if is_invert:
                    if (vec1[0]**2 + vec1[1]**2 < 7.29) or (vec1[0]**2 + vec1[2]**2 < 7.29) or (
                            vec1[1]**2 + vec1[2]**2 < 7.29):
                        continue
                else:
                    if (vec1[0]**2 + vec1[1]**2 < 9.0) or (vec1[0]**2 + vec1[2]**2 < 9.0) or (
                            vec1[1]**2 + vec1[2]**2 < 9.0):
                        continue

            mnmol.append(m)

            matms = len(mols_inp[m].items)  # mnatm[m]

            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - array(axyz0[m][mmint])  # vorg
                vec1 = mols_inp[m].items[i + masum].rvec.arr3() - mols_inp[m].items[mmint].rvec.arr3()
                vec2 = dot(rotM, vec1)

                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")

                # add new molecule to the output
                #axyz1[m].append(list(vec2 + vec0))
                #atms1[m].append(atms0[m][i + masum])
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m].items[i + masum].name, atype=mols_inp[m].items[i + masum].type,
                         aindx=natms, arvec=list(vec2 + vec0)))
                natms += 1
    # end of Ring.shape()

    def make(self, rint: float = 0.0, alpha: float = 0.0, theta: float = 0.0,
             nmols: int = 0, mols_inp: MoleculeSet = None, mols_out: [] = None,
             is_flatxz=False, is_invert = False, is_pinned = False):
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
        if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        if nmols < 1 :
            if self.nmols < 1 :
                print(f"{self.__class__.__name__}.make(): number of molecules in a ring {nmols} too small - "
                      f"reset to 1")
                self.nmols = 1
            nmols = self.nmols
        else :
            self.nmols = nmols
        # internal radius of a ring / disk = distance from the origin to the centre of the nearest 'bone' atom
        rmin = self.rint
        if rint > 0.0: rmin = rint
        arad = alpha * Pi / 180.0  # initial rotation angle on XY plane     (azimuth)  [radians]
        trad = theta * Pi / 180.0  # initial rotation angle out of XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)
        tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
        rblen = []   # 'bone' length(s) for input molecule(s)
        rbmax = 0.0  # max 'bone' length amongst input molecule(s)
        mmols = len(mols_inp)
        for m in range(mmols):
            mols_inp[m].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert, be_verbose=True)
            rblen.append(norm(mols_inp[m].getBoneRvecIntToExt()))
            if rbmax < rblen[m]: rbmax = rblen[m]
        # END OF for m in range(mmols):
        # generate the shape (ring/disk)
        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if isinstance(self.rvorg, Vec3): vecz = self.rvorg.arr3()  # array([0.0, 0.0, zshift])
        dphi = TwoPi / float(nmols)
        # rotation angle in the XY plane
        aphi0 = 0.0
        natms = 0
        # the loop produces one ring (disk) of molecules (each rotated around Z axis)
        for k in range(nmols):
            aphi = aphi0 + float(k) * dphi
            m = 0
            if mmols > 1: m = random.randint(mmols)
            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            mint = mols_inp[m].bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            # mext = mols_inp[m].bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            # shift vector along radial direction + Z-shift
            #if is_invert:
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rbmax - rblen[m]) + vecz
            #else:
            #    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rbmax - rblen[m] - DMIN * 0.5) + vecz
            # merely rotate about Z axis
            cosa = cos(aphi + alpha)
            sina = sin(aphi + alpha)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])
            if is_pinned:
                vec1 = mols_inp[m].items[0].rvec.arr3() - mols_inp[m].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                vec1 = vec2 + vec0
                #AB: ad hoc implementation for now
                if is_invert:
                    if (vec1[0]**2 + vec1[1]**2 < 7.29) or (vec1[0]**2 + vec1[2]**2 < 7.29) \
                        or (vec1[1]**2 + vec1[2]**2 < 7.29): continue
                else:
                    if (vec1[0]**2 + vec1[1]**2 < 9.0) or (vec1[0]**2 + vec1[2]**2 < 9.0) \
                        or (vec1[1]**2 + vec1[2]**2 < 9.0): continue
            mnmol.append(m)
            matms = len(mols_inp[m].items)  # mnatm[m]
            for i in range(matms):
                vec1 = mols_inp[m].items[i].rvec.arr3() - mols_inp[m].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
                # add new molecule to the output
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m].items[i].name, atype=mols_inp[m].items[i].type,
                         aindx=natms, arvec=list(vec2 + vec0)))
                natms += 1
    # end of Ring.make()

# end of class Ring


class Ball(Ring):
    """
    **Molecular ball** - a set of molecules arranged in a 'ball' configuration (a.k.a. spherical micelle).

    Note
    ----
    As a derivative of the 'Ring' class, the 'Ball' class inherits the properties of the 'Ring'
    and extends it with extra features (so refer also to the 'Ring' class):

    Parameters
    ----------
    isvesicle : bool
        **True** redefines the 'Ball' as a spherical *vesicle* rather than a micelle
    nturns : int
        Number of circular turns, i.e. stacked rings, making up a ball

    Note
    ----
    If ``nturns`` = 0 (or not specified), its value is determined automatically in
    `Ball.make()` method, based on ``self.nmols`` - the number of molecules fitting on the 'equatorial ring'.

    """

#    ``isvesicle`` - the flag that redefines the 'Ball' as a spherical vesicle rather than a micelle
#
#    ``nturns`` - the number of circular turns, i.e. stacked rings, making up a ball;
#    consequently, a ball containing a single turn is equivalent to a ring configuration

    # def __init__(self, nturns: int = 1, rint: float = 0.0, ovec: Vec3 = None,
    #              mols_inp=None, mols_out=None):
    def __init__(self, isvesicle=False, nturns: int = 0, *args, **keys):
        self.nturns = nturns
        self.isvesicle = isvesicle
        super(Ball, self).__init__(*args, **keys)

    def __del__(self):
        super(Ball, self).__del__()

    def make(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nturns: int = 0,
             nmols: int = 0, mols_inp: MoleculeSet = None, mols_out: [] = None,
             is_flatxz=False, is_invert = False, is_pinned = False):
        # use internal references to molecule sets
        if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list):        mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        #if nturns < 1 : nturns = self.nturns
        if nmols < 10 :
            if self.nmols < 10 :
                print(f"{self.__class__.__name__}.make(): "
                      f"max number of molecules per ring in a ball {nmols} too small - "
                      f"reset to 10")
                self.nmols = 10
            nmols = self.nmols
        else :
            self.nmols = nmols
        if nturns < 1 :  # nturns = self.nturns
            if self.nturns < 1 :
                nturns = int(nmols / 2) + 1
                #if float(nturns) % 2.0 < TINY: nturns += 1  # ensure nturns is odd
                print(f"{self.__class__.__name__}.make(): "
                      f"number of turns in a ball {self.nturns} too small - "
                      f"reset to {nturns}")
                self.nturns = nturns
            else :
                nturns = self.nturns
        else :
            self.nturns = nturns
        if rmin < TINY : rmin = self.rint
        # start from the bottom with just one molecule and build up to the top symmetrically if possible
        zsorg = -rmin
        alpha = 0.0    # initial rotation angle of molecule bones on XY plane   (azimuth)
        theta = -90.0  # initial rotation angle of molecule bones from XY plane (altitude)
        dthet = 180.0 / float(nturns - 1)  # increment of theta between turns
        rminc = 0.0
        mmols = 1
        for i in range(nturns):
            print(f"{self.__class__.__name__}.make(): "
                  f"placing {i}-th disk of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            Ring(rint=rminc, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned)
            theta += dthet
            zsorg = rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TwoPi * rminc / DMIN)
        # add the outer layer in the case of vesicle
        if self.isvesicle:
            rmin = rmin + norm(mols_inp[0].getBoneRvecIntToExt().arr3()) + DMIN*0.5
            nmols  = int(rmin * TwoPi / DMIN)
            nturns = int(nmols / 2) + 1
            alpha = 0.0    # initial rotation angle on XY plane   (azimuth)
            theta = -90.0  # initial rotation angle from XY plane (altitude)
            dthet = 180.0 / float(nturns - 1)
            zsorg = -rmin
            rminc = 0.0
            mmols = 1
            for i in range(nturns):
                print(f"{self.__class__.__name__}.make(): placing {i}-th disk of {mmols} mols at zorg = {zsorg}, "
                      f"theta = {theta}, rmin = {rminc}")
                Ring(rint=rminc, ovec=Vec3(0.0, 0.0, zsorg)).make(
                    alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out,
                    is_flatxz=is_flatxz, is_invert=(not is_invert), is_pinned=is_pinned)
                theta += dthet
                zsorg = rmin * sin(theta * Pi / 180.0)
                rminc = rmin * cos(theta * Pi / 180.0)
                mmols = 1
                if rminc > TINY: mmols = int(TwoPi * rminc / DMIN)
    # end of Ball.make()

# end of class Ball


class Rod(Ring):
    """
    **Molecular rod** - a set of molecules arranged in a 'rod' configuration (a.k.a. cylindrical micelle).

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

#    ``nturns`` - the number of circular turns, i.e. stacked rings, making up the cylindrical body of a rod;
#
#    ``ntcaps`` - the number of turns, i.e. stacked rings (with reducing radius), for the caps of a rod;
#    consequently, a rod containing a single turn is equivalent to a ball configuration

    def __init__(self, ntcaps: int = 0, nturns: int = 0, *args, **keys):
        self.ntcaps = ntcaps
        self.nturns = nturns
        super(Rod, self).__init__(*args, **keys)

    def __del__(self):
        super(Rod, self).__del__()

    def make(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nmols: int = 0,
             ntcaps: int = 0, nturns: int = 0,
             mols_inp: MoleculeSet = None, mols_out: [] = None, is_flatxz=False, is_invert = False, is_pinned = False):
        # use internal references to molecule sets
        if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        if nmols < 10 :
            if self.nmols < 10 :
                print(f"{self.__class__.__name__}.make(): number of molecules per ring in a rod {nmols} too small - "
                      f"reset to 10")
                self.nmols = 10
            nmols = self.nmols
        else :
            self.nmols = nmols
        if ntcaps < 1 :  # ntcaps = self.ntcaps
            if self.ntcaps < 1 :
                ntcaps = int(nmols / 2) + 1
                if float(ntcaps) % 2.0 < TINY: ntcaps += 1  # ensure ntcaps is odd
                print(f"{self.__class__.__name__}.make(): number of turns per cap in a rod {self.ntcaps} too small - "
                      f"reset to {ntcaps}")
                self.ntcaps = ntcaps
            else :
                ntcaps = self.ntcaps
        else :
            self.ntcaps = ntcaps
        if nturns < 1 :
            if self.nturns < 1 :
                print(f"{self.__class__.__name__}.make(): number of rings in a rod {nturns} too small - reset to 1")
                self.nturns = 1
            nturns = self.nturns
        else :
            self.nturns = nturns
        if rmin < TINY : rmin   = self.rint
        # start from the bottom with just one molecule and build up to the top symmetrically if possible
        # create a bottom semi-sphere cap
        alpha = 0.0    # initial rotation angle on XY plane   (azimuth)
        theta = -90.0  # initial rotation angle from XY plane (altitude)
        dthet = 180.0 / float(ntcaps - 1)
        zorg0 = -DMIN * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 - rmin
        rminc = 0.0
        mmols = 1
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.make(): placing {i}-th disk of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            Ring(rint=rminc, ovec=Vec3(0.0, 0.0, zsorg),
                 mols_inp=mols_inp, mols_out=mols_out).make(
                 alpha=alpha, theta=theta, nmols=mmols,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned)
            theta += dthet
            zsorg = zorg0 + rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TwoPi * rminc / DMIN)

        # create a cylinder in the middle
        for i in range(nturns):  # -1) :
            print(f"{self.__class__.__name__}.make(1): placing {i}-th disk of {nmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rmin}")
            Ring(rint=rminc, ovec=Vec3(0.0, 0.0, zsorg),
                 mols_inp=mols_inp, mols_out=mols_out).make(
                 alpha=alpha, theta=theta, nmols=nmols,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned)
            zsorg = zsorg + DMIN
        # create a top semi-sphere cap
        alpha = 0.0  # initial rotation angle on XY plane   (azimuth)
        theta += dthet
        zorg0 = DMIN * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 + rmin * sin(theta * Pi / 180.0)
        rminc = rmin * cos(theta * Pi / 180.0)
        mmols = 1
        if rminc > TINY: mmols = int(TwoPi * rminc / DMIN)
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.make(): placing {i}-th disk of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            # gen_disk(gbox, atms_inp, axyz_inp, atms_out, axyz_out, rminc, mext, mint, mmols, \
            #          1, 0, alpha, theta, zsorg, 0)
            Ring(rint=rminc, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned)
            theta += dthet
            zsorg = zorg0 + rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TwoPi * rminc / DMIN)
    # end of Rod.make()

# end of class Rod

