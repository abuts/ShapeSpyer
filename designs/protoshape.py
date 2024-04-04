"""
.. module:: protoshape
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction classes for generating molecular structures in various shapes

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
__version__ = "0.1.5 (Beta)"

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

import sys
from math import sqrt, sin, cos, acos, asin
from numpy import arange, array, dot, random  #, cross, double
from numpy.linalg import norm

from basics.globals import TINY, Pi, TwoPi, InvM1
from basics.functions import vec_align_matrix, get_mins, get_maxs
from stage.protovector import Vec3
from stage.protospecies import Atom, Molecule, MoleculeSet
from ioports.iopdb import *

class Bilayer (object):

    """
    Class **Bilayer(object)** - generates a set of molecules arranged in a 'bilayer' configuration.

    Parameters
    ----------
    nside : int
        Number of molecules on each side of the bilayer
    mols_inp : MoleculeSet
        A minimal set of *distinct* molecular species (input)
    mols_out : list
        The *final* set (list) of molecules arranged in a bilayer configuration in XY plane (output)

    """

    def __init__(self, nside: int = 0, #Vec3 = None,
                 mols_inp: [] = None, mols_out: [] = None):
        self.nside = nside
        self.mols_inp = mols_inp
        self.mols_out = mols_out

    def __del__(self):
        if self.mols_inp is not None: del self.mols_inp
        if self.mols_out is not None: del self.mols_out

    def make(self, nside: int = 0, mols_inp: [] = None, mols_out: [] = None):
        """
        Takes a minimal set of distinct molecules as input and populates a Bilayer object (``self``)
        with molecules placed accordingly.

        :param nside: as above
        :param mols_inp: as above
        :param mols_out: as above
        :return: None (``mols_out = self.mols_out``)
        """
        # use internal references to molecule sets

        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        if isinstance(self.nside, int): nside = self.nside

        # create upper monolayer from single molecule input
        self.create_monolayer(nside, mols_inp, mols_out, 10.000)

        # VL: rotate initial molecule
        # VL: populate the input for the lower monolayer by rotating the 
        # VL: initial input around the x axis
        mols_inp_rotated = mols_inp
        for i in range (len(mols_inp_rotated[0][0])):
            vec0 = mols_inp_rotated[0][0].items[i].rvec
            rotation_matrix = array([[1, 0, 0],
                               [0, -1, 0],
                               [0, 0, -1]])
            vec2 = dot(vec0, rotation_matrix)

            # shift 5 Angstrom along x and y to avoid clashes
            vec_shift_xy = [5.000, 5.000, 0]
            vec3 = Vec3.__add__(vec2, vec_shift_xy)
            vec3 = list(vec3)

            # VL: shift -15 Angstrom along z to get the two monolayers
            # VL: closer to each other
            vec_shift_z = [0, 0, -15.000]
            vec4 = Vec3.__add__(vec3, vec_shift_z)

            # assign the new values to the new input
            mols_inp_rotated[0][0].items[i].rvec = vec4

        # create lower monolayer
        self.create_monolayer(nside, mols_inp_rotated, mols_out, 10.000)

    # end of make()

    def create_monolayer(self, nside, mols_inp, mols_out, d = 10.000):

        mmols = len(mols_inp)
        natms = 0
        for m in range(mmols):
               for n in mols_inp[m]:
                   matms = len(n.items)

        for k in range(nside): # iterate over molecules on each side of the monolayer
            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            for i in range(matms):
                vec0 = mols_inp[m][0].items[i].rvec
                # replicate over x 
                vec1 = Vec3([(k+1)*d, 0, 0])
                v0 = Vec3(vec0)
                vec2 = Vec3.__add__(v0, vec1)
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m][0].items[i].name, atype=mols_inp[m][0].items[i].type,
                         aindx=natms, arvec=[vec2[0][0], vec2[0][1], vec2[0][2]]))
                natms += 1

            for k1 in range (nside-1): # expand along y
                    mlast = len(mols_out[m].items)
                    mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))
                    for i in range(matms):
                        vec0 = mols_inp[m][0].items[i].rvec
                        # replicate all the molecules in x over y  
                        vec1 = Vec3([(k+1)*d, (k1+1)*d, 0])
                        v0 = Vec3(vec0)
                        vec2 = Vec3.__add__(v0, vec1)
                        mols_out[m].items[mlast].addItem(
                             Atom(aname=mols_inp[m][0].items[i].name, atype=mols_inp[m][0].items[i].type,
                                 aindx=natms, arvec=[vec2[0][0], vec2[0][1], vec2[0][2]]))
                    natms += 1
    # end of create_monolayer

# end of class Bilayer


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

    #! decrecated !#
    # AB: keeping this method (for the time being) only for reference
    def shape(self, rint: float = 0.0, alpha: int = 0.0, theta: int = 0.0,
              nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
              is_invert = False, is_pinned = False):
        """
        Old variant of the **make** method (deprecated - to be removed)
        """
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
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

        mmols = len(mols_inp)
        for m in range(mmols):
          for n in range(len(mols_inp[m])):

            matms = len(mols_inp[m][n].items)

            mint = mols_inp[m][n].bone_end  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            mext = mols_inp[m][n].bone_beg  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            if is_invert:
                mint = mols_inp[m][n].bone_beg
                mext = mols_inp[m][n].bone_end

            mmint = mint
            mmext = mext

            #! deprecated !#
            masum = 0

            print("gen_ring(): aligning molecule " + str(m) + " '" + str(mols_inp[m][n].name) + "' of " +
                  str(len(mols_inp[m][n].items)) + " atoms starting at " + str(masum) +
                  "; mint = " + str(mmint) + ", mext = " + str(mmext))

            print("gen_ring(): Using mols_inp(" + str(m) + ") of " + str(len(mols_inp[m][n].items)) +
                  " item(s) x " + str(len(mols_inp[m][n].items[0].rvec)) + "\n")

            # print("gen_ring(): Using atms0(" + str(m) + ") of " + str(len(atms0[m])) + " item(s) & axyz0(" + str(
            #     m) + ") of " + str(len(axyz0[m])) + \
            #       " item(s) x " + str(len(axyz0[m][0])) + "\n")

            # vorg = array(axyz0[m][mmint])
            # vec0 = array(axyz0[m][mmext]) - vorg  # array(axyz0[mint]) # the primary alignment vector for molecule
            vorg = mols_inp[m][n].items[mmint].rvec.arr3()
            vec0 = mols_inp[m][n].items[mmext].rvec.arr3() - vorg  # array(axyz0[mint]) # the primary alignment vector for molecule

            rvec.append(norm(vec0))
            if rmax < rvec[len(rvec) - 1]:
                rmax = rvec[len(rvec) - 1]

            vec2 = array([1.0, 0.0, 0.0])  # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
            rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

            pmax = 0.0
            vmax = array([0.0, 0.0, 0.0])
            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - vorg
                vec1 = mols_inp[m][n].items[i + masum].rvec.arr3() - vorg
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
                vec1 = mols_inp[m][n].items[i + masum].rvec.arr3() - vorg
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
                mols_inp[m][n].items[i + masum].setRvec(list(vec2))
                # axyz0[m][i + masum] = list(vec2)

            # place the first molecule in correct orientation

            # vorg = array(axyz0[m][mmint])
            # vec0 = array(axyz0[m][mmext]) - array(axyz0[m][mmint])
            vorg = mols_inp[m][n].items[mmint].rvec.arr3()
            vec0 = mols_inp[m][n].items[mmext].rvec.arr3() - vorg  # array(axyz0[mint]) # the primary alignment vector for molecule

            vec2 = array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
            rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - vorg
                vec1 = mols_inp[m][n].items[i + masum].rvec.arr3() - vorg
                vec2 = dot(rotM, vec1)
                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
                mols_inp[m][n].items[i + masum].setRvec(list(vec2))
                # axyz0[m][i + masum] = list(vec2)

            vorg = mols_inp[m][n].items[mmint].rvec.arr3()
            # vorg = array(axyz0[m][mmint])

            # vec0 = array(axyz0[m][mmext])-vorg  #array(axyz0[m][mmint])
        # END OF for m in range(mmols):

        # debugging: output a single molecules sample
        # write_mol_gro('config-2b_disc_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
        #              resname='SDS', resid=1, start=0, ntot=matms)

        # generate the shape (ring/disc)

        natms = 0

        dphi = TwoPi / float(nmols)

        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if self.rvorg is not None:
            vecz = self.rvorg.arr3()  # array([0.0, 0.0, zshift])

        # rotation angle in the XY plane
        aphi0 = 0.0

        #if len(frcs) > 0: frcs = frcs[0]
        mplace = len(frcs)
        mlast = 0
        # the loop produces one ring (disc) of molecules (each rotated around Z axis)
        for k in range(nmols):

            aphi = aphi0 + float(k) * dphi
            m = 0
            if mplace > 1:
                frnd = random.random()
                while frnd > frcs[m]:
                    m += 1

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            #! deprecated !#
            # if float(natms) % 2.0 > 0.0 :
            # #if natms % 2 > 0 :
            #     m = 1
            # else :
            #     m = 0

            mint = mols_inp[m][0].getBoneInt()  # .bone_end  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            mext = mols_inp[m][0].getBoneExt()  # .bone_beg  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            if is_invert:
                mint = mols_inp[m][0].getBoneExt()  # .bone_beg
                mext = mols_inp[m][0].getBoneInt()  # .bone_end

            mmint = mint
            mmext = mext

            #! deprecated !#
            masum = 0

            # vorg = array(axyz0[m][mmint])
            # rvec = norm(vec0)

            # shift vector along radial direction + Z-shift
            #if is_invert:
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rmax - rvec[m]) + vecz
            #else:
            #    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rmax - rvec[m] - self.dmin * 0.5) + vecz

            # merely rotate about Z axis
            cosa = cos(aphi + alpha)
            sina = sin(aphi + alpha)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

            if is_pinned:
                # vec1 = array(axyz0[m][masum]) - array(axyz0[m][mmint])  # vorg
                vec1 = mols_inp[m][0].items[masum].rvec.arr3() - mols_inp[m][0].items[mmint].rvec.arr3()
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

            matms = len(mols_inp[m][0].items)
            for i in range(matms):
                # vec1 = array(axyz0[m][i + masum]) - array(axyz0[m][mmint])  # vorg
                vec1 = mols_inp[m][0].items[i + masum].rvec.arr3() - mols_inp[m][0].items[mmint].rvec.arr3()
                vec2 = dot(rotM, vec1)

                # check the norm of the rotated vector for consistency
                diff = norm(vec1) - norm(vec2)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")

                # add new molecule to the output
                #axyz1[m].append(list(vec2 + vec0))
                #atms1[m].append(atms0[m][i + masum])
                mols_out[m].items[mlast].addItem(
                    Atom(aname=mols_inp[m][0].items[i + masum].name, atype=mols_inp[m][0].items[i + masum].type,
                         aindx=natms, arvec=list(vec2 + vec0)))
                natms += 1

    # end of Ring.shape()

    def make(self, rint: float = 0.0, alpha: float = 0.0, theta: float = 0.0,
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False): #, dzmove=0.0):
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
        # internal radius of a ring / disc = distance from the origin to the centre of the nearest 'bone' atom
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
          for n in range(len(mols_inp[m])):
            mols_inp[m][n].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert, be_verbose=True)
            rblen.append(norm(mols_inp[m][n].getBoneRvecIntToExt()))
            if rbmax < rblen[m]: rbmax = rblen[m]
        # END OF for m in range(mmols):

        # generate the shape (ring/disc)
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
        #dzstp = dzmove / float(nmols)
        # the loop produces one ring (disc) of molecules (each rotated around Z axis)
        for k in range(nmols):
            aphi = aphi0 + float(k) * dphi
            m = 0
            if mplace > 1:
                frnd = random.random()
                while frnd > frcs[m]:
                    m += 1
            elif mpick > 1:
                m = k % mpick

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            mint = mols_inp[m][0].getBoneInt()  # bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            #mext = mols_inp[m][0].getBoneExt()  # bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            # shift vector along radial direction + Z-shift
            #vecz[2] += dzstp
            #vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin  + (rbmax - rblen[m])*cost) + vecz \
            #     + array([0.0, 0.0,  (rbmax-rblen[m])*sint])
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * rmin + vecz
            if mplace > 1:
                 if not is_invert:
                     vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + (rbmax - rblen[m])*cost) + vecz \
                          + array([0.0, 0.0,  (rbmax - rblen[m])*sint])
                 #else:
                 #    #vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rbmax - rblen[m] - self.dmin * 0.5) + vecz
                 #    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rblen[m]*cost) + vecz \
                 #         + array([0.0, 0.0,  +rblen[m]*sint])

            # merely rotate about Z axis
            cosa = cos(aphi + alpha)
            sina = sin(aphi + alpha)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])
            if is_pinned:
                vec1 = mols_inp[m][0].items[0].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                vec1 = vec2 + vec0
                #AB: ad hoc implementation for now
                if is_invert:
                    if (vec1[0]**2 + vec1[1]**2 < 7.29) or (vec1[0]**2 + vec1[2]**2 < 7.29) \
                        or (vec1[1]**2 + vec1[2]**2 < 7.29): continue
                else:
                    if (vec1[0]**2 + vec1[1]**2 < 9.0) or (vec1[0]**2 + vec1[2]**2 < 9.0) \
                        or (vec1[1]**2 + vec1[2]**2 < 9.0): continue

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

    def alignMolsOX(self, alpha = 0.0, theta = 0.0, mols_inp=[], is_flatxz=False, is_invert=False, be_verbose=True):
        arad = alpha * Pi / 180.0  # initial rotation angle on XY plane     (azimuth)  [radians]
        trad = theta * Pi / 180.0  # initial rotation angle out of XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)
        #cost = 0.0 #cos(trad)
        #sint = 1.0 #sin(trad)
        tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
        self.rblen = []   # 'bone' length(s) for input molecule(s)
        #rbmax = 0.0  # max 'bone' length amongst input molecule(s)
        mmols = len(mols_inp)

        # cost = cos(trad)
        # sint = sin(trad)
        # rotM = array([[sint, 0.0, cost], [0.0, 1.0, 0.0], [cost, 0.0, sint]])
        # #list(vec2 + vec0)

        for m in range(mmols):
          for n in range(len(mols_inp[m])):
            mols_inp[m][n].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert, be_verbose=True)
            self.rblen.append(norm(mols_inp[m][n].getBoneRvecIntToExt()))
            #if rbmax < rblen[m]: rbmax = rblen[m]
            ####
            # matms = len(mols_inp[m][n])
            # #mint = mols_inp[m][0].getBoneMint()
            # for i in range(matms):
            #     # vec1 = mols_inp[m][0].items[i].rvec.arr3() - mols_inp[m][0].items[].rvec.arr3()
            #     vec1 = mols_inp[m][0].items[i].rvec.arr3() - self.rvorg.arr3() #mols_inp[m][0].items[mint].rvec.arr3()
            #     vec2 = dot(rotM, vec1)
            #     mols_inp[m][n].items[i].setRvec(list(vec2))
            ####
        # END OF for m in range(mmols):

    # end of Ring.alignMolsOX()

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
        #mols_ins = [ int(0.5+frcd[ms]*mtot) for ms in range(mspc) ]
        ntot = sum(mols_ins)
        nvar = ntot - mtot

        ftotN = float(sum(mols_ins))
        frcdN = [float(mols_ins[ms]) / ftotN for ms in range(mspc)]
        print(f"{self.__class__.__name__}.sortMolsInserts(*): "
              f"Check estimated and actual molecule numbers: {ntot} =?= {mtot}\n"
              f"frcd0 = {frcd} -> mols_ins = {mols_ins} -> \nfrcdN = {frcdN}\n ")

        if nvar != 0:  # in case mols' numbers sum up to 'odd total'
            fdiff = []
            # ndiff = []
            for ms in range(mspc):
                fdiff.append(abs(float(mols_ins[ms])/float(ntot)-frcd[ms]))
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
            #mdiff = min(fdiff)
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
                #mins = sum([ 1 for mo in mols_order if mo > -1 ])
                #ir = random.randint(mtot-mins)
                ir = random.randint(mtot-ntot)
                #mols_idord = [ io for io in range(len(mols_order)) if mols_order[io] < 0 ]
                # if mins != mtot-len(mols_idord):
                #     print(f"{self.__class__.__name__}.sortMolsInserts({im}): # inserted mols "
                #           f"{mins} =?= {mtot-len(mols_idord)} # filled in places")
                #     print(f"{self.__class__.__name__}.sortMolsInserts({im}): check\n"
                #           f"mols_order = {mols_order} ({mtot})\n"
                #           f"mols_idord = {mols_idord} ({len(mols_idord)}-{mins})\n"
                #           f"mols_ins   = {mols_ins} ({mspc})\n")
                #     sys.exit(1)
                ntot +=1
                mols_order[mols_idord[ir]] = m
                mols_idord.pop(ir)
        mins = sum([ 1 for mo in mols_order if mo > -1 ])
        if mins != ntot:  # mtot-len(mols_idord):
            print(f"{self.__class__.__name__}.sortMolsInserts({im}): # inserted mols "
                  f"{mins} =?= {ntot} # filled in places")
            print(f"{self.__class__.__name__}.sortMolsInserts({im}): check\n"
                  f"mols_order = {mols_order} ({mtot})\n"
                  f"mols_ins   = {mols_ins} ({mspc})\n")
            sys.exit(1)
        else:
            print(f"{self.__class__.__name__}.sortMolsInserts(*): Finished with \n"
                  f"mols_order = {mols_order} ({len(mols_order)} =?= {mins})\n"
                  f"mols_ins   = {mols_ins} ({len(mols_ins)})\n")

    # end of Ring.sortMolsInserts()

    def orderMolsInserts(self, mols_order: [] = None, frcs: [] = None):  #, mtypes: int = 0):
        if mols_order is None or frcs is None:
            print(f"{self.__class__.__name__}.orderMolsInserts(): Nothing to do! - skipping ...")
            return
        mtot = len(mols_order)
        mspc = len(frcs)
        frcd = [frcs[0]]
        frcd.extend([frcs[mf + 1] - frcs[mf] for mf in range(mspc - 1)])
        print(f"{self.__class__.__name__}.orderMolsInserts(*): Current fractions = {frcd}")
        mols_ins = [ 0 for m in range(mspc) ]
        print(f"{self.__class__.__name__}.orderMolsInserts(*): Starting with \n"
              f"mols_order = {mols_order} ({len(mols_order)})\n"
              f"mols_ins   = {mols_ins} ({len(mols_ins)})\n")
        for im in range(mtot):
            mins = sum([ 1 for mo in mols_order if mo > -1 ])
            ftot = 0.0
            for ms in range(mspc):
                if (float(mols_ins[ms]) / float(mtot)) > frcd[ms] :
                    frcd[ms]=0.0
                ftot+= frcd[ms]
            if ftot < TINY: ftot = 1.0
            frct = [ fr/ftot for fr in frcd ]
            print(f"{self.__class__.__name__}.orderMolsInserts({im}): Updated fractions -> {frct}")
            for ms in range(1, len(frct)):
                frct[ms] = frct[ms - 1] + frct[ms]
            print(f"{self.__class__.__name__}.orderMolsInserts({im}): Transformed fractions -> {frct}")
            frnd = random.random()
            m = 0
            while frnd > frct[m]+TINY:
                m += 1
            ir = random.randint(mtot-mins)
            mols_idord = [ io for io in range(len(mols_order)) if mols_order[io] < 0 ]
            if mins != mtot-len(mols_idord):
                print(f"{self.__class__.__name__}.orderMolsInserts({im}): # inserted mols "
                      f"{mins} =?= {mtot-len(mols_idord)} # filled in places")
                print(f"{self.__class__.__name__}.orderMolsInserts({im}): check\n"
                      f"mols_order = {mols_order} ({mtot})\n"
                      f"mols_idord = {mols_idord} ({len(mols_idord)}-{mins})\n"
                      f"mols_ins   = {mols_ins} ({mspc})\n")
                sys.exit(1)
            mols_order[mols_idord[ir]] = m
            mols_ins[m] += 1
        mins+= 1
        nins = sum([ mols for mols in mols_ins ])
        if mins != nins:
            print(f"{self.__class__.__name__}.orderMolsInserts(): Check # inserted mols "
                  f"{mins+1} =?= {nins} # mols filled in species")
        print(f"{self.__class__.__name__}.orderMolsInserts(*): Finished with \n"
              f"mols_order = {mols_order} ({len(mols_order)})\n"
              f"mols_ins   = {mols_ins} ({len(mols_ins)})\n")

    # end of Ring.orderMolsInserts()

    def makeNew(self, rint: float = 0.0, alpha: list = [0.0], theta: list = [0.0],
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False,
             mols_order: [] = None):  # ntot=0): #, dzmove=0.0):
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
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Max number of molecules in a ring {nmols} too small - reset to 1")
                self.nmols = 1
            nmols = self.nmols
        else :
            self.nmols = nmols
        # internal radius of a ring / disc = distance from the origin to the centre of the nearest 'bone' atom
        rmin = self.rint
        if rint > 0.0: rmin = rint

        arad = 0.0  # initial rotation angle on XY plane     (azimuth)  [radians]
        trad = 0.0
        if len(alpha) > 1:
            arad = alpha[1] * Pi / 180.0  # initial rotation angle on XY plane     (azimuth)  [radians]
        if len(theta) > 1:
            trad = theta[1] * Pi / 180.0  # initial rotation angle out of XY plane (altitude) [radians]
        cosa = cos(arad)
        sina = sin(arad)
        cost = cos(trad)
        sint = sin(trad)

        # tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
        # rblen = []   # 'bone' length(s) for input molecule(s)
        # rbmax = 0.0  # max 'bone' length amongst input molecule(s)
        # mmols = len(mols_inp)
        # for m in range(mmols):
        #   for n in range(len(mols_inp[m])):
        #     mols_inp[m][n].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert, be_verbose=True)
        #     rblen.append(norm(mols_inp[m][n].getBoneRvecIntToExt()))
        #     if rbmax < rblen[-1]: rbmax = rblen[-1]
        # # END OF for m in range(mmols):

        self.alignMolsOX(alpha[0], theta[0], mols_inp, is_flatxz, is_invert)
        rbmax = max(self.rblen)

        # generate the shape (ring/disc)
        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if isinstance(self.rvorg, Vec3): vecz = self.rvorg.arr3()  # array([0.0, 0.0, zshift])
        dphi = TwoPi / float(nmols)
        # rotation angle in the XY plane
        aphi0 = arad
        natms = 0

        # flatten the fraction list, if necessary
        if isinstance(frcs,list) and len(frcs) > 0:
            if isinstance(frcs[0],list):
                frcs = frcs[0]
        mplace = len(frcs)
        mpick  = len(mols_inp)

        ntot = 0
        mtot = nmols
        if mplace > 0:
            if isinstance(mols_order, list):
                ntot = len(mols_order)
                if ntot > nmols:
                    mtot = ntot
                ntot = sum([ 1 for mo in mols_order if mo < 0 ])
            else:
                #mols_order = []
                mols_order = [ -1 for m in range(mtot)]
                self.sortMolsInserts(mols_order=mols_order, frcs=frcs)
                #self.orderMolsInserts(mols_order=mols_order, frcs=frcs)

        # frcd = [frcs[0]]
        # frcd.extend([ frcs[mf + 1] - frcs[mf] for mf in range(mplace - 1) ])
        # print(f"{self.__class__.__name__}.makeNew(): Current fractions = {frcd}")

        #dzstp = dzmove / float(nmols)
        # the loop produces one ring (disc) of molecules (each rotated around Z axis)
        for k in range(nmols):
            aphi = aphi0 + float(k) * dphi

            m = 0
            if mplace > 1:
                m = mols_order[ntot]
                mols_order[ntot] = -m-1
                # ftot = 0.0
                # for ms in range(mplace):
                #     #if (float(len(mols_out[ms])+1) / float(mtot)) > frcd[ms] :
                #     if (float(len(mols_out[ms])) / float(mtot)) > frcd[ms] :
                #         frcd[ms]=0.0
                #     ftot+= frcd[ms]
                # if ftot < TINY: ftot = 1.0
                # frct = [ fr/ftot for fr in frcd ]
                # print(f"{self.__class__.__name__}.makeNew(): Updated fractions -> {frct}")
                # for ms in range(1, len(frct)):
                #     frct[ms] = frct[ms - 1] + frct[ms]
                # print(f"{self.__class__.__name__}.makeNew(): Transformed fractions -> {frct}")
                # frnd = random.random()
                # while frnd > frct[m]+TINY:
                #     m += 1
            elif mpick > 1:
                m = k % mpick
            ntot +=1

            mlast = len(mols_out[m].items)
            mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

            mint = mols_inp[m][0].getBoneInt()  # bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
            #mext = mols_inp[m][0].getBoneExt()  # bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

            # shift vector along radial direction + Z-shift
            #vecz[2] += dzstp
            #vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin  + (rbmax - rblen[m])*cost) + vecz \
            #     + array([0.0, 0.0,  (rbmax-rblen[m])*sint])
            vec0 = array([cos(aphi), sin(aphi), 0.0]) * rmin + vecz
            #vec0 = array([1.0, 0.0, 0.0]) * rmin + vecz
            if mpick > 1:
            #if mplace > 1:
                if not is_invert:
                    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + (rbmax - self.rblen[m])*cost) + vecz \
                         + array([0.0, 0.0,  (rbmax - self.rblen[m])*sint])
                 #else:
                 #    #vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rbmax - rblen[m] - self.dmin * 0.5) + vecz
                 #    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rblen[m]*cost) + vecz \
                 #         + array([0.0, 0.0,  +rblen[m]*sint])

            # merely rotate about Z axis
            cosa = cos(aphi)
            sina = sin(aphi)
            rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])
            #vec0 = dot(rotM, vec0)
            if is_pinned:
                vec1 = mols_inp[m][0].items[0].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                vec2 = dot(rotM, vec1)
                vec1 = vec2 + vec0
                #AB: ad hoc implementation for now
                if is_invert:
                    if (vec1[0]**2 + vec1[1]**2 < 7.29) or (vec1[0]**2 + vec1[2]**2 < 7.29) \
                        or (vec1[1]**2 + vec1[2]**2 < 7.29): continue
                else:
                    if (vec1[0]**2 + vec1[1]**2 < 9.0) or (vec1[0]**2 + vec1[2]**2 < 9.0) \
                        or (vec1[1]**2 + vec1[2]**2 < 9.0): continue

            matms = len(mols_inp[m][0].items)
            for i in range(matms):
                vec1 = mols_inp[m][0].items[i].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                #vec1 = mols_inp[m][0].items[i].rvec.arr3() - self.rvorg.arr3() #mols_inp[m][0].items[mint].rvec.arr3()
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
        **True** redefines the 'Ball' as a spherical *vesicle* rather than a micelle
    nturns : int
        Number of circular turns, i.e. stacked rings, making up a ball

    Note
    ----
    If ``nturns`` = 0 (or not specified), its value is determined automatically in
    `Ball.make()` method, based on ``self.nmols`` - the number of molecules fitting on the 'equatorial ring'.

    """

    # def __init__(self, nturns: int = 1, rint: float = 0.0, ovec: Vec3 = None,
    #              mols_inp=None, mols_out=None):
    def __init__(self, isvesicle=False, nturns: int = 0, *args, **keys):
        self.nturns = nturns
        self.isvesicle = isvesicle
        super(Ball, self).__init__(*args, **keys)

    def __del__(self):
        super(Ball, self).__del__()

    def make(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nturns: int = 0,
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcl=[],
             is_flatxz=False, is_invert=False, is_pinned=False):
        # use internal references to molecule sets
        # if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        # if nturns < 1 : nturns = self.nturns
        if nmols < 10:
            if self.nmols < 10:
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Max number of molecules per ring in a ball {nmols} too small - reset to 10")
                self.nmols = 10
            nmols = self.nmols
        else:
            self.nmols = nmols
        if nturns < 1:  # nturns = self.nturns
            if self.nturns < 1:
                nturns = int(nmols / 2) + 1
                # if float(nturns) % 2.0 < TINY: nturns += 1  # ensure nturns is odd
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Number of turns in a ball {self.nturns} too small - reset to {nturns}")
                self.nturns = nturns
            else:
                nturns = self.nturns
        else:
            self.nturns = nturns
        if rmin < TINY: rmin = self.rint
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
                  f"Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned)
            theta += dthet
            zsorg = rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
        # add the outer layer in the case of vesicle
        if self.isvesicle:
            ###
            # internal radius of a ring / disc = distance from the origin to the centre of the nearest 'bone' atom
            # rmin = self.rint
            # if rint > 0.0: rmin = rint
            arad = alpha * Pi / 180.0  # initial rotation angle on XY plane     (azimuth)  [radians]
            trad = theta * Pi / 180.0  # initial rotation angle out of XY plane (altitude) [radians]
            cosa = cos(arad)
            sina = sin(arad)
            cost = cos(trad)
            sint = sin(trad)
            tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
            rblen = []  # 'bone' length(s) for input molecule(s)
            rbmax = 0.0  # max 'bone' length amongst input molecule(s)
            mmols = len(mols_inp)
            for m in range(mmols):
                for n in range(len(mols_inp[m])):
                    mols_inp[m][n].revBoneOrder()
                    mols_inp[m][n].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert, be_verbose=True)
                    rblen.append(norm(mols_inp[m][n].getBoneRvecIntToExt()))
                    if rbmax < rblen[m]: rbmax = rblen[m]
            # END OF for m in range(mmols):
            ###
            print(f"{self.__class__.__name__}.make(outer): rmin = {rmin} "
                  f"+ {rbmax} + {self.dmin} = {rmin + rbmax + self.dmin}")
            # f"+ {norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3())} + {self.dmin} ="
            # f" {rmin + norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3()) + self.dmin}")
            rmin = rmin + rbmax + self.dmin
            # rmin = rmin + norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3()) + self.dmin
            nmols = int(rmin * TwoPi / self.dmin)
            nturns = int(nmols / 2) + 1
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
                      f"Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
                Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                    alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                    is_flatxz=is_flatxz, is_invert=(not is_invert), is_pinned=is_pinned)
                theta += dthet
                zsorg = rmin * sin(theta * Pi / 180.0)
                rminc = rmin * cos(theta * Pi / 180.0)
                mmols = 1
                if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

    # end of Ball.make()

    def makeNew(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nturns: int = 0,
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcl=[],
             is_flatxz=False, is_invert = False, is_pinned = False):
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        #if nturns < 1 : nturns = self.nturns
        if rmin < TINY : rmin = self.rint
        if nmols < 10 :
            if nmols < 2 :
                mmols = int(TINY + TwoPi * rmin / self.dmin)
                #mmols = int(TINY + 0.5 + TwoPi * rmin / self.dmin)
                #mmols = int(round(TwoPi * rmin / self.dmin))
                #rmin = float(mmols) * self.dmin / TwoPi
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Number of molecules on equator has been reset: {nmols} -> {mmols}")
                      #f"Number of molecules on 'equator' -> {mmols}")
                self.nmols = mmols
            if self.nmols < 10 :
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Max number of molecules per ring in a ball {nmols} too small - reset to 10")
                self.nmols = 10
            nmols = self.nmols
        else :
            self.nmols = nmols

        if nturns < 1 :  # nturns = self.nturns
            if self.nturns < 1 :
                #mturns = int(nmols / 2) + 1
                #if mturns % 2 < TINY: mturns += 1  # ensure nturns is odd
                #mturns = int(round(Pi / self.dmin))
                #mturns = int(TINY + 0.5 + Pi * rmin / self.dmin)
                mturns = nmols #int(round(float(nmols)/2.0))
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Number of turns in a ball {self.nturns} has been reset: "
                      f"{nturns} -> {mturns}")
                nturns = mturns
                self.nturns = nturns
            else :
                nturns = self.nturns
        else :
            self.nturns = nturns

        nTot = 0
        if len(mols_inp) > 1:
            #tRange = Pi/2.0 - arange(nturns-1,-1,-1) * Pi / float(nturns-1)
            #for theta in tRange:
            #    nTot += max(1, int(TINY + TwoPi * rmin * cos(theta) / self.dmin))
            #dthet = Pi / float(nturns - 1)  # increment of theta between turns
            dthet = Pi / float(nturns)  # increment of theta between turns
            theta = -Pi/2.0 # initial rotation angle of molecule bones from XY plane (altitude)
            ins = True
            for mt in range(nturns+1):
                if ins:
                    rmint  = rmin * cos(theta)
                    mmols  = 1
                    if rmint > TINY: mmols = int(TINY + TwoPi * rmint / self.dmin)
                    nTot += mmols
                theta += dthet
                ins = not ins
            print(f"\n{self.__class__.__name__}.makeNew(inner): "
                  f"Estimated molecule number = {nTot}")

        if rmin < TINY : rmin = self.rint

        # start from the bottom with just one molecule and build up to the top symmetrically if possible
        zsorg = -rmin
        alpha = 0.0    # initial rotation angle of molecule bones on XY plane   (azimuth)
        dalph = 180.0 / float(nmols)  # increment of theta between turns
        #dthet = 180.0 / float(nturns - 1)  # increment of theta between turns
        dthet = 180.0 / float(nturns)  # increment of theta between turns
        theta = -90.0 # initial rotation angle of molecule bones from XY plane (altitude)
        rminc = 0.0
        mmols = 1
        ipick = 0

        mols_order = None
        fracs = frcl
        # flatten the fractions list if necessary
        if isinstance(frcl,list) and len(frcl) > 0:
            if isinstance(frcl[0],list):
                fracs = frcl[0]
        if len(fracs) > 0:
            mols_order = [ -1 for m in range(nTot)]
            self.sortMolsInserts(mols_order=mols_order, frcs=fracs)

        i = 0
        ins = True
        for k in range(nturns+1):
            if ins:
                zsorg = rmin * sin(theta * Pi / 180.0)
                rminc = rmin * cos(theta * Pi / 180.0)
                mmols = 1
                if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
                print(f"{self.__class__.__name__}.makeNew(inner): "
                      f"Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
                Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                     alpha=[0.0, alpha], theta=[theta, theta], nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                     is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned, mols_order=mols_order)
                i += 1
                alpha += dalph
            theta += dthet
            ins = not ins

        # add the outer layer in the case of vesicle
        if self.isvesicle:
###
            # internal radius of a ring / disc = distance from the origin to the centre of the nearest 'bone' atom
            #rmin = self.rint
            #if rint > 0.0: rmin = rint
            #arad = alpha * Pi / 180.0  # initial rotation angle on XY plane     (azimuth)  [radians]
            #trad = theta * Pi / 180.0  # initial rotation angle out of XY plane (altitude) [radians]
            arad = 0.0  # initial rotation angle on XY plane     (azimuth)  [radians]
            trad = 0.0  # initial rotation angle out of XY plane (altitude) [radians]
            cosa = cos(arad)
            sina = sin(arad)
            cost = cos(trad)
            sint = sin(trad)
            tvec = (cosa * cost, sina * cost, sint)  # the initial alignment vector (director)
            rblen = []  # 'bone' length(s) for input molecule(s)
            rbmax = 0.0  # max 'bone' length amongst input molecule(s)
            mmols = len(mols_inp)
            for m in range(mmols):
                for n in range(len(mols_inp[m])):
                    mols_inp[m][n].revBoneOrder()
                    mols_inp[m][n].alignBoneWithVec(tvec, is_flatxz=is_flatxz, is_invert=is_invert) #, be_verbose=True)
                    rblen.append(norm(mols_inp[m][n].getBoneRvecIntToExt()))
                    if rbmax < rblen[m]: rbmax = rblen[m]
            # END OF for m in range(mmols):
###
            dscl = 1.0 #25 #2.5
            print(f"{self.__class__.__name__}.makeNew(outer): rmin = {rmin} "
                  f"+ {rbmax} + {self.dmin*dscl} = {rmin + rbmax + self.dmin*dscl}")
                  #f"+ {norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3())} + {self.dmin} ="
                  #f" {rmin + norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3()) + self.dmin}")

            rmin = rmin + rbmax + self.dmin*dscl
            #rmin = rmin + norm(mols_inp[ipick][0].getBoneRvecIntToExt().arr3()) + self.dmin

            #self.dmin *= 1.25
            #nmols  = int(rmin * TwoPi / self.dmin)
            nmols  = int(TINY + TwoPi * rmin / self.dmin)
            #nturns = int(nmols / 2) + 1
            #nturns = int(round(float(nmols)/2.0))
            #nturns = int(TINY + 0.5 + Pi * rmin / self.dmin)
            nturns = nmols
            print(f"{self.__class__.__name__}.makeNew(outer): nturns = {nturns} / lring = {nmols}")

            nTot = 0
            if len(mols_inp) > 1:
                # tRange = Pi / 2.0 - arange(nturns - 1, -1, -1) * Pi / float(nturns - 1)
                # for theta in tRange:
                #     nTot += max(1, int(TINY + TwoPi * rmin * cos(theta) / self.dmin))
                # dthet = Pi / float(nturns - 1)  # increment of theta between turns
                dthet = Pi / float(nturns)  # increment of theta between turns
                theta = -Pi / 2.0  # initial rotation angle of molecule bones from XY plane (altitude)
                ins = True
                for mt in range(nturns+1):
                    if ins:
                        rmint = rmin * cos(theta)
                        mmols = 1
                        if rmint > TINY: mmols = int(TINY + TwoPi * rmint / self.dmin)
                        nTot += mmols
                    theta += dthet
                    ins = not ins
                print(f"\n{self.__class__.__name__}.makeNew(outer): "
                      f"Estimated molecule number = {nTot}")

            alpha = 0.0    # initial rotation angle on XY plane   (azimuth)
            dalph = 180.0 / float(nmols)  # increment of theta between turns
            theta = -90.0  # initial rotation angle from XY plane (altitude)
            dthet = 180.0 / float(nturns)
            #dthet = 180.0 / float(nturns - 1)
            zsorg = -rmin
            rminc = 0.0
            mmols = 1
            ipick = 1

            # flatten the fractions list if necessary
            if isinstance(frcl, list) and len(frcl) > 1:
                if isinstance(frcl[1], list):
                    fracs = frcl[1]
            if len(fracs) > 0:
                mols_order = [ -1 for m in range(nTot)]
                self.sortMolsInserts(mols_order=mols_order, frcs=fracs)

            i = 0
            ins = True
            for k in range(nturns+1):
                if ins:
                    zsorg = rmin * sin(theta * Pi / 180.0)
                    rminc = rmin * cos(theta * Pi / 180.0)
                    mmols = 1
                    if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
                    print(f"{self.__class__.__name__}.makeNew(outer): "
                          f"Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, theta = {theta}, rmin = {rminc}")
                    Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                        alpha=[0.0, alpha], theta=[theta, theta], nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=fracs,
                        is_flatxz=is_flatxz, is_invert=(not is_invert), is_pinned=is_pinned, mols_order=mols_order)
                    alpha += dalph
                    i += 1
                theta += dthet
                ins = not ins

    # end of Ball.makeNew()

    def mapXYtoSphereXYZ(self, xRange=None, yRange=None, be_verbose=True):
        # nGrid = 100
        # xRange = arange(0, nGrid, dtype=float)
        # xRange = arange(0, nGrid, dtype=float) + shift
        # yRange = xRange/gRatio
        # xRange = (xRange + xshift)/float(nGrid)
        alpha = TwoPi * yRange
        if be_verbose:
            print(f"\n{self.__class__.__name__}.mapXYtoSphereXYZ({len(xRange)}): xRange = {xRange}")
            print(f"{self.__class__.__name__}.mapXYtoSphereXYZ({len(yRange)}): yRange = {yRange}\n")
        #theta = acos(1.0 - (2.0 * xRange) / float(nGrid))
        # theta = acos(2.0 * xRange - 1.0)
        theta = acos(1.0 - 2.0 * xRange)
        return cos(alpha) * sin(theta), sin(alpha) * sin(theta), cos(theta)

    def makeUniArea(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nturns: int = 0,
             nmols: int = 0, mols_inp: [] = None, mols_out: [] = None, frcl=[],
             is_flatxz=False, is_invert = False, is_pinned = False):
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        ##if nturns < 1 : nturns = self.nturns
        if rmin < TINY : rmin = self.rint
        if nmols < 10 :
            if nmols < 2:
                #mmols = int(2.0 * TwoPi * rmin * rmin / self.dmin**2)
                mmols = int(10. * rmin * rmin / self.dmin**2)
                # mmols = int(2.0*TwoPi*rmin*rmin / (Pi*self.dmin*self.dmin))
                print(f"{self.__class__.__name__}.makeUniArea(warn): "
                      f"Estimate for molecule number in the 'ball' of Rmin = {rmin} : {nmols} -> {mmols}")
                #nmols = mmols
                self.nmols = mmols
            elif self.nmols < 10 :
                print(f"{self.__class__.__name__}.makeUniArea(warn): "
                      f"Max number of molecules per equatorial 'ring' = {nmols} is too small - resetting to 10 ...")
                self.nmols = 10
            nmols = self.nmols
        else :
            self.nmols = nmols
        # if nturns < 1 :  # nturns = self.nturns
        #     if self.nturns < 1 :
        #         nturns = int(nmols / 2) + 1
        #         #if float(nturns) % 2.0 < TINY: nturns += 1  # ensure nturns is odd
        #         print(f"{self.__class__.__name__}.makeUniArea(warn): "
        #               f"Number of turns in a ball {self.nturns} too small - reset to {nturns}")
        #         self.nturns = nturns
        #     else :
        #         nturns = self.nturns
        # else :
        #     self.nturns = nturns

        # alphaIn = alpha
        # thetaIn = theta
        # arad = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)  [radians]
        # trad = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude) [radians]
        # cosa = cos(arad)
        # sina = sin(arad)
        # cost = cos(trad)
        # sint = sin(trad)

        #area = 2.0 * TwoPi * rmin * rmin / float(nmols)  # area on a unit sphere
        area = 2.0 * TwoPi / float(nmols)  # area on a unit sphere
        duni = sqrt(area)
        mtheta = int(TINY + 0.5 + Pi / duni)  # round(Pi/duni) #+1
        dtheta = Pi/float(mtheta)
        dalpha = area/dtheta

        print(f"{self.__class__.__name__}.makeUniArea(warn): "
              f"Number of rings in the 'ball' -> {mtheta}")
              #f"Number of turns has been reset: {nturns} -> {mtheta}")
        nturns = mtheta
        self.nturns = nturns

        mmols  = int(round(TwoPi/dalpha))
        rmin   = float(mmols) * self.dmin / TwoPi
        print(f"{self.__class__.__name__}.makeUniArea(warn): "
              f"Number of molecules on 'equator' -> {mmols}")
              #f"Number of molecules on equator has been reset: {nmols} -> {mmols}")
        print(f"{self.__class__.__name__}.makeUniArea(warn): "
              f"Minimal radius of internal 'equator' Rmin ~= {rmin}")

        theta0 = Pi * 0.5 / float(mtheta)
        theta1 = Pi * 1.5 / float(mtheta)
        zsorg0 = rmin * cos(theta0)  # * Pi / 180.0)
        rminc0 = rmin * sin(theta0)  # * Pi / 180.0)
        zsorg1 = rmin * cos(theta1)  # * Pi / 180.0)
        rminc1 = rmin * sin(theta1)  # * Pi / 180.0)
        #drzmin = ((zsorg1 - zsorg0) ** 2 + (rminc1 - rminc0) ** 2)

        naGrid0 = int(0.5 + 2.0*Pi*sin(theta0)/dalpha)
        #delta0  = 2.0*Pi*sin(theta0) / float(naGrid0)

        alpha0 = 2.0 * Pi / float(naGrid0)
        alpha1 = 2.0 * Pi * 2.0 / float(naGrid0)
        x0,y0,z0 = cos(alpha0) * sin(theta0), sin(alpha0) * sin(theta0), cos(theta0)
        x1,y1,z1 = cos(alpha1) * sin(theta0), sin(alpha1) * sin(theta0), cos(theta0)
        dalpha0  = sqrt((x1-x0)**2+(y1-y0)**2+(z1-z0)**2)

        x0,y0,z0 = cos(alpha0) * sin(theta0), sin(alpha0) * sin(theta0), cos(theta0)
        x1,y1,z1 = cos(alpha0) * sin(theta1), sin(alpha0) * sin(theta1), cos(theta1)
        dtheta0  = sqrt((x1-x0)**2+(y1-y0)**2+(z1-z0)**2)

        # print(f"\n{self.__class__.__name__}.makeUniArea(0): {duni * rmin} -> {(dalpha0 + dtheta0) * rmin / 2.0} "
        #       f"<- {dtheta0 * rmin} <-> {dalpha0 * rmin} "
        #       f"<-?-> {delta0*rmin} ({drzmin})")

        xu = []
        yu = []
        zu = []
        xyz = []
        nTot = 0
        nRanges = []
        dRanges = []
        aRanges = []
        zsorg0 = -rmin
        rminc0 = 0.0

        # AB: ensure the bottom-up order of building the structure
        # AB: also make it consistent with the convention for theta
        mRange = arange(mtheta-1, -1, -1, dtype=float)
        tRange = Pi/2.0 - Pi * (mRange + 0.5) / float(mtheta)
        #tRange = Pi/2.0 - Pi * (mRange + 0.5) / (float(mtheta)+0.5)
        #for m in mRange:
        #for m in range(int(mtheta)):
        for mt, theta in enumerate(tRange):
            #theta = Pi * (float(m) + 0.5) / float(mtheta)  # mtheta[m]

            malpha = int(TINY + 0.5 + TwoPi * cos(theta) / dalpha)  # round(2.0*pi*sin(theta)/dalpha)
            #malpha = int(TINY + 0.5 + TwoPi * sin(theta) / dalpha)  # round(2.0*pi*sin(theta)/dalpha)

            #if theta < 0.0: theta = asin((sin(theta) + 0.0025)/1.005)
            #if theta > 0.0: theta = asin((sin(theta) - 0.0025)/1.005)
            #if theta < 0.0: theta = asin((sin(theta) + 0.0026)/1.0053)
            #if theta > 0.0: theta = asin((sin(theta) - 0.0026)/1.0053)

            zsorg = rmin * cos(theta)  # * Pi / 180.0)
            rminc = rmin * sin(theta)  # * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / dalpha)

            nRanges.append(arange(0, malpha, dtype=int))
            dRanges.append([])
            #if theta > tRange[0]:
            if mt > 0:
                dRanges[-1].append(sqrt((zsorg - zsorg0) ** 2 + (rminc - rminc0) ** 2))
            zsorg0 = zsorg
            rminc0 = rminc

            nRange = arange(malpha, dtype = float)
            aRanges.append(TwoPi * nRange / float(malpha))
            #for n in nRange:
            #for n in range(int(malpha)):
            for alpha in aRanges[-1]:
                #alpha = TwoPi * float(n) / float(malpha)
                x, y, z = cos(alpha) * cos(theta), sin(alpha) * cos(theta), sin(theta)
                #x, y, z = cos(alpha) * sin(theta), sin(alpha) * sin(theta), cos(theta)
                xu.append(x)
                yu.append(y)
                zu.append(z)
                xyz.append(array([x, y, z]))
                if alpha > aRanges[-1][0]:
                #if n > 0:
                    dRanges[-1].append(sqrt((xu[-1] - xu[-2]) ** 2 +
                                            (yu[-1] - yu[-2]) ** 2 +
                                            (zu[-1] - zu[-2]) ** 2))
                nTot += 1

        print(f"\n{self.__class__.__name__}.makeUniArea(Nmols={nmols}): "
              f"Target <dist> = {duni*rmin};\n"
              f"Actual range(alpha,theta) = [{dalpha0*rmin} ... {dtheta0*rmin}]\n"
              f"M(theta) = {mtheta} => N(alpha) = {[len(nr) for nr in nRanges]}\n")

        minSeps = min([min(dr[1:])*rmin for dr in dRanges])
        minPars = min([dr[0] for dr in dRanges[1:]])
        minSep  = min(minSeps, minPars)
        rmin0 = rmin
        rmin  = rmin * self.dmin / minSep # min(minSeps)
        self.rint = rmin

        minSeps *= rmin/rmin0
        minPars *= rmin/rmin0
        maxSeps = max([max(dr[1:]) for dr in dRanges])*rmin
        maxPars = max([dr[0] for dr in dRanges[1:]])*rmin/rmin0
        print(f"MaxSeps(alpha) = {[max(dr[1:])*rmin for dr in dRanges]}\n")
        print(f"MaxPars(theta) = {[dr[0]*rmin/rmin0 for dr in dRanges[1:]]}\n")
        #print(f"\nMaxSeps(alpha) = {[array(dr)*rmin for dr in dRanges]}\n")
        # print(f"MaxPars(theta) = {[dr[0]*rmin/rmin0 for dr in dRanges[1:]]}\n")

        sepsVar = (max(maxSeps,maxPars)-min(minSeps,minPars))/min(minSeps,minPars)

        print(f"{self.__class__.__name__}.makeUniArea({nmols} -> {nTot}): "
              f"Rmin = {rmin0:.5f} -> {rmin:.5f}\n" # => "
              f"Distance (theta) = {dtheta0*rmin0} -> {min([dr[0] for dr in dRanges[1:]])*rmin/rmin0} " #)
              f"~ {max([dr[0] for dr in dRanges[1:]]) * rmin / rmin0}")
        print(f"Distances(alpha) = {[dr[1]*rmin for dr in dRanges]}\n")
        print(f"Distances(vars)  = {sepsVar} <= ({minSeps}, {minPars}) ~ ({maxSeps}, {maxPars})\n")
        #print(f"Min dist.(alpha) = {[min(dr[1:])*rmin for dr in dRanges]}")
        #print(f"Max dist.(alpha) = {[max(dr[1:])*rmin for dr in dRanges]}")
        #print(f"Distance (theta) = {max([dr[0] for dr in dRanges[1:]])}\n")
        #print(f"dRanges(all) = ", *dRanges, sep="\n")

        frcs = frcl
        # flatten the fractions list if necessary
        if isinstance(frcl,list) and len(frcl) > 0:
            if isinstance(frcl[0],list):
                frcs = frcl[0]
        if len(frcs) > 0:
            mols_order = [ -1 for m in range(nTot)]
            self.sortMolsInserts(mols_order=mols_order, frcs=frcs)
        mplace = len(frcs)
        mpick  = len(mols_inp)

        ntot = 0
        # mtot = nTot
        # if mplace > 0:
        #     if isinstance(mols_order, list):
        #         ntot = len(mols_order)
        #         if ntot > nmols:
        #             mtot = ntot
        #         ntot = sum([ 1 for mo in mols_order if mo < 0 ])
        #     else:
        #         #mols_order = []
        #         mols_order = [ -1 for m in range(mtot)]
        #         self.sortMolsInserts(mols_order=mols_order, frcs=frcs)
        #         #self.orderMolsInserts(mols_order=mols_order, frcs=frcs)

        # initial alignment of molecules
        #self.alignMolsOX(alphaIn, thetaIn, mols_inp, is_flatxz, is_invert)
        #rbmax = max(self.rblen)

        # Z-shift
        vecz = array([0.0, 0.0, 0.0])
        if isinstance(self.rvorg, Vec3): vecz = self.rvorg.arr3()
        # rotation angle in the XY plane
        aphi0 = 0.0
        natms = 0

        # generate the shape (ball)
        km =-1
        mi =-1
        for theta in tRange:
            sint = sin(theta)
            cost = cos(theta)
            mi+= 1
            ni =-1

            # initial alignment of molecules
            self.alignMolsOX(0.0, theta*180./Pi, mols_inp, is_flatxz, is_invert)
            #self.alignMolsOX(0.0, 90.0-theta*180.0/Pi, mols_inp, is_flatxz, is_invert)
            rbmax = max(self.rblen)

            #zsorg = rmin * sint
            #rminc = rmin * cost

            print(f"{self.__class__.__name__}.makeUniArea(inner): "
                  f"Placing {mi}-th disc of {len(aRanges[mi])} mols "
                  f"at zorg = {(rmin*sint):.5f}, theta = {(theta*180.0/Pi):.5f}, "
                  f"rmin = {(rmin*cost):.5f}, dmin = {(dRanges[mi][1]*rmin):.5f}")

            for alpha in aRanges[mi]:
                ni += 1
                km += 1
                aphi = alpha

                m = 0
                if mplace > 1:
                    m = mols_order[ntot]
                    mols_order[ntot] = -m - 1
                    # frnd = random.random()
                    # while frnd > frcs[m]:
                    #     m += 1
                elif mpick > 1:
                    m = km % mpick
                ntot += 1

                mlast = len(mols_out[m].items)
                mols_out[m].addItem(Molecule(mindx=mlast, aname=mols_inp[m].name, atype='output'))

                mint = mols_inp[m][0].getBoneInt()  # bone_int  # index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)
                # mext = mols_inp[m][0].getBoneExt()  # bone_ext  # index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)

                vec0 = xyz[km]*rmin
                #vec0 = array([cos(aphi), sin(aphi), 0.0]) * rmin + vecz

                #if mplace > 1:
                if mpick > 1:
                    if not is_invert:
                        vec0 += array([cos(aphi), sin(aphi), 0.0]) * (rbmax - self.rblen[m]) * cost \
                                + array([0.0, 0.0, (rbmax - self.rblen[m]) * sint])
                        # vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + (rbmax - self.rblen[m]) * cost) + vecz \
                        #        + array([0.0, 0.0, (rbmax - self.rblen[m]) * sint])
                    # else:
                    #    #vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rbmax - rblen[m] - self.dmin * 0.5) + vecz
                    #    vec0 = array([cos(aphi), sin(aphi), 0.0]) * (rmin + rblen[m]*cost) + vecz \
                    #         + array([0.0, 0.0,  +rblen[m]*sint])

                # merely rotate about Z axis
                cosa = cos(aphi)  # + alphaIn)
                sina = sin(aphi)  # + alphaIn)
                rotM = array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

                # if is_pinned:
                #     vec1 = mols_inp[m][0].items[0].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                #     vec2 = dot(rotM, vec1)
                #     vec1 = vec2 + vec0
                #     # AB: ad hoc implementation for now
                #     if is_invert:
                #         if (vec1[0] ** 2 + vec1[1] ** 2 < 7.29) or (vec1[0] ** 2 + vec1[2] ** 2 < 7.29) \
                #                 or (vec1[1] ** 2 + vec1[2] ** 2 < 7.29): continue
                #     else:
                #         if (vec1[0] ** 2 + vec1[1] ** 2 < 9.0) or (vec1[0] ** 2 + vec1[2] ** 2 < 9.0) \
                #                 or (vec1[1] ** 2 + vec1[2] ** 2 < 9.0): continue

                matms = len(mols_inp[m][0].items)
                for i in range(matms):
                    vec1 = mols_inp[m][0].items[i].rvec.arr3() - mols_inp[m][0].items[mint].rvec.arr3()
                    vec2 = dot(rotM, vec1)
                    # check the norm of the rotated vector for consistency
                    diff = norm(vec1) - norm(vec2)
                    if diff * diff > TINY:
                        print(f"{self.__class__.__name__}.makeUniArea(warn): "
                              f"Vector difference upon rotation about Z: ({i}) = {diff}\n")
                    # add new molecule to the output
                    mols_out[m].items[mlast].addItem(
                        Atom(aname=mols_inp[m][0].items[i].name, atype=mols_inp[m][0].items[i].type,
                             aindx=natms, arvec=list(vec2 + vec0)))
                    natms += 1

    # end of Ball.makeUniArea()

    def getRint(self):
        return self.rint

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

    def make(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nmols: int = 0,
             ntcaps: int = 0, nturns: int = 0,
             mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False):
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        if nmols < 10 :
            if self.nmols < 10 :
                print(f"{self.__class__.__name__}.make(warn): "
                      f"Max number of molecules per ring in a rod {nmols} too small - reset to 10")
                self.nmols = 10
            nmols = self.nmols
        else :
            self.nmols = nmols
        if ntcaps < 1 :  # ntcaps = self.ntcaps
            if self.ntcaps < 1 :
                ntcaps = int(nmols / 2) + 1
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
            print(f"{self.__class__.__name__}.make(cap1): Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            dzorg = rmin * sin((theta+dthet) * Pi / 180.0)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg),
                 mols_inp=mols_inp, mols_out=mols_out).make(
                 alpha=alpha, theta=theta, nmols=mmols, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg  # zorg0 + rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

        # create a cylinder in the middle
        for i in range(nturns):  # -1) :
            print(f"{self.__class__.__name__}.make(tube): Placing {i}-th disc of {nmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rmin}")
            Ring(rint=rmin, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg),
                 mols_inp=mols_inp, mols_out=mols_out).make(
                 alpha=alpha, theta=theta, nmols=nmols, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=self.dmin)
            zsorg = zsorg + self.dmin

        # create a top semi-sphere cap
        alpha = 0.0  # initial rotation angle on XY plane   (azimuth)
        theta += dthet
        zorg0 = self.dmin * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 + rmin * sin(theta * Pi / 180.0)
        rminc = rmin * cos(theta * Pi / 180.0)
        mmols = 1
        if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.make(cap2): Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            # gen_disc(gbox, atms_inp, axyz_inp, atms_out, axyz_out, rminc, mext, mint, mmols, \
            #          1, 0, alpha, theta, zsorg, 0)
            dzorg = rmin * sin((theta+dthet) * Pi / 180.0)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).make(
                 alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg # rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

    # end of Rod.make()

    def makeNew(self, rmin: float = 0.0, alpha: float = 0.0, theta: float = 0.0, nmols: int = 0,
             ntcaps: int = 0, nturns: int = 0,
             mols_inp: [] = None, mols_out: [] = None, frcs=[],
             is_flatxz=False, is_invert = False, is_pinned = False):
        # use internal references to molecule sets
        #if isinstance(self.mols_inp, MoleculeSet): mols_inp = self.mols_inp
        if isinstance(self.mols_inp, list): mols_inp = self.mols_inp
        if isinstance(self.mols_out, list): mols_out = self.mols_out
        # use the initial values of self in case the input is irrelevant
        if nmols < 10 :
            if self.nmols < 10 :
                print(f"{self.__class__.__name__}.makeNew(warn): "
                      f"Max number of molecules per ring in a rod {nmols} too small - reset to 10")
                self.nmols = 10
            nmols = self.nmols
        else :
            self.nmols = nmols
        if ntcaps < 1 :  # ntcaps = self.ntcaps
            if self.ntcaps < 1 :
                ntcaps = int(nmols / 2) + 1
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
            print(f"{self.__class__.__name__}.makeNew(cap1): Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            dzorg = rmin * sin((theta+dthet) * Pi / 180.0)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg),
                 mols_inp=mols_inp, mols_out=mols_out).makeNew(
                 alpha=alpha, theta=theta, nmols=mmols, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg  # zorg0 + rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
            mmols = 1
            if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)

        # create a cylinder in the middle
        for i in range(nturns):  # -1) :
            print(f"{self.__class__.__name__}.makeNew(tube): Placing {i}-th disc of {nmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rmin}")
            Ring(rint=rmin, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg),
                 mols_inp=mols_inp, mols_out=mols_out).makeNew(
                 alpha=alpha, theta=theta, nmols=nmols, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=self.dmin)
            zsorg = zsorg + self.dmin

        # create a top semi-sphere cap
        alpha = 0.0  # initial rotation angle on XY plane   (azimuth)
        theta += dthet
        zorg0 = self.dmin * (-0.5 + float(nturns) / 2.0)
        zsorg = zorg0 + rmin * sin(theta * Pi / 180.0)
        rminc = rmin * cos(theta * Pi / 180.0)
        mmols = 1
        if rminc > TINY: mmols = int(TINY + TwoPi * rminc / self.dmin)
        for i in range(int((ntcaps - 1) / 2)):  # -1) :
            print(f"{self.__class__.__name__}.makeNew(cap2): Placing {i}-th disc of {mmols} mols at zorg = {zsorg}, "
                  f"theta = {theta}, rmin = {rminc}")
            # gen_disc(gbox, atms_inp, axyz_inp, atms_out, axyz_out, rminc, mext, mint, mmols, \
            #          1, 0, alpha, theta, zsorg, 0)
            dzorg = rmin * sin((theta+dthet) * Pi / 180.0)
            Ring(rint=rminc, dmin=self.dmin, ovec=Vec3(0.0, 0.0, zsorg)).makeNew(
                 alpha=alpha, theta=theta, nmols=mmols, mols_inp=mols_inp, mols_out=mols_out, frcs=frcs,
                 is_flatxz=is_flatxz, is_invert=is_invert, is_pinned=is_pinned) #, dzmove=dzorg)
            theta += dthet
            zsorg = zorg0 + dzorg # rmin * sin(theta * Pi / 180.0)
            rminc = rmin * cos(theta * Pi / 180.0)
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
             hbuf: float = 0.0, ishape: int = 6):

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
            alpha = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)
            theta = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude)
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
            # vec2 = array([1.0, 0.0, 0.0]) # often it would be the OX axis
            rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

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
