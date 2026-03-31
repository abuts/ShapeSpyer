"""
.. module:: protolattice
   :platform: Linux - tested, Windows [WSL Ubuntu] - tested
   :synopsis: provides classes for generating molecular structures on 3D lattices

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

The module contains class Lattice(object)
"""

# This software is provided under The Modified BSD-3-Clause License 
# (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found 
# in the root directory of the library.

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2025     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"


import sys
import itertools 
import logging

from math import sin, cos, sqrt
from numpy import array, dot
from numpy.linalg import norm

from shapes.basics.globals import TINY, HUGE, Pi, TwoPi, Degs2Rad, InvM1
from shapes.basics.options import ShapeType
from shapes.basics.functions import get_mins, get_maxs
from shapes.stage.protovector import Vec3
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet

logger = logging.getLogger("__main__")

class Lattice(object):
    """
    Class **Lattice** - generates a set of molecules or molecular shapes arranged on a lattice.

    Parameters
    ----------
    [nx, ny, nz] : list[int]
        Number of nodes on three primary axes
    mols_inp : list[MoleculeSet]
        A minimal set of *distinct* molecular species (input)
    mols_out : list[MoleculeSet]
        The *final* set (list) of molecules arranged in a ring configuration in XY plane (output)
    """

    def __init__(
        self,
        nlat: list[int] = [1, 1, 1],
        mols_inp: list[MoleculeSet] = None,
        mols_out: list[MoleculeSet] = None,
        latt_type: ShapeType = ShapeType.LCUB
    ):
        self.nx = 1
        self.ny = 1
        self.nz = 1
        self.nlat = nlat
        if nlat[0] > 1:
            self.nx = nlat[0]
        if nlat[1] > 1:
            self.ny = nlat[1]
        if nlat[2] > 1:
            self.nz = nlat[2]
        self.mols_inp = mols_inp
        self.mols_out = mols_out
        self.type = ShapeType.LCUB
        if latt_type in {
            ShapeType.LCUB,
            ShapeType.LBCC,
            ShapeType.LFCC,
            ShapeType.LHCP}:
            self.type = latt_type

    def __del__(self):
        if self.mols_inp is not None:
            del self.mols_inp
        if self.mols_out is not None:
            del self.mols_out

    def make(
        self,
        nlat: list[int] = [1, 1, 1],
        gbox: list | Vec3 = None,
        mols_inp: list[MoleculeSet] = None,
        mols_out: list[MoleculeSet] = None,
        alpha: float = 0.0,
        theta: float = 0.0,
        hbuf:  float = 0.0,
        ishape:  int = 6,
        org_node: list = [0,0,0],
        rcut: float | list[float] = 0.0,
    ):
        """
        Refactor of the lattice(s) generation method.

        Parameters
        ----------
        nlat : list[int]
            Number of nodes [nx, ny, nz] on three axes.
        gbox : list
            Box dimensions to be updated in-place with computed lattice size.
        mols_inp : list[MoleculeSet]
            Input molecular templates.
        mols_out : list[MoleculeSet]
            Output list to populate with lattice molecules.
        alpha : float, optional
            Azimuth rotation angle (degrees).
        theta : float, optional
            Polar rotation angle (degrees).
        hbuf : float, optional
            Buffer distance added to bounding box.
        ishape : int, optional
            Lattice geometry: 6 for cubic, other for hexagonal.
        rcut: float | list[float], optional
            Cutoff radius for lattice node inclusion when extracting subsets.
        verbose : bool, optional
            Verbose logging flag.

        Returns
        -------
        None
            Modifies ``mols_out`` and ``gbox`` in-place.
        """
        Sqrt3o2 = sqrt(3.0)/2.0
        Sqrt2o3 = sqrt(2.0/3.0)

        # AB: definitions from shapes.options.ShapeType
        # LCUB = 6  # simple cubic lattice (CUB)
        # LBCC =-6  # body-centered cubic (BCC)
        # LFCC = 7  # face-centered cubic (BCC)
        # LHCP =-7  # hexagonal close packing (HCP : {AB}_n)
        # is_cub = (ishape == ShapeType.LCUB)
        # is_bcc = (ishape == ShapeType.LBCC)
        # is_fcc = (ishape == ShapeType.LFCC)
        # is_hcp = (ishape == ShapeType.LHCP)

        is_cub = (self.type == ShapeType.LCUB)
        is_bcc = (self.type == ShapeType.LBCC)
        is_fcc = (self.type == ShapeType.LFCC)
        is_hcp = (self.type == ShapeType.LHCP)

        M = 0
        N = max(self.nx, self.ny, self.nz)  # self.nx

        # if N % 2 == 1:
        # offset the lattice to center about the origin 
        # can be useful for odd M only
        #     M = int(N/2)
        #     N = 0

        # AB: unit cell range for all lattices but HCP
        Mrange = list(range(-M, M + N))
        cubCrd = list(itertools.product(Mrange, repeat=3))

        # AB: double the range for HCP
        Mrange2= list(range(-M, M + 2*N))
        cubCrd2= list(itertools.product(Mrange2, repeat=3))

        # print(f"\nMrange ({M}, {N}) = {Mrange}\n")
        # print(f"Coords: \n{sorted(cubCrd)}")

        shift = Vec3()
        rmax = 0.5*float(M+N) - 1000.0*TINY
        rmin = 0.0
        if isinstance(rcut, list) and rcut[0] > 0.5:
            rmax = rcut[0]
            if len(rcut) > 1 and rcut[1] > 0.5:
                rmin = rcut[1]
                if rmin > rmax:
                    rmax = rcut[1]
                    rmin = rcut[0]
        elif isinstance(rcut, float) and rcut > 0.5:
            rmax = rcut

        # AB: 'rmax' is set to half the box size (in units of the lattice cell length)
        # for a particular number of cell repetitions (self.nx);
        # One has to reduce it slightly to exclude artifacts at the box boundaries
        # upon shifting the lattice to make the 'central node' coincide with the origin.
        #
        # AB: Recall that for all lattices (but simple cubic) the repeated cell contains 
        # even number of nodes (rows & columns), so when origin coincides with a node,
        # one can only cut out "half-delta" of the lattice in each direction, 
        # which is what 'rmax' is for.
        #
        # 'shift' puts the origin at the center of the aggregate (i.e. the central node)

        if is_hcp:
            hbuf *= 0.75
            nodd  = (M + N) % 2
            shift = Vec3(-1.0,-Sqrt3o2,-Sqrt2o3)*(M+N-nodd)
            # shift = Vec3(-1.0,-sqrt(3.0)/2.0,-sqrt(2.0)/3.0)*(M+N-1)
        elif is_fcc:
            hbuf *= 2.0
            nodd  = (M + N) % 2
            shift = Vec3(-float(M+N-1)*0.5,-float(M+N-1)*0.5,-float(M+N-nodd)*0.5) 
        elif is_bcc:
            hbuf *= 2.0
            shift = Vec3(-float(M+N-1)*0.5,-float(M+N-1)*0.5,-float(M+N-1)*0.5)
        else:
            shift = Vec3(-float(M+N-1)*0.5,-float(M+N-1)*0.5,-float(M+N-1)*0.5) 

        print(f"\nishape = {ishape} ({is_cub,is_bcc,is_fcc,is_hcp}) hbuf = {hbuf}\n")

        hbox = 0.0
        if len(gbox) > 0:
            hbox = array(gbox) * 0.5
        else:
            logger.error("Missing box dimensions - FULL STOP!!!")
            sys.exit(5)

        if mols_inp:
            self.mols_inp = mols_inp
        if mols_out:
            self.mols_out = mols_out

        mmols = sum(mols.nitems for mols in mols_inp)
        matms = sum(mol.nitems for mols in mols_inp for mol in mols)

        logger.info(
            f"Got {mmols} molecules of {len(mols_inp)} species "
            f"with {matms} atoms in total ..."
        )

        atoms = [
            a for molset in mols_inp for mol in molset.items for a in mol.items
        ]
        atmsN = [a.getName() for a in atoms]
        atmsR = [a.getRvec() for a in atoms]
        matms = len(atmsN)

        logger.debug(
            f"Got {matms} =?= {len(atoms)} atoms with {len(atmsN)} names "
            f"and {len(atmsR)} positions ..."
        )

        logger.info(f"Box(xyz) = {gbox}")
        logger.info(f"Hbx(xyz) = {hbox}")

        if nlat[0] > 1:
            self.nx = nlat[0]
        if nlat[1] > 1:
            self.ny = nlat[1]
        if nlat[2] > 1:
            self.nz = nlat[2]

        # Apply rotation if angles are significant
        if abs(alpha) > TINY or abs(theta) > TINY:
            self._rotate_mols_inp(atmsR, alpha, theta)

        # Center atoms at COG
        vcog = array([0.0, 0.0, 0.0])
        for i in range(len(atmsR)):
            vcog += array(atmsR[i])
        vcog = vcog / float(len(atmsR))

        atmsR = [Vec3(*(array(a.arr3()) - vcog)) for a in atmsR]

        # Compute box dimensions
        vmin, _ = get_mins(atmsR)
        vmax, _ = get_maxs(atmsR)
        cbox, lbox = self._get_bounds(vmin, vmax, hbuf)

        # Update boundary box
        gbox = lbox[:]

        crdPln = []
        bccPln = []
        bccCrd = []
        fccPln = []
        fccPln = []
        fccPln = []
        fccCrd = []
        fccCrd1= []
        fccCrd2= []
        fccCrd3= []
        hcpPln = []
        hcpCrd = []

        offset = array([0.5, 0.5, 0.5])
        crdNodes = cubCrd
        if is_bcc:
            # CUB -> BCC
            offset = array([0.25, 0.25, 0.25])
            bccCrd = cubCrd[:]
            for crd in cubCrd:
                bcc = (
                    float(crd[0]) + 0.5,
                    float(crd[1]) + 0.5,
                    float(crd[2]) + 0.5,
                )
                bccCrd.append(bcc)
                if len(crdPln) < 1 or crd[0] != crdPln[-1][-1][0]:
                    crdPln.append([crd])
                    bccPln.append([bcc])
                else:
                    crdPln[-1].append(crd)
                    bccPln[-1].append(bcc)

            crdNodes = bccCrd
            #print(f"\nBCC coords: \n{sorted(bccCrd)} of {len(bccCrd)} "
            #      f"points\n\n{array(sorted(bccPln))}")
        elif is_fcc:
            # CUB -> FCC
            offset = array([0.25, 0.25, 0.25])
            fccCrd = cubCrd[:]
            for crd in cubCrd:
                fcc1 = (
                    float(crd[0]),
                    float(crd[1]) + 0.5,
                    float(crd[2]) + 0.5,
                )
                fccCrd.append(fcc1)
                fccCrd1.append(fcc1)
                fcc2 = (
                    float(crd[0]) + 0.5,
                    float(crd[1]) + 0.5,
                    float(crd[2]),
                )
                fccCrd.append(fcc2)
                fccCrd2.append(fcc2)
                fcc3 = (
                    float(crd[0]) + 0.5,
                    float(crd[1]),
                    float(crd[2]) + 0.5,
                )
                fccCrd.append(fcc3)
                fccCrd3.append(fcc3)
                if len(crdPln) < 1 or crd[0] != crdPln[-1][-1][0]:
                    crdPln.append([crd])
                    fccPln.append([fcc1,fcc2,fcc3])
                else:
                    crdPln[-1].append(crd)
                    fccPln[-1].extend([fcc1,fcc2,fcc3])

            crdNodes = fccCrd
            #print(f"\nFCC coords: \n{sorted(fccCrd)} of {len(fccCrd)} "
            #        f"points\n\n{array(sorted(fccPln))}")

        elif is_hcp:
            # CUB -> HCP
            # offset = array([0.0, 0.0, 0.0])
            offset = array([0.25, Sqrt3o2*0.333333, Sqrt2o3*0.5])

            Mrange2= list(range(-M, M + 2*N))
            cubCrd2= list(itertools.product(Mrange2, repeat=3))
            #print(f"\nMrange2 ({M}, {N}) = {Mrange2}\n")
            #print(f"Coords ({len(cubCrd2)}): \n{sorted(cubCrd2)}")

            gbox[0] *= 2.0
            gbox[1] *= Sqrt3o2*2.0
            gbox[2] *= Sqrt2o3*2.0
            for crd in cubCrd2:
                hcp = (
                    float(crd[0]) + ( (crd[1] + crd[2]) % 2 ) * 0.5,    # x
                    (float(crd[1]) + ( crd[2] % 2 ) / 3.0 ) * Sqrt3o2,  # y
                    float(crd[2]) * Sqrt2o3,                            # z
                )
                hcpCrd.append(hcp)
                if len(crdPln) < 1 or crd[0] != crdPln[-1][-1][0]:
                    hcpPln.append([hcp])
                else:
                    hcpPln[-1].append(hcp)

            crdNodes = hcpCrd
            # print(f"\nHCP coords: \n{sorted(hcpCrd)} of {len(hcpCrd)} "
            #       f"points\n\n{array(sorted(hcpPln))}")

        # else:
        #     # CUB
        #     print(f"\nCUB coords: \n{sorted(cubCrd)} of {len(cubCrd)} "
        #           f"points\n\n{array(sorted(crdPln))}")

        hbox = gbox*0.5
        #print(f"Boxes: {cbox} -> {lbox} -> {gbox} -> {hbox}")

        is_cut = False
        if org_node and len(org_node) == 3:
            if any([ ond >  self.nlat[i] for i, ond in enumerate(org_node) ]):
                #is_cut = False
                rmax = 0.0
                print(f"Keeping the lattice intact (no subset extration, {is_cut}).")
            else:
                is_cut = True
                print(f"Extracting lattice subset around {org_node} within {rmax} ({is_cut}).")

        org_rnode = Vec3()
        natms = 0
        for cn in crdNodes:
            acn = (cn+offset)*cbox-hbox

            if is_hcp:
                ccn = cn * array([0.5, 0.5/Sqrt3o2, 0.5/Sqrt2o3])
                if is_cut:
                    if ( 
                        ccn[0] < self.nlat[0] and 
                        ccn[1] < self.nlat[1] and 
                        ccn[2] < self.nlat[2] and
                        rmin <= (Vec3(*cn)+shift).norm() <= rmax
                    ):
                        self._place_mols_inp_at_node(
                            atmsR, acn, mols_inp, mols_out, natms
                    )
                elif (
                    ccn[0] < self.nlat[0] and 
                    ccn[1] < self.nlat[1] and 
                    ccn[2] < self.nlat[2]
                ):
                    self._place_mols_inp_at_node(
                        atmsR, acn, mols_inp, mols_out, natms
                )
            elif is_cut: 
                if (
                    cn[0] < self.nlat[0] and 
                    cn[1] < self.nlat[1] and 
                    cn[2] < self.nlat[2] and
                    rmin <= (Vec3(*cn)+shift).norm() <= rmax
                ):
                    self._place_mols_inp_at_node(
                        atmsR, acn, mols_inp, mols_out, natms
                    )
            elif (
                cn[0] < self.nlat[0] and 
                cn[1] < self.nlat[1] and 
                cn[2] < self.nlat[2] 
            ):
                self._place_mols_inp_at_node(
                    atmsR, acn, mols_inp, mols_out, natms
                )

        for mols in mols_out:
            org_rnode += mols.getRcog(isupdate=True)
        org_rnode /= float(len(mols_out))

        return ( gbox, org_rnode )

    # end Lattice.make(...)

    def _rotate_mols_inp(self, axyz, alpha: float, theta: float, 
                            gbox: Vec3 = None, hbox: Vec3 = None) -> None :
        """
        Rotate input molecules to align with specified angles.

        Parameters
        ----------
        axyz : list[Vec3]
            Atom position vectors.
        alpha : float
            Azimuth angle (degrees).
        theta : float
            Polar angle (degrees).

        Returns
        -------
        list[Vec3]
            Rotated atom positions.
        """

        matms = len(axyz)
        vmin = []
        imin = []
        vmax = []
        imax = []

        if abs(alpha) > TINY or abs(theta) > TINY:
            # initial rotation angle on XY plane
            alpha = alpha * Degs2Rad
            # initial rotation angle between Z-axis and XY plane
            theta = theta * Degs2Rad
            cosa = cos(alpha)
            sina = sin(alpha)
            cost = cos(theta)
            sint = sin(theta)

            vmin, imin = get_mins(axyz)
            vmax, imax = get_maxs(axyz)

            logger.info(f"Box(xyz) = {gbox}")
            logger.info(f"Hbx(xyz) = {hbox}")
            logger.info(f"Min(xyz) = {vmin} @ {imin}")
            logger.info(f"Max(xyz) = {vmax} @ {imax}")
            #logger.info(f"Min(xyz) = {vmin} @ {imin}, Max(xyz) = {vmax} @ {imax}")
            #logger.info(f"Min(xyz) = {vmin} @ {imin}, Max(xyz) = {vmax} @ {imax}")

            mint = imin[2]
            mext = imax[2]

            # the primary alignment vector for molecule
            # vec0 = array(axyz[mext]) - array(axyz[mint])
            vec0 = axyz[mext] - axyz[mint]

            # the initial alignment vector (director)
            # vec2 = array([cosa * cost, sina * cost, sint])
            vec2 = Vec3(*[cosa * cost, sina * cost, sint])

            # rotation matrix to align vec0 || vec2 (no scaling)
            rotM = vec0.getMatrixAligningTo(vec2)

            # the 'origin' is midway between the tips
            # vorg = (axyz[mext] + axyz[mint]) * 0.5

            # place the read-in molecule(s) in correct orientation
            for i in range(matms):
                vec1 = axyz[i].arr3()  # - vorg.arr3()
                vec3 = dot(rotM, vec1)
                diff = norm(vec1) - norm(vec3)
                if diff * diff > TINY:
                    logger.info(f"Vector diff upon rotation ({i}) = {diff}")
                axyz[i] = Vec3(*list(vec3))
                # axyz[i] = list(vec3)
    
    # end of _rotate_mols_inp()

    def _center_mols_inp_at_cog(self, axyz: list[Vec3]) -> list[Vec3]:
        """
        Center input molecules at their center of geometry.

        Parameters
        ----------
        axyz : list[Vec3]
            Atom position vectors.

        Returns
        -------
        list[Vec3]
            Centered atom positions.
        """

        vcog = array([0.0, 0.0, 0.0])
        for i in range(len(axyz)):
            vcog += array(axyz[i])
        vcog = vcog / float(len(axyz))

        return [Vec3(*(array(a.arr3()) - vcog)) for a in axyz]
    
    # end of _center_mols_inp_at_cog()

    def _get_bounds(self, vmin, vmax, hbuf: float):
        """
        Obtain input and output box dimensions.

        Parameters
        ----------
        vmin : array-like
            Minimum coordinates.
        vmax : array-like
            Maximum coordinates.
        hbuf : float
            Buffer added to box size.

        Returns
        -------
        tuple[array, array]
            (per-molecule box, total lattice box)
        """
        cbox = array(
            [vmax[i] - vmin[i] + hbuf for i in range(3)]
        )
        lbox = array(
            [
                cbox[0] * self.nx,
                cbox[1] * self.ny,
                cbox[2] * self.nz,
            ]
        )
        logger.debug(f"Lbox(xyz) = {lbox}, Cbox(xyz) = {cbox}")
        return cbox, lbox

    def _place_mols_inp_at_node(self, atms, offset, mols_inp, mols_out, natm):
        """
        Place input molecules at a lattice node (offset).

        Parameters
        ----------
        atms : list[Vec3]
            Template atom positions (centered).
        offset : array
            Displacement vector for this lattice node.
        mols_inp : list[MoleculeSet]
            Input molecular templates.
        mols_out : list[MoleculeSet]
            Output container.
        natm : int
            Current atom index tracker.

        Returns
        -------
        int
            Updated atom index.
        """
        for m, molset_inp in enumerate(mols_inp):
            # Ensure output container has this species
            while len(mols_out) <= m:
                mols_out.append(
                    MoleculeSet(m, 0, sname=molset_inp.name, stype="output")
                )

            for mol_template in molset_inp.items:
                mlast = len(mols_out[m].items)
                mols_out[m].addItem(
                    Molecule(mindx=mlast, aname=mol_template.name, atype="output")
                )

                for ia in range(mol_template.nitems):
                    new_pos = atms[natm].arr3() + offset
                    mols_out[m].items[mlast].addItem(
                        Atom(
                            aname=mol_template.items[ia].name,
                            atype=mol_template.items[ia].type,
                            aindx=ia,
                            arvec=Vec3(*new_pos),
                        )
                    )
                    natm += 1
        return natm

    # end Lattice.makeNew(...)

# end of class Lattice()
