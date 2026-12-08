"""
.. module:: protolayer
   :platform: Linux - tested, Windows [WSL Ubuntu] - tested
   :synopsis: provides classes for generating lamellae molecular structures

.. moduleauthor:: Dr Valeria Losasso <valeria.losasso[@]stfc.ac.uk>

The module contains class Layer(object)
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
#  Contrib: Dr Valeria Losasso (c) 2024          #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#          (Layer class and relevant tests)    #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"

# from math import sqrt, sin, cos  #, acos, asin
import logging
from numpy import array, ndarray
from shapes.basics.globals import TINY
from shapes.stage.protovector import Vec3
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
import random

logger = logging.getLogger("__main__")


class Layer(object):
    """
    Class **Layer** - generates a set of molecules arranged in a 'bilayer' or 'monolayer' configuration.

    If `zsep = 0` (default), the two leaflets are separated by distance `dmin` (nm)
    between the *interior* atoms defined by `mint` indices for each species.

    In contrast, if `zsep > 0`, the two leaflets are placed so that distance `zsep` (nm)
    is maintained between their exterior atoms defined by `mext` indices for each species.
    In this case `zsep` determines the initial width of the bilayer, which is more convenient
    than setting the distance between tails in *multicomponent* bilayers since specific
    atoms in the lipid head groups are placed on the same surface(s).

    Parameters
    ----------
    zsep : float
        Z separation within the bilayer to be generated
    dmin : float
        spacing in x-y between bilayer molecules
    nside : int
        Number of molecules on each side of the bilayer
    layer_type: str
        Layer type ('bilayer' or 'monolayer')
    mols_inp : list[MoleculeSet]
        A minimal set of *distinct* molecular species (input)
    mols_out : list[MoleculeSet]
        The *final* set (list) of molecules arranged in a bilayer configuration in XY plane (output)
    frcs : list[float]
        List of fractions for *different* molecules 
    target_total_mols: int
        Optional total number of lipids to place. This is used when a
        protein:lipid ratio is provided. The membrane grid may contain
        more available sites than this, but only target_total_mols sites
        are populated so the requested lipid count is respected.
    exclusion_center_xy : float
        Optional centre of an exclusion region in the membrane plane.
        Lipid placement sites inside the exclusion region are skipped
        during membrane construction.
    exclusion_radius : float
        Radius (nm) of a circular exclusion region. This is intended
        to represent the projected footprint of a membrane protein,
        allowing membrane construction around the protein rather than
        inserting the protein afterwards and deleting overlapping
        lipids.
    exclusion_shape : str    
        Shape used for the membrane exclusion region. Supported
        values are "circle" and "box". The default is "circle",
        which uses the projected radial footprint of the
        oriented protein. The "box" option uses the axis-aligned
        XY bounding box of the oriented protein footprint.
    exclusion_half_width : float
        Half-width (nm) of a rectangular exclusion region in the
    membrane XY plane. Used when exclusion_shape == "box".
    exclusion_half_height : float
        Half-height (nm) of a rectangular exclusion region in the
        membrane XY plane. Used when exclusion_shape == "box".
    """

    def __init__(
        self,
        zsep: float = 0.0,
        dmin: float = 0.5,
        nside: int = 0,
        layer_type: str = None,
        mols_inp: list[MoleculeSet] = None,
        mols_out: list[MoleculeSet] = None,
        frcs: list = None,
    ):
        self.zsep = zsep
        self.dmin = dmin
        self.nside = nside
        self.layer_type = layer_type
        self.mols_inp = mols_inp
        self.mols_out = mols_out
        self.frcs = frcs

    def __del__(self):
        if getattr(self, "mols_inp", None) is not None:
            del self.mols_inp
        if getattr(self, "mols_out", None) is not None:
            del self.mols_out

    def make(
        self,
        zsep: float = 0.0,
        nside: int = 0,
        layer_type: str = None,
        dmin: float = 0.0,
        mols_inp: list = None,
        mols_out: list = None,
        frcs: list = None,
        target_total_mols=None,
        inv_vec: list | None = None,
        # VL: Reserve a circular region in the membrane plane.
        # VL: This will later be used to account for the projected
        # VL: footprint of an oriented membrane protein, avoiding
        # VL: post-generation lipid deletion and preserving the
        # VL:requested lipid fractions and protein:lipid ratio.
        exclusion_center_xy: tuple[float, float] | None = None,
        exclusion_radius: float = 0.0,
        exclusion_shape: str = "circle",
        exclusion_half_width: float = 0.0,
        exclusion_half_height: float = 0.0,
        ):
        """
        Takes a minimal set of distinct molecules as input and populates
        a planar Layer instance where molecules are placed so that their 
        bone vectors are normal to XY plane.

        :param zsep:
            Z separation within the bilayer to be generated
        :param nside:
            Number of molecules on each side of the XY square
        :param layer_type:
            Layer type ('bilayer' or 'monolayer')
        :param dmin:
            Minimum distance (spacing) between molecules in the XY plane
        :param mols_inp:
            List of *distinct* template molecules, each in its own molecular set (input)
        :param mols_out:
            List of output molecular sets, each corresponding to the input species (output)
        :param inv_vec:
            List of multiplyers for 3D coordinates in the second layer
        :param exclusion_center_xy:
            Optional (x, y) coordinates of the center of a circular
            exclusion region in the membrane plane. Lipid placement
            sites whose centers fall within the exclusion radius are
            skipped during monolayer/bilayer construction.
        :param exclusion_radius:
            Radius (nm) of the circular exclusion region used to
            reserve space for an inserted protein. A value <= 0
            disables exclusion and generates a full membrane.
        :param exclusion_shape:
            Shape used for the membrane exclusion region. Supported
            values are "circle" and "box". The default is "circle".
        :param exclusion_half_width:
            Half-width (nm) of a rectangular exclusion region in the
            membrane XY plane. Used when exclusion_shape == "box".
        :param exclusion_half_height:
            Half-height (nm) of a rectangular exclusion region in the
            membrane XY plane. Used when exclusion_shape == "box".
        :return: None (molecules are appended to ``mols_out`` in-place)
        """

        # AB: reset attributes of self if meaningful input is provided
        # AB: otherwise attempt using attributes of self (if meaningful)

        if isinstance(mols_inp, list) and len(mols_inp) > 0:
            # reset self.mols_inp with the current input
            self.mols_inp = mols_inp
        elif isinstance(self.mols_inp, list) and len(self.mols_inp) > 0:
            # reset local mols_inp
            mols_inp = self.mols_inp
        else:
            # AB: raise Exception(message)
            raise TypeError(
                f"{self.__class__.__name__}.make(): "
                f"Incorrect type of 'mols_inp' - must be non-empty list"
            )

        if isinstance(mols_out, list) and len(mols_out) > 0:
            # reset self.mols_out with the current input
            self.mols_out = mols_out
        elif isinstance(self.mols_out, list) and len(self.mols_out) > 0:
            # reset local mols_out
            mols_out = self.mols_out
        else:
            # raise Exception(message) and halt execution
            raise TypeError(
                f"{self.__class__.__name__}.make(): "
                f"Incorrect type of 'mols_out' - must be non-empty list"
            )

        if frcs is not None:
            random.seed(121314131)
            if isinstance(frcs, list):
                self.frcs = frcs
            elif isinstance(self.frcs, list):
                frcs = self.frcs
            logger.info(f"The given list of fractions: {self.frcs}")
            # If frcs is nested, flatten it
            if self.frcs and isinstance(self.frcs[0], list):
                frcs = self.frcs[0]

            # AB: the below is erroneous
            # If the list is flattened, re-compose it into top (first half) and bottom (second half)
            # if len(mols_inp) == len(frcs) // 2: 
            #     half = len(frcs) // 2
            #     frcs_upper = [frc * 2 for frc in frcs[0:half]]
            #     frcs_lower = [frc * 2 for frc in frcs[half:len(frcs)]] 
            # else: # if there is same composition for top and bottom
            #     frcs_upper = frcs_lower = frcs

        # zsep == 0 => default (dmin) separation between 'interior' atoms
        # zsep > 0  => separation between 'exterior' atoms (exposed to solution)
        # zsep > 0 serves as the initial width of the bilayer which is more convenient
        # than setting the distance between tails in *multicomponent* bilayers
        # since specific atoms in the lipid head groups are placed on the same surface
        if zsep > TINY:
            self.zsep = zsep
        elif self.zsep > TINY:
            zsep = self.zsep
        if zsep < -TINY:
            raise ValueError(
                f"{self.__class__.__name__}.make(): "
                f"Incorrect input for 'zsep' - must be >= 0"
            )

        if nside > 0:
            self.nside = nside
        elif self.nside > 0:
            nside = self.nside
        else:
            raise ValueError(
                f"{self.__class__.__name__}.make(): "
                f"Incorrect input for 'nside' = {nside} - must be > 0"
            )

        if dmin > TINY:
            self.dmin = dmin
        elif self.dmin > TINY:
            dmin = self.dmin
        else:
            raise ValueError(
                f"{self.__class__.__name__}.make(): "
                f"Incorrect input for 'dmin' = {dmin} - must be > 0"
            )

        if layer_type is None:
            layer_type = self.layer_type
        if layer_type not in {"bilayer", "monolayer"}:
            raise ValueError(
                f"{self.__class__.__name__}.make(): "
                f"Invalid layer_type={layer_type!r}; expected 'bilayer' or 'monolayer'"
            )

        # AB: make sure the inversion list (or array) is suitable
        if inv_vec is not None and len(inv_vec) == 3 and (
            isinstance(inv_vec, list) or isinstance(inv_vec, ndarray)
        ):
            normalized_inv = []
            for iv in inv_vec:
                if iv > TINY:
                    normalized_inv.append(1.0)
                elif iv < -TINY:
                    normalized_inv.append(-1.0)
                else:
                    normalized_inv.append(0.0)
            normalized_inv[2] = -1.0
            inv_vec = array(normalized_inv)
        else:
            inv_vec = array([-1.0, -1.0, -1.0])

        isZext = False
        zini = 0.0
        if zsep < TINY:
            zini = 0.5 * dmin
        else:
            zini = 0.5 * zsep
            isZext = True

        # offset the two monolayers with respect to each other
        # to reduce chances of atom clashes due to leaflets' intercalation
        offset = dmin * 0.25
        z_axis = array([0.0, 0.0, 1.0])
        for m in range(len(mols_inp)):
            # AB: get reference atom index
            if layer_type == 'bilayer':
                mref = mols_inp[m][0].getBoneInt()
            elif layer_type == 'monolayer':
                mref = mols_inp[m][0].getBoneExt()
            if isZext:
                mref = mols_inp[m][0].getBoneExt()
            for n in range(len(mols_inp[m])):
                # align the molecule to the z axis
                # upon alignment mint-th atom is placed at the origin
                mols_inp[m][n].alignBoneToVec(z_axis)
                #logger.debug(f"Z-aligned molecule Rvec() = {mols_inp[m][n].getRvec()} ")
                # AB: get the Z shift
                if layer_type == 'monolayer':
                    z_mint = -zini - (mols_inp[m][n].items[mref].rvec[2])
                else:
                    z_mint = zini - mols_inp[m][n].items[mref].rvec[2]
                # AB: translate the molecule
                # AB: this relies on full inversion:
                mols_inp[m][n].moveBy(Vec3(-offset, -offset, z_mint))
                # AB: this works in general:
                # mols_inp[m][n].moveBy(Vec3(0.0, 0.0, z_mint))

        logger.info(f"NOTE: Fractions in leaflet 1: {frcs}")

        upper_target_mols = None
        lower_target_mols = None

        # For bilayers, protein_lipid_ratio is defined using the total lipid
        # count across both leaflets. Split the requested total between the
        # two leaflets while preserving the exact total. If the total is odd,
        # the extra lipid is assigned to the lower leaflet.
        if target_total_mols is not None:
            if layer_type == "bilayer":
                upper_target_mols = target_total_mols // 2
                lower_target_mols = target_total_mols - upper_target_mols
            else:
             upper_target_mols = target_total_mols

        # create upper monolayer from single molecule input
        # this relies on full inversion:
        self.create_monolayer(nside, dmin, 0.0, mols_inp, mols_out, frcs, target_mols=upper_target_mols, exclusion_center_xy=exclusion_center_xy, exclusion_radius=exclusion_radius, exclusion_shape=exclusion_shape, exclusion_half_width=exclusion_half_width, exclusion_half_height=exclusion_half_height,)
        # AB: this works in general:
        # self.create_monolayer(nside, dmin, -offset, mols_inp, mols_out, frcs)

        for m in range(len(mols_inp)):
            for n in range(len(mols_inp[m])):
                # AB: apply coordinates inversion
                # AB: full inversion doubles the offsets in XYZ
                for i in range(len(mols_inp[m][n])):
                    mols_inp[m][n][i].rvec[0] = (
                            inv_vec[0] * mols_inp[m][n][i].rvec[0]
                    )
                    mols_inp[m][n][i].rvec[1] = (
                            inv_vec[1] * mols_inp[m][n][i].rvec[1]
                    )
                    mols_inp[m][n][i].rvec[2] = (
                            inv_vec[2] * mols_inp[m][n][i].rvec[2]
                    )
                #logger.debug(f"Z-aligned molecule' Rvec() = {mols_inp[m][n].getRvec()}")

        if self.frcs and isinstance(self.frcs[0], list) and len(self.frcs) > 1:
            frcs = self.frcs[1]

        nmols1 = [ len(mols) for mols in mols_out]
        logger.info(f"Molecules in leaflet 1: {nmols1}")

        logger.info(f"Fractions in leaflet 2: {frcs}")

        # create second layer
        # AB: this relies on full inversion:
        self.create_monolayer(nside, dmin, 0.0, mols_inp, mols_out, frcs, target_mols=lower_target_mols, exclusion_center_xy=exclusion_center_xy, exclusion_radius=exclusion_radius, exclusion_shape=exclusion_shape, exclusion_half_width=exclusion_half_width, exclusion_half_height=exclusion_half_height,)

        # AB: this works in general:
        # self.create_monolayer(nside, dmin, -offset, mols_inp, mols_out, frcs)

        nmols2 = [ len(mols)-nmols1[im] for im, mols in enumerate(mols_out)]
        logger.info(f"Molecules in leaflet 2: {nmols2}")

    # end of make()

    def create_monolayer(self, nside, dmin, offset, mols_inp, mols_out, frcs, target_mols=None, exclusion_center_xy=None,
    exclusion_radius=0.0, exclusion_shape="circle", exclusion_half_width=0.0, exclusion_half_height=0.0,):
        """ target_mols:
        Optional number of lipid molecules to place in this leaflet or
        monolayer. If provided, the available lattice sites are reduced
        to a compact centred subset before lipid species are assigned."""
        natms = 0
        # VL: create a list of all possible placement sites in the XY plane, 
        # VL: excluding those that fall within the specified exclusion region (if any)
        all_sites = []
        for i in range(nside):
            for j in range(nside):
                x = (i + 1) * dmin + offset
                y = (j + 1) * dmin + offset

                if exclusion_center_xy is not None:
                    dx = x - exclusion_center_xy[0]
                    dy = y - exclusion_center_xy[1]

                    # Reserve membrane lattice sites according to the requested
                    # footprint model. The circular model is the default,
                    # matching the first-order cylindrical approximation.
                    # The rectangular model remains available to reduce
                    # over-exclusion for elongated proteins.
                    if exclusion_shape == "box":
                        if (
                            exclusion_half_width > 0.0
                            and exclusion_half_height > 0.0
                            and abs(dx) < exclusion_half_width
                            and abs(dy) < exclusion_half_height
                        ):
                            continue

                    elif exclusion_shape == "circle":
                        if (
                            exclusion_radius > 0.0
                            and dx * dx + dy * dy < exclusion_radius * exclusion_radius
                        ):
                            continue

                    else:
                        raise ValueError(
                            f"Unknown exclusion_shape='{exclusion_shape}'. "
                            "Use 'box' or 'circle'."
                        )

                all_sites.append((i, j))

        # The nside calculation ensures that enough sites exist, but it may
        # leave more sites than required because nside is discrete and square.
        # When an exact lipid count is requested, select only target_mols
        # available sites. We choose the sites closest to the membrane centre
        # so the resulting patch remains compact and centred around the
        # protein footprint.
        if target_mols is not None:
            if target_mols > len(all_sites):
                raise ValueError(
                    f"Requested {target_mols} lipids but only "
            f"{len(all_sites)} placement sites are available."
             )

            # Keep a compact membrane patch centred on the membrane/grid centre.
            # all_sites stores grid indices (i, j), not physical coordinates, so
            # convert each site back to its XY coordinate before computing the
            # distance. The protein footprint exclusion has already removed
            # overlapping sites; this step only chooses which remaining sites are
            # kept to satisfy the exact lipid count.
            cx = 0.5 * (self.nside + 1) * dmin
            cy = 0.5 * (self.nside + 1) * dmin

            all_sites = sorted(
                all_sites,
                key=lambda site: (
                    ((site[0] + 1) * dmin + offset - cx) ** 2
                    + ((site[1] + 1) * dmin + offset - cy) ** 2
                ),
            )[:target_mols] # take the first target_mols sites after sorting by distance to the centre

        total_mols = len(all_sites) # fractions are applied to the actual available sites after footprint exclusion
                                    # So the lipid fractions are respected among placed lipids.

        if not frcs:
            frcs = [1 / len(mols_inp)] * len(mols_inp)

        # If there is more than one molecule type, create a random list of indices based on their proportion
        if frcs:
            mol_counts = [round(f * total_mols) for f in frcs]
            while sum(mol_counts) < total_mols:
                mol_counts[mol_counts.index(max(mol_counts))] += 1
            while sum(mol_counts) > total_mols:
                mol_counts[mol_counts.index(max(mol_counts))] -= 1

            # Create and shuffle index list
            mol_choices = []
            for idx, count in enumerate(mol_counts):
                mol_choices.extend([idx] * count)
            random.shuffle(mol_choices)

            # Generate monolayer with randomised molecule types based on fracs
            mol_index = 0
            for mol_index, (i, j) in enumerate(all_sites):
                m = mol_choices[mol_index]

                # Compute grid position from allowed site list
                shift = Vec3((i + 1) * dmin + offset, (j + 1) * dmin + offset, 0.0)

                new_mol = Molecule(mindx=mols_out[m].nitems, aname=mols_inp[m][0].name, atype="output")

                for atom in mols_inp[m][0]:
                    vec0 = atom.getRvec()
                    vec2 = vec0 + shift
                    new_mol.addItem(Atom(aname=atom.name, atype=atom.type, aindx=natms, arvec=Vec3(*vec2)))
                    natms += 1

                mols_out[m].addItem(new_mol)

        else:  # old routine for one single molecule
            for m in range(len(mols_inp)):
                # AB: in general, all template molecules in list mols_inp[m] must be the same (except their positions)
                # AB: but for the bilayer scenario there is only one template molecule per species
                matms = len(mols_inp[m][0])
                for k in range(nside):
                    # iterate over molecules on each side of the monolayer
                    mlast = mols_out[m].nitems
                    mols_out[m].addItem(
                        Molecule(mindx=mlast, aname=mols_inp[m][0].name, atype="output")
                    )
                    for i in range(matms):
                        vec0 = mols_inp[m][0].items[i].getRvec()
                        # replicate over x
                        vec1 = Vec3((k + 1) * dmin + offset, offset, 0.0)
                        vec2 = vec0 + vec1
                        # AB: translate the molecule
                        # mols_inp[m][n].moveBy(Vec3(offset, offset, z_mint))
                        mols_out[m].items[mlast].addItem(
                            Atom(
                                aname=mols_inp[m][0].items[i].name,
                                atype=mols_inp[m][0].items[i].type,
                                aindx=natms,
                                arvec=Vec3(*vec2),
                            )
                        )
                        natms += 1
                    for k1 in range(nside - 1):
                        # expand along y
                        mlast = mols_out[m].nitems  # len(mols_out[m].items)
                        mols_out[m].addItem(
                            Molecule(mindx=mlast, aname=mols_inp[m][0].name, atype="output")
                        )
                        for i in range(matms):
                            vec0 = mols_inp[m][0].items[i].getRvec()
                            # replicate all the molecules in x over y
                            vec1 = Vec3((k + 1) * dmin + offset, (k1 + 1) * dmin + offset, 0.0)
                            vec2 = vec0 + vec1
                            mols_out[m].items[mlast].addItem(
                                Atom(
                                    aname=mols_inp[m][0].items[i].name,
                                    atype=mols_inp[m][0].items[i].type,
                                    aindx=natms,
                                    arvec=Vec3(*vec2),
                                )
                            )
                            natms += 1

    # end of create_monolayer0()

    def estimate_protein_exclusion_radius(
        self,
        protein_molset,
        alpha=0.0,
        theta=90.0,
        orient_axis="principal",
        safety_margin=0.0,
    ):
        """
        Estimate the projected membrane footprint of an oriented protein.

        The protein is copied and rotated using the same orientation
        parameters employed during membrane-protein construction. The
        maximum radial distance of any atom from the projected XY centre
        is used to define a circular exclusion region.

        This circular footprint is a first-order approximation intended
        to reserve membrane area before lipid placement. Although it may
        overestimate the excluded area for elongated proteins, it avoids
        the need to remove overlapping lipids after membrane generation
        and provides the foundation for future protein:lipid ratio
        controlled membrane sizing.
        """

        if protein_molset is None or len(protein_molset) == 0:
            raise ValueError("protein_molset is empty")

        protein_in = protein_molset[0]

        protein = Molecule(
            mindx=protein_in.indx,
            aname=protein_in.name,
            atype=protein_in.type,
        )

        for atom in protein_in:
            protein.addItem(
                Atom(
                    aname=atom.name,
                    atype=atom.type,
                    aindx=atom.indx,
                    arvec=Vec3(
                        atom.rvec[0],
                        atom.rvec[1],
                        atom.rvec[2],
                    ),
                )
            )

        if orient_axis == "principal":
            protein.rotatePrincipalAxisTo(alpha=alpha, theta=theta)

        elif orient_axis == "bone":
            protein.rotateBoneTo(alpha=alpha, theta=theta)

        elif orient_axis in (None, "none"):
            pass

        else:
            raise ValueError(
                f"Unknown orient_axis='{orient_axis}'. "
                "Use 'principal', 'bone', or 'none'."
            )

        xs = [atom.rvec[0] for atom in protein]
        ys = [atom.rvec[1] for atom in protein]

        cx = 0.5 * (min(xs) + max(xs))
        cy = 0.5 * (min(ys) + max(ys))

        # Determine the smallest circle centred on the projected protein
        # centre that encloses all protein atoms in the XY plane.
        radius = 0.0
        for atom in protein:
            dx = atom.rvec[0] - cx
            dy = atom.rvec[1] - cy
            radius = max(radius, (dx * dx + dy * dy) ** 0.5)

        # TODO:
        # Extend circular footprint approximation with a more efficient
        # projected geometry for elongated membrane proteins. The 
        # current implementation may overestimate excluded membrane area.

        return radius + safety_margin 
    
    def estimate_protein_footprint(
        self,
        protein_molset,
        alpha=0.0,
        theta=90.0,
        orient_axis="principal",
        safety_margin=0.0,
        footprint_shape="circle",
    ):
        """
        Estimate the projected membrane footprint of an oriented protein.
        The protein is copied and oriented using the same alpha/theta
        convention used during protein insertion. Its projection onto
        the membrane XY plane is then approximated either by an
        axis-aligned bounding box or by a circular radius.

        The circular footprint is the default and corresponds to the
        first-order cylindrical approximation. The box footprint can
        be used to reduce excessive lipid exclusion for elongated
        proteins.
        """

        if protein_molset is None or len(protein_molset) == 0:
            raise ValueError("protein_molset is empty")

        protein_in = protein_molset[0]

        protein = Molecule(
            mindx=protein_in.indx,
            aname=protein_in.name,
            atype=protein_in.type,
        )

        for atom in protein_in:
            protein.addItem(
                Atom(
                    aname=atom.name,
                    atype=atom.type,
                    aindx=atom.indx,
                    arvec=Vec3(atom.rvec[0], atom.rvec[1], atom.rvec[2]),
                    )
                )
            

        if orient_axis == "principal":
            protein.rotatePrincipalAxisTo(alpha=alpha, theta=theta)
        elif orient_axis == "bone":
            protein.rotateBoneTo(alpha=alpha, theta=theta)
        elif orient_axis in (None, "none"):
            pass
        else:
            raise ValueError(
                f"Unknown orient_axis='{orient_axis}'. "
                "Use 'principal', 'bone', or 'none'."
            )

        xs = [atom.rvec[0] for atom in protein]
        ys = [atom.rvec[1] for atom in protein]

        xmin = min(xs)
        xmax = max(xs)
        ymin = min(ys)
        ymax = max(ys)

        cx = 0.5 * (xmin + xmax)
        cy = 0.5 * (ymin + ymax)

        half_width = 0.5 * (xmax - xmin) + safety_margin
        half_height = 0.5 * (ymax - ymin) + safety_margin

        # Circular approximation retained for compact/cylindrical
        # proteins and for comparison with the earlier implementation.
        radius = 0.0
        for atom in protein:
            dx = atom.rvec[0] - cx
            dy = atom.rvec[1] - cy
            radius = max(radius, (dx * dx + dy * dy) ** 0.5)
        radius += safety_margin

        return {
            "shape": footprint_shape,
            "center_xy": (cx, cy),
            "radius": radius,
            "half_width": half_width,
            "half_height": half_height,
        } 

    def add_protein(
        self,
        protein_molset,
        mols_out,
        center_xy=True,
        zshift=0.0,
        name="PROT",
        alpha=0.0,
        theta=90.0,
        orient_axis="principal",
    ):
        """
        takes a protein MoleculeSet, inserts one protein molecule into 
        generated mols_out, centers it in XY relative to the generated 
        membrane, applies a user-controlled zshift, preserves atom/residue 
        data, rebuilds protein residues after insertion. This way
        proteins are not replicated like lipids during bilayer generation, 
        and exactly one protein is inserted after the membrane is built.

        Parameters
        ----------
        protein_molset
            MoleculeSet containing the protein molecule.
        mols_out
            Existing output MoleculeSet list from Layer.make().
        center_xy
            If True, move protein XY center to the layer XY center.
        zshift
            Shift protein along z relative to the membrane midplane.
            zshift = 0 places the protein center at the membrane center.
        name
            Output molecule-set name for the protein.
        """

        # make sure that protein input exists
        if protein_molset is None or len(protein_molset) == 0:
            raise ValueError("protein_molset is empty")

        # get the first molecule from the protein MolSet
        protein = protein_molset[0]

        # work on a copy so the input protein template is not permanently modified
        protein_in = protein_molset[0]

        protein = Molecule(
            mindx=protein_in.indx,
            aname=protein_in.name,
            atype=protein_in.type,
        )

        for atom in protein_in:
            new_atom = Atom(
                aname=atom.name,
                atype=atom.type,
                aindx=atom.indx,
                arvec=Vec3(
                    atom.rvec[0],
                    atom.rvec[1],
                    atom.rvec[2],
                ),
            )

            if hasattr(atom, "resname"):
                new_atom.resname = atom.resname
            if hasattr(atom, "resid"):
                new_atom.resid = atom.resid
            if hasattr(atom, "chainid"):
                new_atom.chainid = atom.chainid
            if hasattr(atom, "pdb_index"):
                new_atom.pdb_index = atom.pdb_index
            if hasattr(atom, "gro_index"):
                new_atom.gro_index = atom.gro_index

            protein.addItem(new_atom)

        if hasattr(protein, "build_residues"):
            protein.build_residues()

        # orientation choice
        if orient_axis == "principal":
            protein.rotatePrincipalAxisTo(alpha=alpha, theta=theta)

        elif orient_axis == "bone":
            protein.rotateBoneTo(alpha=alpha, theta=theta)

        elif orient_axis in (None, "none"):
            pass

        else:
            raise ValueError(
                f"Unknown orient_axis='{orient_axis}'. "
                "Use 'principal', 'bone', or 'none'."
            )

        # Determine current layer XY extent from output lipid molecules, to center the protein. Determine also the zs for protein shift along z.
        xs = []
        ys = []
        zs = []
        for mset in mols_out: # loop over lipid molecule sets: POPC, CHL1, PSM...
            for mol in mset:  # loop over each molecule in that set
                for atom in mol:  # loop over atoms in each molecule
                    xs.append(atom.rvec[0])
                    ys.append(atom.rvec[1])
                    zs.append(atom.rvec[2])


        # if there are no lipid coordinates, we can't place the protein
        if len(xs) == 0:
            raise ValueError("mols_out is empty; build the layer before adding protein")
        # compute membrane center in XYZ using the bounding box
        layer_cx = 0.5 * (min(xs) + max(xs))
        layer_cy = 0.5 * (min(ys) + max(ys))
        layer_cz = 0.5 * (min(zs) + max(zs))

        # compute protein geometric center
        px = [atom.rvec[0] for atom in protein]
        py = [atom.rvec[1] for atom in protein]
        pz = [atom.rvec[2] for atom in protein]

        prot_cx = 0.5 * (min(px) + max(px))
        prot_cy = 0.5 * (min(py) + max(py))

        # compute translation needed to place protein at membrane center in XY.
        # z is controlled only by the user-provided zshift.
        dx = layer_cx - prot_cx if center_xy else 0.0
        dy = layer_cy - prot_cy if center_xy else 0.0
        dz = layer_cz + zshift

        # find / create output MoleculeSet for protein
        prot_out = None
        # check whether an output MolSet called PROT already exists
        for mset in mols_out:
            if mset.name == name:
                prot_out = mset
                break
        # if it doesn't exist, create a new output MolSet for the protein
        if prot_out is None:
            prot_out = MoleculeSet(len(mols_out), 0, sname=name, stype="output")
            mols_out.append(prot_out)

        # create a new output Molecule for the inserted protein.
        # We do not directly reuse the input protein object, because we need
        # translated coordinates.
        new_mol = Molecule(
            mindx=prot_out.nitems,
            aname=name,
            atype="output",
        )

        # compute the next atom index after all atoms already in mols_out
        natms = sum(len(mol) for mset in mols_out for mol in mset)

        # copy every protein atom into the new molecule with translated coordinates.
        for atom in protein:
            new_atom = Atom(
                aname=atom.name,
                atype=atom.type,
                aindx=natms,
                arvec=Vec3(
                    atom.rvec[0] + dx,
                    atom.rvec[1] + dy,
                    atom.rvec[2] + dz,
                ),
            )

            # preserve protein residue metadata
            if hasattr(atom, "resname"):
                new_atom.resname = atom.resname
            if hasattr(atom, "resid"):
                new_atom.resid = atom.resid
            if hasattr(atom, "chainid"):
                new_atom.chainid = atom.chainid
            if hasattr(atom, "pdb_index"):
                new_atom.pdb_index = atom.pdb_index

            # add copied atom to the translated protein molecule
            new_mol.addItem(new_atom)
            # increment atom index
            natms += 1

        # rebuild residue hierarchy on the translated protein molecule.
        # This recreates:
        # PROT molecule -> LEU 1, SER 2, ...
        if hasattr(new_mol, "build_residues"):
            new_mol.build_residues()
        # add the translated protein molecule to the output protein MolSet
        prot_out.addItem(new_mol)
        # return the output protein MolSet
        return prot_out


# end of class Layer(object)
