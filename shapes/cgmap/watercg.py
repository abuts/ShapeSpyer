# import sys

import time
import numpy as np
from shapes.basics.functions import sec2hms
from itertools import combinations

from shapes.basics.functions import pbc  #, timing
from shapes.stage.protovector import Vec3
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet

def cluster_molset(box, wmolset: MoleculeSet = None, wpars: dict = None):

    def unique_groups(all_groups, n_points):
        """
        Given a list of all valid molecule groups,
        select a subset where no point repeats.
        Greedy approach: linear in number of groups.

        Parameters
        ----------
        all_groups: array-like[array-like[int]]
            Valid groups of molecule indices obtained by neighbour-list search
        n_points: int
            Total number of points (molecule COM's)

        Returns
        -------
        selected_groups: array-like[array-like]
            List of unique non-overlapping groups
        """
        selected_groups = []
        used = [False] * n_points
        for group in all_groups:
            if all(not used[i] for i in group):
                selected_groups.append(group)
                for i in group:
                    used[i] = True
        return selected_groups
    # end of unique_groups()

    def compact_unique_groups(all_groups, points, box, mode='avr'):
        """
        Collect unique molecule groups, sorted out by their compactness,
        where the selection criterion is based on either average (default)
        or maximum distance between the molecules in a group.

        Parameters
        ----------
        all_groups: array-like[array-like[int]]
            Valid groups of molecule indices obtained by neighbour-list search
        points: array-like[array-like[float]]
            The total list of points (N x 3-vectors)
        mode: str
            'avr' or 'max' - scoring mode for group selection

        Returns
        -------
        selected_groups: array-like[array-like[int]]
            List of unique groups overlapping by one member at most
        """

        def score_group(points, group, box, mode='avr'):
            """
            Score a molecule group by average or maximum pairwise distance.
            """
            dists = [np.linalg.norm(pbc(points[i] - points[j], box))
                     for i, j in combinations(group, 2)]
            return sum(dists) / len(dists) if mode == 'avr' else max(dists)
            #return max(dists) if mode == 'max' else sum(dists) / len(dists)

        scored_groups = [(group, score_group(points, group, box, mode))
                         for group in all_groups]
        scored_groups.sort(key=lambda x: x[1])  # sort by score (lower = tighter)

        selected_groups = []
        selected_scores = []
        used = [False] * len(points)
        for group, score in scored_groups:
            num_used = [ used[i] for i in group ].count(True)
            # AB: do not allow overlaps by shared neighbours
            # if all(not used[i] for i in group):
            # AB: allow for 'overlaps' by less than 2 shared neighbours
            if num_used < 2:
                selected_groups.append(group)
                selected_scores.append(score)
                for i in group:
                    used[i] = True

        return selected_groups, selected_scores
    # end of compact_unique_groups()

    if wmolset is None:
        raise ValueError("Invalid input for water MoleculeSet: {wmolset}")
    if wpars is None:
        raise ValueError("Invalid input for water parameters: {wpars}")

    wresname = wpars["name"]
    wnmap = wpars["nmap"]
    nmap1 = wpars["nmap"] - 1
    wdmax = wpars["dmax"]
    nbmax = wpars["nmax"]
    isMinClash=wpars["min_clashes"]

    box = Vec3(*box)

    # AB: restore whole molecules and put their COMs back into the cell
    wmolset.updateRvecs(box=box, isMolPBC=True)

    # AB: output for debugging
    # from shapes.ioports.iogro import groFile
    # outFile = groFile(fname="Water_MolPBC.gro", fmode='w')
    # outFile.writeOutMols(rem=f"Water upon MolPBC {wresname} {wmolset.nitems}",
    #                      gbox=list(box),
    #                      mols=[wmolset], lenscale=0.1)
    # # sys.exit(0)

    print(f"\ncluster_molset(): Searching for neighbours "
          f"in molset {wresname}: wdmax = {wdmax}, nbmax = {nbmax} ...", flush=True)

    # AB: collect neighbour-list for each water molecule (within distance wdmax)
    # wmolset.findNeighboursSSD(box, dmax=wdmax, nmax=nbmax)
    # wmolset.findNeighboursKDT(box, dmax=wdmax, nmax=nbmax)

    #mnbrs = wmolset.findNeighboursKDT(box, dmax=wdmax, nmax=nbmax)  # wmolset.neibs
    mnbrs = wmolset.findNeighboursSSD(box, dmax=wdmax, nmax=50)  # wmolset.neibs
    nnbrs = [ len(nbr) for nbr in mnbrs ]
    minnbs = min(nnbrs)
    nminnb = nnbrs.count(minnbs)
    maxnbs = max(nnbrs)
    nmaxnb = nnbrs.count(maxnbs)
    # counts = []
    # for nc in range(minnbs, maxnbs + 1):
    #     #num = min(nnbrs.count(nc),21)
    #     num = nnbrs.count(nc)
    #     if num > 0:
    #         counts.append((nc, num))
    print(f"\ncluster_molset(): Neighbours' stats for wmolset:"
          f"\n min = {minnbs} ({nminnb}), "
          f"max = {maxnbs} ({nmaxnb}), "
          f"avr = {sum(nnbrs)/len(mnbrs)}; "
          f"dmax = {wdmax}\n", flush=True)  # counts = {counts}\n", flush=True)

    stime= time.time()
    nnbs = [ list(annb) for annb in mnbrs ]  # wmolset.neibs ]
    Vecs = wmolset.getMolRcomsArr3()
    Vmap = wmolset.Vmap
    Vkeys = Vmap.keys()

    print(f"\nAdded {len(Vmap)} PBC-halo vectors "
          f"to {wmolset.nitems} original ones")

    groups = []
    skipped = []
    # kd_nnbs = []
    # ics= 0
    ic = 0
    for i in range(len(Vecs)):
        vnnb = nnbs[i]
        for ix, indx in enumerate(vnnb):
            if indx >= wmolset.nitems:
                if str(indx) in Vkeys:
                    vnnb[ix] = Vmap[str(indx)]
                elif ic < 6:
                    ic += 1
                    print(f"Index {indx} not found in Vmap!")

        # skip (peripheral) molecules with less than 2 neighbours
        # they can still be included as neighbours in larger clusters
        if len(vnnb) < 2:
            skipped.append(i)
            continue

        groups.append(vnnb)

        # kd_nnbs.append(vnnb)
        # if i < 6 or i > len(Vecs) - 6:
        #     print(f"\nAdded NN list {i} : {sorted(vnnb)}")
        # if list(vnnb) not in nnbs:
        #     print(f"NN list {i} not found: {sorted(vnnb)}")

        # AB: the below filter is too strict
        # For every 3-combination of these neighbours
        # for j, k, l in combinations(kd_nnbs[-1], 3):
        #     # Check all pairwise distances in (i, j, k, l)
        #     quadruplet = [i, j, k, l]
        #     all_within_cutoff = True
        #     if i < 6:
        #         print(f"\nQuadruplet {quadruplet} -> {combinations(quadruplet, 2)}")
        #     for a, b in combinations(quadruplet, 2):
        #         if np.linalg.norm(Vecs[a] - Vecs[b]) > wdmax:
        #             all_within_cutoff = False
        #             break
        #     if all_within_cutoff:
        #         groups.append(tuple(quadruplet))

    #print(f"Elapsed time for KD-tree neigbour search: {sec2hms(time.time()-stime)}")
    print(f"Found {len(groups)} molecule groups overall ({len(skipped)} excluded) "
          f"in {sec2hms(time.time()-stime)}")

    stime = time.time()
    unique_groups = unique_groups(groups, wmolset.nitems)
    print(f"Found {len(unique_groups)} unique non-overlapping molecule groups "
          f"in {sec2hms(time.time()-stime)}")

    stime = time.time()
    compact_groups, group_scores = compact_unique_groups(groups, Vecs, box, mode='avr')
    print(f"Found {len(compact_groups)} unique compact molecule groups "
          f"with min/max scores = {min(group_scores)} / {max(group_scores)} "
          f"in {sec2hms(time.time()-stime)}")

    bead_number = wmolset.nitems // wnmap
    if bead_number > len(compact_groups):
        print(f"\nWARNING: number of molecule groups found "
              f"{len(compact_groups)} < {bead_number} "
              f"(the expected CG bead number)!\n")
    max_score_indx = group_scores.index(max(group_scores))
    if max(group_scores) > wdmax:
        max_score_indx = min(group_scores.index(max(group_scores)),
                             bead_number-1)
        print(f"Group {max_score_indx} with the max score: "
              f"{compact_groups[max_score_indx]} "
              f"-> {group_scores[max_score_indx]}", flush=True)
        # if max_score_indx > bead_number:
        #     print(f"Group {bead_number} with the max score: {compact_groups[bead_number-1]}"
        #           f" {group_scores[bead_number-1]}")

    bead_groups = compact_groups[:min(bead_number, len(compact_groups))]
    water_molset = MoleculeSet(sname="WCG", stype="WCG")

    bead_coords = []
    for bgrp in bead_groups:
        bead_atoms = []
        for bidx in bgrp:
            for atom in wmolset.items[bidx]:
                bead_atoms.append(atom)
        water_molset.addItem(
            Molecule(aname="WCG",
                     atype="WCG",
                     atoms=bead_atoms,
                     box=box,
                     isMolPBC=True)
        )
        bead_coords.append(water_molset.items[-1].getRvec())

    return  bead_coords
# end of cluster_molset()
