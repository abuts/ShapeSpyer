#import sys
from shapes.basics.functions import timing, pbc #, pbc_rect  #, pbc_cube
from shapes.stage.protovector import Vec3
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet

# # def get_water_atom_indices_global(fpath_ref: IO = None, water_resname: str ="TIP3"):
# def get_water_atom_indices_global(
#     fpath_ref: IO = None,
#     water_resname: str ="TIP3",
#     molsets: List[MoleculeSet] = None,
# ):
#     if fpath_ref:
#         if fpath_ref.endswith(".pdb"):
#             reader_cls = pdbFile
#         elif fpath_ref.endswith(".gro"):
#             reader_cls = groFile
#         else:
#             raise ValueError(f"Unsupported reference file format: {fpath_ref}")
#
#         reader = reader_cls(fpath_ref)
#         remarks = []
#         molsets = []
#         box = []
#         reader.readInMols(remarks, molsets, box, resnames=["ALL"], resids=(0,))
#         reader.close()
#
#     indices = None
#     if isinstance(molsets, list) and len(molsets) > 0:
#         indices = []
#         global_idx = 0
#         for molset in molsets:
#             for mol in molset:
#                 for atom in mol:
#                     if mol.name == water_resname:
#                         indices.append(global_idx)
#                     global_idx += 1
#         print(f"get_water_atom_indices_global(): got {len(indices)} water indices "
#               f"/ {global_idx} atoms")
#     return indices

def cluster_molset(box, wmolset: MoleculeSet = None, wpars: dict = None):

    def nbrs4_clust(nmin, counted, bcenters, clusters, rest, wmolset):  #, beadset):
        print(f"\ncluster_molset.nbrs_clust(): "
              f"Searching for 4-membered clusters "
              f"seeded at molecules with at least {nmin+1} neighbours ...")
        for im in rest:
            if im in counted:
            #if im in bcenters:
                continue
            if len(wmolset.neibs[im]) > nmin:
                bcenters.append(im)
                counted.append(im)
                nblist = []
                nbdist = []
                for imn in wmolset.neibs[im]:
                    if imn not in counted:
                    #if imn not in bcenters:
                        drv = pbc(wmolset.items[im].getRvec() -
                                  wmolset.items[imn].getRvec(), box)
                        nblist.append(imn)
                        nbdist.append(drv.norm())
                        if nbdist[-1] > 0.5 * min(box):
                            print(f"\ncluster_molset(): "
                                  f"WARNING: Dist = {nbdist[-1]} >? {0.5 * min(box)} ...")
                if len(nblist) > 2:
                    nbsort = [im]
                    nbsort.extend([x for _, x in
                                   sorted(zip(nbdist, nblist),
                                       key=lambda pair: pair[0])]
                                  )
                    if (nbsort[1] in wmolset.neibs[nbsort[2]] and
                        nbsort[2] in wmolset.neibs[nbsort[3]] and
                        nbsort[3] in wmolset.neibs[nbsort[1]]):
                        counted.extend(nbsort[:4])
                        clusters.append(nbsort[:4])
                        print(f"Found new bead cluster {len(clusters)} "
                              f"@ {im} water molecule: {clusters[-1]} : {sorted(nbdist)[:3]}")
                    else:
                        counted.pop()
                        bcenters.pop()
                else:
                    counted.pop()
                    bcenters.pop()

    def nbrs_clust(nmin, box, counted, bcenters, clusters, rest, wmolset, beadset):
        print(f"\ncluster_molset.nbrs_clust(): "
              f"Searching for 4-membered clusters "
              f"seeded at molecules with exactly {nmin} neighbours ...")
        npairs_count = [0, 0, 0, 0]
        for im in rest:
            if im in counted:
            #if im in bcenters:
                continue
            if len(wmolset.neibs[im]) == nmin:
                bcenters.append(im)
                counted.append(im)
                nblist = []
                nbdist = []
                for imn in wmolset.neibs[im]:
                    #if imn not in counted:
                    if imn not in bcenters:
                        drv = pbc(wmolset.items[im].getRvec() -
                                  wmolset.items[imn].getRvec(), box)
                        nblist.append(imn)
                        nbdist.append(drv.norm())
                        if nbdist[-1] > 0.5 * min(box):
                            print(f"\ncluster_molset(): "
                                  f"WARNING: Dist = {nbdist[-1]} >? {0.5 * min(box)} ...")
                if len(nblist) > 2:
                    nbsort = [im]
                    nbsort.extend([x for _, x in
                                    sorted(zip(nbdist, nblist),
                                        key=lambda pair: pair[0])]
                                  )
                    counted.extend(nbsort[:4])
                    clusters.append(nbsort[:4])

                    neib_pairs = [nbsort[1] in wmolset.neibs[nbsort[2]],
                                  nbsort[2] in wmolset.neibs[nbsort[3]],
                                  nbsort[3] in wmolset.neibs[nbsort[1]]]
                    npairs = neib_pairs.count(True)
                    if npairs > 0:
                        npairs_count[npairs] += 1
                    npairs_count[0] += 3

                    # print(f"Found new bead cluster {len(clusters)} "
                    #       f"@ {im} water molecule: {clusters[-1]} : {sorted(nbdist)[:3]}")
                    #       #f" : {neib_pairs}")

                    indx = len(beadset) - 1
                    beadmol = Molecule(aindx=indx, aname='W', atype='W')
                    for ic in clusters[-1]:
                        beadmol.addItem(wmolset[ic])
                    beadmol.setMassElem()
                    beadmol.getRvecs(isupdate=True, box=box, isMolPBC=True)

                    beadnbr = []
                    for ib, molbead in enumerate(beadset):
                        drv = pbc(beadmol.getRvec() - molbead[0].getRvec(), box)
                        rvn = drv.norm()
                        if rvn < wdmax:
                            beadnbr.append((ib, rvn))
                            molbead[1].append((indx, rvn))
                    beadset.append((beadmol, beadnbr))
                else:
                    counted.pop()
                    bcenters.pop()
        npc = npairs_count[0]/3
        navr_pairs = [ float(np)/float(npc) for np in npairs_count ]
        print(f"\n:cluster_molset(): Mutual neighbour pairs = {npairs_count} -> "
              f"{navr_pairs}")
    # end of nbrs_clust()

    def nbrs_clust2(nmin, box, counted, bcenters, clusters, rest, wmolset, beadset):
        print(f"\ncluster_molset.nbrs_clust(): "
              f"Searching for 4-membered clusters "
              f"seeded at molecules with at least {nmin+1} neighbours ...")
        npairs_count = [0, 0, 0, 0]
        for im in rest:
            if im in counted:
            #if im in bcenters:
                continue
            if len(wmolset.neibs[im]) > nmin:
                bcenters.append(im)
                counted.append(im)
                nblist = []
                nbdist = []
                for imn in wmolset.neibs[im]:
                    #if imn not in counted:
                    if imn not in bcenters:
                        drv = pbc(wmolset.items[im].getRvec() -
                                  wmolset.items[imn].getRvec(), box)
                        nblist.append(imn)
                        nbdist.append(drv.norm())
                        if nbdist[-1] > 0.5 * min(box):
                            print(f"\ncluster_molset(): "
                                  f"WARNING: Dist = {nbdist[-1]} >? {0.5 * min(box)} ...")
                if len(nblist) > 2:
                    nbsort = [im]
                    nbsort.extend([x for _, x in
                                    sorted(zip(nbdist, nblist),
                                        key=lambda pair: pair[0])]
                                  )
                    counted.extend(nbsort[:4])
                    clusters.append(nbsort[:4])

                    neib_pairs = [nbsort[1] in wmolset.neibs[nbsort[2]],
                                  nbsort[2] in wmolset.neibs[nbsort[3]],
                                  nbsort[3] in wmolset.neibs[nbsort[1]]]
                    npairs = neib_pairs.count(True)
                    if npairs > 0:
                        npairs_count[npairs] += 1
                    npairs_count[0] += 3

                    # print(f"Found new bead cluster {len(clusters)} "
                    #       f"@ {im} water molecule: {clusters[-1]} : {sorted(nbdist)[:3]}")
                    #       #f" : {neib_pairs}")

                    indx = len(beadset) - 1
                    beadmol = Molecule(aindx=indx, aname='W', atype='W')
                    for ic in clusters[-1]:
                        beadmol.addItem(wmolset[ic])
                    beadmol.setMassElem()
                    beadmol.getRvecs(isupdate=True, box=box, isMolPBC=True)

                    beadnbr = []
                    for ib, molbead in enumerate(beadset):
                        drv = pbc(beadmol.getRvec() - molbead[0].getRvec(), box)
                        rvn = drv.norm()
                        if rvn < wdmax:
                            beadnbr.append((ib, rvn))
                            molbead[1].append((indx, rvn))
                    beadset.append((beadmol, beadnbr))
                else:
                    counted.pop()
                    bcenters.pop()
        npc = npairs_count[0]/3
        navr_pairs = [ float(np)/float(npc) for np in npairs_count ]
        print(f"\n:cluster_molset(): Mutual neighbour pairs = {npairs_count} -> "
              f"{navr_pairs}")
    # end of nbrs_clust2()

    if wmolset is None:
        raise ValueError("Invalid input for water MoleculeSet: {wmolset}")
    if wpars is None:
        raise ValueError("Invalid input for water parameters: {wpars}")

    # wresname = wpars["name"]
    # wnmap = wpars["nmap"]
    # nmap1 = wpars["nmap"] - 1
    wdmax = wpars["dmax"]
    nbmax = wpars["nmax"]
    isMinClash=wpars["min_clashes"]

    box = Vec3(*box)

    # AB: restore whole molecules and put their COMs back into the cell
    rCom, Rcog = wmolset.getRvecs(isupdate=True, box=box, isMolPBC=True)
    #, dmax=wdmax, nmax=nbmax)

    # AB: only restore whole molecules but keep their COMs where they are
    # rCom, Rcog = wmolset.getRvecs(isupdate=True, box=box)

    # AB: collect neighbour-list for each water molecule (within distance wdmax)
    wmolset.neibs = wmolset.findNeighbours(box, dmax=wdmax, nmax=nbmax)

    outliers = []
    bcenters = []
    clusters = []
    counted = []
    beadset = []

    mnbr = wmolset.neibs
    nnbrs = [len(nbr) for nbr in mnbr]
    minnbs = min(nnbrs)
    maxnbs = max(nnbrs)
    counts = []
    for nc in range(minnbs, maxnbs + 1):
        num = nnbrs.count(nc)
        if num > 0:
            counts.append((nc, num))
    print(f"\n:cluster_molset(): Neighbours' stats for wmolset:"
          f"\n min = {minnbs}, max = {maxnbs}, avr = {sum(nnbrs)/len(mnbr)}; "
          f"dmax = {wdmax}\n counts = {counts}\n")

    lcnt = len(counts)
    for icnt in range(2, lcnt):
        nbr_count = counts[icnt]
        if nbr_count[0] > 2:  # = nmap1:
            nnbr = nbr_count[0]
            ncnt = nbr_count[1]
            rest = [ im for im, nbrs in enumerate(mnbr) if len(nbrs) == nnbr]
            rest = [ im for im in rest if im not in counted ]
            #rest = [ im for im in rest if im not in bcenters] # counted ]
            if len(rest) > 0:
                nbrs_clust(nnbr, box, counted, bcenters, clusters, rest, wmolset, beadset)
                counted = list(set(counted))
        else:
            nnbr = nbr_count[0]
            ncnt = nbr_count[1]
            rest = [im for im, nbrs in enumerate(mnbr) if len(nbrs) == nnbr]
            rest3 = []
            for ir in rest:
                for im in mnbr[ir]:
                    if len(mnbr[im]) > 2:  # = nmap1:
                        rest3.append(im)
            rest = [im for im in rest3 if im not in counted]
            # rest = [ im for im in rest3 if im not in bcenters] # counted ]
            if len(rest) > 0:
                nbrs_clust2(nnbr, box, counted, bcenters, clusters, rest, wmolset, beadset)
                counted = list(set(counted))
        # elif nbr_count[0] == 2:
        #     nnbr = nbr_count[0]
        #     ncnt = nbr_count[1]
        #     rest = [ im for im, nbrs in enumerate(mnbr) if len(nbrs) == nnbr]
        #     rest3 = []
        #     for ir in rest:
        #         for im in mnbr[ir]:
        #             if len(mnbr[im]) > 2:  # = nmap1:
        #                 rest3.append(im)
        #     rest = [im for im in rest3 if im not in counted]
        #     #rest = [ im for im in rest3 if im not in bcenters] # counted ]
        #     if len(rest) > 0:
        #         nbrs_clust2(nnbr, box, counted, bcenters, clusters, rest, wmolset, beadset)
        #         counted = list(set(counted))
        # elif nbr_count[0] == 1:
        #     nnbr = nbr_count[0]
        #     ncnt = nbr_count[1]
        #     rest = [ im for im, nbrs in enumerate(mnbr) if len(nbrs) == nnbr]
        #     rest3 = []
        #     for ir in rest:
        #         for im in mnbr[ir]:
        #             if len(mnbr[im]) > 2:  # = nmap1:
        #                 rest3.append(im)
        #     rest = [im for im in rest3 if im not in counted]
        #     #rest = [ im for im in rest3 if im not in bcenters] # counted ]
        #     if len(rest) > 0:
        #         nbrs_clust2(2, box, counted, bcenters, clusters, rest, wmolset, beadset)  # , outliers)
        #         counted= list(set(counted))

    counted = list(set(counted))
    outliers = [iout for iout, otl in enumerate(wmolset) if iout not in counted]
    strout = " ".join([str(iout+200) for iout in outliers])
    print(f"cluster_molset(): Outliers # "
          f"{len(wmolset) - len(counted)} =?= "
          f"{len(outliers)} / {len(beadset)}\n {strout}", flush=True)

    onnbrs = [len(nbr) for inbr, nbr in enumerate(mnbr) if inbr in outliers]
    minnbs = min(onnbrs)
    maxnbs = max(onnbrs)
    counts = []
    for nc in range(minnbs, maxnbs + 1):
        num = onnbrs.count(nc)
        if num > 0:
            counts.append((nc, num))
    print(f"\n:cluster_molset(): Neighbours' stats for outliers:"
          f"\n min = {minnbs}, max = {maxnbs}, avr = {sum(onnbrs)/len(mnbr)}; "
          f"dmax = {wdmax}\n counts = {counts}\n")

    bead_number = wmolset.nitems // 4

    bdnbrs = [len(bmol[1]) for bmol in beadset]
    minnbs = min(bdnbrs)
    maxnbs = max(bdnbrs)
    counts = []
    mbeads = 0
    mcount = 0
    for nc in range(minnbs, maxnbs + 1):
        num = bdnbrs.count(nc)
        if num > 0:
            counts.append((nc, num))
            if mbeads < bead_number:
                mbeads += num
                mcount = nc

    print(f"\n:cluster_molset(): Neighbours' stats for beadset:"
          f"\n min = {minnbs}, max = {maxnbs}, avr = {sum(bdnbrs)/len(beadset)}; "
          f"dmax = {wdmax}\n counts = {counts}\n")

    # AB: just a reference:
    # beadnbr = []
    # for ib, molbead in enumerate(beadset):
    #     drv = pbc(beadmol.getRvec() - molbead[0].getRvec(), box)
    #     rvn = drv.norm()
    #     if rvn < wdmax:
    #         beadnbr.append((ib, rvn))
    #         molbead[1].append((indx, rvn))
    # beadset.append((beadmol, beadnbr))

    # AB: get bead list sorted by number of their neighbours closer than wdmax
    beads_sorted = [x for _, x in
                    sorted(zip(bdnbrs, beadset),
                        key=lambda pair: pair[0])][:bead_number]
    # AB: sort neighbour numbers as well
    beads_neibrs = sorted(bdnbrs)[:bead_number]

    water_beads = []
    beads_clash = []
    beads_rest = []

    if isMinClash:
        # --- OVERALL CLASH CRITERION <<<
        # AB: calculate average (wdmax - bnbr_dist) as an estimate of 'clash' degree
        for bead in beadset:
            bdist = 0.0
            if len(bead[1]) > 0:
                for bnbr in bead[1]:
                    bdist += wdmax - bnbr[1]
                bdist /= float(len(bead[1]))
            beads_clash.append(bdist)

        # AB: sort the beads wit 'clash' estimates and keep only the first (N/4) beads
        # AB: thereby minimising the overall 'clash' estimate for the required number of beads
        water_beads = [x for _, x in
                       sorted(zip(beads_clash, beadset),
                           key=lambda pair: pair[0])][:bead_number]
        # --- OVERALL CLASH CRITERION >>>
    else:
        nbeads = 0
        for ib, bead in enumerate(beads_sorted):
            if beads_neibrs[ib] <= mcount:
                water_beads.append(bead)
            else:
                beads_rest.append(bead)

        if len(water_beads) < bead_number:
            bnum_rest = bead_number - len(water_beads)
            # AB: calculate average (wdmax - bnbr_dist) as an estimate of 'clash' degree
            for bead in beads_rest:
                bdist = 0.0
                if len(bead[1]) > 0:
                    for bnbr in bead[1]:
                        bdist += wdmax - bnbr[1]
                    bdist /= float(len(bead[1]))
                beads_clash.append(bdist)
            # AB: sort the beads with 'clash' estimates and keep only the first (N/4) beads
            # AB: thereby minimising the overall 'clash' estimate for the required number of beads
            brest_sort = [x for _, x in
                            sorted(zip(beads_clash, beads_rest),
                                key=lambda pair: pair[0])][:bnum_rest]
            water_beads.extend(brest_sort)
            if len(water_beads) != bead_number:
                #print(f"\n:cluster_molset(): incorrect number of beads collected: "
                raise RuntimeError(f"\n:cluster_molset(): incorrect number of beads collected: "
                                   f"{len(water_beads)} != {bead_number}")
                #sys.exit()
        elif len(water_beads) > bead_number:
            # print(f"\n:cluster_molset(): too many beads collected: "
            raise RuntimeError(f"\n:cluster_molset(): too many beads collected: "
                               f"{len(water_beads)} > {bead_number}")
            #sys.exit()

    bdnbrs = [len(bmol[1]) for bmol in water_beads]
    minnbs = min(bdnbrs)
    maxnbs = max(bdnbrs)
    counts = []
    for nc in range(minnbs, maxnbs + 1):
        num = bdnbrs.count(nc)
        if num > 0:
            counts.append((nc, num))
    print(f"\n:cluster_molset(): Neighbours' stats for water_beads:"
          f"\n min = {minnbs}, max = {maxnbs}, avr = {sum(bdnbrs)/len(beadset)}; "
          f"dmax = {wdmax}\n counts = {counts}\n", flush=True)

    beads_index = [ wb[0].indx for wb in water_beads ]
    water_beads = [x for _, x in
                   sorted(zip(beads_index, water_beads),
                       key=lambda pair: pair[0])]

    bead_coords = [ wb[0].getRvec() for wb in water_beads ]

    return bead_coords
# end of cluster_molset()
