#import sys
from shapes.basics.functions import pbc  #, timing
from shapes.stage.protovector import Vec3
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet

def cluster_molset(box, wmolset: MoleculeSet = None, wpars: dict = None):

    def nbrs4_clust(nmin, dmax, box, counted, bcenters, clusters, rest, wmolset):  #, beadset):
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

    def nbrs_clust(nmap1, nmin, dmax, box,
                   counted, bcenters, clusters, rest, wmolset, beadset):
        print(f"\ncluster_molset.nbrs_clust(): "
              f"Searching for {nmap1+1}-membered clusters "
              f"seeded at molecules with exactly {nmin} neighbours ...")
        nmap11 = nmap1 - 1
        # npairs_count = [0, 0, 0, 0]
        # npairs_count = [ 0 for _ in range(nmap1+1)]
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
                if len(nblist) > nmap11: # > 2:
                    nbsort = [im]
                    nbsort.extend([x for _, x in
                                    sorted(zip(nbdist, nblist),
                                        key=lambda pair: pair[0])]
                                  )
                    counted.extend(nbsort[:4])
                    clusters.append(nbsort[:4])

                    # AB: the following code is unnecessary (only for 4:1 testing)
                    # neib_pairs = [nbsort[1] in wmolset.neibs[nbsort[2]],
                    #               nbsort[2] in wmolset.neibs[nbsort[3]],
                    #               nbsort[3] in wmolset.neibs[nbsort[1]]]
                    # npairs = neib_pairs.count(True)
                    # if npairs > 0:
                    #     npairs_count[npairs] += 1
                    # npairs_count[0] += 3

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
                        if rvn < dmax:
                            beadnbr.append((ib, rvn))
                            molbead[1].append((indx, rvn))
                    beadset.append((beadmol, beadnbr))
                else:
                    counted.pop()
                    bcenters.pop()
        # npc = npairs_count[0]/3
        # navr_pairs = [ float(np)/float(npc) for np in npairs_count ]
        # print(f"\n:cluster_molset(): Mutual neighbour pairs = {npairs_count} -> "
        #       f"{navr_pairs}")
    # end of nbrs_clust()

    def nbrs_clust2(nmap1, nmin, dmax, box,
                    counted, bcenters, clusters, rest, wmolset, beadset):
        print(f"\ncluster_molset.nbrs_clust(): "
              f"Searching for {nmap1+1}-membered clusters "
              f"seeded at molecules with at least {nmin+1} neighbours ...")
        nmap11 = nmap1 - 1
        #npairs_count = [0, 0, 0, 0]
        #npairs_count = [ 0 for _ in range(nmap1+1)]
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
                if len(nblist) > nmap11: # > 2:
                    nbsort = [im]
                    nbsort.extend([x for _, x in
                                    sorted(zip(nbdist, nblist),
                                        key=lambda pair: pair[0])]
                                  )
                    counted.extend(nbsort[:4])
                    clusters.append(nbsort[:4])

                    # AB: the following code is unnecessary (only for 4:1 testing)
                    # neib_pairs = [nbsort[1] in wmolset.neibs[nbsort[2]],
                    #               nbsort[2] in wmolset.neibs[nbsort[3]],
                    #               nbsort[3] in wmolset.neibs[nbsort[1]]]
                    # npairs = neib_pairs.count(True)
                    # if npairs > 0:
                    #     npairs_count[npairs] += 1
                    # npairs_count[0] += 3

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
                        if rvn < dmax:
                            beadnbr.append((ib, rvn))
                            molbead[1].append((indx, rvn))
                    beadset.append((beadmol, beadnbr))
                else:
                    counted.pop()
                    bcenters.pop()
        # npc = npairs_count[0]/3
        # navr_pairs = [ float(np)/float(npc) for np in npairs_count ]
        # print(f"\n:cluster_molset(): Mutual neighbour pairs = {npairs_count} -> "
        #       f"{navr_pairs}")
    # end of nbrs_clust2()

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
    nnbrs = [ len(nbr) for nbr in mnbr ]
    minnbs = min(nnbrs)
    maxnbs = max(nnbrs)
    counts = []
    for nc in range(minnbs, maxnbs + 1):
        num = nnbrs.count(nc)
        if num > 0:
            counts.append((nc, num))
    # print(f"\n:cluster_molset(): Neighbours' stats for wmolset:"
    #       f"\n min = {minnbs}, max = {maxnbs}, avr = {sum(nnbrs)/len(mnbr)}; "
    #       f"dmax = {wdmax}\n counts = {counts}\n")

    lcnt = len(counts)
    for icnt in range(2, lcnt):
        nbr_count = counts[icnt]
        if nbr_count[0] > nmap1-1:
            nnbr = nbr_count[0]
            ncnt = nbr_count[1]
            rest = [ im for im, nbrs in enumerate(mnbr) if len(nbrs) == nnbr]
            rest = [ im for im in rest if im not in counted ]
            #rest = [ im for im in rest if im not in bcenters] # counted ]
            if len(rest) > 0:
                nbrs_clust(nmap1, nnbr, wdmax, box,
                           counted, bcenters, clusters, rest, wmolset, beadset)
                counted = list(set(counted))
        else:
            nnbr = nbr_count[0]
            ncnt = nbr_count[1]
            rest = [im for im, nbrs in enumerate(mnbr) if len(nbrs) == nnbr]
            rest3 = []
            for ir in rest:
                for im in mnbr[ir]:
                    if len(mnbr[im]) > nmap1-1:
                        rest3.append(im)
            rest = [im for im in rest3 if im not in counted]
            # rest = [ im for im in rest3 if im not in bcenters] # counted ]
            if len(rest) > 0:
                nbrs_clust2(nmap1, nnbr, wdmax, box,
                            counted, bcenters, clusters, rest, wmolset, beadset)
                counted = list(set(counted))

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

    bead_number = wmolset.nitems // wnmap

    bdnbrs = [ len(bmol[1]) for bmol in beadset ]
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
    beads_sorted = sorted(zip(bdnbrs, beadset),
                          key=lambda pair: pair[0]) #[:bead_number]

    water_beads = []
    beads_clash = []
    beads_rest = []

    # ---
    # AB: calculate average (wdmax - bnbr_dist) as an estimate of 'clash' degree
    for ib, bead in enumerate(beadset):
        bdist = 0.0
        if len(bead[1]) > 0:
            for bnbr in bead[1]:
                if bnbr[1] <= wdmax:
                    bdist += wdmax - bnbr[1]
                else:
                    print(f"Bead pair distance {bnbr[1]} > {wdmax} A {ib}-{bnbr[0]}")
            bdist /= float(len(bead[1]))
            beads_clash.append(bdist)
    clash_avr = sum(beads_clash) / float(len(beadset))
    # ---

    if isMinClash:
        # OVERALL CLASH CRITERION <<<
        # AB: calculate average (wdmax - bnbr_dist) as an estimate of 'clash' degree
        # for ib, bead in enumerate(beadset):
        #     bdist = 0.0
        #     if len(bead[1]) > 0:
        #         for bnbr in bead[1]:
        #             if bnbr[1] <= wdmax:
        #                 bdist += wdmax - bnbr[1]
        #             else:
        #                 print(f"Bead pair distance {bnbr[1]} > {wdmax} A {ib}-{bnbr[0]}")
        #         bdist /= float(len(bead[1]))
        #         beads_clash.append(bdist)
        #
        # clash_avr = sum(beads_clash)/float(len(beadset))

        # AB: sort the beads wit 'clash' estimates and keep only the first (N/4) beads
        # AB: thereby minimising the overall 'clash' estimate for the required number of beads
        water_beads = [x for _, x in
                       sorted(zip(beads_clash, beadset),
                           key=lambda pair: pair[0])[:bead_number]]

        # beads_clash = []
        # for ib, bead in enumerate(water_beads):
        #     bdist = 0.0
        #     if len(bead[1]) > 0:
        #         for bnbr in bead[1]:
        #             if bnbr[1] <= wdmax:
        #                 bdist += wdmax - bnbr[1]
        #             else:
        #                 print(f"Bead pair distance {bnbr[1]} > {wdmax} A {ib}-{bnbr[0]}")
        #         bdist /= float(len(bead[1]))
        #         beads_clash.append(bdist)
        #
        # clash_min = sum(beads_clash)/float(len(water_beads))
        # print(f"Beads <clash>: tot = {clash_avr} -> min = {clash_min}\n")

        # OVERALL CLASH CRITERION >>>
    else:
        nbeads = 0
        for bead in beads_sorted:
            if bead[0] < mcount:
                water_beads.append(bead[1])
            elif bead[0] == mcount:
                beads_rest.append(bead[1])

        print(f"Initially collected {len(water_beads)} beads with up to {mcount-1} neighbours")

        if len(water_beads) < bead_number:
            bnum_rest = bead_number - len(water_beads)

            beads_clash = []
            # AB: calculate average (wdmax - bnbr_dist) as an estimate of 'clash' degree
            for ib, bead in enumerate(beads_rest):
                bdist = 0.0
                if len(bead[1]) > 0:
                    for bnbr in bead[1]:
                        # bdist += wdmax - bnbr[1]
                        if bnbr[1] <= wdmax:
                            bdist += wdmax - bnbr[1]
                        else:
                            print(f"Bead pair distance {bnbr[1]} > {wdmax} A {ib}-{bnbr[0]}")
                    bdist /= float(len(bead[1]))
                    beads_clash.append(bdist)

            # AB: sort the beads with 'clash' estimates and keep only the first [N/wnmap] beads
            # AB: thereby minimising the overall 'clash' estimate for the required number of beads
            brest_sort = [x for _, x in
                            sorted(zip(beads_clash, beads_rest),
                                key=lambda pair: pair[0])[:bnum_rest]]

            print(f"Extended with extra {len(brest_sort)} beads with exactly {mcount} neighbours")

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

    if len(water_beads) != bead_number:
        print(f"\n:cluster_molset(): incorrect number of beads collected: "
        #raise RuntimeError(f"\n:cluster_molset(): incorrect number of beads collected: "
                           f"{len(water_beads)} =/= {bead_number}\n")

    # ---
    # AB: calculate average (wdmax - bnbr_dist) as an estimate of 'clash' degree
    beads_clash = []
    for ib, bead in enumerate(water_beads):
        bdist = 0.0
        if len(bead[1]) > 0:
            for bnbr in bead[1]:
                if bnbr[1] <= wdmax:
                    bdist += wdmax - bnbr[1]
                else:
                    print(f"Bead pair distance {bnbr[1]} > {wdmax} A {ib}-{bnbr[0]}")
            bdist /= float(len(bead[1]))
            beads_clash.append(bdist)
    clash_min = sum(beads_clash)/float(len(water_beads))
    print(f"Beads <clash>: tot = {clash_avr} ({len(beadset)}) -> min = {clash_min} "
          f"(for {len(water_beads)} beads)\n")
    # ---

    bdnbrs = [ len(bmol[1]) for bmol in water_beads ]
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
