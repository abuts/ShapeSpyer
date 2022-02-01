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

#from original.globals import *
from original.iofiles import *

def vec_align_matrix(fi, ti, invM=InvM0):
    f = fi / npy.linalg.norm(fi)
    t = ti / npy.linalg.norm(ti)
    c = npy.dot(f, t)
    if (1.0 - c) < 2.0 * TINY:
        #c = 1.0 - 2.0 * TINY
        return npy.array(UnitM)
    if (1.0 + c) < 2.0 * TINY:
        #c = 2.0 * TINY - 1.0
        return npy.array(invM)
    h = (1.0 - c) / (1.0 - c ** 2)
    v = npy.cross(f, t)
    #u = v / npy.linalg.norm(v)
    vx, vy, vz = v
    rotM = [[c + h * vx ** 2, h * vx * vy - vz, h * vx * vz + vy], \
            [h * vx * vy + vz, c + h * vy ** 2, h * vy * vz - vx], \
            [h * vx * vz - vy, h * vy * vz + vx, c + h * vz ** 2]]
    return npy.array(rotM)

# end of vec_align_matrix()


def vec_align_to(a, b):
    return vec_align_matrix(a, b).dot(a)


def gen_ring(gbox, atms0, axyz0, atms1, axyz1, rint, mext, mint, nmols, \
             alpha=0.0, theta=0.0, zshift=0.0, ishape=1, hdthet=0.0, is_inv=False, is_pin=False):

    hbox = 0.0
    if len(gbox) > 0:
        hbox = npy.array(gbox) * 0.5
    else:
        print("Oops! gen_disk(): Missing box dimensions for GRO output - FULL STOP!!!\n")
        sys.exit(5)

    rmin = rint

    # mext = index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    # mint = index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)

    alpha = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)
    theta = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude)
    cosa = cos(alpha)
    sina = sin(alpha)
    cost = cos(theta)
    sint = sin(theta)

    rvec = []
    rmax = 0.0

    # matms = len(atms0)
    # matms = mnatm[0]
    mmols = mnmol[0]
    for m in range(mmols):

        matms = mnatm[m]

        if is_inv:
            if molnm[m] == "SDS":
                mext = 37  # 'C1' # 0  # 'S1' in SDS
                mint = 5  # 'C(TERM)' in SDS
            elif molnm[m] == "CTA":
                mext = 40  # 16 # 'C5' # 18 # 'C6'  in CTAB
                mint = 16  # 58 # 'C19' in CTAB
        elif molnm[m] == "SDS":
            mext = 5  # 'C1' # 0  # 'S1' in SDS
            mint = 37  # 'C(TERM)' in SDS
        elif molnm[m] == "CTA":
            mext = 16  # 16 # 'C5' # 18 # 'C6'  in CTAB
            mint = 40  # 58 # 'C19' in CTAB

        mmint = mint
        mmext = mext

        masum = 0
        if m > 0:
            atms1.append([])
            axyz1.append([] * 3)
        #       masum = sum(mnatm[0:m])
        #       mmint = mmint + masum #sum(mnatm[0:m])
        #       mmext = mmext + masum #sum(mnatm[0:m])

        print("gen_ring(): aligning molecule " + str(m) + " '" + str(molnm[m]) + "' of " + str(mnatm[m]) + \
              " atoms starting at " + str(masum) + "; mint = " + str(mmint) + ", mext = " + str(mmext))

        print("gen_ring(): Using atms0(" + str(m) + ") of " + str(len(atms0[m])) + " item(s) & axyz0(" + str(
            m) + ") of " + str(len(axyz0[m])) + \
              " item(s) x " + str(len(axyz0[m][0])) + "\n")

        vorg = npy.array(axyz0[m][mmint])
        vec0 = npy.array(axyz0[m][mmext]) - vorg  # npy.array(axyz0[mint]) # the primary alignment vector for molecule

        rvec.append(npy.linalg.norm(vec0))
        if rmax < rvec[len(rvec) - 1]: rmax = rvec[len(rvec) - 1]

        vec2 = npy.array([1.0, 0.0, 0.0])  # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
        rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

        pmax = 0.0
        vmax = npy.array([0.0, 0.0, 0.0])
        for i in range(matms):
            vec1 = npy.array(axyz0[m][i + masum]) - vorg
            vec2 = npy.dot(rotM, vec1)
            diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
            if diff * diff > TINY:
                print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
            # find the max deviation from the OX axis
            pox2 = vec2[1] ** 2 + vec2[2] ** 2
            if pox2 > pmax:
                pmax = pox2
                vmax[1] = vec2[1]
                vmax[2] = vec2[2]

        # cos / sin of rotation angle towards OZ
        cmax = npy.dot(vmax, [0.0, 0.0, 1.0]) / npy.linalg.norm(vmax)
        smax = npy.sqrt(1.0 - cmax ** 2)
        rotM = npy.array([[1.0, 0.0, 0.0], [0.0, cmax, -smax], [0.0, smax, cmax]])

        # rotate molecule so its max 'thickness' is in XZ plane
        for i in range(matms):
            vec1 = npy.array(axyz0[m][i + masum]) - vorg
            vec2 = npy.dot(rotM, vec1)
            # check the norm of the rotated vector for consistency
            diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
            if diff * diff > TINY:
                print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
            axyz0[m][i + masum] = list(vec2)

        # place the first molecule in correct orientation

        vorg = npy.array(axyz0[m][mmint])
        vec0 = npy.array(axyz0[m][mmext]) - npy.array(axyz0[m][mmint])

        vec2 = npy.array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
        rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

        for i in range(matms):
            vec1 = npy.array(axyz0[m][i + masum]) - vorg
            vec2 = npy.dot(rotM, vec1)
            # check the norm of the rotated vector for consistency
            diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
            if diff * diff > TINY:
                print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
            axyz0[m][i + masum] = list(vec2)

        vorg = npy.array(axyz0[m][mmint])
        # vec0 = npy.array(axyz0[m][mmext])-vorg  #npy.array(axyz0[m][mmint])

    # debugging: output a single molecules sample
    # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
    #              resname='SDS', resid=1, start=0, ntot=matms)

    # generate the shape (ring/disk)

    natms = 0

    dphi = TwoPi / float(nmols)

    # Z-shift
    vecz = npy.array([0.0, 0.0, zshift])

    # rotation angle in the XY plane
    aphi0 = 0.0

    # the loop produces one ring (disk) of molecules (each rotated around Z axis)
    for k in range(nmols):

        aphi = aphi0 + float(k) * dphi

        m = 0
        if mmols > 1: m = random.randint(mmols)
        #      if float(natms) % 2.0 > 0.0 :
        #      #if natms % 2 > 0 :
        #        m = 1
        #      else :
        #        m = 0

        if is_inv:
            if molnm[m] == "SDS":
                mext = 37  # 'C1' # 0  # 'S1' in SDS
                mint = 5  # 'C(TERM)' in SDS
            elif molnm[m] == "CTA":
                mext = 40  # 16 # 'C5' # 18 # 'C6'  in CTAB
                mint = 16  # 58 # 'C19' in CTAB
        elif molnm[m] == "SDS":
            mext = 5  # 'C1' # 0  # 'S1' in SDS
            mint = 37  # 'C(TERM)' in SDS
        elif molnm[m] == "CTA":
            mext = 16  # 16 # 'C5' # 18 # 'C6'  in CTAB
            mint = 40  # 58 # 'C19' in CTAB

        mmint = mint
        mmext = mext

        masum = 0
        #      if m > 0 :
        #        masum = sum(mnatm[0:m])
        #        mmint = mmint + masum
        #        mmext = mmext + masum

        # vorg = npy.array(axyz0[m][mmint])
        # rvec = npy.linalg.norm(vec0)

        # shift vector along radial direction + Z-shift
        if is_inv:
            vec0 = npy.array([cos(aphi), sin(aphi), 0.0]) * (rmin + rmax - rvec[m]) + vecz
        else:
            vec0 = npy.array([cos(aphi), sin(aphi), 0.0]) * (rmin + rmax - rvec[m] - DMIN * 0.5) + vecz

        # merely rotate about Z axis
        cosa = cos(aphi + alpha)
        sina = sin(aphi + alpha)
        rotM = npy.array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

        if is_pin:
            vec1 = npy.array(axyz0[m][masum]) - npy.array(axyz0[m][mmint])  # vorg
            vec2 = npy.dot(rotM, vec1)
            vec1 = vec2 + vec0
            if is_inv:
                if (vec1[0] ** 2 + vec1[1] ** 2 < 7.29) or (vec1[0] ** 2 + vec1[2] ** 2 < 7.29) or (
                        vec1[1] ** 2 + vec1[2] ** 2 < 7.29):
                    continue
            else:
                if (vec1[0] ** 2 + vec1[1] ** 2 < 9.0) or (vec1[0] ** 2 + vec1[2] ** 2 < 9.0) or (
                        vec1[1] ** 2 + vec1[2] ** 2 < 9.0):
                    continue

        mnmol.append(m)

        matms = mnatm[m]

        for i in range(matms):
            vec1 = npy.array(axyz0[m][i + masum]) - npy.array(axyz0[m][mmint])  # vorg
            vec2 = npy.dot(rotM, vec1)

            # check the norm of the rotated vector for consistency
            diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
            if diff * diff > TINY:
                print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")

            # add new molecule to the output
            axyz1[m].append(list(vec2 + vec0))
            atms1[m].append(atms0[m][i + masum])
            natms += 1

# end of gen_ring()


def gen_ring0(gbox, atms0, axyz0, atms1, axyz1, rint, mext, mint, nmols, \
              alpha=0.0, theta=0.0, zshift=0.0, ishape=1, hdthet=0.0):

    hbox = 0.0
    if len(gbox) > 0:
        hbox = npy.array(gbox) * 0.5
    else:
        print("Oops! gen_disk(): Missing box dimensions for GRO output - FULL STOP!!!\n")
        sys.exit(5)

    rmin = rint

    # mext = index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    # mint = index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)

    alpha = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)
    theta = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude)
    cosa = cos(alpha)
    sina = sin(alpha)
    cost = cos(theta)
    sint = sin(theta)

    matms = len(atms0)

    vorg = npy.array(axyz0[mint])
    vec0 = npy.array(axyz0[mext]) - vorg  # npy.array(axyz0[mint]) # the primary alignment vector for molecule

    vec2 = npy.array([1.0, 0.0, 0.0])  # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
    rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

    pmax = 0.0
    vmax = npy.array([0.0, 0.0, 0.0])
    for i in range(matms):
        vec1 = npy.array(axyz0[i]) - vorg
        vec2 = npy.dot(rotM, vec1)
        diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
        if diff * diff > TINY:
            print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
        # find the max deviation from the OX axis
        pox2 = vec2[1] ** 2 + vec2[2] ** 2
        if pox2 > pmax:
            pmax = pox2
            vmax[1] = vec2[1]
            vmax[2] = vec2[2]

    # cos & sin of the rotation angle around OX to put the max deviation in the XZ plane
    cmax = npy.dot(vmax, [0.0, 0.0, 1.0]) / npy.linalg.norm(vmax)
    smax = npy.sqrt(1.0 - cmax ** 2)
    rotM = npy.array([[1.0, 0.0, 0.0], [0.0, cmax, -smax], [0.0, smax, cmax]])

    # rotate molecule so its max 'thickness' is in the XZ plane
    for i in range(matms):
        vec1 = npy.array(axyz0[i]) - vorg
        vec2 = npy.dot(rotM, vec1)
        # check the norm of the rotated vector for consistency
        diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
        if diff * diff > TINY:
            print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")
        axyz0[i] = list(vec2)

    # place the first molecule in correct orientation

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])
    vorg = npy.array(axyz0[mint])

    vec2 = npy.array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
    rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)
    for i in range(matms):
        vec1 = npy.array(axyz0[i]) - vorg
        vec2 = npy.dot(rotM, vec1)
        diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
        if diff * diff > TINY:
            print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
        axyz0[i] = list(vec2)

    vorg = npy.array(axyz0[mint])
    vec0 = npy.array(axyz0[mext]) - vorg  # npy.array(axyz0[mint])

    # debugging: output a single molecules sample
    # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
    #              resname='SDS', resid=1, start=0, ntot=matms)

    # generate the shape (ring/disk)

    natms = 0

    dphi = TwoPi / float(nmols)

    # Z-shift
    vecz = npy.array([0.0, 0.0, zshift])

    # rotation angle in the XY plane
    aphi0 = 0.0

    # the loop produces one ring (disk) of molecules (each rotated around Z axis)
    for k in range(nmols):

        aphi = aphi0 + float(k) * dphi

        # shift vector along radial direction + Z-shift
        vec0 = npy.array([cos(aphi), sin(aphi), 0.0]) * rmin + vecz

        # merely rotate about Z axis
        cosa = cos(aphi + alpha)
        sina = sin(aphi + alpha)
        rotM = npy.array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

        for i in range(matms):
            vec1 = npy.array(axyz0[i]) - vorg
            vec2 = npy.dot(rotM, vec1)

            # check the norm of the rotated vector for consistency
            diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec2)
            if diff * diff > TINY:
                print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")

            # add new molecule to the output
            axyz1.append(list(vec2 + vec0))
            atms1.append(atms0[i])

            natms += 1

# end of gen_ring0()


def gen_disk(gbox, atms0, axyz0, atms1, axyz1, rint, mext, mint, nmols, ndisk=1, nstep=0, \
             alpha=0.0, theta=0.0, zshift=0.0, ishape=1, hdthet=0.0):

    hbox = 0.0
    if len(gbox) > 0:
        hbox = npy.array(gbox) * 0.5
    else:
        print("Oops! gen_disk(): Missing box dimensions for GRO output - FULL STOP!!!\n")
        sys.exit(5)

    rmin = rint

    # mext = index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    # mint = index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)

    alpha = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)
    theta = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude)
    cosa = cos(alpha)
    sina = sin(alpha)
    cost = cos(theta)
    sint = sin(theta)

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])  # the primary alignment vector for molecule
    vec2 = npy.array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
    # vec2 = npy.array([1.0, 0.0, 0.0]) # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
    rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

    matms = len(atms0)
    if ishape == 4:
        # for a mix of rods: the 'origin' is midway between the tips
        vorg = (npy.array(axyz0[mext]) + npy.array(axyz0[mint])) * 0.5
        BMIN = 8.0

        # put COM in the box origin (i.e. subtract from all the coordinates within a rod)

        vcom = npy.array([0.0, 0.0, 0.0])
        for i in range(matms):
            vcom += npy.array(axyz0[i])
        vcom = vcom / float(matms)

        for i in range(matms):
            axyz1.append(list(npy.array(axyz0[i]) - vcom))
            axyz1[i][2] -= BMIN * 0.5
            atms1.append(atms0[i])
    else:
        vorg = npy.array(axyz0[mint])  # the 'origin' within molecule

    # place the first molecule in correct orientation

    for i in range(matms):
        vec1 = npy.array(axyz0[i]) - vorg
        vec3 = npy.dot(rotM, vec1)
        diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec3)
        if diff * diff > TINY:
            print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
        axyz0[i] = list(vec3)

    # debugging: output a single molecules sample
    # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
    #              resname='SDS', resid=1, start=0, ntot=matms)

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])
    vorg = npy.array(axyz0[mint])

    # generate the shape (disk)

    natms = 0
    zdisp = zshift - DMIN

    rscl = 1.0
    # for a spherical micelle/vesicle
    # if ishape == 3 :
    #   rscl = 0.5
    #   nrots = abs(ndisk)
    #   ndisk = 1

    nturn = abs(ndisk)
    if nturn > 1: zdisp -= DMIN * float(nturn + nstep + sint) * 0.5

    dphi = TwoPi / float(nmols)
    for l in range(nturn):

        # z-shift per disk or turn
        zdisp += DMIN

        vecz = npy.array([0.0, 0.0, zdisp])

        if (ishape == -4):
            aphi0 = 0.65 * dphi
        elif (ndisk < 0 and l % 2 > 0):
            aphi0 = 0.5 * dphi
        else:
            aphi0 = 0.0

        # the loop produces one disk or turn of a spiral along z (shift per entire band turn = nstep)
        for k in range(nmols):

            cost = cos(theta)
            sint = sin(theta)
            # cost = 1.0
            # sint = 0.0

            #   ishape = 1 # disk
            #   if shape == 'rod'  : ishape = 2
            #   if shape == 'ball' : ishape = 3
            #   if shape == 'mix'  : ishape = 4
            #   if shape == 'ves'  : ishape = 5

            # Z-shift per molecule
            rscl = 1.0
            if ishape < 2 and float(nmols) % 2.0 <= TINY:
                if float(k + ishape) % 2.0 <= TINY:
                    rscl = 0.5  # 0.666667
                    if zdisp > TINY:
                        vecz = npy.array(
                            [0.0, 0.0, zdisp + float(k * nstep) * DMIN / float(nmols) - (1.0 - rscl) * DMIN])
                        cost = cos(theta - hdthet * Pi / 360.0)
                        sint = sin(theta - hdthet * Pi / 360.0)
                    elif zdisp < TINY:
                        vecz = npy.array(
                            [0.0, 0.0, zdisp + float(k * nstep) * DMIN / float(nmols) + (1.0 - rscl) * DMIN])
                        cost = cos(theta + hdthet * Pi / 360.0)
                        sint = sin(theta + hdthet * Pi / 360.0)
                else:
                    if zdisp > TINY:
                        vecz = npy.array(
                            [0.0, 0.0, zdisp + float(k * nstep) * DMIN / float(nmols)])  # -(1.0-rscl)*DMIN])
                        cost = cos(theta + hdthet * Pi / 360.0)
                        sint = sin(theta + hdthet * Pi / 360.0)
                    elif zdisp < TINY:
                        vecz = npy.array(
                            [0.0, 0.0, zdisp + float(k * nstep) * DMIN / float(nmols)])  # +(1.0-rscl)*DMIN])
                        cost = cos(theta - hdthet * Pi / 360.0)
                        sint = sin(theta - hdthet * Pi / 360.0)
            else:
                vecz = npy.array([0.0, 0.0, zdisp + float(k * nstep) * DMIN / float(nmols)])

            aphi = aphi0 + float(k) * dphi
            vec4 = npy.array([cos(aphi), sin(aphi), 0.0]) * (rmin - DMIN * (1.0 - rscl)) + vecz
            # vec4 = npy.array([cos(aphi)*cost, sin(aphi)*cost, sint])*rmin*rscl + vecz

            # merely rotate around Z axiz
            cosa = cos(aphi + alpha)
            sina = sin(aphi + alpha)
            rotM = npy.array([[cosa, -sina, 0.0], [sina, cosa, 0.0], [0.0, 0.0, 1.0]])

            for i in range(matms):
                vec1 = npy.array(axyz0[i]) - vorg
                vec3 = npy.dot(rotM, vec1)

                diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec3)
                if diff * diff > TINY:
                    print("Warning: vector diff upon rotation about Z: (" + str(i) + ") = " + str(diff) + "\n")

                axyz1.append(list(vec3 + vec4))
                atms1.append(atms0[i])

                natms += 1

# end of gen_disk()


def get_mins(axyz):
    vmin = [0., 0., 0.]
    imin = [-1, -1, -1]

    if axyz:
        mini = []

        vmin[0] = min(axyz, key=lambda x: x[0])[0]
        mini.append([i for i, xxx in enumerate(axyz) if vmin[0] in xxx])
        # print("gen_lattice(): Min(x) = "+str(vmin[0])+" @ "+str(mini[0]))#+"\n")
        # " @ " +str( [(i, xxx.index(xmin)) for i, xxx in enumerate(axyz) if xmin in xxx] )+"\n")

        vmin[1] = min(axyz, key=lambda y: y[1])[1]
        mini.append([i for i, yyy in enumerate(axyz) if vmin[1] in yyy])
        # print("gen_lattice(): Min(y) = "+str(vmin[1])+" @ "+str(mini[1]))#+"\n")
        # " @ " +str( [(i, yyy.index(ymin)) for i, yyy in enumerate(axyz) if ymin in yyy] )+"\n")

        vmin[2] = min(axyz, key=lambda z: z[2])[2]
        mini.append([i for i, zzz in enumerate(axyz) if vmin[2] in zzz])
        # print("gen_lattice(): Min(z) = "+str(vmin[2])+" @ "+str(mini[2])+"\n")
        # " @ " +str( [(i, zzz.index(zmin)) for i, zzz in enumerate(axyz) if zmin in zzz] )+"\n")

        for k in range(len(mini)):
            imin[k] = mini[k][int(len(mini[k]) / 2)]
            # if len(mini[k]) > 1 :
            # mini[k][0] = mini[k][int(len(mini[k])/2)]
            # del mini[k][1:]

    return vmin, imin

# end of get_mins()


def get_maxs(axyz):
    vmax = [0., 0., 0.]  # [-HUGE,-HUGE,-HUGE]
    imax = [-1, -1, -1]

    if axyz:
        maxi = []

        vmax[0] = max(axyz, key=lambda x: x[0])[0]
        maxi.append([i for i, xxx in enumerate(axyz) if vmax[0] in xxx])
        # print("gen_lattice(): Max(x) = "+str(vmax[0])+" @ "+str(maxi[0]))#+"\n")
        # " @ " +str( [(i, xxx.index(xmax)) for i, xxx in enumerate(axyz) if xmax in xxx] )+"\n")

        vmax[1] = max(axyz, key=lambda y: y[1])[1]
        maxi.append([i for i, yyy in enumerate(axyz) if vmax[1] in yyy])
        # print("gen_lattice(): Max(y) = "+str(vmax[1])+" @ "+str(maxi[1]))#+"\n")
        # " @ " +str( [(i, yyy.index(ymax)) for i, yyy in enumerate(axyz) if ymax in yyy] )+"\n")

        vmax[2] = max(axyz, key=lambda z: z[2])[2]
        maxi.append([i for i, zzz in enumerate(axyz) if vmax[2] in zzz])
        # print("gen_lattice(): Max(z) = "+str(vmax[2])+" @ "+str(maxi[2])+"\n")
        # " @ " +str( [(i, zzz.index(zmax)) for i, zzz in enumerate(axyz) if zmax in zzz] )+"\n")

        for k in range(len(maxi)):
            imax[k] = maxi[k][int(len(maxi[k]) / 2)]
            # if len(maxi[k]) > 1 :
            # maxi[k][0] = maxi[k][int(len(maxi[k])/2)]
            # del maxi[k][1:]

    return vmax, imax

# end of get_maxs()


def gen_lattice(gbox, atms0, axyz0, atms1, axyz1, nx=1, ny=1, nz=1, \
                alpha=0.0, theta=0.0, hbuf=0.0, ishape=1):
    # from operator import itemgetter

    matms = len(atms0)

    hbox = 0.0
    if len(gbox) > 0:
        hbox = npy.array(gbox) * 0.5
    else:
        print("Oops! gen_disk(): Missing box dimensions for GRO output - FULL STOP!!!\n")
        sys.exit(5)

    dbx = gbox[0] / float(nx)
    dby = gbox[1] / float(ny)
    dbz = gbox[2] / float(nz)
    hbx = dbx / 2.0
    hby = dby / 2.0
    hbz = dbz / 2.0

    # mext = index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    # mint = index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)

    alpha = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)
    theta = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude)
    cosa = cos(alpha)
    sina = sin(alpha)
    cost = cos(theta)
    sint = sin(theta)

    vmin = []
    imin = []
    vmax = []
    imax = []

    vmin, imin = get_mins(axyz0)
    vmax, imax = get_maxs(axyz0)

    print("gen_lattice(): Box(xyz) = " + str(gbox))  # +"\n")
    print("gen_lattice(): Hbx(xyz) = " + str(hbox))  # +"\n")
    print("gen_lattice(): Min(xyz) = " + str(vmin) + " @ " + str(imin))  # +"\n")
    print("gen_lattice(): Max(xyz) = " + str(vmax) + " @ " + str(imax) + "\n")
    # sys.exit(0)

    mint = imin[2]
    mext = imax[2]

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])  # the primary alignment vector for molecule
    vec2 = npy.array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
    # vec2 = npy.array([1.0, 0.0, 0.0]) # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
    rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

    # the 'origin' is midway between the tips
    vorg = (npy.array(axyz0[mext]) + npy.array(axyz0[mint])) * 0.5

    # place the first molecule in correct orientation

    for i in range(matms):
        vec1 = npy.array(axyz0[i])  # -vorg
        vec3 = npy.dot(rotM, vec1)
        diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec3)
        if diff * diff > TINY:
            print("Warning: vector diff upon rotation (" + str(i) + ") = " + str(diff) + "\n")
        axyz0[i] = list(vec3)

    # debugging: output a single molecules sample
    # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
    #              resname='SDS', resid=1, start=0, ntot=matms)

    vmin, imin = get_mins(axyz0)
    vmax, imax = get_maxs(axyz0)

    print("gen_lattice(): Box(xyz) = " + str(gbox))  # +"\n")
    print("gen_lattice(): Hbx(xyz) = " + str(hbox))  # +"\n")
    print("gen_lattice(): Min(xyz) = " + str(vmin) + " @ " + str(imin))  # +"\n")
    print("gen_lattice(): Max(xyz) = " + str(vmax) + " @ " + str(imax) + "\n")

    # put first COM in the box origin (i.e. subtract from all the coordinates within a rod)

    vcom = npy.array([0.0, 0.0, 0.0])
    for i in range(matms):
        vcom += npy.array(axyz0[i])
    vcom = vcom / float(matms)

    for i in range(matms):
        axyz0[i][0] = axyz0[i][0] - vcom[0]
        axyz0[i][1] = axyz0[i][1] - vcom[1]
        axyz0[i][2] = axyz0[i][2] - vcom[2]

    vmin, imin = get_mins(axyz0)
    vmax, imax = get_maxs(axyz0)

    # hbuf = BUFF #*0.5
    cbox = npy.array([vmax[0] - vmin[0] + hbuf, vmax[1] - vmin[1] + hbuf, vmax[2] - vmin[2] + hbuf])
    lbox = npy.array([cbox[0] * float(nx), cbox[1] * float(ny), cbox[2] * float(nz)])

    print("gen_lattice(): Lbox(xyz) = " + str(list(lbox)))  # +"\n")
    print("gen_lattice(): Cbox(xyz) = " + str(list(cbox)))  # +"\n")
    print("gen_lattice(): Min(xyz) = " + str(vmin) + " @ " + str(imin))  # +"\n")
    print("gen_lattice(): Max(xyz) = " + str(vmax) + " @ " + str(imax) + "\n")

    mint = imin[2]
    mext = imax[2]

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])
    vorg = npy.array(axyz0[mint])

    # generate the lattice

    dxyz = npy.array(-cbox * 0.5)
    for i in range(nx):
        dxyz[0] += cbox[0]
        dxyz[1] = -cbox[1] * 0.5
        for j in range(ny):
            dxyz[1] += cbox[1]
            dxyz[2] = -cbox[2] * 0.5
            for k in range(nz):
                dxyz[2] += cbox[2]
                for m in range(matms):
                    axyz1.append(list(npy.array(axyz0[m]) + dxyz))
                    atms1.append(atms0[m])


# end gen_lattice()


def gen_latticeM(gbox, atms00, axyz00, atms1, axyz1, nx=1, ny=1, nz=1, \
                 alpha=0.0, theta=0.0, hbuf=0.0, ishape=1):
    # from operator import itemgetter

    atms0 = [a for atms in atms00 for a in atms]
    axyz0 = [a for axyz in axyz00 for a in axyz]

    matms = len(atms0)

    hbox = 0.0
    if len(gbox) > 0:
        hbox = npy.array(gbox) * 0.5
    else:
        print("Oops! gen_disk(): Missing box dimensions for GRO output - FULL STOP!!!\n")
        sys.exit(5)

    dbx = gbox[0] / float(nx)
    dby = gbox[1] / float(ny)
    dbz = gbox[2] / float(nz)
    hbx = dbx / 2.0
    hby = dby / 2.0
    hbz = dbz / 2.0

    # mext = index of backbone exterior atom - 1 for 'S1' or 5 'C1'  for SDS (CHARMM-36)
    # mint = index of backbone interior atom - 38 'C12' for SDS (CHARMM-36)

    alpha = alpha * Pi / 180.0  # initial rotation angle on XY plane   (azimuth)
    theta = theta * Pi / 180.0  # initial rotation angle from XY plane (altitude)
    cosa = cos(alpha)
    sina = sin(alpha)
    cost = cos(theta)
    sint = sin(theta)

    vmin = []
    imin = []
    vmax = []
    imax = []

    vmin, imin = get_mins(axyz0)
    vmax, imax = get_maxs(axyz0)

    print("gen_lattice(): Box(xyz) = " + str(gbox))  # +"\n")
    print("gen_lattice(): Hbx(xyz) = " + str(hbox))  # +"\n")
    print("gen_lattice(): Min(xyz) = " + str(vmin) + " @ " + str(imin))  # +"\n")
    print("gen_lattice(): Max(xyz) = " + str(vmax) + " @ " + str(imax) + "\n")
    # sys.exit(0)

    mint = imin[2]
    mext = imax[2]

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])  # the primary alignment vector for molecule
    vec2 = npy.array([cosa * cost, sina * cost, sint])  # the initial alignment vector (director)
    # vec2 = npy.array([1.0, 0.0, 0.0]) # ([cos(0.0), sin(0.0), 0.0]) # often it would be the OX axis
    rotM = vec_align_matrix(vec0, vec2, InvM1)  # rotation matrix to align vec0 -> vec2 (no stretching)

    # the 'origin' is midway between the tips
    vorg = (npy.array(axyz0[mext]) + npy.array(axyz0[mint])) * 0.5

    # place the first molecule in correct orientation

    #   for i in range(matms) :
    #      vec1 = npy.array(axyz0[i]) #-vorg
    #      vec3 = npy.dot(rotM,vec1)
    #      diff = npy.linalg.norm(vec1) - npy.linalg.norm(vec3)
    #      if diff*diff > TINY :
    #         print("Warning: vector diff upon rotation ("+str(i)+") = "+str(diff)+"\n")
    #      axyz0[i] = list(vec3)

    # debugging: output a single molecules sample
    # write_mol_gro('config-2b_disk_SDS-sample.gro', 'Single SDS sample', atms0, axyz0, gbox, \
    #              resname='SDS', resid=1, start=0, ntot=matms)

    vmin, imin = get_mins(axyz0)
    vmax, imax = get_maxs(axyz0)

    print("gen_lattice(): Box(xyz) = " + str(gbox))  # +"\n")
    print("gen_lattice(): Hbx(xyz) = " + str(hbox))  # +"\n")
    print("gen_lattice(): Min(xyz) = " + str(vmin) + " @ " + str(imin))  # +"\n")
    print("gen_lattice(): Max(xyz) = " + str(vmax) + " @ " + str(imax) + "\n")

    # put first COM in the box origin (i.e. subtract from all the coordinates within a rod)

    vcom = npy.array([0.0, 0.0, 0.0])
    for i in range(matms):
        vcom += npy.array(axyz0[i])
    vcom = vcom / float(matms)

    for i in range(matms):
        axyz0[i][0] = axyz0[i][0] - vcom[0]
        axyz0[i][1] = axyz0[i][1] - vcom[1]
        axyz0[i][2] = axyz0[i][2] - vcom[2]

    vmin, imin = get_mins(axyz0)
    vmax, imax = get_maxs(axyz0)

    # hbuf = BUFF #*0.5
    cbox = npy.array([vmax[0] - vmin[0] + hbuf, vmax[1] - vmin[1] + hbuf, vmax[2] - vmin[2] + hbuf])
    lbox = npy.array([cbox[0] * float(nx), cbox[1] * float(ny), cbox[2] * float(nz)])

    gbox[0] = lbox[0]
    gbox[1] = lbox[1]
    gbox[2] = lbox[2]

    print("gen_lattice(): Lbox(xyz) = " + str(list(lbox)))  # +"\n")
    print("gen_lattice(): Cbox(xyz) = " + str(list(cbox)))  # +"\n")
    print("gen_lattice(): Min(xyz) = " + str(vmin) + " @ " + str(imin))  # +"\n")
    print("gen_lattice(): Max(xyz) = " + str(vmax) + " @ " + str(imax) + "\n")

    mint = imin[2]
    mext = imax[2]

    mmols = mnmol[0]
    #   k = 0
    #   for m in range(mmols) :
    #      matms = mnatm[m]
    #      for i in range(matms) :
    #        #axyz0[i][0] = axyz0[i][0]-vcom[0]
    #        #axyz0[i][1] = axyz0[i][1]-vcom[1]
    #        #axyz0[i][2] = axyz0[i][2]-vcom[2]
    #        axyz00[m][i][0] = axyz0[k][0]
    #        axyz00[m][i][0] = axyz0[k][0]
    #        axyz00[m][i][0] = axyz0[k][0]
    #        k += 1

    vec0 = npy.array(axyz0[mext]) - npy.array(axyz0[mint])
    vorg = npy.array(axyz0[mint])

    #   #dbox = [0., 0., 0.]
    #   dbox = npy.zeros(3)
    #   for i in range(len(cbox)) :
    #    dbox[0] = cbox[0]/float(lbox[0])
    #    dbox[1] = cbox[1]/float(lbox[1])
    #    dbox[2] = cbox[2]/float(lbox[2])

    # generate the lattice

    if abs(ishape) == 6:

        dxyz = npy.array(-(lbox - cbox) * 0.5)
        for i in range(nx):
            dxyz[0] += cbox[0]
            # dxyz[1]  = -lbox[1]*0.5
            dxyz[1] = -(lbox[1] - cbox[1]) * 0.5  # -cbox[1]*0.5
            for j in range(ny):
                dxyz[1] += cbox[1]
                # dxyz[2]  = -lbox[2]*0.5
                dxyz[2] = -(lbox[2] - cbox[2]) * 0.5  # -cbox[2]*0.5
                for k in range(nz):
                    dxyz[2] += cbox[2]
                    l = 0
                    for m in range(mmols):
                        if m >= len(atms1):
                            atms1.append([])
                            axyz1.append([] * 3)
                        mnmol.append(m)
                        matms = mnatm[m]
                        for i in range(matms):
                            atms1[m].append(atms0[l])
                            axyz1[m].append(list(npy.array(axyz0[l]) + dxyz))
                            l += 1
                            # axyz1.append(list(npy.array(axyz0[m])+dxyz))
                            # atms1.append(atms0[m])

        if ishape < 0:
            dxyz = npy.array(-lbox * 0.5)
            for i in range(nx):
                dxyz[0] += cbox[0]
                dxyz[1] = -lbox[1] * 0.5
                for j in range(ny):
                    dxyz[1] += cbox[1]
                    dxyz[2] = -lbox[2] * 0.5
                    for k in range(nz):
                        dxyz[2] += cbox[2]
                        l = 0
                        for m in range(mmols):
                            if m >= len(atms1):
                                atms1.append([])
                                axyz1.append([] * 3)
                            mnmol.append(m)
                            matms = mnatm[m]
                            for i in range(matms):
                                atms1[m].append(atms0[l])
                                axyz1[m].append(list(npy.array(axyz0[l]) + dxyz))
                                l += 1
    else:

        cos30 = 0.866025403784

        cell = min(cbox)
        cbox[0] = cell
        cbox[1] = cell
        cbox[2] = cell
        lbox = npy.array([cbox[0] * float(nx), cbox[1] * float(ny) * cos30, cbox[2] * float(nz) * cos30])

        gbox[0] = lbox[0]
        gbox[1] = lbox[1]
        gbox[2] = lbox[2]

        # dxyz = npy.array(-(lbox*0.5+cbox*0.5))
        dxyz = npy.array(-cbox * 0.5)

        # dxyz[2]  = -(lbox[2]+cbox[2]*cos30)*0.5
        dxyz[2] = -cbox[2] * cos30 * 0.5
        for k in range(nz):
            dxyz[2] += cbox[2] * cos30

            dxyz[1] = -cbox[1] * cos30 * 0.5  # -lbox[1]*0.5 #+cbox[1]*cos30
            dx = 0.0
            nyd = k % 2
            if nyd == 0:
                dxyz[1] += cbox[1] * cos30 / 3.0  # *0.25
                # dx = cbox[0]*0.25
            else:
                dxyz[1] -= cbox[1] * cos30 / 3.0  # *0.25
                # dx = -cbox[0]*0.25
            for j in range(ny):
                dxyz[1] += cbox[1] * cos30

                dxyz[0] = -cbox[0] * 0.5  # -lbox[0]*0.5-dx
                nxd = j % 2
                if nxd == 0:
                    dxyz[0] += cbox[0] * 0.25
                else:
                    dxyz[0] -= cbox[0] * 0.25
                for i in range(nx):  # range(nx+nxd) :
                    dxyz[0] += cbox[0]

                    l = 0
                    for m in range(mmols):
                        if m >= len(atms1):
                            atms1.append([])
                            axyz1.append([] * 3)
                        mnmol.append(m)
                        matms = mnatm[m]
                        for i in range(matms):
                            atms1[m].append(atms0[l])
                            axyz1[m].append(list(npy.array(axyz0[l]) + dxyz))
                            # axyz1[m].append(list(npy.array(axyz0[l])+dxyz+lbox*0.5))
                            l += 1


# end gen_latticeM()
