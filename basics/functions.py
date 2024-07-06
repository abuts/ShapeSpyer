"""
.. module:: functions
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: helper functions unfit for inclusion in any abstraction class

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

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

from basics.globals import *
#from ioports.ioxyz import *
#from ioports.iofiles import *


def get_mins(axyz):
    vmin = [0., 0., 0.]
    imin = [-1, -1, -1]

    if axyz:
        mini = []

        vmin[0] = min(axyz, key=lambda x: x[0])[0]
        mini.append([i for i, xxx in enumerate(axyz) if vmin[0] == xxx[0]])
        #mini.append([i for i, xxx in enumerate(axyz) if vmin[0] in xxx])
        print("\nget_mins(0): Min(x) = "+str(vmin[0])+" @ "+str(mini[0])) #+"\n")
        # " @ " +str( [(i, xxx.index(xmin)) for i, xxx in enumerate(axyz) if xmin in xxx] )+"\n")

        vmin[1] = min(axyz, key=lambda y: y[1])[1]
        mini.append([i for i, yyy in enumerate(axyz) if vmin[1] == yyy[1]])
        #mini.append([i for i, yyy in enumerate(axyz) if vmin[1] in yyy])
        print("get_mins(1): Min(y) = "+str(vmin[1])+" @ "+str(mini[1])) #+"\n")
        # " @ " +str( [(i, yyy.index(ymin)) for i, yyy in enumerate(axyz) if ymin in yyy] )+"\n")

        vmin[2] = min(axyz, key=lambda z: z[2])[2]
        mini.append([i for i, zzz in enumerate(axyz) if vmin[2] == zzz[2]])
        #mini.append([i for i, zzz in enumerate(axyz) if vmin[2] in zzz])
        print("get_mins(2): Min(z) = "+str(vmin[2])+" @ "+str(mini[2])+"\n")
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
        maxi.append([i for i, xxx in enumerate(axyz) if vmax[0] == xxx[0]])
        #maxi.append([i for i, xxx in enumerate(axyz) if vmax[0] in xxx])
        print("\nget_maxs(0): Max(x) = "+str(vmax[0])+" @ "+str(maxi[0])) #+"\n")
        # " @ " +str( [(i, xxx.index(xmax)) for i, xxx in enumerate(axyz) if xmax in xxx] )+"\n")

        vmax[1] = max(axyz, key=lambda y: y[1])[1]
        maxi.append([i for i, yyy in enumerate(axyz) if vmax[1] == yyy[1]])
        #maxi.append([i for i, yyy in enumerate(axyz) if vmax[1] in yyy])
        print("get_maxs(1): Max(y) = "+str(vmax[1])+" @ "+str(maxi[1])) #+"\n")
        # " @ " +str( [(i, yyy.index(ymax)) for i, yyy in enumerate(axyz) if ymax in yyy] )+"\n")

        vmax[2] = max(axyz, key=lambda z: z[2])[2]
        maxi.append([i for i, zzz in enumerate(axyz) if vmax[2] == zzz[2]])
        #maxi.append([i for i, zzz in enumerate(axyz) if vmax[2] in zzz])
        print("get_maxs(2): Max(z) = "+str(vmax[2])+" @ "+str(maxi[2])+"\n")
        # " @ " +str( [(i, zzz.index(zmax)) for i, zzz in enumerate(axyz) if zmax in zzz] )+"\n")

        for k in range(len(maxi)):
            imax[k] = maxi[k][int(len(maxi[k]) / 2)]
            # if len(maxi[k]) > 1 :
            # maxi[k][0] = maxi[k][int(len(maxi[k])/2)]
            # del maxi[k][1:]

    return vmax, imax
# end of get_maxs()


# def vec_align_matrix(fi, ti, invM=InvM0):
#     # get rotation matrix to align fi -> ti (no stretching)
#     f = fi / np.linalg.norm(fi)
#     t = ti / np.linalg.norm(ti)
#     c = np.dot(f, t)
#     # if (1.0 - c) < 2.0 * TINY:
#     #     # the original vector is parallel to the target director
#     #     #c = 1.0 - 2.0 * TINY
#     #     return np.array(UnitM)
#     # if (1.0 + c) < 2.0 * TINY:
#     #    # the original vector is antiparallel to the target director
#     #    #c = 2.0 * TINY - 1.0
#     #    return np.array(invM)
#     # h = (1.0 - c) / (1.0 - c ** 2)
#     # v = np.cross(f, t)
#     # u = v / np.linalg.norm(v)
#     # vx, vy, vz = v
#     cp1 = c + 1.0
#     if cp1 < 2.0 * TINY:
#         # the original vector is antiparallel to the target director
#         return np.array(InvM0)
#     h = 1.0 / cp1
#     vx, vy, vz = np.cross(f, t)
#     rotM = [[c + h * vx ** 2, h * vx * vy - vz, h * vx * vz + vy], \
#             [h * vx * vy + vz, c + h * vy ** 2, h * vy * vz - vx], \
#             [h * vx * vz - vy, h * vy * vz + vx, c + h * vz ** 2]]
#     return np.array(rotM)
# # end of vec_align_matrix()
