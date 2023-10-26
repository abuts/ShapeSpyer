"""
.. module:: protovector
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction classes for dealing with 3D vectors and points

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
__version__ = "0.1.4 (Beta)"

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

from math import sqrt, acos
from numpy import array, ndarray, dot, cross, double
from numpy.linalg import norm

from basics.globals import TINY, UnitM, InvM0 #, InvM1, InvM2

#from typing import TypeVar
#_F = TypeVar('_F', float, double)


class Vec3(list):

    #def __init__(self, x: _F = 0.0, y: _F = 0.0 , z: _F = 0.0):
    def __init__(self, x: float = 0.0, y: float = 0.0 , z: float = 0.0):
        super(Vec3, self).__init__([x, y, z])

    #def __del__(self):
        #super(Vec3,self).__del__()  # 'super(Vec3,self)' object has no attribute '__del__'

    def __repr__(self):
        return '{self.__class__.__name__} => [ {self[0]} {self[1]} {self[2]} ]'.format(self=self)

    def copy(self):
        return Vec3(self[0], self[1], self[2])

    def pop(self, __index: int = ...):
        #if len(self) > 3:
        #    super(Vec3, self).pop(__index)
        #else:
        print(f"{self.__class__.__name__}.pop(): Number of components cannot be changed!")
        return self

    def remove(self, item: float) -> None:
        #if len(self) > 3:
        #    super(Vec3, self).remove(item)
        #else:
        print(f"{self.__class__.__name__}.remove(): Number of components cannot be changed!")

    def append(self, item: float) -> None:
        #if len(self) < 3:
        #    super(Vec3, self).append(item)
        #else:
        print(f"{self.__class__.__name__}.append(): Number of components cannot be changed!")

    def __add__(self, other):
        x1, y1, z1 = self
        x2, y2, z2 = other
        return Vec3(x1+x2, y1+y2, z1+z2)

    def __iadd__(self, other):
        self[0] = self[0] + other[0]
        self[1] = self[1] + other[1]
        self[2] = self[2] + other[2]
        return self  # + other

    def __sub__(self, other):
        x1, y1, z1 = self
        x2, y2, z2 = other
        return Vec3(x1-x2, y1-y2, z1-z2)

    def __isub__(self, other):
        self[0] = self[0] - other[0]
        self[1] = self[1] - other[1]
        self[2] = self[2] - other[2]
        return self  # - other

    def __truediv__(self, other):
        x, y, z = self
        fnum = 1.0 / float(other)
        return Vec3(x*fnum, y*fnum, z*fnum)

    def __idiv__(self, other):
        flo = 1.0 / float(other)
        self[0] = self[0] * flo
        self[1] = self[1] * flo
        self[2] = self[2] * flo
        return self  # / float(other)

    def __matmul__(self, other):
        x, y, z = self
        fnum = float(other)
        return Vec3(x*fnum, y*fnum, z*fnum)

    def __mul__(self, other):
        x, y, z = self
        fnum = float(other)
        return Vec3(x*fnum, y*fnum, z*fnum)

    def __imul__(self, other):
        flo = float(other)
        self[0] = self[0] * flo
        self[1] = self[1] * flo
        self[2] = self[2] * flo
        return self  # * float(other)

    #def __rmul__(self, other):
    #    flo = float(other)
    #    self[0] = self[0] * flo
    #    self[1] = self[1] * flo
    #    self[2] = self[2] * flo
    #    return self  # * float(other)

    def renorm(self) -> None:
        x, y, z = self
        rnorm = 1.0 / self.norm()
        self[0] = x * rnorm
        self[1] = y * rnorm
        self[2] = z * rnorm

    def norm(self):
        x, y, z = self
        return sqrt(x*x + y*y + z*z)

    def vecProd(self, other):
        x1, y1, z1 = self
        x2, y2, z2 = other
        return Vec3(y1*z2 - z1*y2, z1*x2 - x1*z2, x1*y2 - y1*x1)

    def dotProd(self, other):
        x1, y1, z1 = self
        x2, y2, z2 = other
        return x1*x2 + y1*y2 + z1*z2

    def cosAngleWith(self, other):
        return self.dotProd(other) / (self.norm()*other.norm())

    def angleWith(self, other):
        return acos(self.cosAngleWith(other))

    def arr3(self, *args, **keys):
        return array(self, *args, **keys)

    def alignWith(self, avec):
        a3 = self.arr3(double)
        b3 = avec.arr3(double)
        x, y, z = self.aligningMatrixArr3(a3, b3).dot(a3)
        return Vec3(x, y, z)

    def alignWithArr3(self, b3: ndarray):
        a3 = self.arr3(double)
        return self.aligningMatrixArr3(a3, b3).dot(a3)

    def aligningMatrixArr3(self, fi: ndarray, ti: ndarray, invM=InvM0):
        #f = fi / npy.linalg.norm(fi)
        #t = ti / npy.linalg.norm(ti)
        f = fi / norm(fi)
        t = ti / norm(ti)
        c = dot(f, t)
        #c = npy.dot(f, t)
        if (1.0 - c) < 2.0 * TINY:
            c = 1.0 - 2.0 * TINY
            return array(UnitM)
            #return npy.array(UnitM)
        if (1.0 + c) < 2.0 * TINY:
            c = 2.0 * TINY - 1.0
            return array(invM)
            #return npy.array(invM)
        h = (1.0 - c) / (1.0 - c**2)
        v = cross(f, t)
        u = v / norm(v)
        #v = npy.cross(f, t)
        #u = v / npy.linalg.norm(v)
        vx, vy, vz = v
        rotM = [[c + h * vx ** 2, h * vx * vy - vz, h * vx * vz + vy],
                [h * vx * vy + vz, c + h * vy ** 2, h * vy * vz - vx],
                [h * vx * vz - vy, h * vy * vz + vx, c + h * vz ** 2]]
        return array(rotM)
        #return npy.array(rotM)

    def getMatrixAligningWith(self, ti, invM=InvM0):
        fi = self.arr3(double)
        ti = self.arr3(double)
        #f = fi / npy.linalg.norm(fi)
        #t = ti / npy.linalg.norm(ti)
        f = fi / norm(fi)
        t = ti / norm(ti)
        c = dot(f, t)
        #c = npy.dot(f, t)
        if (1.0 - c) < 2.0 * TINY:
            c = 1.0 - 2.0 * TINY
            return array(UnitM)
            #return npy.array(UnitM)
        if (1.0 + c) < 2.0 * TINY:
            c = 2.0 * TINY - 1.0
            return array(invM)
            #return npy.array(invM)
        h = (1.0 - c) / (1.0 - c**2)
        v = cross(f, t)
        u = v / norm(v)
        #v = npy.cross(f, t)
        #u = v / npy.linalg.norm(v)
        vx, vy, vz = v
        rotM = [[c + h * vx ** 2, h * vx * vy - vz, h * vx * vz + vy],
                [h * vx * vy + vz, c + h * vy ** 2, h * vy * vz - vx],
                [h * vx * vz - vy, h * vy * vz + vx, c + h * vz ** 2]]
        return array(rotM)
        #return npy.array(rotM)

class Point3(object):

    def __init__(self, arvec=None, be_verbose=False):
        self.rvec = None
        self.setRvec(arvec, be_verbose)

    def __del__(self):
        del self.rvec

    def __repr__(self):
        return '{self.__class__.__name__} => {self.rvec}'.format(self=self)

    def setRvec(self, arvec=None, be_verbose=False) -> None:
        if arvec is not None:
            if isinstance(arvec, Vec3):
                self.rvec = arvec.copy()
            elif isinstance(arvec,list) and len(arvec) == 3:
                self.rvec = Vec3(arvec[0],arvec[1],arvec[2])
            else:
                try:
                    iterator = iter(arvec)
                except TypeError:
                    print(f"{self.__class__.__name__}.setRvec(): Attempted to assign rvec='scalar' "
                          f"to point - skipped!")
                else:
                    print(f"{self.__class__.__name__}.setRvec(): Attempted to assign rvec/=[]*{len(arvec)} "
                          f"to point - use list [float, float, float] or Vec3(float, float, float)")
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvec(): Attempted to assign rvec=None "
                  f"to point - skipped!")


class PointArr3(object):

    def __init__(self, arvec=None, be_verbose=False):
        self.avec = None
        self.setRvec(arvec, be_verbose)

    def __del__(self):
        del self.avec

    def __repr__(self):
        return '{self.__class__.__name__} => {self.avec}'.format(self=self)

    def setRvec(self, arvec=None, be_verbose=False) -> None:
        if arvec is not None:
            if isinstance(arvec,ndarray) and len(arvec) == 3:
                self.avec = arvec.copy()
            elif isinstance(arvec,list) and len(arvec) == 3:
                self.avec = array(arvec)
            else:
                try:
                    iterator = iter(arvec)
                except TypeError:
                    print(f"{self.__class__.__name__}.setRvec(): Attempted to assign Rvec='scalar' "
                          f"to point - skipped!")
                else:
                    print(f"{self.__class__.__name__}.setRvec(): Attempted to assign Rvec/=[]*{len(arvec)} "
                          f"to point - use list [float, float, float] or numpy.array([float, float, float])")
        elif be_verbose:
            print(f"{self.__class__.__name__}.setRvec(): Attempted to assign Rvec=None "
                  f"to point - skipped!")
