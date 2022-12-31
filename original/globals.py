"""
.. module:: globals
   :platform: Linux - tested, Windows - not tested
   :synopsis: global helper variables and such, not suited for abstraction into any class (yet?)

.. moduleauthor:: Dr Andrey Brukhno <andrey.brukhno[@]stfc.ac.uk>

"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2022     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

##from __future__ import absolute_import
__author__ = "Andrey Brukhno"
__version__ = "0.1.2 (Alpha)"

# system modules (for parsing arguments, options, handling IO/errors)
import os, sys, getopt

# import math
# import matplotlib.pyplot as plt

# import array as arr
import numpy as npy
from numpy import sin, cos, double, random

from original.help import HUGE, TINY, DMIN, BUFF, \
                          UnitM, InvM0, InvM1, InvM2, mnmol, mnatm, molnm, \
                          beauty, help

global Pi; Pi = npy.pi
global TwoPi; TwoPi = 2.0 * Pi

random.seed(127)
# random.seed()
