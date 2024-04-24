"""
.. module:: globals
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: global helper variables and such, not suited for abstraction into any class (yet?)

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

# system modules (for parsing arguments, options, handling IO/errors)
import os, sys, getopt

# import math
# import matplotlib.pyplot as plt

# import array as arr
import numpy as npy
from numpy import sin, cos, double, random

#global DMIN; DMIN = 0.5  # nm - rescale for Angstroems!
#global BUFF; BUFF = 2.0  # nm - rescale for Angstroems!

global HUGE; HUGE = 1.0e100
global TINY; TINY = 1.0e-12

global Pi; Pi = npy.pi
global TwoPi;   TwoPi = 2.0 * Pi
global PiOver2; PiOver2 = Pi / 2.0
global Rad2Degs; Rad2Degs = 180.0/Pi
global Degs2Rad; Degs2Rad = Pi/180.0

global UnitM; UnitM = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
global InvM0; InvM0 = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]
global InvM1; InvM1 = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]]
global InvM2; InvM2 = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 0.0]]

#global mnmol; mnmol = []
#global mnatm; mnatm = []
#global molnm; molnm = []

random.seed(127)
# random.seed()
