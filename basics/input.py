"""
.. module:: input
   :platform: Linux - tested, Windows (WSL Ubuntu) - tested
   :synopsis: abstraction class for reading in input options and arguments in YAML format (for shape.py)

.. moduleauthor:: MSc Mariam Demir <mariam.demir[@]stfc.ac.uk>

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
#  Contrib: MSc Mariam Demir (c) October 2023    #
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

import yaml

global DMIN; DMIN = 0.5  # nm - rescale for Angstroms!
global BUFF; BUFF = 2.0  # nm - rescale for Angstroms!

class InputParser:

    def __init__(self):
        self._options = {'directory': {'input': '.',
                                       'output': '.'
                                       },
                         'input': {'file': 'config_inp.gro',
                                   'base': 'config_inp',
                                   'ext': None,
                                   'box': 'config.box'
                                   },
                         'output': {'file': 'config_out.gro',
                                    'base': 'config_out',
                                    'ext': None
                                    },
                         'shape': {'type': 'ring',
                                   'radius': 0.5*DMIN,
                                   'turns': 1
                                   },
                         'molecule': {'number': 1, # 'npick': 1,  # in former implementation
                                      'resnm': 'ANY',
                                      'names': [],
                                      'indices': [],
                                      'molid': -1,
                                      'mring': 1
                                      },
                         'angle': {'alpha': 0.0,
                                   'theta': 0.0
                                   },
                         'other': {'minDist': DMIN,
                                   'sbuff': BUFF,
                                   'mint':  [],
                                   'mext':  [],
                                   'fracs': [],
                                   'nstep': 0,
                                   'nlatt': 1,
                                   'nlatx': 1,
                                   'nlaty': 1,
                                   'nlatz': 1
                                   },
                         'flags':{ 'rev': False,
                                   'pin': False,
                                   'fxz': False,
                                   'wav': False,
                                   'box': False,
                                   'random': False
                                   }
                         }

    def getOptions(self) -> dict:
        return self._options

    def getDirInp(self) -> str:
        return self._options['directory']['input']

    def setDirInp(self, value: str) -> None:
        self._options['directory']['input'] = value

    def getDirOut(self) -> str:
        return self._options['directory']['output']

    def setDirOut(self, value: str) -> None:
        self._options['directory']['output'] = value

    def getInpFile(self) -> str:
        return self._options['input']['file']

    def setInpFile(self, value: str) -> None:
        self._options['input']['file'] = value

    def getInpBase(self) -> str:
        return self._options['input']['base']

    def setInpBase(self, value: str) -> None:
        self._options['input']['base'] = value

    def getInpExt(self) -> str:
        return self._options['input']['ext']

    def setInpExt(self, value: str) -> None:
        self._options['input']['ext'] = value

    def getInpBox(self) -> (str, bool):
        return self._options['input']['box']

    def setInpBox(self, value: str) -> None:
        self._options['input']['box'] = value

    def getOutFile(self) -> str:
        return self._options['output']['file']

    def setOutFile(self, value: str) -> None:
        self._options['output']['file'] = value

    def getOutBase(self) -> str:
        return self._options['output']['base']

    def setOutBase(self, value: str) -> None:
        self._options['output']['base'] = value

    def getOutExt(self) -> str:
        return self._options['output']['extension']

    def setOutExt(self, value: str) -> None:
        self._options['output']['extension'] = value

    def getShapeType(self) -> str:
        return self._options['shape']['type']

    def setShapeType(self, value: str) -> None:
        self._options['shape']['type'] = value

    def getRadius(self) -> float:
        return self._options['shape']['radius']

    def setRadius(self, value: float) -> None:
        self._options['shape']['radius'] = value

    def getTurns(self) -> int:
        return self._options['shape']['turns']

    def setTurns(self, value: int) -> None:
        self._options['shape']['turns'] = value

    def getNumMols(self) -> int:
        return self._options['molecule']['number']

    def setNumMols(self, value: int) -> None:
        self._options['molecule']['number'] = value

    def getMolInd(self) -> int:
        return self._options['molecule']['indices']

    def setMolInd(self, value: int, index=None) -> None:
        if index is not None:
            self._options['molecule']['indices'][index] = value
        else:
            self._options['molecule']['indices'].append(value)

    def delMolInd(self) -> None:
        self._options['molecule']['indices'].clear()

    def getMolid(self) -> int:
        return self._options['molecule']['molid']

    def setMolid(self, value: int) -> None:
        self._options['molecule']['molid'] = value

    def getMolNames(self) -> (list, str):
        return self._options['molecule']['names']

    def setMolNames(self, value: (list, str), index=None) -> None:
        if index is not None:
            self._options['molecule']['names'][index] = value
        else:
            self._options['molecule']['names'].append(value)

    def delMolNames(self) -> None:
        self._options['molecule']['names'].clear()

    def getResnm(self) -> str:
        return self._options['molecule']['resnm']

    def setResnm(self, value: str) -> None:
        self._options['molecule']['resnm'] = value

    def getMring(self) -> int:
        return self._options['molecule']['mring']

    def setMring(self, value: int) -> None:
        self._options['molecule']['mring'] = value

    def getAlpha(self) -> float:
        return self._options['angle']['alpha']

    def setAlpha(self, value: float) -> None:
        self._options['angle']['alpha'] = value

    def getTheta(self) -> float:
        return self._options['angle']['theta']

    def setTheta(self, value: float) -> None:
        self._options['angle']['theta'] = value

    def getSbuff(self) -> float:
        return self._options['other']['sbuff']

    def setSbuff(self, value: float) -> None:
        self._options['other']['sbuff'] = value

    def getMinDist(self) -> float:
        return self._options['other']['minDist']

    def setMinDist(self, value: float) -> None:
        self._options['other']['minDist'] = value

    def getMint(self) -> list:
        return self._options['other']['mint']

    def setMint(self, value: (list, int), index=None) -> None:
        if index is not None:
            self._options['other']['mint'][index] = value
        else:
            self._options['other']['mint'].append(value)

    def delMint(self) -> None:
        self._options['other']['mint'].clear()

    def getMext(self) -> list:
        return self._options['other']['mext']

    def setMext(self, value: (list, int), index=None) -> None:
        if index is not None:
            self._options['other']['mint'][index] = value
        else:
            self._options['other']['mext'].append(value)

    def delMext(self) -> None:
        self._options['other']['mext'].clear()

    def getFracs(self) -> list:
        return self._options['other']['fracs']

    def setFracs(self, value: (list, int), index=None, append=True) -> None:
        if index is not None and append is True:
            self._options['other']['fracs'][index].append(value)
        elif index is not None and not append:
            self._options['other']['fracs'][index] = value
        else:
            self._options['other']['fracs'].append(value)

    def delFracs(self) -> None:
        self._options['other']['fracs'].clear()

    def getNstep(self) -> int:
        return self._options['other']['nstep']

    def setNstep(self, value: int) -> None:
        self._options['other']['nstep'] = value

    def getNlatt(self) -> int:
        return self._options['other']['nlatt']

    def setNlatt(self, value: int) -> None:
        self._options['other']['nlatt'] = value

    def getNlatx(self) -> int:
        return self._options['other']['nlatx']

    def setNlatx(self, value: int) -> None:
        self._options['other']['nlatx'] = value

    def getNlaty(self) -> int:
        return self._options['other']['nlaty']

    def setNlaty(self, value: int) -> None:
        self._options['other']['nlaty'] = value

    def getNlatz(self):
        return self._options['other']['nlatz']

    def setNlatz(self, value: int) -> None:
        self._options['other']['nlatz'] = value

    def getRev(self) -> int:
        return self._options['other']['rev']

    def setRev(self, value: bool) -> None:
        self._options['other']['rev'] = value

    def getPin(self) -> bool:
        return self._options['other']['pin']

    def setPin(self, value: bool) -> None:
        self._options['other']['pin'] = value

    def getFxz(self) -> bool:
        return self._options['other']['fxz']

    def setFxz(self, value: bool) -> None:
        self._options['other']['fxz'] = value

    def getWav(self) -> bool:
        return self._options['other']['wav']

    def setWav(self, value: bool) -> None:
        self._options['other']['wav'] = value

    def getBox(self) -> str:
        return self._options['other']['box']

    def setBox(self, value: str) -> None:
        self._options['other']['box'] = value

    def getRandom(self) -> bool:
        return self._options['other']['random']

    def setRandom(self, value: bool) -> None:
        self._options['other']['random'] = value

    def readYaml(self, yamlFile):
        with open(yamlFile, 'r') as file:
            argd = yaml.safe_load(file)
            if len(argd['directory']) == 1:
                argd['directory']['output'] = argd['directory']['input']

        print(f"\n{self.__class__.__name__}.readYaml(0): argd = {argd}")

        # reads input from yaml file
        # goes through each key and updates the dictionary attribute to these new values, using setattr
        for categ, opt in argd.items():
            for opt, val in argd[categ].items():
                if isinstance(self._options[categ][opt], list):
                    if isinstance(val, list):  # and len(val) > 0:
                        for v in val:
                            self._options[categ][opt].append(v)
                    else:
                        self._options[categ][opt].append(val)
                else:
                    self._options[categ][opt] = val

        print(f"\n{self.__class__.__name__}.readYaml(1): options = {self._options}")

        self._options['molecule']['number'] = max(abs(int(self._options['molecule']['number'])), 1)
        self._options['molecule']['mring'] = int(self._options['molecule']['mring'])
        self._options['output']['base'] = self._options['output']['file'][:-4]
        self._options['output']['extension'] = self._options['output']['file'][-4:]

        self._options['other']['nlatx'] = self._options['other']['nlatt']
        self._options['other']['nlaty'] = self._options['other']['nlatt']
        self._options['other']['nlatz'] = self._options['other']['nlatt']

        if self._options['molecule']['names'] == ['***']:
            self._options['molecule']['resnm'] = 'ALL'
        if len(self._options['other']['fracs']) >= 1:
            self._options['other']['fracs'] = [float(i) for i in self._options['other']['fracs']]
            self._options['other']['fracs'] = [self._options['other']['fracs']]

        print(f"\n{self.__class__.__name__}.readYaml(2): options = {self._options}")
