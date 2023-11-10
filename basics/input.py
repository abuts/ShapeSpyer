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
# TODO: insightful, especially lengthy, comments must be prefixed by developer's initials as follows:
# AB: This is an insightful comment describing a crucial or difficult to follow piece of code

# system modules for parsing arguments & options
import os, sys, getopt, argparse, yaml
import importlib.util
#import yaml

from basics.help import *

global DMIN; # DMIN = 0.5  # nm - rescale for Angstroms!
global BUFF; # BUFF = 2.0  # nm - rescale for Angstroms!

class InputParser:

    def __init__(self):
        self._options = {'directory': {'input' : '.',
                                       'output': '.'
                                       },
                         'input': {'file': 'config_inp.gro',
                                   'base': None,  # 'config_inp',
                                   'ext' : None,  # '.gro'
                                   'box' : None   # 'config.box'
                                   },
                         'output': {'file': None,  # 'config_out.gro',
                                    'base': 'config_out',
                                    'ext' : '.gro'
                                    },
                         'shape': {'type'  : 'ring',
                                   'radius': 0.5*DMIN,
                                   'turns' : 1
                                   },
                         'molecule': {'resnm'  : 'ANY',
                                      'names'  : [],
                                      'indices': [],
                                      'fracs'  : [],
                                      'molid'  : -1,
                                      'npick'  : 1,
                                      'mring'  : 1
                                      #'smiles' : []
                                      },
                         'angle': {'alpha': 0.0,
                                   'theta': 0.0
                                   },
                         'other': {'minDist': DMIN,
                                   'slvBuff': BUFF,
                                   'mint'   : [],
                                   'mext'   : [],
                                   'nstep'  : 0,
                                   'nlatt'  : 1,
                                   'nlatx'  : 1,
                                   'nlaty'  : 1,
                                   'nlatz'  : 1
                                   },
                         'flags':{ 'rev': False,
                                   'pin': False,
                                   'fxz': False,
                                   'wav': False,
                                   'box': False,
                                   'smiles': False,
                                   'random': False  # True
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

    def getInpBox(self) -> (str):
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
        return self._options['output']['ext']

    def setOutExt(self, value: str) -> None:
        self._options['output']['ext'] = value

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
        return self._options['molecule']['npick']

    def setNumMols(self, value: int) -> None:
        self._options['molecule']['npick'] = value

    def getMolIDs(self) -> int:
        return self._options['molecule']['indices']

    def setMolIDs(self, value: int, index=None) -> None:
        if index is not None:
            self._options['molecule']['indices'][index] = value
        else:
            self._options['molecule']['indices'].append(value)

    def delMolIDs(self) -> None:
        self._options['molecule']['indices'].clear()

    def getMolID(self) -> int:
        return self._options['molecule']['molid']

    def setMolID(self, value: int) -> None:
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

    def getSolvBuff(self) -> float:
        return self._options['other']['slvBuff']

    def setSolvBuff(self, value: float) -> None:
        self._options['other']['slvBuff'] = value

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
        return self._options['molecule']['fracs']

    def setFracs(self, value: (list, int), index=None, append=True) -> None:
        if index is not None and append is True:
            self._options['molecule']['fracs'][index].append(value)
        elif index is not None and not append:
            self._options['molecule']['fracs'][index] = value
        else:
            self._options['molecule']['fracs'].append(value)

    def delFracs(self) -> None:
        self._options['molecule']['fracs'].clear()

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

    def getFlagRev(self) -> bool:
        return self._options['flags']['rev']

    def setFlagRev(self, value: bool) -> None:
        self._options['flags']['rev'] = value

    def getFlagPin(self) -> bool:
        return self._options['flags']['pin']

    def setFlagPin(self, value: bool) -> None:
        self._options['flags']['pin'] = value

    def getFlagFxz(self) -> bool:
        return self._options['flags']['fxz']

    def setFlagFxz(self, value: bool) -> None:
        self._options['flags']['fxz'] = value

    def getFlagWav(self) -> bool:
        return self._options['flags']['wav']

    def setFlagWav(self, value: bool) -> None:
        self._options['flags']['wav'] = value

    def getFlagBox(self) -> bool:
        return self._options['flags']['box']

    def setFlagBox(self, value: bool) -> None:
        self._options['flags']['box'] = value

    def getFlagSmiles(self) -> bool:
        return self._options['flags']['smiles']

    def setFlagSmiles(self, value: bool) -> None:
        self._options['flags']['smiles'] = value

    def getFlagRandom(self) -> bool:
        return self._options['flags']['random']

    def setFlagRandom(self, value: bool) -> None:
        self._options['flags']['random'] = value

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
                if self._options[categ][opt] is not None and isinstance(self._options[categ][opt], list):
                    if isinstance(val, list):  # and len(val) > 0:
                        for v in val:
                            self._options[categ][opt].append(v)
                    else:
                        self._options[categ][opt].append(val)
                else:
                    self._options[categ][opt] = val

        print(f"\n{self.__class__.__name__}.readYaml(1): options = {self._options}")

        #self._options['output']['base'] = self._options['output']['file'][:-4]
        #self._options['output']['ext'] = self._options['output']['file'][-4:]

        self._options['molecule']['npick'] = max(abs(int(self._options['molecule']['npick'])), 1)
        self._options['molecule']['mring'] = int(self._options['molecule']['mring'])

        if self._options['molecule']['names'] == ['***']:
            self._options['molecule']['resnm'] = 'ALL'
        if len(self._options['molecule']['fracs']) >= 1:
            self._options['molecule']['fracs'] = [float(i) for i in self._options['molecule']['fracs']]
            self._options['molecule']['fracs'] = [self._options['molecule']['fracs']]

        self._options['other']['nlatx'] = self._options['other']['nlatt']
        self._options['other']['nlaty'] = self._options['other']['nlatt']
        self._options['other']['nlatz'] = self._options['other']['nlatt']

        print(f"\n{self.__class__.__name__}.readYaml(2): options = {self._options}")

    # end of readYaml

    def parseCLI(self, argv):

        #global DMIN; DMIN = 0.5  # nm - rescale for Angstroems!
        #global BUFF; BUFF = 2.0  # nm - rescale for Angstroems!

        sname = os.path.basename(argv[0])

        #print(f"{self.__class__.__name__}.parseCLI(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
        #      f" TINY = {TINY}, HUGE = {HUGE}\n")
    
        hlp = help()
        tb  = beauty()
    
        if argv[1] in ('-g', '--gopt'):
            argv.pop(1)
            #print(f"{self.__class__.__name__}.parseCLI(): Using 'getopt' ...\n")
    
            if argv[1] in ('-h', '--help'):
                hlp.show(sname)
                print(f"End of help (nothing done)")
                sys.exit(0)
    
            try:
                opts, args = getopt.getopt(argv[1:], "d:b:i:o:x:s:p:n:m:r:t:c:w:",
                             ["rev", "pin", "fxz", "smiles", "dio=", "box=", "inp=", "out=", "xout=", "frc=", "waves=",
                              "shape=", "npick=", "nmols=", "molids=", "rnames=", "turns=", "alpha=", "theta=", "dmin=",
                              "cavr=", "sbuff=", "mint=", "mext=", "rmb=", "rme=", "nl=", "nx=", "ny=", "nz="])  #, "tstep=" - deprecated
            except getopt.GetoptError:
                print(f"{self.__class__.__name__}.parseCLI(): Too few options: " + argv + "\n")
                print(f"{self.__class__.__name__}.parseCLI(): Try: " + sname + " --help\n")
                sys.exit(1)
    
            for opt, arg in opts:
                if opt in ("-d", "--dio"):
                    dio = arg.split(',')
                    if len(dio) > 1:
                        if len(dio) > 2:
                            print(f"\n{self.__class__.__name__}.parseCLI(): More than two IO directory names given - only two are taken, the rest is ignored!\n")
                        self.setDirInp(str(dio[0].rstrip()))
                        self.setDirOut(str(dio[1].rstrip()))
                        print(f"{self.__class__.__name__}.parseCLI(): Got dir_inp = '{self.getDirInp()}' =?= dir_out = '{self.getDirOut()}'")
                    else:
                        self.setDirInp(str(arg.rstrip()))
                        self.setDirOut(self.getDirInp())
                        print(f"{self.__class__.__name__}.parseCLI(): Got dir_inp = '{self.getDirInp()}' =?= dir_out = '{self.getDirOut()}'")
                elif opt in ("-b", "--box"):
                    self.setFlagBox(True)
                    self.setInpBox(arg.rstrip())  #AB: TODO - reading the box/cell specs from a separate file?
                elif opt in ("-i", "--inp"):
                    self.setInpFile(arg.rstrip())
                elif opt in ("-o", "--out"):
                    self.setOutBase(arg.rstrip()) #OutBase + OutExt = OutFile
                elif opt in ("-x", "--xout"):
                    self.setOutExt(arg.rstrip())
                elif opt in ("-s", "--shape"):
                    self.setShapeType(arg.rstrip())
                elif opt in ("-p", "--npick"):
                    self.setNumMols(max(abs(int(arg)), 1))
                elif opt in ("-n", "--nmols"):
                    self.setMring(int(arg))
                elif opt in ("-m", "--molids"):
                    idsl = arg.split(',')
                    if len(idsl) > 1:
                        self.setMolID(max(abs(int(idsl[0])), 0))
                        for id in idsl:
                            self.setMolIDs((max(abs(int(id)), 0)))
                    else:
                        self.setMolID(max(abs(int(arg)), 0))
                elif opt in ("-r", "--rnames"):
                    names = arg.split(',')
                    if len(names) > 1:
                        self.setResnm(str(names[0].rstrip()))
                        for nm in names:
                            self.setMolNames((str(nm.rstrip())))
                    else:
                        self.setResnm(str(arg.rstrip()))
                        self.setMolNames(str(arg.rstrip()))
                    if self.getResnm() == '***': self.setResnm('ALL')
                elif opt in ("-c", "--cavr"):
                    self.setRadius(float(arg))
                elif opt in ("-t", "--turns"):
                    self.setTurns(int(arg))
    
                #AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
                #elif opt in ("--tstep"):
                #    shape = 'ring'
                #    nstep = int(arg)
                #    if abs(nstep) > 0: shape = 'band'
    
                elif opt in ("--alpha"):
                    self.setAlpha(float(arg))
                elif opt in ("--theta"):
                    self.setTheta(float(arg))
                elif opt in ("--dmin"):
                    self.setMinDist(float(arg))
                elif opt in ("--sbuff"):
                    self.setSbuff(float(arg))
                elif opt in ("--fxz"):
                    self.setFlagFxz(True)
                elif opt in ("--pin"):
                    self.setFlagPin(True)
                elif opt in ("--rev"):
                    self.setFlagRev(True)
                elif opt in ("--frc"):
                    self.setFlagRandom(True)
                    frclist = arg.strip().replace('[','').replace(']','').split(',')
                    self.setFracs([])
                    for frcl in frclist:
                        self.setFracs(float(frcl), 0, append=True)
    
                elif opt in ("--mint"):
                    nums = arg.split(',')
                    for num in nums:
                        self.setMint((max(abs(int(num)), 0)))
                elif opt in ("--mext"):
                    nums = arg.split(',')
                    for num in nums:
                        self.setMext((max(abs(int(num)), 0)))
                elif opt in ("--nl"):
                    self.setNlatt(abs(int(arg)))
                    self.setNlatx(self.getNlatt())
                    self.setNlaty(self.getNlatt())
                    self.setNlatz(self.getNlatt())
                elif opt in ("--nx"):
                    self.setNlatx(abs(int(arg)))
                elif opt in ("--ny"):
                    self.setNlaty(abs(int(arg)))
                elif opt in ("--nz"):
                    self.setNlatz(abs(int(arg)))
                else:
                    print(f"{self.__class__.__name__}.parseCLI(): Unrecognised option(s): " + arg + "\n")
                    print(f"{self.__class__.__name__}.parseCLI(): Try: " + sname + " --help\n")
                    sys.exit(1)

            #self.setOutFile(str(self.getOutBase() + self.getOutExt()))

            # TODO: do it poprerly?..
            # AB: have to reassign the global based on the user input
            DMIN = self.getMinDist()

            # if self.getRadius() < DMIN:
            #     print(f"{self.__class__.__name__}.parseCLI(): Input cavity radius < " + str(DMIN) + " nm - reset!\n")
            #     self.setRadius(DMIN)
            #
            # print(f"{self.__class__.__name__}.parseCLI(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
            #       f" TINY = {TINY}, HUGE = {HUGE}\n")
    
        elif argv[1] in ('-y', '--yaml'):
    
            # AB: making sure the PyYaml module is found and loading correctly!
            pyyaml = 'yaml'
            if pyyaml in sys.modules:
                print(f"{self.__class__.__name__}.parseCLI(): {pyyaml!r} found in sys.modules - proceeding ...")
            elif (spec := importlib.util.find_spec(pyyaml)) is not None:
                # here we do the actual 'import module'
                # module = importlib.util.module_from_spec(spec)
                # sys.modules[pyyaml] = module
                # spec.loader.exec_module(module)
                yaml = importlib.util.module_from_spec(spec)
                sys.modules[pyyaml] = yaml
                spec.loader.exec_module(yaml)
                print(f"{self.__class__.__name__}.parseCLI(): {pyyaml!r} has been successfully imported - proceeding ...")
            else:
                print(f"{self.__class__.__name__}.parseCLI(): {pyyaml!r} module was not found! - FULL STOP!!!")
                print(f"{self.__class__.__name__}.parseCLI(): Please use command line options instead!..")
                sys.exit(0)
    
            # MD: Check for flag, and if the third argument is 'yaml' (i.e. follows by file name), read it
            if ('.yaml') or ('.yml') in argv[2]:
                self.readYaml(argv[2])

            if self.getMolIDs() == 1:
                self.setMolIDs([1])

            # TODO: do it poprerly?..
            # AB: have to reassign the global based on the user input
            DMIN = self.getMinDist()

            # if self.getRadius() < DMIN:
            #     self.setRadius(DMIN)
            #     print(f"{self.__class__.__name__}.parseCLI(): Input cavity radius < " + str(DMIN) + " nm - reset!\n")
            #
            # print(f"{self.__class__.__name__}.parseCLI(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
            #           f" TINY = {TINY}, HUGE = {HUGE}\n")
    
        else:
            #argv.pop(1)
            #print(f"{self.__class__.__name__}.parseCLI(): Using 'argparser' ...\n")
    
            if argv[1] in ('-h','--help'):
                hlp.header()
            parser = argparse.ArgumentParser(prog=sname,
                                             usage=tb.BOLD + sname + " -i <INP> -o <OUT> -s <SHAPE> [options]" + tb.END,
                                             description=None,
                                             epilog="End of help (nothing done)")
    
            # IO
            parser.add_argument('-g','--gopt', action="store_false", required=False,
                                help=hlp.GETOPT) #"switch to use 'getopt' for parsing the sname arguments")
            # verbosity
            parser.add_argument("-v","--verbose", action="store_true", required=False,
                                help=hlp.VERBOSE) #"verbosity switch [OFF]") # a switch
    
            parser.add_argument('-d','--dio', default='.', required=False, metavar='IODIR',
                                help=hlp.DIRIO) #"directory(ies) for input/output files {'.'*}")
            parser.add_argument('-b','--box', default='shape.box', required=False, metavar='IBOX',
                                help=hlp.BOXINP) #"input file specifying box dimensions (3 values) or cell matrix (9 values) "
                                     #"{shape.box*/<name>.box}")
            parser.add_argument('-i','--inp', default='config_inp.gro', required=True, metavar='IFILE',
                                help=hlp.FINAME) ##"input configuration file containing molecule(s) coordinates "
                                     #"{config_inp.gro*/<name>.gro/<name>.xyz}")
            parser.add_argument('-o', '--out', default='config_out', required=True, metavar='ONAME',
                                help=hlp.FONAME) #"'base_name' of the output configuration file without extension {config_out*}")
            parser.add_argument('-x', '--xout', default='.gro', required=False, metavar='OEXT',
                                help=hlp.FOEXT) #"output file extension {.gro*/.xyz/.pdb?}")
            # parameters
            #shapes = ['ring', 'rod', 'band', 'ball', 'ves', 'balp', 'vesp', 'mix', 'lat', 'lat2', 'lat3']
            parser.add_argument('-s', '--shape', default='ring', required=True,
                                help=hlp.SHAPE) #"shape of the output structure to create {ring*/rod/band/ball/ves/balp/vesp/mix/lat/lat2/lat3}")
            parser.add_argument("-p", "--npick", type=int, default=1,
                                help=hlp.NPICK) #"number of molecules (residues) to pick up from input")
            parser.add_argument("-m", "--molids", default='-1',
                                help=hlp.MOLIDS) #"list of molecule indices to pick up from input {1*/2,5/etc}")
            parser.add_argument('-r', '--rnames', default='ANY', required=False,
                                help=hlp.RNAMES) #"list of molecule names to pick up from input {ALL/ANY/SDS,CTAB/etc}")
            parser.add_argument("-n", "--nmols", type=int, default=1,
                                help=hlp.NMOLS) #"number of molecules in the largest ring within the output structure (>9)")
            parser.add_argument("-c", "--cavr", type=float, default=0.0,
                                help=hlp.CAVR) #"radius of internal cavity {1.0*}")
            parser.add_argument("-t", "--turns", type=int, default=1,
                                help=hlp.TURNS) #"number of full 'turns' in a 'rod', i.e. stack of rings {1*}")
    
            #AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
            #parser.add_argument("--tstep", type=int, default=1,
            #                    help=hlp.TSTEP) #"number of 'steps' (open rings) per 'turn' in a 'rod' or a pitched 'band' {1*}")
    
            parser.add_argument("--alpha", type=float, default=0.0,
                                help=hlp.ALPHA) #"initial azimuth for each molecule in degrees {0.0*}")
            parser.add_argument("--theta", type=float, default=0.0,
                                help=hlp.THETA) #"initial altitude for each molecule in degrees {0.0*}")
            parser.add_argument("--sbuff", type=float, default=2.0,
                                help=hlp.SBUFF) #
            parser.add_argument("--dmin", type=float, default=0.5,
                                help=hlp.DMIN) #
            parser.add_argument("--frc", default=[], required=False, #type=list,
                                help=hlp.FRC)
            parser.add_argument("--mint", default='', required=False, #type=list,
                                help=hlp.MINT) #
            parser.add_argument("--mext", default='', required=False, #type=list,
                                help=hlp.MEXT) #
            parser.add_argument("--nl", type=int, default=1,
                                help=hlp.NL) #
            parser.add_argument("--nx", type=int, default=1,
                                help=hlp.NX) #
            parser.add_argument("--ny", type=int, default=1,
                                help=hlp.NY) #
            parser.add_argument("--nz", type=int, default=1,
                                help=hlp.NZ) #
    
            # switches
            parser.add_argument("--rev", action="store_true", required=False,
                                help=hlp.REVERSE) #"use reverse atom indexing, i.e. opposite to the input indexing [OFF]") # a switch!
            parser.add_argument("--pin", action="store_true", required=False,
                                help=hlp.PINNED) #"create a 'pinned-through' vesicle, i.e. with holes on its six sides [OFF]") # a switch!
            parser.add_argument("--fxz", action="store_true", required=False,
                                help=hlp.FLATTEN) #"use 'XZ-flattened' initial molecule orientation to minimise its 'spread' along Y axis "
                                     #"before its further reorientation and adding to a 'ring' formation around Z axis [OFF]") # a switch!
    
            args = parser.parse_args()
            print(args)
    
            if args.dio :
                dio = args.dio.split(',')
                if len(dio) > 1:
                    if len(dio) > 2:
                        print(f"\n{self.__class__.__name__}.parseCLI(): More than two IO directory names given - only two are taken, the rest is ignored!\n")
                    self.setDirInp(str(dio[0].rstrip()))
                    self.setDirOut(str(dio[1].rstrip()))
                    print(f"{self.__class__.__name__}.parseCLI(): Got dir_inp = '{self.getDirInp()}' =?= dir_out = '{self.getDirOut()}'")
                else:
                    self.setDirInp(str(args.dio.rstrip()))
                    self.setDirOut(self.getDirInp())
                print(f"{self.__class__.__name__}.parseCLI(): Got dir_inp = '{self.getDirInp()}' = dir_out = '{self.getDirOut()}'")
    
            if args.box :
                self.setFlagBox(True)
                self.setInpBox(args.box.rstrip()) #AB: TODO - reading the box/cell specs from a separate file?
    
            if args.inp :
                self.setInpFile(args.inp)
    
            if args.out :
                self.setOutBase(args.out.rstrip())
    
            if args.xout :
                self.setOutExt(args.xout.rstrip())
    
            if args.shape :
                self.setShapeType(args.shape.rstrip())
    
            if args.npick :
                self.setNumMols(max(abs(int(args.npick)), 1))
    
            if args.nmols :
                self.setMring(int(args.nmols))

            if args.molids :
                self.delMolIDs()
                idsl = args.molids.split(',')
                if len(idsl)>1:
                    self.setMolID(max(abs(int(idsl[0])), 0))
                    for idm in idsl:
                        self.setMolIDs((max(abs(int(idm)), 0)))
                else:
                    self.setMolID(max(abs(int(idsl[0])), 0))
    
            if args.rnames :
                names = args.rnames.split(',')
                if len(names)>1:
                    self.setResnm(str(names[0].rstrip()))
                    for nm in names:
                        self.setMolNames((str(nm.rstrip())))
                else:
                    self.setResnm(str(args.rnames.rstrip()))
                    self.setMolNames(str(args.rnames.rstrip()))
                if self.getResnm() == '***': self.setResnm('ALL')

            if args.cavr :
                self.setRadius(float(args.cavr))

            if args.turns :
                # shape = 'ring'
                self.setTurns(args.turns)

            # TODO: do it poprerly?..
            # AB: have to reassign the global based on the user input
            if args.dmin :
                self.setMinDist(float(args.dmin))
                DMIN = self.getMinDist()

            # if self.getRadius() < DMIN:
            #     print(f"{self.__class__.__name__}.parseCLI(): Input cavity radius < " + str(DMIN) + " nm - reset!\n")
            #     self.setRadius(DMIN)
            #
            # print(f"{self.__class__.__name__}.parseCLI(): Check globals:\n DMIN = {DMIN}, BUFF = {BUFF},\n Pi = {Pi}, 2*pi = {TwoPi}\n"
            #       f" TINY = {TINY}, HUGE = {HUGE}\n")

            # AB: deprecated - pitched 'band' = rod with a spiral pitch between turns
            #if args.tstep :  # elif opt in ("--tstep"):
            #    #shape = 'ring'
            #    nstep = int(args.tstep)
            #    if abs(nstep) > 0: shape = 'band'
    
            if args.alpha :
                self.setAlpha(float(args.alpha))
    
            if args.theta :
                self.setTheta(float(args.theta))
    
            if args.sbuff :
                self.setSbuff(float(args.sbuff))
    
            if args.fxz :
                self.setFlagFxz(True)
    
            if args.pin :
                self.setFlagPin(True)
    
            if args.rev :
                self.setFlagRev(True)
    
            if args.frc :
                self.setFlagRandom(True)
                frclist = args.frc.strip().replace('[','').replace(']','').split(',')
                self.setFracs([])
                for frcl in frclist:
                    self.setFracs(float(frcl), 0, append=True)
    
            if args.mint :
                nums = args.mint.split(',')
                if len(nums)>1:
                    for num in nums:
                        self.setMint((max(abs(int(num)), 0)))
                else:
                    self.setMint((max(abs(int(args.mint)), 0)))
    
            if args.mext :
                nums = args.mext.split(',')
                if len(nums)>1:
                    for num in nums:
                        self.setMext((max(abs(int(num)), 0)))
                else:
                    self.setMext((max(abs(int(args.mext)), 0)))
    
            if args.nl :
                self.setNlatt(abs(args.nl)) #abs(int(args.nl))
                self.setNlatx(self.getNlatt())
                self.setNlaty(self.getNlatt())
                self.setNlatz(self.getNlatt())
    
            if args.nx :
                if self.getNlatt() > 1:
                    self.setNlatx(self.getNlatt())
                else:
                    self.setNlatx(abs(args.nx)) #abs(int(args.nx))
            if args.ny :
                if self.getNlatt() > 1:
                    self.setNlatx(self.getNlatt())
                else:
                    self.setNlaty(abs(args.ny)) #abs(int(args.ny))
            if args.nz :
                if self.getNlatt() > 1:
                    self.setNlatx(self.getNlatt())
                else:
                    self.setNlatz(abs(args.nz)) #abs(int(args.nz))
    
            if args.verbose :
                print(f"{self.__class__.__name__}.parseCLI(): Verbose mode is ON")
            else:
                print(f"{self.__class__.__name__}.parseCLI(): Verbose mode is OFF")
    
        # ARGUMENTS & HELP - END

    # end of parseCLI

# end of InputParser