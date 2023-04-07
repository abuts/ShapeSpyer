#!/usr/bin/env python3

#################################################
#                                               #
#  Shapespyer - soft matter structure generator #
#                                               #
#  Author: Andrey Brukhno (c) 2020 - 2023       #
#          Daresbury Laboratory, SCD, STFC/UKRI #
#                                               #
#################################################

# system modules (for parsing arguments, options, handling I/O files etc)
import os, sys, getopt, glob

#import typing
#from typing import IO

import struct
import array as arr
import numpy as npy
from numpy import exp, log, sin, cos, random

#import math
#import matplotlib.pyplot as plt

print("\n##################################################")
print("#                                                #")
print("#  Author: Andrey Brukhno (c) 2020-23            #")
print("#          Daresbury Laboratory, SCD, STFC/UKRI  #")
print("#                                                #")
print("##################################################\n")

Pi   = npy.pi
TwoPi= 2.0*Pi

TINY = 1.0e-8
DMIN = 0.4 # nm - rescale for Angstroems!
BUFF = 1.2 # nm - rescale for Angstroems!

sname = sys.argv[0]
nargs = len(sys.argv)-1

if nargs < 1:
   print(sys.argv[0]+": at least one argument is expected - full stop!\n")
   sys.exit(1)


def write_mol_gro(fname: str, remark, atms, axyz, box=None, resname='MOL', resid=1, start=0, ntot=0) :

   ierr   = 0
   nlines = 0
   natms  = 0

   # empty title => append another molecule, otherwise new file
   is_new= True
   wmode = 'w'
   if not remark :
      is_new= False
      wmode = 'a'

   try :
      with open(fname, wmode, encoding = 'utf-8') as fout :

         if is_new :
           if ntot==0 : ntot = len(atms)
           print("Writing molecule "+str(resid)+resname+" into GRO file '"+fname+"' ...")
           fout.write(remark+"\n")
           fout.write(str(ntot)+"\n")
           nlines += 2
         else :
           print("Appending molecule "+str(resid)+resname+" to GRO file '"+fname+"' ...")

         for i in range(len(atms)) :
            line = '{:>5}{:<5}{:>5}{:>5}'.format(resid,resname,atms[i],i+start+1)+ \
                   ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[i]))
            fout.write(line+"\n")
            nlines += 1
            natms  += 1

         if box : fout.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*box)+"\n")

         #print('{:>5}{:<5}{:>5}{:>5}'.format(resid,resname,atms[i],i+1)+ \
         # ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[i])))

   except (IOError, ValueError, EOFError) as err:
      print("Oops! Could not open or write file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   except: 
      ierr = 2
      print("Oops! Unknown error while writing file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   finally:
      if ierr == 0 :
         print("File '"+fname+"' successfully written: nlines = "+str(nlines)+ \
               " & natms = "+str(natms)+" / "+str(natms+start)+"\n")

   return (ierr==0)

# end of write_mol_gro()


def read_mol_gro0(fname: str, rems, atms, axyz, box, solvname='SOL', molatms=3, radii=[]) : #, rout=1.0) :

   rint =-1.e-12
   rout = 1.0
   if len(radii) > 0 :
      rout = radii[0]
      if len(radii) > 1 :
         rint = radii[1]
   ierr   = 0
   nlines = 0
   nrems  = 1
   matms  = 0
   natms  = 0
   resix0 = 0
   catm   = []
   cxyz   = []
   ratms  = npy.array([0.0, 0.0, 0.0])

   natmb  = 0
   batm   = []
   bxyz   = []
   ratmb  = npy.array([0.0, 0.0, 0.0])

   hbox = npy.array([0.0,0.0,0.0])
   is_boxin = len(box) > 0
   if is_boxin :
      hbox = npy.array(box)*0.5

   try :
     with open(fname, mode='r', encoding = 'utf-8') as finp :

        print("Reading GRO file '"+fname+"' ...")
        print(f"Extracting solvent '{solvname}' molecules of {molatms} atoms "
              f"within a spherical slice, R = [{rint}, {rout}] ...\n")

        line = finp.readline().lstrip().rstrip()
        print("Title: '"+line+"'\n")
        rems.append(line)

        line = finp.readline().lstrip().rstrip()
        nlines += 2

        # the first line contains number of atoms
        # and possibly number of remarks (by my own convention)
        control = line.split()
        matms   = int(control[0])

        # arrange for abnormal EOF handling
        if nlines == nrems+1 :

           for i in range(matms) :
              # do not lstrip here - relaying on field widths in GRO files!
              line = finp.readline().rstrip()
              if not line :
                 break
              nlines += 1

              resix = int(line[0:5].lstrip().rstrip())
              resnm = line[5:10].lstrip().rstrip()

              if resnm == solvname :
                if resix != resix0 :
                   resix0 = resix
                   natmol = 0
                   catm   = []
                   cxyz   = []
                   ratms  = npy.array([0.0, 0.0, 0.0])

                latm = line[20:].split()
                apos = npy.array([float(latm[0]),float(latm[1]),float(latm[2])])
                cxyz.append(apos)
                catm.append(line[10:15].lstrip().rstrip())

                ratms += apos-hbox
                natmol += 1

                if natmol == molatms :
                   rmol = npy.linalg.norm(ratms/float(natmol))
                   if rint <= rmol <= rout :
                      for j in range(molatms) :
                        natms += 1
                        atms.append(catm[j])
                        axyz.append(list(cxyz[j]))

              else :
                latm = line[20:].split()
                apos = npy.array([float(latm[0]),float(latm[1]),float(latm[2])])
                bxyz.append(apos-hbox)
                batm.append(line[10:15].lstrip().rstrip())

                ratmb += apos-hbox
                natmb += 1

           if not is_boxin :
              line = finp.readline().rstrip()
              lbox = line.split()
              box.append(float(lbox[0]))
              box.append(float(lbox[1]))
              box.append(float(lbox[2]))

           # arrange for abnormal EOF handling
           if nlines != nrems+matms+1 :
              ierr = 1
              print("Oops! Unexpected EOF or format in '"+fname+"' (line "+ \
                    str(nlines+1)+") - FULL STOP!!!\n")
              sys.exit(4)

        else : # nlines != nrems+1
           ierr = 1
           print("Oops! Unexpected EOF or empty line in '"+fname+"' (line "+ \
                 str(nlines+1)+") - FULL STOP!!!\n")
           sys.exit(4)

   except (IOError, ValueError, EOFError) as err :
      print("Oops! Could not open or read file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   except :
      ierr = 2
      print("Oops! Unknown error while reading file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   finally :
      if ierr == 0 :
         print("File '"+fname+"' successfully read: nlines = "+str(nlines)+ \
               "; natms = "+str(natms)+" / "+str(molatms)+" = nmols = "+str(natms/molatms)+ \
               "; Rc(rest) = "+str(npy.linalg.norm(ratmb)/float(natmb))+ \
               " =?= "+str(npy.linalg.norm(sum(bxyz))/float(len(bxyz)))+"\n")

   return (ierr==0)

# end of read_mol_gro0()


def read_mol_gro(fname: str, rems, atms, axyz, atms1, axyz1, box, rnames=[], molatms=3, rlist=[]) :

   soluname = 'ANY'
   solvname = 'SOL'
   if len(rnames) > 0 :
      solvname = rnames[0]
      if len(rnames) == 3 :
         soluname = rnames[1]
      atmname = rnames[-1]
   rint =-1.e-12
   rout = 1.0
   dshl = 0.33
   if len(rlist) > 0 :
      rout = rlist[0]
      if len(rlist) > 1 :
         rint = rlist[1]
         if len(rlist) == 3 :
            dshl = rlist[2]
   ierr   = 0
   nlines = 0
   nrems  = 1
   matms  = 0
   natms  = 0
   resix0 = 0
   moln   = 0
   matm   = []
   catm   = []
   cxyz   = []
   ratms  = npy.array([0.0, 0.0, 0.0])

   natmb  = 0
   batm   = []
   bxyz   = []
   bpos   = []
   ratmb  = npy.array([0.0, 0.0, 0.0])

   hbox = npy.array([0.0,0.0,0.0])
   is_boxin = len(box) > 0
   if is_boxin :
      hbox = npy.array(box)*0.5

   try :
     with open(fname, mode='r', encoding = 'utf-8') as finp :

        print(f"Reading GRO file '{fname}' ...\n")
        print(f"Extracting solvent '{solvname}' molecules of {molatms} atoms "
              f"within a spherical slice, R = [{rint}, {rout}] ...\n")
        print(f"Also collecting a subset of those found within {dshl} nm "
              f"of '{atmname}' atoms on '{soluname}' solute...\n")

        line = finp.readline().lstrip().rstrip()
        #print("Title: '"+line+"'\n")
        rems.append(line)

        line = finp.readline().lstrip().rstrip()
        nlines += 2

        # the first line contains number of atoms 
        # and possibly number of remarks (by my own convention)
        control = line.split()
        matms   = int(control[0])

        # arrange for abnormal EOF handling
        if nlines == nrems+1 :

           for i in range(matms) :
              # do not lstrip here - relying on field widths in GRO files!
              line = finp.readline().rstrip() 
              if not line : # or len(line.split())!=4 :
                 break
              nlines += 1

              resix = int(line[0:5].lstrip().rstrip())
              resnm = line[5:10].lstrip().rstrip()

              if resnm == solvname :
                if resix != resix0 :
                   # if natms < 10: print("Read-in resix = " + str(resix) + ", resnm = " + resnm)
                   resix0 = resix
                   natmol = 0
                   catm   = []
                   cxyz   = []
                   ratms  = npy.array([0.0, 0.0, 0.0])

                latm = line[20:].split()
                apos = npy.array([float(latm[0]),float(latm[1]),float(latm[2])])
                cxyz.append(apos)
                catm.append(line[10:15].lstrip().rstrip())

                ratms  += apos-hbox
                natmol += 1

                if natmol == molatms :
                   rmol = npy.linalg.norm(ratms/float(natmol))
                   is_molin = False
                   if rint <= rmol <= rout :
                      for j in range(molatms) :
                        natms += 1
                        atms.append(catm[j])
                        axyz.append(list(cxyz[j]))
                        if len(rnames) > 1 :
                           for k in range(len(batm)) :
                              if batm[k][0] == atmname :  # rnames[-1] :
                                 if soluname == 'ANY' or batm[k][1] in rnames[1:-1] :
                                    if rint <= bpos[k] <= rout :
                                       datms = npy.linalg.norm(cxyz[j] - bxyz[k]- hbox)
                                       is_molin = is_molin or (datms <= dshl)
                      if is_molin :
                         moln = int((natms-1) / molatms)
                         if moln not in matm :
                            matm.append(moln)
                            molb = moln * molatms
                            mole = (moln + 1) * molatms
                            for j in range(molb, mole) :
                               atms1.append(atms[j])
                               axyz1.append(axyz[j])

              else :
                 #if natms < 10: print("Read-in resix = " + str(resix) + ", resnm = " + resnm)
                 latm = line[20:].split()
                 apos = npy.array([float(latm[0]),float(latm[1]),float(latm[2])]) - hbox
                 bxyz.append(apos)
                 bpos.append(npy.linalg.norm(apos))
                 aname = line[10:15].lstrip().rstrip()
                 batm.append((aname,resnm))

                 ratmb += apos
                 natmb += 1
                 # AB: uncomment for cases where solvent might precede solutes
                 # if aname in rnames[1:] :
                 #    if rint <= bpos[-1] <= rout:
                 #       for k in range(len(atms)) :
                 #          datms = npy.linalg.norm(npy.array(axyz[k]) - apos - hbox)
                 #          if datms <= dshl :
                 #             moln = int(k/molatms)
                 #             if moln not in matm :
                 #                matm.append(moln)
                 #                molb = moln*molatms
                 #                mole = (moln+1)*molatms
                 #                for j in range(molb,mole) :
                 #                   atms1.append(atms[j])
                 #                   axyz1.append(axyz[j])

           if not is_boxin :
              line = finp.readline().rstrip()
              lbox = line.split()
              box.append(float(lbox[0]))
              box.append(float(lbox[1]))
              box.append(float(lbox[2]))

           # arrange for abnormal EOF handling
           if nlines != nrems+matms+1 :
              ierr = 1
              print("Oops! Unexpected EOF or format in '"+fname+"' (line "+ \
                    str(nlines+1)+") - FULL STOP!!!\n")
              sys.exit(4)

        else : # nlines != nrems+1
           ierr = 1
           print("Oops! Unexpected EOF or empty line in '"+fname+"' (line "+ \
                 str(nlines+1)+") - FULL STOP!!!\n")
           sys.exit(4)

   except (IOError, ValueError, EOFError) as err :
      print("Oops! Could not open or read file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   except : 
      ierr = 2
      print("Oops! Unknown error while reading file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   finally :
      if ierr == 0 :
         print("File '"+fname+"' successfully read: nlines = "+str(nlines)+ \
               "; natms = "+str(natms)+" / "+str(molatms)+" = nmols = "+str(natms/molatms)+ \
               "; Rc(rest) = "+str(npy.linalg.norm(ratmb)/float(natmb))+ \
               " =?= "+str(npy.linalg.norm(sum(bxyz))/float(len(bxyz)))+"\n")

   return (ierr==0)

# end of read_mol_gro()

def read_box_gro(fname: str, box) :

   ierr   = 0
   nlines = 0
   #nrems  = 1

   try :
     with open(fname, mode='r', encoding = 'utf-8') as finp :
        print("Reading GRO (box) file '"+fname+"' ...")
        nlines = 1
        line = finp.readline().rstrip()
        lbox = line.split()
        box.append(float(lbox[0]))
        box.append(float(lbox[1]))
        box.append(float(lbox[2]))

   except (IOError, ValueError, EOFError) as err :
      print("Oops! Could not open or read file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   except : 
      ierr = 2
      print("Oops! Unknown error while reading file '"+fname+"' - FULL STOP!!!\n")
      sys.exit(4)

   finally :
      if ierr == 0 :
         print("File '"+fname+"' successfully read: nlines = "+str(nlines)+"\n")

   return (ierr==0)

#end of read_box_gro()


def write_out_gro(dfout, rem, gbox, atms, axyz, nmols, matms, res='MOL') :

   nout = matms*nmols
   obox = None
   for k in range(nmols) :
      if k == 1 : rem = None
      if k == nmols-1 : obox = gbox
      nbeg = k*matms
      nend = nbeg+matms
      write_mol_gro(dfout, rem, atms[nbeg:nend], axyz[nbeg:nend], obox, \
                    resname=res, resid=k+1, start=nbeg, ntot=nout)


### MAIN ###

def main(argv) :

   dinp = '.'
   dout = '.'
   name = 'config'
   sbox = '.box'
   sxyz = '.xyz'
   spdb = '.pdb'
   sgro = '.gro'
   oext = ''
   exts =  [sgro] # [sxyz,spdb,sgro]

   #fcfg = 'CONFIG'
   #fhst = 'HISTORY'
   #ftrj = 'TRAJOUT'

   finp = name+sgro
   fout = name

   script = os.path.basename(argv[0])

   try :
      opts, args = getopt.getopt(argv[1:],"h:d:b:i:o:x:m:n:r:", \
                   ["help","box=","dio=","inp=","out=","ext=","mname=","nsatm=","rs="])
   except getopt.GetoptError :
      print("Try: "+script+" --help\n")
      sys.exit(1)

   is_head = False
   is_box  = False

   nmols = 1
   molid = 1
   resnm = 'SOL'
   lnames= []
   lradii= []

   shape = 'ball'
   #shape = 'disk'
   ndisk = 1
   nstep = 0
   alpha = 0.0
   theta = 0.0

   radius= 0.0
   natmol= 3

   for opt, arg in opts :
      if (opt == '-h' or opt == '--help') :
         #print('\n')
         print('Extracting solvent molecules bound to within a sphere or a spherical layer.\n'
               'Optionally, also extracting solvation shell subset for specific atomic species.\n')
         print('\n======')
         print('Usage:')
         print('======\n')
         print(script+' [-d <dio>] -i <inp> -o <out> -x <ext> -m <mname> -n <nsatm> -r <rs>\n')
         print('--dio=<dio> : in/out directory (optional) [.]')
         print('--box=<box> : input  file with box dimensions: Lx Ly Lz ['+name+sbox+']')
         print('--inp=<inp> : input  file with system coordinates where solute cluster is centered at origin [config.gro]')
         print('--out=<out> : output file base name, to be automatically extended with appropriate suffices ['+name+']')
         print('--ext=<ext> : output file extension [.gro]\n')
         print('--mname=<solvent_name[,solute_atom_name]/[,solute_name,solute_atom_name]>\n'
               '            : name(s) of species to analyse [SOL]; if more than one entry given (comma-delimited):\n'
               '            : the first entry must always be the name of solvent species,\n'
               '            : the second and all entries before the last one must be the name(s) of solute species,\n'
               '            : the last entry must always be the name of atom - subject to the solvation shell analysis;\n'
               '            : the solute names can be omitted altogether, i.e. when only two entries are given,\n'
               '            : the second (= the last) entry must be the name of atom for the solvation shell analysis\n'
               '            : which can be found in more than one (= any) species present in the system (but solvent!)\n')
         print('--nsatm=<n_solv_atoms>\n'
               '           : number of atoms per solvent molecule [3]\n')
         print('--rs=<r_out[,r_int]/[,r_int,r_shell]>\n'
               '           : radius/radii of bounding sphere(s) centered at origin [1.0]; if more than one entry given:\n'
               '           : the first entry must always be the radius of outer bounding sphere,\n'
               '           : the second entry must be the radius of inner bounding sphere,\n'
               '           : the third entry must be the radius of shells centered at atom(s) specified by <m_name(s)>;\n'
               '           : i.e. it only takes effect if more than one entry is given in <m_name(s)>\n')
         #print('\n')
         sys.exit(0)
      elif opt in ("-d", "--dio") :
         dinp = arg.rstrip()
         dout = dinp
      elif opt in ("--box") :
         is_box = True
         fbox = arg.rstrip()
      elif opt in ("-i", "--inp") :
         finp = arg.rstrip()
      elif opt in ("-o", "--out") :
         name = arg.rstrip()
      elif opt in ("-x", "--ext") :
         oext = arg.rstrip()
      elif opt in ("-m", "--mname") :
         #resnm = arg.rstrip()
         names = arg.split(',')
         if len(names) > 1:
            resnm = str(names[0].rstrip())
            for nm in names:
               lnames.append(str(nm.rstrip()))
         else:
            resnm = str(arg.rstrip())
            lnames.append(resnm)
      elif opt in ("-r", "--rs") :
         sradii = arg.split(',')
         if len(sradii) > 1:
            radius = float(sradii[0].rstrip())
            for rs in sradii:
               lradii.append(float(rs.rstrip()))
         else:
            radius = abs(float(arg.rstrip()))
            lradii.append(radius)
      elif opt in ("-n", "--nsatm") :
         natmol = max(abs(int(arg.rstrip())),1)
      else :
        print("Unrecognised option(s): "+arg+"\n")
        print("Try: "+script+" --help\n")
        sys.exit(1)

   iext = finp[-4:]
   print("Input file extension: '"+iext+"'\n")
   if (iext not in exts) : # and finp!='CONFIG' :
      if iext[1]=='.' :
         print("Unsupported input extension: '"+iext+"' [.gro]\n")
      else :
         print("Unsupported input file-name: '"+finp+"'\n")
      sys.exit(2)
   #else :
   #   print("Using input file: '"+finp+"'\n")

   #name = name+'_'+resnm+'-'+str(natmol)+'atms'+'_'+str(radius)+'-nm'
   if len(lradii) == 1 :
      name = name+'_'+resnm+'_'+str(radius)+'-nm'
   elif lradii[1] < 1.e-10 :
      name = name+'_'+resnm+'_'+str(lradii[0])+'-nm'
   else :
      name = name+'_'+resnm+'_'+str(lradii[1]) + '-' + str(lradii[0])+'-nm'

   fout = name+oext
   if len(oext)<1 :
      oext=fout[-4:]
      if '.' not in oext : 
         oext=''

   #print("Output file extension: '"+oext+"'\n")

   if len(oext)>0 and (oext not in exts) :
      print("Unsupported output extension: '"+oext+"' [.gro/.xyz/?.pdb; N/A for DL_POLY CONFIG]\n")
      sys.exit(3)
   elif len(oext)<1 and fout!='CONFIG' :
      print("Unsupported output file-name: '"+fout+"' [no extension => DL_POLY 'CONFIG']\n")
      sys.exit(3)
   #else :
   #   print("Using output file: '"+fout+"' (extension: '"+oext+"')\n")

   ierr  = 0
   matms = 0
   natms = 0

   gbox = []
   cell = []

   rems_inp = []
   atms_inp = []
   axyz_inp = []
   atms_out = []
   axyz_out = []

   if os.path.isdir(dinp) :

      dfbox = str(dinp+'/'+fbox)
      dfinp = str(dinp+'/'+finp)
      dfout = str(dout+'/'+fout)

      if os.path.isfile(dfinp) :

         print("Doing: input '"+finp+"' => output '"+fout+"'\n")

         # Reading input for one molecule

         if finp[-4:]==sgro :

            if is_box :
               read_box_gro(dfbox, gbox)

            if len(lnames) > 1 : #or len(lradii) > 1 :
               if len(lnames) == 2 :
                  lnames.append(lnames[-1])
                  lnames[1] = 'ANY'
               read_mol_gro(dfinp, rems_inp, atms_inp, axyz_inp, atms_out, axyz_out, gbox, \
                            lnames, natmol, lradii)
            else :
               read_mol_gro0(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resnm, natmol, lradii) #, radius)

            matms = len(atms_inp)
            natms = matms

            hbox = 0.0
            hmax = 0.0
            if len(gbox)>0 : 
               hbox = npy.array(gbox)*0.5
               hmax = npy.amax(hbox)
               if not is_box :
                  gbox[0] = 0.0
                  gbox[1] = 0.0
                  gbox[2] = 0.0

               #print("Read-in GRO box: "+'({:>8.3f}{:>8.3f}{:>8.3f})'.format(*gbox)+ \
               #      "; "+'({:>8.3f}{:>8.3f}{:>8.3f})'.format(*hbox)+"\n")

         #elif finp[-4:]==sxyz :
         #   read_mol_xyz(dfinp, rems_inp, atms_inp, axyz_inp)
         #   matms = len(atms_inp)
         #   natms = matms
         #elif finp[-4:]==spdb :
            #read_mol_pdb(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resname=resnm)
         #elif finp=='CONFIG-MOL' :
            #read_mol_dlp(dfinp, rems_inp, atms_inp, axyz_inp, gbox, resname=resnm)
         else :
            print("Unrecongnised input format: '"+fout+"' [no extension => DL_POLY CONFIG]\n")
            sys.exit(2)

         if fout[-4:]==sgro :
            #print("GRO input '"+finp+"' => GRO output '"+fout+"'\n")

            rem = rems_inp[0]

#            for i in range(len(atms_inp)) :
#               axyz_inp[i][0] -= gbox[0]*0.5
#               axyz_inp[i][1] -= gbox[1]*0.5
#               axyz_inp[i][2] -= gbox[2]*0.5
#               axyz_out[i][0] += gbox[0]*0.5
#               axyz_out[i][1] += gbox[1]*0.5
#               axyz_out[i][2] += gbox[2]*0.5

            write_out_gro(dfout, rem, gbox, atms_inp, axyz_inp, 1, matms, res=resnm)

            if len(lnames) > 1 :
               #if len(lnames) == 2 :
               #   lnames.append(lnames[-1])
               #   lnames[1] = 'ANY'
               fout = name + '_in_' + str(lradii[2]) + '-nm_of_' + lnames[-1] + '_on_' + lnames[1] + oext
               dfout = str(dout + '/' + fout)
               write_out_gro(dfout, rem, gbox, atms_out, axyz_out, 1, len(atms_out), res=resnm)

         #elif fout[-4:]==sxyz :
         #   print("GRO input '"+finp+"' => XYZ output '"+fout+"'\n")
         #   write_out_xyz()
         #elif fout[-4:]==spdb :
         #   print("GRO input '"+finp+"' => PDB output '"+fout+"'\n")
         #elif fout=='CONFIG' :
         #   print("GRO input '"+finp+"' => DLP output '"+fout+"'\n")
         else :
            print("Unrecongnised output format: '"+fout+"'\n")
            sys.exit(3)
      else :
         print("input file not found: '{}'".format(dfinp))
         sys.exit(2)
   else :
      print("directory not found: '{}'".format(dinp))
      sys.exit(2)

# end of main(argv)

### END OF MAIN ###


if __name__ == "__main__":
   main(sys.argv)

sys.exit(0)
