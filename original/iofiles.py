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

from original.globals import *

def write_mol_gro(fname: str, remark, atms, axyz, box=None, resname='MOL', resid=1, start=0, ntot=0, is_end=True):
    ierr = 0
    nlines = 0
    natms = 0

    # empty title => append another molecule, otherwise new file
    is_new = True
    wmode = 'w'
    if not remark:
        is_new = False
        wmode = 'a'

    try:
        with open(fname, wmode, encoding='utf-8') as fout:

            if is_new:
                if ntot == 0: ntot = len(atms)
                print("Writing molecule " + str(resid) + resname + " into GRO file '" + fname + "' ...")
                fout.write(remark + "\n")
                fout.write(str(ntot) + "\n")
                nlines += 2
            elif resid < 10 or (resid < 100 and resid % 10 == 0) or \
                    (resid < 1000 and resid % 100 == 0) or (resid % 1000 == 0) or box:
                print("Appending molecule " + str(resid) + resname + " to GRO file '" + fname + "' ...")

            for i in range(len(atms)):
                itot = i + start + 1
                iprn = itot % 100000
                # itot = int(rtot)
                # if rtot > 0.0 : itot -= int(rtot)

                line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resname, atms[i], iprn) + \
                       ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[i]))
                fout.write(line + "\n")
                nlines += 1
                natms += 1

            if box: fout.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*box) + "\n")

            # print('{:>5}{:<5}{:>5}{:>5}'.format(resid,resname,atms[i],i+1)+ \
            # ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[i])))

    except (IOError, ValueError, EOFError) as err:
        print("Oops! Could not open or write file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    except:
        ierr = 2
        print("Oops! Unknown error while writing file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    finally:
        # if ierr == 0 and (nlines % len(atms) == 0) :
        if ierr == 0 and is_end:
            print("File '" + fname + "' successfully written: nlines = " + str(itot + 3) + \
                  " & natms = " + str(itot) + " / " + str(natms + start) + "\n")
            # print("File '"+fname+"' successfully written: nlines = "+str(nlines)+ \
            #      " & natms = "+str(natms)+" / "+str(natms+start)+"\n")

    return (ierr == 0)

# end of write_mol_gro()


def write_out_gro(dfout, rem, gbox, atms, axyz, nmols, matms, res='MOL'):
    nout = matms * nmols
    obox = None
    is_fin = False
    for k in range(nmols):
        if k == 1: rem = None
        # if k == nmols-1 : obox = gbox
        if k == nmols - 1:
            obox = gbox
            is_fin = True
        nbeg = k * matms
        nend = nbeg + matms

        write_mol_gro(dfout, rem, atms[nbeg:nend], axyz[nbeg:nend], obox, \
                      resname=res, resid=k + 1, start=nbeg, ntot=nout, is_end=is_fin)

# end of write_out_gro()


def write_out_groN(dfout, rem, gbox, atms, axyz):

    nmols = mnmol[len(mnmol) - 1]
    nout = len(atms)

    nend = 0
    obox = None
    is_fin = False
    for k in range(nmols):

        if k == 1: rem = None
        if k == nmols - 1:
            obox = gbox
            is_fin = True

        m = mnmol[k + 1]
        nbeg = nend
        nend = nbeg + mnatm[m]

        write_mol_gro(dfout, rem, atms[nbeg:nend], axyz[nbeg:nend], obox, \
                      resname=molnm[m], resid=k + 1, start=nbeg, ntot=nout, is_end=is_fin)

# end of write_out_groN()


def write_out_gro2(fname, rem, gbox, atms, axyz, nmols, matms, res='MOL'):
    ierr = 0
    nlines = 0
    natms = 0
    nout = matms * nmols

    # is_new = True
    wmode = 'w'
    is_fin = False

    try:
        with open(fname, wmode, encoding='utf-8') as fout:

            for k in range(nmols):

                resid = k + 1

                if resid == 1:
                    print("Writing molecule " + str(resid) + res + " into GRO file '" + fname + "' ...")
                    fout.write(rem + "\n")
                    fout.write(str(nout) + "\n")
                    nlines += 2
                    rem = None
                elif resid < 10 or (resid < 100 and resid % 10 == 0) or (resid < 1000 and resid % 100 == 0) or (
                        resid % 1000 == 0):
                    print("Appending molecule " + str(resid) + res + " to GRO file '" + fname + "' ...")

                nbeg = k * matms
                nend = nbeg + matms

                for i in range(matms):
                    itot = i + nbeg
                    iprn = (itot + 1) % 100000
                    line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, res, atms[itot], iprn) + \
                           ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[itot]))
                    fout.write(line + "\n")
                    nlines += 1
                    natms += 1

                    # print("File '"+fname+"' : successfully written n_lines = "+str(nlines)+ \
                    #      " : n_mols = " + str(int(natms/matms)) + " & n_atms = "+str(natms)+" / "+str(nout)+"\n")

                if k == nmols - 1:
                    fout.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")
                    is_fin = True

    except (IOError, ValueError, EOFError) as err:
        print("Oops! Could not open or write file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    except:
        ierr = 2
        print("Oops! Unknown error while writing file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    finally:
        # if ierr == 0 and (nlines % len(atms) == 0) :
        if ierr == 0 and is_fin:
            print("File '" + fname + "' successfully written: n_lines = " + str(nlines) + \
                  " : n_mols = " + str(int(natms / matms)) + " & n_atms = " + str(natms) + " / " + str(nout) + "\n")

    return (ierr == 0)

# end of write_out_gro2()


def write_out_groM(dfout, rem, gbox, atms, axyz):

    imols = mnmol[0]
    mmols = mnmol[len(mnmol) - 1]
    nout = 0
    for m in range(imols):
        nout += len(atms[m])

    obox = None
    is_fin = False

    noffs = 0
    lmols = 0
    for m in range(imols):
        nmols = int(len(atms[m]) / mnatm[m])
        nend = 0
        for k in range(nmols):
            lmols += 1
            if lmols == 2: rem = None
            if lmols == mmols:
                obox = gbox
                is_fin = True
            nbeg = nend
            nend = nbeg + mnatm[m]

            write_mol_gro(dfout, rem, atms[m][nbeg:nend], axyz[m][nbeg:nend], obox, \
                          resname=molnm[m], resid=lmols, start=noffs, ntot=nout, is_end=is_fin)
            noffs = noffs + mnatm[m]

# end of write_out_groM()


def write_out_gro2M(fname, rem, gbox, atms, axyz):  # , nmols, matms, res='MOL') :

    imols = mnmol[0]
    mmols = mnmol[len(mnmol) - 1]
    nout = 0
    for m in range(imols):
        nout += len(atms[m])

    ierr = 0
    nlines = 0
    natms = 0
    # nout   = matms*nmols

    # is_new = True
    wmode = 'w'
    is_fin = False

    try:
        with open(fname, wmode, encoding='utf-8') as fout:

            resid = 0
            for m in range(imols):

                matms = mnatm[m]
                nmols = int(len(atms[m]) / matms)
                resnm = molnm[m]

                for k in range(nmols):

                    # resid = k+1
                    resid += 1

                    if resid == 1:
                        print("Writing molecule " + str(resid) + resnm + " into GRO file '" + fname + "' ...")
                        fout.write(rem + "\n")
                        fout.write(str(nout) + "\n")
                        nlines += 2
                        rem = None
                    elif resid < 10 or (resid < 100 and resid % 10 == 0) or \
                            (resid < 1000 and resid % 100 == 0) or (resid % 1000 == 0) or resid == mmols:
                        print("Appending molecule " + str(resid) + resnm + " to GRO file '" + fname + "' ...")

                    nbeg = k * matms

                    for i in range(matms):
                        itot = i + nbeg
                        nlines += 1
                        natms += 1
                        iprn = natms % 100000
                        line = '{:>5}{:<5}{:>5}{:>5}'.format(resid, resnm, atms[m][itot], iprn) + \
                               ''.join('{:>8.3f}{:>8.3f}{:>8.3f}'.format(*axyz[m][itot]))
                        fout.write(line + "\n")

                        # print("File '"+fname+"' : successfully written n_lines = "+str(nlines)+ \
                        #      " : n_mols = " + str(resid) + " & n_atms = "+str(natms)+" / "+str(nout)+"\n")

                    if resid == mmols:
                        fout.write('{:>10.5f}{:>10.5f}{:>10.5f}'.format(*gbox) + "\n")
                        nlines += 1
                        is_fin = True

    except (IOError, ValueError, EOFError) as err:
        print("Oops! Could not open or write file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    #   except:
    #      ierr = 2
    #      print("Oops! Unknown error while writing file '"+fname+"' - FULL STOP!!!\n")
    #      sys.exit(4)

    finally:
        # if ierr == 0 and (nlines % len(atms) == 0) :
        if ierr == 0 and is_fin:
            print("File '" + fname + "' successfully written: n_lines = " + str(nlines) + \
                  " : n_mols = " + str(resid) + " & n_atms = " + str(natms) + " / " + str(nout) + "\n")

    return (ierr == 0)

# end of write_out_gro2M()


def read_mol_gro(fname: str, rems, atms, axyz, box, resname='MOL', resid=1):  # , nmols=[1], mnatms=[], molnm=[]) :

    ierr = 0
    nlines = 0
    nrems = 1
    matms = 0
    natms = 0
    mmols = 0

    try:
        with open(fname, mode='r', encoding='utf-8') as finp:

            print("Reading GRO file '" + fname + "' ...")

            print("Searching GRO file for '" + resname + "' with resid = " + str(resid) + " ...")

            line = finp.readline().lstrip().rstrip()
            print("Title: '" + line + "'\n")
            rems.append(line)

            line = finp.readline().lstrip().rstrip()
            nlines += 2

            # the first line contains number of atoms
            # and possibly number of remarks (by my own convention)
            control = line.split()
            matms = int(control[0])

            resip = 0
            resix = 0
            resnp = "nomol"
            resnm = "nomol"
            # arrange for abnormal EOF handling
            if nlines == nrems + 1:

                for i in range(matms):
                    # do not lstrip here - relaying on field widths in GRO files!
                    line = finp.readline().rstrip()
                    if not line:  # or len(line.split())!=4 :
                        break
                    nlines += 1

                    resip = resix
                    resix = int(line[0:5].lstrip().rstrip())
                    resnp = resnm
                    resnm = line[5:10].lstrip().rstrip()

                    # print("Read-in resix = "+str(resix)+", resnm = "+resnm+"\n")

                    if mnmol[0] > 1 or resname == '***':

                        if resnm != resnp or resix != resip:
                            # new molecular species found in input
                            if mmols > 0:
                                # more than one molecular species found
                                atms.append([])
                                axyz.append([] * 3)
                                # axyz[mmols].append([]*3)
                                mnatm.append(natms)
                                natms = 0
                            molnm.append(resnm)
                            mmols += 1

                        natms += 1
                        atms[mmols - 1].append(line[10:15].lstrip().rstrip())
                        atmix = int(line[15:20].lstrip().rstrip())

                        # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                        #      ", atmid = "+str(atmix)+"\n")

                        latm = line[20:].split()
                        axyz[mmols - 1].append([float(latm[0]), float(latm[1]), float(latm[2])])

                        # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                        #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i])+"\n")

                    elif resnm == resname and (resid == 0 or resix == resid):

                        if natms == 0:
                            molnm.append(resnm)
                            mmols += 1

                        natms += 1
                        atms[0].append(line[10:15].lstrip().rstrip())
                        atmix = int(line[15:20].lstrip().rstrip())

                        # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                        #      ", atmid = "+str(atmix)+"\n")

                        latm = line[20:].split()
                        axyz[0].append([float(latm[0]), float(latm[1]), float(latm[2])])

                        # print("Read-in resix = "+str(resix)+", resnm = "+resnm+", atnm = "+atms[i]+ \
                        #      ", coords = "+'({:>8.3f},{:>8.3f},{:>8.3f})'.format(*axyz[i])+"\n")

                if mmols > 0:
                    mnmol[0] = mmols  # .append(mmols)
                    mnatm.append(natms)
                    natms = sum(mnatm)

                    #             print("read_mol_gro():: Read-in atms_inp of "+str(len(atms))+" item(s) & axyz_inp of "+str(len(axyz))+\
                    #                   " item(s) x "+str(axyz[len(axyz)-1])+"\n")
                    print("read_mol_gro():: Read-in Mmols = " + str(mmols) + ", Matms = " + str(
                        mnatm) + ", MolNames = " + str(molnm) + "\n")
                    # sys.exit(2)
                else:
                    print(
                        "read_mol_gro():: Read-in Mmols = " + str(mmols) + ", no molecule '" + resname + "' (m=" + str(
                            resid) + ") found - FULL STOP! \n")
                    sys.exit(2)

                line = finp.readline().rstrip()
                lbox = line.split()
                box.append(float(lbox[0]))
                box.append(float(lbox[1]))
                box.append(float(lbox[2]))

                # arrange for abnormal EOF handling
                if nlines != nrems + matms + 1:
                    ierr = 1
                    print("Oops! Unexpected EOF or format in '" + fname + "' (line " + \
                          str(nlines + 1) + ") - FULL STOP!!!\n")
                    sys.exit(4)

            else:  # nlines != nrems+1
                ierr = 1
                print("Oops! Unexpected EOF or empty line in '" + fname + "' (line " + \
                      str(nlines + 1) + ") - FULL STOP!!!\n")
                sys.exit(4)

    except (IOError, ValueError, EOFError) as err:
        print("Oops! Could not open or read file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    #   except :
    #      ierr = 2
    #      print("Oops! Unknown error while reading file '"+fname+"' - FULL STOP!!!\n")
    #      sys.exit(4)

    finally:
        if ierr == 0:
            print("File '" + fname + "' successfully read: nlines = " + str(nlines) + \
                  " & natms = " + str(natms) + "\n")

    return (ierr == 0)

# end of read_mol_gro()


def write_mol_xyz(fname: str, remarks, atms, axyz, resname='MOL', resid=1, start=0, ntot=0):
    ierr = 0
    nlines = 0
    natms = 0

    # empty title => append another molecule, otherwise new file
    is_new = True
    wmode = 'w'
    if not remarks:
        is_new = False
        wmode = 'a'

    try:
        with open(fname, wmode, encoding='utf-8') as fout:

            if is_new:
                if ntot == 0: ntot = len(atms)
                print("Writing molecule " + str(resid) + resname + " into XYZ file '" + fname + "' ...")
                if len(remarks) > 1:
                    fout.write(str(ntot) + " " + str(len(remarks)) + "\n")
                    nlines += 1
                    for i in range(len(remarks)):
                        fout.write(remarks[i] + "\n")
                        nlines += 1
                else:
                    fout.write(str(ntot) + "\n")
                    fout.write(remarks[0] + "\n")
                    nlines += 2
            else:
                print("Appending molecule " + str(resid) + resname + " to XYZ file '" + fname + "' ...")

            for i in range(len(atms)):
                if len(atms[i]) > 4:
                    print("Warning: more than 4 characters in the atom name: '" + atms[i] + \
                          "' -> '" + atms[i][:5] + "'\n")
                line = '{:>4}'.format(atms[i][:5]) + ''.join('{:>14.5f}{:>15.5f}{:>15.5f}'.format(*axyz[i]))
                # fout.write(line+"\n")
                lres = '{:>10}{:<5}{:>5}'.format(resid, resname, i + start + 1)
                fout.write(line + lres + "\n")
                nlines += 1
                natms += 1

    except (IOError, ValueError, EOFError) as err:
        print("Oops! Could not open or write file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    except:
        ierr = 2
        print("Oops! Unknown error while writing file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    finally:
        if ierr == 0:
            print("File '" + fname + "' successfully written: nlines = " + str(nlines) + \
                  " & natms = " + str(natms) + " / " + str(natms + start) + "\n")

    return (ierr == 0)

# end of write_mol_xyz()


def read_mol_xyz(fname: str, rems, atms, axyz):
    ierr = 0
    nlines = 0
    nrems = 1
    natms = 1

    try:
        with open(fname, mode='r', encoding='utf-8') as finp:

            print("Reading XYZ file '" + fname + "' ...")

            line = finp.readline().lstrip().rstrip()
            nlines += 1

            # the first line contains number of atoms
            # and possibly number of remarks (by my own convention)
            control = line.split()
            natms = int(control[0])

            # read the remark lines separately
            if len(control) > 1:
                nrems = int(control[1])
            for i in range(nrems):
                line = finp.readline().lstrip().rstrip()
                if not line:
                    break
                nlines += 1
                print("Remark " + str(i + 1) + ": '" + line + "'\n")
                rems.append(line)

            # arrange for abnormal EOF handling
            if nlines == nrems + 1:

                for i in range(natms):
                    line = finp.readline().lstrip().rstrip()
                    if not line or len(line.split()) != 4:
                        break
                    latm = line.split()
                    atms.append(latm[0])
                    axyz.append([float(latm[1]), float(latm[2]), float(latm[3])])
                    # axyz.append(latm[1:])
                    nlines += 1

                # arrange for abnormal EOF handling
                if nlines != nrems + natms + 1:
                    ierr = 1
                    print("Oops! Unexpected EOF or format in '" + fname + "' (line " + \
                          str(nlines + 1) + ") - FULL STOP!!!\n")
                    # sys.exit(4)

            else:  # nlines != nrems+1
                ierr = 1
                print("Oops! Unexpected EOF or empty line in '" + fname + "' (line " + \
                      str(nlines + 1) + ") - FULL STOP!!!\n")
                # sys.exit(4)

    except (IOError, ValueError, EOFError) as err:
        print("Oops! Could not open or read file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    except:
        ierr = 2
        print("Oops! Unknown error while reading file '" + fname + "' - FULL STOP!!!\n")
        sys.exit(4)

    finally:
        if ierr == 0:
            print("File '" + fname + "' successfully read: nlines = " + str(nlines) + \
                  " & natms = " + str(natms) + "\n")

    return (ierr == 0)

# end of read_mol_xyz()

