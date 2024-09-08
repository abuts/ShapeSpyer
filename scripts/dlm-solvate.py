#!/usr/bin/env python3
"""Usage:
    dlm-solvate.py [--yaml <yaml>] [--cin <confin>] [--fin <fieldin>] 
                   [--out <out>] [--lscale <lscale>] [--rho <rho>] 
                   [--rcut <rcut>] [--molconc <molconc>] 
                   [--saltconc <saltconc>] [--cation <cation>] 
                   [--anion <anion>] [--cion <cion>] [--solv <solv>]

Solvates configuration previously constructed using Shapespyer
(shape.py) by adding solvent, counterion and salt beads to simulation
box at randomised locations at least a cutoff distance away from
the beads in the original structure. Uses overall particle density
to find total number of beads required, resizes simulation box (if
necessary) to obtain required concentration of monomers found in
structure, determines overall system charge to work out required
number of counterion beads, substitutes solvent beads with salt ion
pairs if requested. writes resulting configuration and interaction
data to new CONFIG and FIELD files to run with DL_MESO_DPD.

Options:
    --yaml <yamlin>         Input YAML file used by shape.py to construct
                            existing structure (to read in CONFIG file, FIELD
                            file and DPD length scale instead of options below)
    --cin <confin>          Input CONFIG file with existing structure,
                            overriding name given in YAML file if it otherwise
                            does not exist
    --fin <fieldin>         Input FIELD file with details of available species
                            and molecules, overriding name given in YAML file
                            if it otherwise does not exist
    --out <out>             Folder to put CONFIG and FIELD files with
                            configuration and interaction data for entire
                            system [default: dlm-solvent]
    --lscale <lscale>       DPD length scale for simulation given in nm
                            [default: 1.0] (use if YAML file not given)
    --rho <rho>             Required bead density in box [default: 3.0]
    --rcut <rcut>           Cutoff distance - mininum distance between solvent/
                            salt/counterion and structure beads - given in
                            terms of DPD length scale [default: 1.0]
    --molconc <molconc>     Set concentration of first molecule type
                            (monomer) in structure to <molconc> mM/L, resizing
                            simulation box if required [default: 0.0]
                            (use current value if set equal to zero)
    --cation <cation>       Species of salt cations (only add salt if species
                            available in FIELD file and has positive charge
                            valency)
    --anion <anion>         Species of salt anions (only add salt if species
                            available in FIELD file and has negative charge
                            valency)
    --saltconc <saltconc>   Set concentration of salt in solution to <saltconc>
                            mM/L (if set to 0.0 and valid cation and anion
                            species given, use concentration of molecular
                            structure) [default: 0.0]
    --cion <cion>           Species of counterions required to make simulation
                            box charge neutral
    --solv <solv>           Species of main solvent beads required in
                            simulation box

michael.seaton@stfc.ac.uk, 17/04/24
"""
from docopt import docopt
from tqdm import tqdm
import dlmconfigread as dlmc
import dlmfieldread as dlmf
import yaml
import math
from fractions import Fraction
import os
import sys
import shutil
import numpy as np
import itertools

def config_write(fw, text, levcfg, dimx, dimy, dimz, particledata, lscale, vscale, fscale):

    # writes particle data to DL_MESO_DPD CONFIG file (assuming it is already open)
    
    nbeads = len(particledata)
    
    # start with simulation title at top of file

    fw.write(text[:80]+"\n")

    # write CONFIG data key, boundary condition key (not used by DL_MESO_DPD) 
    # and total number of particles (also not directly used by DL_MESO_DPD)

    fw.write('{0:10d} {1:10d} {2:10d}\n'.format(levcfg, 2, nbeads))

    # write simulation box size (rescaling with lengthscale if required)
    
    fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(dimx*lscale, 0.0, 0.0))
    fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(0.0, dimy*lscale, 0.0))
    fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(0.0, 0.0, dimz*lscale))

    # run through particles and write record for each to file, including
    # species name and global index for each particle

    for i in range(nbeads):
        name = particledata[i][0]
        fw.write('{0:8s}{1:10d}\n'.format(name, i+1))
        fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(particledata[i][1]*lscale, particledata[i][2]*lscale, particledata[i][3]*lscale))
        if(levcfg>0):
            fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(particledata[i][4]*vscale, particledata[i][5]*vscale, particledata[i][6]*vscale))
        if(levcfg>1):
            fw.write('{0:20.10f}{1:20.10f}{2:20.10f}\n'.format(particledata[i][7]*fscale, particledata[i][8]*fscale, particledata[i][9]*fscale))

def gridnum2id(n, Ncell):
    """Map 3d grid number to cell ID"""
    return ((n[0] * Ncell[0] + n[1]) * Ncell[1] + n[2])


def id2gridnum(ID, Ncell):
    """Map cell ID to 3d grid number"""
    gn = np.zeros(3).astype(int)
    gn[0] = ID // (Ncell[0]*Ncell[1])
    gn[1] = (ID - gn[0] * Ncell[0] * Ncell[1] ) // Ncell[1]
    gn[2] = ID - (gn[0] * Ncell[0] + gn[1]) * Ncell[1]
    return gn


if __name__ == '__main__':
    # first check command-line arguments, including folder names for 
    # equilibration and production run: some other options (e.g.
    # mass/length/time scales and configuration key) are hard-coded
    # here

    print("\nDL_MESO_DPD System Solvation")
    print("============================")
    print("\nSolvating simulation box with molecular structure")
    print("created using Shapespyer for DPD simulation using DL_MESO\n")
    
    args = docopt(__doc__)
    yamlfile = args["--yaml"]
    out = args["--out"]
    rho = float(args["--rho"])
    molconc = float(args["--molconc"])
    saltconc = float(args["--saltconc"])
    cation = args["--cation"]
    anion = args["--anion"]
    cion = args["--cion"]
    solv = args["--solv"]
    rcut = float(args["--rcut"])
    dpdlen = 0.0

    # if YAML file exists, read in CONFIG and FIELD file names
    # (given as output and input to shape.py respectively) and
    # DPD length scale
    
    fieldin = None
    confin = None
    if yamlfile != None:
        try:
            with open(yamlfile, 'r') as file:
                yaml_data = yaml.safe_load(file)
            yaml_dir = os.path.dirname(yamlfile)
            dpdlen = yaml_data['other']['ldpd']
            fieldin = yaml_dir+"/"+yaml_data['input']['file']
            if not os.path.isfile(fieldin):
                fieldin = None
            confin = yaml_dir+"/"+yaml_data['output']['file']
            if not os.path.isfile(confin):
                confin = None
        except FileNotFoundError:
            print("ERROR: Cannot open/find YAML file")
        
    # if CONFIG file exists, read in particle data
    
    if confin == None:
        confin = args["--cin"]
        
    if confin != None:
        try:
            calcname, levcfg, incom, dimx, dimy, dimz, particledata = dlmc.read_config(confin)
        except FileNotFoundError:
            print("ERROR: Cannot open/find CONFIG file")
    else:
        sys.exit("ERROR: No input CONFIG file name supplied")
        
    print("Using structure configuration from file: {0:s}".format(confin))
    
    # assuming structure is placed at/around centre of box,
    # find its maximum extent to estimate the minimum volume it can occupy
    # (needed to estimate maximum possible molecular concentrations)
    
    minx = min(particledata, key = lambda t: t[2])[2]
    maxx = max(particledata, key = lambda t: t[2])[2]
    miny = min(particledata, key = lambda t: t[3])[3]
    maxy = max(particledata, key = lambda t: t[3])[3]
    minz = min(particledata, key = lambda t: t[4])[4]
    maxz = max(particledata, key = lambda t: t[4])[4]

    volume0 = dimx*dimy*dimz
    minvolume = max(abs(minx), abs(maxx)) * max(abs(miny), abs(maxy)) * max(abs(minz), abs(maxz))

    # if FIELD file exists, read in species/molecule/interaction data
    
    if fieldin == None:
        fieldin = args["--fin"]
        
    if fieldin != None:
        try:
            calcname, speciesprop, moleculeprop, interactprop, surfaceprop, thermprop, frozenprop, externprop = dlmf.read_field(fieldin)
        except FileNotFoundError:
            print("ERROR: Cannot open/find FIELD file")
    else:
        sys.exit("ERROR: No input FIELD file name supplied")

    print("Using species, molecule and interaction data from file: {0:s}".format(fieldin))

    # if have not yet obtained DPD length unit, get it from command line option now
    
    if dpdlen == 0.0:
        dpdlen = float(args["--lscale"])
    print("DPD length unit = {0:f} nm".format(dpdlen))
    
    print("Particle density for simulation = {0:f}".format(rho))
    print("Minimum distance between structure beads and solvent/counterions = {0:f} ({1:f} nm)".format(rcut, rcut*dpdlen))

    # put together species names into list to help find types
    
    speciesname = []
    for i in range(len(speciesprop)):
        speciesname.append(speciesprop[i][0])
        
    #print("Total number of beads needed in simulation box = {0:d}".format(nbeads))
    print("\nNumber of beads provided in structure = {0:d}".format(len(particledata)))
    print("Original volume of simulation box = {0:f} ({1:f} nm^3)".format(volume0, volume0*dpdlen*dpdlen*dpdlen))
    print("Minimum possible volume for structure = {0:f} ({1:f} nm^3)\n".format(minvolume, minvolume*dpdlen*dpdlen*dpdlen))

    # work out which molecule is in use in CONFIG file compared
    # with FIELD file, how many there are and whether or not
    # they are charge neutral (if not, we need counterions)
    
    conc0 = 0.0
    conctype = ''
    print("Contents of structure")
    print("---------------------")
    molbead = 0
    moltypes = np.zeros(len(particledata), dtype=int)
    molepop = np.zeros(len(moleculeprop), dtype=int)
    syscharge = 0.0
    for moltyp in range(len(moleculeprop)):
        molcharge = 0.0
        numbead = len(moleculeprop[moltyp][2])
        startname = moleculeprop[moltyp][2][0]
        # check for all instances of first bead for current molecule type
        for i in range(len(particledata)):
            ismol = False
            # if found first bead in molecule, check all others -
            # if all match up, count as one of the current type
            if particledata[i][1]==startname:
                ismol = True
                for j in range(numbead-1):
                    if particledata[i+j+1][1]!=moleculeprop[moltyp][2][j+1]:
                        ismol = False
            if ismol:
                moltypes[i:i+numbead+1] = moltyp+1
                molbead += numbead
                molepop[moltyp] += 1
        # now work out overall charge on molecule (and for system so far)
        for j in range(numbead):
            spec = speciesname.index(moleculeprop[moltyp][2][j])
            qi = speciesprop[spec][2]
            molcharge += qi
        # work out concentration of molecules in box based on DPD lengthscale
        # (assuming solvent is water at room temperature, 298 K)
        conc = float(molepop[moltyp]) / (6.02214076e-4*volume0*(dpdlen**3))
        if conc0 == 0.0:
            conc0 = conc
            conctype = moleculeprop[moltyp][0]
        concmax = float(molepop[moltyp]) / (6.02214076e-4*minvolume*(dpdlen**3))
        if molepop[moltyp]>0:
            print("\n{0:d} molecules of type {1:s} ({2:d} beads each, charge valency {3:f})".format(molepop[moltyp], moleculeprop[moltyp][0], numbead, molcharge))
            print("Concentration of {0:s} molecules = {1:f} mM/L".format(moleculeprop[moltyp][0], conc))
            print("Maximum possible concentration of {0:s} molecules = {1:f} mM/L".format(moleculeprop[moltyp][0], concmax))
        syscharge += float(molepop[moltyp]) * molcharge
    
    # if not all beads in structure associated with molecule types,
    # work out which single bead species are in use and accumulate any charges
    
    if molbead != len(particledata):
        for spec in range(len(speciesname)):
            numbead = 0
            molcharge = speciesprop[spec][2]
            for i in range(len(particledata)):
                if particledata[i][1] == speciesname[spec] and moltypes[i]==0:
                    numbead += 1
                    moltype[i] = -spec-1 # assign negative species number as molecule type
            conc = float(numbead) / (6.02214076e-4*volume*(dpdlen**3))
            if conc0 == 0.0:
                conc0 = conc
                conctype = speciesname[spec]
            concmax = float(numbead) / (6.02214076e-4*minvolume*(dpdlen**3))
            if numbead>0:
                print("\n{0:d} beads of type {1:s} (charge valency {2:f})".format(numbead, speciesname[spec], molcharge))
                print("Concentration of {0:s} beads = {1:f} mM/L".format(speciesname[spec], conc))
                print("Maximum possible concentration of {0:s} beads = {1:f} mM/L".format(speciesname[spec], concmax))
            syscharge += float(numbead) * molcharge

    # based on concentration of first found molecule type and
    # required value specified by user, work out new system
    # volume for simulation - and then work out total number of
    # beads and number of beads other than structure
    
    if molconc>0.0:
        rescale = conc0 / molconc
        volume = volume0 * rescale
        dimx *= (rescale**(1.0/3.0))
        dimy *= (rescale**(1.0/3.0))
        dimz *= (rescale**(1.0/3.0))
        print("\nRequired concentration of {0:s} monomers = {1:f} mM/L".format(conctype, molconc))
        print("Resizing simulation box volume to {0:f} ({1:f} nm^3)".format(volume, volume*(dpdlen**3)))
        if volume<minvolume:
            sys.exit("ERROR: required simulation box volume lower than minimum possible - concentration too high!")
    else:
        molconc = conc0
        volume = volume0
        print("\nUsing original concentration of {0:s} monomers = {1:f} mM/L".format(conctype, molconc))
        print("Not changing simulation box volume!")

    nbeads = math.ceil(rho*volume)
    nsbeads = nbeads - len(particledata)

    # work out which beads are to be used as salt and how many are required
    # for salt solution: if beads not satisfactorily defined (in FIELD file,
    # have appropriate charges for cation and anion), assume no salt is to be
    # added
    
    beadpop = np.zeros(len(speciesprop), dtype=int)
    print("\nAdding salt to system")
    print("---------------------")

    if not (cation in speciesname) or not(anion in speciesname):
        print("\nSalt species not specified: no salt to be added")
    else:
        speccation = speciesname.index(cation)
        qica = speciesprop[speccation][2]
        specanion = speciesname.index(anion)
        qian = speciesprop[specanion][2]
        print("\nSpecified {0:s} as cation (valency: {1:f}), {2:s} as anion (valency: {3:f})".format(cation, qica, anion, qian))
        if qica<=0.0 or qian>=0.0:
            print("Cation and/or anion have inappropriate charge valencies: no salt to be added")
        else:
            ratio = Fraction(-qica/qian).limit_denominator()
            numcat = ratio.numerator
            numan = ratio.denominator
            print("Salt defined as {0:d} bead(s) of {1:s} and {2:d} bead(s) of {3:s}".format(numcat, cation, numan, anion))
            if saltconc==0.0:
                saltconc = molconc
                print("No salt concentration specified - setting equal to molecule concentration = {0:f} mM/L".format(saltconc))
            else:
                print("Using specified salt concentration = {0:f} nM/L".format(saltconc))
            numsalt = int(6.02214076e-4*saltconc*volume*(dpdlen**3)+0.5)
            print("Adding {0:d} salt groups to system ({1:d} beads of {2:s}, {3:d} beads of {4:s})".format(numsalt, numcat*numsalt, cation, numan*numsalt, anion))
            beadpop[speccation] += numcat*numsalt
            beadpop[specanion] += numan*numsalt
            nsbeads -= (numcat+numan)*numsalt
            # note: salt will not change overall system charge!
    
    # work out how many counterion beads needed to balance out charges

    print("\nAdding solvent (and counterion) beads to system")
    print("-----------------------------------------------")

    if syscharge != 0.0:
        print("\nNeed to include counterions to balance out system charge ({0:f})".format(syscharge))
        if cion == None or cion not in speciesname:
            print("Available particle species for counterions:")
            for spec in range(len(speciesname)):
                if speciesprop[spec][2]!=0.0:
                    print("{0:s} (bead charge valency = {1:f})".format(speciesprop[spec][0], speciesprop[spec][2]))
            testspec = ''
            while not (testspec[0:8].rstrip() in speciesname):
                testspec = input("Enter name of species for counterions: ")
            cion = testspec[0:8].rstrip()
        spec = speciesname.index(cion)
        qi = speciesprop[spec][2]
        numcounter = int(-syscharge//qi)
        if numcounter<0 or syscharge+qi*float(numcounter) != 0.0:
            sys.exit("ERROR: Cannot balance out molecular charges with selected counterions!")
        else:
            print("Going to add {0:d} beads of counterions {1:s} to system".format(numcounter, speciesname[spec]))
            beadpop[spec] += numcounter
            nsbeads -= numcounter
    
    print("\nNeed to add solvent beads to complete system")
    if solv == None or solv not in speciesname:
        print("Available particle species for solvent:")
        for spec in range(len(speciesname)):
            if speciesprop[spec][2]==0.0:
                print("{0:s}".format(speciesprop[spec][0]))
        testspec = ''
        while not (testspec[0:8].rstrip() in speciesname):
            testspec = input("Enter name of species for counterions: ")
        solv = testspec[0:8].rstrip()
    spec = speciesname.index(solv)
    if speciesprop[spec][2] != 0.0:
        sys.exit("ERROR: cannot add charged bead species {0:s} as solvent!".format(speciesname[spec]))
    else:
        print("Going to add {0:d} beads of solvent {1:s} to system\n".format(nsbeads, speciesname[spec]))
        beadpop[spec] += nsbeads

    # use system volume and cutoff distance to work out
    # link cells to check solvent particles are not assigned
    # too close to beads in structure
    
    L = np.asfarray([dimx, dimy, dimz], np.double)
    box = L * np.eye(3)
    Ncell = (L // rcut).astype(int)
    lc = {}
    for i in range(Ncell[0]*Ncell[1]*Ncell[2]):
        lc[i] = []
    Lx = L / Ncell
    
    # put particles from structure into cells
    
    xyz = [x[:][2:5] for x in particledata]
    xyz = np.asfarray(xyz, np.double)
    N = len(xyz)
    for i in range(N):
        num = (xyz[i] + 0.5*L) // Lx % Ncell
        lc[gridnum2id(num, Ncell)].append(i)
    
    # randomly generate positions for solvent beads
    # and use link cells to check how close they are
    # to structure beada: if within cutoff distance,
    # reject position and try again

    allbeads = []

    for spec in range(len(beadpop)):
        if beadpop[spec]>0:
            print("Adding {0:d} beads of {1:s}".format(beadpop[spec], speciesname[spec]))
            for i in tqdm(range(beadpop[spec])):
                tooclose = True
                while tooclose:
                    xyz0 = np.random.random(3) * L - 0.5*L
                    Ncell0 = (xyz0 + 0.5*L) // Lx % Ncell
                    gridnum = gridnum2id(Ncell0, Ncell)
                    # if current bead's link cell is empty, check neighbours
                    # to see if any beads are within cutoff and accept position if not
                    # (if link cell contains any beads, assume it would be too close)
                    if len(lc[gridnum])==0:
                        tooclose = False
                        neighs = []
                        tmp = np.array([-1, 0, 1])
                        for p in itertools.product(tmp, repeat=3):
                            neigh = gridnum2id((Ncell0+p)%Ncell, Ncell)
                            neighs.append(neigh)
                        for neigh in neighs:
                            if len(lc[neigh])>0:
                                for item in lc[neigh]:
                                    dxyz = xyz0 - xyz[item]
                                    dr = 0.0
                                    for ri in dxyz:
                                        dr += ri * ri
                                    if dr<rcut*rcut:
                                        tooclose = True
                    if not tooclose:
                        allbeads.append([speciesname[spec], xyz0[0], xyz0[1], xyz0[2]])
            
    # append structure to end of bead list
    
    for i in range(len(particledata)):
        # name, x, y, z
        allbeads.append([particledata[i][1], particledata[i][2], particledata[i][3], particledata[i][4]])
        
    # check for existence of output file directory: create it if it does not exist
    
    os.makedirs(out, exist_ok=True)

    # write all particle data to CONFIG file
    
    fw = open(out+"/CONFIG", "w")
    config_write(fw, calcname, 0, dimx, dimy, dimz, allbeads, 1.0, 1.0, 1.0)
    print("\nCreated configuration of solvated system in {0:s}".format(out+"/CONFIG"))
    
    # put together and write FIELD file
    
    sf = "{0:s}\n\n".format(calcname)
    sf += "SPECIES {0:d}\n".format(len(speciesprop))
    for spec in range(len(speciesprop)):
        name = speciesprop[spec][0]
        mass = speciesprop[spec][1]
        charge = speciesprop[spec][2]
        pop = beadpop[spec]
        lfrzn = 1 if speciesprop[spec][4] else 0
        sf += "{0:8s} {1:f} {2:f} {3:d} {4:d}\n".format(name, mass, charge, pop, lfrzn)
    sf += "\n"
    
    nmoldef = 0
    for mol in range(len(molepop)):
        if molepop[mol]>0:
            nmoldef += 1
    
    if nmoldef>0:
        sf += "MOLECULES {0:d}\n".format(nmoldef)
        for mol in range(len(molepop)):
            if molepop[mol]>0:
                name = moleculeprop[mol][0]
                sf += "{0:s}\n".format(name)
                sf += "nummols {0:d}\n".format(molepop[mol])
                sf += "beads {0:d}\n".format(len(moleculeprop[mol][2]))
                for i in range(len(moleculeprop[mol][2])):
                    sf += "{0:8s} {1:f} {2:f} {3:f}\n".format(moleculeprop[mol][2][i], moleculeprop[mol][3][i][0], moleculeprop[mol][3][i][1], moleculeprop[mol][3][i][2])
                if len(moleculeprop[mol][4])>0:
                    sf += "bonds {0:d}\n".format(len(moleculeprop[mol][4]))
                    for i in range(len(moleculeprop[mol][4])):
                        sf += "{0:s} {1:d} {2:d} {3:f} {4:f} {5:f} {6:f}\n".format(moleculeprop[mol][4][i][0], moleculeprop[mol][4][i][1], moleculeprop[mol][4][i][2], moleculeprop[mol][4][i][3], moleculeprop[mol][4][i][4], moleculeprop[mol][4][i][5], moleculeprop[mol][4][i][6])
                if len(moleculeprop[mol][5])>0:
                    sf += "constraints {0:d}\n".format(len(moleculeprop[mol][5]))
                    for i in range(len(moleculeprop[mol][5])):
                        sf += "{0:d} {1:d} {2:f}\n".format(moleculeprop[mol][5][i][0], moleculeprop[mol][5][i][1], moleculeprop[mol][5][i][2])
                if len(moleculeprop[mol][6])>0:
                    sf += "angles {0:d}\n".format(len(moleculeprop[mol][6]))
                    for i in range(len(moleculeprop[mol][6])):
                        sf += "{0:s} {1:d} {2:d} {3:d} {4:f} {5:f} {6:f} {7:f}\n".format(moleculeprop[mol][6][i][0], moleculeprop[mol][6][i][1], moleculeprop[mol][6][i][2], moleculeprop[mol][6][i][3], moleculeprop[mol][6][i][4], moleculeprop[mol][6][i][5], moleculeprop[mol][6][i][6], moleculeprop[mol][6][i][7])
                if len(moleculeprop[mol][7])>0:
                    sf += "dihedrals {0:d}\n".format(len(moleculeprop[mol][7]))
                    for i in range(len(moleculeprop[mol][7])):
                        sf += "{0:s} {1:d} {2:d} {3:d} {4:d} {5:f} {6:f} {7:f} {8:f}\n".format(moleculeprop[mol][7][i][0], moleculeprop[mol][7][i][1], moleculeprop[mol][7][i][2], moleculeprop[mol][7][i][3], moleculeprop[mol][7][i][4], moleculeprop[mol][7][i][5], moleculeprop[mol][7][i][6], moleculeprop[mol][7][i][7], moleculeprop[mol][7][i][8])
                if not moleculeprop[mol][8]:
                    sf += "no isomers\n"
                sf += "finish\n"
        sf += "\n"
    
    sf += "INTERACTIONS {0:d}\n".format(len(interactprop))
    for i in range(len(interactprop)):
        sf += "{0:8s} {1:8s} {2:s}".format(interactprop[i][0], interactprop[i][1], interactprop[i][2])
        for j in range(len(interactprop[i])-3):
            sf += " {0:f}".format(interactprop[i][3+j])
        sf += " {0:f}\n".format(thermprop[i][3])
    sf += "\nCLOSE\n"
    
    open(out+"/FIELD", "w").write(sf)
    print("Created interaction data for solvated system in {0:s}".format(out+"/FIELD"))
    
    print("\nALL DONE!\n")

