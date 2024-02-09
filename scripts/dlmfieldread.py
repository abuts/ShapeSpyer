#!/usr/bin/env python3
"""DL_MESO_DPD FIELD file readers

Module to read DL_MESO_DPD FIELD files:

michael.seaton@stfc.ac.uk, 22/07/22
"""

import sys

def read_field(filename):
    """Reads DL_MESO_DPD FIELD file to find information about particles, molecules, interactions and external fields"""

    # inputs:
    #   filename        name of FIELD file to start reading
    # outputs:
    #   calcname        name of calculation from first line of FIELD file
    #   speciesprop     information about all available species: name, mass, charge, (non-bonded) population,
    #                   frozen property for each species
    #   moleculeprop    information about all available molecules: name, population, bead species, initial
    #                   insertion positions, bonds, constraints, angles, dihedrals, isomer switch
    #   interactprop    information about all available pairwise interactions: names of both bead species,
    #                   functional form, parameters (including lengthscale or cutoff distance)
    #   surfaceprop     information about all available surface (wall) interactions: name of species,
    #                   functional form, parameters (including lengthscale or cutoff distance)
    #   thermprop       information about all available thermostat function properties: names of both bead
    #                   species, functional form of dissipative switching function, dissipative force parameter,
    #                   lengthscale parameters (including cutoff distance)
    #   frozenprop      information about frozen bead wall properties: particle species used for wall, density
    #                   and thickness of each wall
    #   externalprop    information about external fields: type of field and vector value (with x-, y-, z-components)
    
    calcname = ''
    speciesprop = []
    moleculeprop = []
    interactprop = []
    surfaceprop = []
    thermprop = []
    frozenprop = []
    externprop = []

    try:
        with open(filename) as file:
            content = file.read().splitlines()

        numspe = 0
        numpot = 0
        numspot = 0
        numtherm = 0
        moldef = 0
        speciesnames = []
    
        calcname = content[0][0:80]

    # check for close directive and discard any lines after this one

        endline = 0
        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if len(words)>0:
                if words[0].startswith('close'):
                    endline = i + 1
                    break
    
        content = content[0:endline]
    
    # first search for particle species types, also put together list of species names for checking of molecules
    
        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if(len(words)>0):
                if(words[0].startswith('species')):
                    numspe = int(words[1])
                    for j in range(numspe):
                        mass = 0.0
                        charge = 0.0
                        pop = 0
                        lfrzn = False
                        words = content[i+j+1].replace(',',' ').replace('\t',' ').split()
                        namspe = words[0][0:8]
                        mass = float(words[1])
                        charge = float(words[2])
                        if(len(words)>3):
                            pop = int(words[3])
                        if(len(words)>4):
                            lfrzn = (int(words[4])>0)
                        speciesprop.append([namspe, mass, charge, pop, lfrzn])
                        speciesnames.append(namspe)
                    break
                
    # now search for information about molecules
    
        linecount = 0
        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if(len(words)>0):
                if(words[0].startswith('molecul')):
                    moldef = int(words[1])
                    for j in range(moldef):
                        molpop = 0
                        molspec = []
                        molpos = []
                        molbond = []
                        molcon = []
                        molang = []
                        moldhd = []
                        isomer = True
                        words = content[i+linecount+1].replace(',',' ').replace('\t',' ').split()
                        nammol = words[0][0:8]
                        linecount += 1
                        while i+linecount+1:
                            words = content[i+linecount+1].replace(',',' ').replace('\t',' ').split()
                            if(words[0].lower().startswith('nummol')):
                                molpop = int(words[1])
                                linecount += 1
                            elif(words[0].lower().startswith('bead')):
                                numbead = int(words[1])
                                linecount += 1
                                x0 = 0.0
                                y0 = 0.0
                                z0 = 0.0
                                for k in range(numbead):
                                    words = content[i+linecount+1].replace(',',' ').replace('\t',' ').split()
                                    if words[0][0:8] not in speciesnames:
                                        sys.exit("Species "+words[0]+" in molecule "+str(j+1)+" not defined in FIELD file.")
                                    molspec.append(words[0][0:8])
                                    x = float(words[1]) if len(words)>1 else 0.0
                                    y = float(words[2]) if len(words)>2 else 0.0
                                    z = float(words[3]) if len(words)>3 else 0.0
                                    x0 += x
                                    y0 += y
                                    z0 += z
                                    molpos.append([x,y,z])
                                    linecount += 1
                                x0 = x0 / float(numbead)
                                y0 = y0 / float(numbead)
                                z0 = z0 / float(numbead)
                                for k in range(numbead):
                                    molpos[k][0] = molpos[k][0] - x0
                                    molpos[k][1] = molpos[k][1] - y0
                                    molpos[k][2] = molpos[k][2] - z0
                            elif(words[0].lower().startswith('bond')):
                                numbond = int(words[1])
                                linecount += 1
                                for k in range(numbond):
                                    words = content[i+linecount+1].replace(',',' ').replace('\t',' ').lower().split()
                                    bondtype = words[0][0:4]
                                    bond1 = int(words[1])
                                    bond2 = int(words[2])
                                    abond = float(words[3]) if len(words)>3 else 0.0
                                    bbond = float(words[4]) if len(words)>4 else 0.0
                                    cbond = float(words[5]) if len(words)>5 else 0.0
                                    dbond = float(words[6]) if len(words)>6 else 0.0
                                    molbond.append([bondtype, bond1, bond2, abond, bbond, cbond, dbond])
                                    linecount += 1
                            elif(words[0].lower().startswith('cons')):
                                numcon = int(words[1])
                                linecount += 1
                                for k in range(numcon):
                                    words = content[i+linecount+1].replace(',',' ').replace('\t',' ').split()
                                    con1 = int(words[1])
                                    con2 = int(words[2])
                                    conlen = float(words[3])
                                    molcon.append([con1, con2, conlen])
                                    linecount += 1
                            elif(words[0].lower().startswith('angle')):
                                numang = int(words[1])
                                linecount += 1
                                for k in range(numang):
                                    words = content[i+linecount+1].replace(',',' ').replace('\t',' ').lower().split()
                                    angtype = words[0][0:4]
                                    ang1 = int(words[1])
                                    ang2 = int(words[2])
                                    ang3 = int(words[3])
                                    aang = float(words[4]) if len(words)>4 else 0.0
                                    bang = float(words[5]) if len(words)>5 else 0.0
                                    cang = float(words[6]) if len(words)>6 else 0.0
                                    dang = float(words[7]) if len(words)>7 else 0.0
                                    molang.append([angtype, ang1, ang2, ang3, aang, bang, cang, dang])
                                    linecount += 1
                            elif(words[0].lower().startswith('dihed')):
                                numdhd = int(words[1])
                                linecount += 1
                                for k in range(numdhd):
                                    words = content[i+linecount+1].replace(',',' ').replace('\t',' ').lower().split()
                                    dhdtype = words[0][0:4]
                                    dhd1 = int(words[1])
                                    dhd2 = int(words[2])
                                    dhd3 = int(words[3])
                                    dhd4 = int(words[4])
                                    adhd = float(words[5]) if len(words)>5 else 0.0
                                    bdhd = float(words[6]) if len(words)>6 else 0.0
                                    cdhd = float(words[7]) if len(words)>7 else 0.0
                                    ddhd = float(words[8]) if len(words)>8 else 0.0
                                    moldhd.append([dhdtype, dhd1, dhd2, dhd3, dhd4, adhd, bdhd, cdhd, ddhd])
                                    linecount +=    1
                            elif (words[0].lower().startswith('no') and words[1].lower().startswith('iso')):
                                isomer = False
                                linecount += 1
                            elif(words[0].lower().startswith('finish')):
                                linecount += 1
                                break
                        moleculeprop.append([nammol, molpop, molspec, molpos, molbond, molcon, molang, moldhd, isomer])
                    break

    # now search for information about interactions (standard and surface) and thermostat properties
    
        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if(len(words)>0):
                if(words[0].startswith('interact')):
                    numpot = int(words[1])
                    for j in range(numpot):
                        words = content[i+j+1].replace(',',' ').replace('\t',' ').split()
                        namspe1 = words[0][0:8]
                        if namspe1 not in speciesnames:
                            sys.exit("Species "+namspe1+" in interaction "+str(j+1)+" not defined in FIELD file.")
                        namspe2 = words[1][0:8]
                        if namspe2 not in speciesnames:
                            sys.exit("Species "+namspe2+" in interaction "+str(j+1)+" not defined in FIELD file.")
                        pottype = words[2].lower()
                        if pottype.startswith('lj'):
                            interactprop.append([namspe1, namspe2, 'lj', float(words[3]), float(words[4])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[5]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('wca'):
                            interactprop.append([namspe1, namspe2, 'wca', float(words[3]), float(words[4])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[5]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('dpd'):
                            interactprop.append([namspe1, namspe2, 'dpd', float(words[3]), float(words[4])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[5]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('mors'):
                            interactprop.append([namspe1, namspe2, 'mors', float(words[3]), float(words[4]), float(words[5]), float(words[6])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[7]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('gas'):
                            interactprop.append([namspe1, namspe2, 'gas', float(words[3]), float(words[4]), float(words[5])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[6]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('brow'):
                            interactprop.append([namspe1, namspe2, 'brow', float(words[3]), float(words[4]), float(words[5]), float(words[6])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[7]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('ndpd'):
                            interactprop.append([namspe1, namspe2, 'ndpd', float(words[3]), float(words[4]), float(words[5]), float(words[6])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[7]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('mdpd'):
                            interactprop.append([namspe1, namspe2, 'mdpd', float(words[3]), float(words[4]), float(words[5]), float(words[6])])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[7]), 0.0, 0.0, 0.0])
                        elif pottype.startswith('tab'):
                            interactprop.append([namspe1, namspe2, 'tab'])
                            thermprop.append([namspe1, namspe2, 'quad', float(words[3])])
                        else:
                            sys.exit("Type of interaction "+str(j+1)+" not recognised from FIELD file.")
                    break

        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if(len(words)>0):
                if(words[0].startswith('surf')):
                    numspot = int(words[1])
                    for j in range(numspot):
                        words = content[i+j+1].replace(',',' ').replace('\t',' ').split()
                        namspe = words[0][0:8]
                        if namspe not in speciesnames:
                            sys.exit("Species "+namspe+" in surface interaction "+str(j+1)+" not defined in FIELD file.")
                        spottype = words[2].lower()
                        if spottype.startswith('dpd'):
                            surfaceprop.append([namspe, 'dpd', float(words[3]), float(words[4])])
                        elif spottype.startswith('wca'):
                            surfaceprop.append([namspe, 'wca', float(words[3]), float(words[4])])
                        else:
                            sys.exit("Type of surface interaction "+str(j+1)+" not recognised from FIELD file.")
                    break

        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if(len(words)>0):
                if(words[0].startswith('therm')):
                    numtherm = int(words[1])
                    for j in range(numtherm):
                        words = content[i+j+1].replace(',',' ').replace('\t',' ').split()
                        namspe1 = words[0][0:8]
                        if namspe1 not in speciesnames:
                            sys.exit("Species "+namspe1+" in thermostat specification "+str(j+1)+" not defined in FIELD file.")
                        namspe2 = words[1][0:8]
                        if namspe2 not in speciesnames:
                            sys.exit("Species "+namspe2+" in thermostat specification "+str(j+1)+" not defined in FIELD file.")
                        thermtype = words[2].lower()
                        # check if entry already exists in thermostat properties list
                        therm = -1
                        for k in range(len(thermprop)):
                            if (thermprop[i][0]==namspe1 and thermprop[i][1]==namspe2) or (thermprop[i][0]==namspe2 and thermprop[i][1]==namspe1):
                                therm = k
                        if thermtype.startswith('quad'):
                            if therm>=0:
                                thermprop[therm][2] = 'quad'
                                thermprop[therm][4] = float(words[3])
                            else:
                                thermprop.append([namspe1, namspe2, 'quad', 0.0, float(words[3]), 0.0, 0.0])
                        elif thermtype.startswith('pow'):
                            if therm>=0:
                                thermprop[therm][2] = 'pow' if float(words[4])!=2.0 else 'quad'
                                thermprop[therm][4] = float(words[3])
                                thermprop[therm][5] = float(words[4]) if float(words[4])!=2.0 else 0.0
                            else:
                                thermprop.append([namspe1, namspe2, 'pow', 0.0, float(words[3]), float(words[4]), 0.0])
                        elif thermtype.startswith('rpow'):
                            if therm>=0:
                                thermprop[therm][2] = 'rpow'
                                thermprop[therm][4] = float(words[3])
                                thermprop[therm][5] = float(words[4])
                                thermprop[therm][6] = float(words[5])
                            else:
                                thermprop.append([namspe1, namspe2, 'rpow', 0.0, float(words[3]), float(words[4]), float(words[5])])
                        elif thermtype.startswith('tab'):
                            if therm>=0:
                                thermprop[therm][2] = 'tab'
                            else:
                                thermprop.append([namspe1, namspe2, 'tab', 0.0, 0.0, 0.0, 0.0])
                    break

    # check for details of frozen bead walls (only last one counts)
    
        frozspe = -1
        frozrho = 0.0
        frozwid = 0.0
        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if(len(words)>0):
                if(words[0].startswith('froz')):
                    words = content[i+1].replace(',',' ').replace('\t',' ').split()
                    if len(words)==3:
                        namspe = words[0][0:8]
                        if namspe not in speciesnames:
                            sys.exit("Species "+namspe+" in frozen wall specification not defined in FIELD file.")
                        else:
                            frozspe = speciesnames.index(namspe)
                            frozrho = float(words[1])
                            frozwid = float(words[2])
        if frozspe>-1:
            frozenprop.append([speciesnames[frozspe], frozrho, frozwid])
    
    # finally search for external fields: gravitational (constant body accelerations), shearing wall velocities, electric fields
    # (only last ones of each type count)
    
        grav = [0.0, 0.0, 0.0]
        shear = [0.0, 0.0, 0.0]
        elec = [0.0, 0.0, 0.0]
    
        for i in range(1, len(content)):
            words = content[i].replace(',',' ').replace('\t',' ').lower().split()
            if (len(words)>0):
                if(words[0].startswith('extern')):
                    words = content[i+1].replace(',',' ').replace('\t',' ').lower().split()
                    if words[0].startswith('grav'):
                        grav[0] = float(words[1])
                        grav[1] = float(words[2])
                        grav[2] = float(words[3])
                    elif words[0].startswith('shea'):
                        shear[0] = float(words[1])
                        shear[1] = float(words[2])
                        shear[2] = float(words[3])
                    elif words[0].startswith('elec'):
                        elec[0] = float(words[1])
                        elec[1] = float(words[2])
                        elec[2] = float(words[3])

        if any(x != 0.0 for x in grav):
            externprop.append(['grav', grav[0], grav[1], grav[2]])
        if any(x != 0.0 for x in shear):
            externprop.append(['shear', shear[0], shear[1], shear[2]])
        if any(x != 0.0 for x in elec):
            externprop.append(['elec', elec[0], elec[1], elec[2]])

    except FileNotFoundError:
        print("ERROR: Cannot open FIELD file")

    return calcname, speciesprop, moleculeprop, interactprop, surfaceprop, thermprop, frozenprop, externprop
    
    
