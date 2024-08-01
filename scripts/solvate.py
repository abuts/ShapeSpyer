
"""Usage:
    solvate.py 
    solvate.py (-h | --help) 
    solvate.py [--out <outfile>] [--zlayer <float>]

Options:
    -h --help     Show this screen.
    --out <outfile>         Solvated pdb 
    --zlayer <float>        Thickness of the z layer
"""

import yaml
import math, os
from docopt import docopt
import numpy as np

def gridnum2id(n, Ncell):
    """Map 3d grid number to cell ID"""
    return ((n[0] * Ncell[0] + n[1]) * Ncell[1] + n[2])

def append_water(xyz0, outfile, len_pdb):
    #  Append a water molecule to the input PDB file
    with open ('singlewat.pdb', 'r') as f:
        lines = f.readlines()
        atom_data = {"OH2": None, "H1": None, "H2": None}
    for line in lines:
        if 'ATOM' in line:
            atom_name = line[13:16].strip()
            x = float(line[30:38]) + xyz0[0]
            y = float(line[38:46]) + xyz0[1]
            z = float(line[46:54]) + xyz0[2]
            if atom_name in atom_data:
                index = len_pdb + 3*(molecule_added - 1) + lines.index(line)
                resid = molecule_added 
                resname = 'TIP3'
                atom_data[atom_name] = (index, resname, resid, x, y, z)
    mol_coord = [atom_data["OH2"][3:6], atom_data["H1"][3:6], atom_data["H2"][3:6]]
    #  Fill the grid with the new water coordinates
    for i in range(len(mol_coord)):
        num = (mol_coord[i] + 0.5*L) // Lx % Ncell
        lc[gridnum2id(num, Ncell)].append(i)
    #  Append water coordinates to the output pdb file
    for atom in atom_data:
        with open (outfile, 'a') as g:
            line = "ATOM  " + '{:>5}{:>5}'.format(atom_data[atom][0],  atom) + \
                    '{:>5} {:>4}'.format(atom_data[atom][1], atom_data[atom][2]) + '{:>12.3f}{:>8.3f}{:>8.3f}'.format(atom_data[atom][3], atom_data[atom][4], atom_data[atom][5]) + "  0.00  0.00      W   " 
            g.write(line + "\n")

def get_pdb_bounds(pdb_file):
    #  Get the coordinates from the PDB file, their min and max, and the pdb length
    x_coords, y_coords, z_coords = [], [], []
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                coords = line[30:54].split()
                x_coords.append(float(coords[0]))
                y_coords.append(float(coords[1]))
                z_coords.append(float(coords[2]))
    len_pdb = len(x_coords)
    return min(x_coords), max(x_coords), min(y_coords), max(y_coords), min(z_coords), max(z_coords), x_coords, y_coords, z_coords, len_pdb

# actual routine
rcut = 2.5
curr_dir = os.getcwd() 
yamlfile = curr_dir + "/../input-dump.yaml"
if yamlfile != None:
    try:
        with open(yamlfile, 'r') as file:
            yaml_data = yaml.safe_load(file)
        yaml_dir = os.path.dirname(yamlfile)
        pdb_file = yaml_dir+"/"+yaml_data['output']['file']
        if not os.path.isfile(pdb_file):
            pdb_file = None
    except FileNotFoundError:
        print("ERROR: Cannot open/find YAML file")

arguments = docopt(__doc__, version='Naval Fate 2.0')
outfile = arguments["--out"]
zlayer = arguments["--zlayer"]
min_x, max_x, min_y, max_y, min_z, max_z, x_coords, y_coords, z_coords, len_pdb = get_pdb_bounds(pdb_file)
dimx = max_x - min_x
dimy = max_y - min_y
dimz = (max_z + float(zlayer)) - (min_z - float(zlayer))
volume = dimx * dimy * float(zlayer) 
rho = 0.0334
nmol = math.ceil(rho*volume)
zmax_water_top = max_z + float(zlayer)
zmin_water_bottom = min_z - float(zlayer)                  
L = np.asfarray([dimx, dimy, dimz], np.double)
box = L * np.eye(3)
Ncell = (L // rcut).astype(int)
lc = {}
#  create initial grid
for i in range(Ncell[0]*Ncell[1]*Ncell[2]):
        lc[i] = []
Lx = L / Ncell
# rewrite membrane coordinates to output files
with open (pdb_file, 'r') as f:
     for line in f:
         tmp_line = line.strip('\n')
         with open (outfile, 'a') as g:
              g.write(tmp_line + "  0.00  0.00      M   " + "\n" )
# solvate top layer
molecule_added = 0
while molecule_added < nmol:
    xyz0 = np.random.random(3)  * L - 0.5*L
    if (xyz0[2] > max_z) and (xyz0[2] < zmax_water_top) and (xyz0[0] > min_x) and (xyz0[0] < max_x) and (xyz0[1] < max_y) and( xyz0[1] > min_y) :
        Ncell0 = (xyz0 + 0.5*L) // Lx % Ncell
        gridnum = gridnum2id(Ncell0, Ncell)
        if len(lc[gridnum])==0:
            molecule_added = molecule_added + 1
            append_water(xyz0, outfile, len_pdb)
# solvate bottom layer
molecule_added = nmol 
while molecule_added < 2*nmol:
    xyz0 = np.random.random(3)  * L - 0.5*L
    if (xyz0[2] < min_z) and (xyz0[2] > zmin_water_bottom) and (xyz0[0] > min_x) and (xyz0[0] < max_x) and (xyz0[1] < max_y) and( xyz0[1] > min_y) :
        Ncell0 = (xyz0 + 0.5*L) // Lx % Ncell
        gridnum = gridnum2id(Ncell0, Ncell)
        if len(lc[gridnum])==0:
            molecule_added = molecule_added + 1
            append_water(xyz0, outfile, len_pdb)
