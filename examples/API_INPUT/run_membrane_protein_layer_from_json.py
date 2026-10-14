#!/usr/bin/env python3

import json
import os

from shapes.ioports import iopdb
from shapes.ioports.ioframe import CellParameters
from shapes.designs.protolayer import Layer


# ==========================================================
# User parameters
# ==========================================================

lipid_pdbs = [
    "inp/VL_POPC.pdb",
    "inp/VL_CHL1.pdb",
    "inp/VL_PSM.pdb",
]

lipid_resnames = ["POPC", "CHL1", "PSM"]

placement_json = "inp/protein_placement.json"

out_pdb = "out/test_bilayer_with_protein_json.pdb"

# PDB input is Angstrom; Shapespyer internal coordinates are nm
read_lscale = 0.1
write_lscale = 10.0

# Bilayer parameters in nm
nside = 10
zsep = 3.5
dmin = 0.8

# Fractions must match lipid_resnames order
frcs = [0.5, 0.3, 0.2]


# ==========================================================
# Read protein placement JSON
# ==========================================================

with open(placement_json, "r", encoding="utf-8") as f:
    placement = json.load(f)

protein_pdb = placement["structure"]
alpha = float(placement["phi"])
theta = float(placement["theta"])
protein_zshift = float(placement["zshift"])

print("\nProtein placement from JSON:")
print("structure =", protein_pdb)
print("alpha/phi =", alpha)
print("theta =", theta)
print("zshift =", protein_zshift)


# ==========================================================
# Read lipid template molecules
# ==========================================================

input_data = {
    "header": [],
    "simcell": CellParameters(),
    "molsinp": [],
    "resnames": lipid_resnames,
    "resids": [],
    "lscale": read_lscale,
    "sbuff": 1.0,
    "mol_mode": "by_residue",
}

for pdb in lipid_pdbs:
    fpdb = iopdb.pdbFile(pdb)
    fpdb.readInMols(input_data)

print("\nInput templates after lipids:")
for mset in input_data["molsinp"]:
    print(mset.items[0].name, "nmols =", len(mset.items))


# ==========================================================
# Read protein as a single molecule
# ==========================================================

input_data["resnames"] = ["PROT"]
input_data["mol_mode"] = "protein"
input_data["mol_name"] = "PROT"
input_data["keep_resinfo"] = True

fpdb = iopdb.pdbFile(protein_pdb)
fpdb.readInMols(input_data)

print(f"\nRead {protein_pdb} as PROT")


print("\nInput templates after protein:")
for mset in input_data["molsinp"]:
    print(mset.items[0].name, "nmols =", len(mset.items))


# ==========================================================
# Split lipids and protein
# ==========================================================

protein_molset = None
lipid_mols_in = []

for mset in input_data["molsinp"]:
    mol_name = mset.items[0].name

    if mol_name == "PROT":
        protein_molset = mset
    else:
        lipid_mols_in.append(mset)

if protein_molset is None:
    raise RuntimeError("No protein molecule set found")


print("\nLipids passed to Layer.make():")
for mset in lipid_mols_in:
    print(mset.items[0].name)

print("Protein passed to add_protein():", protein_molset.items[0].name)


# ==========================================================
# Prepare empty output MoleculeSets for lipids
# ==========================================================

mols_out = []

for i, mset in enumerate(lipid_mols_in):
    mols_out.append(
        type(mset)(
            sindx=i,
            sitems=0,
            sname=mset.items[0].name,
            stype="output",
        )
    )


# ==========================================================
# Build bilayer
# ==========================================================

shape = Layer(
    mols_inp=lipid_mols_in,
    mols_out=mols_out,
    nside=nside,
    layer_type="bilayer",
    frcs=frcs,
)

shape.make(
    zsep=zsep,
    nside=nside,
    dmin=dmin,
    layer_type="bilayer",
    mols_inp=lipid_mols_in,
    mols_out=mols_out,
    frcs=frcs,
)

print("\nAfter Layer.make():")
for mset in mols_out:
    print(mset.name, "nmols =", len(mset.items))


# ==========================================================
# Add protein using JSON placement
# ==========================================================

shape.add_protein(
    protein_molset=protein_molset,
    mols_out=mols_out,
    center_xy=True,
    zshift=protein_zshift,
    name="PROT",
    alpha=alpha,
    theta=theta,
    orient_axis="principal",
)

print("\nAfter add_protein():")
for mset in mols_out:
    print(mset.name, "nmols =", len(mset.items))


# ==========================================================
# Set output cell manually
# ==========================================================

input_data["simcell"].dims_from_vec([12.0, 12.0, 12.0])
input_data["simcell"].angs_from_vec([90.0, 90.0, 90.0])
input_data["simcell"].validate()


# ==========================================================
# Write output PDB
# ==========================================================

os.makedirs("out", exist_ok=True)

out_data = {
    "header": ["Bilayer with protein placed from JSON"],
    "simcell": input_data["simcell"],
    "molsout": mols_out,
    "lscale": write_lscale,
}

fout = iopdb.pdbFile(out_pdb)
fout.writeOutMols(out_data)

print(f"\nWrote {out_pdb}")
