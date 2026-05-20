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

protein_pdbs = [
    "inp/peptide.pdb",
    "inp/peptide2.pdb",
    # "inp/protein3.pdb",
]

out_pdb = "out/test_bilayer_with_protein.pdb"

# PDB input is Angstrom; Shapespyer internal coordinates are nm
read_lscale = 0.1
write_lscale = 10.0

# Bilayer parameters in nm
nside = 10
zsep = 3.5
dmin = 0.8

# Fractions must match lipid_resnames order
frcs = [0.5, 0.3, 0.2]

# Protein placement
protein_zshift = -5.0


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
# Read proteins as single molecules
# ==========================================================

#input_data["resnames"] = ["PROT"]
#input_data["mol_mode"] = "protein"
#input_data["mol_name"] = "PROT"
#input_data["keep_resinfo"] = True

#fpdb = iopdb.pdbFile(protein_pdb)
#fpdb.readInMols(input_data)

for iprot, protein_pdb in enumerate(protein_pdbs, start=1):
    prot_name = f"PROT{iprot}"

    input_data["resnames"] = [prot_name]
    input_data["mol_mode"] = "protein"
    input_data["mol_name"] = prot_name
    input_data["keep_resinfo"] = True

    fpdb = iopdb.pdbFile(protein_pdb)
    fpdb.readInMols(input_data)

    print(f"Read {protein_pdb} as {prot_name}")

print("\nInput templates after protein:")
for mset in input_data["molsinp"]:
    print(mset.items[0].name, "nmols =", len(mset.items))


# ==========================================================
# Split lipids and protein
# ==========================================================

#protein_molset = None
#lipid_mols_in = []

#for mset in input_data["molsinp"]:
#    if mset.items[0].name == "PROT":
#        protein_molset = mset
#    else:
#        lipid_mols_in.append(mset)

#if protein_molset is None:
 #   raise RuntimeError("No PROT molecule set found")

protein_molsets = []
lipid_mols_in = []

for mset in input_data["molsinp"]:
    mol_name = mset.items[0].name

    if mol_name.startswith("PROT"):
        protein_molsets.append(mset)
    else:
        lipid_mols_in.append(mset)

if len(protein_molsets) == 0:
    raise RuntimeError("No protein molecule sets found")


print("\nLipids passed to Layer.make():")
for mset in lipid_mols_in:
    print(mset.items[0].name)



# ==========================================================
# Prepare empty output MoleculeSets for lipids
# ==========================================================

mols_out = []

for i, mset in enumerate(lipid_mols_in):
    mols_out.append(type(mset)(
        sindx=i,
        sitems=0,
        sname=mset.items[0].name,
        stype="output",
    ))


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
# Add proteins one by one
# ==========================================================

#shape.add_protein(
#    protein_molset=protein_molset,
#    mols_out=mols_out,
#    center_xy=True,
#    zshift=protein_zshift,
#    name="PROT",
#)

for iprot, protein_molset in enumerate(protein_molsets, start=1):
    prot_name = protein_molset.items[0].name

    shape.add_protein(
        protein_molset=protein_molset,
        mols_out=mols_out,
        center_xy=True,
        zshift=protein_zshift,
        name=prot_name,
    )

    print(f"Inserted {prot_name}")



print("\nAfter add_protein():")
for mset in mols_out:
    print(mset.name, "nmols =", len(mset.items))


# ==========================================================
# Set output cell manually
# ==========================================================

# Generated coordinates are internal nm.
# Output PDB writes Angstrom using write_lscale = 10.
# This cell is therefore also internal nm.
input_data["simcell"].dims_from_vec([12.0, 12.0, 12.0])
input_data["simcell"].angs_from_vec([90.0, 90.0, 90.0])
input_data["simcell"].validate()


# ==========================================================
# Write output PDB
# ==========================================================

os.makedirs("out", exist_ok=True)

out_data = {
    "header": ["Bilayer with one protein"],
    "simcell": input_data["simcell"],
    "molsout": mols_out,
    "lscale": write_lscale,
}

fout = iopdb.pdbFile(out_pdb)
fout.writeOutMols(out_data)

print(f"\nWrote {out_pdb}")
