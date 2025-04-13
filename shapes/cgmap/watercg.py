from shapes.ioports.iogro import groFile
from shapes.ioports.iopdb import pdbFile
from shapes.stage.protovector import Vec3
import numpy as np

def get_water_atom_indices_global(fpath_ref, water_resname="TIP3"):
    if fpath_ref.endswith(".pdb"):
        reader_cls = pdbFile
    elif fpath_ref.endswith(".gro"):
        reader_cls = groFile
    else:
        raise ValueError(f"Unsupported reference file format: {fpath_ref}")

    reader = reader_cls(fpath_ref)
    remarks = []
    molsets = []
    box = []
    reader.readInMols(remarks, molsets, box, resnames=["ALL"], resids=("ALL",))
    reader.close()

    indices = []
    global_idx = 0
    for molset in molsets:
        for mol in molset:
            for atom in mol:
                if mol.name == water_resname:
                    indices.append(global_idx)
                global_idx += 1
    return indices

def wrap_atoms(molecules, box):
    # Wrap atom coordinates back into periodic box
    for mol in molecules:
        for atom in mol:
            for d in range(3):
                atom.rvec[d] %= box[d]

def cluster_traj(ref_pdb, coords, box, frame, water_resname="TIP3", dmax=2.8):
    # Cluster water atoms into beads for coarse-grained water representation
    pdb = pdbFile(ref_pdb, fmode='r', try_open=True)
    mols = []
    box_ = []
    pdb.readInMols(mols=mols, box=box_, resnames=[water_resname], lenscale=1, resids=[1])
    pdb.close()

    waterset = mols[0]
    n_atoms = sum(len(mol) for mol in waterset)
    if coords.shape[0] < n_atoms:
        raise ValueError("Coordinates do not match number of atoms in water residues")

    # Update atom positions for current frame
    if frame != 0:
        atom_idx = 0
        for mol in waterset:
            for atom in mol:
                atom.rvec = Vec3(*coords[atom_idx])
                atom_idx += 1

    # Refresh internal structures, wrap atoms, and find neighbors
    waterset.refresh()
    wrap_atoms(waterset, box)
    box = np.array(box)
    waterset.neibs = waterset.findNeighbours(box, dmax=dmax, nmax=12)
    clusters = waterset.findClusters(box)

    # Select small clusters (e.g. 4-6 atoms) and limit total number of CG beads
    natoms = sum(len(mol) for mol in waterset)
    target_cg_beads = natoms // 12
    sorted_clusters = [c for c in clusters if len(c) <= 6]

    # Compute com for each selected cluster
    bead_coords = []
    bead_index = 0
    for cluster in sorted_clusters:
        if bead_index >= target_cg_beads:
            break
        cluster_com = Vec3()
        for i in cluster:
            cluster_com += waterset[i].getRcom()
        cluster_com /= len(cluster)
        bead_coords.append(cluster_com)
        bead_index += 1

    return bead_coords

