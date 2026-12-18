"""Regression tests for Phase 5 performance and modularity refactors."""

from __future__ import annotations

import json
import struct
import sys

import numpy as np
import pytest

from scripts import ana_trajectory
from shapes.basics.utils import Generator
from shapes.cgmap.coarse_grainer import CoarseGrainer
from shapes.ioports.iotraj import DLMHISTORYTrajectory
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3


def test_find_neighbours_kdt_batched_and_empty() -> None:
    empty = MoleculeSet(0, 0, "SOL")
    assert empty.findNeighboursKDT(box=Vec3(5.0, 5.0, 5.0), dmax=1.5, nmax=5) == []

    mset = MoleculeSet(0, 0, "SOL")
    coords = [(0.5, 0.5, 0.5), (1.0, 0.5, 0.5), (9.6, 0.5, 0.5)]
    for i, pos in enumerate(coords):
        mol = Molecule(mindx=i, aname="SOL")
        mol.addItem(Atom("O", "O", 16.0, 0.0, 0, Vec3(*pos)))
        mol.refresh()
        mset.addItem(mol)

    nbrs = mset.findNeighboursKDT(box=Vec3(10.0, 10.0, 10.0), dmax=1.2, nmax=5)
    assert set(nbrs[0]) == {0, 1, 2}
    assert set(mset.neibours[0]) == {1, 2}
    assert set(mset.neibours[1]) == {0}
    assert set(mset.neibours[2]) == set()


def test_coarse_grainer_caches_bead_plans(tmp_path) -> None:
    map_file = tmp_path / "mol.json"
    map_file.write_text(
        json.dumps({
            "MOL": {
                "beads": [
                    {
                        "name": "B1",
                        "atoms": ["C1", "C2"],
                        "weights": [1.0, 1.0],
                        "mass": 0.0,
                        "charge": 0.0,
                        "type": "C1",
                    }
                ]
            }
        }),
        encoding="utf-8",
    )
    cg = CoarseGrainer(str(map_file))

    def make_mol(indx: int, x_shift: float) -> Molecule:
        mol = Molecule(mindx=indx, aname="MOL")
        mol.addItem(Atom("C1", "C", 12.0, 0.0, 0, Vec3(0.0 + x_shift, 0.0, 0.0)))
        mol.addItem(Atom("C2", "C", 12.0, 0.0, 1, Vec3(2.0 + x_shift, 0.0, 0.0)))
        return mol

    out1 = cg._coarse_grain_molecule(make_mol(0, 0.0), "MOL")
    out2 = cg._coarse_grain_molecule(make_mol(1, 5.0), "MOL")
    assert ("MOL", ("C1", "C2")) in cg._residue_bead_plan_cache
    assert out1.items[0].getRvec().arr3().tolist() == pytest.approx([1.0, 0.0, 0.0])
    assert out2.items[0].getRvec().arr3().tolist() == pytest.approx([6.0, 0.0, 0.0])


def test_dlm_history_read_coordinates_vectorized(tmp_path) -> None:
    traj_path = tmp_path / "HISTORY"
    bo = sys.byteorder
    prefix = "<" if bo == "little" else ">"

    payload = (
        struct.pack(prefix + "3i", 3, 1, 2)
        + struct.pack(prefix + "9d", 3.0, 3.1, 3.2, 1.0, 1.1, 1.2, 2.0, 2.1, 2.2)
    )
    traj_path.write_bytes(payload)

    traj = DLMHISTORYTrajectory.__new__(DLMHISTORYTrajectory)
    traj._is_big_endian = bo == "big"
    traj._is_single_prec = False
    traj._number_of_atoms = 3
    traj._trajectory_key = 0
    with open(traj_path, "rb") as fio:
        traj._fio = fio
        coords = traj._read_coordinates()
        with pytest.raises(struct.error):
            traj._read_coordinates()

    assert np.allclose(coords, [[1.0, 1.1, 1.2], [2.0, 2.1, 2.2], [3.0, 3.1, 3.2]])


def test_molecular_system_extract_density_atom_specs() -> None:
    remaining = MolecularSystem._extract_density_atom_specs(
        ["all", "hist", "nden", "mden", "nsld", "C", "O"]
    )
    assert set(remaining) == {"C", "O"}


def test_generator_has_shared_gen_layer() -> None:
    assert hasattr(Generator, "_gen_layer")


def test_ana_trajectory_lifted_helpers_available() -> None:
    assert callable(ana_trajectory.save_histograms)
    assert callable(ana_trajectory.save_cluster_stats)
    assert callable(ana_trajectory.write_config)
