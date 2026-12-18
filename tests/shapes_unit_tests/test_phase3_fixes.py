"""Regression tests for Phase 3 basics and designs fixes."""

from __future__ import annotations

import numpy as np
import pytest

from shapes.basics.functions import get_maxs, get_mins, pbc_all
from shapes.basics.help import help as help_info
from shapes.basics.mendeleyev import Chemistry
from shapes.basics.options import Defaults, Options, OptionsSerDes, ShapeType
from shapes.designs.protolattice import Lattice
from shapes.designs.protolayer import Layer
from shapes.designs.protoshape import Ball, Ring, Rod
from shapes.designs.smiles import Smiles, smlFile
from shapes.stage.protomoleculeset import MoleculeSet


def test_pbc_all_invalid_shape_raises_value_error() -> None:
    with pytest.raises(ValueError, match="does not qualify"):
        pbc_all(np.zeros((2, 3)), np.ones(3))
    with pytest.raises(ValueError, match="does not qualify"):
        pbc_all(np.zeros(3), np.ones(2))


def test_get_mins_maxs_accepts_numpy_array() -> None:
    arr = np.array([[1.0, 2.0, 3.0], [-1.0, 4.0, 0.5]])
    vmin, imin = get_mins(arr)
    vmax, imax = get_maxs(arr)
    assert vmin == [-1.0, 2.0, 0.5]
    assert vmax == [1.0, 4.0, 3.0]
    assert imin == [1, 0, 1]
    assert imax == [0, 1, 0]


def test_chemistry_iodine_and_get_element() -> None:
    assert "I" in Chemistry.etable
    assert Chemistry.getElement("I") == "I"
    assert Chemistry.getElement("c") == "C"
    assert Chemistry.getElement("NA") == "Na"


def test_help_nside_typo_fixed() -> None:
    help_text = "\n".join(str(v) for v in help_info.__dict__.values())
    assert "NSIDE>" in help_text
    assert "NSIDE>>" not in help_text


def test_options_hash_and_defaults_isolation(tmp_path) -> None:
    Defaults.Density.NAMES.clear()
    Defaults.Smiles.DBCIS.clear()

    opts = Options()
    assert isinstance(hash(opts.shape), int)

    opts.density.names.append("CH2")
    opts.smiles.dbcis.append("C=C")
    raw_offset = [1.0]
    opts.base.offset = raw_offset

    assert Defaults.Density.NAMES == []
    assert Defaults.Smiles.DBCIS == []
    assert raw_offset == [1.0]
    assert opts.base.offset == [1.0, 0.0, 0.0]

    yaml_path = tmp_path / "empty.yaml"
    yaml_path.write_text("", encoding="utf-8")
    loaded = OptionsSerDes.read_validated_yaml(str(yaml_path))
    assert loaded.shape.stype == ShapeType[Defaults.Shape.STYPE]


def test_molecule_options_fracs_validation_and_reset() -> None:
    opts = Options()
    opts.shape.stype = ShapeType.BILAYER
    opts.shape.layers = [2, 1.0, 1.0]
    opts.molecule.resnames = ["POPC", "CHOL"]

    inp = [[0.7, 0.3]]
    opts.molecule.fracs = inp
    assert len(inp) == 1
    assert len(opts.molecule.fracs) == 2

    opts.molecule.fracs = []
    assert opts.molecule.fracs == []

    opts.shape.stype = ShapeType.MONOLAYER
    opts.shape.layers = [1, 1.0, 1.0]
    with pytest.raises(ValueError, match="resnames"):
        opts.molecule.fracs = [[1.0]]


def test_protolayer_init_and_invalid_layer_type() -> None:
    layer = Layer(layer_type="bilayer", frcs=[0.5, 0.5])
    assert layer.frcs == [0.5, 0.5]

    bad = Layer(layer_type="invalid")
    with pytest.raises(ValueError, match="layer_type"):
        bad.make(
            dmin=1.0,
            nside=1,
            mols_inp=[MoleculeSet()],
            mols_out=[MoleculeSet()],
        )


def test_protoshape_validation_raises_instead_of_exit() -> None:
    with pytest.raises(TypeError):
        Ring(rint="bad")
    with pytest.raises(TypeError):
        Ring(dmin="bad")
    with pytest.raises(ValueError, match="< 10"):
        Ball(dmin=1.0).makeRings(nlring=2, rmin=0.0, mols_inp=[], mols_out=[])
    with pytest.raises(ValueError, match="< 10"):
        Ball(dmin=1.0).makeFibo(nmols=2, rmin=0.0, mols_inp=[], mols_out=[])
    rod = Rod(dmin=1.0, frcs=[0.5, 0.5])
    assert rod.frcs == [0.5, 0.5]


def test_protolattice_validation_and_non_shared_defaults() -> None:
    lat1 = Lattice()
    lat2 = Lattice()
    assert lat1.nlat is not lat2.nlat
    with pytest.raises(ValueError, match="gbox"):
        lat1.make(nlat=[2, 2, 2], gbox=[])


def test_smiles_get_topology_and_empty_smlnames() -> None:
    sml = Smiles()
    topo = sml.getTopology(name="ethane", smile="CC")
    assert len(topo) == 2
    assert sml._mol == "ethane"
    assert sml._spc == "CC"


def test_smiles_file_empty_smlnames_raises(tmp_path) -> None:
    sfile = tmp_path / "mol.sml"
    sfile.write_text("0\nC2H6\n", encoding="utf-8")
    reader = smlFile(str(sfile))
    with pytest.raises(ValueError, match="smlnames"):
        reader.readInSmiles(rems=[], mols=[], molnm=[], box=[], smlnames=[])
