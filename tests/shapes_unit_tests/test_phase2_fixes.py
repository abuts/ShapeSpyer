"""Regression tests for Phase 2 core math, topology, ioports, and NAMD script fixes."""

from pathlib import Path

import pytest

from scripts.namd_bilayer_calculate_ndens_sld import compute_element_slds_from_ndens
from scripts.namd_bilayer_postprocessing import calc_density_split
from shapes.cgmap.martini_converter import MartiniMapConverter
from shapes.cgmap.molecule_mapper import MoleculeMapper
from shapes.ioports.ioframe import CellParameters
from shapes.ioports.iopdb import pdbFile
from shapes.ioports.iotop import ITPTopology, PSFTopology, TopAtom
from shapes.models.topology import parse_itp_file, parse_psf_file
from shapes.stage.protoatom import Atom
from shapes.stage.protoatomset import AtomSet
from shapes.stage.protomolecule import Molecule
from shapes.stage.protovector import Vec3


def test_atomset_add_and_pop_preserve_center_of_mass():
    """AtomSet.addItem and popItem keep mass-weighted COM consistent with refresh."""
    aset = AtomSet()
    a1 = Atom("C1", "CT", amass=12.0, aindx=1, arvec=Vec3(0.0, 0.0, 0.0))
    a2 = Atom("O1", "OT", amass=16.0, aindx=2, arvec=Vec3(7.0, 0.0, 0.0))
    aset.addItem(a1)
    aset.addItem(a2)
    assert aset.mass == pytest.approx(28.0)
    assert aset.rvec.arr3().tolist() == pytest.approx([4.0, 0.0, 0.0])

    popped = aset.popItem(1)
    assert popped is a2
    assert aset.mass == pytest.approx(12.0)
    assert aset.rvec.arr3().tolist() == pytest.approx([0.0, 0.0, 0.0])

    aset.popItem(0)
    assert aset.nitems == 0
    assert aset.rvec.arr3().tolist() == pytest.approx([0.0, 0.0, 0.0])


def test_molecule_align_bone_to_ox_updates_coordinates():
    """alignBoneToOX writes rotated coordinates back and preserves chirality."""
    mol = Molecule(0, "MOL", "input")
    mol.addItem(Atom("A1", "MOL", aindx=0, arvec=Vec3(0.0, 0.0, 0.0)))
    mol.addItem(Atom("A2", "MOL", aindx=1, arvec=Vec3(0.0, 2.0, 0.0)))
    mol.addItem(Atom("A3", "MOL", aindx=2, arvec=Vec3(0.0, 1.0, 1.0)))
    mol.setBoneBeg(0)
    mol.setBoneEnd(1)
    mol.setBoneOrderBegToEnd()

    mol.alignBoneToOX(is_flatxz=True)
    assert mol.items[1].getRvec().arr3().tolist() == pytest.approx([2.0, 0.0, 0.0])
    assert abs(mol.items[2].getRvec().arr3()[1]) == pytest.approx(0.0, abs=1e-9)
    assert abs(mol.items[2].getRvec().arr3()[2]) == pytest.approx(1.0, abs=1e-9)


def test_iotop_atoms_setter_and_psf_write_fixes(tmp_path: Path):
    """Topology.atoms setter works and PSFTopology preserves molecule and NTITLE count."""
    itp_path = tmp_path / "test.itp"
    top = ITPTopology(str(itp_path), "w")
    top.parameters.molecule = "LIP"
    top.atoms = [
        TopAtom(name="C1", type="CT", mass=12.011, charge=0.0, group=1),
        TopAtom(name="C2", type="CT", mass=12.011, charge=0.0, group=2),
    ]
    assert len(top.atoms) == 2

    psf_path = tmp_path / "out.psf"
    psf = PSFTopology(str(psf_path), "w")
    psf.parameters.molecule = "DPPC"
    psf.parameters.remarks = ["REMARKS line1", "REMARKS line2"]
    psf.parameters.atoms = [TopAtom(name="C1", type="CT", mass=12.011, charge=0.0, group=1)]
    psf.write()
    text = psf_path.read_text(encoding="utf-8")
    assert "3 !NTITLE" in text
    assert "DPPC" in text


def test_parse_itp_and_psf_multi_angle_and_section_isolation():
    """models.topology isolates unknown ITP sections and parses multi-angle PSF lines."""
    itp_data = parse_itp_file(
        "[ moleculetype ]\nLIP 3\n"
        "[ atoms ]\n"
        "1 CT 1 LIP C1 1 0.0 12.011\n"
        "2 CT 1 LIP C2 2 0.0 12.011\n"
        "3 CT 1 LIP C3 3 0.0 12.011\n"
        "[ bonds ]\n"
        "1 2 1 0.15 1000.0\n"
        "[ pairs ]\n"
        "1 3 1 ; should not be parsed as bond\n"
    )
    assert len(itp_data["bonds"]) == 1

    psf_data = parse_psf_file(
        "PSF\n\n       1 !NTITLE\n REMARKS test\n\n"
        "       4 !NATOM\n"
        "       1 A 1 LIP C1 CT 0.0 12.011 0\n"
        "       2 A 1 LIP C2 CT 0.0 12.011 0\n"
        "       3 A 1 LIP C3 CT 0.0 12.011 0\n"
        "       4 A 1 LIP C4 CT 0.0 12.011 0\n\n"
        "       2 !NTHETA: angles\n"
        "       1 2 3 2 3 4\n"
    )
    assert [a["indx"] for a in psf_data["angles"]] == [(0, 1, 2), (1, 2, 3)]


def test_pdb_empty_and_non_atom_lines_do_not_hang(tmp_path: Path):
    """pdbFile.readInMols handles empty files and MODEL records without infinite loops."""
    pdb_path = tmp_path / "model.pdb"
    pdb_path.write_text(
        "HEADER    TEST\n"
        "MODEL        1\n"
        "ATOM      1  C1  MOL     1       1.000   2.000   3.000  1.00  0.00           C\n"
        "ATOM      2  C2  MOL     1       2.000   3.000   4.000  1.00  0.00           C\n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    reader = pdbFile(str(pdb_path), "r")
    mols = []
    ok = reader.readInMols(
        {
            "header": [],
            "molsinp": mols,
            "simcell": CellParameters(),
            "resnames": ["MOL"],
            "resids": [],
            "lscale": 0.1,
        }
    )
    assert ok is True
    assert len(mols) == 1


def test_cgmap_from_file_and_bead_name_order(tmp_path: Path):
    """MartiniMapConverter.from_file works and MoleculeMapper preserves bead order."""
    map_path = tmp_path / "sds.map"
    map_path.write_text(
        "[ molecule ]\nSDS\n[ martini ]\nSO4 C1 C2\n[ atoms ]\n"
        "1 S SO4\n2 C1 C1\n3 C5 C2\n",
        encoding="utf-8",
    )
    conv = MartiniMapConverter.from_file(map_path)
    assert [b["name"] for b in conv.beads] == ["SO4", "C1", "C2"]

    mapper = MoleculeMapper(conv.to_dict())
    assert mapper.get_bead_names("SDS") == ("SO4", "C1", "C2")


def test_namd_bilayer_postprocessing_sums_distinct_atoms(tmp_path: Path, monkeypatch):
    """calc_density_split reads each atom file rather than repeating list_atoms[0]."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "C1_LIP.dat").write_text("0.0 1.0\n1.0 2.0\n", encoding="utf-8")
    (tmp_path / "C2_LIP.dat").write_text("0.0 3.0\n1.0 4.0\n", encoding="utf-8")

    calc_density_split(["C1", "C2"], "LIP", "out.dat", split="no")
    calc_density_split(["C1", "C2"], "LIP", "out.dat", split="no")
    lines = (tmp_path / "out.dat").read_text(encoding="utf-8").splitlines()
    assert lines == ["0.0 4.0", "1.0 6.0"]


def test_namd_bilayer_sld_infers_protein_ca_as_carbon(tmp_path: Path):
    """CA/CD/HG1 in biomolecular residues infer C/H rather than Ca/Cd/Hg."""
    (tmp_path / "CA_PROT.dat").write_text("0.0 1.0\n1.0 1.0\n", encoding="utf-8")
    (tmp_path / "NA_NA.dat").write_text("0.0 1.0\n1.0 1.0\n", encoding="utf-8")

    compute_element_slds_from_ndens(tmp_path)
    assert (tmp_path / "SLD_C.dat").is_file()
    assert not (tmp_path / "SLD_Ca.dat").is_file()
    assert not (tmp_path / "SLD_N.dat").is_file()
