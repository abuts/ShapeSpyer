"""Characterization tests for shapes.ioports and shapes.models.topology."""

from pathlib import Path

import pytest

from shapes.ioports.ioxyz import read_mol_xyz, write_mol_xyz
from shapes.models.topology import parse_itp_file, parse_psf_file


def test_read_mol_xyz_reads_standard_4_column_xyz(tmp_path: Path):
    """Verify standard 4-column XYZ parsing with coordinate scaling."""
    xyz_path = tmp_path / "sample.xyz"
    xyz_path.write_text(
        "2\n"
        "comment line\n"
        "C   1.0   2.0   3.0\n"
        "O  -1.0   0.0   4.0\n",
        encoding="utf-8",
    )

    atms = []
    axyz = []
    ok = read_mol_xyz(str(xyz_path), atms, axyz, lenscale=0.1)
    assert ok is True
    assert atms == ["C", "O"]
    assert axyz[0] == pytest.approx([0.1, 0.2, 0.3])
    assert axyz[1] == pytest.approx([-0.1, 0.0, 0.4])


def test_write_mol_xyz_writes_expected_header_and_atom_count(tmp_path: Path):
    """Verify write_mol_xyz creates an XYZ file with atom count and lines."""
    xyz_path = tmp_path / "out.xyz"
    ok = write_mol_xyz(
        str(xyz_path),
        ["generated"],
        ["C1"],
        [[1.0, 2.0, 3.0]],
        resname="MOL",
        resid=1,
    )
    assert ok is True
    lines = xyz_path.read_text(encoding="utf-8").splitlines()
    assert lines[0].strip() == "1"
    assert lines[1].strip() == "generated"
    assert "C1" in lines[2]


def test_parse_itp_and_psf_single_residue():
    """Verify basic single-residue ITP and PSF topology content parsing."""
    itp_content = (
        "[ moleculetype ]\n"
        "LIP 3\n"
        "[ atoms ]\n"
        "1 C1 1 LIP C1 1 0.0 12.011\n"
        "2 C2 1 LIP C2 2 0.0 12.011\n"
        "[ bonds ]\n"
        "1 2 1 0.15 1000.0\n"
    )
    itp_data = parse_itp_file(itp_content)
    assert [a["name"] for a in itp_data["atoms"]] == ["C1", "C2"]
    assert [b["indx"] for b in itp_data["bonds"]] == [(0, 1)]

    psf_content = (
        "PSF\n\n"
        "       1 !NTITLE\n"
        " REMARKS test\n\n"
        "       2 !NATOM\n"
        "       1 A    1    LIP  C1   CT2    0.000000       12.0110           0\n"
        "       2 A    1    LIP  C2   CT2    0.000000       12.0110           0\n\n"
        "       1 !NBOND: bonds\n"
        "       1       2\n"
    )
    psf_data = parse_psf_file(psf_content)
    assert [a["name"] for a in psf_data["atoms"]] == ["C1", "C2"]
    assert [b["indx"] for b in psf_data["bonds"]] == [(0, 1)]
