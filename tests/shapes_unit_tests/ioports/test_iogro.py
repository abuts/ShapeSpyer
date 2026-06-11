"""Unit tests for `shapes.ioports.iogro`.

Currently covers `groFile`'s convenience reads - `molecule_counts` /
`count_residues` / `cell_volume_nm3`, thin reductions over `readInMolsTot` +
`CellParameters.volume()`. They give the `sim` plan exact-resname molecule counts
(replacing the bash `grep -c` substring miscount) and the cell volume for the
molarity math, without re-implementing the read.
"""

from shapes.ioports.iogro import groFile


def _gro_line(resid, resname, atomname, atomid, x, y, z):
    # GRO fixed columns: resid[0:5] resname[5:10] atomname[10:15] atomid[15:20] coords[20:]
    return (
        f"{resid:>5}{resname:<5}{atomname:>5}{atomid:>5}"
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}"
    )


def _write_gro(tmp_path, atoms, box, title="test", name="sys.gro"):
    """atoms: list of (resid, resname, atomname); box: (a, b, c) in nm."""
    lines = [title, str(len(atoms))]
    for i, (resid, resname, atomname) in enumerate(atoms, 1):
        x = 0.1 * i
        lines.append(_gro_line(resid, resname, atomname, i, x, 0.1, 0.1))
    a, b, c = box
    lines.append(f"{a:>10.5f}{b:>10.5f}{c:>10.5f}")
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n")
    return path


class TestGroFileMoleculeCounts:
    def test_exact_per_resname_counts(self, tmp_path):
        atoms = [
            (1, "CTA", "C1"), (1, "CTA", "N1"),   # 1 CTA molecule (2 atoms)
            (2, "CTA", "C1"), (2, "CTA", "N1"),   # 1 CTA molecule
            (3, "BRA", "BR"),                      # 1 BRA molecule (1 atom)
            (4, "SOL", "OW"), (4, "SOL", "HW1"), (4, "SOL", "HW2"),  # 1 SOL
        ]
        gro = _write_gro(tmp_path, atoms, box=(2.0, 3.0, 4.0))
        counts = groFile(str(gro)).molecule_counts
        assert counts == {"CTA": 2, "BRA": 1, "SOL": 1}

    def test_non_contiguous_species_merge(self, tmp_path):
        # BRA appears in two separate runs (resids 1-2, then 5) -> one merged count of 3
        atoms = [
            (1, "BRA", "BR"),
            (2, "BRA", "BR"),
            (3, "SOL", "OW"), (3, "SOL", "HW1"), (3, "SOL", "HW2"),
            (4, "SOL", "OW"), (4, "SOL", "HW1"), (4, "SOL", "HW2"),
            (5, "BRA", "BR"),
        ]
        gro = _write_gro(tmp_path, atoms, box=(2.0, 2.0, 2.0))
        counts = groFile(str(gro)).molecule_counts
        assert counts == {"BRA": 3, "SOL": 2}

    def test_caches_one_read_across_accessors(self, tmp_path):
        atoms = [(1, "NAT", "NA"), (2, "NAT", "NA")]
        gro = _write_gro(tmp_path, atoms, box=(1.0, 1.0, 1.0))
        g = groFile(str(gro))
        # both accessors return consistent results from a single cached scan
        assert g.molecule_counts == {"NAT": 2}
        assert g.cell_volume_nm3 == 1.0


class TestGroFileCountResidues:
    def test_present_species(self, tmp_path):
        atoms = [(1, "SOL", "OW"), (1, "SOL", "HW1"),
                 (2, "SOL", "OW"), (2, "SOL", "HW1")]
        gro = _write_gro(tmp_path, atoms, box=(2.0, 2.0, 2.0))
        assert groFile(str(gro)).count_residues("SOL") == 2

    def test_absent_species_is_zero(self, tmp_path):
        atoms = [(1, "SOL", "OW")]
        gro = _write_gro(tmp_path, atoms, box=(2.0, 2.0, 2.0))
        assert groFile(str(gro)).count_residues("CLA") == 0

    def test_exact_resname_no_substring_conflation(self, tmp_path):
        # "NA" must not be conflated with "NAT" (the bash grep -c caveat)
        atoms = [
            (1, "NA", "NA"),
            (2, "NAT", "NA"),
            (3, "NAT", "NA"),
        ]
        gro = _write_gro(tmp_path, atoms, box=(2.0, 2.0, 2.0))
        g = groFile(str(gro))
        assert g.count_residues("NA") == 1
        assert g.count_residues("NAT") == 2


class TestGroFileCellVolume:
    def test_orthorhombic_volume(self, tmp_path):
        atoms = [(1, "SOL", "OW")]
        gro = _write_gro(tmp_path, atoms, box=(2.0, 3.0, 4.0))
        assert groFile(str(gro)).cell_volume_nm3 == 24.0

    def test_cubic_volume(self, tmp_path):
        atoms = [(1, "SOL", "OW")]
        gro = _write_gro(tmp_path, atoms, box=(2.5, 2.5, 2.5))
        assert groFile(str(gro)).cell_volume_nm3 == 2.5 ** 3
