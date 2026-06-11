"""Unit tests for `shapes.sim.gromacs.GromacsEngine` - the pure surface only.

`_includes`, `normalize_ion_names`, `normalize_solvent_names`, `_render_top` and
`count_residues` are pure path/text logic that needs no `gmx`, so they are tested
directly. The side-effecting tier (`add_ions` / `solvate` / `setup_equil`) invokes the
real MD engine and is deliberately left out of the suite.
"""

from pathlib import Path

import pytest

from sim_seams import make_component, make_ion, make_solvent
from shapes.sim.gromacs import GromacsEngine


def _gro_line(resid, resname, aname, atomid, x=0.1, y=0.1, z=0.1):
    return (f"{resid:>5}{resname:<5}{aname:>5}{atomid:>5}"
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}")


def _write_gro(path, atoms, box=(3.0, 3.0, 3.0)):
    """atoms: list of (resid, resname, atomname)."""
    lines = ["title", str(len(atoms))]
    for i, (resid, resname, aname) in enumerate(atoms, 1):
        lines.append(_gro_line(resid, resname, aname, i))
    a, b, c = box
    lines.append(f"{a:>10.5f}{b:>10.5f}{c:>10.5f}")
    path.write_text("\n".join(lines) + "\n")
    return path


class TestIncludes:
    def test_relative_toppar_paths(self, tmp_path):
        itp = tmp_path / "CTA.itp"; itp.touch()
        comp = make_component("CTA", [1.0], topfile=itp)
        sol_itp = tmp_path / "TIP3.itp"; sol_itp.touch()
        sol = make_solvent(topfile=sol_itp)
        incs = GromacsEngine()._includes([(comp, 60)], {}, sol)
        assert [p.as_posix() for p in incs] == ["toppar/CTA.itp", "toppar/TIP3.itp"]

    def test_order_components_then_ions_then_solvent(self, tmp_path):
        cta_itp = tmp_path / "CTA.itp"; cta_itp.touch()
        bra_itp = tmp_path / "BRA.itp"; bra_itp.touch()
        tip_itp = tmp_path / "TIP3.itp"; tip_itp.touch()
        comp = make_component("CTA", [1.0], topfile=cta_itp)
        bra = make_ion("BRA", -1.0, topfile=bra_itp)
        sol = make_solvent(topfile=tip_itp)
        incs = [p.as_posix()
                for p in GromacsEngine()._includes([(comp, 60)], {"BRA": (bra, 60)}, sol)]
        assert incs == ["toppar/CTA.itp", "toppar/BRA.itp", "toppar/TIP3.itp"]

    def test_dedup_same_resname_keep_first_no_raise(self, tmp_path):
        # two distinct *Data with the same resname (a copied *Data) -> one include, keep-first
        dup_a = tmp_path / "DUP.itp"; dup_a.touch()
        dup_b = tmp_path / "DUP2.itp"; dup_b.touch()
        tip_itp = tmp_path / "TIP3.itp"; tip_itp.touch()
        comp_a = make_component("DUP", [0.0], topfile=dup_a)
        comp_b = make_component("DUP", [0.0], topfile=dup_b)
        sol = make_solvent(topfile=tip_itp)
        incs = [p.as_posix() for p in GromacsEngine()._includes(
            [(comp_a, 1), (comp_b, 1)], {}, sol)]
        assert incs.count("toppar/DUP.itp") == 1     # keep-first, no raise
        assert "toppar/DUP2.itp" not in incs

    def test_missing_topfile_trips_presence_check(self, tmp_path):
        comp = make_component("CTA", [1.0], topfile=tmp_path / "does_not_exist.itp")
        sol_itp = tmp_path / "TIP3.itp"; sol_itp.touch()
        sol = make_solvent(topfile=sol_itp)
        with pytest.raises(FileNotFoundError):
            GromacsEngine()._includes([(comp, 1)], {}, sol)


class TestNormalizeNames:
    def test_ion_atom_name_set_to_resname(self, tmp_path):
        gro = _write_gro(tmp_path / "ions.gro",
                         [(1, "BRA", "B"), (2, "BRA", "B"), (3, "DUM", "C")])
        GromacsEngine().normalize_ion_names(gro, ions=["BRA"])
        text = gro.read_text()
        assert "BRA    BRA" in text          # atom name became the resname
        assert "DUM      C" in text          # untouched residue

    def test_solvent_renamed_to_model_convention(self, tmp_path):
        gro = _write_gro(tmp_path / "w.gro",
                         [(1, "SOL", "OW"), (1, "SOL", "HW1"), (1, "SOL", "HW2")])
        GromacsEngine().normalize_solvent_names(gro, model="TIP3")
        text = gro.read_text()
        assert "TIP3" in text and "SOL " not in text
        assert "OH2" in text and "H1" in text and "H2" in text

    def test_unknown_model_falls_back_to_resname_only(self, tmp_path):
        gro = _write_gro(tmp_path / "w.gro", [(1, "SOL", "OW")])
        GromacsEngine().normalize_solvent_names(gro, model="MYW")
        text = gro.read_text()
        assert "MYW" in text and "OW" in text   # atoms untouched for an unknown model


class TestRenderTop:
    def test_forcefield_always_present_and_table(self):
        top = GromacsEngine()._render_top(
            [Path("toppar/CTA.itp"), Path("toppar/BRA.itp"), Path("toppar/TIP3.itp")],
            title="CTA (60) with BRA (60) in TIP3",
            molecules=[("CTA", 60), ("BRA", 60), ("TIP3", 1000)])
        assert '#include "toppar/forcefield.itp"' in top
        assert '#include "toppar/CTA.itp"' in top
        assert "[ system ]" in top and "CTA (60) with BRA (60) in TIP3" in top
        assert "[ molecules ]" in top
        assert "CTA        60" in top and "TIP3       1000" in top


class TestCountResidues:
    def test_counts_by_exact_resname(self, tmp_path):
        gro = _write_gro(tmp_path / "c.gro",
                         [(1, "BRA", "BRA"), (2, "BRA", "BRA"), (3, "SOL", "OW")])
        eng = GromacsEngine()
        assert eng.count_residues(gro, "BRA") == 2
        assert eng.count_residues(gro, "SOL") == 1
        assert eng.count_residues(gro, "XXX") == 0
