from pathlib import Path
import importlib.util
import sys
from unittest.mock import patch


def test_lipid_water_residue_overflow(tmp_path, monkeypatch):
    import numpy as np
    from scripts import namd_solvate as module
    from scripts.namd_setup_psf import parse_pdb

    monkeypatch.chdir(tmp_path)
    module.append_water(
        10000, np.full(3, 100.0), np.full(3, 10.0),
        np.full(3, 10), {i: [] for i in range(1000)},
        np.zeros(3), "unused.pdb", 17152, np.zeros(3),
    )
    atoms = parse_pdb("solvated.pdb", lipid_names={"POPC"})
    assert len(atoms) == 3
    assert {a["resid"] for a in atoms} == {1}
    assert {a["segment"] for a in atoms} == {"WT2"}
    assert len({a["index"] for a in atoms}) == 3


def test_neutral_zero_salt_writes_output(tmp_path, monkeypatch):
    script = Path(__file__).resolve().parents[2] / "scripts" / "namd_solvate.py"
    spec = importlib.util.spec_from_file_location("namd_solvate", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    monkeypatch.chdir(tmp_path)

    input_pdb = tmp_path / "input.pdb"
    input_pdb.write_text(
        "ATOM      1  C1  POPC    1       0.000   0.000   0.000\n"
    )
    input_psf = tmp_path / "input.psf"
    input_psf.write_text("PSF\n")

    options = {
        "--inp": f"{input_pdb},{input_psf}",
        "--layer_type": "bilayer",
        "--out": "output.pdb",
        "--zlayer": "20.0",
        "--saltconc": "0.0",
        "--cation": "NA",
        "--anion": "CL",
    }

    def fake_append_water(*_args):
        with (tmp_path / "solvated.pdb").open("a", encoding="utf-8") as handle:
            handle.write("ATOM      2  OH2 TIP3    1       0.000   0.000  10.000\n")

    with (
        patch.object(module, "parse_args", return_value=options),
        patch.object(module, "get_pdb_bounds", return_value=(
            -10, 10, -10, 10, -5, 5, [], [], [], 1
        )),
        patch.object(module, "append_water", side_effect=fake_append_water),
        patch.object(module, "get_charge", return_value=0),
        patch.object(module, "math") as mock_math,
    ):
        mock_math.ceil.return_value = 0
        module.main()

    assert (tmp_path / "output.pdb").exists()
    assert "POPC" in (tmp_path / "output.pdb").read_text()


def test_translated_bilayer_places_water(tmp_path, monkeypatch):
    import numpy as np

    script = Path(__file__).resolve().parents[2] / "scripts" / "namd_solvate.py"
    spec = importlib.util.spec_from_file_location("namd_solvate", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    monkeypatch.chdir(tmp_path)

    pdb = tmp_path / "translated.pdb"
    pdb.write_text(
        "ATOM      1  C1  POPC    1     100.000 100.000 100.000\n"
    )
    psf = tmp_path / "translated.psf"
    psf.write_text("PSF\n")

    options = {
        "--inp": f"{pdb},{psf}",
        "--layer_type": "bilayer",
        "--out": "output.pdb",
        "--zlayer": "5.0",
        "--saltconc": "0.0",
        "--cation": "NA",
        "--anion": "CL",
    }

    water_positions = []

    def record_water(molecule_added, L, Lx, Ncell, lc, xyz0, outfile, len_pdb, origin):
        water_positions.append(np.asarray(xyz0).copy())
        raise StopIteration

    with (
        patch.object(module, "parse_args", return_value=options),
        patch.object(module, "get_pdb_bounds", return_value=(
            90, 110, 90, 110, 95, 105, [], [], [], 1
        )),
        patch.object(module, "append_water", side_effect=record_water),
        patch.object(module, "get_charge", return_value=0),
        patch.object(module.np.random, "random", return_value=np.array([0.5, 0.5, 0.8])),
    ):
        try:
            module.main()
        except StopIteration:
            pass

    assert water_positions, "No water was placed around the translated bilayer"
    assert all(90 <= xyz[0] <= 110 and 90 <= xyz[1] <= 110
               for xyz in water_positions)


def test_append_water_translated_grid(tmp_path, monkeypatch):
    import numpy as np

    script = Path(__file__).resolve().parents[2] / "scripts" / "namd_solvate.py"
    spec = importlib.util.spec_from_file_location("namd_solvate", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    monkeypatch.chdir(tmp_path)
    (tmp_path / "toppar").mkdir()
    (tmp_path / "toppar" / "singlewat.pdb").write_text(
        "ATOM      1  OH2 TIP3    1       0.000   0.000   0.000\n"
        "ATOM      2  H1  TIP3    1       0.957   0.000   0.000\n"
        "ATOM      3  H2  TIP3    1      -0.240   0.927   0.000\n"
    )

    L = np.array([20.0, 20.0, 20.0])
    Ncell = np.array([8, 8, 8])
    Lx = L / Ncell
    origin = np.array([100.0, 100.0, 100.0])
    lc = {i: [] for i in range(int(np.prod(Ncell)))}

    module.append_water(
        1, L, Lx, Ncell, lc,
        np.array([100.0, 100.0, 106.0]),
        "output.pdb", 1, origin,
    )

    occupied = {i for i, atoms in lc.items() if atoms}
    assert occupied, "Water atoms were not registered in the grid"
    expected_cell = module.gridnum2id(np.array([4, 4, 6]), Ncell)
    assert expected_cell in occupied, "Water oxygen assigned to incorrect grid cell"
    assert 0 in lc[expected_cell], "Water oxygen missing from expected cell"
    assert all(0 <= i < len(lc) for i in occupied)
    assert (tmp_path / "solvated.pdb").exists()
