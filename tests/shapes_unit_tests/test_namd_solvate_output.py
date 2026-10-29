from pathlib import Path
import importlib.util
import sys
from unittest.mock import patch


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

    with (
        patch.object(module, "parse_args", return_value=options),
        patch.object(module, "get_pdb_bounds", return_value=(
            -10, 10, -10, 10, -5, 5, [], [], [], 1
        )),
        patch.object(module, "append_water"),
        patch.object(module, "get_charge", return_value=0),
    ):
        module.main()

    assert (tmp_path / "output.pdb").exists()
    assert "POPC" in (tmp_path / "output.pdb").read_text()
