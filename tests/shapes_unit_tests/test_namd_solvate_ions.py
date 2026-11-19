from pathlib import Path
import importlib.util
import pytest

script = Path(__file__).resolve().parents[2] / "scripts" / "namd_solvate.py"
spec = importlib.util.spec_from_file_location("namd_solvate", script)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


@pytest.mark.parametrize(
    "concentration,waters,expected",
    [
        (0.15, 11379, (31, 31)),
        (0.0, 11379, (0, 0)),
        (0.15, 0, (0, 0)),
        (0.15, 5550, (15, 15)),
    ],
)
def test_water_based_salt_concentration(concentration, waters, expected):
    assert module.calculate_n_ions_from_water(
        concentration, waters
    ) == expected


def test_negative_salt_concentration_rejected():
    with pytest.raises(ValueError):
        module.calculate_n_ions_from_water(-0.15, 1000)


def test_ion_replacement_preserves_pdb_structure(tmp_path):
    pdb_in = tmp_path / "waters.pdb"
    pdb_out = tmp_path / "ionized.pdb"

    lines = [
        f"ATOM  {1:5d} {'C1':>4s} {'POPC':>4s} {1:4d}    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}"
        f"{1.0:6.2f}{0.0:6.2f}      {'POPC':<4s}\n"
    ]

    oxygen_positions = []

    for i in range(1, 11):
        x = float(i * 3)
        oxygen_positions.append((x, 0.0, 10.0))

        for atom_name, dx in (
            ("OH2", 0.0),
            ("H1", 0.9),
            ("H2", -0.2),
        ):
            lines.append(
                f"ATOM  {len(lines)+1:5d} {atom_name:>4s} "
                f"{'TIP3':>4s} {i:4d}    "
                f"{x+dx:8.3f}{0.0:8.3f}{10.0:8.3f}"
                f"{1.0:6.2f}{0.0:6.2f}      {'W':<4s}\n"
            )

    pdb_in.write_text("".join(lines))

    module.replace_water_with_ions(
        2, 1, str(pdb_in), str(pdb_out),
        cation="SOD", anion="CLA",
    )

    atoms = [
        line for line in pdb_out.read_text().splitlines()
        if line.startswith("ATOM")
    ]

    residues = [line[17:21].strip() for line in atoms]
    ions = [
        line for line in atoms
        if line[17:21].strip() in {"SOD", "CLA"}
    ]

    assert residues.count("POPC") == 1
    assert residues.count("TIP3") == 21
    assert residues.count("SOD") == 2
    assert residues.count("CLA") == 1
    assert len(atoms) == 25

    # All ion coordinates must correspond to original water oxygens.
    ion_positions = [
        tuple(float(line[j:j+8]) for j in (30, 38, 46))
        for line in ions
    ]
    assert len(set(ion_positions)) == 3
    assert all(pos in oxygen_positions for pos in ion_positions)

    # Atom serial numbers must be unique and consecutive.
    assert [int(line[6:11]) for line in atoms] == list(range(1, 26))

    # All ions must have CHARMM-compatible names and segment IDs.
    assert all(line[72:76].strip() == "IONS" for line in ions)
    assert len({int(line[22:26]) for line in ions}) == 3

from unittest.mock import patch


@pytest.mark.parametrize(
    "charge,expected",
    [
        (-3, (3, 0)),
        (+2, (0, 2)),
        (0, (0, 0)),
    ],
)
def test_zero_salt_neutralisation(tmp_path, monkeypatch, charge, expected):
    monkeypatch.chdir(tmp_path)

    pdb = tmp_path / "input.pdb"
    pdb.write_text(
        "ATOM      1   C1 POPC    1       0.000   0.000   0.000\n"
    )

    psf = tmp_path / "input.psf"
    psf.write_text("PSF\n")

    options = {
        "--inp": f"{pdb},{psf}",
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
        patch.object(module, "get_charge", return_value=charge),
        patch.object(module, "math") as mock_math,
        patch.object(module, "replace_water_with_ions") as replace_ions,
    ):
        mock_math.ceil.return_value = 0
        module.main()

    if charge == 0:
        replace_ions.assert_not_called()
        assert (tmp_path / "output.pdb").exists()
    else:
        replace_ions.assert_called_once()
        args = replace_ions.call_args.args
        assert args[:2] == expected

@pytest.mark.parametrize(
    "charge,expected",
    [
        (-3, (18, 15)),
        (+2, (15, 17)),
        (0, (15, 15)),
    ],
)
def test_salt_and_neutralisation_together(
    tmp_path, monkeypatch, charge, expected
):
    monkeypatch.chdir(tmp_path)

    pdb = tmp_path / "input.pdb"
    pdb.write_text(
        "ATOM      1   C1 POPC    1       0.000   0.000   0.000\n"
    )

    psf = tmp_path / "input.psf"
    psf.write_text("PSF\n")

    options = {
        "--inp": f"{pdb},{psf}",
        "--layer_type": "bilayer",
        "--out": "output.pdb",
        "--zlayer": "20.0",
        "--saltconc": "0.15",
        "--cation": "NA",
        "--anion": "CL",
    }

    with (
        patch.object(module, "parse_args", return_value=options),
        patch.object(module, "get_pdb_bounds", return_value=(
            -10, 10, -10, 10, -5, 5, [], [], [], 1
        )),
        patch.object(module, "get_charge", return_value=charge),
        patch.object(
            module, "calculate_n_ions_from_water",
            return_value=(15, 15),
        ),
        patch.object(module, "math") as mock_math,
        patch.object(module, "replace_water_with_ions") as replace_ions,
    ):
        mock_math.ceil.return_value = 0
        module.main()

    replace_ions.assert_called_once()

    args = replace_ions.call_args.args
    assert args[:2] == expected
