import json
import math
import shutil
from pathlib import Path

import pytest

from scripts.namd_setup_from_apl import (
    apl_from_dmin,
    dmin_from_apl,
    main,
    read_recommendations,
    setup_tag,
)

TEMPLATE_PDB = (
    Path(__file__).resolve().parents[1]
    / "fixtures"
    / "lipids"
    / "DSPC_single.pdb"
)


def make_recommendations(tmp_path: Path, records: list[dict]) -> Path:
    """Write a recommendations artifact and return its path."""
    payload = {
        "schema_version": 1,
        "source_summary": str(tmp_path / "chi_summary_all_pressures.csv"),
        "recommendations": records,
    }

    rec_file = tmp_path / "apl_recommendations.json"
    rec_file.write_text(json.dumps(payload), encoding="utf-8")

    return rec_file


def make_record(pressure: int, apl: float) -> dict:
    """Build one recommendation entry."""
    return {
        "pressure_mNm": pressure,
        "target_apl_A2": apl,
        "bracket_low_A2": apl - 1.0,
        "bracket_high_A2": apl + 1.0,
        "discrete_apl_A2": apl + 0.5,
        "discrete_sum_chi": 34.0,
        "strategy": "refine_bracket",
        "candidate_id": None,
    }


def make_template(tmp_path: Path) -> Path:
    """Extract a single DSPC molecule from the bundled monolayer example."""
    atoms = []
    for line in TEMPLATE_PDB.read_text(encoding="utf-8").splitlines(keepends=True):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[22:26].strip() == "1":
            atoms.append(line)
        elif atoms:
            break

    template = tmp_path / "DSPC_single.pdb"
    template.write_text("".join(atoms) + "END\n", encoding="utf-8")

    return template


def test_dmin_matches_area_per_lipid():
    """The lattice spacing is the square root of the APL, in nm."""
    assert dmin_from_apl(100.0) == pytest.approx(1.0)
    assert dmin_from_apl(48.7853184830118) == pytest.approx(math.sqrt(48.7853184830118) / 10.0)


def test_apl_round_trips_through_dmin():
    """Rounding dmin keeps the APL accurate well below 0.01 A^2."""
    for apl in (43.6, 47.959312071247744, 51.73897317222892, 60.0):
        assert apl_from_dmin(dmin_from_apl(apl)) == pytest.approx(apl, abs=1.0e-3)


def test_non_positive_apl_is_rejected():
    """A non-physical APL cannot be turned into a lattice spacing."""
    with pytest.raises(ValueError, match="must be positive"):
        dmin_from_apl(0.0)


def test_setup_tag_is_filesystem_safe():
    """Tags carry pressure and APL without dots."""
    assert setup_tag(40, 48.7853184830118) == "p40_apl48p79"


def test_unknown_schema_version_is_rejected(tmp_path):
    """Only schema_version 1 is understood."""
    rec_file = tmp_path / "bad.json"
    rec_file.write_text(json.dumps({"schema_version": 2}), encoding="utf-8")

    with pytest.raises(ValueError, match="schema_version"):
        read_recommendations(rec_file, [])


def test_pressure_filter_selects_a_subset(tmp_path):
    """Only the requested pressures are kept."""
    rec_file = make_recommendations(
        tmp_path, [make_record(20, 51.7), make_record(40, 48.8)]
    )

    _, records = read_recommendations(rec_file, [40])

    assert [record["pressure_mNm"] for record in records] == [40]


def test_unknown_pressure_filter_is_rejected(tmp_path):
    """Asking for a pressure that was never fitted is an error."""
    rec_file = make_recommendations(tmp_path, [make_record(20, 51.7)])

    with pytest.raises(ValueError, match="are present"):
        read_recommendations(rec_file, [40])


def test_setups_are_generated_per_pressure(tmp_path, monkeypatch):
    """Each recommendation yields a shape YAML and a NAMD preparation script."""
    rec_file = make_recommendations(
        tmp_path, [make_record(40, 48.7853184830118), make_record(20, 51.73897317222892)]
    )
    template = make_template(tmp_path)
    outdir = tmp_path / "setups"

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(
        "sys.argv",
        [
            "namd-setup-from-apl",
            "--rec", str(rec_file),
            "--template", str(template),
            "--resname", "DSPC",
            "--nside", "10",
            "--outdir", str(outdir),
        ],
    )

    main()

    manifest = json.loads((outdir / "setup_manifest.json").read_text(encoding="utf-8"))

    # setups are ordered by ascending pressure
    assert [setup["pressure_mNm"] for setup in manifest["setups"]] == [20, 40]

    setup = manifest["setups"][1]
    assert setup["dmin_nm"] == pytest.approx(0.698465, abs=1.0e-6)
    assert setup["actual_apl_A2"] == pytest.approx(48.7853184830118, abs=1.0e-3)
    assert setup["lipids_per_monolayer"] == 100
    assert setup["constant_area"] == "yes"

    setup_dir = outdir / setup["directory"]
    assert (setup_dir / "inp" / template.name).is_file()

    shape_yaml = (setup_dir / setup["shape_yaml"]).read_text(encoding="utf-8")
    assert "stype: monolayer" in shape_yaml
    assert "- 0.698465" in shape_yaml

    run_script = (setup_dir / setup["run_script"]).read_text(encoding="utf-8")
    assert f"--dmin={setup['dmin_nm']}" in run_script
    assert "namd-setup-psf" in run_script
    assert "namd-solvate" in run_script
    assert "namd-setup-equil" in run_script
    assert "--constant_area yes" in run_script

    assert (outdir / "run_all.sh").is_file()


def test_existing_setup_is_protected(tmp_path, monkeypatch):
    """Regenerating over an existing setup requires --force."""
    rec_file = make_recommendations(tmp_path, [make_record(40, 48.7853184830118)])
    template = make_template(tmp_path)
    outdir = tmp_path / "setups"

    argv = [
        "namd-setup-from-apl",
        "--rec", str(rec_file),
        "--template", str(template),
        "--outdir", str(outdir),
    ]

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("sys.argv", argv)
    main()

    with pytest.raises(FileExistsError, match="--force"):
        main()

    monkeypatch.setattr("sys.argv", [*argv, "--force"])
    main()

    manifest = json.loads((outdir / "setup_manifest.json").read_text(encoding="utf-8"))
    assert not Path(manifest["source_recommendations"]).is_absolute()
    assert not Path(manifest["template"]).is_absolute()
    setup = manifest["setups"][0]
    run_script = (outdir / setup["directory"] / setup["run_script"]).read_bytes()
    assert b"\r\n" not in run_script

    shutil.rmtree(outdir)
