import pytest
from pathlib import Path
from shapes.cgmap.cg_config import main
from unittest.mock import patch


def test_cg_config_json(tmp_path, sample_json_file):
    input_file = tmp_path / "input.gro"
    output_file = tmp_path / "output.gro"

    # Write a valid .gro file
    gro_content = """Test GRO File
    3
    1RES1  A1    1   1.0   2.0   3.0
    1RES1  A2    2   4.0   5.0   6.0
    1RES1  A3    3   7.0   8.0   9.0
    10.0 10.0 10.0
    """
    input_file.write_text(gro_content)

    with patch(
        "sys.argv",
        [
            "cg_config.py",
            str(input_file),
            str(output_file),
            "--json",
            str(sample_json_file),
        ],
    ):
        main()

    assert output_file.exists()


def test_cg_config_map_itp(tmp_path, sample_map_file, sample_itp_file):
    input_file = tmp_path / "input.gro"
    output_file = tmp_path / "output.gro"

    # Write a valid .gro file
    gro_content = """Test GRO File
    3
    1SDS  A1    1   1.0   2.0   3.0
    1SDS  A2    2   4.0   5.0   6.0
    1SDS  A3    3   7.0   8.0   9.0
    10.0 10.0 10.0
    """
    input_file.write_text(gro_content)

    with patch(
        "sys.argv",
        [
            "cg_config.py",
            str(input_file),
            str(output_file),
            "--map",
            str(sample_map_file),
            "--itp",
            str(sample_itp_file),
        ],
    ):
        main()

    assert output_file.exists()


def test_cg_config_map_only(tmp_path, sample_map_file):
    input_file = tmp_path / "input.gro"
    output_file = tmp_path / "output.gro"

    # Write a valid .gro file
    gro_content = """Test GRO File
    3
    1SDS  A1    1   1.0   2.0   3.0
    1SDS  A2    2   4.0   5.0   6.0
    1SDS  A3    3   7.0   8.0   9.0
    10.0 10.0 10.0
    """
    input_file.write_text(gro_content)

    with patch(
        "sys.argv",
        [
            "cg_config.py",
            str(input_file),
            str(output_file),
            "--map",
            str(sample_map_file),
        ],
    ):
        main()

    assert output_file.exists()


def test_cg_config_invalid_args():
    with patch("sys.argv", ["cg_config.py"]), pytest.raises(SystemExit):
        main()
