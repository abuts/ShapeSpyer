import pytest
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


def test_cg_config_map_pdb(tmp_path, sample_map_file,):
    input_file = tmp_path / "input.pdb"
    output_file = tmp_path / "output.pdb"
    # Write a valid PDB file
    pdb_content = """REMARK   Test PDB File
ATOM      1  A1  SDS A   1       1.000   2.000   3.000  1.00  0.00           N  
ATOM      2  A2  SDS A   1       4.000   5.000   6.000  1.00  0.00           C  
ATOM      3  A3  SDS A   1       7.000   8.000   9.000  1.00  0.00           O  
END"""    
    input_file.write_text(pdb_content)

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
