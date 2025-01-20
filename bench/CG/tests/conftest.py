import pytest
import json
from pathlib import Path


@pytest.fixture
def sample_map_content():
    return """
[molecule]
SDS

[atoms]
1  A1  S  OS1
2  A2  S  OS2
3  A3  S  OS3
"""


@pytest.fixture
def sample_itp_content():
    return """
[ moleculetype ]
; name	nrexcl
SDS	     3

[ atoms ]
; nr	type	resnr	residu	atom	cgnr	charge	mass
     1        SO4      1      SDS      S      1    -1.000000    32.0600   ; qtot -1.0
     2        CH2      1      SDS    OS1      2     0.000000    15.9994   ; qtot  0.0
     3        CH2      1      SDS    OS2      3     0.000000    15.9994   ; qtot  0.0
     4        CH3      1      SDS    OS3      4     0.000000    15.9994   ; qtot  0.0

[ bonds ]
; i  j  funct  alias
  1  2  1      0.450  1250.0
  2  3  1      0.480  1250.0
  3  4  1      0.480  1250.0

[ angles ]
; i  j  k  funct  alias
  1  2  3  2      180.000    25.0
  2  3  4  2      180.000    35.0
"""


@pytest.fixture
def sample_json_content():
    return {
        "RES1": {
            "residue": "RES1",
            "beads": [
                {
                    "name": "B1",
                    "residue": "RES1",
                    "atoms": ["A1", "A2"],
                    "weights": [0.6666666666666666, 0.3333333333333333],
                    "type": "C1",
                    "charge": 0.5,
                    "mass": 72.0,
                },
                {
                    "name": "B2",
                    "residue": "RES1",
                    "atoms": ["A1", "A3"],
                    "weights": [0.5, 0.5],
                    "type": "C2",
                    "charge": -0.5,
                    "mass": 72.0,
                },
            ],
            "bonds": [["B1", "B2", 1, "1"]],
            "angles": [["B1", "B2", "B1", 2, "2"]],
        }
    }


@pytest.fixture
def sample_map_file(tmp_path, sample_map_content):
    file_path = tmp_path / "sample.map"
    file_path.write_text(sample_map_content)
    return file_path


@pytest.fixture
def sample_itp_file(tmp_path, sample_itp_content):
    file_path = tmp_path / "sample.itp"
    file_path.write_text(sample_itp_content)
    return file_path


@pytest.fixture
def sample_json_file(tmp_path, sample_json_content):
    file_path = tmp_path / "sample.json"
    with open(file_path, "w") as f:
        json.dump(sample_json_content, f)
    return file_path
