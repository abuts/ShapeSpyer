import json

import pytest


@pytest.fixture
def sample_map_content():
    return """
[ molecule ]
SDS

[ martini ]
SO4 C1 C2 C3
;

[ mapping ]
charmm27 charmm36

[ atoms ]
; Terminal head group (SO4)
    1     S   SO4
    2   OS1   SO4
    3   OS2   SO4
    4   OS3   SO4
    5   OS4   SO4
    6    C1    C1
    7   H11    C1
    8   H12    C1
    9    C2    C1
   10   H21    C1
   11   H22    C1
   12    C3    C1
   13   H31    C1
   14   H32    C1
   15    C4    C1
   16   H41    C1
   17   H42    C1
   18    C5    C2
   19   H51    C2
   20   H52    C2
   21    C6    C2
   22   H61    C2
   23   H62    C2
   24    C7    C2
   25   H71    C2
   26   H72    C2
   27    C8    C2
   28   H81    C2
   29   H82    C2
   30    C9    C3
   31   H91    C3
   32   H92    C3
   33   C10    C3
   34  H101    C3
   35  H102    C3
   36   C11    C3
   37  H111    C3
   38  H112    C3
   39   C12    C3
   40  H121    C3
   41  H122    C3
   42  H123    C3
"""


@pytest.fixture
def sample_itp_content():
    return """
[ moleculetype ]
; name  nrexcl
SDS          3

[ atoms ]
; nr    type    resnr   residu  atom    cgnr    charge  mass
     1        SO4      1      SDS    SO4      1    -1.000000    32.0600   ; qtot -1.0
     2        CH2      1      SDS     C1      2     0.000000    15.9994   ; qtot  0.0
     3        CH2      1      SDS     C2      3     0.000000    15.9994   ; qtot  0.0
     4        CH3      1      SDS     C3      4     0.000000    15.9994   ; qtot  0.0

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
    return \
      {
        "SDS": {
          "residue": "SDS",
          "beads": [
            {
              "name": "SO4",
              "residue": "SDS",
              "atoms": [
                "S",
                "OS1",
                "OS2",
                "OS3",
                "OS4"
              ],
              "weights": [
                1.0,
                1.0,
                1.0,
                1.0,
                1.0
              ],
              "type": "SO4",
              "charge": -1.0,
              "mass": 32.06
            },
            {
              "name": "C1",
              "residue": "SDS",
              "atoms": [
                "C1",
                "H11",
                "H12",
                "C2",
                "H21",
                "H22",
                "C3",
                "H31",
                "H32",
                "C4",
                "H41",
                "H42"
              ],
              "weights": [
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0
              ],
              "type": "CH",  # "C1",
              "charge": 0.0,
              "mass": 15.9994
            },
            {
              "name": "C2",
              "residue": "SDS",
              "atoms": [
                "C5",
                "H51",
                "H52",
                "C6",
                "H61",
                "H62",
                "C7",
                "H71",
                "H72",
                "C8",
                "H81",
                "H82"
              ],
              "weights": [
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0
              ],
              "type": "CH",  # "C2",
              "charge": 0.0,
              "mass": 15.9994
            },
            {
              "name": "C3",
              "residue": "SDS",
              "atoms": [
                "C9",
                "H91",
                "H92",
                "C10",
                "H101",
                "H102",
                "C11",
                "H111",
                "H112",
                "C12",
                "H121",
                "H122",
                "H123"
              ],
              "weights": [
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0,
                1.0
              ],
              "type": "CH",  # "C3",
              "charge": 0.0,
              "mass": 15.9994
            }
          ],
          "bonds": [
            {
              "indx": [
                0,
                1
              ],
              "func": 1,
              "fprm": [
                0.45,
                1250.0
              ],
              "name": "SO4-C1",
              "type": "SO4-C1"
            },
            {
              "indx": [
                1,
                2
              ],
              "func": 1,
              "fprm": [
                0.48,
                1250.0
              ],
              "name": "C1-C2",
              "type": "C1-C2"
            },
            {
              "indx": [
                2,
                3
              ],
              "func": 1,
              "fprm": [
                0.48,
                1250.0
              ],
              "name": "C2-C3",
              "type": "C2-C3"
            }
          ],
          "angles": [
            {
              "indx": [
                0,
                1,
                2
              ],
              "func": 2,
              "fprm": [
                180.0,
                25.0
              ],
              "name": "SO4-C1-C2",
              "type": "SO4-C1-C2"
            },
            {
              "indx": [
                1,
                2,
                3
              ],
              "func": 2,
              "fprm": [
                180.0,
                35.0
              ],
              "name": "C1-C2-C3",
              "type": "C1-C2-C3"
            }
          ]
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
    with open(file_path, "w", encoding="utf-8") as f:
        json.dump(sample_json_content, f)
    return file_path
