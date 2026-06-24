from typing import Any
import json
import pytest

from shapes.basics.input import InputParser


class TestInputParser:
    @pytest.mark.parametrize(
        "input_string, expected",
        [
            ("[50,50]", [[50.0, 50.0]]),
            ("[50,50]:[20,20]", [[50.0, 50.0], [20.0, 20.0]]),
            ("[10,2]   :5,10    :12,30, 15", [[10, 2], [5, 10], [12, 30, 15]]),
            (
                "[10,2]   :[5,10    ]:12,30, 15",
                [[10, 2], [5, 10], [12, 30, 15]],
            ),
            ("[1,2][3,4][1]", [[1, 2], [3, 4], [1]]),
            ("[1,2],[3,4],[1]", [[1, 2], [3, 4], [1]]),
        ],
    )
    def test_list_of_list_of_floats(self, input_string: str, expected: list[Any]):
        assert expected == InputParser.list_of_list_of_floats(input_string)

    @pytest.mark.parametrize(
        "input_string, expected",
        [
            ("[50,50]", ["50", "50"]),
            ("(50 ,50   )", ["50", "50"]),
            ("    50,  50", ["50", "50"]),
        ],
    )
    def test_list_of_strings(self, input_string: str, expected: list[Any]):
        assert expected == InputParser.list_of_strings(input_string)

    @pytest.mark.parametrize(
        "input_string, expected",
        [
            ("[50,50]", [50, 50]),
            ("(50 ,50   )", [50, 50]),
            ("    50,  50", [50, 50]),
        ],
    )
    def test_list_of_ints(self, input_string: str, expected: list[Any]):
        assert expected == InputParser.list_of_ints(input_string)

    @pytest.mark.parametrize(
        "input_string, expected",
        [
            ("[50,-50]", [50, 50]),
            ("(-50 ,50   )", [50, 50]),
            ("    50,  -50", [50, 50]),
        ],
    )
    def test_list_of_abs_ints(self, input_string: str, expected: list[Any]):
        assert expected == InputParser.list_of_abs_ints(input_string)

    @pytest.mark.parametrize(
        "input_string, expected",
        [
            ("[50,-50]", [50.0, -50.0]),
            ("(-5.05 ,5.986892   )", [-5.05, 5.986892]),
            ("    50,  -50.01", [50.0, -50.01]),
        ],
    )
    def test_list_of_floats(self, input_string: str, expected: list[Any]):
        assert expected == InputParser.list_of_floats(input_string)

    def test_cli_overrides_prot_json(self, tmp_path):
        placement_json = tmp_path / "protein_placement.json"

        placement_json.write_text(
            json.dumps(
                {
                    "structure": "json_protein.pdb",
                    "theta": 90.0,
                    "phi": 0.0,
                    "zshift": 0.0,
                    "protein_lipid_ratio": 0.02,
                    "footprint": "circle",
                }
            ),
            encoding="utf-8",
        )

        opts = InputParser().parseCLI(
            [
                "shape",
                "-i",
                "input.pdb",
                "-o",
                "out",
                "-s",
                "bilayer",
                "--prot-json",
                str(placement_json),
                "--prot",
                "cli_protein.pdb",
                "--theta",
                "45",
                "--alpha",
                "30",
                "--prot-zshift",
                "2.0",
                "--prot-lipid-ratio",
                "0.01",
                "--prot-footprint",
                "box",
            ]
        )

        assert opts.input.protein_placement_json == str(placement_json)
        assert opts.input.protein_files == ["cli_protein.pdb"]
        assert opts.angle.theta == 45.0
        assert opts.angle.alpha == 30.0
        assert opts.input.protein_zshift == 2.0
        assert opts.input.protein_lipid_ratio == 0.01
        assert opts.input.protein_footprint == "box"    