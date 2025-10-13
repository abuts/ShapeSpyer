from typing import Any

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
