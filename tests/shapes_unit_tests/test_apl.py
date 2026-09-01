import json
import sys
from types import SimpleNamespace

import numpy as np
import pytest

import scripts.calculate_apl as apl_module
from scripts.calculate_apl import (
    calculate_apl,
    count_lipids,
    identify_lipids,
    leaflet_composition,
    parse_args,
    parse_lipid_aliases,
    save_results,
    split_leaflets,
)
from shapes.ioports.ioframe import CellParameters
from shapes.ioports.iotraj import DCDTrajectory


def make_trajectory(
    cells: list[CellParameters],
) -> DCDTrajectory:
    """Create a small in-memory trajectory for testing."""
    trajectory = DCDTrajectory.__new__(DCDTrajectory)

    trajectory._frames = [
        SimpleNamespace(cell_params=cell)
        for cell in cells
    ]

    trajectory._is_cell_var = True
    trajectory._fio = None

    return trajectory


def test_cell_evolution_orthorhombic() -> None:
    cells = [
        CellParameters(
            a=10.0,
            b=20.0,
            c=30.0,
            gamma=90.0,
            stime=0.0,
        )
    ]

    trajectory = make_trajectory(cells)
    evolution = trajectory.get_cell_evolution()

    np.testing.assert_allclose(
        evolution["cell_ab"],
        [200.0],
    )


def test_cell_evolution_tilted_cell() -> None:
    cells = [
        CellParameters(
            a=10.0,
            b=20.0,
            c=30.0,
            gamma=30.0,
            stime=1.0,
        )
    ]

    trajectory = make_trajectory(cells)
    evolution = trajectory.get_cell_evolution()

    np.testing.assert_allclose(
        evolution["cell_ab"],
        [100.0],
    )


def test_calculate_apl_with_frame_selection() -> None:
    cells = [
        CellParameters(
            a=value,
            b=10.0,
            c=20.0,
            stime=float(index),
        )
        for index, value in enumerate(
            [10.0, 12.0, 14.0, 16.0]
        )
    ]

    trajectory = make_trajectory(cells)

    results = calculate_apl(
        trajectory,
        lipid_count=2,
        start=1,
        stop=4,
        stride=2,
    )

    np.testing.assert_array_equal(
        results["frame"],
        [1, 3],
    )

    np.testing.assert_allclose(
        results["apl_A2"],
        [60.0, 80.0],
    )

    assert results["mean_apl_A2"] == pytest.approx(70.0)
    assert results["frame_count"] == 2


def test_count_lipids_from_reference(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    residues = [
        SimpleNamespace(name="DSPC"),
        SimpleNamespace(name="DSPC"),
        SimpleNamespace(name="TIP3"),
        SimpleNamespace(name="SOD"),
    ]

    mock_reference = SimpleNamespace(
        topology=SimpleNamespace(residues=residues)
    )

    monkeypatch.setattr(
        apl_module.md,
        "load",
        lambda _filename: mock_reference,
    )

    assert count_lipids(
        "system.pdb",
        ["DSPC"],
    ) == 2


def test_split_asymmetric_leaflets() -> None:
    lipids = [
        {
            "resname": "DPPC",
            "residue_index": 0,
            "z_A": -20.0,
        },
        {
            "resname": "DPPC",
            "residue_index": 1,
            "z_A": -19.0,
        },
        {
            "resname": "LPS",
            "residue_index": 2,
            "z_A": -18.0,
        },
        {
            "resname": "DPPC",
            "residue_index": 3,
            "z_A": 18.0,
        },
        {
            "resname": "LPS",
            "residue_index": 4,
            "z_A": 20.0,
        },
    ]

    leaflets = split_leaflets(lipids)

    assert len(leaflets["lower"]) == 3
    assert len(leaflets["upper"]) == 2

    assert leaflet_composition(
        leaflets["lower"]
    ) == {
        "DPPC": 2,
        "LPS": 1,
    }

    assert leaflet_composition(
        leaflets["upper"]
    ) == {
        "DPPC": 1,
        "LPS": 1,
    }


def test_save_asymmetric_results(
    tmp_path,
) -> None:
    cells = [
        CellParameters(
            a=10.0,
            b=20.0,
            c=30.0,
            stime=0.0,
        )
    ]

    trajectory = make_trajectory(cells)

    upper_results = calculate_apl(
        trajectory,
        lipid_count=2,
    )

    lower_results = calculate_apl(
        trajectory,
        lipid_count=4,
    )

    csv_path, json_path = save_results(
        {
            "upper": upper_results,
            "lower": lower_results,
        },
        output_directory=tmp_path,
        metadata={
            "geometry": "asymmetric-bilayer",
            "composition": {
                "upper": {
                    "DPPC": 1,
                    "LPS": 1,
                },
                "lower": {
                    "DPPC": 3,
                    "LPS": 1,
                },
            },
        },
    )

    csv_lines = csv_path.read_text().splitlines()

    assert csv_lines[0] == (
        "frame,time,area_A2,"
        "apl_upper_A2,apl_lower_A2"
    )

    assert csv_lines[1] == (
        "0,0.0,200.0,100.0,50.0"
    )

    summary = json.loads(
        json_path.read_text()
    )

    assert (
        summary["regions"]["upper"]["lipid_count"]
        == 2
    )

    assert (
        summary["regions"]["lower"]["lipid_count"]
        == 4
    )


def test_lipid_alias_identifies_representative(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    residues = [
        SimpleNamespace(
            name="DPPC",
            index=0,
            atoms=[
                SimpleNamespace(index=0),
            ],
        ),
        SimpleNamespace(
            name="ECLI",
            index=1,
            atoms=[
                SimpleNamespace(index=1),
            ],
        ),
        SimpleNamespace(
            name="AKDO",
            index=2,
            atoms=[
                SimpleNamespace(index=2),
            ],
        ),
    ]

    mock_reference = SimpleNamespace(
        topology=SimpleNamespace(
            residues=residues,
        ),
        xyz=np.asarray(
            [
                [
                    [0.0, 0.0, 2.0],
                    [0.0, 0.0, -2.0],
                    [0.0, 0.0, -2.1],
                ]
            ]
        ),
    )

    monkeypatch.setattr(
        apl_module.md,
        "load",
        lambda _filename: mock_reference,
    )

    aliases = parse_lipid_aliases(
        ["LPS=ECLI"]
    )

    lipids = identify_lipids(
        "system.pdb",
        ["DPPC"],
        lipid_aliases=aliases,
    )

    assert len(lipids) == 2

    assert [
        lipid["resname"]
        for lipid in lipids
    ] == [
        "DPPC",
        "LPS",
    ]

    assert [
        lipid["source_resname"]
        for lipid in lipids
    ] == [
        "DPPC",
        "ECLI",
    ]


@pytest.mark.parametrize(
    (
        "invalid_alias",
        "expected_message",
    ),
    [
        (
            "LPS",
            "format",
        ),
        (
            "=ECLI",
            "Both species",
        ),
        (
            "LPS=",
            "Both species",
        ),
    ],
)
def test_invalid_lipid_alias(
    invalid_alias: str,
    expected_message: str,
) -> None:
    with pytest.raises(
        ValueError,
        match=expected_message,
    ):
        parse_lipid_aliases(
            [invalid_alias]
        )


def test_parse_args_accepts_paired_monolayers(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "shapespyer-apl",
            "--dcd",
            "trajectory.dcd",
            "--reference",
            "system.pdb",
            "--lipid-resname",
            "DSPC",
            "--geometry",
            "paired-monolayers",
        ],
    )

    args = parse_args()

    assert args.geometry == "paired-monolayers"
    assert args.lipid_resname == ["DSPC"]
