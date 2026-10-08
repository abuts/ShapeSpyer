import json
import sys
from types import SimpleNamespace

import numpy as np
import pytest

import scripts.namd_calculate_apl as apl_module
from scripts.namd_calculate_apl import (
    calculate_apl,
    calculate_component_apl,
    count_lipids,
    frame_stop,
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


def test_calculate_component_apl() -> None:
    apl = np.asarray([60.0, 62.0, 64.0])

    component_apl = calculate_component_apl(
        apl,
        {
            "DPPC": 3,
            "LPS": 1,
        },
    )

    np.testing.assert_allclose(
        component_apl["DPPC"],
        [45.0, 46.5, 48.0],
    )

    np.testing.assert_allclose(
        component_apl["LPS"],
        [15.0, 15.5, 16.0],
    )

    np.testing.assert_allclose(
        component_apl["DPPC"]
        + component_apl["LPS"],
        apl,
    )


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

    upper_results["component_apl_A2"] = (
        calculate_component_apl(
            upper_results["apl_A2"],
            {
                "DPPC": 1,
                "LPS": 1,
            },
        )
    )

    lower_results["component_apl_A2"] = (
        calculate_component_apl(
            lower_results["apl_A2"],
            {
                "DPPC": 3,
                "LPS": 1,
            },
        )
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
        "apl_upper_A2,apl_lower_A2,"
        "apl_upper_component_DPPC_A2,"
        "apl_upper_component_LPS_A2,"
        "apl_lower_component_DPPC_A2,"
        "apl_lower_component_LPS_A2"
    )

    assert csv_lines[1] == (
        "0,0.0,200.0,100.0,50.0,"
        "50.0,50.0,37.5,12.5"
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

    assert (
        summary["regions"]["upper"]
        ["component_apl_A2"]["DPPC"]["mean_A2"]
        == pytest.approx(50.0)
    )

    assert (
        summary["regions"]["upper"]
        ["component_apl_A2"]["LPS"]["mean_A2"]
        == pytest.approx(50.0)
    )

    assert (
        summary["regions"]["lower"]
        ["component_apl_A2"]["DPPC"]["mean_A2"]
        == pytest.approx(37.5)
    )

    assert (
        summary["regions"]["lower"]
        ["component_apl_A2"]["LPS"]["mean_A2"]
        == pytest.approx(12.5)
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
            "namd-calculate-apl",
            "--inp",
            "trajectory.dcd",
            "--ref",
            "system.pdb",
            "--lnames",
            "DSPC",
            "--geometry",
            "paired-monolayers",
        ],
    )

    args = parse_args()

    assert args.geometry == "paired-monolayers"
    assert args.lnames == ["DSPC"]


def test_parse_args_short_flags_and_frame_defaults() -> None:
    args = parse_args(
        [
            "namd-calculate-apl",
            "-i",
            "trajectory.dcd",
            "-r",
            "system.pdb",
            "-n",
            "64",
            "-b",
            "10",
            "-e",
            "19",
            "-q",
            "2",
            "-o",
            "results",
        ],
    )

    assert args.inp == "trajectory.dcd"
    assert args.ref == "system.pdb"
    assert args.nlips == 64
    assert args.begin == 10
    assert args.end == 19
    assert args.freq == 2
    assert args.out == "results"
    assert args.geometry == "monolayer"
    assert args.verbose is False


def test_parse_args_frame_window_defaults_to_whole_trajectory() -> None:
    args = parse_args(
        [
            "namd-calculate-apl",
            "-i",
            "trajectory.dcd",
            "-r",
            "system.pdb",
            "-n",
            "64",
        ],
    )

    assert args.begin == 0
    assert args.end is None
    assert args.freq == 1


def test_frame_stop_converts_inclusive_end_to_exclusive() -> None:
    # '-b 10 -e 19' must select ten frames, so the slice stops at 20
    assert frame_stop(10, 19, 1) == 20

    # a single frame
    assert frame_stop(3, 3, 1) == 4

    # no --end means run to the end of the trajectory
    assert frame_stop(0, None, 1) is None


@pytest.mark.parametrize(
    ("begin", "end", "freq", "expected_message"),
    [
        (-1, None, 1, r"--begin"),
        (0, None, 0, r"--freq"),
        (0, None, -2, r"--freq"),
        (10, 9, 1, r"--end"),
    ],
)
def test_frame_stop_rejects_invalid_windows(
    begin: int,
    end: int | None,
    freq: int,
    expected_message: str,
) -> None:
    with pytest.raises(
        ValueError,
        match=expected_message,
    ):
        frame_stop(begin, end, freq)


def test_inclusive_end_selects_expected_frames() -> None:
    cells = [
        CellParameters(
            a=value,
            b=10.0,
            c=20.0,
            stime=float(index),
        )
        for index, value in enumerate(
            [10.0, 12.0, 14.0, 16.0, 18.0]
        )
    ]

    trajectory = make_trajectory(cells)

    # '-b 1 -e 3' is three frames, of which the stride keeps the first and last
    results = calculate_apl(
        trajectory,
        lipid_count=2,
        start=1,
        stop=frame_stop(1, 3, 2),
        stride=2,
    )

    np.testing.assert_array_equal(
        results["frame"],
        [1, 3],
    )


def test_pure_system_has_no_component_apl(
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

    results = calculate_apl(
        trajectory,
        lipid_count=2,
    )

    csv_path, json_path = save_results(
        {
            "system": results,
        },
        output_directory=tmp_path,
        metadata={
            "geometry": "monolayer",
            "composition": {
                "system": {
                    "DSPC": 2,
                },
            },
        },
    )

    csv_lines = csv_path.read_text().splitlines()

    assert csv_lines[0] == (
        "frame,time,area_A2,apl_A2"
    )

    summary = json.loads(
        json_path.read_text()
    )

    assert (
        "component_apl_A2"
        not in summary["regions"]["system"]
    )


def test_main_adds_component_apl_for_mixed_monolayer(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path,
) -> None:
    # main() opens a log file in the working directory, so keep it out of the repo
    monkeypatch.chdir(tmp_path)

    args = SimpleNamespace(
        verbose=False,
        inp="trajectory.dcd",
        ref="system.pdb",
        nlips=None,
        lnames=["DPPC", "LPS"],
        lalias=[],
        begin=0,
        end=None,
        freq=1,
        out=str(tmp_path),
        geometry="monolayer",
    )

    monkeypatch.setattr(
        apl_module,
        "parse_args",
        lambda *_args, **_kwargs: args,
    )

    lipids = [
        {
            "resname": "DPPC",
            "source_resname": "DPPC",
            "residue_index": 0,
            "z_A": 0.0,
        },
        {
            "resname": "DPPC",
            "source_resname": "DPPC",
            "residue_index": 1,
            "z_A": 0.0,
        },
        {
            "resname": "DPPC",
            "source_resname": "DPPC",
            "residue_index": 2,
            "z_A": 0.0,
        },
        {
            "resname": "LPS",
            "source_resname": "LPS",
            "residue_index": 3,
            "z_A": 0.0,
        },
    ]

    monkeypatch.setattr(
        apl_module,
        "identify_lipids",
        lambda *_args, **_kwargs: lipids,
    )

    cells = [
        CellParameters(
            a=12.0,
            b=20.0,
            c=30.0,
            stime=0.0,
        )
    ]

    trajectory = make_trajectory(cells)

    monkeypatch.setattr(
        apl_module,
        "DCDTrajectory",
        lambda *_args, **_kwargs: trajectory,
    )

    captured = {}

    def fake_save_results(
        results_by_region,
        output_directory,
        metadata,
    ):
        _ = output_directory

        captured["results"] = results_by_region
        captured["metadata"] = metadata

        return (
            tmp_path / "apl_timeseries.csv",
            tmp_path / "apl_summary.json",
        )

    monkeypatch.setattr(
        apl_module,
        "save_results",
        fake_save_results,
    )

    apl_module.main()

    system_results = captured["results"]["system"]

    assert "component_apl_A2" in system_results

    np.testing.assert_allclose(
        system_results["apl_A2"],
        [60.0],
    )

    np.testing.assert_allclose(
        system_results["component_apl_A2"]["DPPC"],
        [45.0],
    )

    np.testing.assert_allclose(
        system_results["component_apl_A2"]["LPS"],
        [15.0],
    )
