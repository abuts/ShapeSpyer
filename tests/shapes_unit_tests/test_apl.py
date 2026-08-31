from types import SimpleNamespace

import numpy as np
import pytest

import scripts.calculate_apl as apl_module
from scripts.calculate_apl import calculate_apl, count_lipids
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


@pytest.mark.parametrize(
    "lipid_count",
    [0, -1],
)
def test_invalid_lipid_count(
    lipid_count: int,
) -> None:
    trajectory = make_trajectory(
        [
            CellParameters(
                a=10.0,
                b=10.0,
                c=10.0,
            )
        ]
    )

    with pytest.raises(
        ValueError,
        match="lipid_count",
    ):
        calculate_apl(
            trajectory,
            lipid_count=lipid_count,
        )
