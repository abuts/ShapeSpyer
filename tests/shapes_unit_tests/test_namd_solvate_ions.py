"""Tests for salt and neutralising-ion counts in namd-solvate."""

from pathlib import Path

import pytest

import scripts.namd_solvate as solvate_module
from scripts.namd_solvate import (
    calculate_total_ion_counts,
    finalize_solvation,
)


@pytest.mark.parametrize(
    ("membrane_charge", "salt_pairs", "expected"),
    [
        (0, 0, (0, 0)),
        (-2, 0, (2, 0)),
        (2, 0, (0, 2)),
        (0, 3, (3, 3)),
        (-2, 3, (5, 3)),
        (2, 3, (3, 5)),
    ],
)
def test_total_ion_counts(
    monkeypatch: pytest.MonkeyPatch,
    membrane_charge: int,
    salt_pairs: int,
    expected: tuple[int, int],
) -> None:
    """Salt pairs and neutralising counterions are both retained."""
    monkeypatch.setattr(
        solvate_module,
        "calculate_n_ions",
        lambda _saltconc, _volume: (salt_pairs, salt_pairs),
    )

    assert calculate_total_ion_counts(
        saltconc=100.0 if salt_pairs else 0.0,
        volume=1000.0,
        membrane_charge=membrane_charge,
    ) == expected


def test_negative_salt_concentration_is_rejected() -> None:
    """A negative salt concentration is not physical."""
    with pytest.raises(ValueError, match="must not be negative"):
        calculate_total_ion_counts(
            saltconc=-1.0,
            volume=1000.0,
            membrane_charge=0,
        )


def test_neutral_zero_salt_preserves_solvated_file(
    tmp_path: Path,
) -> None:
    """A neutral zero-salt system is moved to the requested output."""
    temporary = tmp_path / "solvated.pdb"
    output = tmp_path / "output.pdb"
    temporary.write_text("solvated structure\n", encoding="utf-8")

    counts = finalize_solvation(
        temporary,
        output,
        saltconc=0.0,
        volume=1000.0,
        membrane_charge=0,
        cation="NA",
        anion="CL",
    )

    assert counts == (0, 0)
    assert output.read_text(encoding="utf-8") == "solvated structure\n"
    assert not temporary.exists()


@pytest.mark.parametrize(
    ("membrane_charge", "salt_pairs", "expected"),
    [
        (-2, 0, (2, 0)),
        (2, 0, (0, 2)),
        (-2, 3, (5, 3)),
        (2, 3, (3, 5)),
    ],
)
def test_ions_are_added_in_one_replacement(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    membrane_charge: int,
    salt_pairs: int,
    expected: tuple[int, int],
) -> None:
    """Counterions and salt pairs are passed to one replacement operation."""
    temporary = tmp_path / "solvated.pdb"
    output = tmp_path / "output.pdb"
    temporary.write_text("temporary\n", encoding="utf-8")
    calls = []

    monkeypatch.setattr(
        solvate_module,
        "calculate_n_ions",
        lambda _saltconc, _volume: (salt_pairs, salt_pairs),
    )

    def record_replacement(
        n_cations,
        n_anions,
        input_file,
        output_file,
        **kwargs,
    ):
        calls.append(
            (
                n_cations,
                n_anions,
                input_file,
                output_file,
                kwargs,
            )
        )
        output_file.write_text("ionised\n", encoding="utf-8")

    monkeypatch.setattr(
        solvate_module,
        "replace_water_with_ions",
        record_replacement,
    )

    counts = finalize_solvation(
        temporary,
        output,
        saltconc=100.0 if salt_pairs else 0.0,
        volume=1000.0,
        membrane_charge=membrane_charge,
        cation="NA",
        anion="CL",
    )

    assert counts == expected
    assert len(calls) == 1
    assert calls[0][:2] == expected
    assert calls[0][2:4] == (temporary, output)
    assert calls[0][4] == {
        "neutralise": False,
        "cation": "NA",
        "anion": "CL",
    }
    assert output.read_text(encoding="utf-8") == "ionised\n"
    assert not temporary.exists()
