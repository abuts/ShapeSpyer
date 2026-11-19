from pathlib import Path

from scripts.namd_dspc_monolayer_groupdens import DSPC_GROUPS

FIXTURE_PDB = (
    Path(__file__).resolve().parents[1]
    / "fixtures"
    / "lipids"
    / "DSPC_single.pdb"
)


def _atom_names_in_fixture():
    return [
        line[12:16].strip()
        for line in FIXTURE_PDB.read_text(encoding="utf-8").splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]


def test_groups_cover_every_atom_exactly_once():
    """Every non-water DSPC atom belongs to exactly one group."""
    fixture_names = _atom_names_in_fixture()
    assert len(fixture_names) == len(set(fixture_names)), "fixture has duplicate atom names"

    grouped_names = [name for names in DSPC_GROUPS.values() for name in names]

    assert len(grouped_names) == len(set(grouped_names)), (
        "an atom name appears in more than one group"
    )
    assert set(grouped_names) == set(fixture_names), (
        "DSPC_GROUPS does not exactly match the atoms in the DSPC fixture"
    )


def test_hydrogen_subgroups_cover_every_hydrogen():
    fixture_hydrogens = {name for name in _atom_names_in_fixture() if name.startswith("H")}
    grouped_hydrogens = {
        name
        for key in ("hydrogen_heads", "hydrogen_linker", "hydrogen_tails", "hydrogen_methyl")
        for name in DSPC_GROUPS[key]
    }
    assert grouped_hydrogens == fixture_hydrogens


def test_carbon_group_covers_every_carbon():
    fixture_carbons = {
        name for name in _atom_names_in_fixture()
        if name.startswith("C") and not name.startswith("CL")
    }
    assert set(DSPC_GROUPS["carbon"]) == fixture_carbons
