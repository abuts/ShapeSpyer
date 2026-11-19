"""Focused tests for per-carbon lipid tail order profiles."""

from pathlib import Path
from types import SimpleNamespace

import pytest

import scripts.ana_lipid_tails as lipid_orders
from scripts.ana_lipid_tails import (
    calculate_tail_order_profiles,
    load_itp_connectivities,
    load_psf_connectivities,
    log_tail_ranges_and_names,
    parse_tail_ranges,
    validate_tail_ranges,
    write_tail_profile_files,
)
from shapes.stage.protoatom import Atom
from shapes.stage.protomolecularsystem import MolecularSystem
from shapes.stage.protomolecule import Molecule
from shapes.stage.protomoleculeset import MoleculeSet
from shapes.stage.protovector import Vec3

_atoms_in_carbon_range = lipid_orders._atoms_in_carbon_range
_carbon_path_names = lipid_orders._carbon_path_names


def _profile_molecule():
    molecule = Molecule(0, "LIP", "input")
    atoms = (
        ("C11", (0.0, 0.0, 0.0)),
        ("H11", (0.1, 0.0, 0.0)),
        ("C12", (0.0, 0.0, 0.15)),
        ("H12", (0.1, 0.0, 0.15)),
        ("C13", (0.0, 0.0, 0.30)),
        ("H13", (0.1, 0.0, 0.30)),
        ("C21", (1.0, 0.0, 0.0)),
        ("H21", (1.1, 0.0, 0.0)),
        ("C22", (1.0, 0.0, 0.15)),
        ("H22", (1.1, 0.0, 0.15)),
        ("C23", (1.0, 0.0, 0.30)),
        ("H23", (1.1, 0.0, 0.30)),
    )
    for index, (name, coordinates) in enumerate(atoms):
        molecule.addItem(Atom(name, "LIP", aindx=index, arvec=Vec3(*coordinates)))
    molecule.getRvecs(isupdate=True)
    return molecule


def _write_itp(path, residue_name):
    atoms = (
        "C11", "H11", "C13", "H13", "C12", "H12",
        "C21", "H21", "C23", "H23", "C22", "H22",
    )
    bonds = (
        (1, 5), (5, 3), (1, 2), (5, 6), (3, 4),
        (7, 11), (11, 9), (7, 8), (11, 12), (9, 10),
    )
    lines = [
        "[ moleculetype ]",
        f"{residue_name} 3",
        "",
        "[ atoms ]",
    ]
    for index, atom_name in enumerate(atoms, start=1):
        mass = 1.008 if atom_name.startswith("H") else 12.011
        lines.append(
            f"{index} CT 1 {residue_name} {atom_name} {index} 0.0 {mass}"
        )
    lines.extend(("", "[ bonds ]"))
    lines.extend(f"{first} {second} 1 0.15 1000.0" for first, second in bonds)
    path.write_text("\n".join(lines) + "\n")


def test_parse_tail_ranges_for_multiple_residues():
    ranges = parse_tail_ranges(
        "C12:C14:C16,C22:C26;C11:C18,C21:C24:C28", ["DPPC", "POPC"]
    )

    assert ranges == {
        "DPPC": (
            (("C12", "C14"), ("C14", "C16")),
            (("C22", "C26"),),
        ),
        "POPC": (
            (("C11", "C18"),),
            (("C21", "C24"), ("C24", "C28")),
        ),
    }


def test_parse_tail_ranges_supports_explicit_bonded_subrange_bridges():
    ranges = parse_tail_ranges(
        "C11:C14-C16:C19,C21:C25-C27:C28", ["LIP"]
    )

    assert ranges == {
        "LIP": (
            (("C11", "C14"), ("C16", "C19")),
            (("C21", "C25"), ("C27", "C28")),
        )
    }


@pytest.mark.parametrize(
    ("tail_spec", "expected_tail"),
    [
        (
            "C1-C3:C8",
            (("C1", "C1"), ("C3", "C8")),
        ),
        (
            "C10:C15-C20",
            (("C10", "C15"), ("C20", "C20")),
        ),
        (
            "C5:C8-C10-C12:C14",
            (("C5", "C8"), ("C10", "C10"), ("C12", "C14")),
        ),
    ],
)
def test_parse_tail_ranges_supports_hyphen_bonded_singletons(
    tail_spec, expected_tail
):
    ranges = parse_tail_ranges(f"{tail_spec},C21:C25", ["LIP"])

    assert ranges["LIP"][0] == expected_tail


@pytest.mark.parametrize(
    ("value", "message"),
    [
        ("C12:C16,C22:C26;C11:C18,C21:C28", "expected 1 residue"),
        ("C12:C16", "exactly two tails"),
        ("C12,C22:C26", "at least two non-empty"),
        ("C12:C12,C22:C26", "identical consecutive anchors"),
    ],
)
def test_parse_tail_ranges_rejects_invalid_grammar(value, message):
    with pytest.raises(ValueError, match=message):
        parse_tail_ranges(value, ["DPPC"])


def test_carbon_range_is_inclusive_and_preserves_reverse_direction():
    molecule = _profile_molecule()

    atoms = _atoms_in_carbon_range(molecule, ("C13", "C11"))

    assert [atom.name for atom in atoms] == ["C13", "C12", "C11"]


def test_consecutive_carbon_subranges_are_merged_without_repeating_anchors():
    molecule = _profile_molecule()

    atoms = _atoms_in_carbon_range(molecule, ("C11", "C12", "C13"))

    assert [atom.name for atom in atoms] == ["C11", "C12", "C13"]


def test_merged_subranges_remove_later_replicas_from_overlapping_paths():
    molecule = _profile_molecule()

    atoms = _atoms_in_carbon_range(
        molecule, ("C11", "C13", "C12", "C13")
    )

    assert [atom.name for atom in atoms] == ["C11", "C12", "C13"]


def test_unshared_subranges_are_merged_without_assuming_atom_order_adjacency():
    molecule = _profile_molecule()

    atoms = _atoms_in_carbon_range(
        molecule, (("C11", "C12"), ("C21", "C23"))
    )

    assert [atom.name for atom in atoms] == [
        "C11", "C12", "C21", "C22", "C23"
    ]


def test_hyphen_bonded_singletons_are_included_in_merged_sequence():
    molecule = _profile_molecule()

    leading = _atoms_in_carbon_range(
        molecule, (("C11", "C11"), ("C12", "C13"))
    )
    trailing = _atoms_in_carbon_range(
        molecule, (("C11", "C12"), ("C13", "C13"))
    )
    internal = _atoms_in_carbon_range(
        molecule,
        (("C11", "C12"), ("C13", "C13"), ("C21", "C23")),
    )

    assert [atom.name for atom in leading] == ["C11", "C12", "C13"]
    assert [atom.name for atom in trailing] == ["C11", "C12", "C13"]
    assert [atom.name for atom in internal] == [
        "C11", "C12", "C13", "C21", "C22", "C23"
    ]


def test_validated_tail_ranges_return_all_ordered_carbon_names():
    molecule_set = MoleculeSet(sname="LIP", mols=[_profile_molecule()])
    molecular_system = MolecularSystem(molsets=[molecule_set])

    resolved = validate_tail_ranges(
        molecular_system,
        {"LIP": (("C11", "C13"), ("C23", "C21"))},
    )

    assert resolved == {
        "LIP": (("C11", "C12", "C13"), ("C23", "C22", "C21"))
    }


def test_tail_range_omits_internal_methyl_carbon_and_continues(caplog):
    molecule = _profile_molecule()
    c13_index = next(
        index for index, atom in enumerate(molecule.items) if atom.name == "C13"
    )
    molecule.items[c13_index:c13_index] = [
        Atom("H12A", "LIP", arvec=Vec3(-0.1, 0.0, 0.15)),
        Atom("H12B", "LIP", arvec=Vec3(0.0, 0.1, 0.15)),
    ]
    molecule_set = MoleculeSet(sname="LIP", mols=[molecule])
    molecular_system = MolecularSystem(molsets=[molecule_set])

    with caplog.at_level("WARNING", logger="__main__"):
        resolved = validate_tail_ranges(
            molecular_system,
            {"LIP": (("C11", "C13"), ("C21", "C23"))},
            verbose=True,
        )

    assert resolved["LIP"][0] == ("C11", "C13")
    assert "Omitting internal carbon 'C12'" in caplog.text


def test_internal_methyl_omission_is_silent_without_verbose(caplog):
    molecule = _profile_molecule()
    c13_index = next(
        index for index, atom in enumerate(molecule.items) if atom.name == "C13"
    )
    molecule.items[c13_index:c13_index] = [
        Atom("H12A", "LIP", arvec=Vec3(-0.1, 0.0, 0.15)),
        Atom("H12B", "LIP", arvec=Vec3(0.0, 0.1, 0.15)),
    ]
    molecule_set = MoleculeSet(sname="LIP", mols=[molecule])
    molecular_system = MolecularSystem(molsets=[molecule_set])

    resolved = validate_tail_ranges(
        molecular_system,
        {"LIP": (("C11", "C13"), ("C21", "C23"))},
    )

    assert resolved["LIP"][0] == ("C11", "C13")
    assert "Omitting internal carbon" not in caplog.text


def test_tail_range_allows_methyl_carbon_at_sequence_end():
    molecule = _profile_molecule()
    c21_index = next(
        index for index, atom in enumerate(molecule.items) if atom.name == "C21"
    )
    molecule.items[c21_index:c21_index] = [
        Atom("H13A", "LIP", arvec=Vec3(-0.1, 0.0, 0.30)),
        Atom("H13B", "LIP", arvec=Vec3(0.0, 0.1, 0.30)),
    ]
    molecule_set = MoleculeSet(sname="LIP", mols=[molecule])
    molecular_system = MolecularSystem(molsets=[molecule_set])

    resolved = validate_tail_ranges(
        molecular_system,
        {"LIP": (("C11", "C13"), ("C21", "C23"))},
    )

    assert resolved["LIP"][0] == ("C11", "C12", "C13")


def test_tail_carbon_names_are_logged_directly_after_ranges(caplog):
    ranges = {
        "LIP1": (
            (("C11", "C11"), ("C12", "C13"), ("C14", "C14")),
            (("C21", "C23"),),
        ),
        "LIP2": (("C31", "C33"), ("C41", "C43")),
    }
    resolved = {
        "LIP1": (("C11", "C12", "C13"), ("C21", "C22", "C23")),
        "LIP2": (("C31", "C32", "C33"), ("C41", "C42", "C43")),
    }

    with caplog.at_level("INFO", logger="__main__"):
        log_tail_ranges_and_names(ranges, resolved)

    messages = [record.message for record in caplog.records]
    assert messages == [
        "LIP1 tail atom ranges: C11-C12:C13-C14, C21:C23",
        "LIP1 tail 1 atom names: C11,C12,C13",
        "LIP1 tail 2 atom names: C21,C22,C23",
        "",
        "LIP2 tail atom ranges: C31:C33, C41:C43",
        "LIP2 tail 1 atom names: C31,C32,C33",
        "LIP2 tail 2 atom names: C41,C42,C43",
    ]


def test_calculates_scc_and_sch_by_carbon_index_for_both_tails():
    molecule = _profile_molecule()

    profiles, _ = calculate_tail_order_profiles(
        molecule,
        (("C11", "C13"), ("C21", "C23")),
        Vec3(0.0, 0.0, 1.0),
    )

    assert profiles["SCC"][1][0][0:2] == (2, "C12")
    assert profiles["SCC"][1][0][2] == pytest.approx(1.0)
    assert profiles["SCC"][2][0][0:2] == (2, "C22")
    assert profiles["SCC"][2][0][2] == pytest.approx(1.0)
    assert [entry[0:2] for entry in profiles["SCH"][1]] == [
        (1, "C11"),
        (2, "C12"),
        (3, "C13"),
    ]
    assert [entry[2] for entry in profiles["SCH"][1]] == pytest.approx(
        [-0.5, -0.5, -0.5]
    )


def test_atom_order_is_default_and_dist_h_applies_a_distance_cutoff():
    molecule = _profile_molecule()
    next(atom for atom in molecule.items if atom.name == "H11").setRvec(
        Vec3(0.5, 0.0, 0.0)
    )
    tail_ranges = (("C11", "C13"), ("C21", "C23"))

    atom_order_profiles, _ = calculate_tail_order_profiles(
        molecule, tail_ranges, Vec3(0.0, 0.0, 1.0)
    )
    distance_profiles, _ = calculate_tail_order_profiles(
        molecule, tail_ranges, Vec3(0.0, 0.0, 1.0), dist_h=0.15
    )

    assert [entry[1] for entry in distance_profiles["SCH"][1]] == ["C12", "C13"]
    assert [entry[1] for entry in atom_order_profiles["SCH"][1]] == [
        "C11",
        "C12",
        "C13",
    ]
    assert atom_order_profiles["SCH"][1][0][2] == pytest.approx(-0.5)


def test_itp_bonds_resolve_reordered_tail_carbons_and_exact_hydrogens(tmp_path):
    itp_path = tmp_path / "LIP.itp"
    _write_itp(itp_path, "LIP")
    connectivity = load_itp_connectivities([str(itp_path)], ["LIP"])["LIP"]
    molecule = _profile_molecule()
    next(atom for atom in molecule.items if atom.name == "H11").setRvec(
        Vec3(0.5, 0.0, 0.0)
    )

    assert _carbon_path_names(connectivity, ("C11", "C13")) == [
        "C11", "C12", "C13"
    ]
    bridged_atoms = _atoms_in_carbon_range(
        molecule,
        (("C11", "C12"), ("C13", "C12")),
        connectivity,
    )
    assert [atom.name for atom in bridged_atoms] == ["C11", "C12", "C13"]
    leading_singleton_atoms = _atoms_in_carbon_range(
        molecule,
        (("C11", "C11"), ("C12", "C13")),
        connectivity,
    )
    trailing_singleton_atoms = _atoms_in_carbon_range(
        molecule,
        (("C11", "C12"), ("C13", "C13")),
        connectivity,
    )
    assert [atom.name for atom in leading_singleton_atoms] == [
        "C11", "C12", "C13"
    ]
    assert [atom.name for atom in trailing_singleton_atoms] == [
        "C11", "C12", "C13"
    ]
    with pytest.raises(ValueError, match=r"C12-C21.*is not a bond"):
        _atoms_in_carbon_range(
            molecule,
            (("C11", "C12"), ("C21", "C23")),
            connectivity,
        )
    profiles, _ = calculate_tail_order_profiles(
        molecule,
        (("C11", "C13"), ("C21", "C23")),
        Vec3(0.0, 0.0, 1.0),
        connectivity=connectivity,
    )

    assert profiles["SCC"][1][0][0:2] == (2, "C12")
    assert [entry[1] for entry in profiles["SCH"][1]] == ["C11", "C12", "C13"]


def test_multiple_itp_files_are_mapped_by_species_filename(tmp_path):
    first_path = tmp_path / "LIPA.itp"
    second_path = tmp_path / "LIPB.itp"
    _write_itp(first_path, "LIPA")
    _write_itp(second_path, "LIPB")

    connectivities = load_itp_connectivities(
        [str(first_path), str(second_path)], ["LIPA", "LIPB"]
    )

    assert set(connectivities) == {"LIPA", "LIPB"}


def test_single_itp_file_can_supply_multiple_species(tmp_path):
    first_path = tmp_path / "first.itp"
    second_path = tmp_path / "second.itp"
    other_path = tmp_path / "other.itp"
    system_path = tmp_path / "system.itp"
    _write_itp(first_path, "LIPA")
    _write_itp(second_path, "LIPB")
    _write_itp(other_path, "OTHER")
    system_path.write_text(
        first_path.read_text() + "\n" + second_path.read_text()
        + "\n" + other_path.read_text()
    )

    connectivities = load_itp_connectivities(
        [str(system_path)], ["LIPB", "LIPA"]
    )

    assert tuple(connectivities) == ("LIPB", "LIPA")
    assert _carbon_path_names(connectivities["LIPA"], ("C11", "C13")) == [
        "C11", "C12", "C13"
    ]
    assert _carbon_path_names(connectivities["LIPB"], ("C21", "C23")) == [
        "C21", "C22", "C23"
    ]


def test_single_multi_species_itp_requires_every_requested_species(tmp_path):
    first_path = tmp_path / "first.itp"
    second_path = tmp_path / "second.itp"
    system_path = tmp_path / "system.itp"
    _write_itp(first_path, "LIPA")
    _write_itp(second_path, "OTHER")
    system_path.write_text(first_path.read_text() + "\n" + second_path.read_text())

    with pytest.raises(ValueError, match=r"contains no molecule type\(s\): LIPB"):
        load_itp_connectivities([str(system_path)], ["LIPA", "LIPB"])


def test_multi_species_itp_cannot_be_mixed_with_per_species_itps(tmp_path):
    first_path = tmp_path / "first.itp"
    second_path = tmp_path / "LIPB.itp"
    system_path = tmp_path / "system.itp"
    _write_itp(first_path, "LIPA")
    _write_itp(second_path, "LIPB")
    system_path.write_text(first_path.read_text() + "\n" + second_path.read_text())

    with pytest.raises(ValueError, match="every file must define exactly one"):
        load_itp_connectivities(
            [str(system_path), str(second_path)], ["LIPA", "LIPB"]
        )


def test_psf_reader_extracts_species_connectivity():
    psf_path = (
        Path(__file__).parents[0] / "baseline" / "inputs" / "POPC_single.psf"
    )

    connectivity = load_psf_connectivities(str(psf_path), ["POPC"])["POPC"]

    assert _carbon_path_names(connectivity, ("C22", "C218"))[0:3] == [
        "C22", "C23", "C24"
    ]


def test_psf_reader_uses_first_instance_of_each_requested_species(
    tmp_path, monkeypatch
):
    def atom(name, species, residue_index, segment="MEMB"):
        return SimpleNamespace(
            name=name,
            segment=segment,
            residue={"name": species, "indx": residue_index},
        )

    atoms = [
        atom("A1", "LIPA", 10),
        atom("A2", "LIPA", 10),
        atom("A3", "LIPA", 10),
        atom("X1", "OTHER", 11),
        atom("B1", "LIPB", 20),
        atom("B2", "LIPB", 20),
        # Later instances deliberately have different atom names and sizes.
        atom("LATE_A1", "LIPA", 12),
        atom("LATE_A2", "LIPA", 12),
        atom("LATE_B1", "LIPB", 21),
        atom("LATE_B2", "LIPB", 21),
        atom("LATE_B3", "LIPB", 21),
    ]
    bonds = [
        SimpleNamespace(indx=(0, 1)),
        SimpleNamespace(indx=(1, 2)),
        SimpleNamespace(indx=(4, 5)),
        SimpleNamespace(indx=(6, 7)),
        SimpleNamespace(indx=(8, 9)),
        SimpleNamespace(indx=(9, 10)),
        # An inter-instance bond must not leak into either molecular template.
        SimpleNamespace(indx=(2, 6)),
    ]
    topology = SimpleNamespace(atoms=atoms, bonds=bonds)
    monkeypatch.setattr(
        lipid_orders, "Topology", SimpleNamespace(from_file=lambda _: topology)
    )
    psf_path = tmp_path / "full_system.psf"
    psf_path.touch()

    connectivities = load_psf_connectivities(
        str(psf_path), ["LIPB", "LIPA"]
    )

    assert tuple(connectivities) == ("LIPB", "LIPA")
    assert connectivities["LIPA"]["atom_names"] == ("A1", "A2", "A3")
    assert connectivities["LIPB"]["atom_names"] == ("B1", "B2")
    assert connectivities["LIPA"]["adjacency"] == {
        0: {1},
        1: {0, 2},
        2: {1},
    }
    assert connectivities["LIPB"]["adjacency"] == {0: {1}, 1: {0}}


def test_profile_output_is_one_trajectory_average_per_carbon(tmp_path):
    samples = {
        ("LIP", "outer", 1, "SCC", 2, "C12"): [1.0, 0.5, 0.0],
    }
    output_prefix = str(tmp_path / "orders")

    write_tail_profile_files(samples, output_prefix, ["LIP"], nframes=3)

    output = (tmp_path / "orders_LIP_outer_tail1_scc_order.dat").read_text()
    data_rows = [line for line in output.splitlines() if not line.startswith("#")]
    assert "frames_included 3" in output
    assert "# Atom names: C12\n#\n# index mean_order std_order n_samples\n" in output
    data_rows = [line for line in data_rows if line]
    assert len(data_rows) == 1
    assert data_rows[0][:7] == "      2"
    fields = data_rows[0].split()
    assert fields[0] == "2"
    assert float(fields[1]) == pytest.approx(0.5)
    assert float(fields[2]) == pytest.approx(0.408248)
    assert fields[3:] == ["3"]


@pytest.mark.parametrize(
    ("extra_arguments", "expected_heads", "expected_tails", "expected_dist_h"),
    [
        (
            ["--head-atoms", "P", "--tail-atoms", "C13,C23"],
            {"LIP": "P"},
            {"LIP": ("C13", "C23")},
            None,
        ),
        (
            ["--tail-atoms", "C11:C13,C21:C23"],
            {},
            {"LIP": ((("C11", "C13"),), (("C21", "C23"),))},
            None,
        ),
        (
            ["--tail-atoms", "C11:C13,C21:C23", "--dist_h"],
            {},
            {"LIP": ((("C11", "C13"),), (("C21", "C23"),))},
            0.12,
        ),
        (
            ["--tail-atoms", "C11:C13,C21:C23", "--dist_h", "0.12"],
            {},
            {"LIP": ((("C11", "C13"),), (("C21", "C23"),))},
            0.12,
        ),
    ],
)
def test_head_atoms_select_whole_tail_or_profile_cli_mode(
    tmp_path, monkeypatch, extra_arguments, expected_heads, expected_tails,
    expected_dist_h
):
    captured = {}

    def capture_call(*arguments, **keyword_arguments):
        captured["arguments"] = arguments
        captured["keyword_arguments"] = keyword_arguments

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(lipid_orders, "ana_lipid_order", capture_call)
    lipid_orders.main(
        [
            "ana_lipid_tails.py",
            "-i",
            "trajectory.dcd",
            "-r",
            "reference.gro",
            "--rnames",
            "LIP",
            *extra_arguments,
        ]
    )

    assert captured["arguments"][4] == expected_heads
    assert captured["arguments"][5] == expected_tails
    assert captured["keyword_arguments"]["dist_h"] == expected_dist_h
    assert captured["keyword_arguments"]["verbose"] is False


def test_cli_help_separates_modes_and_ends_with_examples(
    tmp_path, monkeypatch, capsys
):
    monkeypatch.chdir(tmp_path)

    with pytest.raises(SystemExit) as error:
        lipid_orders.main(["ana_lipid_tails.py", "--help"])

    assert error.value.code == 0
    help_text = capsys.readouterr().out
    assert "WHOLE TAIL ORDER EVOLUTION" in help_text
    assert "PER-CARBON S_CC AND S_CH PROFILES" in help_text
    assert "TAIL SPECIFICATION" in help_text
    assert "CONNECTIVITY AND HYDROGENS IN PER-CARBON MODE" in help_text
    assert "Carbon-only restriction" in help_text
    assert "C1-C2-O-C3 is rejected" in help_text
    assert "non-carbon heavy atoms between endpoints are skipped" in help_text
    assert "C5:C8-C10-C12:C14" in help_text
    assert "OUTPUT" in help_text
    assert "EXAMPLES" in help_text
    assert "legacy" not in help_text.lower()
    assert help_text.rfind("EXAMPLES") > help_text.rfind("OUTPUT")
