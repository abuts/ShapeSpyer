import pytest
from pathlib import Path
from shapes.cgmap.molecule_mapper import MoleculeMapper


def test_from_file_json(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    assert mapper.molecule_name == "RES1"
    assert len(mapper.beads) == 2


def test_from_file_invalid_format(tmp_path):
    invalid_file = tmp_path / "invalid.txt"
    invalid_file.touch()
    with pytest.raises(ValueError):
        MoleculeMapper.from_file(invalid_file)


def test_get_beads_for_residue(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    beads = mapper.get_beads_for_residue("RES1")
    assert len(beads) == 2


def test_is_valid_residue(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    assert mapper.is_valid_residue("RES1") is True
    assert mapper.is_valid_residue("RES2") is False


def test_save_to_file(sample_json_file, tmp_path):
    mapper = MoleculeMapper.from_file(sample_json_file)
    json_file = tmp_path / "output.json"
    yaml_file = tmp_path / "output.yaml"
    mapper.save_to_file(json_file, format="json")
    mapper.save_to_file(yaml_file, format="yaml")
    assert json_file.exists()
    assert yaml_file.exists()


def test_validate_mapping_invalid_data():
    invalid_data = {
        "RES1": {
            "residue": "RES1",
            "beads": [{"name": "B1", "type": "C1"}],
            "bonds": [],
            "angles": [],
        }
    }
    with pytest.raises(ValueError):
        MoleculeMapper("RES1", invalid_data["RES1"])


def test_get_bead_info(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bead_info = mapper.get_bead_info("B1")
    assert bead_info["name"] == "B1"
    assert bead_info["type"] == "C1"


def test_get_bonds_containing_bead(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bonds = mapper.get_bonds_containing_bead("B1")
    assert len(bonds) == 1
    assert bonds[0] == ["B1", "B2", 1, "1"]


def test_get_angles_containing_bead(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    angles = mapper.get_angles_containing_bead("B1")
    assert len(angles) == 1
    assert angles[0] == ["B1", "B2", "B1", 2, "2"]


def test_get_connected_beads(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    connected_beads = mapper.get_connected_beads("B1")
    assert connected_beads == {"B2"}


def test_calculate_mass(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    mass = mapper.calculate_mass("B1")
    assert mass == 72.0


def test_get_bead_types(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bead_types = mapper.get_bead_types()
    assert bead_types == {"C1", "C2"}


def test_get_all_residues(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    residues = mapper.get_all_residues()
    assert residues == ["RES1"]


def test_to_dict(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    mapping_dict = mapper.to_dict()
    assert mapping_dict["RES1"]["residue"] == "RES1"
    assert len(mapping_dict["RES1"]["beads"]) == 2


def test_validate_atom_names(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    available_atoms = {"A1", "A2", "A3"}
    is_valid, missing_atoms = mapper.validate_atom_names(available_atoms)
    assert is_valid is True
    assert missing_atoms == []
