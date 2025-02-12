import pytest
from shapes.cgmap.molecule_mapper import MoleculeMapper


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

def test_get_bead_info(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bead_info = mapper.get_bead_info("RES1", "B1")
    assert bead_info["name"] == "B1"
    assert bead_info["type"] == "C1"


def test_get_bonds_containing_bead(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bonds = mapper.get_bonds_containing_bead("RES1", "B1")
    assert len(bonds) == 1
    assert bonds[0] == {'idx1': 0, 'idx2': 1, 'name': 'B1-B2', 'bead1': 'B1', 'bead2': 'B2'}

def test_get_angles_containing_bead(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    angles = mapper.get_angles_containing_bead("RES1", 0)
    assert angles[0]["idx1"] == 0
    assert angles[0]["idx2"] == 1
    assert angles[0]["idx3"] == 0
    assert angles[0]["type"] == "2"


def test_get_connected_beads(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    connected_beads = mapper.get_connected_beads("RES1", "B1")
    assert connected_beads == ["B2"]


def test_get_bead_types(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bead_types = mapper.get_bead_types()
    assert bead_types == {"C1", "C2"}


def test_get_all_residues(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    residues = mapper.get_all_residues()
    assert residues == ["RES1"]
