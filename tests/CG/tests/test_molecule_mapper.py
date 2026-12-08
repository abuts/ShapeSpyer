import pytest

from shapes.cgmap.molecule_mapper import MoleculeMapper


def test_from_file_invalid_format(tmp_path):
    invalid_file = tmp_path / "invalid.txt"
    invalid_file.touch()
    with pytest.raises(ValueError, match="format"):
        MoleculeMapper.from_file(invalid_file)


def test_get_beads_for_residue(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    beads = mapper.get_beads_for_residue("SDS")
    assert len(beads) == 4


def test_is_valid_residue(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    assert mapper.is_valid_residue("SDS") is True
    assert mapper.is_valid_residue("RES") is False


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
    bead_info = mapper.get_bead_info("SDS", "C2")
    assert bead_info["name"] == "C2"
    assert bead_info["type"] == "CH"


# def test_get_bonds_containing_bead(sample_json_file):
def test_get_bonds_for_bead(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bonds = mapper.get_bonds_for_bead("SDS", "SO4")
    assert len(bonds) == 1
    assert bonds[0] == {'name': 'SO4-C1', 'bead1': 'SO4', 'bead2': 'C1',
                        'indx': [0, 1],
                        'func': 1,
                        'fprm': [0.45, 1250.0],
                        'type': 'SO4-C1'}


# def test_get_angles_containing_bead(sample_json_file):
def test_get_angles_for_bead(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    angles = mapper.get_angles_for_bead("SDS", "C1")
    assert len(angles) == 2
    assert angles[0]["indx"] == [0, 1, 2]
    assert angles[1]["type"] == "C1-C2-C3"


def test_get_bonded_beads(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    connected_beads = mapper.get_bonded_beads("SDS", "C2")
    assert connected_beads == ["C1", "C3"]


def test_get_bead_types(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    bead_types = mapper.get_bead_types()
    assert bead_types == {"SO4", "CH"}


def test_get_all_residues(sample_json_file):
    mapper = MoleculeMapper.from_file(sample_json_file)
    residues = mapper.get_all_residues()
    assert residues == ["SDS"]
