import pytest
#from shapes.cgmap.convert_mapping import MartiniMappingConverter
from shapes.cgmap.martini_converter import MartiniMapConverter
from shapes.ioports.iotop import ITPTopology


def test_parse_map_str(sample_map_content):
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)
    assert len(converter.beads) == 4  # Expect 4 beads: S, OS1, OS2, OS3


def test_parse_map_str_invalid_content():
    converter = MartiniMapConverter()
    with pytest.raises(ValueError):
        converter.parse_map_str("")  # Empty content


def test_update_from_itp(sample_map_content, sample_itp_file):
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)

    itp_topology = ITPTopology(str(sample_itp_file), "r")
    converter.update_from_itp(itp_topology)

    # Debugging: Print bead information
    for bead in converter.beads:
        print(f"Bead: {bead}")

    # Assert that the bead types are updated correctly
    assert converter.beads[0]["type"] == "SO4"
    assert converter.beads[1]["type"] == "CH2"
    assert converter.beads[2]["type"] == "CH2"
    assert converter.beads[3]["type"] == "CH3"


def test_update_from_itp_invalid_topology(sample_map_content):
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)

    with pytest.raises(ValueError):
        converter.update_from_itp(None)  # Invalid ITPTopology


def test_to_dict(sample_map_content, sample_itp_file):
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)

    itp_topology = ITPTopology(str(sample_itp_file), "r")
    converter.update_from_itp(itp_topology)

    json_data = converter.to_dict()
    assert json_data["SDS"]["beads"][0]["name"] == "SO4"


def test_to_dict_incomplete_data(sample_map_content):
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)

    # Do not update from ITP, so beads will have incomplete data
    json_data = converter.to_dict()
    assert json_data["SDS"]["beads"][0]["type"] == ""  # Type should be empty


def test_atoms_to_one_bead():
    map_content = """
[molecule]
POPC

[martini]
NC3 PO4 GL1 GL2 C1A D2A C3A C4A C1B C2B C3B C4B

[mapping]
charmm27 charmm36

[atoms]
1     N   NC3
2   C12   NC3
3   C13   NC3
4   C14   NC3
5   C15   NC3
"""
    converter = MartiniMapConverter()
    converter.parse_map_str(map_content)

    # Assert that there is only one bead (NC3)
    assert len(converter.beads) == 1

    # Assert that the bead contains all the atoms
    nc3_bead = converter.beads[0]
    assert nc3_bead["name"] == "NC3"
    assert nc3_bead["atoms"] == ["N", "C12", "C13", "C14", "C15"]
    assert nc3_bead["weights"] == [1.0, 1.0, 1.0, 1.0, 1.0]


def test_atom_to_multiple_beads():
    map_content = """
[molecule]
POPC

[martini]
NC3 PO4 GL1 GL2 C1A D2A C3A C4A C1B C2B C3B C4B

[mapping]
charmm27 charmm36

[atoms]
1     N   NC3
2   C12   NC3 PO4
3   C13   NC3
4   C14   NC3
5   C15   NC3
"""
    converter = MartiniMapConverter()
    converter.parse_map_str(map_content)

    # Assert that there are two beads (NC3 and PO4)
    assert len(converter.beads) == 2

    # Assert that the NC3 bead contains the correct atoms
    nc3_bead = next(bead for bead in converter.beads if bead["name"] == "NC3")
    assert nc3_bead["atoms"] == ["N", "C12", "C13", "C14", "C15"]
    assert nc3_bead["weights"] == [1.0, 0.5, 1.0, 1.0, 1.0]

    # Assert that the PO4 bead contains the correct atom
    po4_bead = next(bead for bead in converter.beads if bead["name"] == "PO4")
    assert po4_bead["atoms"] == ["C12"]
    assert po4_bead["weights"] == [0.5]


def test_mixed_mapping():
    map_content = """
[molecule]
POPC

[martini]
NC3 PO4 GL1 GL2 C1A D2A C3A C4A C1B C2B C3B C4B

[mapping]
charmm27 charmm36

[atoms]
1     N   NC3
2   C12   NC3 PO4
3   C13   NC3
4   C14   NC3
5   C15   NC3
6   C16   PO4
"""
    converter = MartiniMapConverter()
    converter.parse_map_str(map_content)

    # Assert that there are two beads (NC3 and PO4)
    assert len(converter.beads) == 2

    # Assert that the NC3 bead contains the correct atoms
    nc3_bead = next(bead for bead in converter.beads if bead["name"] == "NC3")
    assert nc3_bead["atoms"] == ["N", "C12", "C13", "C14", "C15"]
    assert nc3_bead["weights"] == [1.0, 0.5, 1.0, 1.0, 1.0]

    # Assert that the PO4 bead contains the correct atoms
    po4_bead = next(bead for bead in converter.beads if bead["name"] == "PO4")
    assert po4_bead["atoms"] == ["C12", "C16"]
    assert po4_bead["weights"] == [0.5, 1.0]


def test_update_from_itp_missing_bead(sample_map_content, sample_itp_file):
    from pprint import pprint
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)

    # Modify the ITP topology to remove a bead
    itp_topology = ITPTopology(str(sample_itp_file), "r")
    #pprint(f"{itp_topology.beads}")
    #bead_names = {bead["name"]: bead for bead in itp_topology.beads}
    del itp_topology.beads[3]
    #del itp_topology.beads["OS3"]

    converter.update_from_itp(itp_topology)

    # Ensure that the missing bead is handled correctly
    for bead in converter.beads:
        if bead["name"] == "OS3":
            assert bead["type"] == ""  # Type should be empty as it was not found in ITP


def test_to_dict_updated_data(sample_map_content, sample_itp_file):
    converter = MartiniMapConverter()
    converter.parse_map_str(sample_map_content)

    itp_topology = ITPTopology(str(sample_itp_file), "r")
    converter.update_from_itp(itp_topology)

    json_data = converter.to_dict()
    assert json_data["SDS"]["beads"][0]["type"] == "SO4"
    assert json_data["SDS"]["bonds"][2]["indx"] == itp_topology.bonds[2]["indx"]
    assert json_data["SDS"]["bonds"][2]["func"] == itp_topology.bonds[2]["func"]
    assert json_data["SDS"]["bonds"][2]["fprm"] == itp_topology.bonds[2]["fprm"]
    assert json_data["SDS"]["angles"][1]["name"] == itp_topology.angles[1]["name"]
    assert json_data["SDS"]["angles"][1]["indx"] == itp_topology.angles[1]["indx"]
    assert json_data["SDS"]["angles"][1]["func"] == itp_topology.angles[1]["func"]
    assert json_data["SDS"]["angles"][1]["fprm"] == itp_topology.angles[1]["fprm"]
