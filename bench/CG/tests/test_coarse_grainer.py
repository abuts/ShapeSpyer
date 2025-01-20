from shapes.cgmap.coarse_grainer import CoarseGrainer
from pathlib import Path


def test_coarse_grainer_init_json(sample_json_file):
    cg = CoarseGrainer(str(sample_json_file))
    assert cg.mapper is not None


def test_coarse_grainer_init_map_itp(sample_map_file, sample_itp_file):
    cg = CoarseGrainer(str(sample_map_file), str(sample_itp_file))
    assert cg.mapper is not None


def test_coarse_grainer_cgmap_to_json(sample_map_file, sample_itp_file):
    cg = CoarseGrainer(str(sample_map_file), str(sample_itp_file))
    json_path = cg.cgmap_to_json(str(sample_map_file), str(sample_itp_file))
    assert Path(json_path).exists()


def test_coarse_grainer_init_map_only(sample_map_file):
    cg = CoarseGrainer(str(sample_map_file))
    assert cg.mapper is not None
