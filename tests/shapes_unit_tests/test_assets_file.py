"""Tests to ensure the integrity of the assets index file."""

import os

import pytest
import yaml

from shapes.project.base import BaseAsset


@pytest.fixture
def index_dir():
    filedir = os.path.dirname(os.path.abspath(__file__))
    assets_dir = os.path.abspath(os.path.join(filedir, "..", "..", "assets"))
    return assets_dir


@pytest.fixture
def index_file(index_dir: str):
    index_file = os.path.join(index_dir, "index.yml")
    return index_file


def _asset_class_names() -> set[str]:
    """The names of every BaseAsset subclass, at any depth."""
    names = set()
    pending = list(BaseAsset.__subclasses__())
    while pending:
        cls = pending.pop()
        names.add(cls.__name__)
        pending.extend(cls.__subclasses__())
    return names


class TestAssets:
    def test_file_present(self, index_file: str):
        assert os.path.isfile(index_file)

    def test_file_structure(self, index_file: str):
        # a dict of str to list, within each list a dict,
        # each item dict has remote key with hash, fname nad url
        expected_remote_keys = ["url", "fname", "hash"]

        with open(index_file, "r", encoding="utf-8") as fstream:
            index = yaml.safe_load(fstream)

        assert isinstance(index, dict)
        for key in index.keys():
            assert isinstance(key, str)
        for ftype, item_list in index.items():
            assert isinstance(item_list, list)
            for item in item_list:
                assert isinstance(item, dict)
                assert isinstance(item.get("name"), str)
                remote = item.get("remote")
                assert isinstance(remote, list)
                for remote_file_data in remote:
                    for key in expected_remote_keys:
                        assert key in remote_file_data

    def test_keys_are_asset_class_names(self, index_file: str):
        """Every key names a BaseAsset subclass, the type key the library looks up."""
        with open(index_file, "r", encoding="utf-8") as fstream:
            index = yaml.safe_load(fstream)

        assert set(index) - _asset_class_names() == set()
