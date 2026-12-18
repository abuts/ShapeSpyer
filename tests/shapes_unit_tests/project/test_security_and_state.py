"""Regression tests for Phase 1 security, portability, and state fixes in shapes.project."""

import math
from pathlib import Path

import pytest

from shapes.project.base import BaseItem
from shapes.project.composition import Composition
from shapes.project.files.records import read_manifest, scan_against_manifest
from shapes.project.layers import Lamellae, Layers
from shapes.project.species import Component, Components


class _Payload(BaseItem):
    """Minimal BaseItem for testing deserialization guards."""

    def __init__(self, payload=None, name="payload"):
        super().__init__(name=name)
        self.payload = payload

    @property
    def _attr_param_map(self):
        return {"payload": "payload", "_name": "name"}


def test_base_item_rejects_traversal_names():
    """Item names cannot contain path separators or traversal segments."""
    with pytest.raises(ValueError, match="Invalid item name"):
        BaseItem(name="../escape")
    with pytest.raises(ValueError, match="Invalid item name"):
        BaseItem(name="a/b")

    item = BaseItem(name="ok-name")
    with pytest.raises(ValueError, match="Invalid item name"):
        item.name = r"bad\name"


def test_from_dict_blocks_non_allowlisted_modules():
    """Untrusted modules outside builtins/pathlib/shapes are rejected before import."""
    with pytest.raises(ImportError, match="not allowlisted"):
        BaseItem.from_dict({"dtype": "system", "module": "os", "data": {}})


def test_from_dict_rejects_path_escape_when_root_given(tmp_path: Path):
    """Serialized paths cannot be absolute or traverse outside root."""
    escape_payload = {
        "dtype": "_Payload",
        "module": __name__,
        "data": {
            "payload": {"dtype": "Path", "data": "../secret.txt", "module": "pathlib"},
            "name": {"dtype": "str", "data": "p", "module": "builtins"},
        },
    }
    with pytest.raises(ValueError, match="escapes root"):
        _Payload.from_dict(escape_payload, tmp_path)

    abs_payload = {
        "dtype": "_Payload",
        "module": __name__,
        "data": {
            "payload": {
                "dtype": "Path",
                "data": (tmp_path / "secret.txt").as_posix(),
                "module": "pathlib",
            },
            "name": {"dtype": "str", "data": "p", "module": "builtins"},
        },
    }
    with pytest.raises(ValueError, match="must be relative"):
        _Payload.from_dict(abs_payload, tmp_path)


def test_manifest_readers_reject_traversal_entries(tmp_path: Path):
    """Manifest entries escaping destination_dir raise ValueError."""
    (tmp_path / "manifest.yaml").write_text("files:\n  - ../outside.txt\n", encoding="utf-8")
    with pytest.raises(ValueError, match="escapes"):
        read_manifest(tmp_path)
    with pytest.raises(ValueError, match="escapes"):
        scan_against_manifest(tmp_path)


def test_composition_rejects_non_finite_ratios():
    """NaN and Inf molar ratios are rejected."""
    components = Components()
    comp = Component(name="DPPC", paths=[])
    components.append(comp)
    composition = Composition(components)

    with pytest.raises(ValueError, match="finite"):
        composition.set_mol_ratio(comp, math.nan)
    with pytest.raises(ValueError, match="finite"):
        composition.set_mol_ratio(comp, math.inf)


def test_layers_and_lamellae_avoid_name_collision_and_detach_observers():
    """Deleting a layer detaches its observer and subsequent add avoids name collisions."""
    components = Components()
    layers = Layers(components)
    layers.add(2)
    removed = layers[0]
    del layers[0]
    layers.add(1)
    assert len(layers) == 2
    assert len(set(layers.names)) == 2

    comp = Component(name="POPC", paths=[])
    components.append(comp)
    assert removed.composition.items == []

    lamellae = Lamellae(components)
    lamellae.add(2)
    del lamellae[0]
    lamellae.add(1)
    assert len(lamellae) == 2
    assert len(set(lamellae.names)) == 2
