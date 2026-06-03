from pathlib import Path

import pytest

from shapes.project.assets_lib import AssetsLib, Index
from shapes.project.core import BaseAsset, BaseAssetCollection, Component, Components, Ions
from shapes.project.core.assets import Ion
from shapes.project.files import AppFileManager


class TestBaseAsset:
    def test_serialization_roundtrip(self):
        obj = BaseAsset()
        ser = obj.to_dict()
        restored = BaseAsset.from_dict(ser)

        # BaseAsset._attr_param_map: name (scalar), paths (empty collection).
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)


class TestComponent:
    def test_serialization_roundtrip(self):
        obj = Component()
        ser = obj.to_dict()
        restored = Component.from_dict(ser)

        # Component._attr_param_map: name, mint, mext, number_of_atoms, counter_ion
        # (scalars; counter_ion is None by default), paths (empty collection).
        assert restored.name == obj.name
        assert restored.mint == obj.mint
        assert restored.mext == obj.mext
        assert restored.number_of_atoms == obj.number_of_atoms
        assert restored.counter_ion == obj.counter_ion
        assert len(restored.paths) == len(obj.paths)


class TestBaseAssetCollection:
    def test_serialization_roundtrip(self):
        obj = BaseAssetCollection()
        ser = obj.to_dict()
        restored = BaseAssetCollection.from_dict(ser)

        # name, length_limit -> scalars; _items -> empty collection (compare length).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert len(restored.names) == len(obj.names)


class TestComponents:
    def test_serialization_roundtrip(self):
        obj = Components()
        ser = obj.to_dict()
        restored = Components.from_dict(ser)

        # name, length_limit -> scalars; _items -> empty collection (compare length).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert len(restored.names) == len(obj.names)


class TestIons:
    def test_serialization_roundtrip(self):
        obj = Ions()
        ser = obj.to_dict()
        restored = Ions.from_dict(ser)

        # Ions._attr_param_map: name, length_limit, amount_of_pairs,
        # match_structure_components (scalars); _items (empty collection).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert restored.amount_of_pairs == obj.amount_of_pairs
        assert restored.match_structure_components == obj.match_structure_components
        assert len(restored.names) == len(obj.names)


class TestBaseAssetSaveLoad:
    """Integration tests for BaseAsset.save and BaseAsset.load.

    Ion is used as the concrete subclass because it adds no fields beyond name
    and paths, keeping the roundtrip logic simple. The AppFileManager singleton
    is torn down and rebuilt around every test so each test starts with an empty
    asset library.
    """

    @pytest.fixture(autouse=True)
    def _fresh_file_manager(self, tmp_path: Path):
        """Reset the AppFileManager singleton and provide a fresh instance backed
        by an empty, offline AssetsLib for the duration of each test.

        Network-safety contract:
        - Index is constructed without a url= argument, so pooch is never called
          to fetch an index file.
        - Both indices are injected into AssetsLib, bypassing the default
          constructor branch that creates a remote Index with a hardcoded URL.
        - AppFileManager receives the pre-built assets object, so download_all()
          is never called.
        - Because the remote Index starts empty (no yaml file on disk), find() and
          find_all() never reach the _retrieve_remote branch that would trigger a
          pooch download.
        """
        if hasattr(AppFileManager, "_instance"):
            delattr(AppFileManager, "_instance")
        idx_path = tmp_path / "indices"
        idx_path.mkdir()
        remote = Index(file_name="remote.yaml", path=idx_path)
        local = Index(file_name="local.yaml", path=idx_path)
        assets = AssetsLib(remote, local, idx_path / "cache")
        self._fm = AppFileManager(tmp_path / "app", assets)
        yield
        if hasattr(AppFileManager, "_instance"):
            delattr(AppFileManager, "_instance")

    def _ion_with_file(self, tmp_path: Path, name: str = "TestIon") -> Ion:
        """Create an Ion that has a real .itp file staged in the manager."""
        itp = tmp_path / f"{name}.itp"
        itp.write_text("placeholder")
        ion = Ion(name=name)
        ion.paths = [itp]
        return ion

    # --- load ---

    def test_load_raises_for_missing_asset(self):
        with pytest.raises(LookupError):
            Ion.load("NonExistentIon")

    def test_load_raises_when_already_staged(self, tmp_path: Path):
        """Loading an asset whose files are still staged in the working area is
        rejected: the staged files mean an object tied to that name already
        exists, and loading would make it ambiguous which one is meant."""
        ion = self._ion_with_file(tmp_path)
        ion.save()

        with pytest.raises(FileExistsError):
            Ion.load(ion.name)

    # --- save ---

    def test_save_registers_asset_in_library(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)

        ion.save()

        assert self._fm._assets_lib.find("ions", name=ion.name)

    def test_save_duplicate_raises_value_error(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)
        ion.save()

        with pytest.raises(ValueError):
            ion.save()

    def test_save_overwrite_does_not_raise(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)
        ion.save()

        ion.save(overwrite=True)

    def test_save_copies_files_to_local_assets(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)

        ion.save()

        local_dir = self._fm.local_assets_path / "ions" / ion.name
        assert local_dir.exists() and any(local_dir.iterdir())

    def test_save_writes_ser_data_yaml(self, tmp_path: Path):
        """save() must write ser_data.yaml containing the full to_dict() state."""
        ion = self._ion_with_file(tmp_path)

        ion.save()

        ser_data_path = self._fm.local_assets_path / "ions" / ion.name / "ser_data.yaml"
        assert ser_data_path.is_file()

    # --- save + load roundtrip ---

    def test_roundtrip_preserves_name(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)
        ion.save()
        # Clear the working area so the asset is no longer staged, mimicking a
        # fresh session in which the saved asset can be loaded back unambiguously.
        self._fm.clean_temp("Ion", ion.name)

        loaded = Ion.load(ion.name)

        assert loaded.name == ion.name

    def test_roundtrip_files_are_accessible(self, tmp_path: Path):
        ion = self._ion_with_file(tmp_path)
        ion.save()
        self._fm.clean_temp("Ion", ion.name)

        loaded = Ion.load(ion.name)

        assert loaded.paths
        assert all(p.exists() for p in loaded.paths)
