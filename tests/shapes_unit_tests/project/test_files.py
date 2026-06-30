from pathlib import Path

import pytest
import yaml

from shapes.project.assets_lib import AssetsLib, Index
from shapes.project.files import ProjectFileManager, AppFileManager


@pytest.fixture
def remote_index(tmp_path):
    file_name = "remote.yaml"
    index = Index(file_name=file_name, path=tmp_path)
    return index


@pytest.fixture
def local_index(tmp_path):
    file_name = "local.yaml"
    file_path = tmp_path / file_name

    ser_data_content = {"name": "type_5_item_1", "custom_field": "custom_value"}
    ser_data_file = tmp_path / "ser_data_file.yaml"
    with ser_data_file.open("w", encoding="utf-8") as f:
        yaml.safe_dump(ser_data_content, f)

    # should be possible to store wherever, while FM ensures savings to specific place
    index_dict = {
        "test_type_1s": [
            {
                "name": "type_1_item_1",
                "paths": [str(tmp_path / "actual_file1")],
            },
        ],
        "test_type_2s": [
            {
                "name": "type_2_item_1",
                "paths": [str(tmp_path / "actual_file1")],
            },
            {
                "name": "type_2_item_2",
                "paths": [
                    str(tmp_path / "actual_file2"),
                    str(tmp_path / "actual_file2_2"),
                ],
            },
        ],
        "test_type_3s": [
            {
                "name": "type_3_item_1",
                "paths": [],
            },
        ],
        "test_type_5s": [
            {
                "name": "type_5_item_1",
                "paths": [],
                "ser_data": str(ser_data_file),
            },
            {
                "name": "type_5_item_2",
                "paths": [],
                "ser_data": str(tmp_path / "nonexistent_ser_data.yaml"),
            },
        ],
        "components": [
            {
                "name": "TestComponent",
                "paths": [
                    str(tmp_path / "test_component_file"),
                    str(tmp_path / "test_component_top_file.itp"),
                ],
            },
        ],
    }

    with file_path.open("w", encoding="utf-8") as fstream:
        yaml.safe_dump(index_dict, fstream)

    for item_lists in index_dict.values():
        for item in item_lists:
            for path in item.get("paths", []):
                if path:
                    Path(path).touch()

    index = Index(file_name=file_name, path=tmp_path)
    index.save()
    return index


@pytest.fixture
def assets(tmp_path, remote_index, local_index):
    assets_path = tmp_path / "tempAssets"
    return AssetsLib(remote_index, local_index, assets_path)


@pytest.fixture
def file_manager(tmp_path, assets):
    fm_path = tmp_path / "FMinnerTestPath"
    if hasattr(AppFileManager, "_instance"):
        delattr(AppFileManager, "_instance")
    fm = AppFileManager(fm_path, assets)
    return fm


@pytest.fixture
def project_manager(tmp_path):
    project_path = tmp_path / "TestProject"
    pm = ProjectFileManager(project_path)
    return pm


class TestFileManager:
    """Tests for AppFileManager class"""

    def test_singleton_pattern(self, file_manager: AppFileManager):
        """Test that AppFileManager implements singleton pattern"""
        fm2 = AppFileManager()

        assert file_manager is fm2

    def test_get_asset_record_success(self, file_manager: AppFileManager):
        """Test that get_asset_record returns name and paths from the index.
        No files are staged to _items_root; callers handle that via fork_from_custom.
        Convention: type names are lowercased and pluralized in the index (Ion -> ions).
        """
        search_type = "test_type_1"
        expected_asset_name = "type_1_item_1"

        result = file_manager.get_asset_record(search_type, expected_asset_name)

        assert result["name"] == expected_asset_name
        assert "paths" in result
        assert not (file_manager._items_root / search_type / expected_asset_name).exists()

    def test_get_asset_record_with_ser_data(self, file_manager: AppFileManager):
        """Test that when ser_data points to a valid yaml file its content is
        loaded into the ser_data field of the returned record."""
        search_type = "test_type_5"
        asset_name = "type_5_item_1"

        result = file_manager.get_asset_record(search_type, asset_name)

        assert result["name"] == asset_name
        assert "ser_data" in result
        assert result["ser_data"]["custom_field"] == "custom_value"

    def test_get_asset_record_ser_data_missing(self, file_manager: AppFileManager):
        """Test that when ser_data points to a non-existent file a fallback record
        with name and paths is returned and ser_data is not present in the result."""
        search_type = "test_type_5"
        asset_name = "type_5_item_2"

        result = file_manager.get_asset_record(search_type, asset_name)

        assert result["name"] == asset_name
        assert "ser_data" not in result

    def test_get_asset_record_empty_paths(self, file_manager: AppFileManager):
        """Test that a record with no paths is returned as-is without creating
        any directories in _items_root."""
        search_type = "test_type_3"
        asset_name = "type_3_item_1"

        result = file_manager.get_asset_record(search_type, asset_name)

        assert result["paths"] == []
        assert not (file_manager._items_root / search_type / asset_name).exists()

    def test_get_asset_record_not_found(self, file_manager: AppFileManager):
        """Test loading non-existent asset raises LookupError"""

        with pytest.raises(LookupError):
            file_manager.get_asset_record("Shape", "nonexistent")

    def test_locate_asset_type_name_not_found(self, file_manager: AppFileManager):
        """Test locate raises ValueError when asset type not found"""

        with pytest.raises(ValueError):
            file_manager.locate("NonExistent", "asset")

    def test_save_asset_to_lib_already_exists(self, file_manager: AppFileManager):
        """Test register raises when the asset name is already in the index.

        The duplicate-name guard lives in ``BaseAsset.save``; ``register_asset_in_lib``
        itself no longer pre-checks, so a duplicate surfaces as the PermissionError
        raised by the underlying asset index when the entry is added.
        """
        search_type = "test_type_2"
        asset_name = "type_2_item_1"
        asset_dir = file_manager.prepare_path(search_type, asset_name)
        (asset_dir / f"{asset_name}.itp").write_text("placeholder")
        ser_data = {"name": asset_name}

        with pytest.raises(PermissionError):
            file_manager.register_asset_in_lib(search_type, asset_name, ser_data)

    def test_save_asset_to_lib_no_paths(self, file_manager: AppFileManager):
        """Test register raises ValueError when the asset has no located files"""
        asset_name = "brand_new_asset"
        file_manager.prepare_path("test_type_2", asset_name)
        ser_data = {"name": asset_name}

        with pytest.raises(ValueError):
            file_manager.register_asset_in_lib("test_type_2", asset_name, ser_data)

    def test_save_asset_to_lib_no_ser_data(self, file_manager: AppFileManager):
        """Test register without ser_data: asset is indexed, no ser_data.yaml written."""
        asset_type = "test_type_2"
        asset_name = "plain_asset"
        asset_dir = file_manager.prepare_path(asset_type, asset_name)
        itp_file = asset_dir / f"{asset_name}.itp"
        itp_file.write_text("placeholder")

        file_manager.register_asset_in_lib(asset_type, asset_name)

        record = file_manager.get_asset_record(asset_type, asset_name)
        assert any(itp_file.name in str(p) for p in record["paths"])
        assert "ser_data" not in record
        ser_data_path = (
            file_manager.local_assets_path / "test_type_2s" / asset_name / "ser_data.yaml"
        )
        assert not ser_data_path.exists()

    def test_save_asset_to_lib_success(self, file_manager: AppFileManager):
        """Test register writes ser_data.yaml and registers the asset in the index."""
        asset_type = "test_type_2"
        asset_name = "brand_new_asset"
        asset_dir = file_manager.prepare_path(asset_type, asset_name)
        itp_file = asset_dir / f"{asset_name}.itp"
        itp_file.write_text("placeholder")
        ser_data = {"name": asset_name, "custom_field": "saved_value"}

        file_manager.register_asset_in_lib(asset_type, asset_name, ser_data)

        record = file_manager.get_asset_record(asset_type, asset_name)
        assert record["name"] == asset_name
        assert any(itp_file.name in str(p) for p in record["paths"])
        assert record["ser_data"]["custom_field"] == "saved_value"
        ser_data_path = (
            file_manager.local_assets_path / "test_type_2s" / asset_name / "ser_data.yaml"
        )
        assert ser_data_path.is_file()

    def test_update_project_path(self, file_manager: AppFileManager):
        """Test project path update"""
        file_manager.update_project_path("/old/path")
        file_manager.update_project_path("/other/path")

        file_manager.update_project_path("/new/path", "/old/path")

        assert "/old/path" not in file_manager.available_projects
        assert "/new/path" in file_manager.available_projects
        assert "/other/path" in file_manager.available_projects

    def test_clean_temp_all(self, file_manager: AppFileManager):
        """Test deleting all temp assets"""
        asset_class_name = "test_type_2"
        asset_name = "type_2_item_1"
        asset_path = file_manager.prepare_path(asset_class_name, asset_name)
        (asset_path / "dummy_file").touch()

        file_manager.clean_temp()

        assert not asset_path.exists()

    def test_export_asset_not_found(self, file_manager: AppFileManager):
        """Test export raises ValueError when asset not found"""

        with pytest.raises(ValueError):
            file_manager.export("Shape", "asset", "/export/path")


class TestProjectFileManager:
    """Tests for ProjectFileManager class"""

    def test_export_asset_not_in_project(self, project_manager: ProjectFileManager):
        """Test export raises ValueError when asset not in project"""

        with pytest.raises(ValueError):
            project_manager.export("ForceField", "nonexistent", "/export/path")

    def _stage_component_in_project(
        self,
        file_manager: AppFileManager,
        project_manager: ProjectFileManager,
        asset_type: str,
        asset_name: str,
    ) -> None:
        """Stage a component from the library into the project manager.

        get_asset_record returns the index record; fork_from_custom stages the
        files into _items_root (renaming the stem to asset_name for Components),
        after which locate finds them for the subsequent move into the project.
        """
        record = file_manager.get_asset_record(asset_type, asset_name)
        old_paths = list(map(Path, record["paths"]))
        file_manager.fork_from_custom(asset_type, asset_name, old_paths)
        old_paths = file_manager.locate(asset_type, asset_name)
        project_manager.move_from_custom(asset_type, asset_name, old_paths)

    def test_move_project_directory_success(
        self,
        tmp_path: Path,
        file_manager: AppFileManager,
        project_manager: ProjectFileManager,
    ):
        asset_type = "Component"
        asset_name = "TestComponent"
        # fork_from_custom renames the file stem to asset_name for Component types
        asset_rel_path = Path(asset_type) / asset_name / asset_name
        self._stage_component_in_project(file_manager, project_manager, asset_type, asset_name)
        previous_path = project_manager._items_root / asset_rel_path
        new_proj_path = tmp_path / "NewPath"
        expected_new_path = new_proj_path / asset_rel_path

        project_manager.move_all(new_proj_path)

        assert not previous_path.exists()
        assert expected_new_path.exists()

    def test_move_project_directory_not_empty(
        self,
        tmp_path: Path,
        file_manager: AppFileManager,
        project_manager: ProjectFileManager,
    ):
        """Test move raises ValueError when target directory not empty"""
        asset_type = "Component"
        asset_name = "TestComponent"
        asset_rel_path = Path(asset_type) / asset_name / asset_name
        self._stage_component_in_project(file_manager, project_manager, asset_type, asset_name)
        new_proj_path = tmp_path / "NewPath"
        expected_new_path = new_proj_path / asset_rel_path
        expected_new_path.mkdir(parents=True)

        with pytest.raises(ValueError):
            project_manager.move_all(new_proj_path)

    def test_move_project_directory_is_file(
        self,
        tmp_path: Path,
        file_manager: AppFileManager,
        project_manager: ProjectFileManager,
    ):
        """Test move raises ValueError when target path is an existing file"""
        asset_type = "Component"
        asset_name = "TestComponent"
        self._stage_component_in_project(file_manager, project_manager, asset_type, asset_name)
        new_proj_path = tmp_path / "NewPath"
        new_proj_path.touch()

        with pytest.raises(ValueError):
            project_manager.move_all(new_proj_path)
