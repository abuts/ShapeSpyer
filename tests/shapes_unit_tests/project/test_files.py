from pathlib import Path

import pytest
import yaml

from shapes.project.assets_lib import AssetsLib, Index
from shapes.project.files import ProjectFileManager, AppFileManager


@pytest.fixture
def remote_index(tmp_path):
    file_name = "remote.yaml"
    url = "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/index.yml"
    index = Index(file_name=file_name, path=tmp_path, url=url)
    return index


@pytest.fixture
def local_index(tmp_path):
    file_name = "local.yaml"
    file_path = tmp_path / file_name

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
        "test_type_4s": [
            {
                "name": "type_4_item_1",
                "paths": [""],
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
            for path in item["paths"]:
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

    def test_load_asset_from_lib_success(self, file_manager: AppFileManager):
        """Test successful asset loading.
        Gets metadata from assets, copies the paths to a file managers unbound dir.
        Assets mocks just provides the data.
        Index describes physical storage and convention is that types in code are
        transformed into lower case and plural in physical storage: Ion -> ions
        """
        search_type = "test_type_1"
        expected_asset_name = "type_1_item_1"
        expected_file_name = "actual_file1"
        upa_path = file_manager._items_root
        expected_path = upa_path / search_type / expected_asset_name / expected_file_name

        result = file_manager.load_asset_from_lib(search_type, expected_asset_name)

        assert result["name"] == expected_asset_name
        assert expected_path.is_file()

    def test_load_asset_from_lib_faulty_index(self, file_manager: AppFileManager):
        """Test unsuccessful asset loading due to mismatch between index and file system.
        test_type_4 in local index fixture contains empty string as one of the paths.
        """
        search_type = "test_type_4"
        expected_asset_name = "type_4_item_1"

        with pytest.raises(LookupError):
            file_manager.load_asset_from_lib(search_type, expected_asset_name)

    def test_load_asset_from_lib_empty_paths(self, file_manager: AppFileManager):
        """Test unsuccessful asset loading due to empty list of paths in the index item."""
        search_type = "test_type_3"
        expected_asset_name = "type_3_item_1"
        expected_path = file_manager._items_root / search_type / expected_asset_name

        file_manager.load_asset_from_lib(search_type, expected_asset_name)

        assert len(tuple(expected_path.iterdir())) == 0

    def test_load_asset_from_lib_not_found(self, file_manager: AppFileManager):
        """Test loading non-existent asset raises LookupError"""

        with pytest.raises(LookupError):
            file_manager.load_asset_from_lib("Shape", "nonexistent")

    def test_locate_asset_type_name_not_found(self, file_manager: AppFileManager):
        """Test locate raises ValueError when asset type not found"""

        with pytest.raises(ValueError):
            file_manager.locate("NonExistent", "asset")

    def test_save_asset_to_lib_already_exists(self, file_manager: AppFileManager):
        """Test save raises ValueError when asset already exists"""
        search_type = "test_type_2"
        expected_asset_name = "type_2_item_1"
        existing_item = file_manager.load_asset_from_lib(search_type, expected_asset_name)

        with pytest.raises(ValueError):
            file_manager.save_asset_to_lib(search_type, existing_item)

    def test_save_asset_to_lib_no_paths(self, file_manager: AppFileManager):
        """Test save raises ValueError when no paths provided"""
        search_type = "test_type_2"
        expected_asset_name = "type_2_item_1"
        existing_item = file_manager.load_asset_from_lib(search_type, expected_asset_name)

        with pytest.raises(ValueError):
            file_manager.save_asset_to_lib(search_type, existing_item)

    def test_update_project_path(self, file_manager: AppFileManager):
        """Test project path update"""
        file_manager.update_project_path("/old/path")
        file_manager.update_project_path("/other/path")

        file_manager.update_project_path("/new/path", "/old/path")

        assert "/old/path" not in file_manager.available_projects
        assert "/new/path" in file_manager.available_projects
        assert "/other/path" in file_manager.available_projects

    def test_clean_temp_all(self, file_manager: AppFileManager):
        """Test deleting all unbound assets"""
        search_type = "test_type_2"
        expected_asset_name = "type_2_item_1"
        file_manager.load_asset_from_lib(search_type, expected_asset_name)
        expected_path = file_manager._items_root / search_type / expected_asset_name

        file_manager.clean_temp()

        assert not expected_path.exists()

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

    def test_move_project_directory_success(
        self,
        tmp_path: Path,
        file_manager: AppFileManager,
        project_manager: ProjectFileManager,
    ):
        asset_type = "Component"
        asset_name = "TestComponent"
        asset_rel_path = Path(asset_type) / asset_name / "test_component_file"
        file_manager.load_asset_from_lib(asset_type, asset_name)
        old_paths = file_manager.locate(asset_type, asset_name)
        project_manager.move_from_custom(asset_type, asset_name, old_paths)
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
        asset_rel_path = Path(asset_type) / asset_name / "test_component_file"
        file_manager.load_asset_from_lib(asset_type, asset_name)
        old_paths = file_manager.locate(asset_type, asset_name)
        project_manager.move_from_custom(asset_type, asset_name, old_paths)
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
        """Test move raises ValueError when target directory not empty"""
        asset_type = "Component"
        asset_name = "TestComponent"
        file_manager.load_asset_from_lib(asset_type, asset_name)
        old_paths = file_manager.locate(asset_type, asset_name)
        project_manager.move_from_custom(asset_type, asset_name, old_paths)
        new_proj_path = tmp_path / "NewPath"
        new_proj_path.touch()

        with pytest.raises(ValueError):
            project_manager.move_all(new_proj_path)
