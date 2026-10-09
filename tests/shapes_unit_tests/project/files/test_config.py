import os
from pathlib import Path

import platformdirs
import pytest
import yaml

from shapes.project.files.config import APP_AUTHOR, APP_NAME, Config

DEFAULT_APP_PATH = Path(platformdirs.user_data_dir(APP_NAME, APP_AUTHOR, roaming=True)).resolve()


class TestConfig:
    """Tests for Config construction and Config.file."""

    def test_file_is_given_file_resolved_even_if_missing(self, tmp_path):
        config = Config(tmp_path / "sub" / ".." / "config.yaml")

        assert config.file == (tmp_path / "config.yaml").resolve()

    def test_file_home_shorthand_expanded(self):
        config = Config(Path("~/shapespyer-no-such-dir/config.yaml"))

        assert config.file == (Path.home() / "shapespyer-no-such-dir" / "config.yaml").resolve()

    def test_directory_as_file_raises(self, tmp_path):
        with pytest.raises(IsADirectoryError, match="is a directory"):
            Config(tmp_path)

    def test_missing_file_gives_default_paths(self, tmp_path):
        config = Config(tmp_path / "config.yaml")

        assert config.app_path == DEFAULT_APP_PATH
        assert config.projects_path == DEFAULT_APP_PATH / "Projects"

    def test_empty_file_gives_default_paths(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("", encoding="utf-8")

        config = Config(config_file)

        assert config.app_path == DEFAULT_APP_PATH
        assert config.projects_path == DEFAULT_APP_PATH / "Projects"

    def test_file_name_too_long_gives_default_paths(self, tmp_path):
        config = Config(tmp_path / ("x" * 300 + ".yaml"))

        assert config.app_path == DEFAULT_APP_PATH
        assert config.projects_path == DEFAULT_APP_PATH / "Projects"

    @pytest.mark.skipif(
        os.name == "nt" or os.geteuid() == 0, reason="needs POSIX permissions and a non-root user"
    )
    def test_unreadable_file_gives_default_paths(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: app\n", encoding="utf-8")
        config_file.chmod(0o000)

        config = Config(config_file)

        assert config.app_path == DEFAULT_APP_PATH
        assert config.projects_path == DEFAULT_APP_PATH / "Projects"

    def test_invalid_yaml_raises(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: [unclosed\n", encoding="utf-8")

        with pytest.raises(ValueError, match="is not valid YAML"):
            Config(config_file)

    def test_non_utf8_file_raises(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_bytes("app_path: données\n".encode("latin-1"))

        with pytest.raises(ValueError, match="is not valid YAML"):
            Config(config_file)

    def test_non_mapping_file_raises(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("- app_path: app\n", encoding="utf-8")

        with pytest.raises(TypeError, match="holds a list"):
            Config(config_file)


class TestConfigAppPath:
    """Tests for Config.app_path."""

    def test_relative_value_read_against_config_directory(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: app\n", encoding="utf-8")

        assert Config(config_file).app_path == (tmp_path / "app").resolve()

    def test_absolute_value_kept(self, tmp_path):
        app_dir = tmp_path / "elsewhere" / "app"
        config_file = tmp_path / "config.yaml"
        config_file.write_text(f"app_path: {app_dir}\n", encoding="utf-8")

        assert Config(config_file).app_path == app_dir.resolve()

    def test_home_shorthand_expanded(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: ~/shapes-data\n", encoding="utf-8")

        assert Config(config_file).app_path == (Path.home() / "shapes-data").resolve()

    @pytest.mark.parametrize("value", ["123", "true"])
    def test_non_path_value_raises(self, tmp_path, value):
        config_file = tmp_path / "config.yaml"
        config_file.write_text(f"app_path: {value}\n", encoding="utf-8")
        config = Config(config_file)

        with pytest.raises(TypeError, match="a directory path is expected"):
            config.app_path

    def test_set_relative_path_read_against_working_directory(self, tmp_path):
        config = Config(tmp_path / "config.yaml")

        config.app_path = "shapes-data"

        assert config.app_path == (Path.cwd() / "shapes-data").resolve()

    def test_set_home_shorthand_expanded(self, tmp_path):
        config = Config(tmp_path / "config.yaml")

        config.app_path = "~/shapes-data"

        assert config.app_path == (Path.home() / "shapes-data").resolve()

    def test_set_none_restores_default(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: app\n", encoding="utf-8")
        config = Config(config_file)

        config.app_path = None

        assert config.app_path == DEFAULT_APP_PATH


class TestConfigProjectsPath:
    """Tests for Config.projects_path."""

    def test_default_follows_app_path(self, tmp_path):
        config = Config(tmp_path / "config.yaml")

        config.app_path = tmp_path / "app"

        assert config.projects_path == (tmp_path / "app" / "Projects").resolve()

    def test_relative_value_read_against_config_directory(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: app\nprojects_path: projects\n", encoding="utf-8")

        assert Config(config_file).projects_path == (tmp_path / "projects").resolve()

    def test_set_none_follows_app_path_again(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: app\nprojects_path: projects\n", encoding="utf-8")
        config = Config(config_file)

        config.projects_path = None

        assert config.projects_path == (tmp_path / "app" / "Projects").resolve()


class TestConfigIndexUrl:
    """Tests for Config.index_url."""

    def test_missing_value_gives_main_index(self, tmp_path):
        config = Config(tmp_path / "config.yaml")

        assert config.index_url == "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/index.yml"

    def test_value_from_file_used(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        url = "https://gitlab.com/simnavi/shapespyer/-/raw/develop/assets/index.yml"
        config_file.write_text(f"index_url: {url}\n", encoding="utf-8")
        config = Config(config_file)

        assert config.index_url == url

    @pytest.mark.parametrize("value", ["123", "true"])
    def test_non_string_value_raises(self, tmp_path, value):
        config_file = tmp_path / "config.yaml"
        config_file.write_text(f"index_url: {value}\n", encoding="utf-8")
        config = Config(config_file)

        with pytest.raises(TypeError, match="a URL is expected"):
            config.index_url

    def test_set_none_restores_default(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text(
            "index_url: https://gitlab.com/simnavi/shapespyer/-/raw/develop/assets/index.yml\n",
            encoding="utf-8",
        )
        config = Config(config_file)

        config.index_url = None

        assert config.index_url == "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/index.yml"


class TestConfigGmxExecutable:
    """Tests for Config.gmx_executable."""

    def test_missing_value_gives_gmx(self, tmp_path):
        config = Config(tmp_path / "config.yaml")

        assert config.gmx_executable == "gmx"

    @pytest.mark.parametrize("value", ["123", "true"])
    def test_non_string_value_raises(self, tmp_path, value):
        config_file = tmp_path / "config.yaml"
        config_file.write_text(f"gmx_executable: {value}\n", encoding="utf-8")
        config = Config(config_file)

        with pytest.raises(TypeError, match="a program name or path is expected"):
            config.gmx_executable

    def test_set_none_restores_default(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("gmx_executable: gmx_mpi\n", encoding="utf-8")
        config = Config(config_file)

        config.gmx_executable = None

        assert config.gmx_executable == "gmx"


class TestConfigGmxVersion:
    """Tests for Config.gmx_version, Config.gmx_problem and Config.gmx_thread_mpi."""

    def test_missing_program_gives_no_version_and_names_it(self, tmp_path):
        config = Config(tmp_path / "config.yaml")
        config.gmx_executable = tmp_path / "no-gmx"

        assert config.gmx_version is None
        assert config.gmx_problem == f"{tmp_path / 'no-gmx'} not found"

    def test_missing_program_gives_no_build_kind(self, tmp_path):
        config = Config(tmp_path / "config.yaml")
        config.gmx_executable = tmp_path / "no-gmx"

        assert config.gmx_thread_mpi is None

    def test_changed_program_checked_again(self, tmp_path):
        config = Config(tmp_path / "config.yaml")
        config.gmx_executable = tmp_path / "no-gmx"
        config.gmx_problem

        config.gmx_executable = tmp_path / "other-gmx"

        assert config.gmx_problem == f"{tmp_path / 'other-gmx'} not found"


class TestConfigSave:
    """Tests for Config.save."""

    def test_setting_not_written_before_save(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config = Config(config_file)

        config.app_path = tmp_path / "app"

        assert not config_file.exists()

    def test_saved_settings_read_back(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config = Config(config_file)
        config.app_path = tmp_path / "app"
        config.projects_path = tmp_path / "projects"
        config.gmx_executable = tmp_path / "bin" / "gmx"

        config.save()

        reread = Config(config_file)
        assert reread.app_path == (tmp_path / "app").resolve()
        assert reread.projects_path == (tmp_path / "projects").resolve()
        assert reread.gmx_executable == str(tmp_path / "bin" / "gmx")

    def test_relative_setting_read_back_against_working_directory(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config = Config(config_file)
        config.app_path = "shapes-data"

        config.save()

        assert Config(config_file).app_path == (Path.cwd() / "shapes-data").resolve()

    def test_save_creates_missing_directories(self, tmp_path):
        config_file = tmp_path / "a" / "b" / "config.yaml"

        Config(config_file).save()

        assert config_file.is_file()

    def test_save_keeps_other_keys(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("theme: dark\n", encoding="utf-8")
        config = Config(config_file)
        config.app_path = tmp_path / "app"

        config.save()

        saved = yaml.safe_load(config_file.read_text(encoding="utf-8"))
        assert saved == {"theme": "dark", "app_path": str((tmp_path / "app").resolve())}

    def test_save_keeps_key_order(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("theme: dark\napp_path: app\nlanguage: en\n", encoding="utf-8")
        config = Config(config_file)
        config.app_path = tmp_path / "elsewhere"

        config.save()

        saved = yaml.safe_load(config_file.read_text(encoding="utf-8"))
        assert list(saved) == ["theme", "app_path", "language"]

    def test_save_drops_setting_reset_to_none(self, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("app_path: app\n", encoding="utf-8")
        config = Config(config_file)
        config.app_path = None

        config.save()

        assert Config(config_file).app_path == DEFAULT_APP_PATH

    def test_unwritable_file_raises(self, tmp_path):
        blocker = tmp_path / "blocker"
        blocker.write_text("", encoding="utf-8")
        config = Config(blocker / "config.yaml")

        with pytest.raises(PermissionError, match="Could not write the config"):
            config.save()
