"""Regression tests for Phase 4 CLI, packaging, and DLM I/O consolidation fixes."""

from __future__ import annotations

import importlib
import struct
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest

from scripts import _dlm_io, bash_cli, namd_resources


def test_pyproject_gmx_run_for_entrypoint() -> None:
    data = tomllib.loads(Path("pyproject.toml").read_text(encoding="utf-8"))
    scripts = data["project"]["scripts"]
    assert scripts["gmx-run-for"] == "scripts.bash_cli:gmx_run_for"


def test_bash_cli_does_not_mutate_sys_argv_and_returns_exit_code(monkeypatch) -> None:
    recorded = {}

    class DummyProcess:
        def __init__(self, cmd, **_kwargs):
            recorded["cmd"] = cmd
            self.stdout = ["line1\n"]
            self.returncode = 7

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

    orig_argv = ["prog", "--existing"]
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(sys, "argv", orig_argv.copy())
    monkeypatch.setattr(bash_cli, "Popen", DummyProcess)

    rc = bash_cli.call_script("gmx-run-for.bsh", "--extra")
    assert rc == 7
    assert sys.argv == orig_argv
    assert recorded["cmd"][0] == "bash"
    assert recorded["cmd"][1].endswith("gmx-run-for.bsh")
    assert recorded["cmd"][2:] == ["--existing", "--extra"]


def test_ana_solvent_and_solution_import_safe_and_help(monkeypatch, capsys) -> None:
    monkeypatch.setattr(sys, "argv", ["pytest"])
    for mod_name in ("scripts.ana_solvent", "scripts.ana_solution"):
        sys.modules.pop(mod_name, None)
        mod = importlib.import_module(mod_name)
        assert capsys.readouterr().out == ""
        with pytest.raises(SystemExit) as exc:
            mod.main([mod_name, "-h"])
        assert exc.value.code == 0
        out = capsys.readouterr().out
        assert "Usage:" in out


def test_help_does_not_create_log_files(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    for mod_name in (
        "scripts.ana_trajectory",
        "scripts.ana_lipid_tails",
        "scripts.shape",
        "scripts.smiles",
        "scripts.densities",
    ):
        mod = importlib.import_module(mod_name)
        with pytest.raises(SystemExit) as exc:
            mod.main([mod_name, "--help"])
        assert exc.value.code == 0
    assert list(tmp_path.glob("*.log")) == []


def test_dlm_io_history_frame_and_output_run_numpy2(tmp_path) -> None:
    hist = tmp_path / "HISTORY"
    bo = sys.byteorder
    prefix = "<" if bo == "little" else ">"
    ri = prefix + "i"
    rd = prefix + "d"

    time_val = 12.5
    nbeads = 1
    dims = (5.0, 6.0, 7.0, 0.0, 0.0, 0.0)
    gid = 1
    xyz = (1.0, 2.0, 3.0)
    payload = (
        struct.pack(rd, time_val)
        + struct.pack(ri, nbeads)
        + struct.pack(prefix + "6d", *dims)
        + struct.pack(ri, gid)
        + struct.pack(prefix + "3d", *xyz)
    )
    hist.write_bytes(b"\x00" * 16 + payload)

    out = _dlm_io.read_history_frame(str(hist), ri, rd, 0, len(payload), 16, 0)
    assert out[0] == pytest.approx(12.5)
    assert out[1:4] == pytest.approx((5.0, 6.0, 7.0))
    assert out[4][0][0] == 1
    assert np.allclose(out[4][0][1:], [1.0, 2.0, 3.0])


def test_find_toppar_dir_locates_bench_or_errors(tmp_path) -> None:
    with pytest.raises(FileNotFoundError):
        namd_resources.find_toppar_dir(tmp_path / "missing")
    found = namd_resources.find_toppar_dir()
    assert found.is_dir()
