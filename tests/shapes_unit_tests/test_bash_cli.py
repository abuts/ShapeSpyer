"""Characterization tests for scripts/bash_cli.py."""

import sys

from scripts import bash_cli


def test_call_script_returns_without_spawning_on_windows(monkeypatch):
    """On Windows, call_script logs an error and does not invoke Popen."""
    monkeypatch.setattr(sys, "platform", "win32")

    def fail_popen(*_args, **_kwargs):
        raise AssertionError("Popen should not be called on Windows")

    monkeypatch.setattr(bash_cli, "Popen", fail_popen)
    bash_cli.gmx_setup_equil()


def test_wrapper_functions_dispatch_expected_scripts(monkeypatch):
    """Verify each public wrapper delegates to its matching .bsh script name."""
    called = []
    monkeypatch.setattr(
        bash_cli,
        "call_script",
        lambda script_name, *args, **kwargs: called.append((script_name, args, kwargs)),
    )

    bash_cli.gmx_add_ions_solv("--flag")
    bash_cli.gmx_equilibrate("arg1")
    bash_cli.gmx_setup_multi()

    assert called == [
        ("gmx-add-ions-solv.bsh", ("--flag",), {}),
        ("gmx-equilibrate.bsh", ("arg1",), {}),
        ("gmx-setup-multi.bsh", (), {}),
    ]
