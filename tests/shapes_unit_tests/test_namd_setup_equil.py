"""Tests for NAMD equilibration setup controls."""

from scripts.namd_setup_equil import update_constant_area


def test_constant_area_override_is_enabled():
    """An explicit yes replaces the template directive."""
    line = "useConstantArea       no  ;# template default\n"

    assert update_constant_area(line, "yes") == "useConstantArea       yes\n"


def test_constant_area_override_can_be_disabled():
    """An explicit no is also supported."""
    line = "useConstantArea       yes\n"

    assert update_constant_area(line, "no") == "useConstantArea       no\n"


def test_constant_area_default_preserves_template():
    """Existing callers retain the template value when no override is given."""
    line = "useConstantArea       no  ;# template default\n"

    assert update_constant_area(line, None) == line


def test_other_namd_directives_are_unchanged():
    """The override only modifies useConstantArea."""
    line = "useFlexibleCell       yes\n"

    assert update_constant_area(line, "yes") == line


def test_namd_relative_path_uses_posix_separators(tmp_path):
    """Generated relative paths use forward slashes even on Windows."""
    from scripts.namd_setup_equil import namd_relative_path

    cfg = tmp_path / "run" / "equil.conf"
    target = tmp_path / "toppar" / "par_all36_lipid.prm"
    rel = namd_relative_path(str(target), str(cfg))
    assert "\\" not in rel
    assert rel == "../toppar/par_all36_lipid.prm"
