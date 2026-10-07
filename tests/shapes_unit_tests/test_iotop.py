"""Tests for GROMACS topology parameter and inline-comment preservation."""

from pathlib import Path

import pytest

from shapes.ioports.iotop import ITPTopology


def _itp_text(angle_line, dihedral_lines=()):
    lines = [
        "[ moleculetype ]",
        "TEST 3",
        "",
        "[ atoms ]",
        "1 CT 1 TEST A1 1 0.0 12.011",
        "2 CT 1 TEST A2 2 0.0 12.011",
        "3 CT 1 TEST A3 3 0.0 12.011",
        "4 CT 1 TEST A4 4 0.0 12.011",
        "",
        "[ angles ]",
        angle_line,
    ]
    if dihedral_lines:
        lines.extend(("", "[ dihedrals ]", *dihedral_lines))
    return "\n".join(lines) + "\n"


def test_itp_reads_eight_fields_and_preserves_inline_comments(tmp_path):
    source = tmp_path / "extended.itp"
    source.write_text(
        _itp_text(
            "1 2 3 5 109.5 502.08 0.2466 21756.8 ; Urey-Bradley angle",
            (
                "1 2 3 4 9 0.0 0.9623 3.0 ; proper dihedral",
                "1 2 3 4 2 180.0 4.6 2.0 ; improper dihedral",
            ),
        )
    )

    topology = ITPTopology(source, "r")

    assert topology.angles[0].fprm == pytest.approx(
        (109.5, 502.08, 0.2466, 21756.8)
    )
    assert topology.angles[0].comment == "Urey-Bradley angle"
    assert topology.dihedrals[0].fprm == pytest.approx((0.0, 0.9623, 3.0))
    assert topology.dihedrals[0].comment == "proper dihedral"
    assert topology.impropers[0].fprm == pytest.approx((180.0, 4.6, 2.0))
    assert topology.impropers[0].comment == "improper dihedral"


def test_itp_round_trip_preserves_extended_parameters_and_comments(tmp_path):
    source = tmp_path / "source.itp"
    output = tmp_path / "output.itp"
    source.write_text(
        _itp_text(
            "1 2 3 5 109.5 502.08 0.2466 21756.8 ; angle comment",
            ("1 2 3 4 2 180.0 4.6 2.0 ; improper comment",),
        )
    )
    topology = ITPTopology(source, "r")
    writer = ITPTopology(output, "w")
    writer.parameters = topology.parameters

    writer.write()
    reread = ITPTopology(output, "r")

    assert reread.angles[0].fprm == topology.angles[0].fprm
    assert reread.angles[0].comment == "angle comment"
    assert reread.impropers[0].fprm == topology.impropers[0].fprm
    assert reread.impropers[0].comment == "improper comment"
    assert "; angle comment" in output.read_text()
    assert "; improper comment" in output.read_text()


def test_itp_rejects_more_than_eight_numerical_angle_fields(tmp_path):
    source = tmp_path / "too_many.itp"
    source.write_text(_itp_text("1 2 3 5 1.0 2.0 3.0 4.0 5.0 ; nine fields"))

    with pytest.raises(OSError, match="Too many entries"):
        ITPTopology(source, "r")


def test_existing_charmm_lipid_itp_reads_extended_urey_bradley_angles():
    source = (
        Path(__file__).parents[2]
        / "assets"
        / "components"
        / "lipids"
        / "DPPC"
        / "DPPC_DLF.itp"
    )

    topology = ITPTopology(source, "r")
    extended_angles = [angle for angle in topology.angles if len(angle.fprm) == 4]

    assert extended_angles
    assert extended_angles[0].func == 5


def test_hash_directive_interrupts_section_until_next_recognized_header(tmp_path):
    source = tmp_path / "preprocessed.itp"
    source.write_text(
        """[ moleculetype ]
TEST 3

[ atoms ]
1 CT 1 TEST A1 1 0.0 12.011
2 CT 1 TEST A2 2 0.0 12.011
3 CT 1 TEST A3 3 0.0 12.011
4 CT 1 TEST A4 4 0.0 12.011
#ifdef EXTRA_ATOM
5 CT 1 TEST IGNORED1 5 0.0 12.011
#endif
6 CT 1 TEST IGNORED2 6 0.0 12.011
[ virtual_sites2 ]
7 CT 1 TEST IGNORED3 7 0.0 12.011

[ bonds ]
1 2 1 0.15 1000.0
#include "extra-bonds.itp"
2 3 1 0.15 1000.0
#endif
3 4 1 0.15 1000.0

[ angles ]
1 2 3 1 109.5 500.0
#ifdef EXTRA_ANGLE
2 3 4 1 109.5 500.0

[ dihedrals ]
1 2 3 4 9 0.0 1.0 3.0
#endif
4 3 2 1 9 0.0 1.0 3.0
"""
    )

    topology = ITPTopology(source, "r")

    assert [atom.name for atom in topology.atoms] == ["A1", "A2", "A3", "A4"]
    assert [bond.indx for bond in topology.bonds] == [(0, 1)]
    assert [angle.indx for angle in topology.angles] == [(0, 1, 2)]
    assert [dihedral.indx for dihedral in topology.dihedrals] == [(0, 1, 2, 3)]
