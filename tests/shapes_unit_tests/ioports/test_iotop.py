"""Unit tests for `shapes.ioports.iotop`.

Currently covers `Topology.net_charge` - a thin reduction added to the `Topology`
base so both ITPTopology and PSFTopology gain it together. It is exercised through
`ITPTopology` on real .itp files (the suffix registry via `Topology.from_file`),
since the per-atom `.charge` contract is what the reduction sums over.
"""

import pytest

from shapes.ioports.iotop import Topology, ITPTopology


def _write_itp(tmp_path, name, charges):
    """Write a minimal single-residue .itp with the given per-atom charges."""
    lines = [
        "[ moleculetype ]",
        "; name nrexcl",
        f"{name} 3",
        "",
        "[ atoms ]",
        "; nr type resnr residue atom cgnr charge mass",
    ]
    for i, q in enumerate(charges, 1):
        lines.append(f"{i} CT 1 {name} A{i} {i} {q:.5f} 12.0")
    path = tmp_path / f"{name}.itp"
    path.write_text("\n".join(lines) + "\n")
    return path


class TestTopologyNetCharge:
    def test_positive_net_charge(self, tmp_path):
        itp = _write_itp(tmp_path, "CAT", [0.5, 0.5])
        top = Topology.from_file(itp)
        assert top.net_charge == 1.0

    def test_negative_net_charge(self, tmp_path):
        itp = _write_itp(tmp_path, "ANI", [-1.0])
        top = Topology.from_file(itp)
        assert top.net_charge == -1.0

    def test_zwitterionic_is_neutral(self, tmp_path):
        # equal and opposite partial charges -> nets to zero (modulo float rounding)
        itp = _write_itp(tmp_path, "ZWI", [0.8, -0.3, -0.5])
        top = Topology.from_file(itp)
        assert top.net_charge == pytest.approx(0.0, abs=1e-9)

    def test_sums_over_all_atoms_held(self, tmp_path):
        # the reduction sums over whatever atoms the topology holds, no special-casing
        itp = _write_itp(tmp_path, "MULTI", [0.1, 0.2, -0.05, 0.15])
        top = Topology.from_file(itp)
        assert top.net_charge == 0.4

    def test_empty_topology_is_zero(self):
        # no atoms held -> empty sum is 0
        top = ITPTopology()
        assert top.net_charge == 0.0
