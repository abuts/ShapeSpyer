"""Unit tests for `shapes.sim.system.SimulationSystem` - the pure plan surface.

Targets the logic that turns trusted facts into a plan (not the parsing): the `ions`
merge / count modes, `basename` / `title`, the salt-molarity views, and every
engine-agnostic check in `validate()`. The *Data are built from `FakeTopology`; the
structure is a small real `.gro` (the only IO the pure surface needs).
"""

import pytest

from sim_seams import (
    build_system,
    make_component,
    make_ion,
    make_solvent,
    write_structure,
)
from shapes.sim.data import SaltData
from shapes.sim.system import SimulationSystem


class TestStructureFacts:
    def test_molecule_counts(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=make_ion("NAT", 1.0))],
            species=[("SDS", 60, 1)])
        assert sys.molecule_counts == {"SDS": 60}

    def test_cell_volume_nm3(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=make_ion("NAT", 1.0))],
            species=[("SDS", 60, 1)], box=(2.0, 3.0, 4.0))
        assert sys.cell_volume_nm3 == pytest.approx(24.0)


class TestIonsCountModes:
    def test_charge_mode_monovalent_equals_nmol(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=make_ion("NAT", 1.0))],
            species=[("SDS", 60, 1)])
        ion, n = sys.ions["NAT"]
        assert n == 60

    def test_charge_mode_divalent_is_double_nmol(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("CTA", [2.0], counterion=make_ion("BRA", -1.0))],
            species=[("CTA", 60, 1)])
        ion, n = sys.ions["BRA"]
        assert n == 120

    def test_match_mode_equals_nmol(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("CTA", [2.0], counterion=make_ion("BRA", -1.0),
                            counterion_count="match")],
            species=[("CTA", 60, 1)])
        assert sys.ions["BRA"][1] == 60

    def test_int_mode_verbatim(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=make_ion("NAT", 1.0),
                            counterion_count=80)],
            species=[("SDS", 60, 1)])
        assert sys.ions["NAT"][1] == 80

    def test_two_distinct_objects_same_resname_summed(self, tmp_path):
        nat_a = make_ion("NAT", 1.0)
        nat_b = make_ion("NAT", 1.0)
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=nat_a),
             make_component("DDS", [-1.0], counterion=nat_b)],
            species=[("SDS", 60, 1), ("DDS", 40, 1)])
        ion, n = sys.ions["NAT"]
        assert n == 100                # summed, not double-counted
        assert ion is nat_a            # keep-first object

    def test_counterion_and_salt_merge_per_resname(self, tmp_path):
        nat_ci = make_ion("NAT", 1.0)
        nat_salt = make_ion("NAT", 1.0)
        cla = make_ion("CLA", -1.0)
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=nat_ci)],
            species=[("SDS", 60, 1)],
            salt=SaltData(nat_salt, cla, pairs=100))
        assert sys.ions["NAT"][1] == 160       # 60 counter-ion + 100 salt
        assert sys.ions["CLA"][1] == 100


class TestNameAndTitle:
    def test_basename_component_then_ion_then_solvent(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("CTA", [2.0], counterion=make_ion("BRA", -1.0))],
            species=[("CTA", 168, 1)])
        assert sys.basename == "CTA168-BRA336-wTIP3"

    def test_title_from_composition(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("CTA", [2.0], counterion=make_ion("BRA", -1.0))],
            species=[("CTA", 168, 1)])
        assert sys.title == "CTA (168) with BRA (336) in TIP3"


class TestSaltMolarity:
    def test_set_and_report_molarity(self, tmp_path):
        nat, cla = make_ion("NAT", 1.0), make_ion("CLA", -1.0)
        sys = build_system(
            tmp_path,
            [make_component("DOPC", [0.4, -0.4])],
            species=[("DOPC", 10, 2)], box=(5.0, 5.0, 5.0),   # V = 125 nm**3
            salt=SaltData(nat, cla))
        sys.set_salt_molarity(0.15)
        assert sys.salt.pairs == round(0.6022 * 0.15 * 125.0)
        assert sys.salt_molarity == pytest.approx(0.15, abs=0.02)

    def test_no_salt_raises(self, tmp_path):
        sys = build_system(
            tmp_path, [make_component("DOPC", [0.4, -0.4])],
            species=[("DOPC", 10, 2)])
        with pytest.raises(ValueError):
            sys.set_salt_molarity(0.15)


class TestValidate:
    def test_valid_system_passes(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("SDS", [-1.0], counterion=make_ion("NAT", 1.0))],
            species=[("SDS", 60, 1)])
        sys.validate()                 # neutral: -60 + 60 == 0; no raise

    def test_charged_without_counterion_raises(self, tmp_path):
        sys = build_system(
            tmp_path, [make_component("SDS", [-1.0])],
            species=[("SDS", 60, 1)])
        with pytest.raises(ValueError, match="counter-ion"):
            sys.validate()

    def test_counterion_same_sign_raises(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("CTA", [1.0], counterion=make_ion("BAD", 1.0))],
            species=[("CTA", 60, 1)])
        with pytest.raises(ValueError, match="oppose"):
            sys.validate()

    def test_non_integer_neutralisation_raises(self, tmp_path):
        # +1 component, -2 counter-ion, nmol=3 -> 3/2 not integer
        sys = build_system(
            tmp_path,
            [make_component("MON", [1.0], counterion=make_ion("DIV", -2.0))],
            species=[("MON", 3, 1)])
        with pytest.raises(ValueError, match="integer"):
            sys.validate()

    def test_salt_pair_not_neutral_raises(self, tmp_path):
        bad = SaltData(make_ion("NAT", 1.0), make_ion("OXX", -2.0), pairs=10)
        sys = build_system(
            tmp_path, [make_component("DOPC", [0.4, -0.4])],
            species=[("DOPC", 10, 2)], salt=bad)
        with pytest.raises(ValueError, match="neutral"):
            sys.validate()

    def test_negative_salt_pairs_raises(self, tmp_path):
        salt = SaltData(make_ion("NAT", 1.0), make_ion("CLA", -1.0), pairs=-5)
        sys = build_system(
            tmp_path, [make_component("DOPC", [0.4, -0.4])],
            species=[("DOPC", 10, 2)], salt=salt)
        with pytest.raises(ValueError, match="pair count"):
            sys.validate()

    def test_divalent_left_on_match_raises_itemised(self, tmp_path):
        # CTA +2 with one BRA per molecule under-neutralises -> +nmol uncompensated
        sys = build_system(
            tmp_path,
            [make_component("CTA", [2.0], counterion=make_ion("BRA", -1.0),
                            counterion_count="match")],
            species=[("CTA", 60, 1)])
        with pytest.raises(ValueError, match="electroneutral") as exc:
            sys.validate()
        msg = str(exc.value)
        assert "CTA" in msg and "BRA" in msg and "uncompensated" in msg

    def test_component_absent_from_structure_raises(self, tmp_path):
        # two neutral components, structure holds only the first
        sys = build_system(
            tmp_path,
            [make_component("AAA", [0.0]), make_component("BBB", [0.0])],
            species=[("AAA", 10, 1)])
        with pytest.raises(ValueError, match="absent"):
            sys.validate()

    def test_extra_residue_not_components_only_raises(self, tmp_path):
        sys = build_system(
            tmp_path, [make_component("AAA", [0.0])],
            species=[("AAA", 10, 1), ("SOL", 5, 1)])
        with pytest.raises(ValueError, match="components-only"):
            sys.validate()

    def test_duplicate_component_raises(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("AAA", [0.0]), make_component("AAA", [0.0])],
            species=[("AAA", 10, 1)])
        with pytest.raises(ValueError, match="duplicate"):
            sys.validate()

    def test_multi_residue_component_raises(self, tmp_path):
        sys = build_system(
            tmp_path,
            [make_component("AAA", [0.0, 0.0], residues=["AAA", "BBB"])],
            species=[("AAA", 10, 1)])
        with pytest.raises(ValueError, match="single-residue"):
            sys.validate()

    def test_component_ion_resname_clash_raises(self, tmp_path):
        # counter-ion shares the component's resname
        sys = build_system(
            tmp_path,
            [make_component("CTA", [1.0], counterion=make_ion("CTA", -1.0))],
            species=[("CTA", 60, 1)])
        with pytest.raises(ValueError, match="clash"):
            sys.validate()


class TestEngineRequired:
    def test_engine_is_required(self, tmp_path):
        structure = write_structure(tmp_path, [("SDS", 1, 1)])
        with pytest.raises(TypeError):
            SimulationSystem(structure, [make_component("SDS", [-1.0])],
                           solvent=make_solvent())   # no engine= -> TypeError
