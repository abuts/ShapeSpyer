"""Unit tests for `shapes.sim.data` - the four engine-agnostic value classes.

The *Data derive `resname`/`charge`/`atoms` once off an `ioports` `Topology` (here a
`FakeTopology` via the injected `topology=` seam) and store paths. `SaltData` owns the
count <-> molarity math, which needs no IO at all.
"""

import pytest

from shapes.sim.data import ComponentData, IonData, SaltData, SolventData

from sim_seams import fake_topology, make_ion


class TestIonData:
    def test_derives_facts_from_topology(self):
        ion = IonData("single-ion.gro", topology=fake_topology("BRA", [-1.0]))
        assert ion.resname == "BRA"
        assert ion.charge == -1.0
        assert ion.atoms == 1

    def test_ion_config_stored_absolute(self):
        ion = make_ion("NAT", 1.0)
        assert ion.ion_config.is_absolute()


class TestComponentData:
    def test_derives_facts_and_defaults_to_charge_mode(self):
        comp = ComponentData(topology=fake_topology("DOPC", [0.4, -0.4]))
        assert comp.resname == "DOPC"
        assert comp.charge == pytest.approx(0.0, abs=1e-9)
        assert comp.atoms == 2
        assert comp.counterion is None
        assert comp.counterion_count == "charge"

    def test_holds_counterion_object(self):
        bra = make_ion("BRA", -1.0)
        comp = ComponentData(counterion=bra, topology=fake_topology("CTA", [1.0]))
        assert comp.counterion is bra            # held by reference, not name


class TestSolventData:
    def test_default_seed_is_bare_name(self):
        sol = SolventData(topology=fake_topology("TIP3", [-0.834, 0.417, 0.417]))
        assert sol.solvent_box == "spc216.gro"   # bare name left for gmx to resolve
        assert sol.resname == "TIP3"

    def test_charge_is_informational_near_zero(self):
        sol = SolventData(topology=fake_topology("TIP3", [-0.834, 0.417, 0.417]))
        assert sol.charge == pytest.approx(0.0, abs=1e-9)


class TestConstructionRequiresTopology:
    def test_neither_topfile_nor_topology_raises(self):
        with pytest.raises(ValueError):
            IonData("single-ion.gro")


class TestSaltData:
    def test_molarity_roundtrip(self):
        nat, cla = make_ion("NAT", 1.0), make_ion("CLA", -1.0)
        volume = 100.0                            # nm**3
        salt = SaltData(nat, cla, pairs=round(0.6022 * 0.15 * volume))
        assert salt.molarity(volume) == pytest.approx(0.15, abs=0.01)

    def test_from_molarity_rounds_to_whole_pairs(self):
        nat, cla = make_ion("NAT", 1.0), make_ion("CLA", -1.0)
        volume = 100.0
        salt = SaltData.from_molarity(nat, cla, 0.15, volume)
        assert salt.pairs == round(0.6022 * 0.15 * volume)
        assert isinstance(salt.pairs, int)

    def test_holds_ion_objects(self):
        nat, cla = make_ion("NAT", 1.0), make_ion("CLA", -1.0)
        salt = SaltData(nat, cla, pairs=10)
        assert salt.cation is nat and salt.anion is cla
