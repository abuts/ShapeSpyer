from pathlib import Path

import pytest

from shapes.project.species import Component, Components
from shapes.project.composition import Composition


@pytest.fixture
def component() -> Component:
    return Component(name="TEST", paths=[])


@pytest.fixture
def components() -> Components:
    return Components()


def _boned_component(tmp_path: Path, name: str, length: float) -> Component:
    structure = tmp_path / f"{name}.gro"
    structure.write_text(
        f"one {name} molecule\n"
        "    2\n"
        f"    1{name:<5}   N1    1   0.000   0.000   0.000\n"
        f"    1{name:<5}   C1    2{length:8.3f}   0.000   0.000\n"
        "   1.00000   1.00000   1.00000\n"
    )
    return Component(name=name, paths=[structure], mint=1, mext=0)


class TestComposition:
    def test_init_negative_ratio(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)

        with pytest.raises(ValueError):
            Composition(components, items=[(component, True, -1.0)])

    def test_init_unchecked_zero(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)

        composition = Composition(components, items=[(component, False, 0.0)])

        assert composition.items == [(component, False, Composition.DEFAULT_FRACTION)]

    def test_init_checked_zero(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)

        composition = Composition(components, items=[(component, True, 0.0)])

        assert composition.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_init_drops_component_not_held(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        stranger = Component(name="STRANGER", paths=[])

        composition = Composition(components, items=[(stranger, True, 3.0)])

        assert stranger not in composition

    def test_set_mol_ratio(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)

        composition.set_mol_ratio(component, 42)

        assert composition.items == [(component, True, 42.0)]

    def test_set_mol_ratio_by_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)

        composition.set_mol_ratio(component.name, 42)

        assert composition.items == [(component, True, 42.0)]

    def test_set_mol_ratio_unknown_name(
        self, component: Component, components: Components
    ) -> None:
        composition = Composition(components)

        with pytest.raises(KeyError):
            composition.set_mol_ratio(component.name, 42)

    def test_set_mol_ratio_zero_marks_absent(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 3)

        composition.set_mol_ratio(component, 0)

        assert composition.items == [(component, False, 3.0)]

    def test_set_mol_ratio_after_zero(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 0)

        composition.set_mol_ratio(component, 7)

        assert composition.items == [(component, True, 7.0)]

    def test_set_mol_ratio_negative(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)

        with pytest.raises(ValueError):
            composition.set_mol_ratio(component, -1)

        assert composition.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_items_default(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)

        assert composition.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_items_is_a_copy(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)

        composition.items.clear()

        assert composition.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_set_mol_ratio_component_not_held(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        namesake = Component(name=component.name, paths=[])

        with pytest.raises(KeyError):
            composition.set_mol_ratio(namesake, 42)

    def test_rename_keeps_value(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 42)

        component.name = "RENAMED"

        assert composition.items == [(component, True, 42.0)]

    def test_append_component(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 42)
        newcomer = Component(name="NEW", paths=[])

        components.append(newcomer)

        assert composition.items == [
            (component, True, 42.0),
            (newcomer, True, Composition.DEFAULT_FRACTION),
        ]

    def test_remove_component(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)

        components.remove(component)

        assert composition.items == []

    def test_readded_namesake_gets_default(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 42)
        components.remove(component)
        namesake = Component(name=component.name, paths=[])

        components.append(namesake)

        assert composition.items == [(namesake, True, Composition.DEFAULT_FRACTION)]

    def test_replace_component(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 42)
        replacement = Component(name="REPLACEMENT", paths=[])

        components[component.name] = replacement

        assert composition.items == [(replacement, True, Composition.DEFAULT_FRACTION)]

    def test_set_presence_absent(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 3)

        composition.set_presence(component, False)

        assert composition.items == [(component, False, 3.0)]

    def test_set_presence_restores_ratio(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 3)
        composition.set_presence(component, False)

        composition.set_presence(component, True)

        assert composition.items == [(component, True, 3.0)]

    def test_set_presence_after_zero(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 3)
        composition.set_mol_ratio(component, 0)

        composition.set_presence(component, True)

        assert composition.items == [(component, True, 3.0)]

    def test_set_presence_unchecked_zero_item(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components, items=[(component, False, 0.0)])

        composition.set_presence(component, True)

        assert composition.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_fractions_empty(self, components: Components) -> None:
        composition = Composition(components)

        assert composition.fractions == []

    def test_fractions_all_absent_read_default(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 3)
        composition.set_presence(component, False)

        assert composition.fractions == [Composition.DEFAULT_FRACTION]

    def test_fractions_in_order(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        components.append(first)
        components.append(second)
        composition = Composition(components)
        composition.set_mol_ratio(second, 70)
        composition.set_mol_ratio(first, 30)

        assert composition.fractions == [30.0, 70.0]

    def test_fractions_absent_reads_zero(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        components.append(first)
        components.append(second)
        composition = Composition(components)
        composition.set_presence(second, False)

        assert composition.fractions == [Composition.DEFAULT_FRACTION, 0.0]

    def test_mol_percents_empty(self, components: Components) -> None:
        composition = Composition(components)

        assert composition.mol_percents == []

    def test_mol_percents_in_order(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        components.append(first)
        components.append(second)
        composition = Composition(components)
        composition.set_mol_ratio(second, 3)
        composition.set_mol_ratio(first, 1)

        assert composition.mol_percents == [25.0, 75.0]

    def test_mol_percents_absent_reads_zero(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        components.append(first)
        components.append(second)
        composition = Composition(components)
        composition.set_presence(second, False)

        assert composition.mol_percents == [100.0, 0.0]

    def test_mol_percents_all_absent_equal_share(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        components.append(first)
        components.append(second)
        composition = Composition(components)
        composition.set_mol_ratio(first, 3)
        composition.set_presence(first, False)
        composition.set_presence(second, False)

        assert composition.mol_percents == [50.0, 50.0]

    def test_max_bone_length(self, components: Components, tmp_path: Path) -> None:
        components.append(_boned_component(tmp_path, "SHORT", 1.0))
        components.append(_boned_component(tmp_path, "LONG", 2.0))
        composition = Composition(components)

        assert composition.max_bone_length == pytest.approx(2.0)

    def test_max_bone_length_ignores_absent(
        self, components: Components, tmp_path: Path
    ) -> None:
        short = _boned_component(tmp_path, "SHORT", 1.0)
        long = _boned_component(tmp_path, "LONG", 2.0)
        components.append(short)
        components.append(long)
        composition = Composition(components)

        composition.set_presence(long, False)

        assert composition.max_bone_length == pytest.approx(1.0)

    def test_max_bone_length_all_absent_counts_all(
        self, components: Components, tmp_path: Path
    ) -> None:
        short = _boned_component(tmp_path, "SHORT", 1.0)
        long = _boned_component(tmp_path, "LONG", 2.0)
        components.append(short)
        components.append(long)
        composition = Composition(components)

        composition.set_presence(short, False)
        composition.set_presence(long, False)

        assert composition.max_bone_length == pytest.approx(2.0)

    def test_max_bone_length_skips_unknown(
        self, component: Component, components: Components, tmp_path: Path
    ) -> None:
        components.append(component)
        components.append(_boned_component(tmp_path, "BONED", 2.3))
        composition = Composition(components)

        assert composition.max_bone_length == pytest.approx(2.3)

    def test_max_bone_length_none_known(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)

        assert composition.max_bone_length is None

    def test_copy_keeps_values(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 30)

        duplicate = composition.copy()

        assert duplicate.items == [(component, True, 30.0)]

    def test_copy_is_independent(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 30)
        duplicate = composition.copy()

        duplicate.set_mol_ratio(component, 70)

        assert composition.items == [(component, True, 30.0)]

    def test_copy_keeps_hidden_ratio(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        composition.set_mol_ratio(component, 30)
        composition.set_presence(component, False)

        duplicate = composition.copy()

        assert duplicate.items == [(component, False, 30.0)]

    def test_copy_follows_components(
        self, component: Component, components: Components
    ) -> None:
        composition = Composition(components)
        duplicate = composition.copy()

        components.append(component)

        assert duplicate.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_detach(self, component: Component, components: Components) -> None:
        composition = Composition(components)
        composition.detach()

        components.append(component)

        assert composition.items == []

    def test_len(self, component: Component, components: Components) -> None:
        composition = Composition(components)

        components.append(component)

        assert len(composition) == 1

    def test_contains(self, component: Component, components: Components) -> None:
        components.append(component)
        composition = Composition(components)

        assert component in composition
        assert component.name in composition

    def test_contains_not_held(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)
        namesake = Component(name=component.name, paths=[])

        assert namesake not in composition
        assert "UNKNOWN" not in composition

    def test_str(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        components.append(first)
        components.append(second)
        composition = Composition(components)
        composition.set_mol_ratio(first, 30)
        composition.set_presence(second, False)

        assert str(composition) == "Composition(A: 30.0, B: absent)"

    def test_serialization_roundtrip(self) -> None:
        present = Component(name="PRESENT", paths=[])
        absent = Component(name="ABSENT", paths=[])
        components = Components(items=[present, absent], name="TestComponents")
        obj = Composition(components, name="TestComposition")
        obj.set_mol_ratio(present, 30)
        obj.set_mol_ratio(absent, 3)
        obj.set_presence(absent, False)
        ser = obj.to_dict()
        restored = Composition.from_dict(ser)

        # Composition._attr_param_map: name (scalar); components (a Components BaseItem,
        # covered by its own tests); items (compared by component name, the loaded
        # components being new objects).
        entries = [
            (component.name, checked, ratio) for component, checked, ratio in restored.items
        ]
        assert restored.name == obj.name
        assert entries == [("PRESENT", True, 30.0), ("ABSENT", False, 3.0)]
