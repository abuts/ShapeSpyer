from pathlib import Path

import pytest

from shapes.project.species import Component, Components
from shapes.project.composition import Composition
from shapes.project.layers import Lamella, Lamellae, Layer, Layers


@pytest.fixture
def component() -> Component:
    return Component(name="TEST", paths=[])


@pytest.fixture
def boned(tmp_path: Path) -> Component:
    """A component whose bone, atom 1 to atom 0, is 2.3 nm long."""
    structure = tmp_path / "BONED.gro"
    structure.write_text(
        "one BONED molecule\n"
        "    2\n"
        "    1BONED   N1    1   0.000   0.000   0.000\n"
        "    1BONED   C1    2   2.300   0.000   0.000\n"
        "   1.00000   1.00000   1.00000\n"
    )
    return Component(name="BONED", paths=[structure], mint=1, mext=0)


@pytest.fixture
def uneven(tmp_path: Path) -> Component:
    """A component 2.346 nm long, for sums that need rounding."""
    structure = tmp_path / "ODD.gro"
    structure.write_text(
        "one ODD molecule\n"
        "    2\n"
        "    1ODD     N1    1   0.000   0.000   0.000\n"
        "    1ODD     C1    2   2.346   0.000   0.000\n"
        "   1.00000   1.00000   1.00000\n"
    )
    return Component(name="ODD", paths=[structure])


@pytest.fixture
def lipid(tmp_path: Path) -> Component:
    """A component 2.4 nm long whose bone, atom 1 to atom 0, is 0.8 nm: 1.6 overhang."""
    structure = tmp_path / "LIP.gro"
    structure.write_text(
        "one LIP molecule\n"
        "    3\n"
        "    1LIP     N1    1   0.000   0.000   0.000\n"
        "    1LIP     C1    2   0.800   0.000   0.000\n"
        "    1LIP     C2    3   2.400   0.000   0.000\n"
        "   1.00000   1.00000   1.00000\n"
    )
    return Component(name="LIP", paths=[structure], mint=1, mext=0)


@pytest.fixture
def sterol(tmp_path: Path) -> Component:
    """A component whose bone is the whole molecule, 1.5 nm: no overhang."""
    structure = tmp_path / "STE.gro"
    structure.write_text(
        "one STE molecule\n"
        "    2\n"
        "    1STE     N1    1   0.000   0.000   0.000\n"
        "    1STE     C1    2   1.500   0.000   0.000\n"
        "   1.00000   1.00000   1.00000\n"
    )
    return Component(name="STE", paths=[structure])


@pytest.fixture
def components() -> Components:
    return Components()


@pytest.fixture
def layer(components: Components) -> Layer:
    return Layer(components)


@pytest.fixture
def lamella(components: Components) -> Lamella:
    return Lamella(components)


@pytest.fixture
def layers(components: Components) -> Layers:
    return Layers(components)


@pytest.fixture
def lamellae(components: Components) -> Lamellae:
    return Lamellae(components)


class TestLayer:
    def test_init_composition_missing_component(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(Components())

        with pytest.raises(ValueError):
            Layer(components, composition=composition)

    def test_init_composition_given(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(components)

        layer = Layer(components, composition=composition)

        assert layer.composition is composition

    def test_str(self, component: Component, components: Components) -> None:
        components.append(component)
        layer = Layer(components, dmin=0.5, rmin=2.0, name="TestLayer")

        assert str(layer) == (
            "Layer TestLayer: dmin=0.5, rmin=2.0, composition=Composition(TEST: 1.0)"
        )

    def test_repr(self, layer: Layer) -> None:
        assert repr(layer) == str(layer)

    def test_serialization_roundtrip(self) -> None:
        obj = Layer(name="TestLayer", components=Components(name="TestComponents"))
        ser = obj.to_dict()
        restored = Layer.from_dict(ser)

        # Layer._attr_param_map: name, dmin, rmin (scalars; dmin/rmin None by default);
        # components, composition (BaseItems -> compare their scalar attrs).
        assert restored.name == obj.name
        assert restored.dmin == obj.dmin
        assert restored.rmin == obj.rmin
        assert restored.components.name == obj.components.name
        assert restored.components.length_limit == obj.components.length_limit
        assert len(restored.composition) == len(obj.composition)


class TestLamella:
    def test_init_inner_composition_missing_component(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(Components())

        with pytest.raises(ValueError):
            Lamella(components, inner_leaflet_composition=composition)

    def test_init_outer_composition_missing_component(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        composition = Composition(Components())

        with pytest.raises(ValueError):
            Lamella(components, outer_leaflet_composition=composition)

    def test_change_to_asymmetric(self, lamella: Lamella, component: Component) -> None:
        lamella.components.append(component)
        lamella.inner_leaflet_composition.set_mol_ratio(component, 30)

        lamella.symmetric = False

        # Asymmetric copies the composition: equal content, distinct objects.
        assert lamella.outer_leaflet_composition.items == [(component, True, 30.0)]
        assert lamella.inner_leaflet_composition is not lamella.outer_leaflet_composition

    def test_structure_component_reaches_asymmetric_outer(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = False

        lamella.components.append(component)

        assert len(lamella.outer_leaflet_composition.fractions) == len(lamella.components)

    def test_asymmetric_leaflet_compositions_serialize_with_distinct_ids(
        self, lamella: Lamella
    ) -> None:
        lamella.symmetric = False

        ser = lamella.to_dict()

        inner_composition = ser["data"]["inner_leaflet_composition"]
        outer_composition = ser["data"]["outer_leaflet_composition"]
        assert inner_composition["id"] != outer_composition["id"]

    def test_change_to_symmetric(self, lamella: Lamella, component: Component) -> None:
        lamella.components.append(component)
        lamella.symmetric = False
        lamella.inner_leaflet_composition.set_mol_ratio(component, 30)
        lamella.outer_leaflet_composition.set_mol_ratio(component, 70)

        lamella.symmetric = True

        # Symmetric shares the inner composition: the outer's own values are dropped.
        assert lamella.outer_leaflet_composition.items == [(component, True, 30.0)]
        assert lamella.inner_leaflet_composition is lamella.outer_leaflet_composition

    def test_change_to_symmetric_detaches_outer(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = False
        discarded = lamella.outer_leaflet_composition
        lamella.symmetric = True

        lamella.components.append(component)

        assert discarded.items == []

    def test_init_symmetric_detaches_outer(
        self, components: Components, component: Component
    ) -> None:
        discarded = Composition(components)
        Lamella(components, outer_leaflet_composition=discarded)

        components.append(component)

        assert discarded.items == []

    def test_symmetric_again_keeps_following(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = True

        lamella.components.append(component)

        assert lamella.outer_leaflet_composition.items == [
            (component, True, Composition.DEFAULT_FRACTION)
        ]

    def test_symmetric_keeps_dmins(self, components: Components) -> None:
        lamella = Lamella(
            components,
            inner_leaflet_dmin=0.5,
            outer_leaflet_dmin=0.6,
            symmetric=False,
        )

        lamella.symmetric = True

        assert lamella.inner_leaflet_dmin == 0.5
        assert lamella.outer_leaflet_dmin == 0.6

    def test_swap(self, lamella: Lamella, component: Component) -> None:
        lamella.components.append(component)
        lamella.symmetric = False
        lamella.inner_leaflet_composition.set_mol_ratio(component, 30)
        lamella.outer_leaflet_composition.set_mol_ratio(component, 70)

        lamella.swap()

        assert lamella.inner_leaflet_composition.items == [(component, True, 70.0)]
        assert lamella.outer_leaflet_composition.items == [(component, True, 30.0)]

    def test_swap_keeps_geometry(self, components: Components) -> None:
        lamella = Lamella(
            components,
            rmin=2.0,
            shell_thickness=4.3,
            inner_leaflet_dmin=0.5,
            outer_leaflet_dmin=0.6,
            symmetric=False,
        )

        lamella.swap()

        assert lamella.rmin == 2.0
        assert lamella.shell_thickness == 4.3
        assert lamella.inner_leaflet_dmin == 0.5
        assert lamella.outer_leaflet_dmin == 0.6

    def test_str(self, component: Component, components: Components) -> None:
        components.append(component)
        lamella = Lamella(
            components,
            rmin=2.0,
            shell_thickness=4.3,
            inner_leaflet_dmin=0.5,
            outer_leaflet_dmin=0.6,
            name="TestLamella",
        )

        assert str(lamella) == (
            "Lamella TestLamella: rmin=2.0, shell_thickness=4.3 (\n"
            "    inner: dmin=0.5, composition=Composition(TEST: 1.0);\n"
            "    outer: dmin=0.6, composition=Composition(TEST: 1.0)\n"
            "  )"
        )

    def test_repr(self, lamella: Lamella) -> None:
        assert repr(lamella) == str(lamella)

    def test_shell_thickness_worked_out_when_made(
        self, components: Components, boned: Component
    ) -> None:
        """Inner molecule, outer dmin, outer molecule: 2.3 + 0.6 + 2.3."""
        components.append(boned)
        lamella = Lamella(components, outer_leaflet_dmin=0.6)

        assert lamella.shell_thickness == pytest.approx(5.2)

    def test_worked_out_shell_is_rounded(
        self, components: Components, uneven: Component
    ) -> None:
        """2.346 + 0.5 + 2.346 = 5.192."""
        components.append(uneven)

        assert Lamella(components, outer_leaflet_dmin=0.5).shell_thickness == 5.19

    def test_shell_thickness_default_without_molecule_lengths(
        self, components: Components
    ) -> None:
        lamella = Lamella(components, outer_leaflet_dmin=0.6)

        assert lamella.shell_thickness == Lamella.DEFAULT_SHELL_THICKNESS

    def test_shell_thickness_stays_as_the_composition_changes(
        self, components: Components, boned: Component, uneven: Component
    ) -> None:
        components.append(boned)
        lamella = Lamella(components, rmin=2.0, outer_leaflet_dmin=0.6)

        components.append(uneven)

        # The outer leaflet moves in so it still ends at rmin + shell: 2.0 + 5.2 - 2.346
        assert lamella.shell_thickness == pytest.approx(5.2)
        assert lamella.outer_leaflet_rmin == pytest.approx(4.854)

    def test_thin_shell_is_kept_and_crowds_the_leaflets(
        self, components: Components, boned: Component
    ) -> None:
        """A 1.0 nm shell under a 2.3 nm molecule: the outer leaflet starts 1.3 nm in."""
        components.append(boned)
        lamella = Lamella(components, rmin=2.0, outer_leaflet_dmin=0.6)

        lamella.shell_thickness = 1.0

        assert lamella.shell_thickness == 1.0
        assert lamella.outer_leaflet_rmin == pytest.approx(0.7)

    def test_outer_leaflet_rmin_ends_the_outer_leaflet_at_the_shell(
        self, components: Components, boned: Component
    ) -> None:
        """2.0 + 4.3 - 2.3."""
        components.append(boned)
        lamella = Lamella(components, rmin=2.0, shell_thickness=4.3)

        assert lamella.outer_leaflet_rmin == pytest.approx(4.0)

    def test_outer_leaflet_rmin_without_molecule_lengths_halves_the_shell(
        self, components: Components
    ) -> None:
        lamella = Lamella(components, rmin=2.0, shell_thickness=4.3)

        assert lamella.outer_leaflet_rmin == pytest.approx(4.15)

    def test_outer_leaflet_rmin_unknown_without_rmin(self, lamella: Lamella) -> None:
        assert lamella.outer_leaflet_rmin is None

    def test_worked_out_shell_is_saved(self, components: Components, boned: Component) -> None:
        components.append(boned)
        lamella = Lamella(components, outer_leaflet_dmin=0.6)

        ser = lamella.to_dict()

        assert ser["data"]["shell_thickness"]["data"] == pytest.approx(5.2)

    def test_serialization_roundtrip(self) -> None:
        obj = Lamella(
            name="TestLamella",
            components=Components(name="TestComponents"),
            rmin=2.0,
            shell_thickness=4.3,
            inner_leaflet_dmin=0.5,
            outer_leaflet_dmin=0.6,
        )
        ser = obj.to_dict()
        restored = Lamella.from_dict(ser)

        # Lamella._attr_param_map: name, rmin, shell_thickness, inner_leaflet_dmin,
        # outer_leaflet_dmin, symmetric (scalars); components, inner_leaflet_composition,
        # outer_leaflet_composition (BaseItems -> compare their scalar attrs).
        assert restored.name == obj.name
        assert restored.rmin == obj.rmin
        assert restored.shell_thickness == obj.shell_thickness
        assert restored.inner_leaflet_dmin == obj.inner_leaflet_dmin
        assert restored.outer_leaflet_dmin == obj.outer_leaflet_dmin
        assert restored.symmetric == obj.symmetric
        assert restored.components.name == obj.components.name
        assert restored.components.length_limit == obj.components.length_limit
        assert len(restored.inner_leaflet_composition) == len(obj.inner_leaflet_composition)
        assert len(restored.outer_leaflet_composition) == len(obj.outer_leaflet_composition)


class TestLayers:
    def test_add(self, layers: Layers) -> None:
        first_len = len(layers)

        layers.add()

        assert len(layers) == first_len + 1

    def test_add_multiple(self, layers: Layers) -> None:
        first_len = len(layers)
        multi = 4

        layers.add(multi)

        assert len(layers) == first_len + multi

    def test_add_covers_components(
        self, layers: Layers, components: Components, component: Component
    ) -> None:
        components.append(component)

        layers.add()

        assert layers[0].composition.items == [(component, True, Composition.DEFAULT_FRACTION)]

    def test_add_copies_dmin_and_leaves_unknown_rmin(self, layers: Layers) -> None:
        """Without bone lengths a later layer's rmin can't be stacked, so stays unset."""
        layers.add(2)

        assert layers[0].dmin == Layers.DEFAULT_DMIN
        assert layers[0].rmin == Layers.DEFAULT_RMIN
        assert layers[1].dmin == Layers.DEFAULT_DMIN
        assert layers[1].rmin is None

    def test_add_stacks_rmin_past_the_last_layer(
        self, layers: Layers, components: Components, boned: Component
    ) -> None:
        """rmin + bone + dmin, a 2-atom molecule having no overhang: 1.2 + 2.3 + 0.5, then
        on."""
        components.append(boned)

        layers.add(3)

        assert layers[1].rmin == pytest.approx(4.0)
        assert layers[2].rmin == pytest.approx(6.8)

    def test_add_stacks_past_both_overhangs(
        self, layers: Layers, components: Components, lipid: Component, sterol: Component
    ) -> None:
        """1.2 + 1.5 + 1.6 + 1.6 + 0.5: rmin, the longest bone, the lipid's overhang out of
        the layer before and back into the new one, dmin."""
        components.append(lipid)
        components.append(sterol)

        layers.add(2)

        assert layers[1].rmin == pytest.approx(6.4)

    def test_add_counts_the_ticked_overhangs_of_the_layer_before(
        self, layers: Layers, components: Components, lipid: Component, sterol: Component
    ) -> None:
        """The lipid unticked before, only the new layer's 1.6 overhang counts: 1.2 + 1.5 +
        0 + 1.6 + 0.5."""
        components.append(lipid)
        components.append(sterol)
        layers.add()
        layers[0].composition.set_presence("LIP", False)

        layers.add()

        assert layers[1].rmin == pytest.approx(4.8)

    def test_add_rounds_the_stacked_rmin(
        self, layers: Layers, components: Components, uneven: Component
    ) -> None:
        """1.2 + 2.346 + 0.5 = 4.046."""
        components.append(uneven)

        layers.add(2)

        assert layers[1].rmin == 4.05

    def test_iterate(self, layers: Layers) -> None:
        layers.add(2)
        iterator = iter(layers)
        next(iterator)
        next(iterator)

        with pytest.raises(StopIteration):
            next(iterator)

    def test_serialization_roundtrip(self) -> None:
        obj = Layers(name="TestLayers", components=Components(name="TestComponents"))
        ser = obj.to_dict()
        restored = Layers.from_dict(ser)

        # Layers._attr_param_map: name, length_limit, rmin_scaling, dmin_scaling (scalars);
        # _items (empty collection -> compare length). The _components Components is a
        # BaseItem covered by its own serialization tests.
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert restored.rmin_scaling == obj.rmin_scaling
        assert restored.dmin_scaling == obj.dmin_scaling
        assert len(restored.names) == len(obj.names)


class TestLamellae:
    def test_iterate_bilayer(self, lamellae: Lamellae) -> None:
        lamellae.add(1)
        iterator = iter(lamellae)
        next(iterator)

        with pytest.raises(StopIteration):
            next(iterator)

    def test_add_copies_dmins_and_stacks_past_the_default_shell(
        self, lamellae: Lamellae
    ) -> None:
        """Without molecule lengths: 1.2 + 2.4 + 0.5."""
        lamellae.add(2)

        assert lamellae[0].rmin == Lamellae.DEFAULT_RMIN
        assert lamellae[0].inner_leaflet_dmin == Lamellae.DEFAULT_DMIN
        assert lamellae[0].outer_leaflet_dmin == Lamellae.DEFAULT_DMIN
        assert lamellae[1].rmin == 4.1
        assert lamellae[1].inner_leaflet_dmin == Lamellae.DEFAULT_DMIN
        assert lamellae[1].outer_leaflet_dmin == Lamellae.DEFAULT_DMIN

    def test_add_works_out_each_new_shell_and_rounds(
        self, lamellae: Lamellae, components: Components, uneven: Component
    ) -> None:
        """Shells round(2.346 + 0.5 + 2.346) = 5.19; then 1.2 + 5.19 + 0.5."""
        components.append(uneven)

        lamellae.add(2)

        assert [lamella.shell_thickness for lamella in lamellae] == [5.19, 5.19]
        assert lamellae[1].rmin == 6.89

    def test_add_stacks_rmin_past_the_last_shell(
        self, lamellae: Lamellae, components: Components, boned: Component
    ) -> None:
        """Outer leaflet rmin + bone + outer dmin, a 2-atom molecule having no overhang: the
        shell 2.3 + 0.5 + 2.3 puts the outer leaflet at 4.0, then 4.0 + 2.3 + 0.5."""
        components.append(boned)

        lamellae.add(2)

        assert lamellae[1].rmin == pytest.approx(6.8)

    def test_add_stacks_past_both_overhangs(
        self, lamellae: Lamellae, components: Components, lipid: Component, sterol: Component
    ) -> None:
        """The shell 2.4 + 0.5 + 2.4 puts the outer leaflet at 4.1, then 4.1 + 1.5 + 1.6 +
        1.6 + 0.5."""
        components.append(lipid)
        components.append(sterol)

        lamellae.add(2)

        assert lamellae[1].rmin == pytest.approx(9.3)

    def test_add_counts_the_ticked_overhangs_of_the_outer_leaflet_before(
        self, lamellae: Lamellae, components: Components, lipid: Component, sterol: Component
    ) -> None:
        """The lipid unticked in the outer leaflet, it starts 1.5 short of the 5.3 shell, at
        5.0; then 5.0 + 1.5 + 0 + 1.6 + 0.5."""
        components.append(lipid)
        components.append(sterol)
        lamellae.add()
        lamellae[0].symmetric = False
        lamellae[0].outer_leaflet_composition.set_presence("LIP", False)

        lamellae.add()

        assert lamellae[1].rmin == pytest.approx(8.6)

    def test_serialization_roundtrip(self) -> None:
        obj = Lamellae(name="TestLamellae", components=Components(name="TestComponents"))
        ser = obj.to_dict()
        restored = Lamellae.from_dict(ser)

        # Lamellae._attr_param_map: name, length_limit, rmin_scaling, dmin_scaling (scalars);
        # _items (empty collection -> compare length). The _components Components is a
        # BaseItem covered by its own serialization tests.
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert restored.rmin_scaling == obj.rmin_scaling
        assert restored.dmin_scaling == obj.dmin_scaling
        assert len(restored.names) == len(obj.names)
