import pytest

from shapes.project.species import Component, Components
from shapes.project.composition import Composition
from shapes.project.layers import Lamella, Lamellae, Layer, Layers


@pytest.fixture
def component() -> Component:
    return Component(name="TEST", paths=[])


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

    def test_add_seeds_only_first_layer(self, layers: Layers) -> None:
        layers.add(2)

        assert layers[0].dmin == 0.5
        assert layers[0].rmin == 0.25
        assert layers[1].dmin is None
        assert layers[1].rmin is None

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

    def test_add_seeds_only_first_lamella(self, lamellae: Lamellae) -> None:
        lamellae.add(2)

        assert lamellae[0].rmin == 0.25
        assert lamellae[0].inner_leaflet_dmin == 0.5
        assert lamellae[0].outer_leaflet_dmin is None
        assert lamellae[1].rmin is None
        assert lamellae[1].inner_leaflet_dmin is None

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
