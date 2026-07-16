import pytest

from shapes.project.core import Component, Components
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
    def test_add_component(self, component: Component, layer: Layer) -> None:
        layer.add_component(component)

        assert layer.fractions[component.name]

    def test_add_component_adds_to_components(
        self, component: Component, layer: Layer, components: Components
    ) -> None:
        layer.add_component(component)

        assert component in components

    def test_remove_component(self, component: Component, layer: Layer) -> None:
        layer.add_component(component)

        layer.remove_component(component)

        assert layer.fractions.get(component.name) is None

    def test_remove_component_remains_components(
        self, component: Component, layer: Layer, components: Components
    ) -> None:
        layer.add_component(component)

        layer.remove_component(component)

        assert component in components

    def test_remove_name(self, component: Component, layer: Layer) -> None:
        layer.add_component(component)

        layer.remove_component(component.name)

        assert layer.fractions.get(component.name) is None

    def test_serialization_roundtrip(self) -> None:
        obj = Layer(components=Components())
        ser = obj.to_dict()
        restored = Layer.from_dict(ser)

        # Layer._attr_param_map: name, dmin, rmin (scalars; dmin/rmin None by default);
        # components, fractions (BaseItems -> compare their scalar attrs).
        assert restored.name == obj.name
        assert restored.dmin == obj.dmin
        assert restored.rmin == obj.rmin
        assert restored.components.name == obj.components.name
        assert restored.components.length_limit == obj.components.length_limit
        assert restored.fractions.name == obj.fractions.name


class TestLamella:
    def test_add_component_to_symmetric(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = True

        lamella.inner_leaflet.add_component(component)

        assert lamella.inner_leaflet.fractions[component.name]
        assert lamella.outer_leaflet.fractions[component.name]

    def test_remove_component_from_symmetric(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = True
        lamella.inner_leaflet.add_component(component)

        lamella.inner_leaflet.remove_component(component)

        assert lamella.inner_leaflet.fractions.get(component.name) is None
        assert lamella.outer_leaflet.fractions.get(component.name) is None

    def test_change_to_asymmetric(self, lamella: Lamella, component: Component) -> None:
        lamella.inner_leaflet.add_component(component)

        lamella.symmetric = False

        # Asymmetric deep-copies the fractions: equal content, distinct objects.
        assert (
            lamella.inner_leaflet.fractions.as_list()
            == lamella.outer_leaflet.fractions.as_list()
        )
        assert lamella.inner_leaflet.fractions is not lamella.outer_leaflet.fractions

    def test_add_component_to_asymmetric(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = False

        lamella.inner_leaflet.add_component(component)

        assert lamella.inner_leaflet.fractions[component.name]
        assert lamella.outer_leaflet.fractions.get(component.name) is None

    def test_remove_component_from_asymmetric(
        self, lamella: Lamella, component: Component
    ) -> None:
        lamella.symmetric = False
        lamella.inner_leaflet.add_component(component)
        lamella.outer_leaflet.add_component(component)

        lamella.outer_leaflet.remove_component(component)

        assert lamella.inner_leaflet.fractions[component.name]
        assert lamella.outer_leaflet.fractions.get(component.name) is None

    def test_change_to_symmetric(self, lamella: Lamella, component: Component) -> None:
        lamella.symmetric = False
        lamella.inner_leaflet.add_component(component)

        lamella.symmetric = True

        assert lamella.inner_leaflet.fractions[component.name]
        assert lamella.outer_leaflet.fractions[component.name]

    def test_swap(self, lamella: Lamella, component: Component) -> None:
        lamella.symmetric = False
        lamella.inner_leaflet.add_component(component)

        lamella.swap()

        assert lamella.outer_leaflet.fractions[component.name]
        assert lamella.inner_leaflet.fractions.get(component.name) is None

    def test_serialization_roundtrip(self) -> None:
        obj = Lamella(components=Components())
        ser = obj.to_dict()
        restored = Lamella.from_dict(ser)

        # Lamella._attr_param_map: name, empty, symmetric (scalars);
        # components, inner_leaflet, outer_leaflet (BaseItems -> compare their scalar attrs).
        assert restored.name == obj.name
        assert restored.empty == obj.empty
        assert restored.symmetric == obj.symmetric
        assert restored.components.name == obj.components.name
        assert restored.components.length_limit == obj.components.length_limit
        assert restored.inner_leaflet.name == obj.inner_leaflet.name
        assert restored.inner_leaflet.dmin == obj.inner_leaflet.dmin
        assert restored.inner_leaflet.rmin == obj.inner_leaflet.rmin
        assert restored.outer_leaflet.name == obj.outer_leaflet.name
        assert restored.outer_leaflet.dmin == obj.outer_leaflet.dmin
        assert restored.outer_leaflet.rmin == obj.outer_leaflet.rmin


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

    def test_add_non_empty(
        self, layers: Layers, components: Components, component: Component
    ) -> None:
        components.append(component)

        layers.add(empty=False)
        a = layers[0]

        assert layers[0].fractions.get(component)

    def test_add_non_empty_without_components(self, layers: Layers) -> None:
        layers.add(empty=False)

        # No components to fill from, so the layer's fractions stay empty.
        assert len(layers[0].fractions) == 0

    def test_iterate(self, layers: Layers) -> None:
        layers.add(2)
        iterator = iter(layers)
        next(iterator)
        next(iterator)

        with pytest.raises(StopIteration):
            next(iterator)

    def test_add_component_to_all_monolayers(
        self, layers: Layers, component: Component
    ) -> None:
        layers.add(2)

        layers.add_component_to_all(component)

        assert layers[0].fractions.get(component)
        assert layers[1].fractions.get(component)

    def test_remove_component_from_all_monolayer(
        self, layers: Layers, component: Component
    ) -> None:
        layers.add(2)
        layers.add_component_to_all(component)

        layers.remove_component_from_all(component)

        assert layers[0].fractions.get(component) is None
        assert layers[1].fractions.get(component) is None

    def test_serialization_roundtrip(self) -> None:
        obj = Layers(components=Components())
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

    def test_add_component_to_all_bilayers(
        self, lamellae: Lamellae, component: Component
    ) -> None:
        lamellae.add(2)

        lamellae.add_component_to_all(component)

        assert lamellae[0].inner_leaflet.fractions.get(component)
        assert lamellae[0].outer_leaflet.fractions.get(component)
        assert lamellae[1].inner_leaflet.fractions.get(component)
        assert lamellae[1].outer_leaflet.fractions.get(component)

    def test_add_component_to_all_asymmetric(
        self, lamellae: Lamellae, component: Component
    ) -> None:
        lamellae.add()
        lamellae[0].symmetric = False

        lamellae.add_component_to_all(component)

        assert lamellae[0].inner_leaflet.fractions.get(component)
        assert lamellae[0].outer_leaflet.fractions.get(component)

    def test_remove_component_from_all_asymmetric(
        self, lamellae: Lamellae, component: Component
    ) -> None:
        lamellae.add(2)
        lamellae[0].symmetric = False
        lamellae[1].symmetric = False
        lamellae.add_component_to_all(component)

        lamellae.remove_component_from_all(component)

        assert lamellae[0].inner_leaflet.fractions.get(component) is None
        assert lamellae[0].outer_leaflet.fractions.get(component) is None
        assert lamellae[1].inner_leaflet.fractions.get(component) is None
        assert lamellae[1].outer_leaflet.fractions.get(component) is None

    def test_serialization_roundtrip(self) -> None:
        obj = Lamellae(components=Components())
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
