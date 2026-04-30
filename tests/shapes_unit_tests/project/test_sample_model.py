import pytest

from shapes.project.core import Component, Components
from shapes.project.layers import Fractions, Lamella, Lamellae, Layer, Layers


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


class TestFractions:
    def test_empty(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=False)

        assert fractions.get(component.name)

    def test_non_empty(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        assert fractions.get(component.name) is None

    def test_set_component(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        fractions[component] = 42

        assert fractions[component] == 42

    def test_set_name(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        fractions[component.name] = 42

        assert fractions[component.name] == 42

    def test_set_name_missing(
        self, component: Component, components: Components
    ) -> None:
        fractions = Fractions(components, empty=True)

        with pytest.raises(ValueError):
            fractions[component.name] = 42

    def test_get_present(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component.name] = 42

        assert fractions.get(component)

    def test_get_present_default(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component] = 42
        test_default = 12

        assert fractions.get(component, test_default) == fractions.get(component)

    def test_get_missing(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        assert fractions.get(component) is None

    def test_get_missing_default(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        test_default = 42

        assert fractions.get(component, test_default) == test_default

    def test_get_present_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component.name] = 42

        assert fractions.get(component.name)

    def test_get_present_default_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component] = 42
        test_default = 12

        get_default = fractions.get(component.name, test_default)
        get_direct = fractions.get(component.name)

        assert get_default == get_direct

    def test_get_missing_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        assert fractions.get(component.name) is None

    def test_get_missing_default_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        test_default = 42

        assert fractions.get(component.name, test_default) == test_default

    def test_getitem_present(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component.name] = 42

        assert fractions[component]

    def test_getitem_missing(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        with pytest.raises(KeyError):
            fractions[component]

    def test_getitem_present_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component.name] = 42

        assert fractions[component.name]

    def test_getitem_missing_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        with pytest.raises(KeyError):
            fractions[component.name]

    def test_del_missing(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        del fractions[component]

        assert fractions.get(component) is None

    def test_del_present(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component] = 42

        del fractions[component]

        assert fractions.get(component) is None

    def test_del_missing_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        del fractions[component.name]

        assert fractions.get(component.name) is None

    def test_del_present_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component] = 42

        del fractions[component.name]

        assert fractions.get(component.name) is None

    def test_remove_missing(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        fractions.remove(component)

        assert fractions.get(component) is None

    def test_remove_present(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component] = 42

        fractions.remove(component)

        assert fractions.get(component) is None

    def test_remove_missing_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        fractions.remove(component.name)

        assert fractions.get(component.name) is None

    def test_remove_present_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component.name] = 42

        fractions.remove(component.name)

        assert fractions.get(component.name) is None

    def test_ensure_component_alignment(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=False)
        components.remove(component.name)

        assert fractions.get(component.name) is None


class TestLeaflet:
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


class TestLamellae:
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

        assert lamella.inner_leaflet == lamella.outer_leaflet
        assert lamella.inner_leaflet is not lamella.outer_leaflet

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

    def test_add_non_empty_without_components(
        self, layers: Layers, components: Components
    ) -> None:
        layers.add(empty=False)

        assert layers[0].fractions == Fractions(components, empty=True)

    def test_iterate(self, layers: Layers) -> None:
        layers.add(2)
        iterator = iter(layers)
        next(iterator)
        next(iterator)

        with pytest.raises(StopIteration):
            next(iterator)

    def test_iterate_bilayer(self, lamellae: Lamellae) -> None:
        lamellae.add(1)
        iterator = iter(lamellae)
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
