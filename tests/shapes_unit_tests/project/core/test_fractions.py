import pytest

from shapes.project.core import Component, Components, Fractions


@pytest.fixture
def component() -> Component:
    return Component(name="TEST", paths=[])


@pytest.fixture
def components() -> Components:
    return Components()


class TestFractions:
    def test_empty(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=False)

        assert fractions.get(component.name)

    def test_non_empty(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        assert fractions.get(component.name) is None

    def test_init_non_empty_without_components(self, components: Components) -> None:
        fractions = Fractions(components, empty=False)

        assert len(fractions) == 0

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

    def test_get_missing_keyword_default(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        test_default = 42

        assert fractions.get(component, default=test_default) == test_default

    def test_get_present_keyword_default(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component] = 42
        test_default = 12

        assert fractions.get(component, default=test_default) == 42

    def test_get_missing_keyword_default_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        test_default = 42

        assert fractions.get(component.name, default=test_default) == test_default

    def test_get_present_keyword_default_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)
        fractions[component.name] = 42
        test_default = 12

        assert fractions.get(component.name, default=test_default) == 42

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

    def test_get_unknown_name(self, component: Component, components: Components) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        assert fractions.get("UNKNOWN") is None

    def test_getitem_unknown_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        with pytest.raises(KeyError):
            fractions["UNKNOWN"]

    def test_delitem_unknown_name(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        del fractions["UNKNOWN"]

        assert fractions.get("UNKNOWN") is None

    def test_as_list_empty(self, components: Components) -> None:
        fractions = Fractions(components, empty=True)

        assert fractions.as_list() == []

    def test_as_list_defaults_when_unset(
        self, component: Component, components: Components
    ) -> None:
        components.append(component)
        fractions = Fractions(components, empty=True)

        assert fractions.as_list() == [Fractions.DEFAULT_FRACTION]

    def test_as_list_returns_set_fractions_in_order(self, components: Components) -> None:
        first = Component(name="A", paths=[])
        second = Component(name="B", paths=[])
        fractions = Fractions(components, empty=True)
        fractions[first] = 30
        fractions[second] = 70

        assert fractions.as_list() == [30.0, 70.0]

    def test_serialization_roundtrip(self):
        obj = Fractions(components=Components())
        ser = obj.to_dict()
        restored = Fractions.from_dict(ser)

        # Fractions._attr_param_map serializes name (scalar) and _structure_components
        # (a Components BaseItem, covered by its own tests). len() reflects the
        # component-fraction map, which is empty here.
        assert restored.name == obj.name
        assert len(restored) == len(obj)
