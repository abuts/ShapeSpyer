"""How much of each structure component a layer or a structure holds."""

import logging
from typing import Any, Self

from typeguard import typechecked

from shapes.project.base.item import BaseItem
from shapes.project.species import Component, Components

logger = logging.getLogger("__main__")


class Composition(BaseItem):
    """How much of each structure component a layer or a structure holds.

    One entry per component in the components collection, in its order: whether the
    component is present, and its molar ratio. A component added to the collection joins
    as present with ``DEFAULT_FRACTION``, a removed one leaves, a renamed one keeps its entry.

    Attributes
    ----------
    DEFAULT_FRACTION : float, default=1.0
        Molar ratio a component joins with.
    """

    DEFAULT_FRACTION: float = 1.0

    @typechecked
    def __init__(
        self,
        components: Components,
        items: list[tuple[Component, bool, float]] | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the entries from the components and follow their changes.

        Parameters
        ----------
        components : Components
            The structure components, one entry each.
        items : list[tuple[Component, bool, float]] | None, default=None
            Entries to start from, each as (component, present, molar ratio), matched to
            the components by identity. An entry for a component not held is dropped
            with a warning. A ratio of 0 is stored as ``DEFAULT_FRACTION``, the present
            flag kept as given. Components without an entry join as present with
            ``DEFAULT_FRACTION``. None starts every component that way.
        **kwargs : Any
            Passed on to the parent initializer.

        Raises
        ------
        ValueError
            If a ratio in *items* is negative.
        """
        super().__init__(**kwargs)
        self._components: Components = components
        self._items: list[tuple[Component, bool, float]] = []
        for component, present, ratio in items or []:
            if component not in components:
                logger.warning(
                    f"Dropped the entry for {component.name} from {self.name}, "
                    f"the component is not in {components.name}"
                )
                continue
            if ratio < 0:
                err_msg = f"A molar ratio can't be negative, got {ratio} for {component.name}"
                raise ValueError(err_msg)
            stored = float(ratio) if ratio > 0 else self.DEFAULT_FRACTION
            self._items.append((component, present, stored))
        self._on_components_changed()
        self._components.subscribe(self._on_components_changed)

    def _on_components_changed(self) -> None:
        """Rebuild the entries in component order, keeping the known ones.

        Subscribed to the components. An entry is kept by the identity of its component,
        so a renamed component keeps it. A new component joins as present with
        ``DEFAULT_FRACTION``, and the entry of a removed one is dropped.
        """
        previous = {component: (present, ratio) for component, present, ratio in self._items}
        items = []
        for component in self._components:
            present, ratio = previous.get(component, (True, self.DEFAULT_FRACTION))
            items.append((component, present, ratio))
        self._items = items

    def __str__(self) -> str:
        """Return each component with its molar ratio, or as absent.

        Returns
        -------
        str
            ``ClassName(name: ratio, ...)``, with ``absent`` in place of the ratio of an
            absent component, and ``ClassName()`` without components.
        """
        entries = ", ".join(
            f"{component.name}: {ratio}" if present else f"{component.name}: absent"
            for component, present, ratio in self._items
        )
        return f"{type(self).__name__}({entries})"

    def __len__(self) -> int:
        """Return the number of entries, one per component.

        Returns
        -------
        int
            The number of components.
        """
        return len(self._items)

    def __contains__(self, key: Component | str) -> bool:
        """Return whether a component, or one with a name, has an entry.

        Parameters
        ----------
        key : Component | str
            The component, matched by identity, or its name.

        Returns
        -------
        bool
            True if an entry holds that very component, or a component with that name.
        """
        if isinstance(key, str):
            return any(component.name == key for component, _, _ in self._items)
        return any(component is key for component, _, _ in self._items)

    def _find(self, key: Component | str) -> int:
        """Return the index of the entry for a component, given it or its name.

        A name is resolved through the components, so it follows renames and fails as
        they do on a missing or repeated name. A component is matched by identity.

        Parameters
        ----------
        key : Component | str
            The component, or its name.

        Returns
        -------
        int
            Index of the component's entry.

        Raises
        ------
        KeyError
            If *key* is a component that is not held.
        """
        component = self._components[key] if isinstance(key, str) else key
        for idx, (held, _, _) in enumerate(self._items):
            if held is component:
                return idx
        err_msg = f"{component!r} is not held in {self._components.name}"
        raise KeyError(err_msg)

    @typechecked
    def set_mol_ratio(self, key: Component | str, value: float) -> None:
        """Set the molar ratio of a component; 0 marks it absent.

        A positive ratio is stored and marks the component present, even one that was
        absent. 0 keeps the stored ratio, to be restored when it is marked present again.

        Parameters
        ----------
        key : Component | str
            The component, or its name.
        value : float
            The molar ratio, 0 or more.

        Raises
        ------
        ValueError
            If *value* is negative.
        """
        if value < 0:
            err_msg = f"A molar ratio can't be negative, got {value}"
            raise ValueError(err_msg)
        idx = self._find(key)
        component, _, ratio = self._items[idx]
        if value == 0:
            self._items[idx] = (component, False, ratio)
        else:
            self._items[idx] = (component, True, float(value))

    @typechecked
    def set_presence(self, key: Component | str, present: bool) -> None:
        """Mark a component present or absent, keeping its molar ratio.

        An absent component counts as 0.0 in ``fractions`` and ``mol_percents``, and
        its ratio comes back once it is marked present.

        Parameters
        ----------
        key : Component | str
            The component, or its name.
        present : bool
            True marks the component present, False marks it absent.
        """
        idx = self._find(key)
        component, _, ratio = self._items[idx]
        self._items[idx] = (component, present, ratio)

    def copy(self) -> Self:
        """Return a new composition over the same components and entries.

        The copy is built through the initializer, so it gets its own uid and follows the
        same components collection. Its entries change independently of this one's.

        Returns
        -------
        Self
            The new composition.
        """
        return type(self)(self._components, items=self._items, name=self._name)

    def detach(self) -> None:
        """Stop following the components, once this composition is discarded.

        The entries stay as they are and no longer change with the components.
        Detach only once: a second call finds no subscription and raises.
        """
        self._components.unsubscribe(self._on_components_changed)

    @property
    def _attr_param_map(self) -> dict[str, str]:
        """Attribute names mapped to their initializer parameter names.

        Adds ``_components``, going by ``components``, and ``_items``, going by
        ``items``, to the mapping of ``BaseItem``. The entries keep their stored ratios,
        hidden ones included, so an absent component comes back with its ratio.

        Returns
        -------
        dict[str, str]
            Each attribute to serialize mapped to the parameter name it goes by in the
            serialized output, the repr and the initializer call.
        """
        attrs = super()._attr_param_map
        attrs["_components"] = "components"
        attrs["_items"] = "items"
        return attrs

    @property
    def items(self) -> list[tuple[Component, bool, float]]:
        """Each component's presence and stored molar ratio, in component order.

        A copy, so changing it leaves the composition as it is. An absent component
        keeps its stored ratio here, where ``fractions`` reads it as 0.0.

        Returns
        -------
        list[tuple[Component, bool, float]]
            One (component, present, molar ratio) entry per component, the form the
            initializer takes as *items*.
        """
        return list(self._items)

    @property
    def fractions(self) -> list[float]:
        """Molar ratios of the components in their order, for the generator.

        Each is the component's molar ratio, or 0.0 for an absent one. When all of them
        are 0.0, each reads ``DEFAULT_FRACTION`` instead.

        Returns
        -------
        list[float]
            One molar ratio per component, in the order of the components.
        """
        fractions = [ratio if present else 0.0 for _, present, ratio in self._items]
        if not any(fractions):
            return [self.DEFAULT_FRACTION] * len(fractions)
        return fractions

    @property
    def mol_percents(self) -> list[float]:
        """Molar percentages of the components in their order.

        Each is the component's share of ``fractions``, so an absent component reads 0.0,
        and when all of them are absent each gets an equal share.

        Returns
        -------
        list[float]
            One molar percentage per component, in the order of the components.
        """
        fractions = self.fractions
        total = sum(fractions)
        return [fraction / total * 100 for fraction in fractions]

    @property
    def max_bone_length(self) -> float | None:
        """Longest bone among the components the generator places, in nm.

        A component counts when its entry in ``fractions`` is above 0.0, so an absent one
        is left out unless all are absent. A component without a bone length is skipped.

        Returns
        -------
        float | None
            The longest ``bone_length``, or None if no counted component has one.
        """
        lengths = (
            component.bone_length
            for (component, _, _), fraction in zip(self._items, self.fractions, strict=True)
            if fraction > 0
        )
        return max((length for length in lengths if length is not None), default=None)
