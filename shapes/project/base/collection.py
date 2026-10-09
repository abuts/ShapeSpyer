"""Generic collection of items, with optional unique names and a length limit."""

import logging
from collections import defaultdict
from collections.abc import Iterator
from typing import Any, Generic, TypeVar, overload

from shapes.project.base.item import BaseItem

logger = logging.getLogger("__main__")

_BaseItem = TypeVar("_BaseItem", bound="BaseItem")


class BaseCollection(BaseItem, Generic[_BaseItem]):
    """A generic collection that manages a list of ``BaseItem`` instances.

    Items are added, replaced, removed and looked up by index or name, optionally
    under unique names and a length limit. Subscribers hear of every change,
    including one to a held item.
    """

    def __init__(
        self,
        items: list[_BaseItem] | None = None,
        *,
        uniques: bool = False,
        length_limit: int | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the collection with its items.

        Parameters
        ----------
        items : list[_BaseItem] | None, default=None
            Items to start with. None starts the collection empty.
        uniques : bool, default=False
            Whether the items must have unique names.
        length_limit : int | None, default=None
            Maximum number of items. None, or 0, sets no limit.
        **kwargs : Any
            Passed on to the parent initializer.

        Raises
        ------
        ValueError
            If the collection has a length limit and the items exceed it, or the
            collection enforces unique names and a name repeats.
        """
        super().__init__(**kwargs)
        self._items: list[_BaseItem] = [] if items is None else list(items)
        self.uniques = uniques
        self.length_limit = length_limit
        if self.length_limit and len(self._items) > self.length_limit:
            err_msg = (
                f"{self.name} got {len(self._items)} items, over its limit of {self.length_limit}"
            )
            raise ValueError(err_msg)
        self._check_unique()
        for item in self._items:
            item.subscribe(self._on_item_changed)

    def __str__(self) -> str:
        """Return a string representation of the collection.

        Returns
        -------
        str
            ``ClassName: [``, then each item on its own indented line and ``]``, or
            ``ClassName: []`` when empty.
        """
        items = "\n".join(f"  {x}" for x in self._items)
        items = f"[\n{items}\n]" if self._items else "[]"
        return f"{self.__class__.__name__}: {items}"

    def __repr__(self) -> str:
        """Return a representation of the collection with its items.

        Unlike ``BaseItem.__repr__``, the collection's own attributes (``name``,
        ``uniques``, ``length_limit``) are left out; only the items are listed, each as
        its own repr.

        Returns
        -------
        str
            The class name followed by the list of item reprs, as
            ``ClassName([ItemClass(param=value, ...), ...])``.
        """
        return f"{self.__class__.__name__}({self._items})"

    def __iter__(self) -> Iterator[_BaseItem]:
        """Iterate over the items in the collection.

        Returns
        -------
        Iterator[_BaseItem]
            An iterator over the items, in order.
        """
        return iter(self._items)

    def __len__(self) -> int:
        """Return the number of items in the collection.

        Returns
        -------
        int
            The number of items in the collection.
        """
        return len(self._items)

    def __contains__(self, marker: str | BaseItem) -> bool:
        """Check whether an item is in the collection by its name or instance.

        Parameters
        ----------
        marker : str | BaseItem
            The name of the item, or the item itself. An item is matched by identity,
            not by name.

        Returns
        -------
        bool
            True if an item with that name, or that very item, is held, False otherwise.
        """
        if isinstance(marker, BaseItem):
            return any(item is marker for item in self._items)
        return marker in self.names

    @overload
    def __getitem__(self, idx: int | str) -> _BaseItem: ...
    @overload
    def __getitem__(self, idx: slice) -> list[_BaseItem]: ...
    def __getitem__(self, idx: int | str | slice) -> _BaseItem | list[_BaseItem]:
        """Get an item by index or name, or a list of items by slice.

        Parameters
        ----------
        idx : int | str | slice
            The index or name of the item to retrieve, or a slice of items.

        Returns
        -------
        _BaseItem | list[_BaseItem]
            The item with the given index or name, or a list of the sliced items.
        """
        if isinstance(idx, slice):
            return self._items[idx]
        idx = self._find(idx)
        return self._items[idx]

    def _find(self, marker: str | int) -> int:
        """Resolve an index or a name to the non-negative index of one item.

        A name lookup scans the items, so it follows renames. It needs exactly one item
        with that name, whether or not the collection enforces unique names. Any other
        marker is used as an index, so negative indexes and numpy integers work too.

        Parameters
        ----------
        marker : str | int
            The index of the item, or its name.

        Returns
        -------
        int
            The non-negative index of the item.

        Raises
        ------
        KeyError
            If no item or more than one item has the name.
        """
        if not isinstance(marker, str):
            return range(len(self._items))[marker]
        matches = [idx for idx, item in enumerate(self._items) if item.name == marker]
        if not matches:
            err_msg = f"No item named {marker!r} in {self.name}"
            raise KeyError(err_msg)
        if len(matches) > 1:
            err_msg = f"{len(matches)} items named {marker!r} in {self.name}, lookup is ambiguous"
            raise KeyError(err_msg)
        return matches[0]

    def __delitem__(self, idx: int | str) -> None:
        """Remove the item at an index or with a name and notify subscribers.

        Parameters
        ----------
        idx : int | str
            The index or name of the item to remove.
        """
        idx = self._find(idx)
        self._items[idx].unsubscribe(self._on_item_changed)
        del self._items[idx]
        self._notify_changed()

    def __setitem__(self, idx: int | str, value: _BaseItem) -> None:
        """Replace the item with the given index or name and notify subscribers.

        Parameters
        ----------
        idx : int | str
            The index or name of the item to replace.
        value : _BaseItem
            The new item to put in its place.
        """
        idx = self._find(idx)
        self._check_name_free(value.name, replaced_idx=idx)
        self._items[idx].unsubscribe(self._on_item_changed)
        self._items[idx] = value
        value.subscribe(self._on_item_changed)
        self._notify_changed()

    def _check_name_free(self, name: str, replaced_idx: int | None = None) -> None:
        """Ensure no held item has the name, if the names must be unique.

        Parameters
        ----------
        name : str
            The name of an item about to be put into the collection.
        replaced_idx : int | None, default=None
            Non-negative index of the item being replaced, left out of the check.

        Raises
        ------
        ValueError
            If the collection enforces unique names and an item has the name. The
            message lists the indexes holding it.
        """
        if not self.uniques:
            return
        held_at = [
            idx
            for idx, item in enumerate(self._items)
            if item.name == name and idx != replaced_idx
        ]
        if held_at:
            err_msg = f"{self.name} requires unique names, but {name!r} is held at {held_at}"
            raise ValueError(err_msg)

    def _check_unique(self) -> None:
        """Ensure that no name repeats, if the collection enforces unique names.

        Run on construction and by ``_on_item_changed`` once a held item has changed.

        Raises
        ------
        ValueError
            If the collection enforces unique names and a name repeats. The message
            lists the indexes holding each repeated name.
        """
        if not self.uniques:
            return
        duplicates = self.duplicates
        if duplicates:
            clashes = ", ".join(f"{name!r} at {idxs}" for name, idxs in duplicates.items())
            err_msg = f"{self.name} requires unique names, but got {clashes}"
            raise ValueError(err_msg)

    def _on_item_changed(self) -> None:
        """Check the names after a held item changed, then notify subscribers.

        Subscribed to every held item.
        """
        self._check_unique()
        self._notify_changed()

    def append(self, value: _BaseItem) -> None:
        """Append a new item to the collection and notify subscribers.

        Parameters
        ----------
        value : _BaseItem
            The item to be appended to the collection.

        Raises
        ------
        IndexError
            If the collection is already at its length limit.
        """
        if self.length_limit and len(self._items) >= self.length_limit:
            err_msg = (
                f"Can't append a new item to the collection with a limit of {self.length_limit}"
            )
            raise IndexError(err_msg)
        self._check_name_free(value.name)
        self._items.append(value)
        value.subscribe(self._on_item_changed)
        self._notify_changed()

    def insert(self, idx: int, value: _BaseItem) -> None:
        """Insert an item at the specified index and notify subscribers.

        Parameters
        ----------
        idx : int
            The index at which the item should be inserted.
        value : _BaseItem
            The item to be inserted into the collection.

        Raises
        ------
        IndexError
            If the collection is already at its length limit.
        """
        if self.length_limit and len(self._items) >= self.length_limit:
            err_msg = (
                f"Can't insert a new item to the collection with a limit of {self.length_limit}"
            )
            raise IndexError(err_msg)
        self._check_name_free(value.name)
        self._items.insert(idx, value)
        value.subscribe(self._on_item_changed)
        self._notify_changed()

    def remove(self, marker: int | str | BaseItem) -> None:
        """Remove an item from the collection and notify subscribers.

        Parameters
        ----------
        marker : int | str | BaseItem
            The index or name of the item, or the item itself. An item is matched by
            identity, not by name, and the first occurrence is removed.

        Raises
        ------
        KeyError
            If no item or more than one item has the name, or the given item is not held.
        """
        if isinstance(marker, BaseItem):
            held_at = [idx for idx, item in enumerate(self._items) if item is marker]
            if not held_at:
                err_msg = f"{marker!r} is not held in {self.name}"
                raise KeyError(err_msg)
            marker = held_at[0]
        del self[marker]

    @property
    def names(self) -> tuple[str, ...]:
        """Names of the items, in order.

        Returns
        -------
        tuple[str, ...]
            The name of each item.
        """
        return tuple(item.name for item in self._items)

    @property
    def duplicates(self) -> dict[str, list[int]] | None:
        """The names held by more than one item.

        Returns
        -------
        dict[str, list[int]] | None
            Each repeated name with the indexes of the items holding it. None when no
            name repeats.
        """
        indexes: dict[str, list[int]] = defaultdict(list)
        for idx, item in enumerate(self._items):
            indexes[item.name].append(idx)
        duplicates = {name: idxs for name, idxs in indexes.items() if len(idxs) > 1}
        return duplicates or None

    @property
    def _attr_param_map(self) -> dict[str, str]:
        """Attribute names mapped to their initializer parameter names.

        Adds ``_items``, going by ``items``, to the mapping of ``BaseItem``.

        Returns
        -------
        dict[str, str]
            Each attribute to serialize mapped to the parameter name it goes by in the
            serialized output, the repr and the initializer call.
        """
        attrs = super()._attr_param_map
        attrs["_items"] = "items"
        return attrs
