import logging
import uuid
from collections import defaultdict
from pathlib import Path
from typing import Any, Generic, Iterator, TypeVar, overload

import nglview
from typeguard import typechecked

from shapes.basics.defaults import STRUCTURE_EXTENSIONS
from shapes.project.files import BaseFileManager, AppFileManager

logger = logging.getLogger("__main__")

_BaseItem = TypeVar("_BaseItem", bound="BaseItem")
_BaseAsset = TypeVar("_BaseAsset", bound="BaseAsset")


class BaseItem:
    def __init__(self, name: str | None = None):
        super().__init__()
        if name is None:
            self._name = f"{self.__class__.__name__[:3]}{str(uuid.uuid4())[-12:]}"
        else:
            self._name = str(name)

    def __str__(self):
        return f"{self.__class__.__name__}({self.name})"

    def __repr__(self):
        return f"<{type(self).__module__}.{type(self).__qualname__} name: {self.name}>"

    def __hash__(self):
        return hash(self.name)

    def __eq__(self, other) -> bool:
        return isinstance(self, type(other)) and self.name == other.name

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, value):
        self._name = value

    @property
    def _public_attributes(self):
        attrs = []
        attrs += [key for key in self.__dict__.keys() if not key.startswith("_")]
        attrs += [
            key
            for key, value in self.__class__.__dict__.items()
            if (isinstance(value, property) and not key.startswith("_"))
        ]
        return attrs


class BaseAsset(BaseItem):
    def __init__(
        self,
        name: str | None = None,
        paths: list[str | Path] | None = None,
    ):
        super().__init__(name)

        self._manager = AppFileManager()
        self._manager.prepare_path(self.__class__.__name__, self.name)

        if paths is not None:
            self.paths = paths

    def __str__(self):
        attrs = {key: getattr(self, key) for key in self._public_attributes}
        attrs = [
            pair[1] if isinstance(pair[1], BaseCollection) else f"{pair[0]}: {pair[1]}"
            for pair in attrs.items()
        ]
        attrs = "\n- ".join(map(str, attrs))
        attrs_msg = f" with\n- {attrs}" if attrs else ""
        return f"{self.__class__.__name__}({self.name}){attrs_msg}"

    def __setattr__(self, name: str, value: Any) -> None:
        if (
            name != "_manager"
            and hasattr(self, "_manager")
            and (isinstance(value, BaseAsset) or isinstance(value, BaseAssetCollection))
        ):
            value.change_manager(self._manager)
        return object.__setattr__(self, name, value)

    @classmethod
    def load(cls, name: str):
        item_metadata = AppFileManager().load_asset_from_lib(cls.__name__, name)
        return cls(**item_metadata)

    def save(self):
        raise NotImplementedError("The object has to be serializable to implement .save")

    def change_manager(self, manager: BaseFileManager):
        if self._manager is manager:
            return
        old_paths = self._manager.locate(self.__class__.__name__, self.name)
        self._manager = manager
        manager.move_from_custom(self.__class__.__name__, self.name, old_paths)
        for attr_name in self._public_attributes:
            value = getattr(self, attr_name)
            if isinstance(value, BaseAsset) or isinstance(value, BaseAssetCollection):
                value.change_manager(self._manager)

    @property
    def paths(self):
        return self._manager.locate(self.__class__.__name__, self.name)

    @paths.setter
    def paths(self, value: list[str | Path]):
        self._manager.copy_from_custom(self.__class__.__name__, self.name, value)

    def export(self, export_path):
        self._manager.export(self.__class__.__name__, self.name, export_path)

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, value):
        old_paths = self._manager.locate(self.__class__.__name__, self.name)
        self._manager.move_from_custom(self.__class__.__name__, value, old_paths)
        self._name = value


class Solvent(BaseAsset): ...


class Ion(BaseAsset): ...


class Component(BaseAsset):
    def __init__(
        self,
        number_of_atoms: int = 0,
        counter_ion: Ion | str | None = None,
        name: str | None = None,
        paths: list[str | Path] | None = None,
    ):
        super().__init__(name, paths)
        self.mint: int = 0
        self.mext: int = 0
        self.number_of_atoms: int = number_of_atoms
        if isinstance(counter_ion, str):
            self.counter_ion = Ion.load(counter_ion)
        else:
            self.counter_ion: Ion | None = counter_ion

    @property
    def structure_file_path(self):
        for path in self.paths:
            if path.suffix in STRUCTURE_EXTENSIONS:
                return path
        return None

    @property
    def topology_file_path(self):
        for path in self.paths:
            if path.suffix == ".itp":
                return path
        return None

    def show(self):
        if self.structure_file_path is None:
            logger.warning("Nothing to show")
            return
        try:
            shell = get_ipython().__class__.__name__
            if shell == "ZMQInteractiveShell":
                view = nglview.show_structure_file(str(self.structure_file_path))
                view.clear_representations()
                view.add_representation("ball+stick", selection=self.name, radius=0.25)
                return view
            elif shell == "TerminalInteractiveShell":
                raise NotImplementedError
            else:
                raise NotImplementedError
        except NameError:
            return


class Lipid(Component): ...


class Surfactant(Component): ...


class BaseCollection(Generic[_BaseItem]):
    def __init__(self, uniques=False, length_limit=None):
        self._items: list[_BaseItem] = []
        self._name_map = {}
        self._references = defaultdict(list)
        self._uniques = uniques
        self.limit = length_limit

    def __str__(self):
        items = "\n".join(map(lambda x: f"  {x}", self._items))
        items = f"[\n{items}\n]"
        return f"{self.__class__.__name__}: {items}"

    def __repr__(self):
        return f"{self.__class__.__name__}({self.names})"

    def __iter__(self) -> Iterator[_BaseItem]:
        self._cursor = 0
        return self

    def __len__(self):
        return len(self._items)

    def __next__(self) -> _BaseItem:
        if self._cursor >= len(self._items):
            raise StopIteration
        item_at_cursor = self._items[self._cursor]
        self._cursor += 1
        return item_at_cursor

    def __getitem__(self, idx) -> _BaseItem:
        if isinstance(idx, str):
            idx = self._name_map[idx]
        return self._items[idx]

    def _find(self, marker: str | int):
        name = ""
        idx = None
        if isinstance(marker, int):
            idx = marker
            name = self._items[idx].name
        if isinstance(marker, str):
            name = marker
            idx = self._name_map[name]
        return idx, name

    def _reset_name_map(self):
        new_map = {}
        for idx, item in enumerate(self._items):
            new_map[item.name] = idx
        self._name_map = new_map

    def __delitem__(self, idx):
        idx, name = self._find(idx)
        if name in self._name_map:
            del self._name_map[name]
        if idx < len(self._items) and idx >= 0:
            del self._items[idx]
        referenced_in = self._references[name]
        for ref_holder, ref_key in referenced_in:
            del ref_holder[ref_key]

    def __setitem__(self, idx, value: _BaseItem):
        idx, name = self._find(idx)

        del self._name_map[name]

        self._items[idx] = value
        self._name_map[value.name] = idx

    def append(self, value: _BaseItem):
        if self.limit and len(self._items) >= self.limit:
            raise IndexError(
                f"Can't append a new item to the collection with a limit of {self.limit}"
            )
        if value.name in self._name_map and self._uniques:
            return
        idx = len(self._items)
        self._items.append(value)
        self._name_map[value.name] = idx

    def insert(self, idx, value: _BaseItem):
        if self.limit and len(self._items) >= self.limit:
            raise IndexError(
                f"Can't append a new item to the collection with a limit of {self.limit}"
            )
        self._items.insert(idx, value)
        self._reset_name_map()

    def add_reference(self, ref_holder, ref_key, item):
        self._references[item.name].append((ref_holder, ref_key))

    def remove(self, marker):
        if isinstance(marker, BaseItem):
            marker = marker.name
        del self[marker]

    @property
    def names(self):
        return tuple(item.name for item in self._items)


class BaseAssetCollection(BaseCollection[_BaseAsset]):
    def __init__(self, uniques=True, length_limit=None):
        super().__init__(uniques, length_limit)
        self._manager = AppFileManager()

    def __setitem__(self, idx, value: _BaseAsset):
        super().__setitem__(idx, value)
        if self._manager is not None:
            value.change_manager(self._manager)

    def append(self, value: _BaseAsset):
        super().append(value)
        if self._manager is not None:
            value.change_manager(self._manager)

    def insert(self, idx, value: _BaseAsset):
        super().insert(idx, value)
        if self._manager is not None:
            value.change_manager(self._manager)

    def change_manager(self, manager: BaseFileManager):
        self._manager = manager
        for item in self._items:
            item.change_manager(manager)


class Components(BaseAssetCollection[Component]): ...


class Ions(BaseAssetCollection[Ion]):
    def __init__(self, amount_of_pairs: int = 0):
        super().__init__(length_limit=2)
        self.amount_of_pairs: int = amount_of_pairs
        self.match_structure_components: bool = False


class Fractions(BaseItem):
    """A class that holds fraction values for components.

    Attributes
    ----------
    DEFAULT_FRACTION : float
        Used to setup fractions when no value is provided.
    _structure_components : Components
        A reference to components collection to maintain integrity between
        the two objects.
    _component_fraction_map : dict[str,float]
        A mapping between component names and their fraction values.
    """

    DEFAULT_FRACTION: float = 100.0

    @typechecked
    def __init__(self, components: Components, empty: bool, **kwargs) -> None:
        """Initialize the class that holds fraction values for components.

        Maybe optionally filled out with the contents of the `Components` object.

        Parameters
        ----------
        components : Components
            A collection of structure components.
        empty : bool
            A flag to create fractions empty (if True), or fill it with the contents of
            the `Components` object otherwise.
        """
        super().__init__(**kwargs)
        self._structure_components: Components = components
        self._component_fraction_map: dict[str, float] = {}
        if not empty:
            for component in components:
                self._component_fraction_map[component.name] = self.DEFAULT_FRACTION

    def __str__(self) -> str:
        """Custom casting of the object to `str`"""
        return str(self._component_fraction_map)

    def __len__(self) -> int:
        """The number of components in the object.

        Returns:
            int: The amount of components in the object.
        """
        return len(self._component_fraction_map)

    def __eq__(self, other: Any) -> bool:
        """Comparison method.

        True if both objects are `Fractions` and have matching maps.
        """
        return (
            isinstance(other, type(self))
            and self._component_fraction_map == other._component_fraction_map
        )

    def _ensure_components_alignment(self, key: Component | str) -> str:
        """Deletes component reference if it is missing in structure components.

        Parameters
        ----------
        key : Component | str
            A component object or its name.

        Returns
        -------
        str
            A component's name.
        """
        if isinstance(key, Component):
            name = key.name
        else:
            name = key
        if (
            name not in self._structure_components.names
            and name in self._component_fraction_map
        ):
            del self._component_fraction_map[name]
        return name

    @typechecked
    def __getitem__(self, key: Component | str) -> float:
        """Get a fraction value of a component.

        Parameters
        ----------
        key : Component | str
            A component object or its name.

        Returns
        -------
        float
            A fraction of a component.
        """
        name = self._ensure_components_alignment(key)

        return self._component_fraction_map[name]

    @typechecked
    def __setitem__(self, key: Component | str, value: int | float) -> None:
        """Set a fraction value for a component. Int values transformed to float.

        Parameters
        ----------
        key : Component | str
            A component object or its name.
        value : int | float
            A fraction of a component.

        Raises
        ------
        ValueError
            If corresponding component is not present in structure components.
        """
        if isinstance(key, Component):
            component = key
        else:
            try:
                component = self._structure_components[key]
            except KeyError:
                raise ValueError(
                    f"Used key {key} to set a fraction, but a corresponding component "
                    f"was not found among {self._structure_components}."
                )

        self._structure_components.append(component)
        self._structure_components.add_reference(self, component.name, component)

        self._component_fraction_map[component.name] = float(value)

    @typechecked
    def __delitem__(self, key: Component | str) -> None:
        """Set a fraction value for a component.

        Parameters
        ----------
        key : Component | str
            A component object or its name.
        """
        name = self._ensure_components_alignment(key)
        logger.debug(f"Removing {name} from Fractions {self._component_fraction_map}")
        if name not in self._component_fraction_map:
            return
        del self._component_fraction_map[name]

    @overload
    def get(self, key: Component | str, default: float) -> float: ...
    @overload
    def get(self, key: Component | str) -> float | None: ...
    @typechecked
    def get(self, key: Component | str, default: float | None = None) -> float | None:
        """Get a fraction value for a component, or the default otherwise.

        Parameters
        ----------
        key : Component | str
            A component object or its name.
        default : float | None, optional
            A value to return, if a component has no fraction set, by default None.

        Returns
        -------
        float | None
            A fraction value, or the default value.
        """
        name = self._ensure_components_alignment(key)
        if name not in self._component_fraction_map:
            return default
        else:
            return self[name]

    @typechecked
    def remove(self, key: Component | str) -> None:
        """Remove a fraction.

        Parameters
        ----------
        key : Component | str
            A component object or its name.
        """
        name = self._ensure_components_alignment(key)
        if name in self._component_fraction_map:
            del self._component_fraction_map[name]
