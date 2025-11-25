import os
import uuid
from collections import defaultdict
from typing import Optional, Iterator, TypeVar, Generic

from shapes.project.files import FileManager
from shapes.basics.defaults import STRUCTURE_EXTENSIONS


_BaseItem = TypeVar("_BaseItem", bound="BaseItem")

class BaseItem:
    def __init__(self, name: Optional[str] = None, **kwargs):
        super().__init__()
        del kwargs
        if name is None:
            self.name = str(uuid.uuid1())[-12:]
        else:
            self.name = str(name)

    def __str__(self):
        return f"{self.__class__.__name__}({self.name})"

    def __repr__(self):
        return str(self)

    def __hash__(self):
        return hash(self.name)

    def __eq__(self, other) -> bool:
        return isinstance(self, type(other)) and self.name == other.name

    @classmethod
    def load(cls, name: str):
        item_metadata = FileManager().load_from_assets(cls.__name__, name)
        return cls(**item_metadata)
    
    def save(self):
        raise NotImplementedError("The object has to be serializable to implement .save")


class Component(BaseItem):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.structure_file_path = ""
        self.topology_file_path = ""
        
        for path in kwargs.get("paths", []):
            _, ext = os.path.splitext(path)
            if ext in STRUCTURE_EXTENSIONS:
                self.structure_file_path = path
            if ext == ".itp":
                self.topology_file_path = path

    def show(self):
        raise NotImplementedError


class Ion(Component):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.amount = 0

    def __str__(self):
        return f"{self.amount} {super().__str__()}"

    def __repr__(self):
        return str(self)


class Lipid(Component):
    pass


class Surfactant(Component):
    pass


class BaseCollection(Generic[_BaseItem]):
    def __init__(self, uniques=False):
        self._items: list[_BaseItem] = []
        self._name_map = {}
        self._references = defaultdict(list)
        self._uniques = uniques

    def __str__(self):
        if len(self._items) > 1:
            items = "\n".join(map(lambda x: f"   {x}", self._items))
            items = f"[\n{items}\n]"
        else:
            items = str(self._items)
        return f"{self.__class__.__name__}: {items}"

    def __repr__(self):
        return f"{self.__class__.__name__}: {self._items}"

    def __iter__(self) -> Iterator:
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
            idx=  marker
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
        if value.name in self._name_map and self._uniques:
            return
        idx = len(self._items)
        self._items.append(value)
        self._name_map[value.name] = idx

    def insert(self, idx, value: _BaseItem):
        self._items.insert(idx, value)
        self._reset_name_map()

    def add_reference(self, ref_holder, ref_key, item):
        self._references[item.name].append((ref_holder, ref_key))

    def remove(self, marker):
        if isinstance(marker, BaseItem):
            marker = marker.name
        
        del self[marker]




class Components(BaseCollection):
    # TODO access by name?
    def __init__(self):
        super().__init__(uniques=True)
        self._items: list[Component] = []

    @property
    def names(self):
        return tuple(item.name for item in self._items)


class Ions(BaseCollection):
    def __init__(self):
        super().__init__()
        self._items: list[Ion] = []


class Solution:
    def __init__(self, *args, **kwargs):
        self.ions = Ions()
        for arg in args:
            if isinstance(arg, Ion):
                self.ions.append(arg)
