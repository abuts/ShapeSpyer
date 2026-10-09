import numpy as np
import pytest

from shapes.project.base import BaseCollection, BaseItem


class TestBaseCollection:
    def test_serialization_roundtrip(self):
        obj = BaseCollection(uniques=True, name="TestCollection")
        ser = obj.to_dict()
        restored = BaseCollection.from_dict(ser)

        # _attr_param_map serializes: name (scalar), length_limit (scalar),
        # uniques (scalar, non-default so a dropped value can't pass),
        # _items (collection, empty by default -> compare length only).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert restored.uniques == obj.uniques
        assert len(restored.names) == len(obj.names)

    def test_serialization_roundtrip_keeps_items(self):
        obj = BaseCollection(
            [BaseItem(name="item1"), BaseItem(name="item2")], name="TestCollection"
        )

        restored = BaseCollection.from_dict(obj.to_dict())

        assert restored.names == obj.names

    def test_serialization_roundtrip_keeps_shared_item(self):
        item = BaseItem(name="item1")
        obj = BaseCollection([item, item], name="TestCollection")

        restored = BaseCollection.from_dict(obj.to_dict())

        assert restored[0] is restored[1]

    def test_str_lists_items(self):
        collection = BaseCollection(
            [BaseItem(name="item1"), BaseItem(name="item2")], name="TestCollection"
        )

        assert str(collection) == "BaseCollection: [\n  BaseItem(item1)\n  BaseItem(item2)\n]"

    def test_str_empty(self):
        collection = BaseCollection(name="TestCollection")

        assert str(collection) == "BaseCollection: []"

    def test_repr_lists_items(self):
        collection = BaseCollection([BaseItem(name="item1")], name="TestCollection")

        assert repr(collection) == "BaseCollection([BaseItem(name=item1)])"

    def test_iter_yields_items_in_order(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first, second], name="TestCollection")

        assert list(collection) == [first, second]

    def test_contains_by_name_and_instance(self):
        item = BaseItem(name="item1")
        collection = BaseCollection([], name="TestCollection")
        collection.append(item)

        assert "item1" in collection
        assert item in collection
        assert "missing" not in collection
        assert BaseItem(name="missing") not in collection

    def test_contains_other_instance_with_held_name(self):
        collection = BaseCollection([BaseItem(name="item1")], name="TestCollection")

        assert "item1" in collection
        assert BaseItem(name="item1") not in collection

    def test_getitem_by_name_after_rename(self):
        item = BaseItem(name="old")
        collection = BaseCollection([], name="TestCollection")
        collection.append(item)

        item.name = "new"

        assert collection["new"] is item
        assert "old" not in collection

    def test_getitem_by_name_from_init_items(self):
        item = BaseItem(name="item1")
        collection = BaseCollection([item], name="TestCollection")

        assert collection["item1"] is item

    def test_init_items_list_is_copied(self):
        items = [BaseItem(name="item1")]
        collection = BaseCollection(items, name="TestCollection")

        items.append(BaseItem(name="item2"))

        assert collection.names == ("item1",)

    def test_getitem_by_duplicate_name_raises(self):
        collection = BaseCollection(
            [BaseItem(name="twin"), BaseItem(name="twin")], name="TestCollection"
        )

        with pytest.raises(KeyError):
            collection["twin"]

    def test_getitem_by_missing_name_raises(self):
        collection = BaseCollection([BaseItem(name="item1")], name="TestCollection")

        with pytest.raises(KeyError):
            collection["missing"]

    def test_getitem_by_numpy_int(self):
        second = BaseItem(name="item2")
        collection = BaseCollection([BaseItem(name="item1"), second], name="TestCollection")

        assert collection[np.int64(1)] is second

    def test_append_duplicate_name_raises(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], uniques=True, name="TestCollection"
        )

        with pytest.raises(ValueError):
            collection.append(BaseItem(name="item1"))
        assert len(collection) == 1

    def test_insert_duplicate_name_raises(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], uniques=True, name="TestCollection"
        )

        with pytest.raises(ValueError):
            collection.insert(0, BaseItem(name="item1"))
        assert len(collection) == 1

    def test_append_over_length_limit_raises(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], length_limit=1, name="TestCollection"
        )

        with pytest.raises(IndexError):
            collection.append(BaseItem(name="item2"))
        assert collection.names == ("item1",)

    def test_insert_over_length_limit_raises(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], length_limit=1, name="TestCollection"
        )

        with pytest.raises(IndexError):
            collection.insert(0, BaseItem(name="item2"))
        assert collection.names == ("item1",)

    def test_init_over_length_limit_raises(self):
        with pytest.raises(ValueError):
            BaseCollection(
                [BaseItem(name="item1"), BaseItem(name="item2")],
                length_limit=1,
                name="TestCollection",
            )

    def test_setitem_duplicate_name_raises(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first, second], uniques=True, name="TestCollection")

        with pytest.raises(ValueError):
            collection[1] = BaseItem(name="item1")
        assert collection[1] is second

    def test_setitem_same_name_replaces(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], uniques=True, name="TestCollection"
        )
        replacement = BaseItem(name="item1")

        collection["item1"] = replacement

        assert collection["item1"] is replacement

    def test_setitem_negative_index_same_name_replaces(self):
        collection = BaseCollection(
            [BaseItem(name="item1"), BaseItem(name="item2")], uniques=True, name="TestCollection"
        )
        replacement = BaseItem(name="item2")

        collection[-1] = replacement

        assert collection[1] is replacement

    def test_setitem_larger_negative_index_same_name_replaces(self):
        items = [BaseItem(name=f"item{i}") for i in range(1, 5)]
        collection = BaseCollection(items, uniques=True, name="TestCollection")
        replacement = BaseItem(name="item2")

        collection[-3] = replacement

        assert collection[1] is replacement

    def test_setitem_negative_index_out_of_range_raises(self):
        items = [BaseItem(name=f"item{i}") for i in range(1, 5)]
        collection = BaseCollection(items, uniques=True, name="TestCollection")

        with pytest.raises(IndexError):
            collection[-5] = BaseItem(name="item5")
        assert collection.names == ("item1", "item2", "item3", "item4")

    def test_getitem_slice_returns_list(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        third = BaseItem(name="item3")
        collection = BaseCollection([first, second, third], name="TestCollection")

        assert collection[1:] == [second, third]

    def test_rename_to_held_name_raises(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        BaseCollection([first, second], uniques=True, name="TestCollection")

        with pytest.raises(ValueError):
            second.name = "item1"

    def test_rename_to_free_name(self):
        item = BaseItem(name="item1")
        collection = BaseCollection([item], uniques=True, name="TestCollection")

        item.name = "item2"

        assert collection["item2"] is item

    def test_removed_item_rename_is_not_checked(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first, second], uniques=True, name="TestCollection")
        collection.remove(second)

        second.name = "item1"

        assert second.name == "item1"

    def test_remove_other_instance_with_held_name_raises(self):
        held = BaseItem(name="item1")
        collection = BaseCollection([held], name="TestCollection")

        with pytest.raises(KeyError):
            collection.remove(BaseItem(name="item1"))
        assert collection[0] is held

    def test_remove_instance_among_duplicate_names(self):
        first = BaseItem(name="twin")
        second = BaseItem(name="twin")
        collection = BaseCollection([first, second], name="TestCollection")

        collection.remove(second)

        assert len(collection) == 1
        assert collection[0] is first

    def test_remove_by_index(self):
        second = BaseItem(name="item2")
        collection = BaseCollection([BaseItem(name="item1"), second], name="TestCollection")

        collection.remove(0)

        assert len(collection) == 1
        assert collection[0] is second

    def test_remove_missing_name_raises(self):
        held = BaseItem(name="item1")
        collection = BaseCollection([held], name="TestCollection")

        with pytest.raises(KeyError):
            collection.remove("missing")
        assert collection[0] is held

    def test_rename_to_held_name_without_uniques(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first, second], name="TestCollection")

        second.name = "item1"

        assert collection.names == ("item1", "item1")

    def test_replaced_item_rename_is_not_checked(self):
        first = BaseItem(name="item1")
        old = BaseItem(name="item2")
        collection = BaseCollection([first, old], uniques=True, name="TestCollection")
        collection[1] = BaseItem(name="item3")

        old.name = "item1"

        assert old.name == "item1"

    def test_appended_item_rename_is_checked(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first], uniques=True, name="TestCollection")
        collection.append(second)

        with pytest.raises(ValueError):
            second.name = "item1"

    def test_inserted_item_rename_is_checked(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first], uniques=True, name="TestCollection")
        collection.insert(0, second)

        with pytest.raises(ValueError):
            second.name = "item1"

    def test_replacing_item_rename_is_checked(self):
        first = BaseItem(name="item1")
        new = BaseItem(name="item3")
        collection = BaseCollection(
            [first, BaseItem(name="item2")], uniques=True, name="TestCollection"
        )
        collection[1] = new

        with pytest.raises(ValueError):
            new.name = "item1"

    def test_init_duplicate_names_raises(self):
        with pytest.raises(ValueError):
            BaseCollection(
                [BaseItem(name="twin"), BaseItem(name="twin")],
                uniques=True,
                name="TestCollection",
            )

    def test_append_free_name_despite_existing_clash(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first, second], uniques=True, name="TestCollection")
        with pytest.raises(ValueError):
            second.name = "item1"
        third = BaseItem(name="item3")

        collection.append(third)

        assert collection["item3"] is third

    def test_duplicates_after_rejected_rename(self):
        first = BaseItem(name="item1")
        second = BaseItem(name="item2")
        collection = BaseCollection([first, second], uniques=True, name="TestCollection")
        assert collection.duplicates is None

        with pytest.raises(ValueError):
            second.name = "item1"

        assert collection.duplicates == {"item1": [0, 1]}

    def test_duplicates_without_uniques(self):
        collection = BaseCollection(
            [BaseItem(name="twin"), BaseItem(name="twin")], name="TestCollection"
        )

        assert collection.duplicates == {"twin": [0, 1]}

    def test_append_notifies_subscribers(self):
        collection = BaseCollection([BaseItem(name="item1")], name="TestCollection")
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        collection.append(BaseItem(name="item2"))

        assert notifications == [("item1", "item2")]

    def test_insert_notifies_subscribers(self):
        collection = BaseCollection([BaseItem(name="item1")], name="TestCollection")
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        collection.insert(0, BaseItem(name="item2"))

        assert notifications == [("item2", "item1")]

    def test_setitem_notifies_subscribers(self):
        collection = BaseCollection([BaseItem(name="item1")], name="TestCollection")
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        collection[0] = BaseItem(name="item2")

        assert notifications == [("item2",)]

    def test_remove_notifies_subscribers(self):
        collection = BaseCollection(
            [BaseItem(name="item1"), BaseItem(name="item2")], name="TestCollection"
        )
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        collection.remove("item1")

        assert notifications == [("item2",)]

    def test_item_rename_notifies_subscribers(self):
        item = BaseItem(name="item1")
        collection = BaseCollection([item], uniques=True, name="TestCollection")
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        item.name = "item2"

        assert notifications == [("item2",)]

    def test_rejected_rename_does_not_notify(self):
        second = BaseItem(name="item2")
        collection = BaseCollection(
            [BaseItem(name="item1"), second], uniques=True, name="TestCollection"
        )
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        with pytest.raises(ValueError):
            second.name = "item1"

        assert notifications == []

    def test_rejected_append_does_not_notify(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], uniques=True, name="TestCollection"
        )
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        with pytest.raises(ValueError):
            collection.append(BaseItem(name="item1"))

        assert notifications == []

    def test_rejected_setitem_does_not_notify(self):
        collection = BaseCollection(
            [BaseItem(name="item1"), BaseItem(name="item2")], uniques=True, name="TestCollection"
        )
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        with pytest.raises(ValueError):
            collection[1] = BaseItem(name="item1")

        assert notifications == []

    def test_append_over_length_limit_does_not_notify(self):
        collection = BaseCollection(
            [BaseItem(name="item1")], length_limit=1, name="TestCollection"
        )
        notifications = []
        collection.subscribe(lambda: notifications.append(collection.names))

        with pytest.raises(IndexError):
            collection.append(BaseItem(name="item2"))

        assert notifications == []
