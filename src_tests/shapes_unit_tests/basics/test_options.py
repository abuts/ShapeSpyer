import pytest

from shapes.basics.options import ValidatedAttrs


@pytest.fixture
def dummy():
    """Creates an example class, derived from ValidatedAttrs to use it's
    dependent attributes functionality. In this example, the 'child' attribute 
    is dependent on the 'parent' attribute: it cannot have the same value.
    """
    class DummyVA(ValidatedAttrs):
        DUMMY_EXCEPTION = ValueError("provided value is invalid")
        def __init__(self):
            super().__init__()
            self.__parent = None
            self.__child = None

            self._register_dependency("parent", "child")

        @property
        def parent(self):
            return self.__parent

        @parent.setter
        def parent(self, value):
            self.__parent = value

        @property
        def child(self):
            return self.__child

        @child.setter
        def child(self, value):
            if self.parent == value:
                raise self.DUMMY_EXCEPTION
            self.__child = value

    return DummyVA()


class TestValidatedAttrs:
    """Coupled to dummy fixture implementation: 'child' is
    dependent on 'parent': it cannot have the same value.
    """
    def test_valid_modification(self, dummy, mocker): 
        """ValidatedAttrs modifies __setattr__, the tests check if valid
        attributes are set correctly.
        """
        m = mocker.Mock()
        dummy.add_listener(m)
        dummy.parent = 0
        dummy.child = 1

        assert dummy.parent == 0
        assert dummy.child == 1
        m.update.assert_not_called()
        assert len(dummy.invalid_attributes) == 0


    def test_invalidating_modification(self, dummy):
        dummy.child = 0
        dummy.parent = 0

        assert dummy.parent == 0
        assert dummy.child == 0
        assert len(dummy.invalid_attributes) == 1
        assert dummy.invalid_attributes.get("child") == dummy.DUMMY_EXCEPTION

    def test_validating_modification(self, dummy):
        dummy.child = 0
        dummy.parent = 0

        assert len(dummy.invalid_attributes) == 1

        dummy.parent = 1

        assert len(dummy.invalid_attributes) == 0

    def test_registered_notifications(self, dummy, mocker):
        m = mocker.Mock()

        dummy.add_listener(m)

        dummy.child = 1
        dummy.parent = 1

        assert dummy.parent == 1
        m.update.assert_called_once_with("child", dummy.DUMMY_EXCEPTION)


if __name__ == "__main__":
    pytest.main()
