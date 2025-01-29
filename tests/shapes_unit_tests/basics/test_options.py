import pytest

from shapes.basics.options import ValidatedAttrs, Shape, ShapeName


@pytest.fixture
def dummy():
    """Creates an example class, derived from ValidatedAttrs to use it's
    dependent attributes functionality. In this example, the 'dependent' attribute 
    is tied to the 'prime' attribute: it checks not to have the same value.
    """
    class DummyVA(ValidatedAttrs):
        DUMMY_EXCEPTION = ValueError("provided value is invalid")
        def __init__(self):
            super().__init__()
            self.__prime = None
            self.__dependent = None

            self._register_dependency("prime", "dependent")

        @property
        def prime(self):
            return self.__prime

        @prime.setter
        def prime(self, value):
            self.__prime = value

        @property
        def dependent(self):
            return self.__dependent

        @dependent.setter
        def dependent(self, value):
            if self.prime == value:
                raise self.DUMMY_EXCEPTION
            self.__dependent = value

    return DummyVA()


class TestValidatedAttrs:
    """Coupled to dummy fixture implementation: 'dependent' is
    dependent on 'prime' and it cannot have the same value.
    """
    def test_valid_modification(self, dummy, mocker): 
        """ValidatedAttrs modifies __setattr__, the tests check if valid and
        unregistered
        attributes are set correctly.
        """
        m = mocker.Mock()
        dummy.add_listener(m)
        dummy.prime = 0
        dummy.dependent = 1
        dummy.unregistered = 2

        assert dummy.prime == 0
        assert dummy.dependent == 1
        assert dummy.unregistered == 2
        m.update.assert_not_called()
        assert len(dummy.invalid_attributes) == 0


    def test_invalidating_modification(self, dummy):
        dummy.dependent = 0
        dummy.prime = 0

        assert dummy.prime == 0
        assert dummy.dependent == 0
        assert len(dummy.invalid_attributes) == 1
        assert dummy.invalid_attributes.get("dependent") == dummy.DUMMY_EXCEPTION

    def test_validating_modification(self, dummy):
        dummy.dependent = 0
        dummy.prime = 0

        assert len(dummy.invalid_attributes) == 1

        dummy.prime = 1

        assert len(dummy.invalid_attributes) == 0

    def test_registered_notifications(self, dummy, mocker):
        m = mocker.Mock()

        dummy.add_listener(m)

        dummy.dependent = 1
        dummy.prime = 1

        assert dummy.prime == 1
        m.update.assert_called_once_with("dependent", dummy.DUMMY_EXCEPTION)


@pytest.fixture
def ishapes():
    # 193 - 205
    return {
        Shape('rod'): 2,
        Shape('ball'): 3,
        Shape('balp'): -3,
        Shape('ring'): 1,
        Shape('mix'): 4,
        Shape('ves'): 5,
        Shape('vesp'): -5,
        Shape('lat'): 6,
        Shape('lat2'): -6,
        Shape('lat3'): 7,
        Shape('waves'): -2,
        Shape('smiles'): -1,
        Shape('bilayer'): 8,
    }


class TestShape:
    """Testing to validate the refactoring with code imported directly from 
    shape.py. Rows are numbered based on 
    commit #f2776c9b148dcb0c513932e268a996304288c313
    At row 242 ishapes -3 and -5 are modified to be 3 and 5, so, after 242 
    what initially was 'balp' and 'vesp' are checked as ishapes 3 and 5
    """

    def test_is_ball(self, ishapes: dict[Shape, int]):
        # 184 inpPars.getShapeType()[:3] == 'bal'
        # 1391 elif ishape == 3:
        for shape, ishape in ishapes.items():
            if shape.name.name[:3] == 'bal':
                assert shape.is_ball
            else:
                assert not shape.is_ball
            if ishape == 3 or ishape == -3:
                assert shape.is_ball
            else:
                assert not shape.is_ball

    def test_is_vesicle(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 488 elif ishape != 5
            if ishape != 5 and ishape != -5: # after 242 change
                assert not shape.is_vesicle
        # 1304 elif ishape == 5: 
            if ishape == 5 or ishape == -5: # after 242 change
                assert shape.is_vesicle


    def test_is_full_vesicle(self, ishapes: dict[Shape, int]):
        for shape, _ in ishapes.items():
        # TODO potential bug, why vesp is not assessed as well?
        # 188, 190 inpPars.getShapeType()=='ves'
            if shape.name.name == "ves":
                assert shape.is_vesicle and not shape.is_pinned
            else:
                assert not shape.is_vesicle or shape.is_pinned



    def test_can_have_fracs(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 207 NOT if abs(ishape) > 5 or ishape in {4, -1}:
            if abs(ishape) > 5 or ishape in {4, -1}:
                assert not shape.can_have_fracs
            else:
                assert shape.can_have_fracs


    def test_is_spherical(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 211 if abs(ishape) in {3,5}:
            if abs(ishape) in {3,5}:
                assert shape.is_spherical
            else:
                assert not shape.is_spherical

    def test_is_partially_spherical(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 241 if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
            if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
                assert shape.is_partially_spherical
            else:
                assert not shape.is_partially_spherical

    def test_is_smiles(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 281 if ishape == -1:
            if ishape == -1:
                assert shape.is_smiles
            else:
                assert not shape.is_smiles

    def test_is_bilayer(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 479 elif ishape == 8:
        # 1482 elif ishape == 8:
        # 1583 if ishape == 8:
            if ishape == 8:
                assert shape.is_bilayer
            else:
                assert not shape.is_bilayer

    def test_is_pinned(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 242 inpPars.setFlagPin(ishape < 0)
            if ishape < 0:
                assert shape.is_pinned
            else:
                assert not shape.is_pinned

    def test_is_smiles_or_waves(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 476 if ishape in {-1, -2}:
            if ishape in {-1, -2}:
                assert shape.is_smiles or shape.is_waves
            else:
                assert not (shape.is_smiles or shape.is_waves)


    def test_is_lattice(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 481 elif abs(ishape) > 5: # and (ishape != 8):
        # 1487 elif abs(ishape) > 5: #and (ishape != 8):
            if abs(ishape) > 5 and (ishape != 8):
                assert shape.is_lattice
            else:
                assert not shape.is_lattice
        # 1517 NOT if abs(ishape) < 6 or ishape == 8:
            if abs(ishape) < 6 or ishape == 8:
                assert not shape.is_lattice
            else:
                assert shape.is_lattice


    def test_is_dens(self, ishapes: dict[Shape, int]):
        for shape, _ in ishapes.items():
        # 860 if inpPars.getShapeType() == 'dens':
            if shape.name.name == 'dens':
                assert shape.is_dens
            else:
                assert not shape.is_dens


    def test_is_backboned(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 1069 if (ishape != 4 and abs(ishape) < 6) or (ishape == 8):
            if  (ishape != 4 and abs(ishape) < 6) or (ishape == 8):
                assert shape.is_backboned
            else:
                assert not shape.is_backboned

    def test_is_waves(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 1136 if ishape == -2:
            if ishape == -2:
                assert shape.is_waves
            else:
                assert not shape.is_waves


    def test_is_rod(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 1461 elif ishape == 2:
            if ishape == 2:
                assert shape.is_rod
            else:
                assert not shape.is_rod


    def test_is_ring_or_mix(self, ishapes: dict[Shape, int]):
        for shape, ishape in ishapes.items():
        # 1500 else:  # ring/stack/spiral (depending on input)
            if ishape == -2: # 1136
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 5 or ishape == -5: #1304 + 242 change
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 3 or ishape == -3: #1391 + 242 change
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 2: # 1461
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 8: # 1482
                assert not shape.is_ring_or_mix_or_smiles
            elif abs(ishape) > 5: # 1487
                assert not shape.is_ring_or_mix_or_smiles
            else: # 1500
                assert shape.is_ring_or_mix_or_smiles


if __name__ == "__main__":
    pytest.main()
