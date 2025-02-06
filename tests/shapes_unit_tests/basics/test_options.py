from typing import Dict

import numpy as np
import pytest

from shapes.basics.defaults import Fill, ShapeName
from shapes.basics.globals import TINY, TwoPi
from shapes.basics.options import Shape, ShapeOptions, ValidatedAttrs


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
        Shape("rod"): 2,
        Shape("ball"): 3,
        Shape("balp"): -3,
        Shape("ring"): 1,
        Shape("mix"): 4,
        Shape("ves"): 5,
        Shape("vesp"): -5,
        Shape("lat"): 6,
        Shape("lat2"): -6,
        Shape("lat3"): 7,
        Shape("waves"): -2,
        Shape("smiles"): -1,
        Shape("bilayer"): 8,
    }


class TestShape:
    """Testing to validate the refactoring with code imported directly from
    shape.py. Rows are numbered based on
    commit #f2776c9b148dcb0c513932e268a996304288c313
    At row 242 ishapes -3 and -5 are modified to be 3 and 5, so, after 242
    what initially was 'balp' and 'vesp' are checked as ishapes 3 and 5
    """

    def test_is_ball(self, ishapes: Dict[Shape, int]):
        # 184 inpPars.getShapeType()[:3] == 'bal'
        # 1391 elif ishape == 3:
        for shape, ishape in ishapes.items():
            if shape.name.name[:3] == "BAL":
                assert shape.is_ball
            else:
                assert not shape.is_ball
            if ishape == 3 or ishape == -3:
                assert shape.is_ball
            else:
                assert not shape.is_ball

    def test_is_vesicle(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 488 elif ishape != 5
            if ishape != 5 and ishape != -5:  # after 242 change
                assert not shape.is_vesicle
            # 1304 elif ishape == 5:
            if ishape == 5 or ishape == -5:  # after 242 change
                assert shape.is_vesicle

    def test_is_full_vesicle(self, ishapes: Dict[Shape, int]):
        for shape, _ in ishapes.items():
            # TODO potential bug, why vesp is not assessed as well?
            # 188, 190 inpPars.getShapeType()=='ves'
            if shape.name.name == "VES":
                assert shape.is_vesicle and not shape.is_pinned
            else:
                assert not shape.is_vesicle or shape.is_pinned

    def test_can_have_fracs(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 207 NOT if abs(ishape) > 5 or ishape in {4, -1}:
            if abs(ishape) > 5 or ishape in {4, -1}:
                assert not shape.can_have_fracs
            else:
                assert shape.can_have_fracs

    def test_is_spherical(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 211 if abs(ishape) in {3,5}:
            if abs(ishape) in {3, 5}:
                assert shape.is_spherical
            else:
                assert not shape.is_spherical

    def test_is_partially_spherical(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 241 if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
            if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
                assert shape.is_partially_spherical
            else:
                assert not shape.is_partially_spherical

    def test_is_smiles(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 281 if ishape == -1:
            if ishape == -1:
                assert shape.is_smiles
            else:
                assert not shape.is_smiles

    def test_is_bilayer(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 479 elif ishape == 8:
            # 1482 elif ishape == 8:
            # 1583 if ishape == 8:
            if ishape == 8:
                assert shape.is_bilayer
            else:
                assert not shape.is_bilayer

    def test_is_pinned(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 242 inpPars.setFlagPin(ishape < 0)
            if ishape < 0:
                assert shape.is_pinned
            else:
                assert not shape.is_pinned

    def test_is_smiles_or_waves(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 476 if ishape in {-1, -2}:
            if ishape in {-1, -2}:
                assert shape.is_smiles or shape.is_waves
            else:
                assert not (shape.is_smiles or shape.is_waves)

    def test_is_lattice(self, ishapes: Dict[Shape, int]):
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

    def test_is_dens(self, ishapes: Dict[Shape, int]):
        for shape, _ in ishapes.items():
            # 860 if inpPars.getShapeType() == 'dens':
            if shape.name.name == "DENS":
                assert shape.is_dens
            else:
                assert not shape.is_dens

    def test_is_backboned(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 1069 if (ishape != 4 and abs(ishape) < 6) or (ishape == 8):
            if (ishape != 4 and abs(ishape) < 6) or (ishape == 8):
                assert shape.is_backboned
            else:
                assert not shape.is_backboned

    def test_is_waves(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 1136 if ishape == -2:
            if ishape == -2:
                assert shape.is_waves
            else:
                assert not shape.is_waves

    def test_is_rod(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 1461 elif ishape == 2:
            if ishape == 2:
                assert shape.is_rod
            else:
                assert not shape.is_rod

    def test_is_ring_or_mix(self, ishapes: Dict[Shape, int]):
        for shape, ishape in ishapes.items():
            # 1500 else:  # ring/stack/spiral (depending on input)
            if ishape == -2:  # 1136
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 5 or ishape == -5:  # 1304 + 242 change
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 3 or ishape == -3:  # 1391 + 242 change
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 2:  # 1461
                assert not shape.is_ring_or_mix_or_smiles
            elif ishape == 8:  # 1482
                assert not shape.is_ring_or_mix_or_smiles
            elif abs(ishape) > 5:  # 1487
                assert not shape.is_ring_or_mix_or_smiles
            else:  # 1500
                assert shape.is_ring_or_mix_or_smiles


@pytest.fixture
def listener(mocker):
    lstr = mocker.Mock()
    return lstr


@pytest.fixture
def options(listener):
    opts = ShapeOptions()
    opts.add_listener(listener)
    return opts


class TestShapeOptions:
    """Testing to validate the refactoring with code imported directly from
    shape.py. Rows are numbered based on
    commit #f2776c9b148dcb0c513932e268a996304288c313
    """

    @pytest.mark.parametrize("alpha,expected", [(12, 12), (1.0e-13, 0), (-1.0e-13, 0)])
    def test_alpha_setter(self, alpha, expected, options, listener):
        # 511 - 516
        # TODO check if condition is correct => only within if: len(oext) < 4

        options.alpha = alpha

        if options.alpha > 1.0e-12:  # non-default LEFT
            assert options.alpha == expected
            listener.update.assert_not_called()
        elif options.alpha < -1.0e-12:  # non-default RIGHT
            assert options.alpha == expected
            listener.update.assert_not_called()
        else:
            assert options.alpha == expected
            listener.update.assert_called_once()

    @pytest.mark.parametrize("theta,expected", [(12, 12), (1.0e-13, 0), (-1.0e-13, 0)])
    def test_theta_setter(self, theta, expected, options, listener):
        # 517 - 522
        # TODO check if condition is correct => only within if: len(oext) < 4

        options.theta = theta

        if options.theta > 1.0e-12:  # non-default LEFT
            assert options.theta == expected
            listener.update.assert_not_called()
        elif options.theta < -1.0e-12:  # non-default RIGHT
            assert options.theta == expected
            listener.update.assert_not_called()
        else:
            assert options.theta == expected
            listener.update.assert_called_once()

    def test_dmin_waves(self, mocker, options, listener):
        # 1159
        # if ishape == -2:
        #     inpPars.setMinDist(0.7)
        # TODO what's the point of resetting the value after all other values
        # were checked against the 'user input' dmin?

        options.shape = mocker.MagicMock(is_waves=False)
        options.dmin = 0.2
        assert options.dmin == 0.2

        options.shape = mocker.MagicMock(is_waves=True)
        assert options.dmin == 0.7
        listener.update.assert_any_call("dmin")

    def test_cavr_validation_dmin(self, options, listener):
        # 161-163
        # if inpPars.getShapeRadius() < DMIN:
        #     inpPars.setShapeRadius(DMIN)
        options.dmin = 0.3
        options.cavr = 0.4
        assert options.cavr == 0.4

        options.dmin = 0.5
        assert options.cavr == 0.5
        listener.update.assert_any_call("cavr")

    def test_cavr_validation_fill_rings(self, mocker, options, listener):
        # 241, 244-246
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #   if inpPars.getShapeFill()[:5] == 'rings' and inpPars.getShapeLring() > 1:
        #     # min radius of the interior surface
        #       inpPars.setShapeRadius(max(inpPars.getShapeRadius(), DMIN * abs(inpPars.getShapeLring()) / TwoPi))
        options.shape = mocker.MagicMock(is_partially_spherical=True, is_waves=False)
        options.fill = Fill.RINGS  # or RINGS0

        options.lring = 7

        options.cavr = options.dmin + 0.1
        assert options.cavr == options.dmin + 0.1
        options.fill = Fill.RINGS0
        assert options.cavr == options.dmin + 0.1

        options.lring = -10
        # due to lring being reset
        assert options.cavr == options.dmin * abs(options.lring) / TwoPi

        listener.update.assert_called_with("cavr")

    def test_cavr_validation_fill_fibo(self, mocker, options, listener):
        # 241, 252-255
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        # nmols = inpPars.getShapeNmols()
        # # min radius of the interior surface
        # inpPars.setShapeRadius(max(inpPars.getShapeRadius(), np.sqrt(DMIN**2 * float(nmols) / (3.04 * Pi))))
        options.fill = Fill.FIBO
        options.shape = mocker.MagicMock(is_partially_spherical=True, is_waves=False)
        options.nmols = 2

        options.cavr = options.dmin + 0.1
        assert options.cavr == options.dmin + 0.1

        # TODO fails because nmols is checked against dmin and cavr and cannot be set
        options.nmols = 30
        assert options.cavr == np.sqrt(options.dmin**2 * options.nmols / (3.04 * np.pi))
        listener.update.assert_any_call("cavr")

    @pytest.mark.parametrize("fill", [Fill.RINGS, Fill.RINGS0])
    def test_nmol_validation(self, mocker, options, listener, fill):
        # 211 - 213
        # if abs(ishape) in {3,5}:
        #     if inpPars.getShapeFill()[:5]=='rings' and inpPars.getShapeNmols() > 0:
        #         inpPars.setShapeNmols(0)
        options.shape = mocker.MagicMock(is_spherical=True, is_waves=False)
        options.fill = fill
        options.nmols = 2
        assert options.nmols == 0
        listener.update.assert_called_with("nmols")

    @pytest.mark.parametrize("nmols, expected", [(4, 38), (0, 1), (-20, 20)])
    def test_nmol_validation_fill_fibo(
        self, mocker, options, listener, nmols, expected
    ):
        # 241, 252-260, 263, 264
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #     elif inpPars.getShapeFill() == 'fibo' and inpPars.getShapeNmols() > 1:
        #         nmols = inpPars.getShapeNmols()
        #         # min radius of the interior surface
        #         inpPars.setShapeRadius(max(inpPars.getShapeRadius(), np.sqrt(DMIN**2 * float(nmols) / (3.04 * Pi))))
        #         nmols = int(TINY + 3.04 * Pi * inpPars.getShapeRadius()**2 / DMIN**2)
        #         if nmols != inpPars.getShapeLring():
        #             print(f"\n{sname}::main(): WARNING! resetting molecule number for the structure "
        #                 f"{inpPars.getShapeNmols()} -> {nmols} - due to Dmin / Rmin constraints!")
        #             inpPars.setShapeNmols(nmols)
        #     elif inpPars.getShapeFill() == 'fibo':
        #         inpPars.setShapeNmols(max(abs(inpPars.getShapeNmols()), 1))
        options.shape = mocker.MagicMock(is_partially_spherical=True, is_waves=False)
        options.cavr = 1
        options.fill = Fill.FIBO

        options.nmols = nmols
        assert options.nmols == expected
        listener.update.assert_called_with("nmols")

    def test_check_empty_structure_fibo(self, mocker, options, listener):
        # 211 + 216-223
        # if abs(ishape) in {3,5}:
        #     if inpPars.getShapeFill()=='fibo' and inpPars.getShapeNmols() < 1\
        #     and inpPars.getShapeRadius() < DMIN+TINY:
        #         print(f"\n{sname}::main(): Requested number of molecules "
        #             f"'--nmols={inpPars.getShapeNmols()}' < 1 "
        #             f"for '--shape={inpPars.getShapeType()}' with '--fill={inpPars.getShapeFill()}' "
        #             f"and '--cavr={inpPars.getShapeRadius()}' (empty structure)"
        #             f"- FULL STOP!!!\n")
        #         sys.exit(1)
        options.shape = mocker.MagicMock(is_spherical=True)
        options.nmols = 0

        options.cavr = options.dmin

        with pytest.raises(ValueError):
            options.fill = Fill.FIBO

        options.cavr = options.dmin + 0.1
        options.fill = Fill.FIBO

        with pytest.raises(ValueError):
            options.cavr = 0.2

        options.nmols = 2
        options.cavr = options.dmin

        with pytest.raises(ValueError):
            options.nmols = 0

        options.shape = mocker.MagicMock(is_spherical=False)
        options.nmols = 0

        with pytest.raises(ValueError):
            options.shape = mocker.MagicMock(is_spherical=True)

        listener.assert_not_called()

    def test_check_empty_structure_rings(self, mocker, options, listener):
        # 211 + 224-231
        # if abs(ishape) in {3,5}:
        # elif inpPars.getShapeFill()[:5]=='rings' and inpPars.getShapeLring() < 1\
        #   and inpPars.getShapeRadius() < DMIN+TINY:
        #     print(f"\n{sname}::main(): Requested number of molecules on equatorial ring "
        #          f"'--lring={inpPars.getShapeLring()}' < 1 "
        #          f"for '--shape={inpPars.getShapeType()}' with '--fill={inpPars.getShapeFill()}' "
        #          f"and '--cavr={inpPars.getShapeRadius()}' (empty structure)"
        #          f"- FULL STOP!!!\n")
        #     sys.exit(1)
        options.fill = Fill.MESH

        options.shape = mocker.MagicMock(is_spherical=True)
        options.lring = 0
        options.cavr = options.dmin

        with pytest.raises(ValueError):
            options.fill = Fill.RINGS

        with pytest.raises(ValueError):
            options.fill = Fill.RINGS0

        options.cavr = options.dmin + 1
        options.fill = Fill.RINGS

        with pytest.raises(ValueError):
            options.cavr = 0.2

        options.lring = 2
        options.cavr = options.dmin

        with pytest.raises(ValueError):
            options.lring = 0

        options.shape = mocker.MagicMock(is_spherical=False)
        options.lring = 0

        with pytest.raises(ValueError):
            options.shape = mocker.MagicMock(is_spherical=True)

        listener.assert_not_called()

    def test_check_empty_structure_lring_nmols(self, mocker, options, listener):
        # 211 + 232 - 239
        # if abs(ishape) in {3,5}:
        # if inpPars.getShapeNmols() + inpPars.getShapeLring() < 1 \
        #   and inpPars.getShapeRadius() < DMIN+TINY:
        #     print(f"\n{sname}::main(): Requested number of molecules "
        #          f"'--nmols={inpPars.getShapeNmols()}' and '--lring={inpPars.getShapeLring()}' < 1 "
        #          f"for '--shape={inpPars.getShapeType()}' "
        #          f"and '--cavr={inpPars.getShapeRadius()}' (empty structure)"
        #          f"- FULL STOP!!!\n")
        #     sys.exit(1)
        options.lring = 1
        options.nmols = 0
        options.shape = mocker.MagicMock(is_spherical=True)
        options.cavr = options.dmin

        with pytest.raises(ValueError):
            options.lring = 0

        options.cavr = options.dmin + 1
        options.lring = 0

        with pytest.raises(ValueError):
            options.cavr = 0.2

        options.shape = mocker.MagicMock(is_spherical=False)
        options.cavr = options.dmin

        with pytest.raises(ValueError):
            options.shape = mocker.MagicMock(is_spherical=True)

    def test_lring_validation(self, mocker, options, listener):
        # 214 - 215
        # if abs(ishape) in {3,5}:
        #     if inpPars.getShapeFill()=='fibo' and inpPars.getShapeLring() > 0:
        #         inpPars.setShapeLring(0)
        options.cavr = options.dmin + 0.3
        options.shape = mocker.MagicMock(is_spherical=True)
        options.fill = Fill.FIBO

        options.lring = 1
        assert options.lring == 0
        listener.update.assert_called()

        # 241, 244-251
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #     if inpPars.getShapeFill()[:5] == 'rings' and inpPars.getShapeLring() > 1:
        #         # min radius of the interior surface
        #         lring = int(TINY + inpPars.getShapeRadius() * TwoPi / DMIN)
        #         if lring != inpPars.getShapeLring():
        #             print(f"\n{sname}::main(): WARNING! resetting molecule number for the largest ring (equator) "
        #                   f"{inpPars.getShapeLring()} -> {lring} - due to Dmin / Rmin constraints!")
        #             inpPars.setShapeLring(lring)

        options.shape = mocker.MagicMock(is_partially_spherical=True)
        options.fill = Fill.RINGS

        options.lring = 2
        assert options.lring == int(TINY + options.cavr * TwoPi / options.dmin)

        options.fill = Fill.RINGS0

        options.lring = 2
        assert options.lring == int(TINY + options.cavr * TwoPi / options.dmin)

    @pytest.mark.parametrize(
        "lring,fill,expected",
        [
            (-20, Fill.RINGS, 20),
            (0, Fill.RINGS, 1),
            (-20, Fill.RINGS0, 20),
            (0, Fill.RINGS0, 1),
        ],
    )
    def test_lring_validation2(self, mocker, options, listener, lring, fill, expected):
        # 241, 261-262
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        # elif inpPars.getShapeFill()[:5] == 'rings': #getshapelring <= 1
        #     inpPars.setShapeLring(max(abs(inpPars.getShapeLring()), 1))

        options.shape = mocker.MagicMock(is_partially_spherical=True)
        options.fill = fill
        options.lring = lring
        assert options.lring == expected
        listener.update.assert_called()

    @pytest.mark.parametrize("lring,expected", [(-20, 20), (0, 1), (-20, 20), (0, 1)])
    def test_lring_validation3(self, mocker, options, listener, lring, expected):
        # 241, 265-266
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #     pass
        # else:
        #     inpPars.setShapeLring(max(abs(inpPars.getShapeLring()), 1))

        options.shape = mocker.MagicMock(is_partially_spherical=False)
        options.lring = lring
        assert options.lring == expected
        listener.update.assert_called()

    def test_shape_validations(self, mocker, options, listener):
        # 183 - 191
        # if inpPars.getShapeLayers()[0] > 1:
        #     if inpPars.getShapeType()[:3] == 'bal':
        #         inpPars.setShapeType('ves')
        #         print(f"\n{sname}::main(): Requested number of layers {inpPars.getShapeLayers()[0]} > 1 "
        #               f" for 'ball' shape -> reset to 'ves' (vesicle) shape!..")
        options.shape = Shape(ShapeName.VES)
        options.layers = 2
        options.shape = Shape(ShapeName.BALL)

        assert options.shape.name is ShapeName.VES
        listener.update.assert_any_call("shape")

    @pytest.mark.parametrize(
        "layers,expected,ves,pin,bal",
        [
            (2, 1, True, True, False),
            (2, 1, False, True, False),
            (2, 1, False, False, False),
            (0, 2, True, False, True),
            (0, 2, True, False, False),
        ],
    )
    def test_layers_validations(
        self, mocker, options, listener, layers, expected, ves, pin, bal
    ):
        # 183 - 191
        # if inpPars.getShapeLayers()[0] > 1:
        #     if not inpPars.getShapeType()=='ves':
        #         inpPars.setShapeLayers(1)
        # elif inpPars.getShapeType()=='ves':
        #     inpPars.setShapeLayers(2)

        options.shape = mocker.MagicMock(is_vesicle=ves, is_pinned=pin, is_ball=bal)
        options.layers = layers

        assert options.layers[0] == expected
        listener.update.assert_called_with("layers")

    def test_fill_ves_validation(self, mocker, options):
        # 1304, 1330 - 1333
        # elif ishape == 5:
        #     if inpPars.getShapeFill()[:5] == 'rings':
        #     ...
        #     elif inpPars.getShapeFill() == 'fibo':
        #     ...
        #     else:
        # print(f"\n{sname}::main(): Unsupported option '--fill={inpPars.getShapeFill()}' "
        #                   f"- FULL STOP!!!")
        #             sys.exit(1)

        options.nmols = 5

        options.shape = mocker.MagicMock(is_vesicle=True, is_ball=False)
        options.cavr = options.dmin + 0.1

        options.fill = Fill.FIBO
        options.fill = Fill.RINGS
        options.fill = Fill.RINGS0

        with pytest.raises(ValueError):
            options.fill = Fill.MESH

    def test_fill_bal_validation(self, mocker, options):
        # 1391, 1415-1418
        # elif ishape == 3:
        #     if inpPars.getShapeFill()[:5] == 'rings':
        #     ...
        #     elif inpPars.getShapeFill() == 'fibo':
        #     ...
        #     else:
        # print(f"\n{sname}::main(): Unsupported option '--fill={inpPars.getShapeFill()}' "
        #                   f"- FULL STOP!!!")
        #             sys.exit(1)

        options.nmols = 5

        options.shape = mocker.MagicMock(is_vesicle=False, is_ball=True)
        options.cavr = options.dmin + 0.1

        options.fill = Fill.FIBO
        options.fill = Fill.RINGS
        options.fill = Fill.RINGS0

        with pytest.raises(ValueError):
            options.fill = Fill.MESH


if __name__ == "__main__":
    pytest.main()
