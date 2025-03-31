import os
from typing import Any, Dict, cast
from unittest.mock import Mock

import numpy as np
import pytest
from pytest_mock import MockerFixture

from shapes.basics.defaults import (
    OUTPUT_EXTENTIONS,
    SDLM,
    SDLP,
    Fill,
    ShapeName,
)
from shapes.basics.globals import TINY, Pi, TwoPi
from shapes.basics.options import (
    InputOptions,
    MoleculeOptions,
    OptionsSerDes,
    OutputOptions,
    ShapeOptions,
    ShapeType,
    ValidatedAttrs,
)


class DummyVA(ValidatedAttrs):
    DUMMY_EXCEPTION = ValueError("provided value is invalid")

    def __init__(self) -> None:
        super().__init__()
        self.__prime: Any = None
        self.__dependent: Any = None
        self.unregistered: Any = None

        self._register_dependency("prime", "dependent")

    @property
    def prime(self):  # -> Any:
        return self.__prime

    @prime.setter
    def prime(self, value: Any) -> None:
        self.__prime = value

    @property
    def dependent(self):  # -> Any:
        return self.__dependent

    @dependent.setter
    def dependent(self, value: Any) -> None:
        if self.prime == value:
            raise self.DUMMY_EXCEPTION
        self.__dependent = value


@pytest.fixture
def dummy() -> DummyVA:
    """Creates an example class, derived from ValidatedAttrs to use it's
    dependent attributes functionality. In this example, the 'dependent' attribute
    is tied to the 'prime' attribute: it checks not to have the same value.
    """

    return DummyVA()


class TestValidatedAttrs:
    """Coupled to dummy fixture implementation: 'dependent' is
    dependent on 'prime' and it cannot have the same value.
    """

    def test_valid_modification(self, dummy: DummyVA, mocker: MockerFixture):
        """ValidatedAttrs modifies __setattr__, the tests check if valid and
        unregistered
        attributes are set correctly.
        """
        m = cast(Mock, mocker.Mock())
        dummy.add_listener(m)
        dummy.prime = 0
        dummy.dependent = 1
        dummy.unregistered = 2

        assert dummy.prime == 0
        assert dummy.dependent == 1
        assert dummy.unregistered == 2
        m.update.assert_not_called()
        assert len(dummy.invalid_attributes) == 0

    def test_invalidating_modification(self, dummy: DummyVA):
        dummy.dependent = 0
        dummy.prime = 0

        assert dummy.prime == 0
        assert dummy.dependent == 0
        assert len(dummy.invalid_attributes) == 1
        assert (
            dummy.invalid_attributes.get("dependent") == dummy.DUMMY_EXCEPTION
        )

    def test_validating_modification(self, dummy: DummyVA):
        dummy.dependent = 0
        dummy.prime = 0

        assert len(dummy.invalid_attributes) == 1

        dummy.prime = 1

        assert len(dummy.invalid_attributes) == 0

    def test_registered_notifications(
        self, dummy: DummyVA, mocker: MockerFixture
    ):
        m = cast(Mock, mocker.Mock())

        dummy.add_listener(m)

        dummy.dependent = 1
        dummy.prime = 1

        assert dummy.prime == 1
        m.update.assert_called_once_with(
            dummy, "dependent", dummy.DUMMY_EXCEPTION
        )


@pytest.fixture
def ishapes():
    # 193 - 205
    return {
        ShapeType("rod"): 2,
        ShapeType("ball"): 3,
        ShapeType("balp"): -3,
        ShapeType("ring"): 1,
        ShapeType("mix"): 4,
        ShapeType("ves"): 5,
        ShapeType("vesp"): -5,
        ShapeType("lat"): 6,
        ShapeType("lat2"): -6,
        ShapeType("lat3"): 7,
        ShapeType("waves"): -2,
        ShapeType("smiles"): -1,
        ShapeType("bilayer"): 8,
    }


class TestShape:
    """Testing to validate the refactoring with code imported directly from
    shape.py. Rows are numbered based on
    commit #f2776c9b148dcb0c513932e268a996304288c313
    At row 242 ishapes -3 and -5 are modified to be 3 and 5, so, after 242
    what initially was 'balp' and 'vesp' are checked as ishapes 3 and 5
    """

    def test_is_ball(self, ishapes: Dict[ShapeType, int]):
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

    def test_is_vesicle(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 488 elif ishape != 5
            if ishape != 5 and ishape != -5:  # after 242 change
                assert not shape.is_vesicle
            # 1304 elif ishape == 5:
            if ishape == 5 or ishape == -5:  # after 242 change
                assert shape.is_vesicle

    def test_is_full_vesicle(self, ishapes: Dict[ShapeType, int]):
        for shape, _ in ishapes.items():
            # TODO potential bug, why vesp is not assessed as well?
            # 188, 190 inpPars.getShapeType()=='ves'
            if shape.name.name == "VES":
                assert shape.is_vesicle and not shape.is_pinned
            else:
                assert not shape.is_vesicle or shape.is_pinned

    def test_can_have_fracs(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 207 NOT if abs(ishape) > 5 or ishape in {4, -1}:
            if abs(ishape) > 5 or ishape in {4, -1}:
                assert not shape.can_have_fracs
            else:
                assert shape.can_have_fracs

    def test_is_spherical(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 211 if abs(ishape) in {3,5}:
            if abs(ishape) in {3, 5}:
                assert shape.is_spherical
            else:
                assert not shape.is_spherical

    def test_is_partially_spherical(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 241 if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
            if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
                assert shape.is_partially_spherical
            else:
                assert not shape.is_partially_spherical

    def test_is_smiles(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 281 if ishape == -1:
            if ishape == -1:
                assert shape.is_smiles
            else:
                assert not shape.is_smiles

    def test_is_bilayer(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 479 elif ishape == 8:
            # 1482 elif ishape == 8:
            # 1583 if ishape == 8:
            if ishape == 8:
                assert shape.is_bilayer
            else:
                assert not shape.is_bilayer

    def test_is_pinned(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 242 inpPars.setFlagPin(ishape < 0)
            if ishape < 0:
                assert shape.is_pinned
            else:
                assert not shape.is_pinned

    def test_is_smiles_or_waves(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 476 if ishape in {-1, -2}:
            if ishape in {-1, -2}:
                assert shape.is_smiles or shape.is_waves
            else:
                assert not (shape.is_smiles or shape.is_waves)

    def test_is_lattice(self, ishapes: Dict[ShapeType, int]):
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

    def test_is_dens(self, ishapes: Dict[ShapeType, int]):
        for shape, _ in ishapes.items():
            # 860 if inpPars.getShapeType() == 'dens':
            if shape.name.name == "DENS":
                assert shape.is_dens
            else:
                assert not shape.is_dens

    def test_is_backboned(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 1069 if (ishape != 4 and abs(ishape) < 6) or (ishape == 8):
            if (ishape != 4 and abs(ishape) < 6) or (ishape == 8):
                assert shape.is_backboned
            else:
                assert not shape.is_backboned

    def test_is_waves(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 1136 if ishape == -2:
            if ishape == -2:
                assert shape.is_waves
            else:
                assert not shape.is_waves

    def test_is_rod(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 1461 elif ishape == 2:
            if ishape == 2:
                assert shape.is_rod
            else:
                assert not shape.is_rod

    def test_is_ring_or_mix(self, ishapes: Dict[ShapeType, int]):
        for shape, ishape in ishapes.items():
            # 1500 else:  # ring/stack/spiral (depending on input)
            if ishape == -2:  # 1136
                assert not shape.is_ring
            elif ishape == 5 or ishape == -5:  # 1304 + 242 change
                assert not shape.is_ring
            elif ishape == 3 or ishape == -3:  # 1391 + 242 change
                assert not shape.is_ring
            elif ishape == 2:  # 1461
                assert not shape.is_ring
            elif ishape == 8:  # 1482
                assert not shape.is_ring
            elif abs(ishape) > 5:  # 1487
                assert not shape.is_ring
            elif ishape == 1:  # 1500
                assert shape.is_ring


@pytest.fixture
def listener(mocker: MockerFixture) -> Mock:
    lstr = cast(Mock, mocker.Mock())
    return lstr


@pytest.fixture
def options(listener: Mock) -> ShapeOptions:
    opts = ShapeOptions()
    opts.add_listener(listener)
    return opts


class TestShapeOptions:
    """Testing to validate the refactoring with code imported directly from
    shape.py. Rows are numbered based on
    commit #f2776c9b148dcb0c513932e268a996304288c313
    """

    def test_dmin_waves(
        self, mocker: MockerFixture, options: ShapeOptions, listener: Mock
    ):
        # 1159
        # if ishape == -2:
        #     inpPars.setMinDist(0.7)
        # TODO what's the point of resetting the value after all other values
        # were checked against the 'user input' dmin?

        options.type = mocker.MagicMock(is_waves=False)
        options.dmin = 0.2
        assert options.dmin == 0.2

        options.type = mocker.MagicMock(is_waves=True)
        assert options.dmin == 0.7
        listener.update.assert_any_call(options, "dmin")

    @pytest.mark.parametrize(
        "cavr, dmin, fill, expected",
        [
            (0.3, 0.4, Fill.FIBO, 0.4),
            (0.2, 0.5, Fill.RINGS, 0.25),
            (0.2, 0.5, Fill.RINGS0, 0.25),
        ],
    )
    def test_cavr_validation_dmin(
        self,
        options: ShapeOptions,
        listener: Mock,
        cavr: float,
        dmin: float,
        fill: Fill,
        expected: float,
    ):
        # 161-163
        # if inpPars.getShapeRadius() < DMIN:
        #     inpPars.setShapeRadius(DMIN)
        options.dmin = dmin
        options.fill = fill
        options.cavr = cavr
        assert options.cavr == expected

        listener.update.assert_any_call(options, "cavr")

    @pytest.mark.parametrize("fill", [Fill.RINGS, Fill.RINGS0])
    def test_cavr_validation_fill_rings(
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        listener: Mock,
        fill: Fill,
    ):
        # 241, 244-246
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #   if inpPars.getShapeFill()[:5] == 'rings' and inpPars.getShapeLring() > 1:
        #     # min radius of the interior surface
        #       inpPars.setShapeRadius(max(inpPars.getShapeRadius(), DMIN * abs(inpPars.getShapeLring()) / TwoPi))
        options.type = mocker.MagicMock(
            is_partially_spherical=True, is_waves=False
        )
        options.fill = fill
        options.lring = 20

        options.cavr = options.dmin + 0.1

        assert options.cavr == options.dmin + 0.1

        options.lring = 10

        assert options.cavr == options.dmin * abs(options.lring) / TwoPi

        listener.update.assert_called_with(options, "cavr")

    def test_cavr_validation_fill_fibo(
        self, mocker: MockerFixture, options: ShapeOptions, listener: Mock
    ):
        # 241, 252-255
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        # nmols = inpPars.getShapeNmols()
        # # min radius of the interior surface
        # inpPars.setShapeRadius(max(inpPars.getShapeRadius(), np.sqrt(DMIN**2 * float(nmols) / (3.04 * Pi))))
        options.fill = Fill.FIBO
        options.type = mocker.MagicMock(
            is_partially_spherical=True, is_waves=False
        )
        options.nmols = 20

        options.cavr = options.dmin + 0.1
        assert options.cavr == options.dmin + 0.1

        # TODO fails because nmols is checked against dmin and cavr and cannot be set
        options.nmols = 30
        assert options.cavr == np.sqrt(
            options.dmin**2 * options.nmols / (3.04 * np.pi)
        )
        listener.update.assert_any_call(options, "cavr")

    @pytest.mark.parametrize("fill", [Fill.RINGS, Fill.RINGS0])
    def test_nmol_validation(
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        listener: Mock,
        fill: Fill,
    ):
        # 211 - 213
        # if abs(ishape) in {3,5}:
        #     if inpPars.getShapeFill()[:5]=='rings' and inpPars.getShapeNmols() > 0:
        #         inpPars.setShapeNmols(0)
        options.type = mocker.MagicMock(is_spherical=True, is_waves=False)
        options.fill = Fill.FIBO

        assert options.nmols != 0

        options.fill = fill

        assert options.nmols == 0
        listener.update.assert_any_call(options, "nmols")

    def test_nmol_validation_fill_fibo(
        self, mocker: MockerFixture, options: ShapeOptions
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

        options.type = mocker.MagicMock(
            is_partially_spherical=True, is_waves=False
        )
        options.fill = Fill.FIBO

        options.nmols = 23
        assert options.nmols == int(
            TINY + 3.04 * Pi * options.cavr**2 / options.dmin**2
        )

    @pytest.mark.parametrize("illegal_nmols", [5, 1, 0, -15])
    def test_nmol_validation_le_rmin_dmin_constraint(
        self, options: ShapeOptions, mocker: MockerFixture, illegal_nmols: int
    ):
        # changed the original logic:
        # 241, 263, 264
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #     elif inpPars.getShapeFill() == 'fibo' and inpPars.getShapeNmols() > 1:
        #         ...
        #     elif inpPars.getShapeFill() == 'fibo':
        #         inpPars.setShapeNmols(max(abs(inpPars.getShapeNmols()), 1))
        options.type = mocker.MagicMock(
            is_partially_spherical=True, is_waves=False
        )
        options.fill = Fill.FIBO

        with pytest.raises(ValueError):
            options.nmols = illegal_nmols

    @pytest.mark.parametrize("cavr", [0.00001, 0.015, 0.3, 1, 15, 1500])
    def test_check_empty_structure_fibo(
        self, mocker: MockerFixture, options: ShapeOptions, cavr: float
    ):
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
        options.type = mocker.MagicMock(is_spherical=True)
        options.fill = Fill.FIBO
        options.dmin = cavr

        options.cavr = cavr
        assert options.nmols > 1

    @pytest.mark.parametrize(
        "cavr, fill",
        [
            (0.00001, Fill.RINGS),
            (0.015, Fill.RINGS),
            (0.3, Fill.RINGS),
            (1, Fill.RINGS),
            (15, Fill.RINGS),
            (1500, Fill.RINGS),
            (0.00001, Fill.RINGS0),
            (0.015, Fill.RINGS0),
            (0.3, Fill.RINGS0),
            (1, Fill.RINGS0),
            (15, Fill.RINGS0),
            (1500, Fill.RINGS0),
        ],
    )
    def test_check_empty_structure_rings(
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        cavr: float,
        fill: Fill,
    ):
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
        options.fill = fill
        options.type = mocker.MagicMock(is_spherical=True)
        options.dmin = cavr

        options.cavr = cavr
        assert options.lring > 1

    @pytest.mark.parametrize(
        "cavr, fill",
        [
            (0.00001, Fill.RINGS),
            (0.3, Fill.RINGS),
            (1, Fill.RINGS),
            (150, Fill.RINGS),
            (0.00001, Fill.RINGS0),
            (0.3, Fill.RINGS0),
            (1, Fill.RINGS0),
            (150, Fill.RINGS0),
            (0.00001, Fill.FIBO),
            (0.3, Fill.FIBO),
            (1, Fill.FIBO),
            (150, Fill.FIBO),
        ],
    )
    def test_check_empty_structure_lring_nmols(
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        cavr: float,
        fill: Fill,
    ):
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

        options.type = mocker.MagicMock(is_spherical=True)
        options.fill = fill
        options.dmin = cavr

        options.cavr = cavr
        assert options.nmols + options.lring >= 1

    def test_lring_validation_fibo(
        self, mocker: MockerFixture, options: ShapeOptions, listener: Mock
    ):
        # 214 - 215
        # if abs(ishape) in {3,5}:
        #     if inpPars.getShapeFill()=='fibo' and inpPars.getShapeLring() > 0:
        #         inpPars.setShapeLring(0)
        options.cavr = options.dmin + 0.3
        options.type = mocker.MagicMock(is_spherical=True)
        options.fill = Fill.RINGS

        assert options.lring != 0

        options.fill = Fill.FIBO
        assert options.lring == 0
        listener.update.assert_any_call(options, "nmols")

    @pytest.mark.parametrize("fill", [Fill.RINGS, Fill.RINGS0])
    def test_lring_validation_rings(
        self, mocker: MockerFixture, options: ShapeOptions, fill: Fill
    ):
        # 241, 244-251
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        #     if inpPars.getShapeFill()[:5] == 'rings' and inpPars.getShapeLring() > 1:
        #         # min radius of the interior surface
        #         lring = int(TINY + inpPars.getShapeRadius() * TwoPi / DMIN)
        #         if lring != inpPars.getShapeLring():
        #             print(f"\n{sname}::main(): WARNING! resetting molecule number for the largest ring (equator) "
        #                   f"{inpPars.getShapeLring()} -> {lring} - due to Dmin / Rmin constraints!")
        #             inpPars.setShapeLring(lring)

        options.type = mocker.MagicMock(is_partially_spherical=True)
        options.fill = fill

        options.lring = 25

        assert options.lring == int(TINY + options.cavr * TwoPi / options.dmin)

    @pytest.mark.parametrize(
        "illegal_lring,fill",
        [
            (-20, Fill.RINGS),
            (0, Fill.RINGS),
            (-20, Fill.RINGS0),
            (0, Fill.RINGS0),
            (1, Fill.RINGS0),
            (1, Fill.RINGS0),
        ],
    )
    def test_lring_validation_le_rmin_dmin_constraint(
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        listener: Mock,
        illegal_lring: int,
        fill: Fill,
    ):
        # REDONE THIS LOGIC. Now you can't setup lring that violates rmin/dmin contraint!
        # 241, 261-262
        # if abs(ishape) == 3 or abs(ishape) == 5 or ishape in {1, 2}:
        # elif inpPars.getShapeFill()[:5] == 'rings': #getshapelring <= 1
        #     inpPars.setShapeLring(max(abs(inpPars.getShapeLring()), 1))
        # else:
        #     inpPars.setShapeLring(max(abs(inpPars.getShapeLring()), 1))

        options.type = mocker.MagicMock(is_partially_spherical=True)
        options.fill = fill
        with pytest.raises(ValueError):
            options.lring = illegal_lring
        listener.update.assert_called()

    def test_shape_validations(self, options: ShapeOptions, listener: Mock):
        # 183 - 191
        # if inpPars.getShapeLayers()[0] > 1:
        #     if inpPars.getShapeType()[:3] == 'bal':
        #         inpPars.setShapeType('ves')
        #         print(f"\n{sname}::main(): Requested number of layers {inpPars.getShapeLayers()[0]} > 1 "
        #               f" for 'ball' shape -> reset to 'ves' (vesicle) shape!..")
        options.type = ShapeType(ShapeName.VES)
        options.layers = 2
        options.type = ShapeType(ShapeName.BALL)

        assert options.type.name is ShapeName.VES
        listener.update.assert_any_call(options, "type")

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
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        listener: Mock,
        layers: int,
        expected: int,
        ves: bool,
        pin: bool,
        bal: bool,
    ):
        # 183 - 191
        # if inpPars.getShapeLayers()[0] > 1:
        #     if not inpPars.getShapeType()=='ves':
        #         inpPars.setShapeLayers(1)
        # elif inpPars.getShapeType()=='ves':
        #     inpPars.setShapeLayers(2)

        options.type = mocker.MagicMock(
            is_vesicle=ves, is_pinned=pin, is_ball=bal
        )
        options.layers = layers

        assert options.layers[0] == expected
        listener.update.assert_any_call(options, "layers")

    @pytest.mark.parametrize(
        "is_vesicle, is_ball", [(True, False), (False, True)]
    )
    def test_fill_ves_validation(
        self,
        mocker: MockerFixture,
        options: ShapeOptions,
        is_vesicle: bool,
        is_ball: bool,
    ):
        # 1304, 1330 - 1333, 1391, 1415-1418
        # elif ishape == 5:
        #     if inpPars.getShapeFill()[:5] == 'rings':
        #     ...
        #     elif inpPars.getShapeFill() == 'fibo':
        #     ...
        #     else:
        #          print(f"\n{sname}::main(): Unsupported option '--fill={inpPars.getShapeFill()}' "
        #                f"- FULL STOP!!!")
        #          sys.exit(1)
        # elif ishape == 3:
        #     if inpPars.getShapeFill()[:5] == 'rings':
        #     ...
        #     elif inpPars.getShapeFill() == 'fibo':
        #     ...
        #     else:
        #         print(f"\n{sname}::main(): Unsupported option '--fill={inpPars.getShapeFill()}' "
        #               f"- FULL STOP!!!")
        #         sys.exit(1)
        options.type = mocker.MagicMock(is_vesicle=is_vesicle, is_ball=is_ball)
        options.cavr = options.dmin + 0.1

        options.fill = Fill.FIBO
        options.fill = Fill.RINGS
        options.fill = Fill.RINGS0

        with pytest.raises(ValueError):
            options.fill = Fill.MESH


@pytest.fixture
def input_params_options() -> Dict[str, Any]:  # -> dict[str, Any]:
    # default dict of inputs from shapes.basics.input:175-247
    _options: Dict[str, Any] = {  # INPUT path/file
        # AB: default: the full file name is expected
        # AB: consider adding similar logic for dealing with base and extension as for OUTPUT
        "input": {
            "path": ".",  # 'inp'          # default
            "file": "config_inp.gro",  # default
            "base": None,  # 'config_inp'  # default
            "ext": None,  # '.gro'        # default
            "box": None,  # 'config.box'  # default
            "isbase": False,  # default (auxilary)
        },
        # OUTPUT path/file
        # AB: if the full file name is given, use it as is, i.e. don't add any suffices
        # AB: if the file name base and extension are given separately, add specs-inspired suffices
        # AB: default - the file name base and extension are dealt with separately
        "output": {
            "path": ".",  # 'out'             # default
            "file": None,  # 'config_out.gro'  # default
            "base": "config_out",  # default => 'config_out_<suffices>.gro'
            "ext": ".gro",  # default => 'config_out_<suffices>.gro'
            "isbase": True,  # default (auxilary)
        },
        # MOLECULE(s) to pick up from the input and use for creating the shape
        "molecule": {
            "resnm": "ANY",  # default (auxilary) {'ANY', 'ALL'}
            "names": [],  # names of molecules / species to pick up
            "mint": [],  # indices of interior atoms (one per molecule)
            "mext": [],  # indices of exterior atoms (one per molecule)
            "fracs": [],  # None,  # fractions of molecular species in the shape
            "molids": [],  # indices of molecules / species to pick up
            "molid": 1,  # index of the first input molecule to pick up (deprecated?)
            "npick": 1,  # how many molecules to pick up (deprecated?)
            #'smiles' : []  # AB: consider adding SMILES directly in YAML input
        },
        # SHAPE specs
        "shape": {
            "type": "ring",  # default (see _shapes above)
            "radius": 0.25,  # internal radius of the shape / nm
            "lring": 0,  # number of molecules in the largest (equatorial) ring
            "turns": 0,  # number of turns (rings) in ball and rod shapes
            "nmols": 0,  # number of molecules in (inner) ball shape
            "layers": [
                1,
                1,
                1,
            ],  # number of layers in vesicle and scaling factors for dmin and layers' radii {[4, 1.15, 0.975]}
            "nstep": 0,
            "fill": "rings0",  # type of molecules' placement on the surface ['rings','area','fibo','mesh']
            "origin": "cog",  # the origin is either COG, COM or COB (center of bounding box)
            "offset": [],  # the origin is either COG, COM or COB (center of bounding box)
        },
        # PITCH ANGLES for molecules or other subunits within the shape
        "angle": {"alpha": 0.0, "theta": 0.0},
        # MEMBRANE parameters
        "membrane": {"nside": 10, "zsep": 0},
        # AUXILARY parameters
        "other": {
            "minDist": 0.5,  # default min distance between bone atoms / nm
            "slvBuff": 1.0,  # default solvation buffer around the shape / nm
            "nlatt": 0,
            "nlatx": 0,
            "nlaty": 0,
            "nlatz": 0,
            "ldpd": 0.1,  # DPD length unit / nm (defaults to 0.1 to assume angstroms in use)
        },
        # FLAGS
        "flags": {
            "fxz": False,
            "rev": False,
            "pin": False,
            "wav": False,
            "alignz": False,
            "smiles": False,
            "inpbox": False,
            "random": False,  # True
        },
        #'density': {'names' : []}  # default {'ANY', 'ALL'}
        "density": {"names": "NONE"},  # default {'ANY', 'ALL'}
    }
    return _options


class TestOptionsSerDes:
    def test_serialize(self, input_params_options: Dict[str, Any]):
        # default dict of inputs from shapes.basics.input:175-247

        serialize_output: Dict[str, Any] = OptionsSerDes.serialize(
            ShapeOptions(), InputOptions(), OutputOptions(), MoleculeOptions()
        )

        # the requirements for lring and nmols were changed, so we're updating
        input_params_options["shape"]["lring"] = 3
        # Since densitynames is used as a list everywere, desided to change that
        input_params_options["density"]["names"] = ["NONE"]
        # Ammended the logic for these options according to their validations
        input_params_options["molecule"]["names"] = [
            input_params_options["molecule"]["resnm"]
        ]
        input_params_options["molecule"]["molids"] = [
            input_params_options["molecule"]["molid"]
        ]

        assert input_params_options == serialize_output

    def test_deserialize(self, input_params_options: Dict[str, Any]):
        # default dict of inputs from shapes.basics.input:175-247
        # Ammended the logic for these options according to their validations
        input_params_options["molecule"]["names"] = [
            input_params_options["molecule"]["resnm"]
        ]
        input_params_options["molecule"]["molids"] = [
            input_params_options["molecule"]["molid"]
        ]

        default_shape_options = ShapeOptions()
        default_i_options = InputOptions()
        default_o_options = OutputOptions()
        default_mol_options = MoleculeOptions()

        deserialize_output = OptionsSerDes.deserialize(input_params_options)

        assert vars(default_shape_options) == vars(deserialize_output.shape)
        assert vars(default_i_options) == vars(deserialize_output.input)
        assert vars(default_o_options) == vars(deserialize_output.output)
        assert vars(default_mol_options) == vars(deserialize_output.molecule)


@pytest.fixture
def output_options() -> OutputOptions:
    return OutputOptions()


class TestOutputOptions:
    def test_default_full_path(self, output_options: OutputOptions):
        assert output_options.full_path == os.path.sep.join(
            [".", "config_out.gro"]
        )

    def test_ext_from_file(self, output_options: OutputOptions):
        output_options.file = "nondefaultfile.pdb"
        assert output_options.ext == ".pdb"

    def test_ext_from_file_overridden(self, output_options: OutputOptions):
        output_options.ext = ".xyz"
        output_options.file = "nondefaultfile.pdb"
        assert output_options.ext == ".pdb"

    def test_ext_from_ext(self, output_options: OutputOptions):
        output_options.ext = ".pdb"
        assert output_options.ext == ".pdb"

    def test_ext_from_ext_overridden(self, output_options: OutputOptions):
        output_options.file = "nondefaultfile.xyz"
        output_options.ext = ".pdb"
        assert output_options.ext == ".pdb"

    def test_base_from_file(self, output_options: OutputOptions):
        output_options.file = "nondefaultfile.pdb"
        assert output_options.base == "nondefaultfile"

    def test_base_from_file_overridden(self, output_options: OutputOptions):
        output_options.base = "nondefaultfile"
        output_options.file = "othername.pdb"
        assert output_options.base == "othername"

    def test_base_from_base(self, output_options: OutputOptions):
        output_options.base = "nondefaultfile"
        assert output_options.base == "nondefaultfile"

    def test_base_from_base_overridden(self, output_options: OutputOptions):
        output_options.file = "nondefaultfile.pdb"
        output_options.base = "othername"
        assert output_options.base == "othername"

    def test_file_from_file(self, output_options: OutputOptions):
        output_options.file = "nondefaultfile.pdb"
        assert output_options.file == "nondefaultfile.pdb"

    def test_file_from_file_overridden(self, output_options: OutputOptions):
        output_options.base = "nondefaultfile"
        output_options.file = "othername.pdb"
        assert output_options.file == "othername.pdb"

    def test_file_from_base(self, output_options: OutputOptions):
        output_options.base = "nondefaultfile"
        assert output_options.file == "nondefaultfile.gro"

    def test_file_from_base_overridden(self, output_options: OutputOptions):
        output_options.file = "nondefaultfile.pdb"
        output_options.base = "othername"
        assert output_options.file == "othername.pdb"

    @pytest.mark.parametrize(
        "allowed_ext",
        OUTPUT_EXTENTIONS,
    )
    def test_supported_ext(
        self, output_options: OutputOptions, allowed_ext: str
    ):
        output_options.ext = allowed_ext
        if allowed_ext == SDLP or allowed_ext == SDLM:
            expected_ext = ""
        else:
            expected_ext = allowed_ext
        assert output_options.ext == expected_ext

    def test_unsupported_ext(self, output_options: OutputOptions):
        with pytest.raises(ValueError):
            output_options.ext = ".unsupported"

    def test_file_rejects_unsupported_ext(self, output_options: OutputOptions):
        with pytest.raises(ValueError):
            output_options.file = "nondefaultfile.unsupported"

    def test_file_rejects_missing_ext(self, output_options: OutputOptions):
        with pytest.raises(ValueError):
            output_options.file = "nondefaultfile"


if __name__ == "__main__":
    pytest.main()
