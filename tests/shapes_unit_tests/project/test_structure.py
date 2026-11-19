from pathlib import Path
from typing import Any

import pytest

from shapes.basics.options import Options, ShapeType
from shapes.project.files import AppFileManager
from shapes.project.layers import Lamella, Lamellae, Layers
from shapes.project.species import Component, Components
from shapes.project.structure import (
    BallStructure,
    BilayerStructure,
    DiscreteStructure,
    LatticeStructure,
    MonolayerStructure,
    RingStructure,
    RodStructure,
    Structure,
    VesicleStructure,
)

SDS_GRO = Path(__file__).parents[3] / "assets" / "components" / "surfactants" / "SDS" / "SDS.gro"


def _boned_component(tmp_path: Path) -> Component:
    """A component 3.0 nm long, first atom to last, whose bone, atom 1 to atom 0, is 2.3 nm."""
    structure = tmp_path / "BONED.gro"
    structure.write_text(
        "one BONED molecule\n"
        "    3\n"
        "    1BONED   N1    1   0.000   0.000   0.000\n"
        "    1BONED   C1    2   2.300   0.000   0.000\n"
        "    1BONED   C2    3   3.000   0.000   0.000\n"
        "   1.00000   1.00000   1.00000\n"
    )
    return Component(name="BONED", paths=[structure], mint=1, mext=0)


class _PlainStructure(Structure):
    """A Structure with no components and nothing to generate, standing in for the abstract base."""

    @property
    def components(self) -> Components:
        return Components()

    def recipe(self, output_path: Path) -> dict[str, Any]:
        return {}


class _PlainDiscreteStructure(DiscreteStructure):
    """A DiscreteStructure with no layers, standing in for the abstract base."""

    @property
    def fracs(self) -> list[list[float]]:
        return []


class TestRingStructure:
    def test_serialization_roundtrip(self):
        obj = RingStructure(name="TestRingStructure")
        ser = obj.to_dict()
        restored = RingStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/composition have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.alpha == obj.alpha
        assert restored.theta == obj.theta
        assert restored.dmin == obj.dmin
        assert restored.rmin == obj.rmin
        assert restored.fxz == obj.fxz
        assert restored.rev == obj.rev

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "RING"
        def_ring = RingStructure()

        def_ring._to_options()

        assert def_options.shape == def_ring._options.shape

    def test_full_to_options(self):
        def_options = Options()
        def_options.shape.stype = "RING"
        def_options.shape.dmin = 0.8
        def_options.shape.rmin = 1.1
        def_options.molecule.resnames = ["Test1", "Test2"]
        def_options.molecule.fracs = [[66, 32]]
        def_options.angle.alpha = 10.0
        def_options.angle.theta = 20.5
        def_options.flags.fxz = True
        def_options.flags.rev = True

        def_ring = RingStructure()
        def_ring.components.append(Component(name="Test1"))
        def_ring.components.append(Component(name="Test2"))
        def_ring.alpha = 10.0
        def_ring.theta = 20.5
        def_ring.dmin = 0.8
        def_ring.rmin = 1.1
        def_ring.fxz = True
        def_ring.rev = True
        def_ring.composition.set_mol_ratio("Test1", 66)
        def_ring.composition.set_mol_ratio("Test2", 32)

        def_ring._to_options()

        assert def_options.shape == def_ring._options.shape
        assert def_options.molecule.resnames == def_ring._options.molecule.resnames
        assert def_options.molecule.fracs == def_ring._options.molecule.fracs
        assert def_options.angle.alpha == def_ring._options.angle.alpha
        assert def_options.angle.theta == def_ring._options.angle.theta
        assert def_options.flags.fxz == def_ring._options.flags.fxz
        assert def_options.flags.rev == def_ring._options.flags.rev

    def test_to_options_sends_every_bone(self, tmp_path: Path):
        """A set mext of 0 is sent, and an unset bone goes as (last atom, first atom)."""
        unset = tmp_path / "UNSET.gro"
        unset.write_text(
            "one UNSET molecule\n"
            "    3\n"
            "    1UNSET   N1    1   0.000   0.000   0.000\n"
            "    1UNSET   C1    2   0.100   0.000   0.000\n"
            "    1UNSET   C2    3   0.200   0.000   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        ring = RingStructure()
        ring.components.append(_boned_component(tmp_path))
        ring.components.append(Component(name="UNSET", paths=[unset]))

        ring._to_options()

        assert ring._options.molecule.mint == [1, 2]
        assert ring._options.molecule.mext == [0, 0]

    def test_to_options_leaves_bones_to_the_generator_if_one_is_unknown(self, tmp_path: Path):
        ring = RingStructure()
        ring.components.append(_boned_component(tmp_path))
        ring.components.append(Component(name="NOFILE"))

        ring._to_options()

        assert ring._options.molecule.mint == []
        assert ring._options.molecule.mext == []

    def test_outer_radius_is_rmin_plus_the_longest_molecule(self, tmp_path: Path):
        ring = RingStructure(rmin=1.1)
        ring.components.append(_boned_component(tmp_path))

        assert ring.outer_radius == pytest.approx(4.1)

    def test_outer_radius_unknown_without_a_molecule_length(self):
        ring = RingStructure()
        ring.components.append(Component(name="UNBONED"))

        assert ring.outer_radius is None

class TestBallStructure:
    def test_serialization_roundtrip(self):
        obj = BallStructure(name="TestBallStructure")
        ser = obj.to_dict()
        restored = BallStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/layers have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.fill == obj.fill
        assert restored.fxz == obj.fxz
        assert restored.rev == obj.rev

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "BALL"
        def_options.shape.rmin = Layers.DEFAULT_RMIN
        def_ball = BallStructure()

        def_ball._to_options()

        assert def_options.shape == def_ball._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "BALL"
        # added layers copy the dmin of the layer before
        options.shape.dmin = [0.8, 0.8, 0.8]
        options.shape.rmin = 1.3
        options.shape.fill = "FIBO"
        options.shape.layers = 3
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66.0, 32.0], [1.0, 1.0], [0.0, 1.0]]
        options.flags.fxz = True
        options.flags.rev = True

        ball = BallStructure()
        ball.components.append(Component(name="Test1"))
        ball.components.append(Component(name="Test2"))
        ball.layers[0].dmin = 0.8
        ball.layers[0].rmin = 1.3
        ball.fxz = True
        ball.rev = True
        ball.fill = "FIBO"
        ball.layers[0].composition.set_mol_ratio("Test1", 66.0)
        ball.layers[0].composition.set_mol_ratio("Test2", 32.0)
        ball.layers.add(2)
        ball.layers[2].composition.set_presence("Test1", False)

        ball._to_options()

        assert options.shape == ball._options.shape
        assert options.molecule.resnames == ball._options.molecule.resnames
        assert options.molecule.fracs == ball._options.molecule.fracs
        assert options.flags.fxz == ball._options.flags.fxz
        assert options.flags.rev == ball._options.flags.rev

    def test_to_options_first_layer_without_dmin_raises(self):
        ball = BallStructure()
        ball.layers[0].dmin = None

        with pytest.raises(ValueError):
            ball._to_options()

    def test_to_options_some_later_layers_with_dmin_raises(self):
        ball = BallStructure()
        ball.layers.add(2)
        ball.layers[2].dmin = None

        with pytest.raises(ValueError):
            ball._to_options()

    def test_to_options_every_layer_with_dmin_sends_each(self):
        ball = BallStructure()
        ball.layers.add(1)
        ball.layers[1].dmin = 0.6

        ball._to_options()

        assert ball._options.shape.dmin_list == [0.5, 0.6]

    def test_to_options_rmin_under_1_6_dmin_raises(self):
        """A later layer under 1.6 times its dmin is refused; at 1.6 times it passes."""
        ball = BallStructure(name="SDSBall")
        ball.layers.add()
        ball.layers[1].dmin = 0.5
        ball.layers[1].rmin = 0.79

        with pytest.raises(
            ValueError, match=r"Layer 2 of SDSBall needs an rmin of at least 0\.80 nm"
        ):
            ball._to_options()

        ball.layers[1].rmin = 0.8
        ball._to_options()

    def test_to_options_layer_without_present_component_raises(self):
        ball = BallStructure(name="SDSBall")
        ball.components.append(Component(name="SDS"))
        ball.layers.add()
        ball.layers[1].composition.set_presence("SDS", False)

        with pytest.raises(ValueError, match="Layer 2 of SDSBall has no component marked"):
            ball._to_options()

    @staticmethod
    def _boned_ball(tmp_path: Path) -> BallStructure:
        """A ball of one component 3.0 nm long, with a 2.3 nm bone."""
        ball = BallStructure()
        ball.components.append(_boned_component(tmp_path))
        return ball

    def test_outer_radius_is_the_last_rmin_plus_its_thickness(self, tmp_path: Path):
        ball = self._boned_ball(tmp_path)
        ball.layers.add()
        ball.layers[1].dmin = 0.5
        ball.layers[1].rmin = 4.0

        assert ball.layers[1].thickness == pytest.approx(3.0)
        assert ball.outer_radius == pytest.approx(7.0)

    def test_outer_radius_unknown_while_the_last_rmin_is_scaled(self, tmp_path: Path):
        ball = self._boned_ball(tmp_path)
        ball.layers.add()
        ball.layers[1].rmin = None

        assert ball.outer_radius is None

    def test_outer_radius_unknown_without_a_molecule_length(self):
        ball = BallStructure()
        ball.components.append(Component(name="UNBONED"))

        assert ball.layers[0].thickness is None
        assert ball.outer_radius is None

class TestVesicleStructure:
    def test_serialization_roundtrip(self):
        obj = VesicleStructure(name="TestVesicleStructure")
        ser = obj.to_dict()
        restored = VesicleStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/lamellae have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.fill == obj.fill
        assert restored.fxz == obj.fxz
        assert restored.rev == obj.rev

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "VES"
        # both leaflets of the first lamella take the default dmin, set before the
        # layers so the layers setter counts them
        def_options.shape.dmin = [Lamellae.DEFAULT_DMIN] * 2
        # with no molecule, the default shell puts the outer leaflet half of it out
        def_options.shape.rmin = [
            Lamellae.DEFAULT_RMIN,
            Lamellae.DEFAULT_RMIN + Lamella.DEFAULT_SHELL_THICKNESS / 2,
        ]
        # a default vesicle has a single lamella, i.e. 2 (mono-)layers; this is
        # set explicitly as there is no validation cascade to derive it from stype
        def_options.shape.layers = 2
        def_ves = VesicleStructure()

        def_ves._to_options()

        assert def_options.shape == def_ves._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "VES"
        # the outer leaflets keep the default dmin; the added lamella copies both
        options.shape.dmin = [0.8, 0.5, 0.8, 0.5]
        # no molecule: each outer leaflet half the default shell out; the added lamella
        # at 1.3 + 2.4 + 0.5
        options.shape.rmin = [1.3, 1.3 + 1.2, 4.2, 4.2 + 1.2]
        options.shape.fill = "FIBO"
        options.shape.layers = 4
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66.0, 32.0], [1.0, 1.0], [0.0, 1.0], [1.0, 0.0]]
        options.flags.fxz = True
        options.flags.rev = True

        ves = VesicleStructure()
        ves.components.append(Component(name="Test1"))
        ves.components.append(Component(name="Test2"))
        ves.lamellae[0].inner_leaflet_dmin = 0.8
        ves.lamellae[0].rmin = 1.3
        ves.fxz = True
        ves.rev = True
        ves.fill = "FIBO"
        ves.lamellae[0].symmetric = False
        ves.lamellae[0].inner_leaflet_composition.set_mol_ratio("Test1", 66.0)
        ves.lamellae[0].inner_leaflet_composition.set_mol_ratio("Test2", 32.0)
        ves.lamellae.add(1)
        ves.lamellae[1].symmetric = False
        ves.lamellae[1].inner_leaflet_composition.set_presence("Test1", False)
        ves.lamellae[1].outer_leaflet_composition.set_presence("Test2", False)

        ves._to_options()

        assert options.shape == ves._options.shape
        assert options.molecule.resnames == ves._options.molecule.resnames
        assert options.molecule.fracs == ves._options.molecule.fracs
        assert options.flags.fxz == ves._options.flags.fxz
        # vesicle expects reversed components by default, so the rev flag in options
        # regarding any shape is opposite of rev flag specifically for Vesicle class
        assert options.flags.rev != ves._options.flags.rev

    def test_to_options_default_shell_places_the_outer_leaflet_halfway(self):
        ves = VesicleStructure()
        ves.lamellae[0].rmin = 2.0

        ves._to_options()

        assert ves._options.shape.rmin_list == pytest.approx([2.0, 3.2])

    def test_to_options_shell_with_molecule_length(self, tmp_path: Path):
        structure = tmp_path / "BONED.gro"
        structure.write_text(
            "one BONED molecule\n"
            "    2\n"
            "    1BONED   N1    1   0.000   0.000   0.000\n"
            "    1BONED   C1    2   2.300   0.000   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        ves = VesicleStructure()
        ves.components.append(Component(name="BONED", paths=[structure], mint=1, mext=0))
        ves.lamellae[0].rmin = 2.0
        ves.lamellae[0].shell_thickness = 4.3

        ves._to_options()

        assert ves._options.shape.rmin_list == pytest.approx([2.0, 4.0])

    def test_to_options_shell_without_molecule_length(self):
        ves = VesicleStructure()
        ves.components.append(Component(name="UNBONED"))
        ves.lamellae[0].rmin = 2.0
        ves.lamellae[0].shell_thickness = 4.3

        ves._to_options()

        assert ves._options.shape.rmin_list == pytest.approx([2.0, 4.15])

    def test_to_options_rmin_scales_when_later_lamellae_unset(self):
        ves = VesicleStructure()
        ves.lamellae.add(1)
        ves.lamellae[0].rmin = 2.0
        ves.lamellae[1].rmin = None

        ves._to_options()

        assert ves._options.shape.rmin_list == [2.0]

    def test_outer_radius_is_the_last_rmin_plus_its_shell(self):
        ves = VesicleStructure()
        ves.lamellae.add(1)
        ves.lamellae[0].shell_thickness = 4.3
        ves.lamellae[1].rmin = 8.0
        ves.lamellae[1].shell_thickness = 4.3

        assert ves.outer_radius == pytest.approx(12.3)

    def test_outer_radius_with_the_default_shell(self):
        assert VesicleStructure().outer_radius == pytest.approx(3.6)

    @staticmethod
    def _boned_vesicle(tmp_path: Path) -> VesicleStructure:
        """A vesicle made over a component 3.0 nm long: its shell is 3.0 + 0.5 + 3.0."""
        components = Components()
        components.append(_boned_component(tmp_path))
        return VesicleStructure(components=components)

    def test_outer_radius_with_a_worked_out_shell(self, tmp_path: Path):
        assert self._boned_vesicle(tmp_path).outer_radius == pytest.approx(1.2 + 6.5)

    def test_to_options_worked_out_shell_places_the_outer_leaflet(self, tmp_path: Path):
        """Outer leaflet rmin: rmin + shell - outer molecule, i.e. 2.0 + 3.0 + 0.5."""
        ves = self._boned_vesicle(tmp_path)
        ves.lamellae[0].rmin = 2.0

        ves._to_options()

        assert ves._options.shape.rmin_list == pytest.approx([2.0, 5.5])

    def test_to_options_added_lamellae_all_placed(self, tmp_path: Path):
        """The second lamella at 4.7 + 2.3 + 0.7 + 0.7 + 0.5: the outer leaflet rmin, the
        bone, the overhang out of it and back in, the outer dmin; each outer leaflet 3.5
        past its rmin."""
        ves = self._boned_vesicle(tmp_path)
        ves.lamellae.add(1)

        ves._to_options()

        assert ves._options.shape.rmin_list == pytest.approx([1.2, 4.7, 8.9, 12.4])

    def test_to_options_outer_leaflet_under_1_6_dmin_raises(self, tmp_path: Path):
        """Made with no molecule, the 2.4 shell puts the outer leaflet of the 3.0 nm one
        added later at 0.6 nm."""
        ves = VesicleStructure(name="SDSVes")
        ves.components.append(_boned_component(tmp_path))

        with pytest.raises(
            ValueError,
            match=r"The outer leaflet of lamella 1 of SDSVes needs an rmin of at least 0\.80",
        ):
            ves._to_options()

    def test_to_options_outer_leaflet_inside_rmin_passes(self, tmp_path: Path):
        """At 1.6, the outer leaflet starts inside rmin 2.0: the leaflets overlap."""
        ves = VesicleStructure()
        ves.components.append(_boned_component(tmp_path))
        ves.lamellae[0].rmin = 2.0

        ves._to_options()

        assert ves._options.shape.rmin_list == pytest.approx([2.0, 1.4])

    def test_to_options_inner_leaflet_under_1_6_dmin_raises(self):
        ves = VesicleStructure(name="SDSVes")
        ves.lamellae[0].rmin = 0.25

        with pytest.raises(
            ValueError,
            match=r"The inner leaflet of lamella 1 of SDSVes needs an rmin of at least 0\.80",
        ):
            ves._to_options()

    def test_to_options_leaflet_without_present_component_raises(self):
        ves = VesicleStructure(name="SDSVes")
        ves.components.append(Component(name="SDS"))
        ves.lamellae[0].symmetric = False
        ves.lamellae[0].outer_leaflet_composition.set_presence("SDS", False)

        with pytest.raises(
            ValueError, match="The outer leaflet of lamella 1 of SDSVes has no component"
        ):
            ves._to_options()

    def test_to_options_rmin_on_some_later_lamellae_raises(self):
        ves = VesicleStructure()
        ves.lamellae.add(2)
        ves.lamellae[1].rmin = None

        with pytest.raises(ValueError, match="or on the first one only"):
            ves._to_options()

    def test_fracs_symmetric_then_asymmetric(self):
        ves = VesicleStructure()
        ves.components.append(Component(name="Test1"))
        ves.components.append(Component(name="Test2"))
        ves.lamellae[0].inner_leaflet_composition.set_mol_ratio("Test1", 3.0)
        ves.lamellae.add(1)
        ves.lamellae[1].symmetric = False
        ves.lamellae[1].outer_leaflet_composition.set_mol_ratio("Test2", 7.0)

        assert ves.fracs == [[3.0, 1.0], [3.0, 1.0], [1.0, 1.0], [1.0, 7.0]]

class TestRodStructure:
    def test_serialization_roundtrip(self):
        obj = RodStructure(name="TestRodStructure")
        ser = obj.to_dict()
        restored = RodStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/composition have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.dmin == obj.dmin
        assert restored.rmin == obj.rmin
        assert restored.turns == obj.turns
        assert restored.fxz == obj.fxz
        assert restored.rev == obj.rev

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "ROD"
        def_options.shape.rmin = 1.2  # the rod's own default, 15 molecules per ring
        def_options.shape.turns = 1  # the rod's own default, the generator's least
        def_rod = RodStructure()

        def_rod._to_options()

        assert def_options.shape == def_rod._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "ROD"
        options.shape.dmin = 0.8
        options.shape.rmin = 1.1
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66, 32]]
        options.shape.turns = 20
        options.flags.fxz = True
        options.flags.rev = True

        rod = RodStructure()
        rod.components.append(Component(name="Test1"))
        rod.components.append(Component(name="Test2"))
        rod.dmin = 0.8
        rod.rmin = 1.1
        rod.fxz = True
        rod.rev = True
        rod.composition.set_mol_ratio("Test1", 66)
        rod.composition.set_mol_ratio("Test2", 32)
        rod.turns = 20

        rod._to_options()

        assert options.shape == rod._options.shape
        assert options.molecule.resnames == rod._options.molecule.resnames
        assert options.molecule.fracs == rod._options.molecule.fracs
        assert options.flags.fxz == rod._options.flags.fxz
        assert options.flags.rev == rod._options.flags.rev

    def test_outer_radius_and_length_from_turns_and_molecule(self, tmp_path: Path):
        rod = RodStructure(turns=3, dmin=0.5, rmin=1.2)
        rod.components.append(_boned_component(tmp_path))

        assert rod.outer_radius == pytest.approx(4.2)
        assert rod.length == pytest.approx(2 * 0.5 + 2 * 4.2)

    def test_length_without_turns_is_one_ring_and_its_caps(self, tmp_path: Path):
        rod = RodStructure(turns=0, rmin=1.2)
        rod.components.append(_boned_component(tmp_path))

        assert rod.length == pytest.approx(8.4)

    def test_outer_radius_and_length_unknown_without_a_molecule_length(self):
        rod = RodStructure()
        rod.components.append(Component(name="UNBONED"))

        assert rod.outer_radius is None
        assert rod.length is None

class TestMonolayerStructure:
    def test_serialization_roundtrip(self):
        obj = MonolayerStructure(name="TestMonolayerStructure")
        ser = obj.to_dict()
        restored = MonolayerStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/composition have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.dmin == obj.dmin
        assert restored.nside == obj.nside
        assert restored.zsep == obj.zsep

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "MONOLAYER"
        def_monolayer = MonolayerStructure()

        def_monolayer._to_options()

        assert def_options.shape == def_monolayer._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "MONOLAYER"
        options.shape.dmin = 0.8
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66, 32]]
        options.membrane.nside = 3
        options.membrane.zsep = 2.3

        monolayer = MonolayerStructure()
        monolayer.components.append(Component(name="Test1"))
        monolayer.components.append(Component(name="Test2"))
        monolayer.dmin = 0.8
        monolayer.composition.set_mol_ratio("Test1", 66)
        monolayer.composition.set_mol_ratio("Test2", 32)
        monolayer.nside = 3
        monolayer.zsep = 2.3

        monolayer._to_options()

        assert options.shape == monolayer._options.shape
        assert options.molecule.resnames == monolayer._options.molecule.resnames
        assert options.molecule.fracs == monolayer._options.molecule.fracs
        assert options.membrane.nside == monolayer._options.membrane.nside
        assert options.membrane.zsep == monolayer._options.membrane.zsep

    def test_width_and_thickness(self, tmp_path: Path):
        monolayer = MonolayerStructure(dmin=0.8, nside=3)
        monolayer.components.append(_boned_component(tmp_path))

        assert monolayer.width == pytest.approx(2.4)
        # dmin between the two monolayers' mext atoms, and a 2.3 nm bone out on each side
        assert monolayer.thickness == pytest.approx(0.8 + 2 * 2.3)

    def test_thickness_with_zsep_is_zsep_and_two_bones(self, tmp_path: Path):
        monolayer = MonolayerStructure(dmin=0.8, zsep=2.0)
        monolayer.components.append(_boned_component(tmp_path))

        assert monolayer.thickness == pytest.approx(2.0 + 2 * 2.3)

    def test_thickness_unknown_without_a_bone_length(self):
        monolayer = MonolayerStructure()
        monolayer.components.append(Component(name="UNBONED"))

        assert monolayer.thickness is None


class TestBilayerStructure:
    def test_serialization_roundtrip(self):
        obj = BilayerStructure(name="TestBilayerStructure")
        ser = obj.to_dict()
        restored = BilayerStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/composition have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.dmin == obj.dmin
        assert restored.nside == obj.nside
        assert restored.zsep == obj.zsep

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "BILAYER"
        def_bilayer = BilayerStructure()

        def_bilayer._to_options()

        assert def_options.shape == def_bilayer._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "BILAYER"
        options.shape.dmin = 0.8
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66, 32]]
        options.membrane.nside = 3
        options.membrane.zsep = 2.3

        bilayer = BilayerStructure()
        bilayer.components.append(Component(name="Test1"))
        bilayer.components.append(Component(name="Test2"))
        bilayer.dmin = 0.8
        bilayer.composition.set_mol_ratio("Test1", 66)
        bilayer.composition.set_mol_ratio("Test2", 32)
        bilayer.nside = 3
        bilayer.zsep = 2.3

        bilayer._to_options()

        assert options.shape == bilayer._options.shape
        assert options.molecule.resnames == bilayer._options.molecule.resnames
        assert options.molecule.fracs == bilayer._options.molecule.fracs
        assert options.membrane.nside == bilayer._options.membrane.nside
        assert options.membrane.zsep == bilayer._options.membrane.zsep

    def test_width_is_nside_sites_dmin_apart(self):
        assert BilayerStructure(dmin=0.8, nside=3).width == pytest.approx(2.4)

    def test_thickness_with_zsep_adds_the_heads_past_mext(self, tmp_path: Path):
        bilayer = BilayerStructure(zsep=6.0)
        bilayer.components.append(_boned_component(tmp_path))

        # The 3.0 nm molecule reaches 0.7 nm past its 2.3 nm bone, on each side
        assert bilayer.thickness == pytest.approx(6.0 + 2 * 0.7)

    def test_thickness_with_a_short_zsep_is_a_tail_past_the_other_side(self, tmp_path: Path):
        bilayer = BilayerStructure(zsep=1.0)
        bilayer.components.append(_boned_component(tmp_path))

        assert bilayer.thickness == pytest.approx(2 * 2.3 - 1.0)

    def test_thickness_unknown_with_zsep_but_no_molecule(self):
        bilayer = BilayerStructure(zsep=4.0)
        bilayer.components.append(Component(name="UNBONED"))

        assert bilayer.thickness is None

    def test_thickness_without_zsep_is_dmin_and_two_molecules(self, tmp_path: Path):
        bilayer = BilayerStructure(dmin=0.5)
        bilayer.components.append(_boned_component(tmp_path))

        assert bilayer.thickness == pytest.approx(0.5 + 2 * 3.0)

    def test_thickness_unknown_without_zsep_or_a_molecule_length(self):
        bilayer = BilayerStructure()
        bilayer.components.append(Component(name="UNBONED"))

        assert bilayer.thickness is None

class TestLatticeStructure:
    def test_serialization_roundtrip(self):
        obj = LatticeStructure(name="TestLatticeStructure")
        ser = obj.to_dict()
        restored = LatticeStructure.from_dict(ser)

        # Non-BaseItem attrs only; motif has its own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.lattice_type == obj.lattice_type
        assert restored.alpha == obj.alpha
        assert restored.theta == obj.theta
        assert restored.nlatx == obj.nlatx
        assert restored.nlaty == obj.nlaty
        assert restored.nlatz == obj.nlatz
        assert restored.sbuff == obj.sbuff

    def test_components_are_the_motifs(self):
        """The lattice's components are its motif's collection, so an append lands there."""
        motif = BallStructure(name="TestBall")
        lattice = LatticeStructure(name="TestLattice", motif=motif)

        lattice.components.append(Component(name="SDS"))

        assert lattice.components is motif.components
        assert motif.components.names == ("SDS",)

    def test_lattice_type_takes_name_in_any_case(self):
        """A lattice type given by name, lower case included, is stored as its ShapeType."""
        lattice = LatticeStructure(name="TestLattice")

        lattice.lattice_type = "lhcp"

        assert lattice.lattice_type == ShapeType.LHCP

    def test_lattice_type_refuses_non_lattice_shape(self):
        """A ShapeType that is not a lattice, such as a ring, raises ValueError."""
        lattice = LatticeStructure(name="TestLattice")

        with pytest.raises(ValueError):
            lattice.lattice_type = ShapeType.RING

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "LCUB"
        def_lat = LatticeStructure()

        def_lat._to_options()

        assert def_options.shape == def_lat._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "LCUB"
        options.angle.alpha = 10.0
        options.angle.theta = 20.5
        options.lattice.nlatt = [2,3,5]
        options.base.sbuff = 2.1

        lat = LatticeStructure()
        lat.alpha = 10.0
        lat.theta = 20.5
        lat.nlatx = 2
        lat.nlaty = 3
        lat.nlatz = 5
        lat.sbuff = 2.1

        lat._to_options()

        assert options.shape == lat._options.shape
        assert options.angle.alpha == lat._options.angle.alpha
        assert options.angle.theta == lat._options.angle.theta
        assert options.lattice.nlatt == lat._options.lattice.nlatt
        assert options.base.sbuff == lat._options.base.sbuff


class TestStructure:
    def test_serialization_roundtrip(self):
        obj = _PlainStructure(name="TestStructure")
        ser = obj.to_dict()
        restored = _PlainStructure.from_dict(ser)

        # Non-BaseItem attrs only.
        assert restored.name == obj.name
        assert restored.paths == obj.paths


class TestDiscreteStructure:
    def test_serialization_roundtrip(self):
        obj = _PlainDiscreteStructure(name="TestDiscreteStructure")
        obj.components.append(Component(name="Test1"))
        obj.components.append(Component(name="Test2"))
        ser = obj.to_dict()
        restored = _PlainDiscreteStructure.from_dict(ser)

        # Non-BaseItem attrs, and component names only, as components is read-only and
        # serialized through _attr_param_map; Components has its own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.components.names == obj.components.names


class TestDiscreteStructureRecipe:
    """Tests for DiscreteStructure.recipe.

    RingStructure is the concrete subclass, BallStructure where layers matter; only the
    plain values are checked, nothing is generated.
    """

    def test_recipe_reads_component_files_and_names_the_output(self, tmp_path: Path):
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))

        recipe = ring.recipe(tmp_path / "out.gro")

        assert recipe["inputs"] == [(SDS_GRO.resolve(), ("SDS",))]
        assert recipe["options"].output.full_path == str(tmp_path / "out.gro")
        assert not recipe["options"].output.must_add_suffixes

    def test_component_without_structure_file_refused(self, tmp_path: Path):
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="NoFile"))

        with pytest.raises(ValueError, match="NoFile of SDSRing holds no structure file"):
            ring.recipe(tmp_path / "out.gro")

    def test_component_absent_from_every_layer_refused(self, tmp_path: Path):
        """CTA, unticked in both layers, is refused before its missing file is asked for."""
        ball = BallStructure(name="SDSBall")
        ball.components.append(Component(name="SDS", paths=[SDS_GRO]))
        ball.components.append(Component(name="CTA"))
        ball.layers.add()
        ball.layers[0].composition.set_presence("CTA", False)
        ball.layers[1].composition.set_presence("CTA", False)

        with pytest.raises(ValueError, match="Components unused by SDSBall: CTA"):
            ball.recipe(tmp_path / "out.gro")

    def test_ring_without_present_component_refused(self, tmp_path: Path):
        """No equal shares for an empty composition: every component is unused."""
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        ring.composition.set_presence("SDS", False)

        with pytest.raises(ValueError, match="Components unused by SDSRing: SDS"):
            ring.recipe(tmp_path / "out.gro")


class TestStructureGenerate:
    """Tests for Structure.generate."""

    @staticmethod
    def _gro_lines(gro: Path) -> list[str]:
        """The lines of a .gro file."""
        return gro.read_text(encoding="utf-8").splitlines()

    def test_returns_the_molecules_written_and_the_box_volume(self, tmp_path: Path):
        """An SDS ring's count matches the atoms written, its volume the box line."""
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        output = tmp_path / "ring.gro"

        molecules, volume = Structure.generate(**ring.recipe(output))

        written = self._gro_lines(output)
        a, b, c = (float(value) for value in written[-1].split()[:3])
        sds_atoms = int(self._gro_lines(SDS_GRO)[1])
        assert [name for name, _ in molecules] == ["SDS"]
        assert molecules[0][1] * sds_atoms == int(written[1])
        assert volume == pytest.approx(a * b * c, rel=1e-4)

    def test_thin_rod_is_generated(self, tmp_path: Path):
        """A rod of fewer than 10 molecules per ring is generated, its caps reset to 10's.

        rmin 0.25 nm fits 3 SDS per ring; the generator's fallback for so few once
        read an attribute a rod never had.
        """
        rod = RodStructure(name="SDSRod", rmin=0.25)
        rod.components.append(Component(name="SDS", paths=[SDS_GRO]))
        output = tmp_path / "rod.gro"

        molecules, _ = Structure.generate(**rod.recipe(output))

        sds_atoms = int(self._gro_lines(SDS_GRO)[1])
        assert molecules[0][1] > 0
        assert molecules[0][1] * sds_atoms == int(self._gro_lines(output)[1])


@pytest.mark.usefixtures("fresh_file_manager")
class TestDiscreteStructureAssemble:
    """Tests for Structure.assemble on a discrete structure.

    RingStructure is the concrete subclass, built from the single SDS molecule shipped
    in assets, the way the bench builds its SDS rings.
    """

    def test_assemble_holds_the_output_file(self):
        """The structure holds <name>.gro and the job's log in its working directory.

        The generator writes into a scratch directory there, which is removed once the
        file is taken in, so nothing but the structure's files is left.
        """
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))

        ring.assemble()

        working_dir = AppFileManager().locate_asset_dir(ring)
        assert set(ring.paths) == {working_dir / "SDSRing.gro", working_dir / "assembly.log"}
        assert sorted(path.name for path in working_dir.iterdir()) == [
            "SDSRing.gro",
            "assembly.log",
        ]

    def test_second_assemble_replaces_the_file_in_place(self):
        """Assembling again writes over the same paths and keeps holding the same files.

        The path stays what a saved record names, so a saved project finds the newer
        file without being saved again.
        """
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        ring.assemble()
        first_paths = ring.paths
        gro = next(path for path in first_paths if path.suffix == ".gro")
        first_content = gro.read_text()
        ring.rmin = ring.rmin + 0.5

        ring.assemble()

        # The same files in the same places: the replaced .gro kept its place
        assert ring.paths == first_paths
        assert gro.read_text() != first_content

    def test_assemble_after_rename_drops_the_old_name_file(self):
        """A file held under the structure's earlier name is stale once the new one is in.

        No saved record names it in Temp, so it leaves the disk as well as the structure.
        """
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        ring.assemble()
        ring.name = "RenamedRing"

        ring.assemble()

        working_dir = AppFileManager().locate_asset_dir(ring)
        assert set(ring.paths) == {working_dir / "RenamedRing.gro", working_dir / "assembly.log"}
        assert sorted(path.name for path in working_dir.iterdir()) == [
            "RenamedRing.gro",
            "assembly.log",
        ]


@pytest.mark.usefixtures("fresh_file_manager")
class TestLatticeStructureAssemble:
    """Tests for Structure.assemble on a lattice.

    The motif is an SDS ring, generated in the same run as the lattice.
    """

    def test_lattice_holds_its_file_and_its_motif_none(self):
        """A lattice of a motif never assembled holds its file; the motif holds none.

        The motif is generated first in the lattice's scratch directory, as an
        intermediate that goes with the scratch.
        """
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        lattice = LatticeStructure(name="SDSLattice", motif=ring)

        lattice.assemble()

        working_dir = AppFileManager().locate_asset_dir(lattice)
        assert set(lattice.paths) == {working_dir / "SDSLattice.gro", working_dir / "assembly.log"}
        assert ring.paths == ()
