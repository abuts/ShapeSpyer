from shapes.basics.options import Options
from shapes.project.core import Component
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


class TestRingStructure:
    def test_serialization_roundtrip(self):
        obj = RingStructure()
        ser = obj.to_dict()
        restored = RingStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/fractions have their own roundtrip tests.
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
        def_ring.fractions["Test1"] = 66
        def_ring.fractions["Test2"] = 32

        def_ring._to_options()

        assert def_options.shape == def_ring._options.shape
        assert def_options.molecule.resnames == def_ring._options.molecule.resnames
        assert def_options.molecule.fracs == def_ring._options.molecule.fracs
        assert def_options.angle.alpha == def_ring._options.angle.alpha
        assert def_options.angle.theta == def_ring._options.angle.theta
        assert def_options.flags.fxz == def_ring._options.flags.fxz
        assert def_options.flags.rev == def_ring._options.flags.rev

class TestBallStructure:
    def test_serialization_roundtrip(self):
        obj = BallStructure()
        ser = obj.to_dict()
        restored = BallStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/layers have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.dmin == obj.dmin
        assert restored.rmin == obj.rmin
        assert restored.fill == obj.fill
        assert restored.fxz == obj.fxz
        assert restored.rev == obj.rev

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "BALL"
        def_ball = BallStructure()

        def_ball._to_options()

        assert def_options.shape == def_ball._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "BALL"
        options.shape.dmin = 0.8
        options.shape.rmin = 1.1
        options.shape.fill = "FIBO"
        options.shape.layers = 3
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66.0, 32.0], [100.0, 100.0], [0.0, 100.0]]
        options.flags.fxz = True
        options.flags.rev = True

        ball = BallStructure()
        ball.components.append(Component(name="Test1"))
        ball.components.append(Component(name="Test2"))
        ball.dmin = 0.8
        ball.rmin = 1.1
        ball.fxz = True
        ball.rev = True
        ball.fill = "FIBO"
        ball.layers[0].fractions["Test1"] = 66.0
        ball.layers[0].fractions["Test2"] = 32.0
        ball.layers.add(2, empty=True)
        ball.layers[1].add_component(ball.components["Test1"])
        ball.layers[1].add_component(ball.components["Test2"])
        ball.layers[2].add_component(ball.components["Test2"])

        ball._to_options()

        assert options.shape == ball._options.shape
        assert options.molecule.resnames == ball._options.molecule.resnames
        assert options.molecule.fracs == ball._options.molecule.fracs
        assert options.flags.fxz == ball._options.flags.fxz
        assert options.flags.rev == ball._options.flags.rev

class TestVesicleStructure:
    def test_serialization_roundtrip(self):
        obj = VesicleStructure()
        ser = obj.to_dict()
        restored = VesicleStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/lamellae have their own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.dmin == obj.dmin
        assert restored.rmin == obj.rmin
        assert restored.fill == obj.fill
        assert restored.fxz == obj.fxz
        assert restored.rev == obj.rev

    def test_default_to_options(self):
        def_options = Options()
        def_options.shape.stype = "VES"
        # a default vesicle has a single lamella, i.e. 2 (mono-)layers; this is
        # set explicitly as there is no validation cascade to derive it from stype
        def_options.shape.layers = 2
        def_ves = VesicleStructure()

        def_ves._to_options()

        assert def_options.shape == def_ves._options.shape

    def test_full_to_options(self):
        options = Options()
        options.shape.stype = "VES"
        options.shape.dmin = 0.8
        options.shape.rmin = 1.1
        options.shape.fill = "FIBO"
        options.shape.layers = 4
        options.molecule.resnames = ["Test1", "Test2"]
        options.molecule.fracs = [[66.0, 32.0], [100.0, 100.0], 
                                      [0.0, 100.0], [100.0, 0.0]]
        options.flags.fxz = True
        options.flags.rev = True

        ves = VesicleStructure()
        ves.components.append(Component(name="Test1"))
        ves.components.append(Component(name="Test2"))
        ves.dmin = 0.8
        ves.rmin = 1.1
        ves.fxz = True
        ves.rev = True
        ves.fill = "FIBO"
        ves.lamellae[0].symmetric = False
        ves.lamellae[0].inner_leaflet.fractions["Test1"] = 66.0
        ves.lamellae[0].inner_leaflet.fractions["Test2"] = 32.0
        ves.lamellae.add(1, empty=True)
        ves.lamellae[1].symmetric = False
        ves.lamellae[1].outer_leaflet.add_component(ves.components["Test1"])
        ves.lamellae[1].inner_leaflet.add_component(ves.components["Test2"])

        ves._to_options()

        assert options.shape == ves._options.shape
        assert options.molecule.resnames == ves._options.molecule.resnames
        assert options.molecule.fracs == ves._options.molecule.fracs
        assert options.flags.fxz == ves._options.flags.fxz
        # vesicle expects reversed components by default, so the rev flag in options
        # regarding any shape is opposite of rev flag specifically for Vesicle class
        assert options.flags.rev != ves._options.flags.rev

class TestRodStructure:
    def test_serialization_roundtrip(self):
        obj = RodStructure()
        ser = obj.to_dict()
        restored = RodStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/fractions have their own roundtrip tests.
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
        rod.fractions["Test1"] = 66
        rod.fractions["Test2"] = 32
        rod.turns = 20

        rod._to_options()

        assert options.shape == rod._options.shape
        assert options.molecule.resnames == rod._options.molecule.resnames
        assert options.molecule.fracs == rod._options.molecule.fracs
        assert options.flags.fxz == rod._options.flags.fxz
        assert options.flags.rev == rod._options.flags.rev

class TestMonolayerStructure:
    def test_serialization_roundtrip(self):
        obj = MonolayerStructure()
        ser = obj.to_dict()
        restored = MonolayerStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/fractions have their own roundtrip tests.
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
        monolayer.fractions["Test1"] = 66
        monolayer.fractions["Test2"] = 32
        monolayer.nside = 3
        monolayer.zsep = 2.3

        monolayer._to_options()

        assert options.shape == monolayer._options.shape
        assert options.molecule.resnames == monolayer._options.molecule.resnames
        assert options.molecule.fracs == monolayer._options.molecule.fracs
        assert options.membrane.nside == monolayer._options.membrane.nside
        assert options.membrane.zsep == monolayer._options.membrane.zsep


class TestBilayerStructure:
    def test_serialization_roundtrip(self):
        obj = BilayerStructure()
        ser = obj.to_dict()
        restored = BilayerStructure.from_dict(ser)

        # Non-BaseItem attrs only; components/fractions have their own roundtrip tests.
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
        bilayer.fractions["Test1"] = 66
        bilayer.fractions["Test2"] = 32
        bilayer.nside = 3
        bilayer.zsep = 2.3

        bilayer._to_options()

        assert options.shape == bilayer._options.shape
        assert options.molecule.resnames == bilayer._options.molecule.resnames
        assert options.molecule.fracs == bilayer._options.molecule.fracs
        assert options.membrane.nside == bilayer._options.membrane.nside
        assert options.membrane.zsep == bilayer._options.membrane.zsep

class TestLatticeStructure:
    def test_serialization_roundtrip(self):
        obj = LatticeStructure()
        ser = obj.to_dict()
        restored = LatticeStructure.from_dict(ser)

        # Non-BaseItem attrs only; substructure has its own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
        assert restored.lattice_type == obj.lattice_type
        assert restored.alpha == obj.alpha
        assert restored.theta == obj.theta
        assert restored.nlatx == obj.nlatx
        assert restored.nlaty == obj.nlaty
        assert restored.nlatz == obj.nlatz
        assert restored.sbuff == obj.sbuff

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
        obj = Structure()
        ser = obj.to_dict()
        restored = Structure.from_dict(ser)

        # Non-BaseItem attrs only.
        assert restored.name == obj.name
        assert restored.paths == obj.paths


class TestDiscreteStructure:
    def test_serialization_roundtrip(self):
        obj = DiscreteStructure()
        ser = obj.to_dict()
        restored = DiscreteStructure.from_dict(ser)

        # Non-BaseItem attrs only; components has its own roundtrip tests.
        assert restored.name == obj.name
        assert restored.paths == obj.paths
