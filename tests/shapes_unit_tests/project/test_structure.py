from shapes.project import Ring, Ball, Vesicle, Rod, Monolayer, Bilayer, Lattice
from shapes.basics.options import Options


class TestRing:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "RING"
        def_ring = Ring()

        def_ring._to_options()

        assert def_options.shape == def_ring._options.shape


class TestBall:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "BALL"
        def_ball = Ball()

        def_ball._to_options()

        assert def_options.shape == def_ball._options.shape


class TestVesicle:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "VES"
        def_ves = Vesicle()

        def_ves._to_options()

        assert def_options.shape == def_ves._options.shape

class TestRod:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "ROD"
        def_rod = Rod()

        def_rod._to_options()

        assert def_options.shape == def_rod._options.shape

class TestMonolayer:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "MONOLAYER"
        def_monolayer = Monolayer()

        def_monolayer._to_options()

        assert def_options.shape == def_monolayer._options.shape


class TestBilayer:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "BILAYER"
        def_bilayer = Bilayer()

        def_bilayer._to_options()

        assert def_options.shape == def_bilayer._options.shape


class TestLattice:
    def test_default_translation(self):
        def_options = Options()
        def_options.shape.stype = "LAT"
        def_lat = Lattice(Ring())

        def_lat._to_options()

        assert def_options.shape == def_lat._options.shape