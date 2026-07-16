import os
import pytest

from shapes.basics.defaults import Fill, Origin
from shapes.basics.options import Options
from shapes.basics.utils import WriterHandler


@pytest.fixture
def options() -> Options:
    opts = Options()
    opts.molecule.resnames = ["SDS", "DPD"]
    opts.shape.stype = "ves"
    opts.molecule.mint = [0, 1]
    opts.molecule.mext = [3, 4]
    opts.shape.layers = 2
    opts.molecule.fracs = [[3.0, 4.0], [5.0, 6.0]]
    opts.shape.dmin = 0.9876
    opts.shape.lring = 16
    opts.shape.turns = 12
    opts.angle.alpha = 3
    opts.angle.theta = -4
    opts.flags.fxz = True
    opts.flags.rev = True
    opts.flags.alignz = True
    opts.base.sbuff = -0.5
    opts.base.origin = Origin.COM
    opts.base.offset = [3.14, 0.123456, 12]
    return opts


@pytest.fixture
def wh(options: Options) -> WriterHandler:
    return WriterHandler(options)


class TestWriterHandler:
    def test_default_suffixes(self) -> None:
        def_options = Options()
        def_options.shape.stype = "ring"
        test_base = def_options.output.base
        # AB: the convention for '_lr' and '_cr' suffixes changed!
        # test_sfx = "_ANY_ring_lr3"
        test_sfx = "_ANY_ring_lr3_cr2.5A"
        test_ext = def_options.output.ext
        test_file = f"{test_base}{test_sfx}{test_ext}"

        wh = WriterHandler(def_options)

        assert wh.dfout == os.path.join(def_options.output.path, test_file)

    def test_suffix_order(self, options: Options, wh: WriterHandler) -> None:
        test_base = options.output.base
        test_sfx = (
            "_SDS-DPD_mi0-1_mx3-4_frc42x57-45x54_ves_lr16_cr25.15A_dm9.88A_nt12_azml3_altd4_"
            "fxz_rev_az_com_offs-x31.4y1.235z120A_sb5A"
            # "fxz_rev_az_com_off3.14-0.123-12_sb5A"
            # AB: the order of suffixes changed!
            # "_SDS-DPD_mi0-1_mx3-4_frc42x57-45x54_ves_lr16_nt12_azml3_altd4_"
            # "fxz_rev_az_com_off3.14-0.1235-12_dm9.9A_sb5A"
        )
        test_ext = options.output.ext
        test_file = f"{test_base}{test_sfx}{test_ext}"

        assert wh.dfout == os.path.join(options.output.path, test_file)

    @pytest.mark.parametrize(
        "rnames, frc, frc_sfx",
        [
            (['SDS', 'CTA'], [[1.0, 3.0]], "frc25x75"),
            (['SDS', 'CTA'], [[3.0, 4.0], [5.0, 6.0]], "frc42x57-45x54"),
            (['SDS', 'CTA', 'DTA'], [[1.2, 0., 0.], [1.0, 2.0, 1.0]], "frc100x0x0-25x50x25"),
            (['SDS'], [[1.3]], "frc100"),
        ],
    )

    def test_frc_suffix(
        self,
        options: Options,
        rnames: list[str],
        frc: list[list[float]],
        frc_sfx: str,
    ) -> None:
        npick = max([len(frcs) for frcs in frc])
        options.molecule.molids = [i for i in range(npick)]
        options.shape.layers.quantity = len(frc)
        
        options.molecule.resnames = rnames
        options.molecule.fracs = frc

        wh = WriterHandler(options)

        assert frc_sfx in wh.dfout

    def test_additional_nmr_suffix(self, wh: WriterHandler) -> None:
        test_sfx = "_nmr123"

        wh.update_nmr_suffix(123)

        assert test_sfx in wh.dfout

    def test_additional_rmin_suffix(self, options: Options) -> None:
        # crA suffix is only applied when Fill is not ring(0) or fibo
        options.shape.stype = "ring"
        # AK: re-assert layers so the ring demotes the vesicle's 2 layers back to
        # AK: 1 (done by the setter, as there is no validation cascade anymore)
        options.shape.layers = options.shape.layers
        options.shape.fill = Fill.MESH
        wh = WriterHandler(options)
        sfx = "ring_cr61.3A"
        wh.update_rmin_suffix(6.13, options.shape.rmin)

        assert sfx in wh.dfout

        options.shape.stype = "ring"
        options.shape.fill = Fill.RINGS0
        options.shape.lring = 15
        wh = WriterHandler(options)
        sfx = "ring_lr15_cr23.58A"
        wh.update_rmin_suffix(23.58, options.shape.rmin)

        assert sfx in wh.dfout

    def test_additional_nmrrmin_suffix(
        self, options: Options, wh: WriterHandler
    ) -> None:
        # crA suffix is only applied when Fill is not ring(0) or fibo
        # crA suffix is modified only if it stands right after shape_type
        options.shape.stype = "ring"
        # AK: re-assert layers so the ring demotes the vesicle's 2 layers back to
        # AK: 1 (done by the setter, as there is no validation cascade anymore)
        options.shape.layers = options.shape.layers
        options.shape.fill = Fill.MESH
        wh = WriterHandler(options)
        sfx = "ring_nmr123_cr61.3A"

        wh.update_rmin_suffix(6.13, options.shape.rmin)
        wh.update_nmr_suffix(123)

        assert sfx in wh.dfout

        # AB: crA suffix is applied for 'ring' and partially spherical structures
        # AB: i.e. excluding 'bilayer', 'monolayer' and 'lattice'
        # AB: 'fill' option is only available for purely spherical structures
        # AB: 'fill' is set to 'MESH' for 'waves' independent of user input
        options.shape.stype = "ves"
        # AK: re-assert layers so the setter forces a vesicle back to 2 layers
        # AK: (done by the cascade before; no cascade anymore)
        options.shape.layers = options.shape.layers
        options.shape.fill = Fill.FIBO  # Fill.MESH
        wh = WriterHandler(options)
        sfx = "ves_nmf123_cr25.15A"
        # sfx = "ves_nmf123_fibo_cr25.15A"

        wh.update_rmin_suffix(2.515, options.shape.rmin)
        wh.update_nmr_suffix(123)

        assert sfx in wh.dfout

        options.shape.stype = "ball"
        # AK: re-assert layers; a ball keeps quantity 2 (the 2 layers carried
        # AK: over from the vesicle), reproducing the old cascade reconciliation
        options.shape.layers = options.shape.layers
        options.shape.fill = Fill.RINGS  # Fill.MESH
        wh = WriterHandler(options)
        sfx = "ball_nmx123_ml2_cr25.15A"
        #sfx = "ball_nmr123_rings_ml2_cr25.15A"

        wh.update_rmin_suffix(2.515, options.shape.rmin)
        wh.update_nmr_suffix(123)

        assert sfx in wh.dfout

        options.shape.stype = "ball"
        options.shape.layers = 1
        options.shape.fill = Fill.RINGS  # Fill.MESH
        wh = WriterHandler(options)
        sfx = "ball_nmx123_lr16_cr25.15A"
        # sfx = "ball_nmr123_rings_lr16_cr25.15A"

        wh.update_rmin_suffix(2.515, options.shape.rmin)
        wh.update_nmr_suffix(123)

        assert sfx in wh.dfout

        options.shape.stype = "ball"
        options.shape.layers = 1
        options.shape.fill = Fill.RINGS0  # Fill.MESH
        wh = WriterHandler(options)
        sfx = "ball_nmr123_lr16_cr25.15A"

        wh.update_rmin_suffix(2.515, options.shape.rmin)
        wh.update_nmr_suffix(123)

        assert sfx in wh.dfout
