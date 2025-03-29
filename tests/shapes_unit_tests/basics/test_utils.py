import os

import pytest

from shapes.basics.defaults import Fill, ShapeOrigin
from shapes.basics.options import Options
from shapes.basics.utils import WriterHandler


@pytest.fixture
def options() -> Options:
    opts = Options()
    opts.molecule.names = ["SDS", "DPD"]
    opts.molecule.mint = [0, 1]
    opts.molecule.mext = [3, 4]
    opts.molecule.fracs = [[3.0, 4.0], [5.0, 6.0]]
    opts.shape.dmin = 0.9876
    opts.shape.slv_buff = -0.5
    opts.shape.lring = 16
    opts.shape.turns = 12
    opts.shape.alpha = 3
    opts.shape.theta = -4
    opts.shape.fxz = True
    opts.shape.rev = True
    opts.shape.alignz = True
    opts.shape.origin = ShapeOrigin.COM
    opts.shape.offset = [3.14, 0.123456, 12]
    return opts


@pytest.fixture
def wh(options: Options) -> WriterHandler:
    return WriterHandler(options)


class TestWriterHandler:
    def test_default_suffixes(self) -> None:
        def_options = Options()
        tbase = def_options.output.base
        tsfx = "_ANY_ring_lr3"
        text = def_options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        wh = WriterHandler(def_options)

        assert wh.dfout == os.path.join(def_options.output.path, test_file)

    def test_smiles_suffixes(self) -> None:
        sm_options = Options()
        sm_options.shape.type = "smiles"
        tbase = sm_options.output.base
        tsfx = "_ANY_smiles"
        text = sm_options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        wh = WriterHandler(sm_options)

        assert wh.dfout == os.path.join(sm_options.output.path, test_file)

    def test_suffix_order(self, options: Options, wh: WriterHandler) -> None:
        tbase = options.output.base
        tsfx = (
            "_SDS-DPD_mi0-1_mx3-4_frc_ring_lr16_nt12_azml3_altd4_fxz_rev_"
            "az_com_off3.14-0.1235-12_dm9.9A_sb5A"
        )
        text = options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        assert wh.dfout == os.path.join(options.output.path, test_file)

    def test_additional_nmr_suffix(
        self, options: Options, wh: WriterHandler
    ) -> None:
        tbase = options.output.base
        tsfx = (
            "_SDS-DPD_mi0-1_mx3-4_frc_ring_nmr123_lr16_nt12_azml3_altd4_"
            "fxz_rev_az_com_off3.14-0.1235-12_dm9.9A_sb5A"
        )
        text = options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        wh.update_nmr_suffix(123)

        assert wh.dfout == os.path.join(options.output.path, test_file)

    def test_additional_cavr_suffix(self, options: Options) -> None:
        # crA suffix is only applied when Fill is not ring(0) or fibo
        options.shape.fill = Fill.MESH
        wh = WriterHandler(options)
        tbase = options.output.base
        tsfx = (
            "_SDS-DPD_mi0-1_mx3-4_frc_ring_cr61.3A_nt12_azml3_altd4_"
            "fxz_rev_az_com_off3.14-0.1235-12_dm9.9A_sb5A"
        )
        text = options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        wh.update_cavr_suffix(6.13, options.shape.cavr)

        assert wh.dfout == os.path.join(options.output.path, test_file)

    def test_additional_nmrcavr_suffix(
        self, options: Options, wh: WriterHandler
    ) -> None:
        # crA suffix is only applied when Fill is not ring(0) or fibo
        # crA suffix is modified only if it stands right after shape_type
        options.shape.fill = Fill.MESH
        wh = WriterHandler(options)
        tbase = options.output.base
        tsfx = (
            "_SDS-DPD_mi0-1_mx3-4_frc_ring_nmr123_cr61.3A_nt12_azml3_altd4_"
            "fxz_rev_az_com_off3.14-0.1235-12_dm9.9A_sb5A"
        )
        text = options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        wh.update_cavr_suffix(6.13, options.shape.cavr)
        wh.update_nmr_suffix(123)

        assert wh.dfout == os.path.join(options.output.path, test_file)
