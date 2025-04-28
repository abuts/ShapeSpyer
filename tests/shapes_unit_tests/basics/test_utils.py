import os
from typing import List

import pytest

from shapes.basics.defaults import Fill, ShapeOrigin
from shapes.basics.options import Options
from shapes.basics.utils import WriterHandler


@pytest.fixture
def options() -> Options:
    opts = Options()
    opts.molecule.names = ["SDS", "DPD"]
    opts.shape.type = "ves"
    opts.molecule.mint = [0, 1]
    opts.molecule.mext = [3, 4]
    opts.shape.layers = 2
    opts.molecule.fracs = [[3.0, 4.0], [5.0, 6.0]]
    opts.shape.dmin = 0.9876
    opts.shape.slv_buff = -0.5
    opts.shape.lring = 16
    opts.shape.turns = 12
    opts.angle.alpha = 3
    opts.angle.theta = -4
    opts.flag.fxz = True
    opts.flag.rev = True
    opts.flag.alignz = True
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
            "_SDS-DPD_mi0-1_mx3-4_frc42x57-45x54_ves_lr16_nt12_azml3_altd4_"
            "fxz_rev_az_com_off3.14-0.1235-12_dm9.9A_sb5A"
        )
        text = options.output.ext
        test_file = f"{tbase}{tsfx}{text}"

        assert wh.dfout == os.path.join(options.output.path, test_file)

    @pytest.mark.parametrize(
        "frc, frc_sfx",
        [
            ([[3.0, 4.0], [5.0, 6.0]], "frc42x57-45x54"),
            ([[1.2], [1.0, 2.0, 1.0]], "frc100-25x50x25"),
            ([[1.0, 3.0]], "frc25x75"),
            ([[1.3]], "frc100"),
        ],
    )
    def test_frc_suffix(
        self,
        options: Options,
        frc: List[List[float]],
        frc_sfx: str,
    ) -> None:
        npick = max([len(frcs) for frcs in frc])
        options.molecule.ids = [i for i in range(npick)]
        options.molecule.fracs = frc

        wh = WriterHandler(options)

        assert frc_sfx in wh.dfout

    def test_additional_nmr_suffix(self, wh: WriterHandler) -> None:
        tsfx = "_nmr123"

        wh.update_nmr_suffix(123)

        assert tsfx in wh.dfout

    def test_additional_cavr_suffix(self, options: Options) -> None:
        # crA suffix is only applied when Fill is not ring(0) or fibo
        options.shape.type = "ring"
        options.shape.fill = Fill.MESH
        wh = WriterHandler(options)
        sfx = "ring_cr61.3A"

        wh.update_cavr_suffix(6.13, options.shape.cavr)

        assert sfx in wh.dfout

    def test_additional_nmrcavr_suffix(
        self, options: Options, wh: WriterHandler
    ) -> None:
        # crA suffix is only applied when Fill is not ring(0) or fibo
        # crA suffix is modified only if it stands right after shape_type
        options.shape.type = "ring"
        options.shape.fill = Fill.MESH
        wh = WriterHandler(options)
        sfx = "ring_nmr123_cr61.3A"

        wh.update_cavr_suffix(6.13, options.shape.cavr)
        wh.update_nmr_suffix(123)

        assert sfx in wh.dfout
