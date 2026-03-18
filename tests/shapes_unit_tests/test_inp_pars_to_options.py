import pytest

from shapes.basics.defaults import Defaults
from shapes.basics.input import InputParser


@pytest.fixture
def inp_pars() -> InputParser:
    return InputParser()


class TestCLItoOutputOptions:
    def test_inp_pars_base(self, inp_pars: InputParser) -> None:
        test_base = "nondefaultfile"
        cli_opts = ["shape", f"-o={test_base}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base == test_base
        assert options.output.ext == Defaults.Output.EXT
        assert options.output.file is None
        assert options.output.must_add_suffixes

    def test_inp_pars_ext(self, inp_pars: InputParser) -> None:
        test_ext = ".pdb"
        cli_opts = ["shape", f"-x={test_ext}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base == Defaults.Output.BASE
        assert options.output.ext == test_ext
        assert options.output.file is None
        assert options.output.must_add_suffixes

    def test_inp_pars_base_ext(self, inp_pars: InputParser) -> None:
        test_base = "nondefaultfile"
        test_ext = ".pdb"
        cli_opts = ["shape", f"-o={test_base}", f"-x={test_ext}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base == test_base
        assert options.output.ext == test_ext
        assert options.output.file is None
        assert options.output.must_add_suffixes

    def test_inp_pars_file(self, inp_pars: InputParser) -> None:
        test_file = "nondefaultfile.pdb"
        cli_opts = ["shape", f"-o={test_file}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base is None
        assert options.output.ext is None
        assert options.output.file == test_file
        assert not options.output.must_add_suffixes

    def test_inp_pars_file_ext(self, inp_pars: InputParser) -> None:
        test_file = "nondefaultfile.xyz"
        test_ext = ".pdb"
        cli_opts = ["shape", f"-o={test_file}", f"-x={test_ext}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base == test_file.split(".", maxsplit=1)[0]
        assert options.output.ext == test_ext
        assert options.output.file is None
        assert options.output.must_add_suffixes

    def test_inp_pars_config_ext(self, inp_pars: InputParser) -> None:
        test_ext = ".dlp"
        cli_opts = ["shape", f"-x={test_ext}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base == "CONFIG_config_out"
        assert options.output.ext == ""
        assert options.output.file is None
        assert options.output.must_add_suffixes

    def test_inp_pars_config_file(self, inp_pars: InputParser) -> None:
        test_file = "CONFIGnondefaultfile.dlp"
        cli_opts = ["shape", f"-o={test_file}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base is None
        assert options.output.ext is None
        assert options.output.file == "CONFIGnondefaultfile"
        assert not options.output.must_add_suffixes

    def test_inp_pars_config_file_ext(self, inp_pars: InputParser) -> None:
        test_file = "CONFIGnondefaultfile"
        test_ext = ".dlp"
        cli_opts = ["shape", f"-o={test_file}", f"-x={test_ext}"]

        options = inp_pars.parseCLI(cli_opts)

        assert options.output.base == "CONFIGnondefaultfile"
        assert options.output.ext == ""
        assert options.output.file is None
        assert options.output.must_add_suffixes


if __name__ == "__main__":
    pytest.main()
