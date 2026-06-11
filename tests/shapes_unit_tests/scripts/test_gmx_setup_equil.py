"""Unit tests for the `gmx-setup-equil` CLI's pure helpers.

Covers only the name->path glue (the bash filename contract) and the counter-ion
token parsing - both pure, no IO and no `gmx`. The full `main()` drives the GROMACS
engine and is exercised manually, not in the suite.
"""

from pathlib import Path

import pytest

from scripts.gmx_setup_equil import (
    ion_seed_path,
    itp_path,
    parse_counterion_token,
    split_csv,
)


class TestNamePathGlue:
    def test_itp_path_contract(self):
        assert itp_path("CTA") == Path("toppar/CTA.itp")

    def test_ion_seed_path_contract(self):
        assert ion_seed_path("BRA") == Path("toppar/single-ionBRA.gro")


class TestSplitCsv:
    def test_plain_list(self):
        assert split_csv("SDS,CTA") == ["SDS", "CTA"]

    def test_strips_brackets_and_whitespace(self):
        assert split_csv("[ SDS , CTA ]") == ["SDS", "CTA"]

    def test_single_value(self):
        assert split_csv("CTA") == ["CTA"]


class TestParseCounterionToken:
    def test_bare_name_defaults_to_charge(self):
        assert parse_counterion_token("BRA") == ("BRA", "charge")

    def test_explicit_integer_count(self):
        assert parse_counterion_token("BRA:80") == ("BRA", 80)

    def test_match_mode(self):
        assert parse_counterion_token("BRA:match") == ("BRA", "match")

    def test_charge_mode(self):
        assert parse_counterion_token("BRA:charge") == ("BRA", "charge")

    def test_none_token_skips_counterion(self):
        assert parse_counterion_token("none") == (None, "charge")

    def test_empty_token_skips_counterion(self):
        assert parse_counterion_token("") == (None, "charge")

    def test_invalid_count_raises(self):
        with pytest.raises(ValueError, match="invalid counter-ion count"):
            parse_counterion_token("BRA:lots")
