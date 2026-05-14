"""Tests for result_parser — written before the implementation (TDD)."""
import textwrap
from pathlib import Path

import pytest
from resbos_mcp.result_parser import (
    CrossSectionResult,
    HistogramData,
    parse_cross_section,
    parse_histogram_file,
)


# ── Fixtures ─────────────────────────────────────────────────────────────────

SAMPLE_LOG = textwrap.dedent("""\
    [INFO] Starting ResBos
    [INFO] Beginning VEGAS integration
    [INFO] Total Cross-Section: 823.421 +/- 2.153
    [INFO] ResBos finished successfully
""")

SAMPLE_LOG_NO_RESULT = textwrap.dedent("""\
    [INFO] Starting ResBos
    [INFO] Beginning VEGAS integration
    [ERROR] Process failed: PDF not found
""")

SAMPLE_HISTOGRAM = textwrap.dedent("""\
    Z boson pT distribution
    bin edges:\t\tbin value:\t\tbin error:
    0.0-10.0\t\t12.345\t\t0.123
    10.0-20.0\t\t34.567\t\t0.345
    20.0-30.0\t\t8.901\t\t0.089
""")

SAMPLE_HISTOGRAM_OLD_FORMAT = textwrap.dedent("""\
    Invariant mass
    bin edges:\t\tbin value:
    66.0-76.0\t\t5.0
    76.0-86.0\t\t50.0
    86.0-96.0\t\t200.0
    96.0-106.0\t\t50.0
    106.0-116.0\t\t5.0
""")


# ── parse_cross_section ───────────────────────────────────────────────────────

class TestParseCrossSection:
    def test_returns_cross_section_result(self, tmp_path):
        log = tmp_path / "resbos.log"
        log.write_text(SAMPLE_LOG)
        result = parse_cross_section(str(log))
        assert isinstance(result, CrossSectionResult)

    def test_extracts_central_value(self, tmp_path):
        log = tmp_path / "resbos.log"
        log.write_text(SAMPLE_LOG)
        result = parse_cross_section(str(log))
        assert result.value == pytest.approx(823.421)

    def test_extracts_uncertainty(self, tmp_path):
        log = tmp_path / "resbos.log"
        log.write_text(SAMPLE_LOG)
        result = parse_cross_section(str(log))
        assert result.uncertainty == pytest.approx(2.153)

    def test_units_are_pb(self, tmp_path):
        log = tmp_path / "resbos.log"
        log.write_text(SAMPLE_LOG)
        result = parse_cross_section(str(log))
        assert result.units == "pb"

    def test_missing_result_returns_none(self, tmp_path):
        log = tmp_path / "resbos.log"
        log.write_text(SAMPLE_LOG_NO_RESULT)
        result = parse_cross_section(str(log))
        assert result is None

    def test_missing_file_raises(self):
        with pytest.raises(FileNotFoundError):
            parse_cross_section("/nonexistent/resbos.log")

    def test_result_as_string(self, tmp_path):
        log = tmp_path / "resbos.log"
        log.write_text(SAMPLE_LOG)
        result = parse_cross_section(str(log))
        s = str(result)
        assert "823" in s
        assert "pb" in s


# ── parse_histogram_file ──────────────────────────────────────────────────────

class TestParseHistogramFile:
    def test_returns_histogram_data(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert isinstance(result, HistogramData)

    def test_name_extracted(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert result.name == "Z boson pT distribution"

    def test_bin_count(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert len(result.bin_centers) == 3
        assert len(result.values) == 3
        assert len(result.errors) == 3

    def test_bin_centers_computed_correctly(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert result.bin_centers[0] == pytest.approx(5.0)
        assert result.bin_centers[1] == pytest.approx(15.0)

    def test_values_parsed(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert result.values[0] == pytest.approx(12.345)
        assert result.values[1] == pytest.approx(34.567)

    def test_errors_parsed(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert result.errors[0] == pytest.approx(0.123)

    def test_old_format_no_errors_column(self, tmp_path):
        f = tmp_path / "invmass.txt"
        f.write_text(SAMPLE_HISTOGRAM_OLD_FORMAT)
        result = parse_histogram_file(str(f))
        assert len(result.values) == 5
        assert all(e == 0.0 for e in result.errors)

    def test_integral(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        # integral = sum(value * bin_width) for each bin
        expected = 12.345 * 10 + 34.567 * 10 + 8.901 * 10
        assert result.integral() == pytest.approx(expected)

    def test_missing_file_raises(self):
        with pytest.raises(FileNotFoundError):
            parse_histogram_file("/nonexistent/histogram.txt")

    def test_bin_edges_stored(self, tmp_path):
        f = tmp_path / "pT.txt"
        f.write_text(SAMPLE_HISTOGRAM)
        result = parse_histogram_file(str(f))
        assert result.bin_edges[0] == pytest.approx(0.0)
        assert result.bin_edges[-1] == pytest.approx(30.0)
