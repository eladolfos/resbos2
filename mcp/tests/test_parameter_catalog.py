"""Tests for parameter_catalog — written before the implementation (TDD)."""
import pytest
from resbos_mcp.parameter_catalog import CATALOG, ParameterInfo, validate_value


# --- Structure tests ---

class TestCatalogStructure:
    def test_catalog_is_nonempty(self):
        assert len(CATALOG) > 0

    def test_every_entry_is_parameter_info(self):
        for key, val in CATALOG.items():
            assert isinstance(val, ParameterInfo), f"{key} is not a ParameterInfo"

    def test_required_fields_present(self):
        required_keys = {"XSec", "mode", "ECM", "Process", "beam", "PDF"}
        assert required_keys.issubset(CATALOG.keys())

    def test_every_entry_has_description(self):
        for key, param in CATALOG.items():
            assert param.description, f"{key} has no description"

    def test_every_entry_has_default(self):
        for key, param in CATALOG.items():
            assert param.default is not None, f"{key} has no default"


# --- Type metadata tests ---

class TestParameterTypes:
    def test_ecm_is_float(self):
        assert CATALOG["ECM"].type is float

    def test_ncall1_is_int(self):
        assert CATALOG["ncall1"].type is int

    def test_process_is_str(self):
        assert CATALOG["Process"].type is str

    def test_grid_gen_is_bool(self):
        assert CATALOG["GridGen"].type is bool


# --- Choices / range metadata tests ---

class TestChoicesAndRanges:
    def test_xsec_has_valid_choices(self):
        expected = {"Resummation", "Asymptotic", "DeltaSigma",
                    "FixedOrder", "YTerm", "WmA", "Total"}
        assert expected == set(CATALOG["XSec"].choices)

    def test_process_has_expected_choices(self):
        expected = {"DrellYan", "ZU", "ZD", "Z0", "A0",
                    "WPlus", "WMinus", "Higgs", "ZZ", "AA", "HJ"}
        assert expected == set(CATALOG["Process"].choices)

    def test_beam_has_expected_choices(self):
        assert set(CATALOG["beam"].choices) == {"pp", "ppbar"}

    def test_ecm_has_range(self):
        assert CATALOG["ECM"].min_val is not None
        assert CATALOG["ECM"].max_val is not None
        assert CATALOG["ECM"].min_val < CATALOG["ECM"].max_val

    def test_mode_has_choices(self):
        assert "MCFull" in CATALOG["mode"].choices
        assert "GridGen" in CATALOG["mode"].choices

    def test_scheme_choices(self):
        assert set(CATALOG["scheme"].choices) == {"CSS", "CFG"}

    def test_nonpert_choices(self):
        assert "BLNY" in CATALOG["NonPert"].choices
        assert "None" in CATALOG["NonPert"].choices


# --- Default value sanity ---

class TestDefaults:
    def test_xsec_default_is_total(self):
        assert CATALOG["XSec"].default == "Total"

    def test_ecm_default_is_lhc_run1(self):
        assert CATALOG["ECM"].default == 8000.0

    def test_beam_default_is_pp(self):
        assert CATALOG["beam"].default == "pp"

    def test_ncall2_default_is_reasonable(self):
        assert CATALOG["ncall2"].default >= 1000


# --- validate_value ---

class TestValidateValue:
    def test_valid_xsec_passes(self):
        ok, msg = validate_value("XSec", "Total")
        assert ok
        assert msg == ""

    def test_invalid_xsec_fails(self):
        ok, msg = validate_value("XSec", "NotAMode")
        assert not ok
        assert "NotAMode" in msg

    def test_valid_ecm_passes(self):
        ok, msg = validate_value("ECM", 13000.0)
        assert ok

    def test_ecm_below_min_fails(self):
        ok, msg = validate_value("ECM", 0.0)
        assert not ok
        assert "0" in msg or "min" in msg.lower()

    def test_valid_bool_passes(self):
        ok, msg = validate_value("GridGen", True)
        assert ok

    def test_wrong_type_fails(self):
        ok, msg = validate_value("ncall1", "hello")
        assert not ok

    def test_unknown_key_fails(self):
        ok, msg = validate_value("nonexistent_param", 42)
        assert not ok
        assert "nonexistent_param" in msg or "unknown" in msg.lower()
