"""Tests for config_builder — written before the implementation (TDD)."""
import re
import tempfile
from pathlib import Path

import pytest
from resbos_mcp.config_builder import (
    STATISTICS_PRESETS,
    build_config,
    validate_config_file,
    ConfigError,
)


# ── STATISTICS_PRESETS ────────────────────────────────────────────────────────

class TestStatisticsPresets:
    def test_preset_names_present(self):
        for level in ("test", "fast", "normal", "precise"):
            assert level in STATISTICS_PRESETS

    def test_each_preset_has_required_keys(self):
        required = {"itmax1", "ncall1", "itmax2", "ncall2"}
        for name, preset in STATISTICS_PRESETS.items():
            assert required.issubset(preset.keys()), f"Preset '{name}' missing keys"

    def test_test_is_fastest(self):
        test = STATISTICS_PRESETS["test"]
        precise = STATISTICS_PRESETS["precise"]
        assert test["ncall2"] < precise["ncall2"]


# ── build_config ──────────────────────────────────────────────────────────────

class TestBuildConfig:
    def test_returns_string(self):
        result = build_config()
        assert isinstance(result, str)

    def test_default_contains_version(self):
        result = build_config()
        assert "Version" in result

    def test_default_process_is_drellyan(self):
        result = build_config()
        assert "Process = DrellYan" in result

    def test_custom_process(self):
        result = build_config(Process="Higgs")
        assert "Process = Higgs" in result

    def test_custom_ecm(self):
        result = build_config(ECM=13000.0)
        assert "ECM = 13000" in result

    def test_statistics_preset_test(self):
        result = build_config(statistics="test")
        preset = STATISTICS_PRESETS["test"]
        assert f"ncall2 = {preset['ncall2']}" in result

    def test_statistics_preset_precise(self):
        result = build_config(statistics="precise")
        preset = STATISTICS_PRESETS["precise"]
        assert f"ncall2 = {preset['ncall2']}" in result

    def test_invalid_statistics_raises(self):
        with pytest.raises(ConfigError, match="statistics"):
            build_config(statistics="superfast")

    def test_invalid_process_raises(self):
        with pytest.raises(ConfigError, match="Process"):
            build_config(Process="FakeProcess")

    def test_invalid_ecm_raises(self):
        with pytest.raises(ConfigError, match="ECM"):
            build_config(ECM=-1.0)

    def test_xsec_total_by_default(self):
        result = build_config()
        assert "XSec = Total" in result

    def test_beam_default_is_pp(self):
        result = build_config()
        assert "beam = pp" in result

    def test_beam_ppbar(self):
        result = build_config(beam="ppbar")
        assert "beam = ppbar" in result

    def test_mass_window_sets_qmin_qmax(self):
        result = build_config(mass_window_gev=(76.0, 106.0))
        assert "qMin = 76.0" in result
        assert "qMax = 106.0" in result

    def test_mass_window_inverted_raises(self):
        with pytest.raises(ConfigError, match="mass_window"):
            build_config(mass_window_gev=(116.0, 66.0))

    def test_output_dir_in_config(self, tmp_path):
        result = build_config(output_dir=str(tmp_path))
        assert str(tmp_path) in result

    def test_all_catalog_keys_appear(self):
        """Every key in the catalog should appear in the output config."""
        from resbos_mcp.parameter_catalog import CATALOG
        result = build_config()
        for key in CATALOG:
            assert key in result, f"Config key '{key}' missing from output"

    def test_write_to_file(self, tmp_path):
        config_path = tmp_path / "resbos.config"
        build_config(output_path=str(config_path))
        assert config_path.exists()
        content = config_path.read_text()
        assert "Process" in content

    def test_returns_content_even_when_writing(self, tmp_path):
        config_path = tmp_path / "resbos.config"
        result = build_config(output_path=str(config_path))
        assert isinstance(result, str)
        assert len(result) > 0


# ── validate_config_file ──────────────────────────────────────────────────────

class TestValidateConfigFile:
    def _write(self, tmp_path: Path, content: str) -> str:
        p = tmp_path / "resbos.config"
        p.write_text(content)
        return str(p)

    def test_valid_default_config_has_no_errors(self, tmp_path):
        content = build_config()
        path = self._write(tmp_path, content)
        issues = validate_config_file(path)
        assert issues == [], f"Unexpected issues: {issues}"

    def test_missing_required_key_reported(self, tmp_path):
        lines = [l for l in build_config().splitlines()
                 if not l.strip().startswith("Process")]
        content = "\n".join(lines)
        path = self._write(tmp_path, content)
        issues = validate_config_file(path)
        assert any("Process" in i for i in issues)

    def test_invalid_choice_reported(self, tmp_path):
        content = build_config().replace("XSec = Total", "XSec = BadChoice")
        path = self._write(tmp_path, content)
        issues = validate_config_file(path)
        assert any("XSec" in i for i in issues)

    def test_out_of_range_value_reported(self, tmp_path):
        content = build_config().replace("ECM = 8000", "ECM = 0")
        path = self._write(tmp_path, content)
        issues = validate_config_file(path)
        assert any("ECM" in i for i in issues)

    def test_missing_file_raises(self):
        with pytest.raises(FileNotFoundError):
            validate_config_file("/nonexistent/path/resbos.config")

    def test_returns_list(self, tmp_path):
        content = build_config()
        path = self._write(tmp_path, content)
        result = validate_config_file(path)
        assert isinstance(result, list)
