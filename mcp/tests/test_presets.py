"""Tests for presets — written before the implementation (TDD)."""
import pytest
from resbos_mcp.presets import PRESETS, Preset, apply_preset


# ── PRESETS registry ──────────────────────────────────────────────────────────

class TestPresetsRegistry:
    def test_presets_is_nonempty(self):
        assert len(PRESETS) > 0

    def test_every_value_is_preset(self):
        for name, p in PRESETS.items():
            assert isinstance(p, Preset), f"{name} is not a Preset"

    def test_expected_presets_exist(self):
        for name in ("lhc_z_8tev", "lhc_z_13tev", "tevatron_z", "lhc_w_13tev", "lhc_higgs_13tev"):
            assert name in PRESETS, f"Missing preset '{name}'"

    def test_every_preset_has_description(self):
        for name, p in PRESETS.items():
            assert p.description, f"Preset '{name}' has no description"

    def test_every_preset_has_params(self):
        for name, p in PRESETS.items():
            assert p.params, f"Preset '{name}' has no params"


# ── Preset contents ───────────────────────────────────────────────────────────

class TestPresetContents:
    def test_lhc_z_8tev_ecm(self):
        assert PRESETS["lhc_z_8tev"].params["ECM"] == 8000.0

    def test_lhc_z_13tev_ecm(self):
        assert PRESETS["lhc_z_13tev"].params["ECM"] == 13000.0

    def test_tevatron_z_beam_is_ppbar(self):
        assert PRESETS["tevatron_z"].params["beam"] == "ppbar"

    def test_tevatron_z_ecm(self):
        assert PRESETS["tevatron_z"].params["ECM"] == 1960.0

    def test_lhc_w_process(self):
        # W preset should specify a W process (WPlus or WMinus)
        process = PRESETS["lhc_w_13tev"].params.get("Process", "")
        assert "W" in process

    def test_lhc_higgs_process(self):
        assert PRESETS["lhc_higgs_13tev"].params["Process"] == "Higgs"

    def test_all_preset_params_are_valid(self):
        """Every parameter in every preset must pass catalog validation."""
        from resbos_mcp.parameter_catalog import validate_value
        for preset_name, preset in PRESETS.items():
            for key, val in preset.params.items():
                ok, msg = validate_value(key, val)
                assert ok, f"Preset '{preset_name}', key '{key}': {msg}"


# ── apply_preset ──────────────────────────────────────────────────────────────

class TestApplyPreset:
    def test_returns_config_string(self):
        result = apply_preset("lhc_z_8tev")
        assert isinstance(result, str)

    def test_preset_ecm_in_config(self):
        result = apply_preset("lhc_z_8tev")
        assert "ECM = 8000" in result

    def test_preset_beam_in_config(self):
        result = apply_preset("tevatron_z")
        assert "beam = ppbar" in result

    def test_override_after_preset(self):
        result = apply_preset("lhc_z_8tev", statistics="test")
        from resbos_mcp.config_builder import STATISTICS_PRESETS
        assert f"ncall2 = {STATISTICS_PRESETS['test']['ncall2']}" in result

    def test_unknown_preset_raises(self):
        with pytest.raises(KeyError, match="unknown_preset"):
            apply_preset("unknown_preset")

    def test_apply_writes_file(self, tmp_path):
        out = tmp_path / "resbos.config"
        apply_preset("lhc_z_8tev", output_path=str(out))
        assert out.exists()
