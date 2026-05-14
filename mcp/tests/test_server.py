"""Tests for the MCP server tool functions — written before implementation (TDD).

We test the underlying tool implementation functions directly (not via the MCP
wire protocol) so that the tests stay fast and dependency-free.
"""
import json
from pathlib import Path

import pytest
from resbos_mcp.server import (
    cancel_job,
    create_config,
    explain_parameter,
    get_cross_section,
    get_job_status,
    list_calculation_modes,
    list_presets,
    list_processes,
    read_histogram,
    run_calculation,
    validate_config,
)


# ── Fixtures ──────────────────────────────────────────────────────────────────

@pytest.fixture
def fake_resbos(tmp_path):
    script = tmp_path / "fake_resbos"
    script.write_text(
        "#!/bin/bash\n"
        "sleep 0.05\n"
        "echo 'Total Cross-Section: 823.4 +/- 2.1'\n"
    )
    script.chmod(0o755)
    return str(script)


@pytest.fixture
def slow_resbos(tmp_path):
    script = tmp_path / "slow_resbos"
    script.write_text("#!/bin/bash\nsleep 30\n")
    script.chmod(0o755)
    return str(script)


@pytest.fixture
def sample_config(tmp_path):
    from resbos_mcp.config_builder import build_config
    path = tmp_path / "resbos.config"
    build_config(output_path=str(path))
    return str(path)


@pytest.fixture
def sample_histogram(tmp_path):
    f = tmp_path / "pT.txt"
    f.write_text(
        "Z boson pT\n"
        "bin edges:\t\tbin value:\t\tbin error:\n"
        "0.0-10.0\t\t5.0\t\t0.5\n"
        "10.0-20.0\t\t3.0\t\t0.3\n"
    )
    return str(f)


@pytest.fixture
def completed_job(tmp_path, fake_resbos, sample_config):
    import time
    from resbos_mcp.job_manager import JobManager, JobStatus
    mgr = JobManager(state_dir=str(tmp_path / "state"), resbos_bin=fake_resbos)
    jid = mgr.submit(sample_config, str(tmp_path / "out"))
    # Write a fake log with a cross-section line for get_cross_section
    log = Path(tmp_path / "out" / "resbos.log")
    deadline = time.time() + 5
    while time.time() < deadline:
        job = mgr.get_job(jid)
        if job.status == JobStatus.DONE:
            break
        time.sleep(0.05)
    log.write_text("Total Cross-Section: 823.4 +/- 2.1\n")
    return jid, str(tmp_path / "state"), str(tmp_path / "out")


# ── list_processes ────────────────────────────────────────────────────────────

class TestListProcesses:
    def test_returns_string(self):
        result = list_processes()
        assert isinstance(result, str)

    def test_contains_drellyan(self):
        result = list_processes()
        assert "DrellYan" in result

    def test_contains_higgs(self):
        result = list_processes()
        assert "Higgs" in result

    def test_contains_descriptions(self):
        result = list_processes()
        # Should have more than just the process names
        assert len(result) > 100


# ── list_calculation_modes ────────────────────────────────────────────────────

class TestListCalculationModes:
    def test_returns_string(self):
        result = list_calculation_modes()
        assert isinstance(result, str)

    def test_contains_total(self):
        assert "Total" in list_calculation_modes()

    def test_contains_resummation(self):
        assert "Resummation" in list_calculation_modes()

    def test_contains_descriptions(self):
        result = list_calculation_modes()
        assert len(result) > 100


# ── list_presets ──────────────────────────────────────────────────────────────

class TestListPresets:
    def test_returns_string(self):
        result = list_presets()
        assert isinstance(result, str)

    def test_contains_lhc_preset(self):
        assert "lhc_z" in list_presets()

    def test_contains_descriptions(self):
        result = list_presets()
        assert len(result) > 50


# ── explain_parameter ─────────────────────────────────────────────────────────

class TestExplainParameter:
    def test_known_param_returns_description(self):
        result = explain_parameter("ECM")
        assert "GeV" in result or "energy" in result.lower()

    def test_includes_default(self):
        result = explain_parameter("ECM")
        assert "8000" in result or "default" in result.lower()

    def test_includes_choices_for_enum_param(self):
        result = explain_parameter("XSec")
        assert "Total" in result

    def test_unknown_param_returns_error_message(self):
        result = explain_parameter("not_a_real_param")
        assert "unknown" in result.lower() or "not found" in result.lower()


# ── create_config ─────────────────────────────────────────────────────────────

class TestCreateConfig:
    def test_returns_string(self, tmp_path):
        result = create_config(output_dir=str(tmp_path))
        assert isinstance(result, str)

    def test_config_contains_process(self, tmp_path):
        result = create_config(output_dir=str(tmp_path), Process="Higgs")
        assert "Higgs" in result

    def test_file_written_to_output_dir(self, tmp_path):
        create_config(output_dir=str(tmp_path))
        assert (tmp_path / "resbos.config").exists()

    def test_invalid_process_returns_error(self, tmp_path):
        result = create_config(output_dir=str(tmp_path), Process="FakeProc")
        assert "error" in result.lower() or "invalid" in result.lower()

    def test_preset_name_accepted(self, tmp_path):
        result = create_config(output_dir=str(tmp_path), preset="lhc_z_13tev")
        assert "13000" in result

    def test_unknown_preset_returns_error(self, tmp_path):
        result = create_config(output_dir=str(tmp_path), preset="not_a_preset")
        assert "error" in result.lower()


# ── validate_config ───────────────────────────────────────────────────────────

class TestValidateConfig:
    def test_valid_config_reports_ok(self, sample_config):
        result = validate_config(sample_config)
        assert "ok" in result.lower() or "valid" in result.lower() or "no issues" in result.lower()

    def test_missing_file_returns_error(self):
        result = validate_config("/nonexistent/path.config")
        assert "error" in result.lower() or "not found" in result.lower()

    def test_invalid_config_lists_issues(self, tmp_path):
        bad = tmp_path / "bad.config"
        bad.write_text("XSec = BadChoice\n")
        result = validate_config(str(bad))
        assert "XSec" in result or "issue" in result.lower()


# ── run_calculation ───────────────────────────────────────────────────────────

class TestRunCalculation:
    def test_returns_job_id(self, tmp_path, fake_resbos, sample_config):
        result = run_calculation(
            config_path=sample_config,
            output_dir=str(tmp_path / "out"),
            resbos_bin=fake_resbos,
            state_dir=str(tmp_path / "state"),
        )
        assert isinstance(result, str)
        assert "job" in result.lower() or len(result) > 10

    def test_missing_config_returns_error(self, tmp_path, fake_resbos):
        result = run_calculation(
            config_path="/nonexistent.config",
            output_dir=str(tmp_path / "out"),
            resbos_bin=fake_resbos,
            state_dir=str(tmp_path / "state"),
        )
        assert "error" in result.lower()

    def test_missing_binary_returns_error(self, tmp_path, sample_config):
        result = run_calculation(
            config_path=sample_config,
            output_dir=str(tmp_path / "out"),
            resbos_bin="/nonexistent/resbos",
            state_dir=str(tmp_path / "state"),
        )
        assert "error" in result.lower()


# ── get_job_status ────────────────────────────────────────────────────────────

class TestGetJobStatus:
    def test_returns_string(self, completed_job):
        jid, state_dir, out_dir = completed_job
        result = get_job_status(jid, state_dir=state_dir)
        assert isinstance(result, str)

    def test_contains_status(self, completed_job):
        jid, state_dir, out_dir = completed_job
        result = get_job_status(jid, state_dir=state_dir)
        assert any(s in result.lower() for s in ("done", "running", "failed", "cancelled"))

    def test_unknown_job_returns_error(self, tmp_path):
        result = get_job_status("nonexistent-id", state_dir=str(tmp_path))
        assert "not found" in result.lower() or "unknown" in result.lower()


# ── get_cross_section ─────────────────────────────────────────────────────────

class TestGetCrossSection:
    def test_returns_string(self, completed_job):
        jid, state_dir, out_dir = completed_job
        result = get_cross_section(jid, state_dir=state_dir)
        assert isinstance(result, str)

    def test_contains_value(self, completed_job):
        jid, state_dir, out_dir = completed_job
        result = get_cross_section(jid, state_dir=state_dir)
        assert "823" in result

    def test_contains_units(self, completed_job):
        jid, state_dir, out_dir = completed_job
        result = get_cross_section(jid, state_dir=state_dir)
        assert "pb" in result

    def test_unknown_job_returns_error(self, tmp_path):
        result = get_cross_section("nonexistent-id", state_dir=str(tmp_path))
        assert "not found" in result.lower() or "error" in result.lower()


# ── read_histogram ────────────────────────────────────────────────────────────

class TestReadHistogram:
    def test_returns_string(self, sample_histogram):
        result = read_histogram(sample_histogram)
        assert isinstance(result, str)

    def test_contains_name(self, sample_histogram):
        result = read_histogram(sample_histogram)
        assert "Z boson pT" in result

    def test_contains_bin_data(self, sample_histogram):
        result = read_histogram(sample_histogram)
        assert "5.0" in result or "bin" in result.lower()

    def test_contains_integral(self, sample_histogram):
        result = read_histogram(sample_histogram)
        assert "integral" in result.lower() or "80" in result

    def test_missing_file_returns_error(self):
        result = read_histogram("/nonexistent/histogram.txt")
        assert "error" in result.lower() or "not found" in result.lower()


# ── cancel_job ────────────────────────────────────────────────────────────────

class TestCancelJob:
    def test_cancel_running_job(self, tmp_path, slow_resbos, sample_config):
        import time
        from resbos_mcp.job_manager import JobManager, JobStatus
        mgr = JobManager(state_dir=str(tmp_path / "state"), resbos_bin=slow_resbos)
        jid = mgr.submit(sample_config, str(tmp_path / "out"))
        time.sleep(0.1)
        result = cancel_job(jid, state_dir=str(tmp_path / "state"))
        assert "cancel" in result.lower() or "cancelled" in result.lower()

    def test_cancel_unknown_job_returns_error(self, tmp_path):
        result = cancel_job("nonexistent-id", state_dir=str(tmp_path))
        assert "not found" in result.lower() or "error" in result.lower()
