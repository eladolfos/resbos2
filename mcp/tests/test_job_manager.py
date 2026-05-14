"""Tests for job_manager — written before the implementation (TDD)."""
import os
import signal
import time
from pathlib import Path

import pytest
from resbos_mcp.job_manager import (
    Job,
    JobManager,
    JobStatus,
)


# ── Fixtures ──────────────────────────────────────────────────────────────────

@pytest.fixture
def manager(tmp_path):
    """A fresh JobManager backed by a temp directory."""
    return JobManager(state_dir=str(tmp_path))


@pytest.fixture
def dummy_config(tmp_path):
    """A minimal (fake) config file on disk."""
    cfg = tmp_path / "resbos.config"
    cfg.write_text("Process = DrellYan\nECM = 8000\n")
    return str(cfg)


@pytest.fixture
def fake_resbos(tmp_path):
    """A tiny shell script that mimics a short resbos run."""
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
    """A script that runs 'forever' (until killed)."""
    script = tmp_path / "slow_resbos"
    script.write_text("#!/bin/bash\nsleep 30\n")
    script.chmod(0o755)
    return str(script)


@pytest.fixture
def failing_resbos(tmp_path):
    """A script that exits with a non-zero code."""
    script = tmp_path / "failing_resbos"
    script.write_text("#!/bin/bash\necho 'fatal error' >&2\nexit 1\n")
    script.chmod(0o755)
    return str(script)


# ── JobStatus enum ────────────────────────────────────────────────────────────

class TestJobStatus:
    def test_has_pending(self):
        assert JobStatus.PENDING

    def test_has_running(self):
        assert JobStatus.RUNNING

    def test_has_done(self):
        assert JobStatus.DONE

    def test_has_failed(self):
        assert JobStatus.FAILED

    def test_has_cancelled(self):
        assert JobStatus.CANCELLED


# ── Job dataclass ─────────────────────────────────────────────────────────────

class TestJob:
    def test_job_has_id(self):
        j = Job(job_id="abc", config_path="/tmp/c", output_dir="/tmp/o")
        assert j.job_id == "abc"

    def test_job_default_status_pending(self):
        j = Job(job_id="abc", config_path="/tmp/c", output_dir="/tmp/o")
        assert j.status == JobStatus.PENDING

    def test_job_serialises_to_dict(self):
        j = Job(job_id="abc", config_path="/tmp/c", output_dir="/tmp/o")
        d = j.to_dict()
        assert d["job_id"] == "abc"
        assert "status" in d

    def test_job_round_trips_from_dict(self):
        j = Job(job_id="abc", config_path="/tmp/c", output_dir="/tmp/o")
        j2 = Job.from_dict(j.to_dict())
        assert j2.job_id == j.job_id
        assert j2.status == j.status


# ── JobManager state ─────────────────────────────────────────────────────────

class TestJobManagerState:
    def test_list_jobs_initially_empty(self, manager):
        assert manager.list_jobs() == []

    def test_get_unknown_job_returns_none(self, manager):
        assert manager.get_job("nonexistent-id") is None

    def test_state_persists_across_instances(self, tmp_path, dummy_config, fake_resbos):
        mgr1 = JobManager(state_dir=str(tmp_path), resbos_bin=fake_resbos)
        jid = mgr1.submit(dummy_config, str(tmp_path / "out1"))
        mgr2 = JobManager(state_dir=str(tmp_path))
        assert mgr2.get_job(jid) is not None


# ── JobManager.submit ─────────────────────────────────────────────────────────

class TestJobManagerSubmit:
    def test_submit_returns_job_id(self, manager, dummy_config, fake_resbos, tmp_path):
        manager.resbos_bin = fake_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        assert isinstance(jid, str)
        assert len(jid) > 0

    def test_submit_job_appears_in_list(self, manager, dummy_config, fake_resbos, tmp_path):
        manager.resbos_bin = fake_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        ids = [j.job_id for j in manager.list_jobs()]
        assert jid in ids

    def test_submit_missing_config_raises(self, manager, tmp_path):
        with pytest.raises(FileNotFoundError):
            manager.submit("/nonexistent.config", str(tmp_path / "out"))

    def test_submit_missing_binary_raises(self, manager, dummy_config, tmp_path):
        manager.resbos_bin = "/nonexistent/resbos"
        with pytest.raises(FileNotFoundError):
            manager.submit(dummy_config, str(tmp_path / "out"))

    def test_output_dir_created(self, manager, dummy_config, fake_resbos, tmp_path):
        out = tmp_path / "nested" / "output"
        manager.resbos_bin = fake_resbos
        manager.submit(dummy_config, str(out))
        assert out.exists()


# ── JobManager.get_status ─────────────────────────────────────────────────────

class TestJobManagerStatus:
    def test_job_eventually_done(self, manager, dummy_config, fake_resbos, tmp_path):
        manager.resbos_bin = fake_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        deadline = time.time() + 5
        while time.time() < deadline:
            job = manager.get_job(jid)
            if job.status in (JobStatus.DONE, JobStatus.FAILED):
                break
            time.sleep(0.05)
        assert job.status == JobStatus.DONE

    def test_failed_job_marked_failed(self, manager, dummy_config, failing_resbos, tmp_path):
        manager.resbos_bin = failing_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        deadline = time.time() + 5
        while time.time() < deadline:
            job = manager.get_job(jid)
            if job.status in (JobStatus.DONE, JobStatus.FAILED):
                break
            time.sleep(0.05)
        assert job.status == JobStatus.FAILED

    def test_job_has_started_at(self, manager, dummy_config, fake_resbos, tmp_path):
        manager.resbos_bin = fake_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        job = manager.get_job(jid)
        assert job.started_at is not None


# ── JobManager.cancel ────────────────────────────────────────────────────────

class TestJobManagerCancel:
    def test_cancel_running_job(self, manager, dummy_config, slow_resbos, tmp_path):
        manager.resbos_bin = slow_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        time.sleep(0.1)  # let it start
        manager.cancel(jid)
        deadline = time.time() + 3
        while time.time() < deadline:
            job = manager.get_job(jid)
            if job.status == JobStatus.CANCELLED:
                break
            time.sleep(0.05)
        assert job.status == JobStatus.CANCELLED

    def test_cancel_unknown_job_raises(self, manager):
        with pytest.raises(KeyError):
            manager.cancel("nonexistent-id")

    def test_cancel_already_done_job_raises(self, manager, dummy_config, fake_resbos, tmp_path):
        manager.resbos_bin = fake_resbos
        jid = manager.submit(dummy_config, str(tmp_path / "out"))
        deadline = time.time() + 5
        while time.time() < deadline:
            if manager.get_job(jid).status == JobStatus.DONE:
                break
            time.sleep(0.05)
        with pytest.raises(RuntimeError):
            manager.cancel(jid)
