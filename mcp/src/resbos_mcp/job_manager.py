"""Subprocess lifecycle and persistent job tracking for ResBos2 runs."""
from __future__ import annotations

import json
import os
import signal
import subprocess
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Optional


class JobStatus(str, Enum):
    PENDING   = "pending"
    RUNNING   = "running"
    DONE      = "done"
    FAILED    = "failed"
    CANCELLED = "cancelled"


@dataclass
class Job:
    job_id: str
    config_path: str
    output_dir: str
    status: JobStatus = JobStatus.PENDING
    pid: Optional[int] = None
    started_at: Optional[str] = None
    finished_at: Optional[str] = None

    def to_dict(self) -> dict:
        return {
            "job_id":      self.job_id,
            "config_path": self.config_path,
            "output_dir":  self.output_dir,
            "status":      self.status.value,
            "pid":         self.pid,
            "started_at":  self.started_at,
            "finished_at": self.finished_at,
        }

    @classmethod
    def from_dict(cls, d: dict) -> "Job":
        return cls(
            job_id=d["job_id"],
            config_path=d["config_path"],
            output_dir=d["output_dir"],
            status=JobStatus(d["status"]),
            pid=d.get("pid"),
            started_at=d.get("started_at"),
            finished_at=d.get("finished_at"),
        )


class JobManager:
    """Manages ResBos2 subprocess jobs with persistent state in *state_dir*."""

    def __init__(self, state_dir: str, resbos_bin: str = "resbos"):
        self._state_dir = Path(state_dir)
        self._state_dir.mkdir(parents=True, exist_ok=True)
        self._state_file = self._state_dir / "jobs.json"
        self.resbos_bin = resbos_bin
        # Live process handles keyed by job_id (not persisted)
        self._procs: dict[str, subprocess.Popen] = {}

    # ── Public API ────────────────────────────────────────────────────────────

    def submit(self, config_path: str, output_dir: str) -> str:
        """Launch resbos and return the new job_id."""
        if not Path(config_path).exists():
            raise FileNotFoundError(f"Config file not found: {config_path}")
        if not Path(self.resbos_bin).exists():
            raise FileNotFoundError(f"resbos binary not found: {self.resbos_bin}")

        Path(output_dir).mkdir(parents=True, exist_ok=True)

        job_id = str(uuid.uuid4())
        log_path = Path(output_dir) / "resbos.log"

        with open(log_path, "w") as log_fh:
            proc = subprocess.Popen(
                [self.resbos_bin, "-i", config_path, "-o", output_dir],
                stdout=log_fh,
                stderr=subprocess.STDOUT,
            )

        job = Job(
            job_id=job_id,
            config_path=config_path,
            output_dir=output_dir,
            status=JobStatus.RUNNING,
            pid=proc.pid,
            started_at=_now(),
        )
        self._procs[job_id] = proc
        self._save_job(job)
        return job_id

    def get_job(self, job_id: str) -> Optional[Job]:
        """Return the Job record, refreshing its status from the live process."""
        jobs = self._load_all()
        job = jobs.get(job_id)
        if job is None:
            return None
        self._refresh_status(job)
        self._save_job(job)
        return job

    def list_jobs(self) -> list[Job]:
        """Return all known jobs with refreshed statuses."""
        jobs = self._load_all()
        result = []
        for job in jobs.values():
            self._refresh_status(job)
            self._save_job(job)
            result.append(job)
        return result

    def cancel(self, job_id: str) -> None:
        """Send SIGTERM to the running job and mark it cancelled."""
        jobs = self._load_all()
        if job_id not in jobs:
            raise KeyError(f"Unknown job: {job_id}")
        job = jobs[job_id]
        self._refresh_status(job)
        if job.status != JobStatus.RUNNING:
            raise RuntimeError(
                f"Job {job_id} is not running (status={job.status.value})."
            )
        proc = self._procs.get(job_id)
        if proc is not None:
            try:
                proc.terminate()
                proc.wait(timeout=5)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    proc.kill()
                except ProcessLookupError:
                    pass
        elif job.pid is not None:
            try:
                os.kill(job.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass

        job.status = JobStatus.CANCELLED
        job.finished_at = _now()
        self._save_job(job)

    # ── Internal helpers ──────────────────────────────────────────────────────

    def _refresh_status(self, job: Job) -> None:
        """Poll the live process (if any) and update job.status in place."""
        if job.status not in (JobStatus.RUNNING, JobStatus.PENDING):
            return
        proc = self._procs.get(job.job_id)
        if proc is None:
            return
        retcode = proc.poll()
        if retcode is None:
            job.status = JobStatus.RUNNING
        elif retcode == 0:
            job.status = JobStatus.DONE
            job.finished_at = _now()
        else:
            job.status = JobStatus.FAILED
            job.finished_at = _now()

    def _load_all(self) -> dict[str, Job]:
        if not self._state_file.exists():
            return {}
        try:
            data = json.loads(self._state_file.read_text())
            return {jid: Job.from_dict(d) for jid, d in data.items()}
        except (json.JSONDecodeError, KeyError):
            return {}

    def _save_job(self, job: Job) -> None:
        jobs = self._load_all()
        jobs[job.job_id] = job
        self._state_file.write_text(
            json.dumps({jid: j.to_dict() for jid, j in jobs.items()}, indent=2)
        )


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()
