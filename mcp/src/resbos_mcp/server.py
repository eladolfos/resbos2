"""ResBos2 MCP server — exposes physics calculation tools via the MCP protocol."""
from __future__ import annotations

import os
import textwrap
import time
from pathlib import Path
from typing import Optional

from mcp.server.fastmcp import FastMCP

from resbos_mcp.config_builder import ConfigError, build_config, validate_config_file
from resbos_mcp.job_manager import JobManager, JobStatus
from resbos_mcp.parameter_catalog import CATALOG
from resbos_mcp.presets import PRESETS, apply_preset
from resbos_mcp.result_parser import parse_cross_section, parse_histogram_file

mcp = FastMCP("ResBos2")

# Default paths — overridable via environment variables
_DEFAULT_RESBOS_BIN = os.environ.get("RESBOS_BIN", "resbos")
_DEFAULT_STATE_DIR = os.environ.get(
    "RESBOS_STATE_DIR", str(Path.home() / ".resbos_mcp")
)


# ── Read-only information tools ───────────────────────────────────────────────


@mcp.tool()
def list_processes() -> str:
    """List all available physics processes with plain-language descriptions."""
    param = CATALOG["Process"]
    lines = ["Available physics processes:\n"]
    for choice in param.choices:
        lines.append(f"  {choice}")
    lines.append(f"\n{param.description}")
    return "\n".join(lines)


@mcp.tool()
def list_calculation_modes() -> str:
    """List all XSec calculation modes with plain-language descriptions."""
    param = CATALOG["XSec"]
    lines = ["Available calculation modes (XSec parameter):\n"]
    for choice in param.choices:
        lines.append(f"  {choice}")
    lines.append(f"\n{param.description}")
    return "\n".join(lines)


@mcp.tool()
def list_presets() -> str:
    """List named preset configurations for common physics scenarios."""
    lines = ["Available presets:\n"]
    for name, preset in PRESETS.items():
        lines.append(f"  {name}")
        lines.append(f"    {preset.description}\n")
    return "\n".join(lines)


@mcp.tool()
def explain_parameter(name: str) -> str:
    """Return a plain-language explanation of a ResBos2 configuration parameter.

    Args:
        name: The parameter key as it appears in resbos.config (e.g. 'ECM', 'XSec').
    """
    if name not in CATALOG:
        return f"Unknown parameter '{name}'. Use validate_config to check your config file."
    param = CATALOG[name]
    parts = [
        f"Parameter: {name}",
        f"Type: {param.type.__name__}",
        f"Default: {param.default}",
        f"\n{param.description}",
    ]
    if param.choices:
        parts.append(f"\nValid choices: {', '.join(str(c) for c in param.choices)}")
    if param.min_val is not None:
        parts.append(f"Range: {param.min_val} – {param.max_val}")
    return "\n".join(parts)


# ── Configuration tools ───────────────────────────────────────────────────────


@mcp.tool()
def create_config(
    output_dir: str,
    preset: Optional[str] = None,
    statistics: str = "normal",
    Process: Optional[str] = None,
    beam: Optional[str] = None,
    ECM: Optional[float] = None,
    XSec: Optional[str] = None,
    mass_window_min: Optional[float] = None,
    mass_window_max: Optional[float] = None,
) -> str:
    """Create a resbos.config file and return its contents.

    Args:
        output_dir: Directory where the config file will be written.
        preset: Optional named preset (e.g. 'lhc_z_13tev'). Overrides defaults.
        statistics: 'test', 'fast', 'normal', or 'precise'.
        Process: Physics process (e.g. 'DrellYan', 'Higgs', 'WPlus').
        beam: 'pp' for LHC, 'ppbar' for Tevatron.
        ECM: Center-of-mass energy in GeV (e.g. 13000).
        XSec: Calculation type (e.g. 'Total', 'Resummation').
        mass_window_min: Lower invariant mass cut in GeV.
        mass_window_max: Upper invariant mass cut in GeV.
    """
    output_path = str(Path(output_dir) / "resbos.config")
    overrides = {k: v for k, v in dict(
        Process=Process, beam=beam, ECM=ECM, XSec=XSec
    ).items() if v is not None}

    mass_window = None
    if mass_window_min is not None and mass_window_max is not None:
        mass_window = (mass_window_min, mass_window_max)

    try:
        if preset is not None:
            if preset not in PRESETS:
                return f"Error: Unknown preset '{preset}'. Available: {list(PRESETS)}"
            return apply_preset(
                preset,
                statistics=statistics,
                output_path=output_path,
                output_dir=output_dir,
                **({k: v for k, v in overrides.items()}),
            )
        return build_config(
            statistics=statistics,
            mass_window_gev=mass_window,
            output_dir=output_dir,
            output_path=output_path,
            **overrides,
        )
    except ConfigError as e:
        return f"Error: Invalid configuration — {e}"


@mcp.tool()
def validate_config(config_path: str) -> str:
    """Validate a resbos.config file and report any issues.

    Args:
        config_path: Absolute path to the config file.
    """
    try:
        issues = validate_config_file(config_path)
    except FileNotFoundError:
        return f"Error: Config file not found at '{config_path}'."
    if not issues:
        return "Config is valid — no issues found."
    return "Issues found:\n" + "\n".join(f"  • {i}" for i in issues)


# ── Execution tools ───────────────────────────────────────────────────────────


@mcp.tool()
def run_calculation(
    config_path: str,
    output_dir: str,
    resbos_bin: str = _DEFAULT_RESBOS_BIN,
    state_dir: str = _DEFAULT_STATE_DIR,
) -> str:
    """Launch a ResBos2 calculation and return a job ID for tracking.

    Args:
        config_path: Path to the resbos.config file.
        output_dir: Directory where outputs (histograms, log) will be written.
        resbos_bin: Path to the resbos executable.
        state_dir: Directory for job state persistence (default: ~/.resbos_mcp).
    """
    mgr = JobManager(state_dir=state_dir, resbos_bin=resbos_bin)
    try:
        job_id = mgr.submit(config_path, output_dir)
    except FileNotFoundError as e:
        return f"Error: {e}"
    return (
        f"Job submitted successfully.\n"
        f"Job ID: {job_id}\n"
        f"Output directory: {output_dir}\n"
        f"Use get_job_status('{job_id}') to check progress."
    )


@mcp.tool()
def get_job_status(
    job_id: str,
    state_dir: str = _DEFAULT_STATE_DIR,
) -> str:
    """Return the current status and recent log output for a job.

    Args:
        job_id: The job ID returned by run_calculation.
        state_dir: Directory for job state persistence.
    """
    mgr = JobManager(state_dir=state_dir)
    job = mgr.get_job(job_id)
    if job is None:
        return f"Error: Job '{job_id}' not found."

    lines = [
        f"Job ID:    {job.job_id}",
        f"Status:    {job.status.value}",
        f"Started:   {job.started_at or 'N/A'}",
        f"Finished:  {job.finished_at or 'still running'}",
        f"Output:    {job.output_dir}",
    ]

    log_path = Path(job.output_dir) / "resbos.log"
    if log_path.exists():
        tail = log_path.read_text().splitlines()[-20:]
        lines.append("\nRecent log output:")
        lines.extend(f"  {l}" for l in tail)

    return "\n".join(lines)


@mcp.tool()
def get_cross_section(
    job_id: str,
    state_dir: str = _DEFAULT_STATE_DIR,
) -> str:
    """Return the final cross-section result for a completed job.

    Args:
        job_id: The job ID returned by run_calculation.
        state_dir: Directory for job state persistence.
    """
    mgr = JobManager(state_dir=state_dir)
    job = mgr.get_job(job_id)
    if job is None:
        return f"Error: Job '{job_id}' not found."

    log_path = Path(job.output_dir) / "resbos.log"
    if not log_path.exists():
        return f"Error: Log file not found at '{log_path}'."

    try:
        result = parse_cross_section(str(log_path))
    except FileNotFoundError:
        return f"Error: Log file not found at '{log_path}'."

    if result is None:
        return (
            f"No cross-section result found in the log. "
            f"Job status is '{job.status.value}'. "
            f"The run may not have completed successfully."
        )
    return (
        f"Cross-section result:\n"
        f"  {result}\n\n"
        f"Process: {job.config_path}\n"
        f"Output:  {job.output_dir}"
    )


@mcp.tool()
def read_histogram(histogram_path: str) -> str:
    """Read and summarise a ResBos2 native (.txt) histogram file.

    Args:
        histogram_path: Path to the histogram .txt file.
    """
    try:
        hist = parse_histogram_file(histogram_path)
    except FileNotFoundError:
        return f"Error: Histogram file not found at '{histogram_path}'."
    except Exception as e:
        return f"Error reading histogram: {e}"

    lines = [
        f"Histogram: {hist.name}",
        f"Bins:      {len(hist.values)}",
        f"Range:     {hist.bin_edges[0]:.4g} – {hist.bin_edges[-1]:.4g}",
        f"Integral:  {hist.integral():.6g}",
        "",
        f"{'Bin centre':>14}  {'Value':>14}  {'Error':>14}",
        "-" * 46,
    ]
    for c, v, e in zip(hist.bin_centers, hist.values, hist.errors):
        lines.append(f"{c:>14.4g}  {v:>14.6g}  {e:>14.6g}")
    return "\n".join(lines)


@mcp.tool()
def cancel_job(
    job_id: str,
    state_dir: str = _DEFAULT_STATE_DIR,
) -> str:
    """Cancel a running ResBos2 job.

    Args:
        job_id: The job ID returned by run_calculation.
        state_dir: Directory for job state persistence.
    """
    mgr = JobManager(state_dir=state_dir)
    try:
        mgr.cancel(job_id)
    except KeyError:
        return f"Error: Job '{job_id}' not found."
    except RuntimeError as e:
        return f"Error: {e}"
    return f"Job '{job_id}' has been cancelled."


# ── Entry point ───────────────────────────────────────────────────────────────


def main() -> None:
    mcp.run()


if __name__ == "__main__":
    main()
