"""Parse ResBos2 output files: log files and native .txt histograms."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class CrossSectionResult:
    value: float
    uncertainty: float
    units: str = "pb"

    def __str__(self) -> str:
        return f"{self.value:.4g} +/- {self.uncertainty:.4g} {self.units}"


@dataclass
class HistogramData:
    name: str
    bin_edges: list[float]
    values: list[float]
    errors: list[float] = field(default_factory=list)

    @property
    def bin_centers(self) -> list[float]:
        return [
            (self.bin_edges[i] + self.bin_edges[i + 1]) / 2.0
            for i in range(len(self.bin_edges) - 1)
        ]

    def integral(self) -> float:
        total = 0.0
        for i, val in enumerate(self.values):
            width = self.bin_edges[i + 1] - self.bin_edges[i]
            total += val * width
        return total


_XSEC_PATTERN = re.compile(
    r"Total Cross-Section:\s*([\d.eE+\-]+)\s*\+/-\s*([\d.eE+\-]+)"
)


def parse_cross_section(log_path: str) -> CrossSectionResult | None:
    """Search *log_path* for the final cross-section line.

    Returns a CrossSectionResult if found, or None if the run did not complete.
    """
    p = Path(log_path)
    if not p.exists():
        raise FileNotFoundError(f"Log file not found: {log_path}")

    result: CrossSectionResult | None = None
    for line in p.read_text().splitlines():
        m = _XSEC_PATTERN.search(line)
        if m:
            # Keep the last match in case VEGAS logs intermediate estimates
            result = CrossSectionResult(
                value=float(m.group(1)),
                uncertainty=float(m.group(2)),
            )
    return result


def parse_histogram_file(path: str) -> HistogramData:
    """Parse a native ResBos2 .txt histogram file.

    Supports both the two-column format (edges + value) and the three-column
    format (edges + value + error) written by Histogram::Save(filename).
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Histogram file not found: {path}")

    lines = p.read_text().splitlines()
    if not lines:
        raise ValueError(f"Histogram file is empty: {path}")

    name = lines[0].strip()

    bin_edges: list[float] = []
    values: list[float] = []
    errors: list[float] = []

    for line in lines[2:]:  # skip name line and header row
        stripped = line.strip()
        if not stripped:
            continue

        # Columns are separated by one or more tabs
        parts = [col for col in stripped.split("\t") if col.strip()]

        edge_part = parts[0].strip()
        lo, hi = _split_edge(edge_part)

        if not bin_edges:
            bin_edges.append(lo)
        bin_edges.append(hi)

        values.append(float(parts[1].strip()))
        errors.append(float(parts[2].strip()) if len(parts) >= 3 else 0.0)

    return HistogramData(name=name, bin_edges=bin_edges, values=values, errors=errors)


def _split_edge(edge: str) -> tuple[float, float]:
    """Split a bin-edge string like '10.0-20.0' or '-5.0-0.0' into (lo, hi)."""
    # Find the '-' that separates lo from hi: it is the one that is not at
    # position 0 and not immediately after 'e'/'E' (scientific notation).
    for i in range(1, len(edge)):
        if edge[i] == "-" and edge[i - 1] not in ("e", "E"):
            lo = float(edge[:i])
            hi = float(edge[i + 1:])
            return lo, hi
    raise ValueError(f"Cannot parse bin edge: '{edge}'")
