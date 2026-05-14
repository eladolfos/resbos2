"""Build and validate ResBos2 configuration files from plain-language inputs."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from resbos_mcp.parameter_catalog import CATALOG, validate_value


class ConfigError(ValueError):
    """Raised when supplied configuration values are invalid."""


STATISTICS_PRESETS: dict[str, dict[str, int]] = {
    "test":    {"itmax1": 2,  "ncall1": 1_000,   "itmax2": 2,  "ncall2": 1_000},
    "fast":    {"itmax1": 5,  "ncall1": 5_000,   "itmax2": 5,  "ncall2": 5_000},
    "normal":  {"itmax1": 10, "ncall1": 10_000,  "itmax2": 10, "ncall2": 10_000},
    "precise": {"itmax1": 10, "ncall1": 50_000,  "itmax2": 20, "ncall2": 100_000},
}

_REQUIRED_KEYS = {"Process", "XSec", "mode", "ECM", "beam", "PDF"}

_SECTION_ORDER = [
    ("Running Mode Info", ["mode", "XSec"]),
    ("VEGAS Parameters",  ["itmax1", "ncall1", "itmax2", "ncall2", "iSeed"]),
    ("Process Info",      ["beam", "ECM", "Process", "CKM", "HiggsDecay",
                           "PDF", "iSet", "KinematicCorrection"]),
    ("Resummation Parameters", ["scheme", "AOrder", "BOrder", "COrder", "HOrder",
                                "C1", "C2", "C3"]),
    ("Non-Perturbative Function", ["NonPert", "bMax", "Q0", "ngag", "g"]),
    ("Fixed-Order / Asymptotic",  ["PertOrder", "AsymOrder", "DeltaSigmaOrder",
                                   "scale", "muF", "muR"]),
    ("Electroweak Inputs",        ["EWMassScheme", "EWInputs",
                                   "mZ", "gamZ", "mW", "gamW",
                                   "mH", "gamH", "mT", "gamT",
                                   "mu", "md", "ms", "mc", "mb",
                                   "GF", "AlphaEMOrder", "AlphaEM0",
                                   "AlphaEMMZ", "sinw2"]),
    ("Phase-Space Cuts",          ["qMin", "qMax", "qtMin", "qtMax",
                                   "yMin", "yMax",
                                   "ptlMin", "ptlMax", "ylMin", "ylMax",
                                   "METMin", "METMax",
                                   "drllMin", "drllMax",
                                   "ptl1Min", "ptl2Min", "ptl1Max", "ptl2Max"]),
    ("Output / Performance",      ["HistogramMode", "WriteEvent",
                                   "nThreads", "GridGen"]),
]

_OUTPUT_DIR_KEY = "# output_dir"


def build_config(
    *,
    statistics: str = "normal",
    mass_window_gev: tuple[float, float] | None = None,
    output_dir: str | None = None,
    output_path: str | None = None,
    **overrides: Any,
) -> str:
    """Return a resbos.config string, optionally writing it to *output_path*.

    Parameters
    ----------
    statistics:
        One of 'test', 'fast', 'normal', 'precise'.  Sets VEGAS iteration counts.
    mass_window_gev:
        (qMin, qMax) tuple in GeV.  Overrides the default Z-peak window.
    output_dir:
        Directory where resbos will write its output files.  Stored as a comment.
    output_path:
        If given, write the config text to this file path.
    **overrides:
        Any catalog key → value to override the defaults.
    """
    if statistics not in STATISTICS_PRESETS:
        raise ConfigError(
            f"Unknown statistics level '{statistics}'. "
            f"Valid choices: {list(STATISTICS_PRESETS)}"
        )

    if mass_window_gev is not None:
        lo, hi = mass_window_gev
        if lo >= hi:
            raise ConfigError(
                f"mass_window_gev must be (min, max) with min < max, got ({lo}, {hi})."
            )
        overrides["qMin"] = lo
        overrides["qMax"] = hi

    # Validate all overrides against the catalog before building anything
    for key, val in overrides.items():
        ok, msg = validate_value(key, val)
        if not ok:
            raise ConfigError(msg)

    # Assemble the final parameter map: defaults → stats preset → overrides
    params: dict[str, Any] = {k: v.default for k, v in CATALOG.items()}
    params.update(STATISTICS_PRESETS[statistics])
    params.update(overrides)

    lines: list[str] = ["# ResBos2 Configuration File", "Version = 2.0.1", ""]

    if output_dir is not None:
        lines += [f"{_OUTPUT_DIR_KEY} = {output_dir}", ""]

    seen: set[str] = set()
    for section_title, keys in _SECTION_ORDER:
        lines.append(f"# {'─' * (len(section_title) + 2)}")
        lines.append(f"# {section_title}")
        lines.append(f"# {'─' * (len(section_title) + 2)}")
        for key in keys:
            if key in params:
                val = params[key]
                lines.append(f"{key} = {_fmt(val)}")
                seen.add(key)
        lines.append("")

    # Any catalog keys not covered by the section layout
    leftover = [k for k in params if k not in seen]
    if leftover:
        lines.append("# Additional Parameters")
        for key in leftover:
            lines.append(f"{key} = {_fmt(params[key])}")
        lines.append("")

    content = "\n".join(lines)

    if output_path is not None:
        Path(output_path).write_text(content)

    return content


def validate_config_file(path: str) -> list[str]:
    """Parse *path* and return a list of human-readable issue strings.

    Returns an empty list if the config is valid.
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Config file not found: {path}")

    raw = _parse_config(p.read_text())
    issues: list[str] = []

    # Check for required keys
    for key in _REQUIRED_KEYS:
        if key not in raw:
            issues.append(f"Required parameter '{key}' is missing.")

    # Validate each present key against the catalog
    for key, str_val in raw.items():
        if key not in CATALOG:
            continue  # unknown keys are silently ignored (forward-compat)
        param = CATALOG[key]
        try:
            typed_val = _coerce(str_val, param.type)
        except (ValueError, TypeError):
            issues.append(
                f"Parameter '{key}' = '{str_val}' cannot be parsed as {param.type.__name__}."
            )
            continue
        ok, msg = validate_value(key, typed_val)
        if not ok:
            issues.append(msg)

    return issues


# ── helpers ───────────────────────────────────────────────────────────────────

def _fmt(val: Any) -> str:
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, float):
        formatted = f"{val:g}"
        # Preserve the decimal point so the config is unambiguously a float
        if "." not in formatted and "e" not in formatted:
            formatted += ".0"
        return formatted
    return str(val)


def _parse_config(text: str) -> dict[str, str]:
    """Parse key = value lines from a config file, ignoring comments."""
    result: dict[str, str] = {}
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if "=" in stripped:
            key, _, val = stripped.partition("=")
            result[key.strip()] = val.strip()
    return result


def _coerce(val: str, typ: type) -> Any:
    if typ is bool:
        if val.lower() in ("true", "1", "yes"):
            return True
        if val.lower() in ("false", "0", "no"):
            return False
        raise ValueError(f"Cannot coerce '{val}' to bool")
    if typ is float:
        return float(val)
    if typ is int:
        return int(val)
    return val  # str passthrough
