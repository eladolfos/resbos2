"""Named starting-point configurations for common physics scenarios."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from resbos_mcp.config_builder import build_config


@dataclass
class Preset:
    description: str
    params: dict[str, Any]


PRESETS: dict[str, Preset] = {
    "lhc_z_8tev": Preset(
        description=(
            "Drell-Yan Z/γ* production at the LHC Run 1 (√s = 8 TeV, pp). "
            "Z-peak mass window 66–116 GeV. Standard BLNY non-perturbative function."
        ),
        params=dict(
            Process="DrellYan",
            beam="pp",
            ECM=8000.0,
            XSec="Total",
            qMin=66.0,
            qMax=116.0,
            PDF="CT14nnlo",
        ),
    ),
    "lhc_z_13tev": Preset(
        description=(
            "Drell-Yan Z/γ* production at the LHC Run 2 (√s = 13 TeV, pp). "
            "Z-peak mass window 66–116 GeV."
        ),
        params=dict(
            Process="DrellYan",
            beam="pp",
            ECM=13000.0,
            XSec="Total",
            qMin=66.0,
            qMax=116.0,
            PDF="CT14nnlo",
        ),
    ),
    "tevatron_z": Preset(
        description=(
            "Drell-Yan Z/γ* production at the Tevatron (√s = 1.96 TeV, pp̄). "
            "Z-peak mass window 66–116 GeV."
        ),
        params=dict(
            Process="DrellYan",
            beam="ppbar",
            ECM=1960.0,
            XSec="Total",
            qMin=66.0,
            qMax=116.0,
            PDF="CT14nnlo",
        ),
    ),
    "lhc_w_13tev": Preset(
        description=(
            "W+ boson production at the LHC Run 2 (√s = 13 TeV, pp). "
            "Change Process to WMinus for W⁻."
        ),
        params=dict(
            Process="WPlus",
            beam="pp",
            ECM=13000.0,
            XSec="Total",
            qMin=60.0,
            qMax=120.0,
            PDF="CT14nnlo",
            CKM=True,
        ),
    ),
    "lhc_higgs_13tev": Preset(
        description=(
            "Higgs boson production via gluon fusion at the LHC Run 2 "
            "(√s = 13 TeV, pp). Decay channel H→γγ."
        ),
        params=dict(
            Process="Higgs",
            beam="pp",
            ECM=13000.0,
            XSec="Total",
            HiggsDecay="AA",
            qMin=120.0,
            qMax=130.0,
            PDF="CT14nnlo",
        ),
    ),
}


def apply_preset(
    name: str,
    *,
    statistics: str = "normal",
    output_path: str | None = None,
    **extra_overrides: Any,
) -> str:
    """Build a config string from a named preset, optionally writing it to disk."""
    if name not in PRESETS:
        raise KeyError(f"Unknown preset '{name}'. Available: {list(PRESETS)}")
    preset = PRESETS[name]
    merged = {**preset.params, **extra_overrides}
    return build_config(statistics=statistics, output_path=output_path, **merged)
