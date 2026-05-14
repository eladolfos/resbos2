"""Authoritative metadata for every ResBos2 config parameter."""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Any


@dataclass
class ParameterInfo:
    type: type
    default: Any
    description: str
    choices: list[str] = field(default_factory=list)
    min_val: float | None = None
    max_val: float | None = None


CATALOG: dict[str, ParameterInfo] = {
    # ── Run mode ──────────────────────────────────────────────────────────────
    "mode": ParameterInfo(
        type=str,
        default="MCFull",
        choices=["MCFull", "GridGen"],
        description=(
            "MCFull performs the full phase-space Monte Carlo integration. "
            "GridGen pre-computes interpolation grids to speed up subsequent runs."
        ),
    ),
    "XSec": ParameterInfo(
        type=str,
        default="Total",
        choices=["Resummation", "Asymptotic", "DeltaSigma",
                 "FixedOrder", "YTerm", "WmA", "Total"],
        description=(
            "Which part of the cross-section to compute. "
            "Total (resummed + Y-term) is the physically complete result and the "
            "right choice for almost all users. "
            "Resummation gives only the soft/collinear-resummed piece; "
            "YTerm is the matching correction between fixed-order and asymptotic."
        ),
    ),
    # ── VEGAS integration ─────────────────────────────────────────────────────
    "itmax1": ParameterInfo(
        type=int, default=10, min_val=1, max_val=100,
        description="Number of VEGAS iterations in the warm-up phase.",
    ),
    "ncall1": ParameterInfo(
        type=int, default=10000, min_val=100, max_val=10_000_000,
        description="Function evaluations per iteration during the VEGAS warm-up.",
    ),
    "itmax2": ParameterInfo(
        type=int, default=10, min_val=1, max_val=100,
        description="Number of VEGAS iterations in the final integration phase.",
    ),
    "ncall2": ParameterInfo(
        type=int, default=10000, min_val=100, max_val=10_000_000,
        description="Function evaluations per iteration during the final VEGAS run.",
    ),
    "iSeed": ParameterInfo(
        type=int, default=6270355, min_val=-1, max_val=2**31 - 1,
        description="Random seed. Use -1 to pick a random seed at runtime.",
    ),
    # ── Collider / beam ───────────────────────────────────────────────────────
    "beam": ParameterInfo(
        type=str, default="pp", choices=["pp", "ppbar"],
        description="Collider beam type. pp for the LHC; ppbar for the Tevatron.",
    ),
    "ECM": ParameterInfo(
        type=float, default=8000.0, min_val=100.0, max_val=1_000_000.0,
        description=(
            "Center-of-mass energy in GeV. "
            "LHC Run 2 = 13000, LHC Run 1 = 8000, Tevatron = 1960."
        ),
    ),
    # ── Physics process ───────────────────────────────────────────────────────
    "Process": ParameterInfo(
        type=str,
        default="DrellYan",
        choices=["DrellYan", "ZU", "ZD", "Z0", "A0",
                 "WPlus", "WMinus", "Higgs", "ZZ", "AA", "HJ"],
        description=(
            "Physics process to calculate. "
            "DrellYan: full Z/γ* Drell-Yan (Z+γ with interference). "
            "ZU/ZD: Drell-Yan with only up-type / down-type quarks. "
            "Z0: pure Z boson (no photon). A0: pure photon. "
            "WPlus/WMinus: W boson production. "
            "Higgs: gg→H. ZZ/AA: diboson. HJ: Higgs + jet."
        ),
    ),
    "CKM": ParameterInfo(
        type=bool, default=True,
        description="Include CKM matrix mixing for W-boson processes.",
    ),
    "HiggsDecay": ParameterInfo(
        type=str, default="AA",
        choices=["AA", "bb", "WW", "ZZ", "tautau", "mumu"],
        description="Higgs boson decay channel (only used when Process = Higgs).",
    ),
    "PDF": ParameterInfo(
        type=str, default="CT14nnlo",
        description=(
            "LHAPDF PDF set name. Common choices: CT14nnlo, MSHT20nnlo_as118, "
            "PDF4LHC21_40. Must be installed in your LHAPDF data directory."
        ),
    ),
    "iSet": ParameterInfo(
        type=int, default=0, min_val=0, max_val=10000,
        description="PDF member index. 0 is the central value.",
    ),
    "KinematicCorrection": ParameterInfo(
        type=bool, default=False,
        description="Apply kinematic corrections to the phase space generation.",
    ),
    # ── Resummation parameters ────────────────────────────────────────────────
    "scheme": ParameterInfo(
        type=str, default="CSS", choices=["CSS", "CFG"],
        description=(
            "Resummation scheme. CSS (Collins-Soper-Sterman) is the standard choice. "
            "CFG (Catani-Marchesini-Webber-style) is an alternative formulation."
        ),
    ),
    "AOrder": ParameterInfo(
        type=int, default=4, min_val=1, max_val=4,
        description="Perturbative order of the A (cusp anomalous dimension) coefficient.",
    ),
    "BOrder": ParameterInfo(
        type=int, default=3, min_val=1, max_val=3,
        description="Perturbative order of the B (Collins-Soper) coefficient.",
    ),
    "COrder": ParameterInfo(
        type=int, default=2, min_val=1, max_val=2,
        description="Perturbative order of the C (hard-collinear) coefficient.",
    ),
    "HOrder": ParameterInfo(
        type=int, default=2, min_val=1, max_val=2,
        description="Perturbative order of the hard (H) coefficient.",
    ),
    "C1": ParameterInfo(
        type=float, default=1.0, min_val=0.1, max_val=10.0,
        description="Scale factor C1 multiplying the resummation scale b0/b.",
    ),
    "C2": ParameterInfo(
        type=float, default=1.0, min_val=0.1, max_val=10.0,
        description="Scale factor C2 multiplying the hard scale Q.",
    ),
    "C3": ParameterInfo(
        type=float, default=1.0, min_val=0.1, max_val=10.0,
        description="Scale factor C3 multiplying the factorization scale.",
    ),
    # ── Non-perturbative function ─────────────────────────────────────────────
    "NonPert": ParameterInfo(
        type=str,
        default="BLNY",
        choices=["BLNY", "SIYY", "SIYYgy", "IY", "IY1", "IY2", "IY6",
                 "Gaussian", "TMD", "None"],
        description=(
            "Non-perturbative Sudakov form factor model. "
            "BLNY (Brock-Landry-Nadolsky-Yuan) is the standard default. "
            "None disables the non-perturbative contribution entirely."
        ),
    ),
    "bMax": ParameterInfo(
        type=float, default=1.5, min_val=0.1, max_val=10.0,
        description="Maximum b value (GeV⁻¹) in the CSS b* prescription.",
    ),
    "Q0": ParameterInfo(
        type=float, default=1.55, min_val=0.5, max_val=10.0,
        description="Infrared matching scale Q0 in GeV for the non-perturbative function.",
    ),
    "ngag": ParameterInfo(
        type=int, default=1, min_val=1, max_val=10,
        description="Number of non-perturbative g parameters.",
    ),
    "g": ParameterInfo(
        type=str, default="0.181, 0.167, 0.003",
        description=(
            "Comma-separated non-perturbative g parameters for the chosen NonPert model."
        ),
    ),
    # ── Fixed-order / asymptotic ──────────────────────────────────────────────
    "PertOrder": ParameterInfo(
        type=int, default=1, min_val=0, max_val=2,
        description="Perturbative order of the fixed-order calculation (0=LO, 1=NLO, 2=NNLO).",
    ),
    "AsymOrder": ParameterInfo(
        type=int, default=2, min_val=1, max_val=2,
        description="Order of the asymptotic expansion matched to the resummed result.",
    ),
    "DeltaSigmaOrder": ParameterInfo(
        type=int, default=2, min_val=1, max_val=2,
        description="Order of the DeltaSigma (integrated asymptotic) piece.",
    ),
    "scale": ParameterInfo(
        type=str, default="MT", choices=["MT", "Q"],
        description="Central scale choice: MT uses the transverse mass; Q uses the boson mass.",
    ),
    "muF": ParameterInfo(
        type=float, default=1.0, min_val=0.1, max_val=10.0,
        description="Factorization scale multiplier relative to the central scale.",
    ),
    "muR": ParameterInfo(
        type=float, default=1.0, min_val=0.1, max_val=10.0,
        description="Renormalization scale multiplier relative to the central scale.",
    ),
    # ── Electroweak inputs ────────────────────────────────────────────────────
    "EWMassScheme": ParameterInfo(
        type=str, default="OnShell", choices=["OnShell", "PoleScheme", "ComplexMass"],
        description="Electroweak mass renormalization scheme.",
    ),
    "EWInputs": ParameterInfo(
        type=str,
        default="GFMWMZ",
        choices=["GFMWMZ", "AMWMZ", "ASWMZ", "ASWGF", "AGFMZ",
                 "EMWMZ", "ESWMZ", "ESWGF"],
        description=(
            "Electroweak input parameter scheme. GFMWMZ (Fermi constant + MW + MZ) "
            "is the standard choice."
        ),
    ),
    "mZ": ParameterInfo(
        type=float, default=91.18998, min_val=80.0, max_val=100.0,
        description="Z boson mass in GeV.",
    ),
    "gamZ": ParameterInfo(
        type=float, default=2.421322, min_val=0.0, max_val=10.0,
        description="Z boson decay width in GeV.",
    ),
    "mW": ParameterInfo(
        type=float, default=80.385, min_val=70.0, max_val=90.0,
        description="W boson mass in GeV.",
    ),
    "gamW": ParameterInfo(
        type=float, default=2.035, min_val=0.0, max_val=10.0,
        description="W boson decay width in GeV.",
    ),
    "mH": ParameterInfo(
        type=float, default=125.0, min_val=100.0, max_val=200.0,
        description="Higgs boson mass in GeV.",
    ),
    "gamH": ParameterInfo(
        type=float, default=0.004, min_val=0.0, max_val=1.0,
        description="Higgs boson decay width in GeV.",
    ),
    "mT": ParameterInfo(
        type=float, default=173.5, min_val=150.0, max_val=200.0,
        description="Top quark mass in GeV.",
    ),
    "gamT": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=5.0,
        description="Top quark width in GeV (0 = stable top approximation).",
    ),
    "mu": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=1.0,
        description="Up quark mass in GeV.",
    ),
    "md": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=1.0,
        description="Down quark mass in GeV.",
    ),
    "ms": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=1.0,
        description="Strange quark mass in GeV.",
    ),
    "mc": ParameterInfo(
        type=float, default=1.3, min_val=0.0, max_val=5.0,
        description="Charm quark mass in GeV.",
    ),
    "mb": ParameterInfo(
        type=float, default=4.75, min_val=0.0, max_val=10.0,
        description="Bottom quark mass in GeV.",
    ),
    "GF": ParameterInfo(
        type=float, default=1.1663787e-5, min_val=0.0, max_val=1e-4,
        description="Fermi constant GF in GeV⁻².",
    ),
    "AlphaEMOrder": ParameterInfo(
        type=int, default=1, min_val=0, max_val=2,
        description="Order of alpha_EM running (0=fixed, 1=one-loop, 2=two-loop).",
    ),
    "AlphaEM0": ParameterInfo(
        type=float, default=0.00729735, min_val=0.0, max_val=0.02,
        description="Fine structure constant at q²=0.",
    ),
    "AlphaEMMZ": ParameterInfo(
        type=float, default=0.007763340902, min_val=0.0, max_val=0.02,
        description="Fine structure constant evaluated at the Z mass.",
    ),
    "sinw2": ParameterInfo(
        type=float, default=0.2223, min_val=0.0, max_val=1.0,
        description="Weak mixing angle sin²(θ_W).",
    ),
    # ── Phase-space cuts ──────────────────────────────────────────────────────
    "qMin": ParameterInfo(
        type=float, default=66.0, min_val=0.0, max_val=14000.0,
        description="Minimum invariant mass of the final-state boson/dilepton system in GeV.",
    ),
    "qMax": ParameterInfo(
        type=float, default=116.0, min_val=0.0, max_val=14000.0,
        description="Maximum invariant mass of the final-state boson/dilepton system in GeV. -1 = no cut.",
    ),
    "qtMin": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=14000.0,
        description="Minimum transverse momentum of the boson in GeV.",
    ),
    "qtMax": ParameterInfo(
        type=float, default=600.0, min_val=0.0, max_val=14000.0,
        description="Maximum transverse momentum of the boson in GeV. -1 = no cut.",
    ),
    "yMin": ParameterInfo(
        type=float, default=-5.0, min_val=-15.0, max_val=0.0,
        description="Minimum rapidity of the boson.",
    ),
    "yMax": ParameterInfo(
        type=float, default=5.0, min_val=0.0, max_val=15.0,
        description="Maximum rapidity of the boson.",
    ),
    "ptlMin": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=14000.0,
        description="Minimum lepton pT in GeV.",
    ),
    "ptlMax": ParameterInfo(
        type=float, default=-1.0, min_val=-1.0, max_val=14000.0,
        description="Maximum lepton pT in GeV. -1 = no cut.",
    ),
    "ylMin": ParameterInfo(
        type=float, default=-10.0, min_val=-15.0, max_val=0.0,
        description="Minimum lepton rapidity.",
    ),
    "ylMax": ParameterInfo(
        type=float, default=10.0, min_val=0.0, max_val=15.0,
        description="Maximum lepton rapidity.",
    ),
    "METMin": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=14000.0,
        description="Minimum missing transverse energy (MET) in GeV.",
    ),
    "METMax": ParameterInfo(
        type=float, default=-1.0, min_val=-1.0, max_val=14000.0,
        description="Maximum missing transverse energy in GeV. -1 = no cut.",
    ),
    "drllMin": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=10.0,
        description="Minimum ΔR separation between the two leptons.",
    ),
    "drllMax": ParameterInfo(
        type=float, default=-1.0, min_val=-1.0, max_val=10.0,
        description="Maximum ΔR separation between the two leptons. -1 = no cut.",
    ),
    "ptl1Min": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=14000.0,
        description="Minimum pT of the leading (hardest) lepton in GeV.",
    ),
    "ptl2Min": ParameterInfo(
        type=float, default=0.0, min_val=0.0, max_val=14000.0,
        description="Minimum pT of the sub-leading lepton in GeV.",
    ),
    "ptl1Max": ParameterInfo(
        type=float, default=-1.0, min_val=-1.0, max_val=14000.0,
        description="Maximum pT of the leading lepton in GeV. -1 = no cut.",
    ),
    "ptl2Max": ParameterInfo(
        type=float, default=-1.0, min_val=-1.0, max_val=14000.0,
        description="Maximum pT of the sub-leading lepton in GeV. -1 = no cut.",
    ),
    # ── Output / performance ──────────────────────────────────────────────────
    "HistogramMode": ParameterInfo(
        type=str, default="BuiltIn", choices=["BuiltIn", "YODA", "ROOT"],
        description=(
            "Histogram output format. BuiltIn writes plain .txt files. "
            "YODA and ROOT require those libraries to be compiled in."
        ),
    ),
    "WriteEvent": ParameterInfo(
        type=bool, default=False,
        description="Write generated events to an LHE file for use with external programs.",
    ),
    "nThreads": ParameterInfo(
        type=int, default=1, min_val=1, max_val=256,
        description="Number of CPU threads for parallel evaluation.",
    ),
    "GridGen": ParameterInfo(
        type=bool, default=True,
        description=(
            "Generate and save interpolation grids. Grids speed up subsequent runs "
            "by replacing the b-space integral with a fast interpolation."
        ),
    ),
}


def validate_value(key: str, value: Any) -> tuple[bool, str]:
    """Return (True, '') if value is valid for key, else (False, reason)."""
    if key not in CATALOG:
        return False, f"Unknown parameter '{key}'."
    param = CATALOG[key]

    if not isinstance(value, param.type):
        return False, (
            f"Parameter '{key}' expects type {param.type.__name__}, "
            f"got {type(value).__name__}."
        )

    if param.choices and value not in param.choices:
        return False, (
            f"'{value}' is not a valid value for '{key}'. "
            f"Valid choices: {param.choices}."
        )

    if param.min_val is not None and isinstance(value, (int, float)):
        if value < param.min_val:
            return False, (
                f"Value {value} is below the minimum {param.min_val} for '{key}'."
            )

    if param.max_val is not None and isinstance(value, (int, float)):
        if value > param.max_val:
            return False, (
                f"Value {value} exceeds the maximum {param.max_val} for '{key}'."
            )

    return True, ""
