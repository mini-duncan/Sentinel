"""Orchestration: run the full developability panel on an Fv and produce a
report dict (JSON-serialisable) that the web viewer renders.

Flagging is percentile-based against the reference panel. Each scored axis is
mapped to green / amber / red, combined with the liability burden into an overall
0-100 developability score and a plain-language risk summary.
"""
from __future__ import annotations

from dataclasses import asdict
from typing import Dict, List, Optional

from .numbering import build_fv, Fv
from .liabilities import scan_fv, liability_summary
from .biophysics import compute_biophysics
from .reference import load_reference, TWO_SIDED
from .structure import StructureProvider, default_provider

# Percentile cutoffs for green/amber/red (one-sided, high=risk).
AMBER_PCT, RED_PCT = 75.0, 90.0

# Human-readable, per-axis interpretation used in the summary.
AXIS_LABEL = {
    "cdr_hydrophobicity": "CDR hydrophobicity",
    "cdr_aromatic_frac": "CDR aromatic content",
    "charge_asymmetry": "VH/VL charge asymmetry (viscosity risk)",
    "cdr3_length_h": "CDR-H3 length",
    "total_cdr_length": "total CDR length",
    "fv_net_charge": "Fv net charge",
    "fv_pi": "Fv pI",
}
# Weights for the composite score (biophysics axes + liability burden).
AXIS_WEIGHT = {
    "cdr_hydrophobicity": 1.5,
    "cdr_aromatic_frac": 1.0,
    "charge_asymmetry": 1.5,
    "cdr3_length_h": 1.0,
    "total_cdr_length": 0.5,
    "fv_net_charge": 1.0,
}


def _risk_percentile(pct: float, two_sided: bool) -> float:
    """Map a percentile to a 'how far into the risky tail' value (0-100).
    One-sided metrics are risky only in the high tail; two-sided metrics are
    risky in either tail (distance from the median)."""
    return 2 * abs(pct - 50) if two_sided else pct


def _flag_from_percentile(pct: Optional[float], two_sided: bool) -> str:
    if pct is None:
        return "na"
    risk = _risk_percentile(pct, two_sided)
    if risk >= RED_PCT:
        return "red"
    if risk >= AMBER_PCT:
        return "amber"
    return "green"


def _penalty_risk(pct: float, two_sided: bool) -> float:
    """Tail-focused risk in [0,1] for the composite score: an antibody at or
    below the clinical median contributes ~0 penalty (it looks like a clinical
    antibody); risk ramps from the median to the extreme tail."""
    rp = _risk_percentile(pct, two_sided)      # 0-100, higher = more tail
    return max(0.0, min(1.0, (rp - 50.0) / 50.0))


def analyze(vh: Optional[str] = None, vl: Optional[str] = None,
            name: str = "candidate", scheme: str = "imgt",
            structure_provider: Optional[StructureProvider] = None,
            pdb: Optional[str] = None) -> Dict:
    fv = build_fv(vh, vl, scheme)
    if structure_provider is None and pdb:
        from .structure_pdb import PDBStructureProvider
        structure_provider = PDBStructureProvider(pdb)
    provider = structure_provider or default_provider()
    structure = provider.predict(fv)

    liabilities = scan_fv(fv)
    lsummary = liability_summary(liabilities)
    biophys = compute_biophysics(fv, structure)
    ref = load_reference()

    # --- per-axis flags ---
    axes = []
    penalty = 0.0
    total_w = 0.0
    for key, weight in AXIS_WEIGHT.items():
        m = biophys.metrics.get(key)
        if m is None or m.value is None or not m.available:
            axes.append({"key": key, "label": AXIS_LABEL.get(key, key),
                         "value": None, "percentile": None, "flag": "na",
                         "detail": (m.detail if m else "")})
            continue
        pct = ref.percentile(key, m.value)
        two_sided = key in TWO_SIDED
        flag = _flag_from_percentile(pct, two_sided)
        axes.append({"key": key, "label": AXIS_LABEL.get(key, key),
                     "value": m.value, "unit": m.unit, "percentile": pct,
                     "flag": flag, "detail": m.detail})
        if pct is not None:
            penalty += weight * _penalty_risk(pct, two_sided)
            total_w += weight

    # --- composite score (0-100, higher = cleaner) ---
    biophys_score = 100.0 * (1 - penalty / total_w) if total_w else 100.0
    # liability burden knocks points off, capped.
    liab_penalty = min(40.0, 4.0 * lsummary["counts"]["high"]
                       + 2.0 * lsummary["counts"]["medium"]
                       + 0.5 * lsummary["counts"]["low"])
    composite = round(max(0.0, biophys_score - liab_penalty), 1)

    # --- structure axes (computed when a model is supplied; not yet in the
    #     composite because there is no clinical *structural* baseline to
    #     percentile against — that arrives with structural reference data) ---
    structure_axes = []
    for key in ("psh", "ppc", "pnc", "sfvcsp"):
        m = biophys.metrics.get(key)
        if m and m.available and m.value is not None:
            structure_axes.append({"key": key, "label": m.label, "value": m.value,
                                   "unit": m.unit, "detail": m.detail, "flag": "info"})

    # --- risk summary ---
    reds = [a for a in axes if a["flag"] == "red"]
    ambers = [a for a in axes if a["flag"] == "amber"]
    high_liab = [h for h in liabilities if h.severity == "high"]
    summary = _summary_text(name, composite, reds, ambers, high_liab, lsummary)

    return {
        "name": name,
        "scheme": scheme,
        "chains": [
            {
                "chain": c.chain_name,
                "germline_identity": round(c.germline_identity, 3),
                "cdrs": c.cdrs,
                "length": len(c.numbered_sequence),
                "warnings": c.warnings,
            } for c in fv.chains
        ],
        "is_nanobody": fv.is_nanobody,
        "composite_score": composite,
        "axes": axes,
        "structure_axes": structure_axes,
        "liabilities": [asdict(h) for h in liabilities],
        "liability_summary": lsummary,
        "structure": {"available": structure.available, "source": structure.source,
                      "sasa_engine": getattr(structure, "sasa_engine", "")},
        "reference": {"n": ref.n, "provenance": ref.provenance},
        "summary": summary,
    }


def _summary_text(name, composite, reds, ambers, high_liab, lsummary) -> str:
    parts = []
    band = ("clean" if composite >= 80 else
            "moderate" if composite >= 60 else "elevated")
    parts.append(f"{name}: developability score {composite}/100 ({band} risk).")
    if reds:
        parts.append("Red flags: " + ", ".join(
            f"{a['label']} (P{a['percentile']:.0f} vs clinical set)" for a in reds) + ".")
    if high_liab:
        locs = ", ".join(f"{h.kind} {h.residues}@{h.chain}:{h.imgt}"
                         + ("*" if h.region.startswith("cdr") else "")
                         for h in high_liab[:6])
        parts.append(f"High-severity sequence liabilities ({len(high_liab)}): {locs}"
                     + (" — * = in a CDR." if any(h.region.startswith('cdr') for h in high_liab) else "") + ".")
    if ambers and not reds:
        parts.append("Watch: " + ", ".join(a["label"] for a in ambers) + ".")
    if not reds and not high_liab:
        parts.append("No red-flag biophysical axes or high-severity liabilities detected "
                     "against the current reference panel.")
    return " ".join(parts)


def analyze_from_fasta_record(header: str, seq: str, **kw) -> Dict:  # convenience
    return analyze(vh=seq, name=header, **kw)
