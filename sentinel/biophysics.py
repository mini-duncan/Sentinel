"""Biophysical developability metrics computable from sequence (+ optional
structure). Each metric returns a raw value; flagging/percentiles are handled
in scoring.py against the reference panel.

Metrics:
  cdr_hydrophobicity   - mean Eisenberg hydrophobicity over all CDR residues.
                         High CDR hydrophobicity tracks HIC retention / aggregation
                         and polyspecificity (Jain et al. 2017 PNAS).
  cdr_aromatic_frac    - fraction of CDR residues that are F/W/Y. Aromatics in
                         CDRs drive non-specific binding / self-association.
  fv_net_charge        - net charge of the Fv at pH 7.4 (Henderson-Hasselbalch).
  fv_pi                - theoretical isoelectric point of the Fv.
  charge_asymmetry     - |VH net charge - VL net charge| at pH 5.5. A structural
                         proxy for viscosity / self-association (Sharma et al. 2014
                         PNAS: opposite VH/VL charge at low pH => high viscosity).
  cdr3_length_h/l      - CDR3 lengths (long CDR-H3 is a TAP flag, computable from
                         sequence numbering alone).
  total_cdr_length     - sum of CDR lengths (TAP total-CDR-length metric).

Structure-dependent TAP patch metrics are attached only when a real
FvStructure is supplied; otherwise they are marked unavailable.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional

from .numbering import AnnotatedChain, Fv
from .structure import FvStructure, tap_metrics

# Eisenberg consensus hydrophobicity scale (higher = more hydrophobic).
EISENBERG = {
    "A": 0.62, "R": -2.53, "N": -0.78, "D": -0.90, "C": 0.29, "Q": -0.85,
    "E": -0.74, "G": 0.48, "H": -0.40, "I": 1.38, "L": 1.06, "K": -1.50,
    "M": 0.64, "F": 1.19, "P": 0.12, "S": -0.18, "T": -0.05, "W": 0.81,
    "Y": 0.26, "V": 1.08,
}

# pKa values for charge/pI (EMBOSS-style side chains + termini).
PKA_POS = {"K": 10.5, "R": 12.5, "H": 6.0, "Nterm": 8.6}
PKA_NEG = {"D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1, "Cterm": 3.6}

AROMATIC = set("FWY")


def _charge_at_pH(seq: str, pH: float, include_termini: bool = True) -> float:
    pos = 0.0
    for aa, pka in PKA_POS.items():
        if aa == "Nterm":
            continue
        n = seq.count(aa)
        pos += n / (1.0 + 10 ** (pH - pka))
    neg = 0.0
    for aa, pka in PKA_NEG.items():
        if aa == "Cterm":
            continue
        n = seq.count(aa)
        neg += n / (1.0 + 10 ** (pka - pH))
    if include_termini:
        pos += 1.0 / (1.0 + 10 ** (pH - PKA_POS["Nterm"]))
        neg += 1.0 / (1.0 + 10 ** (PKA_NEG["Cterm"] - pH))
    return pos - neg


def _isoelectric_point(seq: str) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if _charge_at_pH(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 2)


def _cdr_residues(chain: AnnotatedChain) -> str:
    return "".join(r.aa for r in chain.residues if r.region in ("cdr1", "cdr2", "cdr3"))


@dataclass
class Metric:
    key: str
    label: str
    value: Optional[float]
    unit: str = ""
    available: bool = True
    detail: str = ""


@dataclass
class BiophysProfile:
    metrics: Dict[str, Metric] = field(default_factory=dict)

    def add(self, m: Metric):
        self.metrics[m.key] = m

    def value(self, key: str) -> Optional[float]:
        m = self.metrics.get(key)
        return m.value if m else None


def compute_biophysics(fv: Fv, structure: Optional[FvStructure] = None) -> BiophysProfile:
    prof = BiophysProfile()

    fv_seq = "".join(c.numbered_sequence for c in fv.chains)
    all_cdr = "".join(_cdr_residues(c) for c in fv.chains)

    # --- CDR hydrophobicity ---
    if all_cdr:
        hyd = sum(EISENBERG[a] for a in all_cdr) / len(all_cdr)
        arom = sum(1 for a in all_cdr if a in AROMATIC) / len(all_cdr)
    else:
        hyd, arom = 0.0, 0.0
    prof.add(Metric("cdr_hydrophobicity", "CDR hydrophobicity", round(hyd, 3),
                    detail="Mean Eisenberg hydrophobicity across all CDR residues."))
    prof.add(Metric("cdr_aromatic_frac", "CDR aromatic fraction", round(arom, 3),
                    detail="Fraction of CDR residues that are F/W/Y."))

    # --- Charge / pI ---
    prof.add(Metric("fv_net_charge", "Fv net charge (pH 7.4)",
                    round(_charge_at_pH(fv_seq, 7.4), 2), unit="e",
                    detail="Net charge of the paired Fv at physiological pH."))
    prof.add(Metric("fv_pi", "Fv theoretical pI", _isoelectric_point(fv_seq),
                    detail="Isoelectric point of the paired Fv."))

    # --- Charge asymmetry (viscosity / self-association proxy at pH 5.5) ---
    if fv.heavy and fv.light:
        qh = _charge_at_pH(fv.heavy.numbered_sequence, 5.5)
        ql = _charge_at_pH(fv.light.numbered_sequence, 5.5)
        asym = abs(qh - ql)
        prof.add(Metric("charge_asymmetry", "VH/VL charge asymmetry (pH 5.5)",
                        round(asym, 2), unit="e",
                        detail=f"|q(VH)-q(VL)| = |{qh:.1f}-{ql:.1f}|. High opposite "
                               "charge tracks concentration-dependent viscosity."))
    else:
        prof.add(Metric("charge_asymmetry", "VH/VL charge asymmetry (pH 5.5)",
                        None, available=False,
                        detail="Requires a paired VH+VL (not applicable to a lone VHH)."))

    # --- CDR lengths (TAP-style, sequence-derivable) ---
    hl = len(fv.heavy.cdrs["cdr3"]) if fv.heavy else 0
    ll = len(fv.light.cdrs["cdr3"]) if fv.light else 0
    total = sum(len(c.cdrs[k]) for c in fv.chains for k in ("cdr1", "cdr2", "cdr3"))
    prof.add(Metric("cdr3_length_h", "CDR-H3 length", float(hl), unit="aa",
                    detail="Long CDR-H3 is a TAP developability flag."))
    if fv.light:
        prof.add(Metric("cdr3_length_l", "CDR-L3 length", float(ll), unit="aa"))
    prof.add(Metric("total_cdr_length", "Total CDR length", float(total), unit="aa",
                    detail="Sum of all CDR lengths (TAP total-CDR-length metric)."))

    # --- Structure-dependent TAP patch metrics (only if a real model exists) ---
    struct_ok = structure is not None and structure.available
    labels = {
        "psh": "Patches of surface hydrophobicity (PSH)",
        "ppc": "Patches of positive charge (PPC)",
        "pnc": "Patches of negative charge (PNC)",
        "sfvcsp": "Structural Fv charge symmetry (SFvCSP)",
    }
    details = {
        "psh": "Exposure-weighted CDR-vicinity hydrophobicity (higher = stickier surface).",
        "ppc": "Exposed positive charge in the CDR vicinity.",
        "pnc": "Exposed negative charge in the CDR vicinity.",
        "sfvcsp": "q(VH)·q(VL) over exposed CDR-vicinity charge; >0 (same sign) less favourable.",
    }
    tm = tap_metrics(structure) if struct_ok else {k: None for k in labels}
    for key, label in labels.items():
        if struct_ok and tm.get(key) is not None:
            prof.add(Metric(key, label, tm[key], available=True, detail=details[key]))
        else:
            prof.add(Metric(key, label, None, available=False,
                            detail="Requires a 3D Fv model (plug in a StructureProvider)."))

    return prof
