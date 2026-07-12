"""Sequence-liability motif scans.

These are the classic, well-established chemical/PTM liability motifs used in
therapeutic-antibody triage. Every hit is reported with its IMGT position,
region, and a severity that is escalated when the motif falls inside a CDR
(where it is more likely to affect binding and is harder to engineer away, and
where CDR flexibility raises the reaction rate for isomerization/deamidation).

References (definitions, not thresholds): Jarasch et al. 2015 J Pharm Sci;
Lu et al. 2019 mAbs; standard N-glycosylation sequon N-X-[S/T], X!=P.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional

from .numbering import AnnotatedChain, Fv, Residue

CDR_REGIONS = {"cdr1", "cdr2", "cdr3"}


@dataclass
class LiabilityHit:
    kind: str
    motif: str
    chain: str          # VH / VL...
    imgt: str           # IMGT code of the first residue of the motif
    region: str
    residues: str       # the matched residues, e.g. "NG"
    severity: str       # "high" / "medium" / "low"
    note: str = ""


def _severity(base: str, in_cdr: bool) -> str:
    order = ["low", "medium", "high"]
    i = order.index(base)
    if in_cdr:
        i = min(i + 1, len(order) - 1)
    return order[i]


def _scan_pairs(chain: AnnotatedChain, kind: str, pairs: set,
                base_sev: str, note: str) -> List[LiabilityHit]:
    hits = []
    r = chain.residues
    for i in range(len(r) - 1):
        motif = r[i].aa + r[i + 1].aa
        if motif in pairs:
            in_cdr = r[i].region in CDR_REGIONS or r[i + 1].region in CDR_REGIONS
            hits.append(LiabilityHit(
                kind=kind, motif=motif, chain=chain.chain_name, imgt=r[i].imgt,
                region=r[i].region, residues=motif,
                severity=_severity(base_sev, in_cdr), note=note))
    return hits


def scan_nglyc(chain: AnnotatedChain) -> List[LiabilityHit]:
    """N-glycosylation sequon N-X-[S/T], X != P."""
    hits = []
    r = chain.residues
    for i in range(len(r) - 2):
        if r[i].aa == "N" and r[i + 1].aa != "P" and r[i + 2].aa in ("S", "T"):
            in_cdr = any(r[j].region in CDR_REGIONS for j in (i, i + 1, i + 2))
            hits.append(LiabilityHit(
                kind="N-glycosylation", motif="N-X-[S/T]", chain=chain.chain_name,
                imgt=r[i].imgt, region=r[i].region,
                residues=r[i].aa + r[i + 1].aa + r[i + 2].aa,
                severity=_severity("medium", in_cdr),
                note="Potential N-linked glycosylation sequon."))
    return hits


def scan_deamidation(chain: AnnotatedChain) -> List[LiabilityHit]:
    # NG is the fastest; NS/NH/NN/NT also flagged at lower base severity.
    hits = _scan_pairs(chain, "Deamidation (Asn)", {"NG"}, "high",
                       "Rapid Asn deamidation hotspot (N-G).")
    hits += _scan_pairs(chain, "Deamidation (Asn)", {"NS", "NH", "NN", "NT", "NA"},
                        "low", "Slower Asn deamidation motif.")
    return hits


def scan_isomerization(chain: AnnotatedChain) -> List[LiabilityHit]:
    hits = _scan_pairs(chain, "Isomerization (Asp)", {"DG"}, "high",
                       "Asp isomerization hotspot (D-G).")
    hits += _scan_pairs(chain, "Isomerization (Asp)", {"DS", "DD", "DT", "DH"},
                        "low", "Slower Asp isomerization motif.")
    return hits


def scan_fragmentation(chain: AnnotatedChain) -> List[LiabilityHit]:
    return _scan_pairs(chain, "Fragmentation", {"DP"}, "low",
                       "Acid-labile Asp-Pro peptide bond.")


def scan_cysteine(chain: AnnotatedChain) -> List[LiabilityHit]:
    """Flag an odd number of cysteines (likely unpaired/free thiol) and any Cys
    that sits inside a CDR (non-canonical, disulfide-scrambling risk)."""
    hits = []
    cys = [r for r in chain.residues if r.aa == "C"]
    if len(cys) % 2 == 1:
        last = cys[-1]
        hits.append(LiabilityHit(
            kind="Unpaired cysteine", motif="C", chain=chain.chain_name,
            imgt=last.imgt, region=last.region, residues="C", severity="high",
            note=f"Odd cysteine count ({len(cys)}) — likely free thiol / mispairing risk."))
    for r in cys:
        if r.region in CDR_REGIONS:
            hits.append(LiabilityHit(
                kind="CDR cysteine", motif="C", chain=chain.chain_name,
                imgt=r.imgt, region=r.region, residues="C", severity="medium",
                note="Non-canonical cysteine in a CDR."))
    return hits


def scan_oxidation(chain: AnnotatedChain) -> List[LiabilityHit]:
    """Met/Trp oxidation — surface exposure needs structure, so CDR Met/Trp are
    flagged as sequence-level candidates only (low base severity)."""
    hits = []
    for r in chain.residues:
        if r.aa in ("M", "W") and r.region in CDR_REGIONS:
            hits.append(LiabilityHit(
                kind="Oxidation", motif=r.aa, chain=chain.chain_name, imgt=r.imgt,
                region=r.region, residues=r.aa, severity="low",
                note=f"CDR {'Met' if r.aa=='M' else 'Trp'} — oxidation candidate "
                     "(confirm surface exposure with structure)."))
    return hits


def scan_nterminal(chain: AnnotatedChain) -> List[LiabilityHit]:
    if chain.residues and chain.residues[0].aa in ("Q", "E"):
        r = chain.residues[0]
        return [LiabilityHit(
            kind="N-terminal cyclization", motif=r.aa, chain=chain.chain_name,
            imgt=r.imgt, region=r.region, residues=r.aa, severity="low",
            note="N-terminal Gln/Glu can cyclize to pyroglutamate (charge variant).")]
    return []


_SCANS: List[Callable[[AnnotatedChain], List[LiabilityHit]]] = [
    scan_nglyc, scan_deamidation, scan_isomerization, scan_fragmentation,
    scan_cysteine, scan_oxidation, scan_nterminal,
]


def scan_chain(chain: AnnotatedChain) -> List[LiabilityHit]:
    hits: List[LiabilityHit] = []
    for fn in _SCANS:
        hits.extend(fn(chain))
    return hits


def scan_fv(fv: Fv) -> List[LiabilityHit]:
    hits: List[LiabilityHit] = []
    for c in fv.chains:
        hits.extend(scan_chain(c))
    return hits


def liability_summary(hits: List[LiabilityHit]) -> dict:
    """Counts by severity and a CDR-weighted burden score (0 = clean)."""
    weight = {"high": 3, "medium": 2, "low": 1}
    by_sev = {"high": 0, "medium": 0, "low": 0}
    cdr_hits = 0
    for h in hits:
        by_sev[h.severity] += 1
        if h.region in CDR_REGIONS:
            cdr_hits += 1
    burden = sum(weight[h.severity] for h in hits)
    return {"counts": by_sev, "cdr_hits": cdr_hits, "burden": burden, "total": len(hits)}
