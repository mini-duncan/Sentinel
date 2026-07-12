"""Mutation designer — suggest point mutations that relieve a flagged liability
while trying to preserve the binding surface.

For each sequence liability, a small set of established "fix" substitutions is
proposed (e.g. N-G deamidation -> N->Q or G->A). Every candidate is *applied and
re-scored through the full pipeline*, so each suggestion carries evidence:

  - clears_target : does the specific liability at that site disappear?
  - delta_score   : change in composite developability score (higher = better)
  - guardrails    : new high-severity liabilities / new red-flag axes introduced
  - conservative  : BLOSUM62 substitution score (higher = more conservative)
  - binding_risk  : CDR3 > CDR1/2 > framework — how likely to perturb the paratope

Suggestions are ranked: clears the target, doesn't regress the score or trip a
new red flag, conservative substitution, and away from the most binding-critical
positions. These are heuristics — validate experimentally; the tool tells you
which knobs are safe to try, not which will retain affinity.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

from .numbering import build_fv
from .liabilities import scan_fv
from .scoring import analyze

# BLOSUM62 for conservativeness (Biopython ships it; fall back to 0 if absent).
try:
    from Bio.Align import substitution_matrices
    _BLOSUM = substitution_matrices.load("BLOSUM62")
    def _blosum(a: str, b: str) -> int:
        try:
            return int(_BLOSUM[a, b])
        except Exception:
            return 0
except Exception:  # pragma: no cover
    def _blosum(a: str, b: str) -> int:
        return 0

# How risky mutating in each region is for binding.
BINDING_RISK = {"cdr3": "high", "cdr1": "medium", "cdr2": "medium"}


def _rules(kind: str, residues: str) -> List[Dict]:
    """Return candidate substitutions for a liability motif.
    offset = which residue of the motif to change (0-based); to = new residue."""
    k = kind.lower()
    out = []
    if "deamidation" in k:                     # Asn motifs (NG, NS, ...)
        out.append({"offset": 0, "to": "Q", "why": "Asn→Gln removes the deamidation-prone Asn (conservative)."})
        if len(residues) > 1 and residues[1] == "G":
            out.append({"offset": 1, "to": "A", "why": "+1 Gly→Ala slows Asn deamidation by rigidifying the motif."})
    elif "isomerization" in k:                 # Asp motifs (DG, DS, ...)
        out.append({"offset": 0, "to": "E", "why": "Asp→Glu removes the isomerization-prone Asp (conservative)."})
        if len(residues) > 1 and residues[1] == "G":
            out.append({"offset": 1, "to": "A", "why": "+1 Gly→Ala slows Asp isomerization."})
    elif "glyc" in k:                          # N-X-[S/T] sequon (3 residues)
        out.append({"offset": 0, "to": "Q", "why": "Asn→Gln breaks the N-glycosylation sequon."})
        if len(residues) > 2:
            out.append({"offset": 2, "to": "A", "why": "Ser/Thr→Ala breaks the N-glycosylation sequon."})
    elif "cysteine" in k:                       # unpaired / CDR Cys
        out.append({"offset": 0, "to": "S", "why": "Cys→Ser removes the free thiol / mispairing risk."})
    elif "oxidation" in k:
        aa = residues[0]
        out.append({"offset": 0, "to": "L" if aa == "M" else "F",
                    "why": f"{'Met→Leu' if aa=='M' else 'Trp→Phe'} reduces oxidation susceptibility."})
    elif "fragmentation" in k:                  # D-P
        out.append({"offset": 0, "to": "E", "why": "Asp→Glu removes the acid-labile Asp-Pro bond."})
    elif "cyclization" in k:                     # N-terminal Q/E
        out.append({"offset": 0, "to": "E", "why": "N-terminal Gln→Glu avoids pyroglutamate charge variants."})
    # never propose a no-op
    return [r for r in out if r["to"] != residues[min(r["offset"], len(residues) - 1)]]


@dataclass
class Suggestion:
    liability: str
    chain: str
    imgt: str
    region: str
    mutation: str          # e.g. "N-G@VH:62 -> N62Q"
    from_aa: str
    to_aa: str
    rationale: str
    clears_target: bool
    delta_score: float
    new_high_liabilities: int    # change vs baseline (<=0 good)
    new_red_flags: int           # change vs baseline (<=0 good)
    conservative: int            # BLOSUM62
    binding_risk: str
    verdict: str                 # recommended / caution / marginal
    seq_role: str = ""           # 'vh' / 'vl' — which chain to edit
    seq_index: int = -1          # 0-based index of the mutated residue in that chain


def _index_map(fv):
    """(chain_name, imgt) -> (role, seq_index) where role is 'vh'/'vl'."""
    m = {}
    roles = {}
    for c in fv.chains:
        role = "vh" if c.is_heavy else "vl"
        roles[role] = c.raw_sequence
        for r in c.residues:
            m[(c.chain_name, r.imgt)] = (role, r.index)
    return m, roles


def suggest_fixes(vh: Optional[str] = None, vl: Optional[str] = None,
                  scheme: str = "imgt", only_severities=("high", "medium"),
                  max_per_site: int = 2) -> Dict:
    """Analyze the antibody and return ranked fix suggestions for its liabilities."""
    baseline = analyze(vh=vh, vl=vl, name="baseline", scheme=scheme)
    base_score = baseline["composite_score"]
    base_high = baseline["liability_summary"]["counts"]["high"]
    base_red = sum(1 for a in baseline["axes"] if a["flag"] == "red")

    fv = build_fv(vh, vl, scheme)
    imap, roles = _index_map(fv)
    hits = scan_fv(fv)

    suggestions: List[Suggestion] = []
    for hit in hits:
        if hit.severity not in only_severities:
            continue
        key = (hit.chain, hit.imgt)
        if key not in imap:
            continue
        role, first_idx = imap[key]
        seq = roles[role]
        for rule in _rules(hit.kind, hit.residues)[:max_per_site]:
            idx = first_idx + rule["offset"]
            if idx >= len(seq):
                continue
            from_aa = seq[idx]
            to_aa = rule["to"]
            if from_aa == to_aa:
                continue
            mut_seq = seq[:idx] + to_aa + seq[idx + 1:]
            mvh = mut_seq if role == "vh" else vh
            mvl = mut_seq if role == "vl" else vl
            try:
                mrep = analyze(vh=mvh, vl=mvl, name="mut", scheme=scheme)
            except ValueError:
                continue
            # did the specific liability at this site clear?
            mfv = build_fv(mvh, mvl, scheme)
            still = any(h.chain == hit.chain and h.imgt == hit.imgt and h.kind == hit.kind
                        for h in scan_fv(mfv))
            new_high = mrep["liability_summary"]["counts"]["high"] - base_high
            new_red = sum(1 for a in mrep["axes"] if a["flag"] == "red") - base_red
            delta = round(mrep["composite_score"] - base_score, 1)
            brisk = BINDING_RISK.get(hit.region, "low")

            if not still and delta >= -1.0 and new_high <= 0 and new_red <= 0:
                verdict = "recommended"
            elif still or new_high > 0 or new_red > 0:
                verdict = "caution"
            else:
                verdict = "marginal"
            if brisk == "high" and verdict == "recommended":
                verdict = "caution"   # CDR3 changes always warrant a second look

            # IMGT label of the actually-mutated residue
            mut_imgt = hit.imgt if rule["offset"] == 0 else f"{hit.imgt}+{rule['offset']}"
            suggestions.append(Suggestion(
                liability=hit.kind, chain=hit.chain, imgt=mut_imgt, region=hit.region,
                mutation=f"{hit.residues}@{hit.chain}:{hit.imgt} → {from_aa}{mut_imgt}{to_aa}",
                from_aa=from_aa, to_aa=to_aa, rationale=rule["why"],
                clears_target=not still, delta_score=delta,
                new_high_liabilities=new_high, new_red_flags=new_red,
                conservative=_blosum(from_aa, to_aa), binding_risk=brisk, verdict=verdict,
                seq_role=role, seq_index=idx))

    order = {"recommended": 0, "caution": 1, "marginal": 2}
    suggestions.sort(key=lambda s: (order[s.verdict], -s.delta_score, -s.conservative))
    return {
        "name": baseline["name"], "baseline_score": base_score,
        "n_targets": len({(s.chain, s.imgt) for s in suggestions}),
        "suggestions": [asdict(s) for s in suggestions],
    }
