"""Deep mutational scan — score every single-residue substitution at a set of
positions and report the change in composite developability score.

Over the CDR positions this is a full 19-substitution scan per residue, which at
~0.5 ms/score is fast enough to precompute for the whole library and render as an
interactive heatmap (which position tolerates which residue, where the liabilities
and the rescue mutations are). Also exposed live via the API for pasted sequences.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence

from .numbering import build_fv
from .scoring import analyze

AA20 = "ACDEFGHIKLMNPQRSTVWY"


def deep_scan(vh: Optional[str] = None, vl: Optional[str] = None,
              scheme: str = "imgt",
              regions: Sequence[str] = ("cdr1", "cdr2", "cdr3")) -> Dict:
    """Return baseline score + per-position score deltas for every substitution.

    positions: [{chain, role, imgt, region, wt, deltas:{aa: Δscore}, best, worst}]
    where role is 'vh'/'vl' and Δscore = mutant_score - baseline_score.
    """
    baseline = analyze(vh=vh, vl=vl, name="base", scheme=scheme)["composite_score"]
    fv = build_fv(vh, vl, scheme)

    positions: List[Dict] = []
    for c in fv.chains:
        role = "vh" if c.is_heavy else "vl"
        seq = c.raw_sequence
        for r in c.residues:
            if r.region not in regions:
                continue
            deltas = {}
            for aa in AA20:
                if aa == r.aa:
                    continue
                mut = seq[:r.index] + aa + seq[r.index + 1:]
                mvh = mut if role == "vh" else vh
                mvl = mut if role == "vl" else vl
                try:
                    s = analyze(vh=mvh, vl=mvl, name="m", scheme=scheme)["composite_score"]
                    deltas[aa] = round(s - baseline, 1)
                except ValueError:
                    continue
            best = max(deltas.items(), key=lambda kv: kv[1], default=(None, 0.0))
            worst = min(deltas.items(), key=lambda kv: kv[1], default=(None, 0.0))
            positions.append({
                "chain": c.chain_name, "role": role, "imgt": r.imgt,
                "region": r.region, "wt": r.aa, "deltas": deltas,
                "best_aa": best[0], "best_delta": best[1],
                "worst_aa": worst[0], "worst_delta": worst[1],
            })
    return {"baseline": baseline, "positions": positions, "alphabet": AA20}
