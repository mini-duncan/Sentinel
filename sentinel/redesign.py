"""Redesign loop — apply the safe fix suggestions together and report the
before → after result.

The mutation designer proposes and re-scores individual fixes. Redesign closes
the loop: it selects a set of non-conflicting mutations, applies them to the
sequence, and re-scores the *combined* variant (so mutation interactions are
captured, not just summed deltas). By default it is conservative — it applies
only "recommended" fixes and deliberately leaves CDR3 / binding-critical sites
untouched, reporting them as skipped for manual review.

    from sentinel.redesign import redesign
    r = redesign(vh, vl)                 # strategy="safe"
    r["applied"], r["delta_score"], r["after"]["vh"], r["cleared_liabilities"]
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from .scoring import analyze
from .mutations import suggest_fixes


def apply_mutations(vh: Optional[str], vl: Optional[str], picks: List[Dict]) -> Tuple:
    """Apply point substitutions (length-preserving, so indices stay valid)."""
    seqs = {"vh": vh, "vl": vl}
    for s in picks:
        role, i, to = s["seq_role"], s["seq_index"], s["to_aa"]
        seq = seqs.get(role)
        if seq is None or not (0 <= i < len(seq)):
            continue
        seqs[role] = seq[:i] + to + seq[i + 1:]
    return seqs["vh"], seqs["vl"]


def _liab_set(report) -> set:
    return {(h["chain"], h["imgt"], h["kind"]) for h in report["liabilities"]}


def _snapshot(report) -> Dict:
    return {
        "score": report["composite_score"],
        "high_liabilities": report["liability_summary"]["counts"]["high"],
        "red_flags": sum(1 for a in report["axes"] if a["flag"] == "red"),
        "cdrs": {c["chain"]: c["cdrs"] for c in report["chains"]},
    }


def redesign(vh: Optional[str] = None, vl: Optional[str] = None,
             scheme: str = "imgt", strategy: str = "safe") -> Dict:
    """strategy 'safe' = only 'recommended' fixes (no CDR3 edits);
    'aggressive' = any fix that clears its target and does not lower the score."""
    fx = suggest_fixes(vh=vh, vl=vl, scheme=scheme)
    sugg = fx["suggestions"]

    if strategy == "aggressive":
        candidates = [s for s in sugg if s["clears_target"] and s["delta_score"] >= 0]
    else:
        candidates = [s for s in sugg if s["verdict"] == "recommended"]

    # one mutation per site; prefer recommended, then larger score gain
    picks, skipped, seen = [], [], set()
    ranked = sorted(sugg, key=lambda x: (x["verdict"] != "recommended", -x["delta_score"]))
    chosen_ids = {id(s) for s in candidates}
    for s in ranked:
        site = (s["seq_role"], s["seq_index"])
        if id(s) in chosen_ids and site not in seen:
            seen.add(site)
            picks.append(s)
        else:
            reason = ("binding-critical (CDR3) — left for manual review"
                      if s["binding_risk"] == "high" else
                      "another fix already applied at this site" if site in seen else
                      "did not meet the strategy threshold")
            skipped.append({"mutation": s["mutation"], "reason": reason,
                            "binding_risk": s["binding_risk"], "verdict": s["verdict"]})

    nvh, nvl = apply_mutations(vh, vl, picks)
    before = analyze(vh=vh, vl=vl, name="original", scheme=scheme)
    after = analyze(vh=nvh, vl=nvl, name="redesigned", scheme=scheme)

    cleared = _liab_set(before) - _liab_set(after)
    introduced = _liab_set(after) - _liab_set(before)

    return {
        "name": before["name"], "strategy": strategy,
        "applied": [{"mutation": s["mutation"], "from_aa": s["from_aa"],
                     "to_aa": s["to_aa"], "chain": s["chain"], "imgt": s["imgt"],
                     "region": s["region"], "rationale": s["rationale"],
                     "delta_score": s["delta_score"]} for s in picks],
        "skipped": skipped,
        "before": {**_snapshot(before), "vh": vh, "vl": vl},
        "after": {**_snapshot(after), "vh": nvh, "vl": nvl},
        "delta_score": round(after["composite_score"] - before["composite_score"], 1),
        "cleared_liabilities": [f"{k}@{c}:{i}" for (c, i, k) in sorted(cleared)],
        "introduced_liabilities": [f"{k}@{c}:{i}" for (c, i, k) in sorted(introduced)],
        "before_report": before,
        "after_report": after,
    }
