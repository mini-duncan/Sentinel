"""Validate Sentinel's sequence-derived axes against real experimental assays.

Point this at a CSV that has, per antibody, a heavy sequence, a light sequence,
and one or more measured biophysical assay columns (e.g. the Jain et al. 2017
PNAS clinical-stage panel: HIC retention, AC-SINS Δλmax, CIC, poly-specificity
(PSR), etc.). It computes every Sentinel axis for each antibody and reports the
Spearman rank correlation between each (axis, assay) pair — i.e. how well the
free, sequence-only heuristic tracks the wet-lab measurement.

Spearman (rank-based, monotonic) is used because the heuristics are ordinal
proxies, not calibrated to the assays' units. Pure standard library — no scipy.

    python -m sentinel.validation jain2017.csv \
        --vh-col Heavy --vl-col Light \
        --assays HIC AC-SINS CIC PSR Tm
    # writes webapp/validation.json  (the Validation page renders it)
"""
from __future__ import annotations

import csv
import json
import math
import os
from typing import Dict, List, Optional

from .scoring import analyze, AXIS_LABEL

_OUT = os.path.join(os.path.dirname(__file__), "..", "webapp", "validation.json")

# Which Sentinel axis is *expected* to track which kind of assay — used only to
# highlight the physically-motivated pairs on the Validation page.
EXPECTED = {
    "cdr_hydrophobicity": ["HIC", "hydrophobic", "retention"],
    "cdr_aromatic_frac": ["PSR", "poly", "BVP", "nonspecific", "polyreactivity"],
    "charge_asymmetry": ["viscosity", "AC-SINS", "ACSINS", "self", "CSI", "clone"],
    "fv_net_charge": ["CIC", "charge", "ELISA"],
    "fv_pi": ["pI", "isoelectric"],
}


def _rankdata(xs: List[float]) -> List[float]:
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0            # average rank for ties (1-based)
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def _pearson(a: List[float], b: List[float]) -> Optional[float]:
    n = len(a)
    if n < 3:
        return None
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    if da == 0 or db == 0:
        return None
    return num / (da * db)


def spearman(a: List[float], b: List[float]) -> Optional[float]:
    return _pearson(_rankdata(a), _rankdata(b))


def _num(v):
    try:
        return float(str(v).replace(",", "").strip())
    except (TypeError, ValueError):
        return None


def validate(csv_path: str, vh_col: str, vl_col: str,
             assay_cols: List[str], name_col: Optional[str] = None) -> Dict:
    rows = list(csv.DictReader(open(csv_path, newline="")))
    axis_keys = list(AXIS_LABEL.keys())

    axis_vals: Dict[str, List] = {k: [] for k in axis_keys}
    assay_vals: Dict[str, List] = {a: [] for a in assay_cols}
    n_ok = 0
    for row in rows:
        vh = (row.get(vh_col) or "").strip()
        vl = (row.get(vl_col) or "").strip()
        if not vh and not vl:
            continue
        try:
            rep = analyze(vh=vh or None, vl=vl or None, name=row.get(name_col or "", "ab"))
        except ValueError:
            continue
        amap = {ax["key"]: ax["value"] for ax in rep["axes"]}
        for k in axis_keys:
            axis_vals[k].append(amap.get(k))
        for a in assay_cols:
            assay_vals[a].append(_num(row.get(a)))
        n_ok += 1

    # correlation matrix over antibodies that have both values present
    matrix, best_per_assay = {}, {}
    for k in axis_keys:
        matrix[k] = {}
        for a in assay_cols:
            xs, ys = [], []
            for xv, yv in zip(axis_vals[k], assay_vals[a]):
                if xv is not None and yv is not None:
                    xs.append(xv); ys.append(yv)
            rho = spearman(xs, ys) if len(xs) >= 3 else None
            matrix[k][a] = None if rho is None else round(rho, 3)
    for a in assay_cols:
        cand = [(k, matrix[k][a]) for k in axis_keys if matrix[k][a] is not None]
        if cand:
            best_per_assay[a] = max(cand, key=lambda kv: abs(kv[1]))

    result = {
        "source": os.path.basename(csv_path), "n": n_ok,
        "axes": [{"key": k, "label": AXIS_LABEL[k]} for k in axis_keys],
        "assays": assay_cols, "matrix": matrix,
        "best_per_assay": {a: {"axis": k, "spearman": v} for a, (k, v) in best_per_assay.items()},
        "expected": EXPECTED,
    }
    return result


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Validate Sentinel axes against experimental assays.")
    p.add_argument("csv")
    p.add_argument("--vh-col", default="Heavy")
    p.add_argument("--vl-col", default="Light")
    p.add_argument("--name-col", default=None)
    p.add_argument("--assays", nargs="+", required=True, help="Assay column names to correlate against.")
    p.add_argument("-o", "--out", default=_OUT)
    args = p.parse_args()
    res = validate(args.csv, args.vh_col, args.vl_col, args.assays, args.name_col)
    with open(args.out, "w") as fh:
        json.dump(res, fh, indent=2)
    print(f"Validated {res['n']} antibodies vs {len(args.assays)} assays -> {args.out}")
    for a, bp in res["best_per_assay"].items():
        print(f"  {a:12s} best-tracked by {bp['axis']:22s} ρ={bp['spearman']:+.2f}")
