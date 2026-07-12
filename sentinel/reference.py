"""Reference distribution over clinical-stage antibodies.

Loads the seed panel, computes the same biophysical metrics on each member, and
exposes percentile lookups so every candidate is scored *relative to real
clinical antibodies* rather than against arbitrary absolute thresholds.

The panel is intentionally small (a demonstration baseline). Swap in the full
TheraSAbDab set for production percentiles via:

    python -m sentinel.reference import path/to/TheraSAbDab.csv \
        --vh-col Heavy_Sequence --vl-col Light_Sequence
"""
from __future__ import annotations

import json
import os
from bisect import bisect_left
from dataclasses import dataclass
from functools import lru_cache
from typing import Dict, List, Optional

from .numbering import build_fv
from .biophysics import compute_biophysics

_DATA = os.path.join(os.path.dirname(__file__), "data", "reference_panel.json")

# Metrics that participate in percentile scoring, and which tail is "risky".
# direction=+1: higher value = higher risk; -1: lower value = higher risk.
SCORED_METRICS = {
    "cdr_hydrophobicity": +1,
    "cdr_aromatic_frac": +1,
    "fv_net_charge": +1,      # extreme charge either way is risk; handled two-sided below
    "charge_asymmetry": +1,
    "cdr3_length_h": +1,
    "total_cdr_length": +1,
}
# Metrics scored two-sided (both tails risky, e.g. extreme pI / net charge).
TWO_SIDED = {"fv_net_charge", "fv_pi"}


@dataclass
class ReferenceStats:
    values: Dict[str, List[float]]     # metric -> sorted list of panel values
    n: int
    provenance: str

    def percentile(self, metric: str, value: Optional[float]) -> Optional[float]:
        """Return the percentile (0-100) of `value` within the panel."""
        if value is None or metric not in self.values:
            return None
        arr = self.values[metric]
        if not arr:
            return None
        i = bisect_left(arr, value)
        return round(100.0 * i / len(arr), 1)


@lru_cache(maxsize=1)
def load_reference(path: str = _DATA) -> ReferenceStats:
    with open(path) as fh:
        blob = json.load(fh)
    values: Dict[str, List[float]] = {}
    for ab in blob["antibodies"]:
        fv = build_fv(ab.get("vh"), ab.get("vl"))
        prof = compute_biophysics(fv)
        for key in list(SCORED_METRICS) + ["fv_pi"]:
            v = prof.value(key)
            if v is not None:
                values.setdefault(key, []).append(v)
    for k in values:
        values[k].sort()
    return ReferenceStats(values=values, n=len(blob["antibodies"]),
                          provenance=blob.get("_provenance", ""))


def _import_csv(csv_path: str, vh_col: str, vl_col: str, name_col: Optional[str],
                qc: bool = True):
    """Rebuild the reference panel JSON from a TheraSAbDab-style CSV.

    Safe by design: it refuses to overwrite the existing panel unless it parsed
    at least one antibody, and if the requested columns are missing it prints the
    file's actual column names so you can pick the right ones."""
    import csv
    from .numbering import build_fv

    with open(csv_path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        cols = reader.fieldnames or []
        if vh_col not in cols and vl_col not in cols:
            print("ERROR: neither --vh-col nor --vl-col matches a column in the CSV.")
            print("The CSV's actual columns are:")
            for c in cols:
                print(f"    {c!r}")
            print("\nRe-run with --vh-col / --vl-col set to the columns that hold the "
                  "heavy and light *variable-domain amino-acid sequences*.")
            return
        raw = list(reader)

    rows, skipped = [], 0
    for i, row in enumerate(raw):
        vh = (row.get(vh_col) or "").strip().upper()
        vl = (row.get(vl_col) or "").strip().upper()
        if not vh and not vl:
            skipped += 1
            continue
        if qc:  # keep only sequences that actually number as an antibody V-domain
            try:
                build_fv(vh or None, vl or None)
            except Exception:
                skipped += 1
                continue
        name = (row.get(name_col) if name_col else None) or f"ref_{i}"
        rows.append({"name": name, "vh": vh, "vl": vl})

    if not rows:
        print(f"ERROR: parsed 0 antibodies from {len(raw)} rows — nothing written "
              f"(your existing panel is untouched).")
        print(f"Columns tried: vh_col={vh_col!r}, vl_col={vl_col!r}. "
              f"Available columns: {cols}")
        return

    blob = {"_provenance": f"Imported from {os.path.basename(csv_path)} "
                           f"({len(rows)} entries; {skipped} skipped).",
            "antibodies": rows}
    with open(_DATA, "w") as fh:
        json.dump(blob, fh, indent=2)
    print(f"Wrote {len(rows)} antibodies to {_DATA} ({skipped} rows skipped as "
          f"empty/non-antibody).")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Reference panel utilities.")
    sub = p.add_subparsers(dest="cmd")
    imp = sub.add_parser("import", help="Rebuild panel from a CSV.")
    imp.add_argument("csv")
    imp.add_argument("--vh-col", default="vh")
    imp.add_argument("--vl-col", default="vl")
    imp.add_argument("--name-col", default=None)
    imp.add_argument("--no-qc", action="store_true",
                     help="Skip numbering-based QC of each sequence.")
    cols_p = sub.add_parser("columns", help="Print the column names of a CSV and exit.")
    cols_p.add_argument("csv")
    args = p.parse_args()
    if args.cmd == "import":
        _import_csv(args.csv, args.vh_col, args.vl_col, args.name_col, qc=not args.no_qc)
    elif args.cmd == "columns":
        import csv as _csv
        with open(args.csv, newline="", encoding="utf-8-sig") as fh:
            cols = _csv.DictReader(fh).fieldnames or []
        print(f"{len(cols)} columns in {args.csv}:")
        for c in cols:
            print(f"    {c!r}")
    else:
        stats = load_reference()
        print(f"Reference panel: n={stats.n}")
        for k, v in stats.values.items():
            print(f"  {k:20s} min={v[0]:.3f} max={v[-1]:.3f}")
