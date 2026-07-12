"""Precompute the static library the designer SPA runs on.

Runs the developability pipeline over the reference panel, breaks each antibody
into interchangeable VH and VL parts, scores every VH x VL pairing, and emits:

  webapp/library.json           - full data (parts, pairings, full reports)
  webapp/index.html             - the SPA with library.json embedded (opens from
                                  file:// with no server)

Re-run after changing the reference panel or the scoring pipeline:

    python -m webapp.build_library
"""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone

from sentinel.scoring import analyze, AXIS_LABEL
from sentinel.reference import load_reference
from sentinel.mutations import suggest_fixes
from sentinel.redesign import redesign

HERE = os.path.dirname(__file__)
# The browsable gallery / combination explorer is a *curated showcase* set: it
# builds every VH x VL pairing (N^2), so it must stay small. It is deliberately
# decoupled from the percentile reference panel — which can grow to the full
# TheraSAbDab set without exploding the pairing matrix. reference_n below still
# comes from load_reference(), so the site reports the real baseline size.
SHOWCASE = os.path.join(HERE, "showcase_panel.json")


def _pairing_flags(report):
    f = {"green": 0, "amber": 0, "red": 0}
    for a in report["axes"]:
        if a["flag"] in f:
            f[a["flag"]] += 1
    return f


def build():
    panel = json.load(open(SHOWCASE))["antibodies"]
    ref = load_reference()

    vh_parts, vl_parts = [], []
    for ab in panel:
        vh_parts.append({"id": f"VH:{ab['name']}", "parent": ab["name"], "seq": ab["vh"]})
        vl_parts.append({"id": f"VL:{ab['name']}", "parent": ab["name"], "seq": ab["vl"]})

    pairings = []
    reports = {}          # key "VH:x|VL:y" -> full report
    for h in vh_parts:
        for l in vl_parts:
            key = f"{h['id']}|{l['id']}"
            name = (h["parent"] if h["parent"] == l["parent"]
                    else f"{h['parent']}·VH / {l['parent']}·VL")
            rep = analyze(vh=h["seq"], vl=l["seq"], name=name)
            reports[key] = rep
            # annotate parts with CDR3 once (from native report)
            if h["parent"] == l["parent"]:
                for c in rep["chains"]:
                    if c["chain"] == "VH":
                        h["cdr3"] = c["cdrs"]["cdr3"]; h["germline"] = c["germline_identity"]
                    else:
                        l["cdr3"] = c["cdrs"]["cdr3"]; l["germline"] = c["germline_identity"]
            pairings.append({
                "key": key, "vh": h["id"], "vl": l["id"],
                "vh_parent": h["parent"], "vl_parent": l["parent"],
                "native": h["parent"] == l["parent"],
                "name": name,
                "score": rep["composite_score"],
                "flags": _pairing_flags(rep),
                "high_liabilities": rep["liability_summary"]["counts"]["high"],
            })

    # attribute metadata for the design filters (numeric axes + ranges)
    attributes = []
    for key, label in AXIS_LABEL.items():
        vals = [reports[p["key"]]["axes"] for p in pairings]
        nums = [a["value"] for axes in vals for a in axes
                if a["key"] == key and a["value"] is not None]
        if nums:
            attributes.append({"key": key, "label": label,
                               "min": round(min(nums), 3), "max": round(max(nums), 3)})

    # precompute mutation-designer suggestions + a safe redesign for the natives
    fixes, redesigns = {}, {}
    for ab in panel:
        key = f"VH:{ab['name']}|VL:{ab['name']}"
        fixes[key] = suggest_fixes(vh=ab["vh"], vl=ab["vl"])
        rd = redesign(vh=ab["vh"], vl=ab["vl"], strategy="safe")
        rd.pop("before_report", None)   # UI already holds the native report
        redesigns[key] = rd

    # Embed a validation run if one exists. `python -m sentinel.validation` writes
    # webapp/validation.json; the Validation page reads it from LIB().validation.
    validation = None
    val_path = os.path.join(HERE, "validation.json")
    if os.path.exists(val_path):
        with open(val_path) as fh:
            validation = json.load(fh)

    data = {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "reference_n": ref.n,
        "reference_provenance": ref.provenance,
        "vh_parts": vh_parts,
        "vl_parts": vl_parts,
        "pairings": pairings,
        "reports": reports,
        "fixes": fixes,
        "redesigns": redesigns,
        "attributes": attributes,
        "validation": validation,
    }

    out_json = os.path.join(HERE, "library.json")
    with open(out_json, "w") as fh:
        json.dump(data, fh, separators=(",", ":"))
    size = os.path.getsize(out_json)
    print(f"Wrote {out_json} ({size/1024:.0f} KB): "
          f"{len(vh_parts)} VH x {len(vl_parts)} VL = {len(pairings)} pairings.")

    # embed into the SPA template for zero-server use
    tmpl = os.path.join(HERE, "index_template.html")
    if os.path.exists(tmpl):
        html = open(tmpl).read().replace(
            "/*__LIBRARY_JSON__*/null", json.dumps(data, separators=(",", ":")))
        with open(os.path.join(HERE, "index.html"), "w") as fh:
            fh.write(html)
        print(f"Embedded library into {os.path.join(HERE, 'index.html')}")
    return data


if __name__ == "__main__":
    build()
