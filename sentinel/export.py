"""Export developability reports to CSV and PDF.

- CSV is dependency-free (stdlib) and covers a single report or a batch
  leaderboard — the format teams drop straight into Excel.
- PDF renders a clean one-page candidate report (needs `reportlab`); import is
  lazy so CSV works even without it installed.
"""
from __future__ import annotations

import csv
import io
from typing import Dict, List


# --------------------------------------------------------------------------- #
# CSV
# --------------------------------------------------------------------------- #
def report_to_csv(report: Dict) -> str:
    """A single report as CSV: header block, axes, then liabilities."""
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(["Sentinel developability report"])
    w.writerow(["name", report["name"]])
    w.writerow(["composite_score", report["composite_score"]])
    w.writerow(["reference_n", report["reference"]["n"]])
    for c in report["chains"]:
        w.writerow([f"{c['chain']}_cdr3", c["cdrs"].get("cdr3", ""),
                    "germline_identity", c["germline_identity"]])
    w.writerow([])
    w.writerow(["axis", "value", "unit", "percentile", "flag"])
    for a in report["axes"]:
        w.writerow([a["label"], a["value"], a.get("unit", ""), a.get("percentile", ""), a["flag"]])
    for a in report.get("structure_axes", []):
        w.writerow([a["label"], a["value"], a.get("unit", ""), "", "structure"])
    w.writerow([])
    w.writerow(["liability", "residues", "chain", "imgt", "region", "severity", "note"])
    for h in report["liabilities"]:
        w.writerow([h["kind"], h["residues"], h["chain"], h["imgt"], h["region"],
                    h["severity"], h.get("note", "")])
    return buf.getvalue()


def batch_to_csv(reports: List[Dict]) -> str:
    """A batch as a leaderboard CSV: one row per candidate, one column per axis."""
    scored = [r for r in reports if "composite_score" in r]
    scored.sort(key=lambda r: -r["composite_score"])
    axis_keys, axis_labels = [], {}
    for r in scored:
        for a in r["axes"]:
            if a["key"] not in axis_labels:
                axis_keys.append(a["key"]); axis_labels[a["key"]] = a["label"]

    buf = io.StringIO()
    w = csv.writer(buf)
    header = (["rank", "name", "composite_score", "high_liabilities",
               "red_flags", "amber_flags"]
              + [f"{axis_labels[k]} (value)" for k in axis_keys]
              + [f"{axis_labels[k]} (flag)" for k in axis_keys])
    w.writerow(header)
    for i, r in enumerate(scored, 1):
        amap = {a["key"]: a for a in r["axes"]}
        reds = sum(1 for a in r["axes"] if a["flag"] == "red")
        ambers = sum(1 for a in r["axes"] if a["flag"] == "amber")
        row = [i, r["name"], r["composite_score"],
               r["liability_summary"]["counts"]["high"], reds, ambers]
        row += [amap.get(k, {}).get("value", "") for k in axis_keys]
        row += [amap.get(k, {}).get("flag", "") for k in axis_keys]
        w.writerow(row)
    for r in reports:
        if "error" in r:
            w.writerow(["-", r.get("name", "?"), "ERROR", r["error"]])
    return buf.getvalue()


# --------------------------------------------------------------------------- #
# PDF
# --------------------------------------------------------------------------- #
_FLAG_COLORS = {"green": "#2e9e63", "amber": "#c9860f", "red": "#cc4444", "na": "#888888"}


def report_to_pdf(report: Dict, path: str) -> str:
    """Render a one-page PDF report. Requires reportlab."""
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.units import mm
    from reportlab.lib import colors
    from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table,
                                    TableStyle)
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle

    styles = getSampleStyleSheet()
    h1 = ParagraphStyle("h1", parent=styles["Heading1"], fontSize=16, spaceAfter=2)
    sub = ParagraphStyle("sub", parent=styles["Normal"], fontSize=9, textColor=colors.grey)
    h2 = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=11, spaceBefore=10, spaceAfter=4)
    body = ParagraphStyle("body", parent=styles["Normal"], fontSize=9, leading=13)

    doc = SimpleDocTemplate(path, pagesize=A4, topMargin=18 * mm, bottomMargin=18 * mm,
                            leftMargin=18 * mm, rightMargin=18 * mm,
                            title=f"Sentinel report — {report['name']}")
    el = []
    band = ("Clean" if report["composite_score"] >= 80 else
            "Moderate" if report["composite_score"] >= 60 else "Elevated")
    el.append(Paragraph("Sentinel — developability report", h1))
    chains = " · ".join(f"{c['chain']} {c['germline_identity']*100:.0f}% germline · "
                        f"H3/L3 {c['cdrs'].get('cdr3','–')}" for c in report["chains"])
    el.append(Paragraph(f"{report['name']} — score "
                        f"<b>{report['composite_score']}/100</b> ({band} risk) · "
                        f"vs {report['reference']['n']} clinical antibodies", sub))
    el.append(Paragraph(chains, sub))
    el.append(Spacer(1, 6))
    el.append(Paragraph(report["summary"], body))

    # axes table
    el.append(Paragraph("Developability axes", h2))
    rows = [["Axis", "Value", "Percentile", "Flag"]]
    for a in report["axes"]:
        val = "n/a" if a["value"] is None else f"{a['value']}{(' '+a['unit']) if a.get('unit') else ''}"
        rows.append([a["label"], val,
                     "" if a.get("percentile") is None else f"P{a['percentile']:.0f}", a["flag"]])
    t = Table(rows, colWidths=[70 * mm, 35 * mm, 30 * mm, 25 * mm])
    ts = [("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1b2836")),
          ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
          ("FONTSIZE", (0, 0), (-1, -1), 8.5),
          ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#d0d7de")),
          ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f4f6f8")])]
    for i, a in enumerate(report["axes"], 1):
        ts.append(("TEXTCOLOR", (3, i), (3, i), colors.HexColor(_FLAG_COLORS.get(a["flag"], "#888"))))
    t.setStyle(TableStyle(ts))
    el.append(t)

    # liabilities table
    el.append(Paragraph(f"Sequence liabilities ({report['liability_summary']['total']})", h2))
    lrows = [["Severity", "Type", "Res", "Site", "Region"]]
    order = {"high": 0, "medium": 1, "low": 2}
    for h in sorted(report["liabilities"], key=lambda x: order.get(x["severity"], 9)):
        lrows.append([h["severity"], h["kind"], h["residues"], f"{h['chain']}:{h['imgt']}", h["region"]])
    if len(lrows) == 1:
        lrows.append(["—", "none", "", "", ""])
    lt = Table(lrows, colWidths=[22 * mm, 55 * mm, 18 * mm, 35 * mm, 30 * mm])
    lts = [("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1b2836")),
           ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
           ("FONTSIZE", (0, 0), (-1, -1), 8.5),
           ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#d0d7de"))]
    for i, h in enumerate(sorted(report["liabilities"], key=lambda x: order.get(x["severity"], 9)), 1):
        lts.append(("TEXTCOLOR", (0, i), (0, i),
                    colors.HexColor(_FLAG_COLORS["red" if h["severity"] == "high"
                                    else "amber" if h["severity"] == "medium" else "na"])))
    lt.setStyle(TableStyle(lts))
    el.append(lt)

    el.append(Spacer(1, 8))
    el.append(Paragraph("Sequence-only heuristics scored relative to a clinical antibody "
                        "reference set — not a substitute for wet-lab confirmation.", sub))
    doc.build(el)
    return path
