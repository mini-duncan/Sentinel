"""Command-line entry point.

Single sequence:
    python -m sentinel.cli --vh EVQL... --vl DIQM... --name trastuzumab
    python -m sentinel.cli --vh EVQL...                      # nanobody / VHH

Batch (CSV with columns name,vh,vl  or  FASTA):
    python -m sentinel.cli --batch candidates.csv -o out.json

Writes a report JSON and, with --html, a self-contained report you can open in
a browser (single-sequence) using web/report.html as the viewer template.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from typing import Dict, List

from .scoring import analyze


def _read_csv(path: str) -> List[Dict]:
    out = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            out.append({"name": row.get("name") or f"row{len(out)}",
                        "vh": (row.get("vh") or "").strip() or None,
                        "vl": (row.get("vl") or "").strip() or None})
    return out


def _read_fasta(path: str) -> List[Dict]:
    recs, name, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    recs.append({"name": name, "vh": "".join(seq), "vl": None})
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        recs.append({"name": name, "vh": "".join(seq), "vl": None})
    return recs


def _embed_html(report: Dict, template_path: str) -> str:
    with open(template_path) as fh:
        html = fh.read()
    payload = json.dumps(report)
    return html.replace("/*__REPORT_JSON__*/null", payload)


def main(argv=None):
    p = argparse.ArgumentParser(prog="sentinel", description="Antibody developability report.")
    p.add_argument("--vh"); p.add_argument("--vl")
    p.add_argument("--name", default="candidate")
    p.add_argument("--pdb", help="Optional PDB/mmCIF Fv model -> activates TAP structure metrics.")
    p.add_argument("--batch", help="CSV (name,vh,vl) or FASTA of candidates.")
    p.add_argument("--scheme", default="imgt", choices=["imgt", "kabat", "martin", "aho"])
    p.add_argument("-o", "--out", default=None, help="Output JSON path.")
    p.add_argument("--html", action="store_true", help="Also emit standalone HTML report (single seq).")
    p.add_argument("--suggest-fixes", action="store_true",
                   help="Print ranked point-mutation suggestions for flagged liabilities.")
    p.add_argument("--redesign", action="store_true",
                   help="Apply the safe fixes together and print the before->after redesign.")
    p.add_argument("--strategy", default="safe", choices=["safe", "aggressive"],
                   help="Redesign strategy (default: safe = recommended fixes only, no CDR3 edits).")
    p.add_argument("--csv", action="store_true", help="Also write a CSV export.")
    p.add_argument("--pdf", action="store_true", help="Also write a one-page PDF report (single seq).")
    args = p.parse_args(argv)

    if args.batch:
        recs = (_read_fasta(args.batch) if args.batch.lower().endswith((".fa", ".fasta"))
                else _read_csv(args.batch))
        reports = []
        for r in recs:
            try:
                reports.append(analyze(vh=r["vh"], vl=r["vl"], name=r["name"], scheme=args.scheme))
            except Exception as e:  # keep going on bad rows
                reports.append({"name": r["name"], "error": str(e)})
        result = {"batch": reports,
                  "ranking": sorted(
                      [x for x in reports if "composite_score" in x],
                      key=lambda x: -x["composite_score"])}
        out = args.out or "batch_report.json"
        with open(out, "w") as fh:
            json.dump(result, fh, indent=2)
        ok = [x for x in reports if "composite_score" in x]
        print(f"Scored {len(ok)}/{len(reports)} candidates -> {out}")
        for x in result["ranking"]:
            print(f"  {x['composite_score']:5.1f}  {x['name']}")
        if args.csv:
            from .export import batch_to_csv
            cpath = os.path.splitext(out)[0] + ".csv"
            with open(cpath, "w", newline="") as fh:
                fh.write(batch_to_csv(reports))
            print(f"  CSV leaderboard -> {cpath}")
        return

    if not args.vh and not args.vl:
        p.error("Provide --vh and/or --vl, or --batch.")
    if args.redesign:
        from .redesign import redesign
        r = redesign(vh=args.vh, vl=args.vl, scheme=args.scheme, strategy=args.strategy)
        print(f"{args.name}: redesign [{r['strategy']}] "
              f"score {r['before']['score']} -> {r['after']['score']} (Δ{r['delta_score']:+}) · "
              f"high-liab {r['before']['high_liabilities']} -> {r['after']['high_liabilities']}")
        print("  applied:")
        for m in r["applied"]:
            print(f"    {m['mutation']:30s} {m['rationale']}")
        if r["skipped"]:
            print("  left for manual review:")
            for s in r["skipped"]:
                print(f"    {s['mutation']:30s} {s['reason']}")
        print(f"  cleared: {', '.join(r['cleared_liabilities']) or 'none'}")
        print(f"  redesigned VH: {r['after']['vh']}")
        if r["after"].get("vl"):
            print(f"  redesigned VL: {r['after']['vl']}")
        return
    if args.suggest_fixes:
        from .mutations import suggest_fixes
        fx = suggest_fixes(vh=args.vh, vl=args.vl, scheme=args.scheme)
        print(f"{args.name}: baseline {fx['baseline_score']}/100 — "
              f"{len(fx['suggestions'])} fix suggestions across {fx['n_targets']} sites")
        for s in fx["suggestions"]:
            print(f"  [{s['verdict']:11s}] {s['mutation']:32s} "
                  f"clears={s['clears_target']} Δ={s['delta_score']:+.1f} "
                  f"guardrail(highΔ={s['new_high_liabilities']:+d},redΔ={s['new_red_flags']:+d}) "
                  f"binding-risk={s['binding_risk']}")
            print(f"                {s['rationale']}")
        return

    report = analyze(vh=args.vh, vl=args.vl, name=args.name, scheme=args.scheme, pdb=args.pdb)
    out = args.out or f"{args.name}_report.json"
    with open(out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(f"{report['name']}: score {report['composite_score']}/100 -> {out}")
    print("  " + report["summary"])

    if args.html:
        tmpl = os.path.join(os.path.dirname(__file__), "..", "web", "report.html")
        html = _embed_html(report, tmpl)
        hout = os.path.splitext(out)[0] + ".html"
        with open(hout, "w") as fh:
            fh.write(html)
        print(f"  HTML report -> {hout}")
    if args.csv:
        from .export import report_to_csv
        cpath = os.path.splitext(out)[0] + ".csv"
        with open(cpath, "w", newline="") as fh:
            fh.write(report_to_csv(report))
        print(f"  CSV -> {cpath}")
    if args.pdf:
        from .export import report_to_pdf
        ppath = os.path.splitext(out)[0] + ".pdf"
        report_to_pdf(report, ppath)
        print(f"  PDF -> {ppath}")


if __name__ == "__main__":
    main()
