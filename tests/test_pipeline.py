"""Correctness checks for the developability pipeline. Run: python -m tests.test_pipeline"""
import math
from sentinel import analyze
from sentinel.numbering import build_fv
from sentinel.biophysics import _isoelectric_point, _charge_at_pH, compute_biophysics

TRAS_VH = ("EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTIS"
           "ADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS")
TRAS_VL = ("DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFT"
           "LTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK")

passed = 0
def check(name, cond):
    global passed
    assert cond, "FAILED: " + name
    passed += 1
    print("  ok:", name)

# 1. Numbering: exact reconstruction + correct chain typing + known CDR-H3.
fv = build_fv(TRAS_VH, TRAS_VL)
check("VH numbered as heavy", fv.heavy.chain_type == "H")
check("VL numbered as kappa", fv.light.chain_type == "K")
check("lossless reconstruction", fv.heavy.numbered_sequence == TRAS_VH)
check("trastuzumab CDR-H3 == SRWGGDGFYAMDY", fv.heavy.cdrs["cdr3"] == "SRWGGDGFYAMDY")
check("germline identity in [0,1]", 0.0 <= fv.heavy.germline_identity <= 1.0)

# 2. Charge/pI physics: neutral peptide pI ~ its own crossover; monotonic charge.
check("charge decreases with pH", _charge_at_pH("KKKDDD", 3) > _charge_at_pH("KKKDDD", 11))
check("pI brackets zero charge", abs(_charge_at_pH("KKKDDDEE", _isoelectric_point("KKKDDDEE"))) < 0.1)
check("poly-K is basic (pI>9)", _isoelectric_point("KKKKKK") > 9)
check("poly-E is acidic (pI<5)", _isoelectric_point("EEEEEE") < 5)

# 3. Liability detection: trastuzumab has the known NG (CDR-H2) and DG (CDR-H3).
rep = analyze(vh=TRAS_VH, vl=TRAS_VL, name="tras")
kinds = {(h["kind"], h["residues"], h["region"]) for h in rep["liabilities"]}
check("detects NG deamidation in a CDR",
      any(k[1] == "NG" and k[2].startswith("cdr") for k in kinds))
check("detects DG isomerization in a CDR",
      any(k[1] == "DG" and k[2].startswith("cdr") for k in kinds))

# 4. Reference-relative scoring: a clinical antibody scores 'clean' (>=80),
#    a hydrophobic/aromatic/long-CDR variant scores much lower.
BAD_VH = TRAS_VH.replace("SRWGGDGFYAMDY", "SRWFWLWFVWCWNGTFWYAMDY")
bad = analyze(vh=BAD_VH, vl=TRAS_VL, name="bad")
check("clinical antibody scores clean (>=80)", rep["composite_score"] >= 80)
check("liability-rich variant scores worse", bad["composite_score"] < rep["composite_score"] - 30)
check("variant raises a red flag", any(a["flag"] == "red" for a in bad["axes"]))

# 5. Graceful degradation: VHH has no VH/VL charge asymmetry, structure metrics off.
vhh = analyze(vh=TRAS_VH, name="vhh")
asym = next(a for a in vhh["axes"] if a["key"] == "charge_asymmetry")
check("charge asymmetry n/a for lone VHH", asym["flag"] == "na")
check("structure metrics reported unavailable", vhh["structure"]["available"] is False)

# 6. Score bounds.
check("score within [0,100]", 0 <= bad["composite_score"] <= 100)

# 7. Structure path: build a controlled synthetic PDB, run the provider, and
#    confirm numbering recovery, SASA bounds, TAP metrics, and cross-engine
#    agreement. (Geometry is synthetic; this validates the machinery.)
import os, tempfile
from tests.synth_structure import write_synthetic_pdb
from sentinel.structure_pdb import PDBStructureProvider, sasa_freesasa
from sentinel.structure import tap_metrics, cdr_vicinity
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

pdb = os.path.join(tempfile.gettempdir(), "abc_synth_fv.pdb")
write_synthetic_pdb(pdb, TRAS_VH, TRAS_VL)
st = PDBStructureProvider(pdb).predict(None)
check("provider recovers a structure", st.available and len(st.residues) > 150)
check("both VH and VL chains recovered", {"H", "K"} <= {r.chain_type for r in st.residues})
check("rel_sasa within [0,1]", all(0.0 <= r.rel_sasa <= 1.0 for r in st.residues))
cdrs = [r for r in st.residues if r.in_cdr]
check("CDR residues present in structure", len(cdrs) > 20)
check("CDR vicinity superset of CDRs", len(cdr_vicinity(st)) >= len(cdrs))
tm = tap_metrics(st)
check("all four TAP metrics computed", all(tm[k] is not None for k in ("psh", "ppc", "pnc", "sfvcsp")))

m = list(PDBParser(QUIET=True).get_structure("x", pdb))[0]
ShrakeRupley().compute(m, level="R")
bp = sum(getattr(r, "sasa", 0.0) for r in m.get_residues())
fs = sasa_freesasa(pdb)["total"]
check("Biopython and freesasa SASA agree within 20%", 0.8 <= bp / fs <= 1.25)

rep_s = analyze(vh=TRAS_VH, vl=TRAS_VL, name="tras_struct", pdb=pdb)
check("structure axes populated in report", len(rep_s["structure_axes"]) == 4)
check("sequence-only report still degrades gracefully",
      analyze(vh=TRAS_VH, vl=TRAS_VL, name="noseq")["structure"]["available"] is False)

# 8. Mutation designer: proposes fixes for trastuzumab's known hotspots, with
#    working guardrails (CDR3 edits demoted; re-scored evidence attached).
from sentinel.mutations import suggest_fixes
fx = suggest_fixes(vh=TRAS_VH, vl=TRAS_VL)
S = fx["suggestions"]
check("suggests at least one fix", len(S) > 0)
check("every suggestion was re-scored (has delta)", all("delta_score" in s for s in S))
ng = [s for s in S if s["from_aa"] == "N" and s["to_aa"] == "Q" and "62" in s["imgt"]]
check("proposes N62Q for the CDR-H2 deamidation site", len(ng) == 1)
check("N62Q clears the target liability", ng[0]["clears_target"] is True)
check("N62Q does not introduce new high liabilities", ng[0]["new_high_liabilities"] <= 0)
cdr3 = [s for s in S if s["region"] == "cdr3"]
check("CDR3 fixes are flagged high binding-risk", all(s["binding_risk"] == "high" for s in cdr3))
check("no CDR3 fix is auto-labelled 'recommended'",
      all(s["verdict"] != "recommended" for s in cdr3))

# 9. Redesign loop: applies safe fixes together, improves score, clears
#    liabilities, preserves CDR3, and length is unchanged.
from sentinel.redesign import redesign, apply_mutations
rd = redesign(vh=TRAS_VH, vl=TRAS_VL, strategy="safe")
check("redesign improves (or holds) the score", rd["after"]["score"] >= rd["before"]["score"])
check("redesign applies at least one mutation", len(rd["applied"]) >= 1)
check("redesign clears at least one liability", len(rd["cleared_liabilities"]) >= 1)
check("redesign introduces no new liabilities", len(rd["introduced_liabilities"]) == 0)
check("redesign reduces high-severity liabilities",
      rd["after"]["high_liabilities"] <= rd["before"]["high_liabilities"])
check("redesigned VH is same length (point substitutions)", len(rd["after"]["vh"]) == len(TRAS_VH))
check("CDR-H3 preserved by safe redesign",
      rd["after"]["cdrs"]["VH"]["cdr3"] == rd["before"]["cdrs"]["VH"]["cdr3"])
check("no applied mutation lands in CDR3", all(m["region"] != "cdr3" for m in rd["applied"]))
check("redesigned sequence actually differs from original", rd["after"]["vh"] != TRAS_VH)

# 10. Export: CSV (report + batch) and PDF render correctly.
from sentinel.export import report_to_csv, batch_to_csv, report_to_pdf
csv_rep = report_to_csv(rep)
check("report CSV has the score line", "composite_score" in csv_rep)
check("report CSV lists axes and liabilities",
      "axis,value,unit,percentile,flag" in csv_rep and "liability,residues" in csv_rep)
bcsv = batch_to_csv([rep, analyze(vh=TRAS_VH, vl=TRAS_VL, name="dup")])
check("batch CSV has a rank header", bcsv.splitlines()[0].startswith("rank,name,composite_score"))
check("batch CSV has one row per candidate", len(bcsv.strip().splitlines()) == 3)  # header + 2
pdf_path = os.path.join(tempfile.gettempdir(), "abc_report.pdf")
report_to_pdf(rep, pdf_path)
with open(pdf_path, "rb") as fh:
    head = fh.read(5)
check("PDF file starts with %PDF", head == b"%PDF-")
check("PDF is non-trivial in size", os.path.getsize(pdf_path) > 1500)

# 11. Deep mutational scan: covers every CDR position, deltas are relative to
#     baseline, and it recovers the known rescue mutations.
from sentinel.scan import deep_scan
ds = deep_scan(vh=TRAS_VH, vl=TRAS_VL)
check("scan covers CDR positions", len(ds["positions"]) > 30)
check("scan baseline matches analyze", ds["baseline"] == rep["composite_score"])
h62 = next(p for p in ds["positions"] if p["chain"] == "VH" and p["imgt"] == "62")
check("scan finds N at the CDR-H2 deamidation site", h62["wt"] == "N")
check("best substitution at N62 improves the score", h62["best_delta"] > 0)
check("wild-type residue has no delta entry", "N" not in h62["deltas"])
h110 = next(p for p in ds["positions"] if p["chain"] == "VH" and p["imgt"] == "110")
check("D110E is the rescue at the isomerization site",
      h110["wt"] == "D" and h110["best_aa"] == "E")

# 12. Validation: Spearman is correct and recovers a constructed correlation.
from sentinel.validation import spearman, validate
check("spearman perfect positive == 1", round(spearman([1,2,3,4,5],[2,4,6,8,10]),3) == 1.0)
check("spearman perfect negative == -1", round(spearman([1,2,3,4,5],[9,7,5,3,1]),3) == -1.0)
import csv as _csv, tempfile as _tf, os as _os, json as _json
_rows = []
for _ab in __import__("json").load(open(
        _os.path.join(_os.path.dirname(__file__), "..", "sentinel", "data", "reference_panel.json")))["antibodies"]:
    _r = analyze(vh=_ab["vh"], vl=_ab["vl"], name=_ab["name"])
    _h = next(a["value"] for a in _r["axes"] if a["key"] == "cdr_hydrophobicity")
    _rows.append({"Name": _ab["name"], "Heavy": _ab["vh"], "Light": _ab["vl"],
                  "HIC": _h * 100})   # HIC constructed to track hydrophobicity exactly
_p = _os.path.join(_tf.gettempdir(), "abc_val.csv")
with open(_p, "w", newline="") as _fh:
    _w = _csv.DictWriter(_fh, fieldnames=["Name", "Heavy", "Light", "HIC"]); _w.writeheader(); _w.writerows(_rows)
_res = validate(_p, "Heavy", "Light", ["HIC"], "Name")
check("validation scores every antibody", _res["n"] == len(_rows))
check("validation recovers CDR-hydrophobicity↔HIC as top predictor",
      _res["best_per_assay"]["HIC"]["axis"] == "cdr_hydrophobicity" and _res["best_per_assay"]["HIC"]["spearman"] > 0.9)

print(f"\nAll {passed} checks passed.")
