# Sentinel

**Live:** https://mini-duncan.github.io/Sentinel/ — to score your own sequences,
deploy the backend and click "Connect backend" (see [DEPLOY.md](DEPLOY.md)).

A sequence-first developability triage tool. Paste an antibody Fv (VH + VL) or a
nanobody VHH and get a scored report: CDR-aware sequence liabilities, biophysical
risk axes flagged green/amber/red **against the distribution of clinical-stage
therapeutic antibodies**, and an overall developability score — a "pre-flight
check" before committing lab resources.

This is the MVP slice from the build brief: single sequence → numbering → CDR ID
→ metric panel → radar/flag report → comparison to a clinical reference set. It
runs end-to-end today with **no GPU and no network** (numbering is pure Python).

## Status of this MVP

| Capability | State |
|---|---|
| IMGT numbering + CDR/framework ID (VH/VL/VHH) | ✅ working (AntPack) |
| Sequence-liability scans (deamidation, isomerization, N-glyc, unpaired Cys, oxidation, fragmentation, pyroGlu) | ✅ working, residue-level + CDR-aware |
| Biophysical axes (CDR hydrophobicity/aromaticity, net charge, pI, VH/VL charge asymmetry, CDR lengths) | ✅ working |
| Reference-relative percentile flags + composite score | ✅ working (1,093 clinical-stage antibodies from TheraSAbDab) |
| Radar + flag + liability report UI | ✅ working (self-contained HTML) |
| Batch ranking (CSV / FASTA) | ✅ working |
| Structure-derived TAP patch metrics (PSH/PPC/PNC/SFvCSP) | ✅ computed from any supplied PDB/mmCIF Fv (Biopython SASA); percentile-flagging awaits a structural baseline |
| Mutation designer (suggest fixes for flagged liabilities) | ✅ working — every candidate re-scored, with guardrails |
| Redesign loop (apply safe fixes together, before→after) | ✅ working — combined re-score, CDR3 preserved |
| Export — CSV (report + batch) and PDF (per candidate) | ✅ working — CLI, API, and in-browser download |
| Deep mutational scan — interactive CDR heatmap (offline) | ✅ every substitution scored, per library molecule |
| Validation framework — Sentinel axes vs experimental assays | ✅ script + Validation page (add Jain 2017 data — see VALIDATION.md) |
| Live web app — About page, deep-link permalinks, mobile layout | ✅ deployed (GitHub Pages) |
| Deploy kit — Dockerfile + Render blueprint, connect-backend UI | ✅ score your own sequence once the backend is deployed (see DEPLOY.md) |
| Designer web app (library / combination explorer / report) | ✅ working (static SPA + optional FastAPI backend) |
| Language-model predictors (polyspecificity, immunogenicity) | 🗺️ roadmap |

Everything is honest about what it is: the working metrics are established,
literature-grounded sequence/numbering heuristics — **not** models trained on
experimental aggregation/viscosity labels (those labels are scarce and largely
proprietary; accumulating them is the long-term moat, see Roadmap).

## Quick start

```bash
pip install -r requirements.txt          # just antpack; pipeline is stdlib otherwise

# Single antibody -> JSON + standalone HTML report
python -m sentinel.cli \
  --vh EVQLVESGGG...WGQGTLVTVSS \
  --vl DIQMTQSPSS...FGQGTKVEIK \
  --name trastuzumab --html
# opens: trastuzumab_report.html

# Nanobody (single VHH chain)
python -m sentinel.cli --vh QVQLVESGGG...VTVSS --name my_vhh

# Batch: rank candidates by developability score
python -m sentinel.cli --batch examples/candidates.csv -o batch.json
```

As a library:

```python
from sentinel import analyze
report = analyze(vh="EVQL...", vl="DIQM...", name="cand_01")
print(report["composite_score"], report["summary"])
```

## Designer web app

An interactive single-page app (`webapp/index.html`) with three modes:

- **Library** — a gallery of the clinical antibodies, each as a card with score,
  flag counts and high-liability count. Click for the full report.
- **Combination explorer** — pick VH parts and VL parts; every VH×VL pairing is
  scored and shown as a colour-coded heatmap plus a ranked leaderboard. Click any
  cell to see that (possibly chimeric) pairing's full report. This is the
  "mix molecules and combinations" designer surface.
- **Report** — the full cockpit (radar, axes, liabilities, structure metrics) for
  any library molecule, any pairing, or a sequence you paste (paste needs the
  backend; static mode browses the precomputed library).

Across Library and Combine there are **design filters**: minimum score, maximum
high-severity liabilities, and "require green on axis X". 

Runs two ways:

```bash
# 1) Static — no server. Rebuild the embedded library then open the file.
python -m webapp.build_library          # -> webapp/library.json + embeds into index.html
open webapp/index.html                  # works from file://, browses 9x9 = 81 pairings

# 2) Live backend — scores arbitrary sequences, serves the SPA.
pip install -r server/requirements.txt
uvicorn server.app:app --reload --port 8000   # SPA at http://localhost:8000
# then set API_BASE="http://localhost:8000" near the top of webapp/index.html
```

The SPA's `DataSource` layer tries the API when `API_BASE` is set and falls back
to the embedded/precomputed library otherwise — so the static demo and the
backend share one frontend.

## Mutation designer

Suggest point mutations that relieve a flagged liability while trying to preserve
the binding surface. Every candidate is **applied and re-scored through the full
pipeline**, so each suggestion is evidence-backed rather than a lookup:

```bash
python -m sentinel.cli --vh EVQL... --vl DIQM... --suggest-fixes
```

```
[recommended] NG@VH:62 → N62Q   clears=True Δ=+4.0 guardrail(highΔ=-1,redΔ=+0) binding-risk=medium
              Asn→Gln removes the deamidation-prone Asn (conservative).
[caution    ] DG@VH:110 → D110E clears=True Δ=+4.0 guardrail(highΔ=-1,redΔ=+0) binding-risk=high
              Asp→Glu removes the isomerization-prone Asp (conservative).
```

Each suggestion reports: whether it clears the target liability, the change in
composite score, guardrails (new high-severity liabilities / new red-flag axes
introduced), BLOSUM62 conservativeness, and a binding-risk label (CDR3 > CDR1/2 >
framework). Ranking prefers fixes that clear the target, don't regress the score
or trip a new red flag, are conservative, and stay away from the paratope — CDR3
edits are never auto-labelled "recommended". Also available in the web app (a
panel on every report) and via `POST /api/suggest`.

These are heuristics: the tool flags which liabilities are *safe to try*, not
which will retain affinity — validate experimentally.

## Redesign loop

Closes the loop on the mutation designer: selects a set of non-conflicting fixes,
applies them to the sequence, and **re-scores the combined variant** (so mutation
interactions are captured, not just summed deltas). The default `safe` strategy
applies only "recommended" fixes and deliberately leaves CDR3 / binding-critical
sites untouched, reporting them as skipped for manual review.

```bash
python -m sentinel.cli --vh EVQL... --vl DIQM... --redesign
# trastuzumab: redesign [safe] score 84.0 -> 92.0 (Δ+8.0) · high-liab 2 -> 1
#   applied: N62Q, D36E, N36Q   (cleared 3 liabilities, CDR-H3 preserved)
```

Also `POST /api/redesign` and a panel in the web app on every report: it shows
score before→after, the applied mutations, cleared liabilities, the redesigned
sequence with mutated residues highlighted, and a one-click view of the
redesigned molecule's full report. `strategy="aggressive"` also considers
CDR-region fixes that clear their target without lowering the score.

## Export (CSV / PDF)

Download a candidate or a batch for sharing or Excel. CSV is stdlib-only; PDF
uses reportlab.

```bash
python -m sentinel.cli --vh EVQL... --vl DIQM... --name cand01 --csv --pdf
python -m sentinel.cli --batch candidates.csv --csv        # ranked leaderboard CSV
```

In the web app, every report has **⤓ CSV** (generated in-browser, works offline)
and **⤓ PDF** (browser "Save as PDF" via a print stylesheet); the combination
explorer has a **⤓ CSV** for the current leaderboard. The backend also serves
`POST /api/export/csv` and `POST /api/export/pdf` for automation.

## Deep mutational scan

Every single-residue substitution at every CDR position is scored (~0.5 ms each),
so the whole library ships with a precomputed scan rendered as an interactive
heatmap on each report — you can see at a glance which positions are liabilities
and which substitutions rescue them. Live for pasted sequences via `POST /api/scan`
(or `sentinel.scan.deep_scan`).

## Validation & data upgrades

Sentinel's axes are literature-grounded heuristics; the **Validation** tab proves
how well they track real wet-lab assays. `sentinel/validation.py` correlates every
axis against an experimental panel (Spearman) — the standard being Jain et al. 2017
(PNAS), 137 clinical antibodies × 12 assays. See **[VALIDATION.md](VALIDATION.md)**
for the exact, copy-paste steps to (a) expand the reference set to the full
TheraSAbDab and (b) run the Jain 2017 validation. These are the two upgrades that
move the tool from "plausible" to "demonstrably works."

## Version control

The repo ships with an MIT `LICENSE` and a `.gitignore` (generated reports, the
embedded `webapp/index.html`, and `webapp/library.json` are build artifacts and
are ignored — regenerate with `python -m webapp.build_library`).

```bash
git init && git add -A && git commit -m "Antibody developability cockpit"
```

A database (e.g. Supabase) is **not needed yet** — the SPA is static and the API
is stateless. Add one when you build user accounts, saved designs, and captured
experimental outcomes (the roadmap's data moat).

## Architecture

```
sequence ─▶ numbering.py ─▶ liabilities.py ─┐
           (AntPack IMGT,   (motif scans,    │
            CDR/fmwk map)    CDR-weighted)    ├─▶ scoring.py ─▶ report JSON ─▶ web/report.html
                        ─▶ biophysics.py ─────┤   (percentile flags,          (radar + flags +
                           (+ structure.py)   │    composite score,            liability table)
                        ─▶ reference.py ──────┘    risk summary)
```

- **numbering.py** — AntPack IMGT numbering; pairs every input residue with its
  IMGT code + region label so liabilities report exact sites. VH/VL(κ/λ)/VHH.
- **liabilities.py** — deamidation (NG/NS…), isomerization (DG/DS…), N-glyc
  sequon N-X-[S/T], unpaired/CDR cysteine, Met/Trp oxidation, Asp-Pro
  fragmentation, N-terminal pyroGlu. Severity escalates inside CDRs.
- **biophysics.py** — CDR hydrophobicity (Eisenberg), CDR aromatic fraction, Fv
  net charge & pI (Henderson-Hasselbalch), VH/VL charge asymmetry at pH 5.5
  (Sharma-style viscosity proxy), CDR-H3 / total CDR length (TAP metrics).
- **reference.py** — computes the same metrics across 1,093 clinical-stage
  antibodies (TheraSAbDab) to give percentile baselines. Refresh from any CSV in
  one command (`python -m sentinel.reference import`).
- **scoring.py** — tail-focused percentile→risk mapping (an antibody at the
  clinical median scores clean), composite 0-100, plain-language summary.
- **structure.py** — `StructureProvider` interface; ships with a null provider so
  structure-dependent metrics degrade gracefully instead of being faked.

## Structure metrics (TAP PSH / PPC / PNC / SFvCSP)

The four structure-derived TAP metrics need a 3D Fv model. `PDBStructureProvider`
computes them from **any PDB/mmCIF** — an X-ray/cryo-EM structure or a prediction
from ABodyBuilder2 (ImmuneBuilder) / IgFold:

```bash
python -m sentinel.cli --vh EVQL... --vl DIQM... --pdb my_fv.pdb --html
```

```python
from sentinel import analyze
report = analyze(vh=..., vl=..., pdb="my_fv.pdb")   # structure_axes populated
```

How it works: each chain in the file is renumbered independently with AntPack
(so it ignores the file's own numbering), per-residue SASA is computed with
Biopython's Shrake–Rupley, and PSH/PPC/PNC/SFvCSP are evaluated over the CDR
vicinity (CDR residues + framework within 4 Å). SASA can be cross-checked against
`freesasa` — on identical coordinates the two engines agree to within ~1% in the
test suite.

To predict structures rather than supply them, wrap a predictor in the same
interface:

```python
from sentinel.structure import StructureProvider, FvStructure, SurfResidue

class ABodyBuilderProvider(StructureProvider):
    name = "abodybuilder2"
    def predict(self, fv) -> FvStructure:
        # run ImmuneBuilder on fv.heavy/fv.light, write a PDB, then reuse
        # PDBStructureProvider to number + compute SASA, or build SurfResidues here.
        ...
```

Note: the four axes are currently computed and shown **unflagged** — flagging
them green/amber/red needs the same metrics over a set of *clinical* structures
(predict structures for the TheraSAbDab reference set); until then absolute TAP
numeric thresholds are not asserted. See `examples/structure_demo.html` for a run
against a synthetic (non-biological) geometry that exercises the machinery.

## Reference set (real clinical distribution)

Percentiles are computed against **1,093 clinical-stage antibodies** imported
from TheraSAbDab — every green/amber/red flag is positioned within the real
clinical distribution, not an arbitrary threshold. Import numbers each sequence
with AntPack and keeps only rows that resolve to a valid paired Fv (fragments,
bispecific-only rows and non-antibody entries are skipped).

Rebuild or refresh it from any CSV of Fv sequences (use `columns` first to see
the header names, then `import`):

```bash
python -m sentinel.reference columns TheraSAbDab.csv          # list column names
python -m sentinel.reference import  TheraSAbDab.csv \
    --vh-col HeavySequence --vl-col LightSequence --name-col Therapeutic
python -m webapp.build_library                                # re-embed the baseline
```

The browsable gallery / combination explorer is a separate curated showcase
(`webapp/showcase_panel.json`, 9 well-known mAbs) so its N×N pairing matrix stays
small — it is decoupled from the percentile reference above.

## Tests

```bash
python -m tests.test_pipeline   # 26 checks: numbering, charge physics, liability
                                # detection, reference-relative scoring, degradation,
                                # structure provider + TAP metrics + dual-SASA cross-check
```

## Roadmap (keeps both the portfolio and startup paths open)

Near term
- Structure *prediction* (ABodyBuilder2/IgFold) feeding the existing PDB provider; cache models.
  (Computing TAP metrics from a supplied structure is already done.)
- Structural clinical baseline → percentile-flag PSH/PPC/PNC/SFvCSP (predict structures for TheraSAbDab).
- 3D Fv viewer (Mol*/NGL) with liability hotspots painted on the surface.
- κ/λ- and isotype-stratified reference baselines (the full TheraSAbDab distribution is already the default panel).

Product / moat
- Language-model axes (AntiBERTy/ESM) for polyspecificity and MHC-II
  immunogenicity, trained/benchmarked on Therapeutics Data Commons tasks.
- "Suggest a fix" mode: point mutations that relieve a flagged liability while
  preserving the CDR binding surface.
- User accounts + saved projects, and capture of user-provided experimental
  outcomes → replace heuristics with models trained on real labels (the data moat).

## What this is not

Sequence-only heuristics for triage, not a wet-lab replacement. Scores are
relative to a reference antibody distribution (1,093 clinical-stage TheraSAbDab
Fvs), not calibrated failure probabilities.
```
