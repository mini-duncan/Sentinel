# Data upgrades — exact steps

Two upgrades turn Sentinel from "plausible heuristics" into "demonstrably works."
Both need a dataset you download once; every command below is copy-paste. Run
them from the repo root: `cd ~/Documents/GitHub/Sentinel`.

---

## A. Expand the reference set (TheraSAbDab) — makes the percentiles real

> **Status: done** — the panel now holds **1,093 clinical-stage antibodies**
> (`sentinel/data/reference_panel.json`). The steps below are the reproducible
> process; re-run them to refresh from a newer TheraSAbDab download.

Swapping in the full clinical-stage set makes every green/amber/red flag
statistically meaningful instead of relative to a 9-antibody seed.

**Step 1 — download TheraSAbDab.**
Go to https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabdab/therasabdab/search/
→ click **Download** (top of the table) → save the CSV as `therasabdab.csv` in the
repo root. (It's free, public, no login.)

**Step 2 — check the column names.** Print them so you pass the right ones:
```bash
python -m sentinel.reference columns therasabdab.csv
```
For the current TheraSAbDab download they are `HeavySequence`, `LightSequence`,
and `Therapeutic`. (If your download differs, use whatever this prints.)

**Step 3 — import it into the reference panel.**
```bash
python -m sentinel.reference import therasabdab.csv \
    --vh-col HeavySequence --vl-col LightSequence --name-col Therapeutic
```
Expect `Wrote ~1093 antibodies …`. The importer QC-numbers every sequence and
**won't overwrite your panel if it parses 0** — if you see a "0 antibodies"
error it just prints the real column names; fix `--vh-col/--vl-col` and re-run.

**Step 4 — rebuild the site so the new baseline is embedded.**
```bash
python -m webapp.build_library
```

**Step 5 — verify, then commit.**
```bash
python -m sentinel.reference          # prints "Reference panel: n=<large number>"
python -m tests.test_pipeline         # should still pass
git add -A && git commit -m "Expand reference set to full TheraSAbDab" && git push
```
The live site now scores against hundreds of clinical antibodies.

---

## B. Validate against experiment (Jain 2017) — the credibility centrepiece

This proves the free sequence signal tracks real wet-lab measurements, and fills
the **Validation** tab on the site.

**Step 1 — get the Jain 2017 dataset.**
Paper: Jain et al., *"Biophysical properties of the clinical-stage antibody
landscape,"* PNAS 2017 (114:944). Open the article
(https://www.pnas.org/doi/10.1073/pnas.1616408114) → **Supporting Information** →
download **Dataset S1** (the spreadsheet of 137 antibodies with their assay
values). Save it.

**Step 2 — make a CSV with sequences + assays.** Jain's Dataset S1 has the assay
measurements (HIC retention time, AC-SINS Δλmax, CSI-BLI, CIC, PSR/poly-specificity,
Tm, etc.). You need the **VH/VL sequences** alongside them — get those from the
companion sequence table in the same SI, or by matching the antibody names to
their sequences in TheraSAbDab (part A). Assemble one CSV, `jain2017.csv`, with a
row per antibody and columns like:

```
Name, Heavy, Light, HIC, AC-SINS, CIC, PSR, Tm
```

**Step 3 — run the validation.**
```bash
python -m sentinel.validation jain2017.csv \
    --vh-col Heavy --vl-col Light --name-col Name \
    --assays HIC AC-SINS CIC PSR Tm
```
It prints the best-correlated axis per assay and writes `webapp/validation.json`.
You're looking for the **physically-expected pairs** to light up — e.g. CDR
hydrophobicity ↔ HIC, CDR aromatic content ↔ PSR, VH/VL charge asymmetry ↔ AC-SINS.

**Step 4 — rebuild + publish.**
```bash
python -m webapp.build_library
git add -A && git commit -m "Add experimental validation (Jain 2017)" && git push
```
The **Validation** tab now shows the correlation matrix with real numbers — the
single most convincing thing on the site for a portfolio reviewer.

---

## Why this order
Do **A first** — you'll reuse TheraSAbDab sequences to fill in the sequences Jain's
assay table is missing, so A makes B easier. Together they move Sentinel from
"nicely engineered heuristics" to "validated, clinically-grounded triage."
