"""FastAPI backend for the Sentinel designer.

The SPA runs statically off an embedded library by default; point it at this
backend (set API_BASE in webapp/index.html) to score arbitrary sequences live
and to serve the library dynamically.

Run:
    pip install fastapi uvicorn
    uvicorn server.app:app --reload --port 8000

Endpoints:
    GET  /api/health                 -> {"ok": true}
    GET  /api/library                -> precomputed library.json (if built)
    POST /api/analyze  {vh,vl,name}  -> full developability report
    POST /api/pairings {vhs:[...], vls:[...]} -> scored VHxVL grid (live)
"""
from __future__ import annotations

import json
import os
from typing import List, Optional

import io
import tempfile

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles
from fastapi.responses import PlainTextResponse, FileResponse
from pydantic import BaseModel

from sentinel.scoring import analyze
from sentinel.mutations import suggest_fixes
from sentinel.redesign import redesign
from sentinel.export import report_to_csv, report_to_pdf
from sentinel.scan import deep_scan

app = FastAPI(title="Sentinel", version="0.2.0")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["*"], allow_headers=["*"])

ROOT = os.path.dirname(os.path.dirname(__file__))
LIBRARY_JSON = os.path.join(ROOT, "webapp", "library.json")


class AnalyzeReq(BaseModel):
    vh: Optional[str] = None
    vl: Optional[str] = None
    name: str = "custom"
    scheme: str = "imgt"
    pdb: Optional[str] = None       # server-side path to a PDB/mmCIF Fv model
    strategy: str = "safe"          # redesign strategy: safe | aggressive


class PairReq(BaseModel):
    vhs: List[str]
    vls: List[str]


@app.get("/api/health")
def health():
    return {"ok": True, "version": app.version}


@app.get("/api/library")
def library():
    if not os.path.exists(LIBRARY_JSON):
        raise HTTPException(404, "library.json not built — run `python -m webapp.build_library`.")
    with open(LIBRARY_JSON) as fh:
        return json.load(fh)


@app.post("/api/analyze")
def analyze_endpoint(req: AnalyzeReq):
    if not req.vh and not req.vl:
        raise HTTPException(400, "Provide vh and/or vl.")
    try:
        return analyze(vh=req.vh, vl=req.vl, name=req.name, scheme=req.scheme, pdb=req.pdb)
    except ValueError as e:
        raise HTTPException(422, str(e))


@app.post("/api/suggest")
def suggest_endpoint(req: AnalyzeReq):
    """Ranked point-mutation suggestions to relieve flagged liabilities."""
    if not req.vh and not req.vl:
        raise HTTPException(400, "Provide vh and/or vl.")
    try:
        return suggest_fixes(vh=req.vh, vl=req.vl, scheme=req.scheme)
    except ValueError as e:
        raise HTTPException(422, str(e))


@app.post("/api/redesign")
def redesign_endpoint(req: AnalyzeReq):
    """Apply the safe fixes together; return before/after reports and the
    redesigned sequences."""
    if not req.vh and not req.vl:
        raise HTTPException(400, "Provide vh and/or vl.")
    try:
        return redesign(vh=req.vh, vl=req.vl, scheme=req.scheme, strategy=req.strategy)
    except ValueError as e:
        raise HTTPException(422, str(e))


@app.post("/api/scan")
def scan_endpoint(req: AnalyzeReq):
    """Deep mutational scan (every substitution at every CDR position)."""
    if not req.vh and not req.vl:
        raise HTTPException(400, "Provide vh and/or vl.")
    try:
        return deep_scan(vh=req.vh, vl=req.vl, scheme=req.scheme)
    except ValueError as e:
        raise HTTPException(422, str(e))


@app.post("/api/export/csv", response_class=PlainTextResponse)
def export_csv(req: AnalyzeReq):
    if not req.vh and not req.vl:
        raise HTTPException(400, "Provide vh and/or vl.")
    try:
        rep = analyze(vh=req.vh, vl=req.vl, name=req.name, scheme=req.scheme, pdb=req.pdb)
    except ValueError as e:
        raise HTTPException(422, str(e))
    return PlainTextResponse(report_to_csv(rep), headers={
        "Content-Disposition": f'attachment; filename="{req.name}_report.csv"'})


@app.post("/api/export/pdf")
def export_pdf(req: AnalyzeReq):
    if not req.vh and not req.vl:
        raise HTTPException(400, "Provide vh and/or vl.")
    try:
        rep = analyze(vh=req.vh, vl=req.vl, name=req.name, scheme=req.scheme, pdb=req.pdb)
    except ValueError as e:
        raise HTTPException(422, str(e))
    path = tempfile.NamedTemporaryFile(suffix=".pdf", delete=False).name
    report_to_pdf(rep, path)
    return FileResponse(path, media_type="application/pdf",
                        filename=f"{req.name}_report.pdf")


@app.post("/api/pairings")
def pairings(req: PairReq):
    """Score an arbitrary VH x VL grid live (e.g. user-supplied candidate chains)."""
    out = []
    for i, vh in enumerate(req.vhs):
        for j, vl in enumerate(req.vls):
            try:
                rep = analyze(vh=vh, vl=vl, name=f"H{i}xL{j}")
                out.append({"i": i, "j": j, "score": rep["composite_score"],
                            "high_liabilities": rep["liability_summary"]["counts"]["high"]})
            except ValueError as e:
                out.append({"i": i, "j": j, "error": str(e)})
    return {"pairings": out}


# Serve the built SPA at / (optional convenience).
_WEBAPP = os.path.join(ROOT, "webapp")
if os.path.isdir(_WEBAPP):
    app.mount("/", StaticFiles(directory=_WEBAPP, html=True), name="webapp")
