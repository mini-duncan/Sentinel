"""Sentinel — sequence-first developability triage.

Public API:
    from sentinel import analyze
    report = analyze(vh="EVQL...", vl="DIQM...", name="my_ab")
"""
from .scoring import analyze  # noqa: F401
from .numbering import build_fv, annotate_chain  # noqa: F401

__version__ = "0.1.0"
