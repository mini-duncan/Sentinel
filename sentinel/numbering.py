"""Numbering + region identification for antibody variable domains.

Uses AntPack (pure-Python, no HMMER) for IMGT numbering and CDR/framework
labelling. Works for VH, VL (kappa/lambda) and VHH (nanobody) chains.

The rest of the pipeline consumes `AnnotatedChain`, which pairs every residue
of the input sequence with its IMGT position code and region label so that
downstream liability scans can report residue-level, CDR-aware callouts.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional

from antpack import SingleChainAnnotator

# One annotator per scheme, reused across calls (construction is not free).
_ANNOTATORS: dict = {}


def _annotator(scheme: str) -> SingleChainAnnotator:
    if scheme not in _ANNOTATORS:
        _ANNOTATORS[scheme] = SingleChainAnnotator(scheme=scheme)
    return _ANNOTATORS[scheme]


# Map AntPack chain codes to human-friendly domain names.
_CHAIN_NAMES = {"H": "VH", "K": "VL-kappa", "L": "VL-lambda"}


@dataclass
class Residue:
    index: int          # 0-based position in the *input* sequence
    aa: str             # single-letter amino acid
    imgt: str           # IMGT position code, e.g. "111A"
    region: str         # fmwk1..fmwk4 / cdr1 / cdr2 / cdr3


@dataclass
class AnnotatedChain:
    raw_sequence: str
    chain_type: str                 # H / K / L
    chain_name: str                 # VH / VL-kappa / VL-lambda
    scheme: str
    germline_identity: float        # AntPack percent-identity to closest germline (0-1)
    residues: List[Residue] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    @property
    def is_heavy(self) -> bool:
        return self.chain_type == "H"

    def region_seq(self, region: str) -> str:
        return "".join(r.aa for r in self.residues if r.region == region)

    @property
    def cdrs(self) -> dict:
        return {r: self.region_seq(r) for r in ("cdr1", "cdr2", "cdr3")}

    @property
    def numbered_sequence(self) -> str:
        """Residues that were successfully numbered (excludes leading/trailing
        residues AntPack could not place in the variable domain)."""
        return "".join(r.aa for r in self.residues)


def annotate_chain(sequence: str, scheme: str = "imgt") -> AnnotatedChain:
    """Number a single chain and label its CDRs/frameworks.

    Raises ValueError if the sequence does not look like an antibody V-domain.
    """
    seq = "".join(sequence.split()).upper()
    if not seq:
        raise ValueError("Empty sequence.")
    bad = set(seq) - set("ACDEFGHIKLMNPQRSTVWY")
    if bad:
        raise ValueError(f"Non-standard residues in sequence: {sorted(bad)}")

    ann = _annotator(scheme)
    numbering, pid, chain, err = ann.analyze_seq(seq)
    if err:
        raise ValueError(f"AntPack could not number sequence: {err}")
    labels = ann.assign_cdr_labels(numbering, chain)

    residues: List[Residue] = []
    seq_i = 0
    for imgt_code, region in zip(numbering, labels):
        if imgt_code == "-":          # gap in the numbering, no residue consumed
            continue
        residues.append(Residue(index=seq_i, aa=seq[seq_i], imgt=imgt_code, region=region))
        seq_i += 1

    warnings: List[str] = []
    if seq_i != len(seq):
        warnings.append(
            f"{len(seq) - seq_i} residue(s) outside the numbered V-domain were ignored "
            "(likely constant-region or tag overhang)."
        )

    return AnnotatedChain(
        raw_sequence=seq,
        chain_type=chain,
        chain_name=_CHAIN_NAMES.get(chain, chain),
        scheme=scheme,
        germline_identity=float(pid),
        residues=residues,
        warnings=warnings,
    )


@dataclass
class Fv:
    """A paired Fv (VH+VL) or a single-domain VHH."""
    heavy: Optional[AnnotatedChain]
    light: Optional[AnnotatedChain]
    is_nanobody: bool = False

    @property
    def chains(self) -> List[AnnotatedChain]:
        return [c for c in (self.heavy, self.light) if c is not None]


def build_fv(vh: Optional[str] = None, vl: Optional[str] = None,
             scheme: str = "imgt") -> Fv:
    """Assemble an Fv from a heavy and/or light chain sequence.

    A lone heavy chain is treated as a VHH (nanobody).
    """
    heavy = annotate_chain(vh, scheme) if vh else None
    light = annotate_chain(vl, scheme) if vl else None
    if heavy and heavy.chain_type != "H":
        raise ValueError(f"VH input numbered as {heavy.chain_name}, not a heavy chain.")
    if light and light.chain_type == "H":
        raise ValueError("VL input numbered as a heavy chain.")
    if not heavy and not light:
        raise ValueError("At least one of VH / VL must be provided.")
    is_nb = heavy is not None and light is None
    return Fv(heavy=heavy, light=light, is_nanobody=is_nb)
