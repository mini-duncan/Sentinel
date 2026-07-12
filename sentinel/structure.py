"""Structure layer: interface, per-residue surface data, and the TAP-style
patch metrics computed from a 3D Fv model.

No structure predictor runs in this environment (no GPU / no network for model
weights), so the pipeline ships with a `NullStructureProvider` and the metrics
degrade gracefully. Supply a real model with `PDBStructureProvider` (see
structure_pdb.py) pointed at an X-ray/cryo-EM Fv or an ABodyBuilder2 / IgFold
prediction, and the four structure axes activate automatically.

TAP metrics implemented (Raybould et al. 2019, PNAS — "Five computational
developability guidelines"). These are faithful *approximations* of the TAP
definitions over the CDR vicinity; exact numeric flag regions in TAP come from
its therapeutic reference distribution, so here the values are computed and,
when a structural reference distribution is available, percentile-flagged.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .numbering import Fv

CDR_REGIONS = {"cdr1", "cdr2", "cdr3"}

# Eisenberg consensus hydrophobicity (shared with biophysics).
EISENBERG = {
    "A": 0.62, "R": -2.53, "N": -0.78, "D": -0.90, "C": 0.29, "Q": -0.85,
    "E": -0.74, "G": 0.48, "H": -0.40, "I": 1.38, "L": 1.06, "K": -1.50,
    "M": 0.64, "F": 1.19, "P": 0.12, "S": -0.18, "T": -0.05, "W": 0.81,
    "Y": 0.26, "V": 1.08,
}
# Maximum accessible surface area per residue (Tien et al. 2013, theoretical).
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "E": 223.0,
    "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0,
    "M": 224.0, "F": 240.0, "P": 159.0, "S": 155.0, "T": 172.0, "W": 285.0,
    "Y": 263.0, "V": 174.0,
}
POS_RES = {"R": 1.0, "K": 1.0, "H": 0.1}   # net charge weight at ~pH 7.4
NEG_RES = {"D": 1.0, "E": 1.0}


@dataclass
class SurfResidue:
    chain_type: str          # H / K / L
    chain_name: str          # VH / VL-kappa ...
    imgt: str
    region: str
    aa: str
    rel_sasa: float          # SASA / MAX_ASA, clipped to [0,1]
    coords: List[Tuple[float, float, float]] = field(default_factory=list)  # heavy atoms

    @property
    def in_cdr(self) -> bool:
        return self.region in CDR_REGIONS


@dataclass
class FvStructure:
    available: bool
    source: str
    residues: List[SurfResidue] = field(default_factory=list)
    sasa_engine: str = ""


class StructureProvider:
    name = "base"

    def predict(self, fv: Fv) -> FvStructure:  # pragma: no cover - interface
        raise NotImplementedError


class NullStructureProvider(StructureProvider):
    name = "none"

    def predict(self, fv: Fv) -> FvStructure:
        return FvStructure(available=False, source="none")


def default_provider() -> StructureProvider:
    return NullStructureProvider()


# --------------------------------------------------------------------------- #
# TAP-style patch metrics
# --------------------------------------------------------------------------- #
def _min_heavy_atom_dist(a: SurfResidue, b: SurfResidue) -> float:
    best = float("inf")
    for xa, ya, za in a.coords:
        for xb, yb, zb in b.coords:
            d = (xa - xb) ** 2 + (ya - yb) ** 2 + (za - zb) ** 2
            if d < best:
                best = d
    return best ** 0.5


def cdr_vicinity(structure: FvStructure, cutoff: float = 4.0) -> List[SurfResidue]:
    """CDR residues plus any framework residue with a heavy atom within `cutoff`
    Å of a CDR residue — TAP evaluates its metrics over this CDR vicinity."""
    cdr = [r for r in structure.residues if r.in_cdr]
    if not any(r.coords for r in structure.residues):
        return cdr  # no coords -> CDR residues only
    vicinity = list(cdr)
    seen = {id(r) for r in cdr}
    for r in structure.residues:
        if id(r) in seen:
            continue
        if any(_min_heavy_atom_dist(r, c) <= cutoff for c in cdr):
            vicinity.append(r)
    return vicinity


def tap_metrics(structure: FvStructure) -> Dict[str, Optional[float]]:
    """Return PSH, PPC, PNC, SFvCSP over the CDR vicinity."""
    if not structure.available or not structure.residues:
        return {"psh": None, "ppc": None, "pnc": None, "sfvcsp": None}
    vic = cdr_vicinity(structure)

    # PSH: exposure-weighted hydrophobicity of the vicinity surface.
    psh = sum(EISENBERG.get(r.aa, 0.0) * r.rel_sasa for r in vic)
    # PPC / PNC: exposed positive / negative charge in the vicinity.
    ppc = sum(POS_RES.get(r.aa, 0.0) * r.rel_sasa for r in vic)
    pnc = sum(NEG_RES.get(r.aa, 0.0) * r.rel_sasa for r in vic)

    # SFvCSP: product of exposed net charge on the VH vs VL vicinity.
    def vic_charge(chain_type_set):
        q = 0.0
        for r in vic:
            if r.chain_type in chain_type_set:
                q += (POS_RES.get(r.aa, 0.0) - NEG_RES.get(r.aa, 0.0)) * r.rel_sasa
        return q
    qh = vic_charge({"H"})
    ql = vic_charge({"K", "L"})
    sfvcsp = qh * ql   # >0 (same sign) is less favourable; <0 (opposite) favourable

    return {"psh": round(psh, 2), "ppc": round(ppc, 2),
            "pnc": round(pnc, 2), "sfvcsp": round(sfvcsp, 2)}
