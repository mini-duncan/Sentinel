"""Real structure provider: compute per-residue SASA from a 3D Fv model and hand
it to the TAP metric layer.

Consumes any PDB/mmCIF containing antibody variable domains — an X-ray/cryo-EM
structure, or a prediction from ABodyBuilder2 (ImmuneBuilder) / IgFold. Each
polypeptide chain is renumbered independently with AntPack, so the provider does
not rely on the file's own residue numbering and works regardless of how the
chains are labelled.

SASA is computed with Biopython's Shrake–Rupley (pure Python, no network). If
`freesasa` is installed it can be used instead / as a cross-check.
"""
from __future__ import annotations

import os
from typing import Dict, List, Optional

from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import is_aa

try:
    from Bio.PDB.Polypeptide import three_to_one
except ImportError:  # newer Biopython
    from Bio.Data.IUPACData import protein_letters_3to1 as _3to1
    def three_to_one(resname):
        return _3to1[resname.capitalize()]

from antpack import SingleChainAnnotator

from .numbering import Fv
from .structure import StructureProvider, FvStructure, SurfResidue, MAX_ASA

_ANN = SingleChainAnnotator(scheme="imgt")
_CHAIN_NAMES = {"H": "VH", "K": "VL-kappa", "L": "VL-lambda"}


class PDBStructureProvider(StructureProvider):
    name = "pdb"

    def __init__(self, path: str, model_index: int = 0):
        self.path = path
        self.model_index = model_index

    def _parse(self):
        parser = (MMCIFParser(QUIET=True) if self.path.lower().endswith((".cif", ".mmcif"))
                  else PDBParser(QUIET=True))
        structure = parser.get_structure("fv", self.path)
        return list(structure)[self.model_index]

    def predict(self, fv: Optional[Fv] = None) -> FvStructure:
        model = self._parse()
        ShrakeRupley().compute(model, level="R")   # per-residue SASA -> res.sasa

        surf: List[SurfResidue] = []
        used_types = set()
        for chain in model:
            aa_res = [r for r in chain if is_aa(r, standard=True)]
            if len(aa_res) < 70:                    # too short to be a V-domain
                continue
            try:
                seq = "".join(three_to_one(r.get_resname()) for r in aa_res)
            except KeyError:
                continue
            numbering, pid, ctype, err = _ANN.analyze_seq(seq)
            if err or ctype not in ("H", "K", "L"):
                continue
            if ctype in used_types:                 # keep first copy of each domain
                continue
            used_types.add(ctype)
            labels = _ANN.assign_cdr_labels(numbering, ctype)

            si = 0
            for code, region in zip(numbering, labels):
                if code == "-":
                    continue
                res = aa_res[si]; si += 1
                aa = three_to_one(res.get_resname())
                sasa = float(getattr(res, "sasa", 0.0) or 0.0)
                rel = max(0.0, min(1.0, sasa / MAX_ASA.get(aa, 200.0)))
                coords = [tuple(atom.get_coord()) for atom in res
                          if atom.element != "H"]
                surf.append(SurfResidue(
                    chain_type=ctype, chain_name=_CHAIN_NAMES.get(ctype, ctype),
                    imgt=code, region=region, aa=aa, rel_sasa=rel,
                    coords=[(float(x), float(y), float(z)) for x, y, z in coords]))

        return FvStructure(
            available=len(surf) > 0, source=f"pdb:{os.path.basename(self.path)}",
            residues=surf, sasa_engine="biopython-shrake-rupley")


def sasa_freesasa(path: str) -> Dict[str, float]:
    """Optional cross-check engine: total SASA per chain via freesasa."""
    import freesasa
    s = freesasa.Structure(path)
    result = freesasa.calc(s)
    return {"total": result.totalArea()}
