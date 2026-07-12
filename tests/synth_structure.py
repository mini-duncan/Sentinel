"""Generate a controlled synthetic PDB from VH/VL sequences for pipeline testing.

Places N/CA/C/O/CB for every residue along an idealised alpha-helix (per chain,
spatially separated). The GEOMETRY is not biological — it exists only to exercise
the numbering -> SASA -> TAP-metric machinery deterministically and to let two
independent SASA engines be cross-checked on identical coordinates. Real
developability values require a real Fv model (X-ray / ABodyBuilder2 / IgFold).
"""
from __future__ import annotations

import math
from typing import List, Tuple

three = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}


def write_synthetic_pdb(path: str, vh: str, vl: str = None):
    lines = []
    serial = 1

    def emit(chain, resi, aa, atoms):
        nonlocal serial
        for name, el, (x, y, z) in atoms:
            # exact PDB columns: name 13-16, resName 18-20, chain 22, resSeq 23-26
            lines.append(
                f"ATOM  {serial:>5} {name:<4}{'':1}{three[aa]:<3} {chain:1}{resi:>4}{'':1}   "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2}")
            serial += 1

    def build(chain, seq, x0):
        R, RISE, TURN = 2.3, 1.5, math.radians(100)
        for i, aa in enumerate(seq):
            ang = i * TURN; z = i * RISE
            cx, cy = x0 + R * math.cos(ang), R * math.sin(ang)
            atoms = [("N", "N", (cx - 0.9, cy + 0.5, z - 0.6)),
                     ("CA", "C", (cx, cy, z)),
                     ("C", "C", (cx + 0.9, cy - 0.3, z + 0.5)),
                     ("O", "O", (cx + 1.6, cy - 0.9, z + 0.9))]
            if aa != "G":
                atoms.append(("CB", "C", (cx + 1.4 * math.cos(ang),
                                          cy + 1.4 * math.sin(ang), z + 0.3)))
            emit(chain, i + 1, aa, atoms)

    build("B", vh, 0.0)
    if vl:
        build("A", vl, 40.0)   # separated in space
    lines.append("END")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


if __name__ == "__main__":
    import sys
    TRAS_VH = ("EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTIS"
               "ADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS")
    TRAS_VL = ("DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFT"
               "LTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK")
    out = sys.argv[1] if len(sys.argv) > 1 else "synthetic_fv.pdb"
    write_synthetic_pdb(out, TRAS_VH, TRAS_VL)
    print("wrote", out)
