#!/usr/bin/env python3
"""Convert one chain of an mmCIF structure into the legacy fixed-column PDB
format that the original PDP binary (read_pdb_ca.c) expects.

read_pdb_ca.c only ever looks at ATOM records' CA/CB atoms, a single
chain-ID character (column 22), and a purely numeric resSeq field
(columns 23-26, max 4 digits) -- all of which mmCIF's richer schema can
violate (multi-character chain IDs, numbering gaps, insertion codes).
This writes out only what's needed, with the altloc-selection convention
mirrored from pdp_plusplus/src/Structure.cpp's pickAtomByAltloc (prefer no
altloc, else the alphabetically earliest).

Requires: pip install gemmi  (the real python package, not this repo's
bundled C++ header library of the same name -- don't run this with the
repo root on your PYTHONPATH/cwd, or "import gemmi" will resolve to that
instead and fail with AttributeError on gemmi.read_structure).

Usage:
    cif_to_pdb.py input.cif --chain A -o output.pdb [--numbering label|auth]
"""
from __future__ import annotations

import argparse
import sys

import gemmi


def pick_atom(residue, name):
    best = None
    for atom in residue:
        if atom.name != name:
            continue
        if atom.altloc == "\x00":
            return atom
        if best is None or atom.altloc < best.altloc:
            best = atom
    return best


def format_atom_line(serial: int, atom_name: str, resname: str, chain_char: str,
                      resseq: int, x: float, y: float, z: float) -> str:
    # Standard fixed-column PDB ATOM record (1-indexed columns noted inline).
    line = "ATOM  "                     # 1-6
    line += "%5d" % serial               # 7-11
    line += " "                          # 12
    line += " %-3s" % atom_name          # 13-16
    line += " "                          # 17 altLoc (always blank -- we already resolved it)
    line += "%-3s" % resname             # 18-20
    line += " "                          # 21
    line += chain_char                   # 22
    line += "%4d" % resseq               # 23-26
    line += " "                          # 27 iCode
    line += "   "                        # 28-30
    line += "%8.3f%8.3f%8.3f" % (x, y, z)  # 31-54
    line += "%6.2f%6.2f" % (1.00, 20.00)   # 55-66
    return line


def convert(cif_path, chain_id: str, numbering: str, out_path) -> int:
    st = gemmi.read_structure(str(cif_path))
    st.setup_entities()
    model = st[0]
    try:
        chain = model[chain_id]
    except Exception:
        available = ", ".join(c.name for c in model)
        raise SystemExit(f"chain '{chain_id}' not found (available: {available})")

    chain_char = chain_id[0] if chain_id else "A"
    if len(chain_id) != 1:
        print(f"warning: chain id '{chain_id}' is not a single character; "
              f"writing '{chain_char}' into the legacy PDB's one-character "
              f"chain column", file=sys.stderr)

    lines = []
    serial = 1
    n_residues = 0
    for residue in chain:
        ca = pick_atom(residue, "CA")
        if ca is None:
            continue
        resseq = residue.label_seq if numbering == "label" else residue.seqid.num
        if resseq is None:
            raise SystemExit(f"residue {residue.name}{residue.seqid.num} has no "
                              f"usable {numbering} numbering")
        if not (0 <= resseq <= 9999):
            raise SystemExit(f"residue number {resseq} does not fit the legacy "
                              f"PDB format's 4-digit resSeq field "
                              f"(try --numbering label if you used auth, or vice versa)")
        n_residues += 1
        lines.append(format_atom_line(serial, "CA", residue.name, chain_char,
                                       resseq, ca.pos.x, ca.pos.y, ca.pos.z))
        serial += 1
        cb = pick_atom(residue, "CB")
        if cb is not None:
            lines.append(format_atom_line(serial, "CB", residue.name, chain_char,
                                           resseq, cb.pos.x, cb.pos.y, cb.pos.z))
            serial += 1

    if n_residues == 0:
        raise SystemExit(f"chain '{chain_id}' has no CA-bearing residues")

    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\nEND\n")
    return n_residues


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cif_path")
    ap.add_argument("--chain", required=True, help="auth_asym_id of the chain to extract")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--numbering", choices=["label", "auth"], default="label",
                     help="which mmCIF numbering scheme to write into the PDB's "
                          "resSeq column (default: label -- gap-free, always fits "
                          "the 4-digit field, and matches what pdp++ itself reports "
                          "domain boundaries in when given .cif input directly; use "
                          "auth to match pdp++'s .pdb-input convention instead)")
    args = ap.parse_args()
    n = convert(args.cif_path, args.chain, args.numbering, args.output)
    print(f"wrote {n} residues to {args.output}")


if __name__ == "__main__":
    main()
