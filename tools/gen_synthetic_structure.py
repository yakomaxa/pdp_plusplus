#!/usr/bin/env python3
"""Generate a small, fully synthetic mmCIF toy structure for testing.

Not derived from any real PDB entry -- a simple alpha-helix parametric
backbone (CA+CB only), used purely to get realistic ~3.8A CA-CA spacing
so pdp_plusplus's distance-matrix/contact logic has something sane to
chew on. The point is never the fold, it's full control over the
residue-numbering metadata around it: label_seq_id vs auth_seq_id gaps
and offsets, insertion codes, duplicate altlocs, and label_seq_id="."
placeholders -- all easy to get accidentally right with a real structure
and hard to get deliberately wrong (in the useful sense) without one.

Examples:
    # 40 residues, label 1-40 contiguous, auth 101-120 then a 5-residue
    # gap then 126-145 -- tests that pdp++ reports .cif boundaries using
    # label_seq_id, unaffected by the auth gap.
    gen_synthetic_structure.py -o out.cif --n-residues 40 \\
        --auth-start 101 --auth-gap-after-label 20 --auth-gap-size 5

    # duplicate altloc A/B CA+CB at label positions 10 and 11 -- regression
    # guard for the altloc-dedup fix in Structure.cpp.
    gen_synthetic_structure.py -o out.cif --n-residues 30 \\
        --altloc-at 10,11

    # 50-residue full-length numbering, residues 21-25 entirely missing
    # (not renumbered around -- both label_seq_id and auth_seq_id skip
    # them, same as a real unresolved/disordered loop) -- the del_0113
    # idea, generalized to mmCIF with label numbering in the picture.
    gen_synthetic_structure.py -o out.cif --n-residues 50 \\
        --delete-label 21-25
"""
from __future__ import annotations

import argparse
import math


def helix_ca_cb(i: int) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Standard-ish alpha-helix CA placement (radius 2.3A, rise 1.5A/residue,
    100 degrees/residue) plus an approximate CB offset. i is 0-indexed."""
    theta = math.radians(100.0 * i)
    radius = 2.3
    rise = 1.5
    ca = (radius * math.cos(theta), radius * math.sin(theta), rise * i)
    # Push CB outward along the local radial direction -- not a real
    # rotamer, just enough to give it a distinct, plausible position.
    cb_radius = radius + 1.5
    cb = (cb_radius * math.cos(theta), cb_radius * math.sin(theta), rise * i + 0.3)
    return ca, cb


def parse_label_set(spec: str) -> set[int]:
    """Parses '21-25,40' into {21,22,23,24,25,40}."""
    result: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo, hi = part.split("-", 1)
            result.update(range(int(lo), int(hi) + 1))
        else:
            result.add(int(part))
    return result


def build_auth_numbers(n_residues: int, auth_start: int, gap_after_label: int | None,
                        gap_size: int) -> list[int]:
    nums = []
    n = auth_start
    for label in range(1, n_residues + 1):
        nums.append(n)
        n += 1
        if gap_after_label is not None and label == gap_after_label:
            n += gap_size
    return nums


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--n-residues", type=int, default=40)
    ap.add_argument("--chain-id", default="A")
    ap.add_argument("--auth-start", type=int, default=None,
                     help="first auth_seq_id (default: same as label, i.e. no offset)")
    ap.add_argument("--auth-gap-after-label", type=int, default=None,
                     help="introduce a gap in auth_seq_id right after this label_seq_id")
    ap.add_argument("--auth-gap-size", type=int, default=0,
                     help="how many auth_seq_id numbers to skip at the gap")
    ap.add_argument("--altloc-at", default="",
                     help="comma-separated label_seq_id positions to give a duplicate "
                          "altloc A/B CA+CB pair (regression guard for altloc dedup)")
    ap.add_argument("--delete-label", default="",
                     help="comma-separated label_seq_id positions or ranges (e.g. "
                          "'21-25,40') to omit entirely, mimicking missing density -- "
                          "both label_seq_id and auth_seq_id skip these positions in "
                          "the output rather than being renumbered around them")
    ap.add_argument("--resname", default="ALA")
    args = ap.parse_args()

    n = args.n_residues
    auth_start = args.auth_start if args.auth_start is not None else 1
    auth_numbers = build_auth_numbers(n, auth_start, args.auth_gap_after_label, args.auth_gap_size)
    altloc_positions = {int(x) for x in args.altloc_at.split(",") if x.strip()}
    deleted_labels = parse_label_set(args.delete_label)

    rows = []
    serial = 1
    for label in range(1, n + 1):
        if label in deleted_labels:
            continue
        i = label - 1
        auth = auth_numbers[i]
        ca, cb = helix_ca_cb(i)

        def emit(atom_name, pos, altloc="."):
            nonlocal serial
            x, y, z = pos
            rows.append(
                f"ATOM {serial} C {atom_name} {altloc} {args.resname} {args.chain_id} 1 "
                f"{label} ? {x:.3f} {y:.3f} {z:.3f} 1.00 20.00 ? {auth} {args.resname} "
                f"{args.chain_id} {atom_name} 1"
            )
            serial += 1

        if label in altloc_positions:
            # Same position for both altlocs is fine -- pickAtomByAltloc only
            # needs to exercise "more than one candidate for this atom name,
            # must choose deterministically," not a physically distinct pose.
            emit("CA", ca, "A")
            emit("CA", ca, "B")
            emit("CB", cb, "A")
            emit("CB", cb, "B")
        else:
            emit("CA", ca)
            emit("CB", cb)

    header = """data_synthetic
_entry.id synthetic
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
"""
    with open(args.output, "w") as f:
        f.write(header)
        for row in rows:
            f.write(row + "\n")
        f.write("#\n")

    print(f"wrote {len(rows)} atom rows ({n} residues) to {args.output}")


if __name__ == "__main__":
    main()
