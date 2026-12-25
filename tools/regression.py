#!/usr/bin/env python3
"""Regression-test pdp++ against the original PDP binary.

Scope, deliberately: classic single-chain parsing only. The original has
no multi-chain behavior to compare against, so every run here forces
pdp++ into --single-chain mode on one chain at a time -- this tool says
nothing about pdp++'s oligomer-aware cross-chain merging, which is a
pdp++-only feature with no original-PDP reference to validate it against.

Two input shapes are supported:
  - a legacy PDB file, used directly;
  - an mmCIF file, auto-converted per-chain via cif_to_pdb.py (label
    numbering by default -- see that module's docstring for why).

Usage:
    # one file
    regression.py run some_structure.cif --chain A

    # a whole directory: every .pdb/.cif in it, one chain per file unless
    # a manifest says otherwise
    regression.py batch structures_dir/ --report report.md

    # manifest format (CSV, no header): path,chain
    regression.py batch --manifest manifest.csv --report report.md

Requires: pip install gemmi (only for .cif inputs / --dump-pdb).
The original `pdp` binary must already be on PATH, or pass --pdp-bin.
"""
from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from pathlib import Path

from run_pdp_original import run_pdp
from run_pdp_plusplus import run_pdppp


def _segments_key(domain: dict) -> frozenset:
    return frozenset((s["from"], s["to"]) for s in domain["segments"])


def _partition_key(domains: list[dict]) -> frozenset:
    return frozenset(_segments_key(d) for d in domains)


def compare(original_domains: list[dict], plusplus_domains: list[dict]) -> dict:
    """Compares two domain partitions ignoring domain order/numbering --
    only the set of (from,to) segment groupings matters."""
    orig_key = _partition_key(original_domains)
    pp_key = _partition_key(plusplus_domains)
    match = orig_key == pp_key
    return {
        "match": match,
        "original": sorted([sorted(d) for d in orig_key]),
        "plusplus": sorted([sorted(d) for d in pp_key]),
        "only_in_original": sorted([sorted(d) for d in (orig_key - pp_key)]),
        "only_in_plusplus": sorted([sorted(d) for d in (pp_key - orig_key)]),
    }


def _ensure_pdb(path: Path, chain: str, numbering: str, tmpdir: Path) -> tuple[Path, str]:
    """Returns (pdb_path, single_char_chain). Converts mmCIF via
    cif_to_pdb.py if needed; passes PDB files through untouched (chain is
    assumed to already be a single character in that case)."""
    if path.suffix.lower() in (".cif", ".mmcif"):
        from cif_to_pdb import convert
        out_path = tmpdir / (path.stem + f"_{chain}.pdb")
        convert(path, chain, numbering, out_path)
        return out_path, chain[0]
    return path, chain


def run_one(path: str | Path, chain: str, *, pdp_bin: str = "pdp",
            pdppp_bin: str = "pdp++", numbering: str = "label") -> dict:
    path = Path(path)
    with tempfile.TemporaryDirectory(prefix="pdp_regress_") as tmp:
        tmpdir = Path(tmp)
        pdb_path, chain_char = _ensure_pdb(path, chain, numbering, tmpdir)

        original = run_pdp(pdb_path, chain_char, dump_pdb=False, pdp_executable=pdp_bin)
        plusplus = run_pdppp(pdb_path, chain=chain_char, single_chain=True,
                              dump_pdb=False, pdp_executable=pdppp_bin)

    result = compare(original["domain_definition"], plusplus["domain_definition"])
    result["path"] = str(path)
    result["chain"] = chain
    return result


def _print_result(result: dict) -> None:
    status = "PASS" if result["match"] else "FAIL"
    print(f"[{status}] {result['path']} (chain {result['chain']})")
    if not result["match"]:
        print(f"    original: {result['original']}")
        print(f"    pdp++:    {result['plusplus']}")


def cmd_run(args):
    result = run_one(args.path, args.chain, pdp_bin=args.pdp_bin,
                      pdppp_bin=args.pdppp_bin, numbering=args.numbering)
    _print_result(result)
    sys.exit(0 if result["match"] else 1)


def cmd_batch(args):
    jobs: list[tuple[str, str]] = []
    if args.manifest:
        with open(args.manifest) as f:
            for row in csv.reader(f):
                if not row or row[0].startswith("#"):
                    continue
                jobs.append((row[0], row[1]))
    else:
        directory = Path(args.directory)
        for p in sorted(directory.iterdir()):
            if p.suffix.lower() in (".pdb", ".cif", ".mmcif"):
                jobs.append((str(p), args.chain))

    results = []
    for path, chain in jobs:
        try:
            result = run_one(path, chain, pdp_bin=args.pdp_bin,
                              pdppp_bin=args.pdppp_bin, numbering=args.numbering)
        except Exception as e:
            result = {"path": path, "chain": chain, "match": False, "error": str(e),
                       "original": None, "plusplus": None}
        results.append(result)
        _print_result(result) if "error" not in result else \
            print(f"[ERROR] {path} (chain {chain}): {result['error']}")

    n_pass = sum(1 for r in results if r["match"])
    print(f"\n{n_pass}/{len(results)} passed")

    if args.report:
        _write_report(results, Path(args.report))

    sys.exit(0 if n_pass == len(results) else 1)


def _write_report(results: list[dict], out_path: Path) -> None:
    lines = ["# pdp++ vs. original PDP regression report", "",
             f"{sum(r['match'] for r in results)}/{len(results)} passed", "",
             "| path | chain | status | details |", "|---|---|---|---|"]
    for r in results:
        status = "PASS" if r["match"] else "FAIL"
        if "error" in r:
            details = f"error: {r['error']}"
        elif r["match"]:
            details = ""
        else:
            details = f"original={r['original']} pdp++={r['plusplus']}"
        lines.append(f"| {r['path']} | {r['chain']} | {status} | {details} |")
    out_path.write_text("\n".join(lines) + "\n")
    print(f"wrote {out_path}")


def cmd_benchmark(args):
    # Placeholder for future comparison against real domain-boundary ground
    # truth (e.g. a SCOP/CATH-derived benchmark set), once such a labeled
    # set is available. Not implemented: there's currently nothing to
    # validate against, and faking a metric here would be worse than
    # admitting that.
    raise NotImplementedError(
        "No domain-database ground truth is wired up yet. This is a "
        "placeholder for when one is available -- see docs or ask before "
        "assuming this does anything."
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdp-bin", default="pdp", help="path to the original pdp binary")
    ap.add_argument("--pdppp-bin", default="pdp++", help="path to the pdp++ binary")
    ap.add_argument("--numbering", choices=["label", "auth"], default="label",
                     help="numbering scheme used when converting .cif input (default: label)")
    sub = ap.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="compare a single structure")
    p_run.add_argument("path")
    p_run.add_argument("--chain", required=True)
    p_run.set_defaults(func=cmd_run)

    p_batch = sub.add_parser("batch", help="compare every structure in a directory or manifest")
    p_batch.add_argument("directory", nargs="?", help="directory of .pdb/.cif files")
    p_batch.add_argument("--manifest", help="CSV file of path,chain rows (overrides directory)")
    p_batch.add_argument("--chain", default="A", help="chain to use for every file when scanning a directory (ignored with --manifest)")
    p_batch.add_argument("--report", help="write a markdown report to this path")
    p_batch.set_defaults(func=cmd_batch)

    p_bench = sub.add_parser("benchmark", help="(not implemented) compare against a domain-database ground truth")
    p_bench.set_defaults(func=cmd_benchmark)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
