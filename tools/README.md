# Regression tooling

Compares pdp++ against the original PDP binary. Scope is deliberately
limited to classic single-chain parsing -- there's no original-PDP
reference for pdp++'s multi-chain/oligomer-aware behavior, so these tools
don't attempt to test it.

## Setup

```
pip install gemmi   # the real python package; see cif_to_pdb.py's docstring
                     # for why you must NOT run this with the repo root on
                     # your cwd/PYTHONPATH (it'll shadow-import the bundled
                     # C++ header library of the same name instead)
```

The original `pdp` binary is assumed to already be built and available
(its source is not, and should not be, part of this repo) -- pass its
path via `--pdp-bin` if it's not on `PATH`.

## Usage

```
# one structure
python3 tools/regression.py --pdp-bin /path/to/pdp run structure.cif --chain A

# every .pdb/.cif in a directory, same chain id for all of them
python3 tools/regression.py --pdp-bin /path/to/pdp batch structures/ --chain A --report report.md

# a manifest instead, for mixed chain ids (CSV, no header: path,chain)
python3 tools/regression.py --pdp-bin /path/to/pdp batch --manifest manifest.csv --report report.md
```

Exit code is 0 iff every comparison matched. A mismatch prints both
tools' domain partitions (as sets of segment ranges, order-independent)
so the actual divergence is visible without digging through JSON by hand.

## Files

- `cif_to_pdb.py` -- mmCIF -> legacy PDB converter (the original only
  reads the old fixed-column format). Defaults to `label_seq_id`
  numbering, matching what pdp++ itself reports for `.cif` input, so a
  comparison is apples-to-apples without extra remapping.
- `run_pdp_original.py` / `run_pdp_plusplus.py` -- thin wrappers that run
  each binary in a scratch directory and parse its output into a common
  `{"segments": [{"from": int, "to": int}, ...]}`-per-domain shape.
- `regression.py` -- the comparison and batch/report CLI described above.

## Not yet implemented

`regression.py benchmark` is a placeholder for comparing against a real
domain-boundary ground truth (e.g. a SCOP/CATH-derived benchmark set) --
there's no such labeled data wired up yet. It raises `NotImplementedError`
rather than pretending to measure something it can't.
