"""Run the original PDP binary and parse its per-domain output.

Assumes the binary is already available on the machine (built from the
original PDP source, which is not part of this repo) -- this module never
embeds or vendors that source, it only shells out to whatever executable
path is given.

The original only reads the legacy fixed-column PDB format and only
understands a single chain at a time (see tools/cif_to_pdb.py if you're
starting from mmCIF). It also only ever writes its two output files
("results.pdp", "details.pdp") into the current working directory, so
every call here runs in a fresh temp directory to avoid one run's output
clobbering or appending to another's.
"""
from __future__ import annotations

import copy
import re
import subprocess
import tempfile
from pathlib import Path

try:
    import gemmi
except ImportError:
    gemmi = None  # only needed if dump_pdb=True

SEGMENT_RE = re.compile(r"(\d+)\s*-\s*(\d+)")


def _get_partial_structure(st, chain_id: str, segments: list[dict]):
    new_st = gemmi.Structure()
    new_model = gemmi.Model("0")
    new_chain = gemmi.Chain(chain_id)
    for segment in segments:
        for residue in st[0][chain_id]:
            if segment["from"] <= residue.seqid.num <= segment["to"]:
                new_chain.add_residue(copy.deepcopy(residue))
    new_model.add_chain(new_chain)
    new_st.add_model(new_model)
    return new_st


def parse_details_pdp(text: str, chain: str) -> list[dict]:
    """Parse details.pdp (the original's printdomains() output), one line
    per domain: "<name> <size> <nseg> <from> - <to> [<from> - <to> ...]"."""
    domains = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        n_residue = line.split("  ")[1]
        segments = [
            {"chain": chain, "from": int(a), "to": int(b)}
            for a, b in SEGMENT_RE.findall(line)
        ]
        domains.append({
            "segments": segments,
            "n_residue": n_residue,
            "survived_cleanup": 1,
        })

    domains.sort(key=lambda d: min(s["from"] for s in d["segments"]))
    for i, d in enumerate(domains):
        d["domain_index"] = i

    return domains


def run_pdp(
    pdb_path: str | Path,
    chain: str,
    dump_pdb: bool = True,
    *,
    pdp_executable: str = "pdp",
) -> dict:
    """chain must be the single character written into the PDB's chain
    column (see cif_to_pdb.py's --chain/chain-truncation behavior if the
    source mmCIF's chain id isn't already one character)."""
    pdb_path = Path(pdb_path).resolve()

    with tempfile.TemporaryDirectory(prefix="pdp_") as tmp:
        tmpdir = Path(tmp)
        cmd = [pdp_executable, str(pdb_path), chain]

        subprocess.run(
            cmd,
            cwd=tmpdir,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        details_path = tmpdir / "details.pdp"
        if not details_path.exists():
            return {"domain_definition": [], "pdb_strings": []}

        text = details_path.read_text()
        out = parse_details_pdp(text, chain)
        if not dump_pdb:
            return {"domain_definition": out, "pdb_strings": []}

        if gemmi is None:
            raise RuntimeError("dump_pdb=True requires 'pip install gemmi'")
        pdb_strings = []
        structure = gemmi.read_pdb(str(pdb_path))
        for dom in out:
            st_new = _get_partial_structure(structure, chain, segments=dom["segments"])
            pdb_strings.append(st_new.make_pdb_string())
        return {"domain_definition": out, "pdb_strings": pdb_strings}
