"""Run pdp++ and parse its JSON output.

For regression-testing against the original (see run_pdp_original.py and
regression.py), pass single_chain=True and a chain -- the original has no
multi-chain reference to validate against, so regression runs are always
restricted to classic single-chain behavior.
"""
from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path


def run_pdppp(
    pdb_path: str | Path,
    *,
    pdp_executable: str = "pdp++",
    chain: str | None = None,
    single_chain: bool = False,
    stage: str = "removed",
    output_header: str = "DOMAIN",
    dump_pdb: bool = True,
) -> dict:
    pdb_path = Path(pdb_path).resolve()

    with tempfile.TemporaryDirectory(prefix="pdppp_") as tmp:
        tmpdir = Path(tmp)
        header_path = str(tmpdir / output_header)
        json_path = Path(header_path + ".json")

        cmd = [pdp_executable, str(pdb_path), "-s", stage, "-o", header_path]
        cmd += ["-f", "json", "pdb"] if dump_pdb else ["-f", "json"]
        if chain:
            cmd += ["--chain", chain]
        if single_chain:
            cmd += ["--single-chain"]

        subprocess.run(
            cmd,
            cwd=tmpdir,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        if not json_path.exists():
            return {"domain_definition": [], "pdb_strings": []}

        with open(json_path) as f:
            out = json.load(f)

        domains = out.get("domain_data", [])
        if not dump_pdb:
            return {"domain_definition": domains, "pdb_strings": [], "raw": out}

        pdb_strings = []
        for dom in domains:
            pdb_path_i = Path(f"{header_path}_domain{dom['domain_index']}.pdb")
            pdb_strings.append(pdb_path_i.read_text() if pdb_path_i.exists() else "")
        return {"domain_definition": domains, "pdb_strings": pdb_strings, "raw": out}
