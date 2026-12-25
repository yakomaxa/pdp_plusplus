"""Optional, local-only: compares pdp++ against the original PDP on real
structures kept *outside* this repo (never commit real PDB-derived
coordinates here). Point PDP_TEST_STRUCTURES_DIR at a local directory of
.pdb/.cif files, one chain "A" each, to enable; otherwise this whole
module is skipped.

Known, understood divergences go in KNOWN_DIVERGENT below with a reason,
rather than being silently absent from the suite.
"""
from __future__ import annotations

import pytest

from regression import run_one

# filename -> why pdp++ doesn't match the original here. Confirmed causes
# only -- if a new mismatch shows up that isn't already understood, let it
# fail instead of adding it here.
KNOWN_DIVERGENT = {
    "7xpa.cif": "original cutr.c double-cut bug: dom2.segment[] indexed with "
                "dom1.nseg instead of dom2.nseg, confirmed against the original "
                "source -- pdp++ fixes this rather than reproducing it.",
}


def _structure_files(real_structures_dir):
    if real_structures_dir is None:
        return []
    return sorted(
        p for p in real_structures_dir.iterdir()
        if p.suffix.lower() in (".pdb", ".cif", ".mmcif")
    )


def pytest_generate_tests(metafunc):
    if "structure_path" not in metafunc.fixturenames:
        return
    # Fixtures aren't available at collection time, so re-derive this the
    # same way conftest.py's real_structures_dir fixture does.
    import os
    from pathlib import Path
    override = os.environ.get("PDP_TEST_STRUCTURES_DIR")
    real_dir = Path(override) if override and Path(override).is_dir() else None
    files = _structure_files(real_dir)
    metafunc.parametrize("structure_path", files, ids=[f.name for f in files])


def test_matches_original_pdp(pdp_bin, pdppp_bin, structure_path):
    if pdp_bin is None:
        pytest.skip("original pdp binary not found; set PDP_ORIGINAL_BIN to enable")
    result = run_one(structure_path, "A", pdp_bin=str(pdp_bin), pdppp_bin=str(pdppp_bin))
    if not result["match"] and structure_path.name in KNOWN_DIVERGENT:
        pytest.xfail(KNOWN_DIVERGENT[structure_path.name])
    assert result["match"], (
        f"{structure_path.name}: original={result['original']} pdp++={result['plusplus']}"
    )
