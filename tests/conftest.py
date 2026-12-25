from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = REPO_ROOT / "tools"
FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures"

sys.path.insert(0, str(TOOLS_DIR))


@pytest.fixture(scope="session")
def fixtures_dir() -> Path:
    return FIXTURES_DIR


@pytest.fixture(scope="session")
def pdppp_bin() -> Path:
    """Builds pdp++ once per test session (skips the build if it's already
    present and newer than every source file)."""
    binary = REPO_ROOT / "pdp++"
    src_files = list((REPO_ROOT / "src").glob("*.cpp")) + list((REPO_ROOT / "src").glob("*.hpp"))
    needs_build = not binary.exists() or any(
        f.stat().st_mtime > binary.stat().st_mtime for f in src_files
    )
    if needs_build:
        subprocess.run(["make"], cwd=REPO_ROOT, check=True,
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return binary


@pytest.fixture(scope="session")
def pdp_bin() -> Path | None:
    """The original PDP binary, if available. Never shipped with this repo
    -- override its location with PDP_ORIGINAL_BIN if it's not on PATH."""
    override = os.environ.get("PDP_ORIGINAL_BIN")
    if override:
        return Path(override)
    found = shutil.which("pdp")
    return Path(found) if found else None


@pytest.fixture(scope="session")
def real_structures_dir() -> Path | None:
    """Optional directory of real (non-synthetic) structures for local-only
    testing, kept outside the repo. Set PDP_TEST_STRUCTURES_DIR to use it;
    unset, these tests are simply skipped."""
    override = os.environ.get("PDP_TEST_STRUCTURES_DIR")
    if override and Path(override).is_dir():
        return Path(override)
    return None
