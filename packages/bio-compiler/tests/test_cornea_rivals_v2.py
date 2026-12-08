"""End-to-end test for Track 1C 3-way corneal rival discrimination (C1 vs C3 vs C4)."""

from __future__ import annotations

import json
from pathlib import Path

from biocompiler.cornea_rivals_v2 import run_phase3_cornea_c3c4_study


def test_cornea_c3c4_fast_grid_runs_and_conserves(tmp_path: Path) -> None:
    out = run_phase3_cornea_c3c4_study(
        runs_dir=tmp_path,
        workers=2,
        cols=10,
        rows=10,
        wound_radius_um=75.0,
    )
    assert out.exists()
    data = json.loads(out.read_text(encoding="utf-8"))
    checks = data["checks"]
    assert set(checks) == {
        "P3_c3c4_conservation",
        "P3_c3c4_joint_fit",
        "P3_c3c4_three_way_discriminate",
    }
    assert checks["P3_c3c4_conservation"]["passed"]
    assert checks["P3_c3c4_three_way_discriminate"]["passed"]
    assert len(data["frozen_config_sha256"]) == 28
