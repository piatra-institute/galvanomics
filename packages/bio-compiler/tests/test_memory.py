"""End-to-end test for Track 1A-1B Kir2p1+Nav1p3 bioelectric memory & closed-loop CaV1.2."""

from __future__ import annotations

import json
from pathlib import Path

from biocompiler.memory import run_bioelectric_memory_study


def test_bioelectric_memory_study_passes_all_six_checks(tmp_path: Path) -> None:
    runs_dir = tmp_path / "runs"
    bundle_out = tmp_path / "memory-boundary.tbundle"
    out = run_bioelectric_memory_study(
        runs_dir=runs_dir,
        bundle_out=bundle_out,
        cols=8,
        rows=4,
        n_tracks=40,
    )
    assert out.exists()
    assert bundle_out.exists()
    data = json.loads(out.read_text(encoding="utf-8"))
    checks = data["checks"]
    assert set(checks) == {
        "MEM1_bistability_conservation",
        "MEM2_establish_and_persist",
        "MEM3_reset_erase",
        "MEM4_thermodynamic_memory_cost",
        "CL1_cav12_gating_and_ts",
        "CL2_closed_loop_memory_vs_passive",
    }
    for cid, c in checks.items():
        assert c["passed"], f"{cid} failed: {c}"
