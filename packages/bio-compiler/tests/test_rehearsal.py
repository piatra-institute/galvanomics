"""End-to-end tests for the Phase D Adamala-Levin-Pasca assembloid rehearsal runner."""

from __future__ import annotations

import json
from pathlib import Path

from biocompiler.rehearsal import run_assembloid_rehearsal_study


def test_assembloid_rehearsal_small_sheet_passes_all_six_checks(tmp_path: Path) -> None:
    runs_dir = tmp_path / "runs"
    bundle_out = tmp_path / "sender-boundary.tbundle"
    out_path = run_assembloid_rehearsal_study(
        runs_dir=runs_dir,
        bundle_out=bundle_out,
        cols=8,
        rows=4,
        n_tracks=40,
    )
    assert out_path.exists()
    assert bundle_out.exists()

    data = json.loads(out_path.read_text(encoding="utf-8"))
    checks = data["checks"]
    assert set(checks) == {
        "AS1_conservation_kcc2",
        "AS2_symmetry_and_boundary",
        "AS3_establish_vs_persist",
        "AS4_metrology_three_valued",
        "AS5_saltation_vs_null",
        "AS6_cadence_attenuation",
    }
    for cid, c in checks.items():
        assert c["passed"], f"{cid} failed: {c}"

    assert "IN-SILICO REHEARSAL" in data["status_label"]
    assert len(data["frozen_config_sha256"]) == 6
