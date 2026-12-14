"""Tests for blinded prospective corneal manifest freezing, tamper detection & scoring."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from biocompiler.prospective import (
    ProspectiveSpec,
    freeze_prospective_manifest,
    score_prospective_dataset,
    verify_manifest,
)


def _write_csv(path: Path, rows: list[tuple[str, str, float, float, float, str]]) -> None:
    lines = ["cornea_id,arm,baseline_value,treated_value,wound_width_um,excluded_reason"]
    for r in rows:
        lines.append(",".join(str(x) for x in r))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_prospective_freeze_tamper_guard_and_scoring(tmp_path: Path) -> None:
    spec = ProspectiveSpec(
        study_id="unit-test-cornea",
        arms=("cl_free_dids", "cl_free_amil", "aminophylline"),
        cols=14,
        rows=14,
        wound_radius_um=90.0,
        sim_s=0.3,
    )
    manifest_path = tmp_path / "prediction_manifest.json"
    freeze_prospective_manifest(spec, manifest_path)

    # Cannot overwrite an already-sealed manifest.
    with pytest.raises(FileExistsError):
        freeze_prospective_manifest(spec, manifest_path)

    doc = verify_manifest(manifest_path)
    payload = doc["payload"]
    assert payload["conservation"]["max_kcl_residual"] <= 1e-9
    assert payload["conservation"]["max_charge_error"] <= 1e-6

    # Check opposite-sign separation between C3 and C4 in the frozen manifest.
    dids = payload["arms"]["cl_free_dids"]["models_3d"]
    amil = payload["arms"]["cl_free_amil"]["models_3d"]
    amino = payload["arms"]["aminophylline"]
    assert dids["C3"]["primary_pct"] < -20.0
    assert dids["C4"]["primary_pct"] > 40.0
    assert amil["C3"]["primary_pct"] > 40.0
    assert amil["C4"]["primary_pct"] < -20.0
    # 3D aminophylline must exceed 0D intact-TEP comparator substantially.
    assert (
        amino["models_3d"]["C1"]["primary_pct"]
        > amino["comparator_0d_tep"]["primary_pct"] + 25.0
    )

    # 1. Synthetic C4-like dataset + aminophylline 3D advantage + 1 excluded row.
    csv_c4 = tmp_path / "partner_c4.csv"
    _write_csv(
        csv_c4,
        [
            ("c1", "cl_free_dids", 20.0, 38.0, 180.0, ""),
            ("c2", "cl_free_dids", 20.0, 39.2, 182.0, ""),
            ("c3", "cl_free_dids", 20.0, 37.6, 179.0, ""),
            ("c4", "cl_free_dids", 20.0, 40.0, 181.0, ""),
            ("c5", "cl_free_dids", 20.0, 38.8, 180.0, ""),
            ("c_bad", "cl_free_dids", 20.0, 5.0, 180.0, "probe drift > 50%"),
            ("a1", "cl_free_amil", 20.0, 11.4, 180.0, ""),
            ("a2", "cl_free_amil", 20.0, 11.0, 181.0, ""),
            ("a3", "cl_free_amil", 20.0, 11.8, 179.0, ""),
            ("a4", "cl_free_amil", 20.0, 11.2, 180.0, ""),
            ("a5", "cl_free_amil", 20.0, 11.6, 182.0, ""),
            ("m1", "aminophylline", 20.0, 30.8, 180.0, ""),
            ("m2", "aminophylline", 20.0, 31.4, 181.0, ""),
            ("m3", "aminophylline", 20.0, 30.2, 179.0, ""),
            ("m4", "aminophylline", 20.0, 31.0, 180.0, ""),
            ("m5", "aminophylline", 20.0, 31.2, 182.0, ""),
        ],
    )
    score_c4_path = tmp_path / "scorecard_c4.json"
    score_prospective_dataset(manifest_path, csv_c4, score_c4_path)
    sc4 = json.loads(score_c4_path.read_text(encoding="utf-8"))
    assert len(sc4["excluded_rows"]) == 1
    assert sc4["mechanism_inference"]["leading_model"] == "C4"
    assert sc4["mechanism_inference"]["verdict"] == "DECISIVE_WINNER"
    assert sc4["mechanism_inference"]["posterior_probabilities"]["C4"] > 0.99
    assert sc4["arm_scores"]["aminophylline"]["vs_0d_verdict"] == "3D_ADVANTAGE"

    # 2. Joint falsification dataset: all 3 models miss badly (both DIDS and Amil surge +150%).
    csv_fail = tmp_path / "partner_falsify.csv"
    _write_csv(
        csv_fail,
        [
            ("f1", "cl_free_dids", 20.0, 52.0, 180.0, ""),
            ("f2", "cl_free_dids", 20.0, 50.5, 181.0, ""),
            ("f3", "cl_free_dids", 20.0, 51.2, 179.0, ""),
            ("f4", "cl_free_dids", 20.0, 51.8, 180.0, ""),
            ("f5", "cl_free_dids", 20.0, 50.9, 182.0, ""),
            ("g1", "cl_free_amil", 20.0, 58.0, 180.0, ""),
            ("g2", "cl_free_amil", 20.0, 59.0, 181.0, ""),
            ("g3", "cl_free_amil", 20.0, 57.5, 179.0, ""),
            ("g4", "cl_free_amil", 20.0, 58.5, 180.0, ""),
            ("g5", "cl_free_amil", 20.0, 58.2, 182.0, ""),
        ],
    )
    score_fail_path = tmp_path / "scorecard_fail.json"
    score_prospective_dataset(manifest_path, csv_fail, score_fail_path)
    sfail = json.loads(score_fail_path.read_text(encoding="utf-8"))
    assert sfail["mechanism_inference"]["verdict"] == "JOINT_FALSIFICATION"

    # 3. Tampering a single digit in the manifest must fail verification immediately.
    tampered = json.loads(manifest_path.read_text(encoding="utf-8"))
    tampered["payload"]["arms"]["cl_free_dids"]["models_3d"]["C3"]["primary_pct"] += 0.1
    tampered_path = tmp_path / "tampered_manifest.json"
    tampered_path.write_text(json.dumps(tampered), encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        score_prospective_dataset(tampered_path, csv_c4, tmp_path / "bad_score.json")
