"""End-to-end offline tests for audit, screen, and episolver SkinRunConfig contract."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import torch
import yaml
from episolver.skin import generate
from episolver.skin_physics import SkinModel, SkinRunConfig

from cellgemma_adapter.audit import run_phase0_audit
from cellgemma_adapter.baselines import BaselineProfile
from cellgemma_adapter.bridge import TransferSpec, emit_scenarios
from cellgemma_adapter.decoder import ExpressionDecoder, LoadedDecoder
from cellgemma_adapter.model import MockBackend, run_perturbation
from cellgemma_adapter.panel import BIOELECTRIC_PANEL
from cellgemma_adapter.screen import BaselineSpec, ScreenConfig, load_screen_config, run_screen


def test_unmatched_decoder_blocked_by_default() -> None:
    profile = BaselineProfile(
        name="hpa:Basal keratinocytes",
        source="synthetic",
        assay_kind="hpa_single_cell_ntpm_log1p",
        matched_decoder=None,
        genes=("SCNN1A", "TRPV3", "KCNK1"),
        expression=np.array([1.0, 2.0, 3.0], dtype=np.float32),
        metadata={},
        sha256="abc",
    )
    dec = LoadedDecoder(
        dataset="tahoe",
        decoder=ExpressionDecoder(12, [8]).eval(),
        mean_deltas={"SCNN1A": 0.0, "TRPV3": 0.0, "KCNK1": 0.0},
        input_dim=12,
        hidden_dims=(8,),
        weights_sha256="0" * 64,
    )
    with pytest.raises(ValueError, match="does not match baseline"):
        run_perturbation(MockBackend(), profile, "p1", "Drug name: X", decoder=dec)

    res = run_perturbation(
        MockBackend(),
        profile,
        "p1",
        "Drug name: X",
        decoder=dec,
        allow_uncalibrated_decoder=True,
        replicates=1,
    )
    assert res.mode == "uncalibrated_proxy_decoder"


def test_offline_phase0_audit(tmp_path: Path) -> None:
    out = run_phase0_audit(
        only=["G1", "G3", "G4", "G6"],
        live=False,
        offline=True,
        runs_dir=tmp_path,
    )
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["all_passed"] is True
    assert data["checks"]["G1"]["passed"] is True
    assert data["checks"]["G3"]["passed"] is True
    assert data["checks"]["G4"]["passed"] is True
    assert "STAT1" in data["reported"]["G6"]["value"]["ifng_up_isgs"]


def test_versioned_screen_configs_validate() -> None:
    cfg_dir = Path(__file__).resolve().parents[1] / "configs"
    for name in (
        "screen-keratinocyte-wound.yaml",
        "screen-keratinocyte-pilot.yaml",
        "screen-tahoe-epithelial.yaml",
        "screen-k562-channels.yaml",
    ):
        cfg = load_screen_config(cfg_dir / name)
        assert cfg.name == Path(name).stem
        assert len(cfg.baselines) >= 1
        assert len(cfg.perturbations) >= 1


def test_screen_emit_scenarios_and_episolver_contract(tmp_path: Path) -> None:
    # Build a synthetic baseline CSV containing the entire bioelectric panel.
    csv_path = tmp_path / "kc.csv"
    lines = ["gene,expression"] + [
        f"{e.symbol},{5.0 - 0.05 * i:.2f}" for i, e in enumerate(BIOELECTRIC_PANEL)
    ]
    csv_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    cfg = ScreenConfig(
        name="contract-test",
        decoder=None,
        replicates=3,
        baselines=(BaselineSpec(kind="csv", label="kc-test", path=str(csv_path)),),
        perturbations=(
            {"kind": "cytokine", "gene": "IFNG", "label": "cyto-ifng"},
            {"kind": "crispr_knockdown", "gene": "SCNN1A", "label": "ko-scnn1a"},
        ),
    )
    # Include an mRNA-only gene (-KCNC4) and absent gene (+SLC12A2) to verify guardrails drop them,
    # while verified/structural genes (+TRPV3, +GJA1, -SCNN1A, -CLDN1, +ATP1A1) survive.
    backend = MockBackend(default_response="+TRPV3 +GJA1 +ATP1A1 +SLC12A2 -SCNN1A -CLDN1 -KCNC4")
    result_path = run_screen(
        cfg, config_dir=tmp_path, backend=backend, live=False, runs_dir=tmp_path / "runs"
    )
    assert (result_path.parent / "summary.md").exists()

    # Use episolver's tiny skin preset so we can even smoke-simulate one emitted YAML!
    tiny_cfg_path = (
        Path(__file__).resolve().parents[2] / "epithelium-solver" / "configs" / "skin-tiny.yaml"
    )
    manifest_path = emit_scenarios(
        screen_result_path=result_path,
        out_dir=tmp_path / "scenarios",
        base_config_path=tiny_cfg_path,
        transfer=TransferSpec(min_replicate_rate=0.6),
    )
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert len(manifest["scenarios"]) == 6  # 2 perturbations x 3 tiers

    # Contract check: every emitted YAML MUST validate cleanly against episolver SkinRunConfig!
    for sc in manifest["scenarios"]:
        raw = yaml.safe_load(Path(sc["yaml_path"]).read_text(encoding="utf-8"))
        validated = SkinRunConfig.model_validate(raw)
        applied_syms = {g["symbol"] for g in sc["applied_genes"]}
        assert {"TRPV3", "GJA1", "ATP1A1", "SCNN1A", "CLDN1"} <= applied_syms
        assert "KCNC4" not in applied_syms
        assert "SLC12A2" not in applied_syms
        assert validated.physics.tight_junction_ohm_cm2 != 2000.0
        assert validated.physics.gap_junctions.surface != 5.0e-8

    # End-to-end physics smoke test on one emitted tiny-skin scenario.
    nominal_yaml = Path(
        next(sc["yaml_path"] for sc in manifest["scenarios"] if sc["tier"] == "nominal")
    )
    run_cfg = SkinRunConfig.model_validate(
        yaml.safe_load(nominal_yaml.read_text(encoding="utf-8"))
    )
    # Short 2-step run just to prove the emitted config executes cleanly in episolver.
    fast_cfg = run_cfg.model_copy(
        update={
            "physics": run_cfg.physics.model_copy(
                update={
                    "time": run_cfg.physics.time.model_copy(
                        update={"init_s": 0.04, "sim_s": 0.02, "sample_s": 0.02}
                    )
                }
            )
        }
    )
    model = SkinModel(fast_cfg, generate(fast_cfg.skin))
    frames = model.run()
    assert len(frames) >= 2
    assert model.diag.max_kcl_residual <= 1e-9
    assert model.diag.max_charge_error <= 1e-6


def test_matched_stage2_screen_reconstructs_lfcs(tmp_path: Path) -> None:
    torch.manual_seed(7)
    genes = [e.symbol for e in BIOELECTRIC_PANEL]
    controls_cache = {
        "controls": {
            "rpe1": {
                "genes": genes,
                "cells": [{"expression": [2.0] * len(genes)}],
            }
        }
    }
    dec = LoadedDecoder(
        dataset="rpe1",
        decoder=ExpressionDecoder(12, [16]).eval(),
        mean_deltas={g: 0.0 for g in genes},
        input_dim=12,
        hidden_dims=(16,),
        weights_sha256="1" * 64,
    )
    cfg = ScreenConfig(
        name="stage2-test",
        decoder="rpe1",
        replicates=2,
        baselines=(BaselineSpec(kind="hf_control", dataset="rpe1", cell_idx=0),),
        perturbations=({"kind": "crispr_knockdown", "gene": "SCNN1A", "label": "ko-scnn1a"},),
    )
    out = run_screen(
        cfg,
        config_dir=tmp_path,
        backend=MockBackend(default_response="+TRPV3 -SCNN1A"),
        runs_dir=tmp_path / "runs",
        controls_cache=controls_cache,
        loaded_decoder=dec,
    )
    rec = json.loads(out.read_text(encoding="utf-8"))
    item = rec["results"][0]
    assert item["mode"] == "stage2_matched"
    hits = {h["symbol"]: h for h in item["panel_hits"]}
    assert hits["TRPV3"]["mean_lfc"] is not None
    assert hits["SCNN1A"]["mean_lfc"] is not None
