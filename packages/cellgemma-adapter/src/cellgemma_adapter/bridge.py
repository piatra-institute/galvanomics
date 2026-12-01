"""Explicit, sensitivity-bracketed bridge from CellGemma screen records to episolver YAMLs.

Never imports ``epithelium-solver`` at runtime: emits validated, SHA-256-hashed ``SkinRunConfig``
YAML files tagged ``cellgemma_prior_unverified`` and optionally runs ``episolver skin-sim`` in a
subprocess, summarizing the exported ``.tbundle`` via ``tissuebundle.reader.Bundle``.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from pydantic import BaseModel, ConfigDict, Field
from tissuebundle.reader import Bundle

from cellgemma_adapter.panel import (
    MODIFIER_TARGETS,
    PANEL_BY_SYMBOL,
    bridge_eligible,
)

PACKAGE_ROOT = Path(__file__).resolve().parents[2]
EPISOLVER_DIR = PACKAGE_ROOT.parent / "epithelium-solver"
DEFAULT_BASE_CONFIG = EPISOLVER_DIR / "configs" / "skin-forearm.yaml"

# Default SkinPhysics baseline constants (episolver/skin_physics.py) used when scaling
# structural parameters that do not go through SkinPhysics.modifiers.
DEFAULT_TJ_OHM_CM2 = 2000.0
DEFAULT_GJ_SURFACE = 5.0e-8
DEFAULT_PUMP_ALPHA = 1.0e-7


class TransferSpec(BaseModel):
    """Explicit, falsifiable transfer assumption from transcriptional shift to biophysical factor.

    For Stage 1 rank-only predictions, applies a three-tier sensitivity bracket (conservative,
    nominal, strong). For calibrated Stage 2 LFC predictions, applies ``2 ** (gamma * lfc)``
    clamped to ``[min_factor, max_factor]`` across ``gamma`` tiers.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    min_replicate_rate: float = Field(0.6, gt=0.0, le=1.0)
    include_unverified_channels: bool = False
    rank_brackets: dict[str, tuple[float, float]] = Field(
        default_factory=lambda: {
            "conservative": (1.25, 0.80),
            "nominal": (1.50, 0.67),
            "strong": (2.00, 0.50),
        },
        description="tier -> (up_factor, down_factor) for Stage 1 rank-only shifts",
    )
    lfc_gammas: dict[str, float] = Field(
        default_factory=lambda: {"conservative": 0.25, "nominal": 0.50, "strong": 1.00},
        description="tier -> exponent gamma in factor = 2**(gamma * mean_lfc) for Stage 2 LFC",
    )
    min_factor: float = 0.1
    max_factor: float = 5.0


def _slug(text: str) -> str:
    return re.sub(r"[^a-zA-Z0-9_-]+", "-", text).strip("-").lower()[:64] or "scenario"


def _clamp(val: float, lo: float, hi: float) -> float:
    return float(min(max(val, lo), hi))


def _default_membranes_scaled(pump_factor: float, apical_na: float = 3.0e-16) -> dict[int, dict]:
    baso = {
        "pump_alpha": DEFAULT_PUMP_ALPHA * pump_factor,
        "channels": [{"type": "KLeak", "max_d": 5.0e-17}],
    }
    gran_apical = {
        "pump_alpha": 0.0,
        "channels": [
            {"type": "NaLeak", "max_d": apical_na},
            {"type": "KLeak", "max_d": 5.0e-17},
        ],
    }
    return {
        0: {"apical": baso, "basolateral": baso},
        1: {"apical": baso, "basolateral": baso},
        2: {"apical": gran_apical, "basolateral": baso},
    }


def _compute_factor(hit: dict[str, Any], tier: str, mode: str, spec: TransferSpec) -> float:
    if mode == "stage2_matched" and hit.get("mean_lfc") is not None:
        gamma = spec.lfc_gammas[tier]
        raw = 2.0 ** (gamma * float(hit["mean_lfc"]))
        return _clamp(raw, spec.min_factor, spec.max_factor)
    up_f, dn_f = spec.rank_brackets[tier]
    return up_f if hit["net_direction"] == "up" else dn_f


def emit_scenarios(
    screen_result_path: Path,
    out_dir: Path,
    base_config_path: Path = DEFAULT_BASE_CONFIG,
    transfer: TransferSpec | None = None,
    perturbation_filter: list[str] | None = None,
) -> Path:
    """Emit frozen, hashed SkinRunConfig YAML scenarios from a CellGemma screen result.json."""
    spec = transfer or TransferSpec()
    record = json.loads(screen_result_path.read_text(encoding="utf-8"))
    base_raw = yaml.safe_load(base_config_path.read_text(encoding="utf-8")) or {}
    out_dir.mkdir(parents=True, exist_ok=True)

    tiers = list(spec.rank_brackets.keys())
    emitted: list[dict[str, Any]] = []
    skipped_items: list[dict[str, Any]] = []

    for item in record.get("results", []):
        pert_id = item["perturbation_id"]
        if perturbation_filter and pert_id not in perturbation_filter:
            continue

        eligible_hits: list[dict[str, Any]] = []
        excluded_hits: list[dict[str, Any]] = []
        for hit in item.get("panel_hits", []):
            entry = PANEL_BY_SYMBOL.get(hit["symbol"])
            if entry is None:
                continue
            rate = max(float(hit["up_rate"]), float(hit["down_rate"]))
            if hit["net_direction"] not in ("up", "down"):
                excluded_hits.append(
                    {"symbol": hit["symbol"], "reason": "mixed_or_zero_direction"}
                )
                continue
            if rate < spec.min_replicate_rate:
                excluded_hits.append(
                    {"symbol": hit["symbol"], "reason": f"rate_{rate:.2f}_below_threshold"}
                )
                continue
            if not bridge_eligible(entry, include_unverified=spec.include_unverified_channels):
                excluded_hits.append(
                    {
                        "symbol": hit["symbol"],
                        "reason": (
                            f"ineligible_evidence:{entry.evidence}_target:{entry.episolver_target}"
                        ),
                    }
                )
                continue
            eligible_hits.append(hit)

        if not eligible_hits:
            skipped_items.append(
                {
                    "baseline": item["baseline"],
                    "perturbation_id": pert_id,
                    "reason": "no_eligible_bioelectric_hits",
                    "excluded_hits": excluded_hits,
                }
            )
            continue

        for tier in tiers:
            cfg = json.loads(json.dumps(base_raw))  # deep copy plain YAML structures
            physics = dict(cfg.get("physics") or {})
            modifiers = list(physics.get("modifiers") or [])

            tj_factors: list[float] = []
            gj_factors: list[float] = []
            pump_factors: list[float] = []
            applied_genes: list[dict[str, Any]] = []
            notes: list[str] = []

            for hit in eligible_hits:
                entry = PANEL_BY_SYMBOL[hit["symbol"]]
                target = entry.episolver_target
                assert target is not None
                factor = _compute_factor(hit, tier, item["mode"], spec)
                applied_genes.append(
                    {
                        "symbol": entry.symbol,
                        "target": target,
                        "direction": hit["net_direction"],
                        "factor": round(factor, 4),
                        "evidence": entry.evidence,
                    }
                )
                if target in MODIFIER_TARGETS:
                    side = "any" if entry.episolver_side == "wound" else entry.episolver_side
                    if target == "ClLeak" and not physics.get("wound_cl_d"):
                        notes.append(
                            f"{entry.symbol}->ClLeak modifier emitted, but base config has "
                            "wound_cl_d=0 (inactive unless wound Cl- channels are enabled)."
                        )
                    modifiers.append(
                        {
                            "target": target,
                            "side": side,
                            "factor": round(factor, 4),
                            "label": f"cellgemma:{entry.symbol}:{hit['net_direction']}:{tier}",
                        }
                    )
                elif target == "tight_junction_ohm_cm2":
                    tj_factors.append(factor)
                elif target == "gap_junctions":
                    gj_factors.append(factor)
                elif target == "pump_alpha":
                    pump_factors.append(factor)

            if modifiers:
                physics["modifiers"] = modifiers
            if tj_factors:
                base_tj = float(physics.get("tight_junction_ohm_cm2", DEFAULT_TJ_OHM_CM2))
                geom = float(np.exp(np.mean(np.log(tj_factors))))
                physics["tight_junction_ohm_cm2"] = round(base_tj * geom, 4)
            if gj_factors:
                gj_cfg = dict(physics.get("gap_junctions") or {})
                base_surf = float(gj_cfg.get("surface", DEFAULT_GJ_SURFACE))
                geom = float(np.exp(np.mean(np.log(gj_factors))))
                gj_cfg["surface"] = float(f"{base_surf * geom:.6e}")
                physics["gap_junctions"] = gj_cfg
            if pump_factors:
                geom = float(np.exp(np.mean(np.log(pump_factors))))
                apical_na = float(physics.get("apical_na_override") or 3.0e-16)
                physics["membranes"] = _default_membranes_scaled(geom, apical_na=apical_na)

            scenario_name = _slug(f"cg-{item['baseline']}-{pert_id}-{tier}")
            cfg["name"] = scenario_name
            cfg["description"] = (
                f"[cellgemma_prior_unverified] {item['baseline']} x {pert_id} "
                f"(tier={tier}, mode={item['mode']})"
            )
            cfg["physics"] = physics

            header = (
                "# GENERATED BY cellgemma-adapter (source_kind: cellgemma_prior_unverified)\n"
                f"# Parent screen: {record.get('run')} (sha256: {record.get('config_sha256')})\n"
                f"# Baseline: {item['baseline']} | Perturbation: {pert_id} "
                f"| Mode: {item['mode']}\n"
                f"# Sensitivity tier: {tier} | Transfer: mRNA prior != measured conductance\n"
            )
            yaml_body = header + yaml.safe_dump(cfg, sort_keys=False)
            yaml_path = out_dir / f"{scenario_name}.yaml"
            yaml_path.write_text(yaml_body, encoding="utf-8")
            yaml_sha = hashlib.sha256(yaml_body.encode("utf-8")).hexdigest()

            emitted.append(
                {
                    "name": scenario_name,
                    "yaml_path": str(yaml_path),
                    "yaml_sha256": yaml_sha,
                    "source_kind": "cellgemma_prior_unverified",
                    "baseline": item["baseline"],
                    "perturbation_id": pert_id,
                    "mode": item["mode"],
                    "tier": tier,
                    "applied_genes": applied_genes,
                    "excluded_hits": excluded_hits,
                    "notes": notes,
                }
            )

    manifest = {
        "source_kind": "cellgemma_prior_unverified",
        "screen_result_path": str(screen_result_path.resolve()),
        "screen_config_sha256": record.get("config_sha256"),
        "base_config_path": str(base_config_path.resolve()),
        "transfer": json.loads(spec.model_dump_json()),
        "scenarios": emitted,
        "skipped": skipped_items,
    }
    manifest_path = out_dir / "scenarios.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest_path


def _dual_weights(nodes: np.ndarray) -> np.ndarray:
    mids = 0.5 * (nodes[1:] + nodes[:-1])
    return np.diff(np.concatenate(([nodes[0]], mids, [nodes[-1]])))


def summarize_skin_bundle(bundle_path: Path) -> dict[str, Any]:
    """Read electrical observables from an episolver skin .tbundle via tissuebundle alone."""
    b = Bundle(bundle_path)
    xs, ys, zs = (
        b.array("volume_x", mmap=False),
        b.array("volume_y", mmap=False),
        b.array("volume_z", mmap=False),
    )
    z, _, x = np.meshgrid(zs, ys, xs, indexing="ij")
    vol = (
        _dual_weights(zs)[:, None, None]
        * _dual_weights(ys)[None, :, None]
        * _dual_weights(xs)[None, None, :]
    )
    tj_z = float(b.constants["tight_junction_z_um"])
    wound_x = float(b.constants["wound_x_um"])
    far_cut = min(300.0, 0.35 * float(xs.max() - xs.min()))

    def _wmean(arr: np.ndarray, mask: np.ndarray) -> float | None:
        w = vol[mask]
        if w.size == 0 or w.sum() <= 0:
            return None
        return float(np.sum(arr[mask] * w) / np.sum(w))

    def _battery(frame_idx: int) -> float | None:
        phi = b.frame("phi_ecs", frame_idx)
        reg = b.frame("region", frame_idx)
        far = np.abs(x - wound_x) > far_cut
        below = (reg == 1) & (z < tj_z - 0.1) & (z > tj_z - 6.0) & far
        above = (reg == 1) & (z > tj_z + 0.1) & far
        vb, va = _wmean(phi, below), _wmean(phi, above)
        return None if vb is None or va is None else float(vb - va)

    vmem0 = b.frame("vmem", 0)
    layer0 = b.frame("layer", 0)
    last_idx = b.n_frames - 1
    ex_last = b.frame("efield_x", last_idx)
    reg_last = b.frame("region", last_idx)
    offset = x - wound_x
    toward = -ex_last * np.sign(offset)
    near_band = (
        (reg_last == 1) & (z > tj_z + 0.1) & (np.abs(offset) >= 20.0) & (np.abs(offset) <= 60.0)
    )

    return {
        "bundle": str(bundle_path),
        "n_cells": b.n_cells,
        "n_frames": b.n_frames,
        "battery_intact_mV": _battery(0),
        "battery_final_mV": _battery(last_idx),
        "vmem_basal_spinous_intact_mV": float(np.nanmean(vmem0[(layer0 == 0) | (layer0 == 1)])),
        "vmem_granular_intact_mV": float(np.nanmean(vmem0[layer0 == 2])),
        "field_beneath_corneum_20_60um_mV_per_mm": _wmean(toward, near_band),
    }


def run_bridge(
    manifest_path: Path,
    work_dir: Path | None = None,
    episolver_dir: Path = EPISOLVER_DIR,
    tier_filter: str | None = "nominal",
    limit: int | None = None,
) -> Path:
    """Run base config + emitted scenarios through episolver skin-sim via subprocess.

    Preserves zero Python import coupling between cellgemma-adapter and epithelium-solver.
    """
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    base_cfg = Path(manifest["base_config_path"])
    out_work = work_dir or (manifest_path.parent / "bundles")
    out_work.mkdir(parents=True, exist_ok=True)

    def _run_one(cfg_path: Path, stem: str) -> dict[str, Any]:
        bundle_out = out_work / stem / f"{stem}.tbundle"
        cmd = [
            "uv",
            "run",
            "--directory",
            str(episolver_dir),
            "episolver",
            "skin-sim",
            str(cfg_path.resolve()),
            "--out",
            str(bundle_out.resolve()),
        ]
        child_env = {k: v for k, v in os.environ.items() if k != "VIRTUAL_ENV"}
        subprocess.run(cmd, check=True, env=child_env)
        return summarize_skin_bundle(bundle_out)

    base_summary = _run_one(base_cfg, "baseline")
    scenarios = manifest.get("scenarios", [])
    if tier_filter is not None:
        scenarios = [s for s in scenarios if s["tier"] == tier_filter]
    if limit is not None:
        scenarios = scenarios[:limit]

    comparisons: list[dict[str, Any]] = []
    for sc in scenarios:
        sim = _run_one(Path(sc["yaml_path"]), sc["name"])
        delta_bat = (
            sim["battery_intact_mV"] - base_summary["battery_intact_mV"]
            if sim["battery_intact_mV"] is not None
            and base_summary["battery_intact_mV"] is not None
            else None
        )
        delta_field = (
            sim["field_beneath_corneum_20_60um_mV_per_mm"]
            - base_summary["field_beneath_corneum_20_60um_mV_per_mm"]
            if sim["field_beneath_corneum_20_60um_mV_per_mm"] is not None
            and base_summary["field_beneath_corneum_20_60um_mV_per_mm"] is not None
            else None
        )
        comparisons.append(
            {
                "scenario": sc["name"],
                "yaml_sha256": sc["yaml_sha256"],
                "baseline": sc["baseline"],
                "perturbation_id": sc["perturbation_id"],
                "tier": sc["tier"],
                "applied_genes": sc["applied_genes"],
                "observables": sim,
                "delta_vs_static_baseline": {
                    "battery_intact_mV": delta_bat,
                    "field_beneath_corneum_20_60um_mV_per_mm": delta_field,
                },
            }
        )

    bridge_report = {
        "source_kind": "cellgemma_prior_unverified",
        "manifest": str(manifest_path.resolve()),
        "static_baseline": base_summary,
        "comparisons": comparisons,
    }
    report_path = manifest_path.parent / "bridge.json"
    report_path.write_text(json.dumps(bridge_report, indent=2) + "\n", encoding="utf-8")
    return report_path
