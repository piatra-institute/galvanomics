"""Blinded prospective corneal prediction manifest freezer & scorer.

Implements the exact cryptographic pre-deposit and scoring contract in
``docs/cornea-prospective-protocol.md`` (answering ``docs/project-critique.md`` Milestone #3):

1. ``freeze_prospective_manifest`` calibrates strictly on partner-supplied intact baseline
   parameters, evaluates both the 3D GHK vibrating-probe forward model (C1, C3, C4) and the
   0D proportional-TEP comparator, and seals the payload with a SHA-256 digest.
2. ``score_prospective_dataset`` verifies the manifest SHA-256 against tampering, parses raw
   per-cornea paired CSV records (preserving exclusions), compares 3D vs. 0D error, and
   computes exact Gaussian posterior probabilities and Bayes factors across {C1, C3, C4}.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal

import numpy as np
import yaml
from episolver.cornea import (
    InterventionSpec,
    build_cornea_config,
    calibrate_intact_baseline,
    equilibrate_intact_column,
    measure_cornea_observables,
)
from episolver.geometry import build_tissue
from episolver.instrument import VibratingProbeSpec, cornea_vibrating_probe
from episolver.params import TimeSpec
from episolver.solver import Epithelium
from pydantic import BaseModel, ConfigDict, Field

PROSPECTIVE_ARMS: dict[str, InterventionSpec] = {
    "cl_free": InterventionSpec(
        id="cl_free",
        label="Cl--free apical ATS",
        short_label="Cl--free",
        apical_bath="cl_free",
    ),
    "cl_free_dids": InterventionSpec(
        id="cl_free_dids",
        label="Cl--free apical ATS + 200 uM DIDS",
        short_label="Cl--free+DIDS",
        apical_bath="cl_free",
        d_cl_scale=0.0,
    ),
    "cl_free_furo": InterventionSpec(
        id="cl_free_furo",
        label="Cl--free apical ATS + 20 uM furosemide",
        short_label="Cl--free+Furo",
        apical_bath="cl_free",
        nkcc_scale=0.0,
    ),
    "cl_free_amil": InterventionSpec(
        id="cl_free_amil",
        label="Cl--free apical ATS + apical amiloride/ENaC block",
        short_label="Cl--free+Amil",
        apical_bath="cl_free",
        d_na_scale=0.0,
    ),
    "aminophylline": InterventionSpec(
        id="aminophylline",
        label="Normal ATS + 10 mM aminophylline (3x apical ClLeak)",
        short_label="Aminoph. 3x",
        d_cl_scale=3.0,
    ),
    "na_free": InterventionSpec(
        id="na_free",
        label="Na+-free apical ATS",
        short_label="Na+-free",
        apical_bath="na_free",
    ),
}

RIVAL_FOLD_FACTORS: dict[str, tuple[float, float]] = {
    "C1": (1.0, 1.0),
    "C3": (3.2538, 1.0),
    "C4": (1.0, 7.0778),
}


class ProspectiveSpec(BaseModel):
    """Partner-agreed baseline geometry, bath & probe acquisition contract (pre-unblinding)."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    study_id: str = Field(min_length=1)
    species: str = "rat"
    observable: Literal["vibrating_probe_pct", "atp_respirometry_pct"] = "vibrating_probe_pct"
    baseline_intact_tep_mv: float = Field(30.0, gt=0.0)
    baseline_rt_ohm_cm2: float = Field(2000.0, gt=0.0)
    baseline_cl_i_mm: float = Field(35.0, gt=0.0)
    baseline_na_fraction: float = Field(0.50, gt=0.05, lt=0.95)
    wound_radius_um: float = Field(200.0, gt=10.0)
    apical_bath_um: float = Field(200.0, gt=20.0)
    probe_standoff_um: float = Field(50.0, gt=0.0)
    probe_height_um: float = Field(50.0, gt=0.0)
    probe_excursion_um: float = Field(30.0, gt=0.0)
    arms: tuple[str, ...] = ("cl_free_dids", "cl_free_furo", "cl_free_amil", "aminophylline")
    model_uncertainty_pct: float = Field(8.0, gt=0.0)
    cols: int = Field(30, ge=10)
    rows: int = Field(30, ge=10)
    sim_s: float = Field(2.0, gt=0.0)


def _canonical_sha256(obj: Any) -> str:
    encoded = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _git_head_sha() -> str | None:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], stderr=subprocess.DEVNULL, text=True
        ).strip()
        return out or None
    except Exception:
        return None


def load_prospective_spec(path: Path) -> ProspectiveSpec:
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    return ProspectiveSpec.model_validate(raw)


def _run_arm_model(
    baseline,
    spec: ProspectiveSpec,
    arm_spec: InterventionSpec,
    ext_cl_fmax: float,
    ext_na_fmax: float,
) -> dict[str, Any]:
    st = equilibrate_intact_column(
        baseline,
        arm_spec,
        electrodiffusive=True,
        ext_cl_fmax=ext_cl_fmax,
        ext_na_fmax=ext_na_fmax,
    )
    time_spec = TimeSpec(
        init_dt_s=0.01,
        init_s=0.1,
        dt_s=0.01,
        sim_s=spec.sim_s,
        sample_s=max(0.1, spec.sim_s / 5.0),
    )
    cfg = build_cornea_config(
        f"prospective-{spec.study_id}-{arm_spec.id}",
        baseline,
        st,
        arm_spec,
        apical_bath_um=spec.apical_bath_um,
        time_spec=time_spec,
        cols=spec.cols,
        rows=spec.rows,
        wound_radius_um=spec.wound_radius_um,
        electrodiffusive=True,
        ext_cl_fmax=ext_cl_fmax,
        ext_na_fmax=ext_na_fmax,
    )
    cfg_sha = hashlib.sha256(cfg.model_dump_json().encode("utf-8")).hexdigest()
    model = Epithelium(cfg, build_tissue(cfg))
    frames, _ = model.run()
    obs = measure_cornea_observables(model, frames)
    probe = cornea_vibrating_probe(
        model,
        frames[-1].data["phi_bath_apical"],
        VibratingProbeSpec(
            standoff_um=spec.probe_standoff_um,
            height_um=spec.probe_height_um,
            excursion_um=spec.probe_excursion_um,
        ),
    )
    budget = model.energy_budget()
    return {
        "config_sha256": cfg_sha,
        "intact_tep_mV": float(obs["intact_tep_mV"]),
        "shunt_uA_cm2": float(obs["wound_current_uA_cm2"]),
        "probe_3d_uA_cm2": float(probe["j_radial_3d_uA_cm2"]),
        "probe_2d_uA_cm2": float(probe["j_radial_2d_uA_cm2"]),
        "sheet_atp_uW_cm2": float(budget.sheet_atp_power_uW_cm2),
        "max_kcl_residual": float(obs["max_kcl_residual"]),
        "max_charge_error": float(obs["max_charge_error"]),
    }


def freeze_prospective_manifest(spec: ProspectiveSpec, out_path: Path) -> Path:
    """Compute and cryptographically seal a pre-unblinding corneal prediction manifest."""
    if out_path.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing sealed manifest {out_path}. Choose a fresh path."
        )
    for arm in spec.arms:
        if arm not in PROSPECTIVE_ARMS:
            raise ValueError(f"Unknown arm {arm!r}; valid arms: {sorted(PROSPECTIVE_ARMS)}")

    baseline = calibrate_intact_baseline(
        rt_ohm_cm2=spec.baseline_rt_ohm_cm2,
        target_tep_mv=spec.baseline_intact_tep_mv,
        target_cl_mm=spec.baseline_cl_i_mm,
        target_na_frac=spec.baseline_na_fraction,
    )
    normal_spec = InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    ctrl = _run_arm_model(baseline, spec, normal_spec, 1.0, 1.0)

    arm_predictions: dict[str, Any] = {}
    max_kcl = ctrl["max_kcl_residual"]
    max_chg = ctrl["max_charge_error"]
    for arm_id in spec.arms:
        arm_spec = PROSPECTIVE_ARMS[arm_id]
        rivals_out: dict[str, Any] = {}
        for rname, (f_cl, f_na) in RIVAL_FOLD_FACTORS.items():
            # Normal-ATS arms are identical across C1, C3, C4; reuse C1 to avoid duplicate work.
            if arm_spec.apical_bath == "normal" and rname != "C1":
                rivals_out[rname] = dict(rivals_out["C1"])
                continue
            res = _run_arm_model(baseline, spec, arm_spec, f_cl, f_na)
            max_kcl = max(max_kcl, res["max_kcl_residual"])
            max_chg = max(max_chg, res["max_charge_error"])
            probe_pct = (res["probe_3d_uA_cm2"] / ctrl["probe_3d_uA_cm2"] - 1.0) * 100.0
            shunt_pct = (res["shunt_uA_cm2"] / ctrl["shunt_uA_cm2"] - 1.0) * 100.0
            tep_pct = (res["intact_tep_mV"] / ctrl["intact_tep_mV"] - 1.0) * 100.0
            atp_pct = (res["sheet_atp_uW_cm2"] / ctrl["sheet_atp_uW_cm2"] - 1.0) * 100.0
            primary = atp_pct if spec.observable == "atp_respirometry_pct" else probe_pct
            rivals_out[rname] = {
                "primary_pct": round(primary, 3),
                "ci95_pct": [
                    round(primary - 1.96 * spec.model_uncertainty_pct, 3),
                    round(primary + 1.96 * spec.model_uncertainty_pct, 3),
                ],
                "probe_3d_pct": round(probe_pct, 3),
                "shunt_pct": round(shunt_pct, 3),
                "tep_0d_pct": round(tep_pct, 3),
                "atp_pct": round(atp_pct, 3),
                "config_sha256": res["config_sha256"],
            }
        tep_0d = rivals_out["C1"]["tep_0d_pct"]
        arm_predictions[arm_id] = {
            "label": arm_spec.label,
            "models_3d": rivals_out,
            "comparator_0d_tep": {
                "primary_pct": tep_0d,
                "ci95_pct": [
                    round(tep_0d - 1.96 * spec.model_uncertainty_pct, 3),
                    round(tep_0d + 1.96 * spec.model_uncertainty_pct, 3),
                ],
            },
        }

    payload = {
        "schema": "galvanomics/prospective-manifest/v1",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_head_sha": _git_head_sha(),
        "spec": spec.model_dump(mode="json"),
        "control_baseline": ctrl,
        "conservation": {"max_kcl_residual": max_kcl, "max_charge_error": max_chg},
        "arms": arm_predictions,
        "scoring_rules": {
            "advantage_3d_min_pp": 15.0,
            "decisive_posterior_min": 0.95,
            "decisive_bf_min": 19.0,
            "joint_falsification_z_min": 3.0,
            "protocol_doc": "docs/cornea-prospective-protocol.md",
        },
    }
    sealed = {
        "manifest_sha256": _canonical_sha256(payload),
        "payload": payload,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(sealed, indent=2) + "\n", encoding="utf-8")
    return out_path


def verify_manifest(manifest_path: Path) -> dict[str, Any]:
    """Load and cryptographically verify a sealed prospective manifest."""
    doc = json.loads(manifest_path.read_text(encoding="utf-8"))
    expected = doc.get("manifest_sha256")
    payload = doc.get("payload")
    if not expected or not isinstance(payload, dict):
        raise ValueError(f"Malformed prospective manifest: {manifest_path}")
    actual = _canonical_sha256(payload)
    if actual != expected:
        raise ValueError(
            f"Manifest SHA-256 mismatch for {manifest_path}: expected {expected}, got {actual}"
        )
    return doc


def score_prospective_dataset(
    manifest_path: Path,
    data_csv: Path,
    out_path: Path,
) -> Path:
    """Score a blinded per-cornea CSV against a SHA-256-verified prediction manifest."""
    sealed = verify_manifest(manifest_path)
    payload = sealed["payload"]
    sigma_model = float(payload["spec"]["model_uncertainty_pct"])
    rules = payload["scoring_rules"]

    raw_bytes = data_csv.read_bytes()
    data_sha = hashlib.sha256(raw_bytes).hexdigest()

    required_cols = {
        "cornea_id",
        "arm",
        "baseline_value",
        "treated_value",
        "wound_width_um",
        "excluded_reason",
    }
    per_arm_vals: dict[str, list[float]] = {}
    seen_ids: dict[str, set[str]] = {}
    excluded_rows: list[dict[str, str]] = []

    with data_csv.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or not required_cols.issubset(set(reader.fieldnames)):
            missing = sorted(required_cols - set(reader.fieldnames or ()))
            raise ValueError(f"CSV missing required columns: {missing}")
        for row in reader:
            reason = (row.get("excluded_reason") or "").strip()
            if reason:
                excluded_rows.append(
                    {
                        "cornea_id": row["cornea_id"].strip(),
                        "arm": row["arm"].strip(),
                        "excluded_reason": reason,
                    }
                )
                continue
            arm = row["arm"].strip()
            cid = row["cornea_id"].strip()
            if arm not in payload["arms"]:
                raise ValueError(f"CSV contains arm {arm!r} not frozen in manifest")
            ids = seen_ids.setdefault(arm, set())
            if cid in ids:
                raise ValueError(f"Duplicate biological unit cornea_id={cid!r} in arm {arm!r}")
            ids.add(cid)
            base_v = float(row["baseline_value"])
            treat_v = float(row["treated_value"])
            if base_v == 0.0:
                raise ValueError(f"Zero baseline_value for cornea_id={cid!r} in arm {arm!r}")
            pct = (treat_v / base_v - 1.0) * 100.0
            per_arm_vals.setdefault(arm, []).append(pct)

    if not per_arm_vals:
        raise ValueError("No valid non-excluded rows found in dataset CSV")

    arm_scores: dict[str, Any] = {}
    log_lik = {"C1": 0.0, "C3": 0.0, "C4": 0.0}
    abs_errs_3d = {"C1": [], "C3": [], "C4": []}
    abs_errs_0d: list[float] = []
    all_rivals_z_exceed: dict[str, bool] = {"C1": True, "C3": True, "C4": True}

    for arm, vals in per_arm_vals.items():
        arr = np.asarray(vals, dtype=float)
        n = int(len(arr))
        obs_mean = float(np.mean(arr))
        obs_sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
        obs_se = float(obs_sd / math.sqrt(n)) if n > 1 else 0.0
        sigma_eff = math.sqrt(obs_se**2 + sigma_model**2)

        arm_manifest = payload["arms"][arm]
        pred_0d = float(arm_manifest["comparator_0d_tep"]["primary_pct"])
        err_0d = abs(pred_0d - obs_mean)
        z_0d = err_0d / sigma_eff
        abs_errs_0d.append(err_0d)

        rival_metrics: dict[str, Any] = {}
        for rname in ("C1", "C3", "C4"):
            pred_r = float(arm_manifest["models_3d"][rname]["primary_pct"])
            err_r = abs(pred_r - obs_mean)
            z_r = err_r / sigma_eff
            z_obs = err_r / obs_se if obs_se > 1e-12 else (0.0 if err_r == 0.0 else float("inf"))
            abs_errs_3d[rname].append(err_r)
            log_lik[rname] += -0.5 * ((obs_mean - pred_r) / sigma_eff) ** 2 - math.log(sigma_eff)
            if z_obs <= float(rules["joint_falsification_z_min"]) and (
                obs_mean * pred_r >= 0.0 or abs(obs_mean) < 10.0
            ):
                all_rivals_z_exceed[rname] = False
            rival_metrics[rname] = {
                "predicted_pct": round(pred_r, 3),
                "abs_error_pp": round(err_r, 3),
                "z_score": round(z_r, 3),
                "z_obs_se": round(z_obs, 3) if math.isfinite(z_obs) else None,
            }

        best_r = min(("C1", "C3", "C4"), key=lambda r: rival_metrics[r]["abs_error_pp"])
        best_err_3d = rival_metrics[best_r]["abs_error_pp"]
        adv_pp = err_0d - best_err_3d
        within_band = best_err_3d <= max(2.0 * obs_se, 20.0)
        if adv_pp >= float(rules["advantage_3d_min_pp"]) and within_band:
            vs_0d_verdict = "3D_ADVANTAGE"
        elif within_band or err_0d <= max(2.0 * obs_se, 20.0):
            vs_0d_verdict = "0D_TIE_OR_WIN"
        else:
            vs_0d_verdict = "BOTH_MISS"

        arm_scores[arm] = {
            "n_corneas": n,
            "observed_mean_pct": round(obs_mean, 3),
            "observed_sd_pct": round(obs_sd, 3),
            "observed_se_pct": round(obs_se, 3),
            "comparator_0d_tep": {
                "predicted_pct": round(pred_0d, 3),
                "abs_error_pp": round(err_0d, 3),
                "z_score": round(z_0d, 3),
            },
            "models_3d": rival_metrics,
            "best_3d_model": best_r,
            "advantage_3d_over_0d_pp": round(adv_pp, 3),
            "vs_0d_verdict": vs_0d_verdict,
        }

    # Equal-prior posterior probabilities and top-vs-runner-up Bayes factor.
    max_ll = max(log_lik.values())
    unnorm = {k: math.exp(v - max_ll) for k, v in log_lik.items()}
    z_sum = sum(unnorm.values())
    posteriors = {k: unnorm[k] / z_sum for k in ("C1", "C3", "C4")}
    ranked = sorted(("C1", "C3", "C4"), key=lambda k: posteriors[k], reverse=True)
    top_m, second_m = ranked[0], ranked[1]
    bf_12 = (
        posteriors[top_m] / posteriors[second_m] if posteriors[second_m] > 1e-300 else float("inf")
    )
    joint_falsified = all(all_rivals_z_exceed.values())
    top_within = all(
        arm_scores[a]["models_3d"][top_m]["abs_error_pp"]
        <= max(2.5 * arm_scores[a]["observed_se_pct"], 25.0)
        for a in arm_scores
    )
    if joint_falsified:
        mech_verdict = "JOINT_FALSIFICATION"
    elif (
        posteriors[top_m] >= float(rules["decisive_posterior_min"])
        and bf_12 >= float(rules["decisive_bf_min"])
        and top_within
    ):
        mech_verdict = "DECISIVE_WINNER"
    else:
        mech_verdict = "INCONCLUSIVE"

    scorecard = {
        "schema": "galvanomics/prospective-scorecard/v1",
        "scored_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "manifest_path": str(manifest_path),
        "manifest_sha256_verified": sealed["manifest_sha256"],
        "dataset_csv_path": str(data_csv),
        "dataset_csv_sha256": data_sha,
        "excluded_rows": excluded_rows,
        "arm_scores": arm_scores,
        "aggregate_mae_pp": {
            "comparator_0d_tep": round(float(np.mean(abs_errs_0d)), 3),
            **{r: round(float(np.mean(abs_errs_3d[r])), 3) for r in ("C1", "C3", "C4")},
        },
        "mechanism_inference": {
            "log_likelihoods": {k: round(v, 4) for k, v in log_lik.items()},
            "posterior_probabilities": {k: round(v, 6) for k, v in posteriors.items()},
            "leading_model": top_m,
            "runner_up_model": second_m,
            "bayes_factor_top_vs_second": round(bf_12, 3) if math.isfinite(bf_12) else None,
            "verdict": mech_verdict,
        },
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(scorecard, indent=2) + "\n", encoding="utf-8")
    return out_path
