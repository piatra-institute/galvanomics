"""Track 1C: 3-Way Corneal Rival Discrimination (C1 vs C3 vs C4).

Pre-registered in docs/cornea.md before running (P3_c3c4). Compares:
  - C1: fixed-conductance GHK + NKCC1 (H2b baseline),
  - C3: external apical [Cl-]ap-gated apical Cl- + NKCC1 upregulation,
  - C4: external apical [Cl-]ap relief of ENaC Cl- inhibition (Collier & Snyder 2009 JBC).
Leaves all prior frozen runs untouched.
"""

from __future__ import annotations

import hashlib
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from episolver.audit import Record
from episolver.cornea import (
    CORNEA_RT_OHM_CM2,
    PRIMARY_INTERVENTIONS,
    CorneaBaseline,
    InterventionSpec,
    build_cornea_config,
    calibrate_intact_baseline,
    equilibrate_intact_column,
    measure_cornea_observables,
)
from episolver.geometry import build_tissue
from episolver.params import RunConfig
from episolver.solver import Epithelium

from biocompiler.ir import MechanismSpec
from biocompiler.planner import CandidateExperiment, rank_discriminating_experiments
from biocompiler.studies import DEFAULT_RUNS, ID_COLS, ID_ROWS, ID_TIME, ID_WOUND_R


def _run_case_worker(case: tuple[str, str]) -> tuple[str, dict[str, Any]]:
    key, payload = case
    cfg = RunConfig.model_validate_json(payload)
    m = Epithelium(cfg, build_tissue(cfg))
    frames, _ = m.run()
    out = measure_cornea_observables(m, frames)
    out["energy_budget"] = m.energy_budget().to_dict()
    return key, out


def _calibrate_external_cl_rival(
    baseline: CorneaBaseline,
    *,
    kind: str,
    target_cl_free_pct: float = 137.0,
    max_fold: float = 25.0,
) -> dict[str, Any]:
    """Calibrate Rival C3 (ext_cl_fmax) or C4 (ext_na_fmax) in [1, max_fold] strictly on Cl0."""
    normal_spec = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    cl_free_spec = next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_cl_free")
    st0 = equilibrate_intact_column(
        baseline, normal_spec, preincubate_s=0.0, electrodiffusive=True
    )
    cfg0 = build_cornea_config(
        f"{kind}-cal-norm",
        baseline,
        st0,
        normal_spec,
        cols=ID_COLS,
        rows=ID_ROWS,
        wound_radius_um=ID_WOUND_R,
        time_spec=ID_TIME,
        electrodiffusive=True,
    )
    m0 = Epithelium(cfg0, build_tissue(cfg0))
    f0, _ = m0.run()
    j0 = measure_cornea_observables(m0, f0)["wound_current_uA_cm2"]

    grid = [1.0, 2.0, 4.0, 7.0, 10.0, 15.0, 20.0, max_fold]
    sweep = []
    for fm in grid:
        kw = {"ext_cl_fmax": fm} if kind == "C3" else {"ext_na_fmax": fm}
        st = equilibrate_intact_column(
            baseline, cl_free_spec, preincubate_s=1800.0, electrodiffusive=True, **kw
        )
        cfg = build_cornea_config(
            f"{kind}-cal-{fm:g}",
            baseline,
            st,
            cl_free_spec,
            cols=ID_COLS,
            rows=ID_ROWS,
            wound_radius_um=ID_WOUND_R,
            time_spec=ID_TIME,
            electrodiffusive=True,
            **kw,
        )
        m = Epithelium(cfg, build_tissue(cfg))
        fr, _ = m.run()
        meas = measure_cornea_observables(m, fr)
        pct = (meas["wound_current_uA_cm2"] / j0 - 1.0) * 100.0
        sweep.append(
            {
                "f_max": fm,
                "cl_free_pct": round(pct, 2),
                "intact_tep_mV": round(st.tep_mv, 2),
                "cl_i_mM": round(st.cl_i_mm, 2),
                "na_i_mM": round(st.na_i_mm, 2),
            }
        )

    pcts = [row["cl_free_pct"] for row in sweep]
    reaches = max(pcts) >= target_cl_free_pct
    if reaches:
        # Interpolate along the first monotone crossing of target_cl_free_pct.
        f_star = max_fold
        for i in range(len(grid) - 1):
            y0, y1 = pcts[i], pcts[i + 1]
            if (y0 <= target_cl_free_pct <= y1) or (y1 <= target_cl_free_pct <= y0):
                frac = (target_cl_free_pct - y0) / (y1 - y0) if y1 != y0 else 0.0
                f_star = float(grid[i] + frac * (grid[i + 1] - grid[i]))
                break
    else:
        f_star = float(grid[int(np.argmax(pcts))])

    return {
        "rival": kind,
        "target_cl_free_pct": target_cl_free_pct,
        "max_fold_bound": max_fold,
        "reaches_target_within_bound": reaches,
        "selected_f_max": round(f_star, 4),
        "sweep": sweep,
    }


def _passes_h2_bound(sp: InterventionSpec, pct: float) -> bool:
    lo_ok = sp.pass_lo is None or pct >= sp.pass_lo
    hi_ok = sp.pass_hi is None or pct <= sp.pass_hi
    return lo_ok and hi_ok


def run_phase3_cornea_c3c4_study(
    runs_dir: Path = DEFAULT_RUNS,
    *,
    workers: int = 6,
    cols: int = 30,
    rows: int = 30,
    wound_radius_um: float = 100.0,
) -> Path:
    """Execute preregistered 3-way corneal rival comparison C1 vs C3 vs C4 (P3_c3c4)."""
    rec = Record("phase3-cornea-c3c4", runs_dir)
    rec.data["note"] = (
        "Phase 3 follow-up comparing fixed-conductance C1 vs external-[Cl-]ap-gated Cl-/NKCC1 "
        "(C3) vs external-[Cl-]ap ENaC disinhibition (C4, Collier & Snyder 2009 JBC). "
        "Pre-registered in docs/cornea.md before running. Prior frozen records untouched."
    )

    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    c3_cal = _calibrate_external_cl_rival(baseline, kind="C3", target_cl_free_pct=137.0)
    c4_cal = _calibrate_external_cl_rival(baseline, kind="C4", target_cl_free_pct=137.0)
    f_c3 = float(c3_cal["selected_f_max"])
    f_c4 = float(c4_cal["selected_f_max"])

    normal_spec = InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    disc_specs = (
        InterventionSpec(
            id="I1_cl_free_plus_dids",
            label="Cl--free ATS + 200 uM DIDS",
            short_label="Cl0+DIDS",
            apical_bath="cl_free",
            d_cl_scale=0.0,
        ),
        InterventionSpec(
            id="I2_cl_free_plus_furosemide",
            label="Cl--free ATS + 20 uM furosemide",
            short_label="Cl0+Furo",
            apical_bath="cl_free",
            nkcc_scale=0.0,
        ),
        InterventionSpec(
            id="I3_cl_free_plus_amiloride",
            label="Cl--free ATS + apical Na+ block (amiloride / Na+-free)",
            short_label="Cl0+Amil",
            apical_bath="cl_free",
            d_na_scale=0.0,
        ),
    )

    mechanisms = (
        MechanismSpec(
            id="C1",
            label="Fixed-conductance GHK + NKCC1 (H2b baseline)",
            model_family="cornea_ghk_3d",
            parameters={"ext_cl_fmax": 1.0, "ext_na_fmax": 1.0},
            prior_weight=1.0 / 3.0,
            source="Frozen H2b electrodiffusive corneal model",
        ),
        MechanismSpec(
            id="C3",
            label="External [Cl-]ap-gated apical Cl- + NKCC1 upregulation",
            model_family="cornea_ghk_3d",
            parameters={"ext_cl_fmax": f_c3, "ext_na_fmax": 1.0},
            prior_weight=1.0 / 3.0,
            source="Apical low-[Cl-] Cl-/NKCC1 recruitment hypothesis",
        ),
        MechanismSpec(
            id="C4",
            label="External [Cl-]ap ENaC disinhibition (Collier & Snyder 2009 JBC)",
            model_family="cornea_ghk_3d",
            parameters={"ext_cl_fmax": 1.0, "ext_na_fmax": f_c4},
            prior_weight=1.0 / 3.0,
            source="Collier & Snyder 2009 JBC 284:29320 extracellular Cl- ENaC self-inhibition",
        ),
    )
    rival_kwargs = {m.id: dict(m.parameters) for m in mechanisms}
    rec.data["mechanisms"] = [m.model_dump(mode="json") for m in mechanisms]

    cases: dict[str, RunConfig] = {}
    st_norm = equilibrate_intact_column(
        baseline, normal_spec, preincubate_s=0.0, electrodiffusive=True
    )
    cases["normal"] = build_cornea_config(
        "c3c4-normal",
        baseline,
        st_norm,
        normal_spec,
        cols=cols,
        rows=rows,
        wound_radius_um=wound_radius_um,
        electrodiffusive=True,
    )

    for rival, rkw in rival_kwargs.items():
        for sp in PRIMARY_INTERVENTIONS:
            st = equilibrate_intact_column(
                baseline, sp, preincubate_s=1800.0, electrodiffusive=True, **rkw
            )
            cases[f"{rival}:{sp.id}"] = build_cornea_config(
                f"c3c4-{rival}-{sp.id}",
                baseline,
                st,
                sp,
                cols=cols,
                rows=rows,
                wound_radius_um=wound_radius_um,
                electrodiffusive=True,
                **rkw,
            )
        for sp in disc_specs:
            st = equilibrate_intact_column(
                baseline, sp, preincubate_s=1800.0, electrodiffusive=True, **rkw
            )
            cases[f"{rival}:{sp.id}"] = build_cornea_config(
                f"c3c4-{rival}-{sp.id}",
                baseline,
                st,
                sp,
                cols=cols,
                rows=rows,
                wound_radius_um=wound_radius_um,
                electrodiffusive=True,
                **rkw,
            )

    # Deduplicate identical physics configs across normal-ATS drugs (prove bit-for-bit identity!).
    hashes: dict[str, str] = {}
    unique_payloads: dict[str, tuple[str, str]] = {}
    key_to_hash: dict[str, str] = {}
    for k, cfg in cases.items():
        # Hash ignoring run name so physically identical configs share one simulation!
        phys_json = cfg.model_copy(update={"name": "canonical"}).model_dump_json()
        h = hashlib.sha256(phys_json.encode("utf-8")).hexdigest()
        hashes[k] = hashlib.sha256(cfg.model_dump_json().encode("utf-8")).hexdigest()
        key_to_hash[k] = h
        if h not in unique_payloads:
            unique_payloads[h] = (h, cfg.model_dump_json())

    # Freeze & persist all SHA-256 hashes BEFORE running any 3D simulation.
    rec.data["baseline_calibration"] = asdict(baseline)
    rec.data["c3_calibration"] = c3_cal
    rec.data["c4_calibration"] = c4_cal
    rec.data["frozen_config_sha256"] = hashes
    rec.data["unique_physics_runs"] = len(unique_payloads)
    rec.save()

    os.environ.setdefault("OMP_NUM_THREADS", "1")
    by_hash: dict[str, dict[str, Any]] = {}
    items = list(unique_payloads.values())
    with ProcessPoolExecutor(min(workers, len(items))) as pool:
        for h, res in pool.map(_run_case_worker, items):
            by_hash[h] = res
    full_res = {k: by_hash[key_to_hash[k]] for k in cases}

    base_j = full_res["normal"]["wound_current_uA_cm2"]
    base_tep = full_res["normal"]["intact_tep_mV"]
    base_atp = full_res["normal"]["energy_budget"]["sheet_atp_power_uW_cm2"]

    def _pct(key: str) -> float:
        return (full_res[key]["wound_current_uA_cm2"] / base_j - 1.0) * 100.0

    def _tep_pct(key: str) -> float:
        return (full_res[key]["intact_tep_mV"] / base_tep - 1.0) * 100.0

    # ---------------- Check 1: Conservation & Normal-ATS invariance ----------------
    max_kcl = max(r["max_kcl_residual"] for r in full_res.values())
    max_charge = max(r["max_charge_error"] for r in full_res.values())
    normal_ats_ids = [sp.id for sp in PRIMARY_INTERVENTIONS if sp.id != "H2_cl_free"]
    max_norm_diff = max(
        abs(_pct(f"{rv}:{sp_id}") - _pct(f"C1:{sp_id}"))
        for rv in ("C3", "C4")
        for sp_id in normal_ats_ids
    )
    rec.check(
        "P3_c3c4_conservation",
        max_kcl <= 1e-9 and max_charge <= 1e-6 and max_norm_diff <= 0.05,
        {
            "max_kcl_residual": max_kcl,
            "max_charge_error": max_charge,
            "max_normal_ats_diff_pct": round(max_norm_diff, 6),
            "unique_physics_runs": len(unique_payloads),
        },
        "KCL <= 1e-9, charge <= 1e-6, all 5 normal-ATS drugs unchanged within +-0.05% vs C1",
        "Verifies exact conservation & zero collateral damage on normal-ATS corneal drugs",
    )

    # ---------------- Check 2: Joint 6/6 H2 fit (+ 0D intact-TEP comparator) ----------------
    h2_matrix: dict[str, dict[str, Any]] = {}
    joint_pass_counts: dict[str, int] = {"C1": 0, "C3": 0, "C4": 0, "TEP_0D_C1": 0}
    for sp in PRIMARY_INTERVENTIONS:
        tep_val = _tep_pct(f"C1:{sp.id}")
        tep_ok = _passes_h2_bound(sp, tep_val)
        if tep_ok:
            joint_pass_counts["TEP_0D_C1"] += 1
        row: dict[str, Any] = {
            "measured_pct": sp.measured_pct,
            "TEP_0D_C1_pct": round(tep_val, 2),
            "TEP_0D_C1_pass": tep_ok,
        }
        for rv in ("C1", "C3", "C4"):
            val = _pct(f"{rv}:{sp.id}")
            ok = _passes_h2_bound(sp, val)
            row[f"{rv}_pct"] = round(val, 2)
            row[f"{rv}_pass"] = ok
            row[f"{rv}_tep_pct"] = round(_tep_pct(f"{rv}:{sp.id}"), 2)
            if ok:
                joint_pass_counts[rv] += 1
        h2_matrix[sp.id] = row

    rec.check(
        "P3_c3c4_joint_fit",
        joint_pass_counts["C3"] == 6 or joint_pass_counts["C4"] == 6,
        {
            "C1_h2_pass_count": joint_pass_counts["C1"],
            "C3_h2_pass_count": joint_pass_counts["C3"],
            "C4_h2_pass_count": joint_pass_counts["C4"],
            "C1_cl_free_pct": h2_matrix["H2_cl_free"]["C1_pct"],
            "C3_cl_free_pct": h2_matrix["H2_cl_free"]["C3_pct"],
            "C4_cl_free_pct": h2_matrix["H2_cl_free"]["C4_pct"],
            "C3_f_max": f_c3,
            "C4_f_max": f_c4,
        },
        "At least one of {C3, C4} passes all 6/6 original H2 interventions jointly",
        "Tests whether external-[Cl-]ap-gated Cl-/NKCC1 (C3) or ENaC disinhibition (C4) "
        "explains +137% without collateral damage",
    )

    # ---------------- Check 3: 3-Way Discrimination (C1 vs C3 vs C4, max 1.585 bits) --------
    def _atp_pct(key: str) -> float:
        return (
            full_res[key]["energy_budget"]["sheet_atp_power_uW_cm2"] / base_atp - 1.0
        ) * 100.0

    candidates = [
        CandidateExperiment(
            id="I1_cl_free_plus_dids",
            label="Cl--free ATS + 200 uM DIDS (vibrating probe %)",
            predictions=tuple(_pct(f"{rv}:I1_cl_free_plus_dids") for rv in ("C1", "C3", "C4")),
            sigma=8.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.85,
            unit="%",
            source="Vibrating probe (Vieira 2011 DIDS + Reid 2005 Cl--free)",
        ),
        CandidateExperiment(
            id="I2_cl_free_plus_furosemide",
            label="Cl--free ATS + 20 uM furosemide (vibrating probe %)",
            predictions=tuple(
                _pct(f"{rv}:I2_cl_free_plus_furosemide") for rv in ("C1", "C3", "C4")
            ),
            sigma=8.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.85,
            unit="%",
            source="Vibrating probe (Reid 2005 furosemide + Cl--free)",
        ),
        CandidateExperiment(
            id="I3_cl_free_plus_amiloride",
            label="Cl--free ATS + apical ENaC/Na+ block (vibrating probe %)",
            predictions=tuple(
                _pct(f"{rv}:I3_cl_free_plus_amiloride") for rv in ("C1", "C3", "C4")
            ),
            sigma=8.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.85,
            unit="%",
            source="Vibrating probe (Collier & Snyder 2009 ENaC specificity test)",
        ),
        CandidateExperiment(
            id="I4_cl_free_atp_power",
            label="Cl--free intact sheet ATP / O2 power change (%)",
            predictions=tuple(_atp_pct(f"{rv}:H2_cl_free") for rv in ("C1", "C3", "C4")),
            sigma=5.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.90,
            unit="%",
            source="Corneal O2/ATP respirometry (episolver.energetics)",
        ),
        CandidateExperiment(
            id="I5_cl_free_cl_i",
            label="Cl--free intracellular [Cl-]i microelectrode (mM)",
            predictions=tuple(
                float(full_res[f"{rv}:H2_cl_free"]["conc_final_mM"]["cl"])
                for rv in ("C1", "C3", "C4")
            ),
            sigma=2.0,
            setup_cost_hr=1.0,
            run_cost_hr=0.5,
            qc_survival_rate=0.65,
            unit="mM",
            source="Ion-selective Cl- microelectrode (Klyce / Bonanno)",
        ),
        CandidateExperiment(
            id="I6_cl_free_na_i",
            label="Cl--free intracellular [Na+]i microelectrode (mM)",
            predictions=tuple(
                float(full_res[f"{rv}:H2_cl_free"]["conc_final_mM"]["na"])
                for rv in ("C1", "C3", "C4")
            ),
            sigma=1.0,
            setup_cost_hr=1.0,
            run_cost_hr=0.5,
            qc_survival_rate=0.65,
            unit="mM",
            source="Ion-selective Na+ microelectrode",
        ),
    ]
    ranked = rank_discriminating_experiments(candidates, weights=(1.0, 1.0, 1.0))
    top = ranked[0]
    rec.check(
        "P3_c3c4_three_way_discriminate",
        top["info_bits"] >= 1.00,
        {
            "max_bits_3rivals": round(float(np.log2(3.0)), 4),
            "recommended_experiment": top["id"],
            "info_bits": top["info_bits"],
            "bits_per_effective_hr": top["bits_per_effective_hr"],
            "n_per_arm_80pct": top["n_per_arm_80pct"],
            "predictions_c1_c3_c4": top["predictions"],
        },
        "Top single untouched experiment achieves >= 1.00 bit across {C1, C3, C4} (max 1.585)",
        "Ranks 6 untouched assays separating fixed C1 vs Cl-/NKCC1 C3 vs ENaC-disinhibition C4",
    )

    rec.report(
        "rivals_c1_c3_c4",
        {
            "c3_calibration": c3_cal,
            "c4_calibration": c4_cal,
            "h2_joint_matrix": h2_matrix,
            "joint_pass_counts": joint_pass_counts,
            "ranked_discriminators": ranked,
        },
        "3-way corneal rival calibration, joint 6-drug fit, and optimal discriminator ranking",
    )
    return rec.save()
