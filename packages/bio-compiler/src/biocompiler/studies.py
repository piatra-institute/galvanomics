"""Preregistered Phase 3 study runners: P3_id, P3_rivals (C1 vs C2), and P3_metrology."""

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
    CORNEA_BL_KLEAK,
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
from episolver.params import RunConfig, TimeSpec
from episolver.solver import Epithelium

from biocompiler.planner import (
    CandidateExperiment,
    analyze_identifiability,
    interval_mutual_information_bits,
    rank_discriminating_experiments,
    sequential_deadline_benchmark,
)

DEFAULT_RUNS = Path(__file__).resolve().parents[2] / "runs"

# Fast 10x10 3D sheet for Fisher Jacobian & noisy recovery (same cell geometry, ~0.12s/run).
ID_TIME = TimeSpec(init_dt_s=0.01, init_s=0.15, dt_s=0.01, sim_s=0.8, sample_s=0.4)
ID_COLS, ID_ROWS, ID_WOUND_R = 10, 10, 75.0

PARAM_NAMES = ("rt_ohm_cm2", "d_na_ap", "d_cl_ap", "nkcc_alpha", "pump_alpha")

# Stated instrument noise sigmas (preregistered in docs/cornea.md & docs/plan.md).
CORNEA_OBS_SIGMAS = {
    "intact_tep_mV": 1.0,
    "na_free_pct": 5.0,
    "furosemide_pct": 5.0,
    "dids_pct": 5.0,
    "aminophylline_pct": 5.0,
    "intact_v_ap_mV": 2.0,
    "intact_cl_i_mM": 2.0,
    "furosemide_tep_mV": 1.0,
    "sheet_atp_uW_cm2": 1.0,  # ~5% of ~20 uW/cm^2 corneal sheet ATP power
}

ID_DESIGNS: dict[str, tuple[str, ...]] = {
    "D1_intact_tep_only": ("intact_tep_mV",),
    "D2_wound_drugs_only": (
        "intact_tep_mV",
        "na_free_pct",
        "furosemide_pct",
        "dids_pct",
        "aminophylline_pct",
    ),
    "D3_drugs_plus_microelectrode": (
        "intact_tep_mV",
        "na_free_pct",
        "furosemide_pct",
        "dids_pct",
        "aminophylline_pct",
        "intact_v_ap_mV",
        "intact_cl_i_mM",
    ),
    "D4_full_plus_bioenergetics": (
        "intact_tep_mV",
        "na_free_pct",
        "furosemide_pct",
        "dids_pct",
        "aminophylline_pct",
        "intact_v_ap_mV",
        "intact_cl_i_mM",
        "furosemide_tep_mV",
        "sheet_atp_uW_cm2",
    ),
}


def _baseline_from_theta(theta_log: np.ndarray, ref: CorneaBaseline) -> CorneaBaseline:
    rt, d_na, d_cl, nkcc, pump = (float(np.exp(v)) for v in theta_log)
    return CorneaBaseline(
        rt_ohm_cm2=rt,
        pump_alpha=pump,
        k_leak_bl=CORNEA_BL_KLEAK,
        d_na_ap=d_na,
        d_cl_ap=d_cl,
        nkcc_alpha=nkcc,
        v_ap_v=ref.v_ap_v,
        v_bl_v=ref.v_bl_v,
        tep_mv=ref.tep_mv,
        na_i_mm=ref.na_i_mm,
        k_i_mm=ref.k_i_mm,
        cl_i_mm=ref.cl_i_mm,
        na_current_fraction=ref.na_current_fraction,
        intact_current_uA_cm2=ref.intact_current_uA_cm2,
    )


def _eval_cornea_id_observables(theta_log: np.ndarray, ref: CorneaBaseline) -> dict[str, float]:
    """Evaluate all 9 corneal observables on the real 3D GHK Epithelium solver."""
    bl = _baseline_from_theta(theta_log, ref)
    normal_spec = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    # Equilibrate intact normal steady state for arbitrary parameter vector theta!
    st0 = equilibrate_intact_column(bl, normal_spec, preincubate_s=3600.0, electrodiffusive=True)
    bl_eq = CorneaBaseline(
        rt_ohm_cm2=bl.rt_ohm_cm2,
        pump_alpha=bl.pump_alpha,
        k_leak_bl=bl.k_leak_bl,
        d_na_ap=bl.d_na_ap,
        d_cl_ap=bl.d_cl_ap,
        nkcc_alpha=bl.nkcc_alpha,
        v_ap_v=st0.v_ap_v,
        v_bl_v=st0.v_bl_v,
        tep_mv=st0.tep_mv,
        na_i_mm=st0.na_i_mm,
        k_i_mm=st0.k_i_mm,
        cl_i_mm=st0.cl_i_mm,
        na_current_fraction=bl.na_current_fraction,
        intact_current_uA_cm2=st0.intact_current_uA_cm2,
    )

    def _run_one(spec: InterventionSpec, st) -> tuple[dict[str, Any], float]:
        cfg = build_cornea_config(
            f"id-{spec.id}",
            bl_eq,
            st,
            spec,
            cols=ID_COLS,
            rows=ID_ROWS,
            wound_radius_um=ID_WOUND_R,
            time_spec=ID_TIME,
            electrodiffusive=True,
        )
        m = Epithelium(cfg, build_tissue(cfg))
        frames, _ = m.run()
        eb = m.energy_budget()
        return measure_cornea_observables(m, frames), eb.sheet_atp_power_uW_cm2

    base_m, base_atp = _run_one(normal_spec, st0)
    base_j = base_m["wound_current_uA_cm2"]

    drug_specs = {
        "na_free": next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_na_free"),
        "furosemide": next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_furosemide"),
        "dids": next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_dids"),
        "aminophylline": next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_aminophylline"),
    }
    drug_pct: dict[str, float] = {}
    furo_tep = 0.0
    for key, sp in drug_specs.items():
        st = equilibrate_intact_column(bl_eq, sp, preincubate_s=1800.0, electrodiffusive=True)
        res, _ = _run_one(sp, st)
        drug_pct[f"{key}_pct"] = (res["wound_current_uA_cm2"] / base_j - 1.0) * 100.0
        if key == "furosemide":
            furo_tep = res["intact_tep_mV"]

    return {
        "intact_tep_mV": base_m["intact_tep_mV"],
        "intact_v_ap_mV": base_m["intact_vmem_apical_mV"],
        "intact_cl_i_mM": base_m["conc_final_mM"]["cl"],
        "intact_na_i_mM": base_m["conc_final_mM"]["na"],
        "furosemide_tep_mV": furo_tep,
        "sheet_atp_uW_cm2": base_atp,
        **drug_pct,
    }


def _run_full_case_worker(case: tuple[str, str]) -> tuple[str, dict[str, Any]]:
    key, payload = case
    cfg = RunConfig.model_validate_json(payload)
    m = Epithelium(cfg, build_tissue(cfg))
    frames, _ = m.run()
    out = measure_cornea_observables(m, frames)
    out["energy_budget"] = m.energy_budget().to_dict()
    return key, out


def _calibrate_rival_c2_fmax(baseline: CorneaBaseline, target_cl_free_pct: float = 137.0) -> dict:
    """Calibrate Rival C2's WNK/SPAK fold cap F_max in [1, 10] strictly on Cl--free ATS."""
    normal_spec = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    cl_free_spec = next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_cl_free")
    st0 = equilibrate_intact_column(
        baseline, normal_spec, preincubate_s=0.0, electrodiffusive=True
    )
    cfg0 = build_cornea_config(
        "c2-cal-norm",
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

    grid = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    sweep = []
    for fm in grid:
        st = equilibrate_intact_column(
            baseline, cl_free_spec, preincubate_s=1800.0, electrodiffusive=True, wnk_fmax=fm
        )
        cfg = build_cornea_config(
            f"c2-cal-{fm:g}",
            baseline,
            st,
            cl_free_spec,
            cols=ID_COLS,
            rows=ID_ROWS,
            wound_radius_um=ID_WOUND_R,
            time_spec=ID_TIME,
            electrodiffusive=True,
            wnk_fmax=fm,
        )
        m = Epithelium(cfg, build_tissue(cfg))
        fr, _ = m.run()
        pct = (measure_cornea_observables(m, fr)["wound_current_uA_cm2"] / j0 - 1.0) * 100.0
        sweep.append({"f_max": fm, "cl_free_pct": round(pct, 2), "cl_i_mM": round(st.cl_i_mm, 2)})

    # Interpolate target_cl_free_pct if bracketed inside [1, 10]; otherwise clamp at bound 10.0.
    pcts = [row["cl_free_pct"] for row in sweep]
    reaches_target = max(pcts) >= target_cl_free_pct
    if reaches_target:
        order = np.argsort(pcts)
        f_star = float(
            np.interp(target_cl_free_pct, np.asarray(pcts)[order], np.asarray(grid)[order])
        )
    else:
        f_star = 10.0
    return {
        "target_cl_free_pct": target_cl_free_pct,
        "reaches_target_within_10x": reaches_target,
        "selected_f_max": round(f_star, 4),
        "sweep": sweep,
    }


def run_phase3_cornea_study(
    runs_dir: Path = DEFAULT_RUNS,
    workers: int = 6,
) -> Path:
    """Execute preregistered Phase 3 studies P3_id and P3_rivals on rat cornea."""
    rec = Record("phase3-cornea", runs_dir)
    rec.data["note"] = (
        "Phase 3 cornea identifiability (P3_id, 4 designs) and Rival C1 vs C2 WNK/SPAK "
        "discrimination (P3_rivals, 6 untouched interventions), preregistered in docs/cornea.md "
        "and docs/plan.md before running. Machine-checked, not human-confirmed."
    )

    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    theta_true = np.log(
        np.array(
            [
                baseline.rt_ohm_cm2,
                baseline.d_na_ap,
                baseline.d_cl_ap,
                baseline.nkcc_alpha,
                baseline.pump_alpha,
            ],
            dtype=float,
        )
    )

    # Set dynamic ATP noise to 5% of baseline corneal sheet ATP power.
    y_true = _eval_cornea_id_observables(theta_true, baseline)
    obs_sigmas = dict(CORNEA_OBS_SIGMAS)
    obs_sigmas["sheet_atp_uW_cm2"] = round(0.05 * y_true["sheet_atp_uW_cm2"], 4)

    # ---------------- Study 1: P3_id (4 stated measurement designs) ----------------
    # Cache forward evaluations across designs sharing the exact same Jacobian!
    eval_cache: dict[tuple[float, ...], dict[str, float]] = {}

    def _cached_forward(th: np.ndarray) -> dict[str, float]:
        key = tuple(round(float(x), 10) for x in th)
        if key not in eval_cache:
            eval_cache[key] = _eval_cornea_id_observables(th, baseline)
        return eval_cache[key]

    design_results: dict[str, Any] = {}
    for dname, obs_keys in ID_DESIGNS.items():
        design_results[dname] = analyze_identifiability(
            PARAM_NAMES,
            theta_true,
            _cached_forward,
            obs_keys,
            obs_sigmas,
            fd_step=0.02,
            run_recovery=(dname == "D4_full_plus_bioenergetics"),
            perturb_frac=0.30,
            seed=20261208,
        )

    unident_designs = [
        d
        for d, r in design_results.items()
        if r["status"] == "UNIDENTIFIABLE"
        and (
            r["max_crlb_relative_sd"] is None
            or r["max_crlb_relative_sd"] > 1.0
            or r["condition_number"] is None
            or r["condition_number"] > 1e4
        )
    ]
    recov_designs = [
        d
        for d, r in design_results.items()
        if r["status"] == "RECOVERABLE"
        and r["synthetic_recovery"] is not None
        and r["synthetic_recovery"]["max_relative_error"] <= 0.25
    ]

    rec.check(
        "P3_id_unidentifiable",
        len(unident_designs) >= 1,
        {
            "denominator_designs": len(ID_DESIGNS),
            "unidentifiable_designs": unident_designs,
            "D1_rank": design_results["D1_intact_tep_only"]["fim_rank"],
            "D2_max_crlb_rel_sd": design_results["D2_wound_drugs_only"]["max_crlb_relative_sd"],
            "D2_condition_number": design_results["D2_wound_drugs_only"]["condition_number"],
        },
        "At least 1 of 4 designs formally unidentifiable (max CRLB SD > 100% or cond > 1e4)",
        "Demonstrates non-identifiability from incomplete corneal measurement designs",
    )
    d4 = design_results["D4_full_plus_bioenergetics"]
    rec.check(
        "P3_id_recoverable",
        len(recov_designs) >= 1,
        {
            "denominator_designs": len(ID_DESIGNS),
            "recoverable_designs": recov_designs,
            "D4_max_crlb_rel_sd": d4["max_crlb_relative_sd"],
            "D4_max_recovery_error": (
                d4["synthetic_recovery"]["max_relative_error"]
                if d4["synthetic_recovery"]
                else None
            ),
        },
        "At least 1 of 4 designs recovers all 5 parameters <= 25% error and <= 25% CRLB SD",
        "Adding microelectrode + ATP bioenergetics breaks R_t / pump_alpha scale degeneracy",
    )

    # ---------------- Study 2: P3_rivals (Rival C1 vs Rival C2 WNK/SPAK) ----------------
    c2_cal = _calibrate_rival_c2_fmax(baseline, target_cl_free_pct=137.0)
    f_max_c2 = float(c2_cal["selected_f_max"])

    normal_spec = InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    untouched_specs: tuple[tuple[str, InterventionSpec, float], ...] = (
        (
            "I1_cl_free_plus_dids",
            InterventionSpec(
                id="I1_cl_free_plus_dids",
                label="Cl--free ATS + 200 uM DIDS",
                short_label="Cl0+DIDS",
                apical_bath="cl_free",
                d_cl_scale=0.0,
            ),
            1800.0,
        ),
        (
            "I2_cl_free_plus_furosemide",
            InterventionSpec(
                id="I2_cl_free_plus_furosemide",
                label="Cl--free ATS + 20 uM furosemide",
                short_label="Cl0+Furo",
                apical_bath="cl_free",
                nkcc_scale=0.0,
            ),
            1800.0,
        ),
        (
            "I3_cl_free_acute_1m",
            InterventionSpec(
                id="I3_cl_free_acute_1m",
                label="Cl--free ATS acute (60 s pre-incubation)",
                short_label="Cl0 1m",
                apical_bath="cl_free",
            ),
            60.0,
        ),
        (
            "I6_aminophylline_plus_furosemide",
            InterventionSpec(
                id="I6_aminophylline_plus_furosemide",
                label="Aminophylline 3x + 20 uM furosemide",
                short_label="Amin+Furo",
                d_cl_scale=3.0,
                nkcc_scale=0.0,
            ),
            1800.0,
        ),
    )

    # Build full 30x30 H2b configs for both Rival C1 (f_max=1) and Rival C2 (f_max=f_max_c2).
    cases: dict[str, RunConfig] = {}
    st_norm = equilibrate_intact_column(
        baseline, normal_spec, preincubate_s=0.0, electrodiffusive=True
    )
    cases["normal"] = build_cornea_config(
        "p3-normal", baseline, st_norm, normal_spec, electrodiffusive=True
    )
    for rival, fm in (("C1", 1.0), ("C2", f_max_c2)):
        for sp in PRIMARY_INTERVENTIONS:
            st = equilibrate_intact_column(
                baseline, sp, preincubate_s=1800.0, electrodiffusive=True, wnk_fmax=fm
            )
            cases[f"{rival}:{sp.id}"] = build_cornea_config(
                f"p3-{rival}-{sp.id}",
                baseline,
                st,
                sp,
                electrodiffusive=True,
                wnk_fmax=fm,
            )
        for tag, sp, pre_s in untouched_specs:
            st = equilibrate_intact_column(
                baseline, sp, preincubate_s=pre_s, electrodiffusive=True, wnk_fmax=fm
            )
            cases[f"{rival}:{tag}"] = build_cornea_config(
                f"p3-{rival}-{tag}",
                baseline,
                st,
                sp,
                electrodiffusive=True,
                wnk_fmax=fm,
            )

    # Freeze & persist all SHA-256 hashes BEFORE running full 30x30 rival simulations!
    rec.data["baseline_calibration"] = asdict(baseline)
    rec.data["c2_calibration"] = c2_cal
    rec.data["frozen_config_sha256"] = {
        k: hashlib.sha256(cfg.model_dump_json().encode("utf-8")).hexdigest()
        for k, cfg in cases.items()
    }
    rec.save()

    payload = [(k, cfg.model_dump_json()) for k, cfg in cases.items()]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    full_res: dict[str, dict[str, Any]] = {}
    with ProcessPoolExecutor(min(workers, len(payload))) as pool:
        for k, r in pool.map(_run_full_case_worker, payload):
            full_res[k] = r

    base_j = full_res["normal"]["wound_current_uA_cm2"]
    base_atp = full_res["normal"]["energy_budget"]["sheet_atp_power_uW_cm2"]

    def _pct(key: str) -> float:
        return (full_res[key]["wound_current_uA_cm2"] / base_j - 1.0) * 100.0

    # Check C2 side effects across the 6 original H2 interventions.
    h2_comparison = {}
    for sp in PRIMARY_INTERVENTIONS:
        h2_comparison[sp.id] = {
            "C1_pct": round(_pct(f"C1:{sp.id}"), 2),
            "C2_pct": round(_pct(f"C2:{sp.id}"), 2),
            "measured_pct": sp.measured_pct,
        }

    # Build the 6 candidate discriminating experiments (I1..I6) and rank with planner.py!
    c1_cl30 = _pct("C1:H2_cl_free")
    c2_cl30 = _pct("C2:H2_cl_free")
    c1_cl1m = _pct("C1:I3_cl_free_acute_1m")
    c2_cl1m = _pct("C2:I3_cl_free_acute_1m")
    c1_atp_pct = (
        full_res["C1:H2_cl_free"]["energy_budget"]["sheet_atp_power_uW_cm2"] / base_atp - 1.0
    ) * 100.0
    c2_atp_pct = (
        full_res["C2:H2_cl_free"]["energy_budget"]["sheet_atp_power_uW_cm2"] / base_atp - 1.0
    ) * 100.0
    c1_cli = full_res["C1:H2_cl_free"]["conc_final_mM"]["cl"]
    c2_cli = full_res["C2:H2_cl_free"]["conc_final_mM"]["cl"]

    candidates = [
        CandidateExperiment(
            id="I1_cl_free_plus_dids",
            label="Cl--free ATS + 200 uM DIDS (vibrating probe %)",
            predictions=(_pct("C1:I1_cl_free_plus_dids"), _pct("C2:I1_cl_free_plus_dids")),
            sigma=8.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.85,
            unit="%",
            source="Vibrating probe (Reid 2005 / Vieira 2011 protocol)",
        ),
        CandidateExperiment(
            id="I2_cl_free_plus_furosemide",
            label="Cl--free ATS + 20 uM furosemide (vibrating probe %)",
            predictions=(
                _pct("C1:I2_cl_free_plus_furosemide"),
                _pct("C2:I2_cl_free_plus_furosemide"),
            ),
            sigma=8.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.85,
            unit="%",
            source="Vibrating probe (Reid 2005 protocol)",
        ),
        CandidateExperiment(
            id="I3_cl_free_30m_minus_1m",
            label="Cl--free slow ramp: 30-min minus 1-min delta (%)",
            predictions=(c1_cl30 - c1_cl1m, c2_cl30 - c2_cl1m),
            sigma=8.0,
            setup_cost_hr=0.25,
            run_cost_hr=0.6,
            qc_survival_rate=0.85,
            unit="% pts",
            source="Time-course vibrating probe on single cornea",
        ),
        CandidateExperiment(
            id="I4_cl_free_atp_power",
            label="Cl--free intact sheet ATP / O2 consumption change (%)",
            predictions=(c1_atp_pct, c2_atp_pct),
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
            predictions=(c1_cli, c2_cli),
            sigma=2.0,
            setup_cost_hr=1.0,
            run_cost_hr=0.5,
            qc_survival_rate=0.65,
            unit="mM",
            source="Ion-selective microelectrode (Klyce / Bonanno)",
        ),
        CandidateExperiment(
            id="I6_aminophylline_plus_furosemide",
            label="Aminophylline 10 mM + 20 uM furosemide (vibrating probe %)",
            predictions=(
                _pct("C1:I6_aminophylline_plus_furosemide"),
                _pct("C2:I6_aminophylline_plus_furosemide"),
            ),
            sigma=8.0,
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.85,
            unit="%",
            source="Vibrating probe combination assay",
        ),
    ]
    ranked = rank_discriminating_experiments(candidates, weights=(0.5, 0.5))
    top_exp = ranked[0]
    rec.check(
        "P3_rivals_discriminate",
        top_exp["info_bits"] >= 0.50,
        {
            "recommended_experiment": top_exp["id"],
            "info_bits": top_exp["info_bits"],
            "bits_per_effective_hr": top_exp["bits_per_effective_hr"],
            "n_per_arm_80pct": top_exp["n_per_arm_80pct"],
            "c2_reaches_137pct_within_10x": c2_cal["reaches_target_within_10x"],
            "c2_cl_free_full_30x30_pct": h2_comparison["H2_cl_free"]["C2_pct"],
        },
        "Top discriminating experiment achieves >= 0.50 bits (out of 1.00 bit max)",
        "Ranks 6 untouched interventions separating fixed-conductance C1 vs WNK/SPAK C2",
    )

    rec.report(
        "identifiability",
        {
            "param_names": list(PARAM_NAMES),
            "true_observables": {k: round(v, 4) for k, v in y_true.items()},
            "obs_sigmas": obs_sigmas,
            "designs": design_results,
        },
        "Fisher Information Matrix & synthetic noisy recovery across all 4 corneal designs",
    )
    rec.report(
        "rivals_c1_vs_c2",
        {
            "c2_calibration": c2_cal,
            "h2_side_effects": h2_comparison,
            "ranked_discriminators": ranked,
        },
        "Rival C1 (fixed conductance) vs Rival C2 (low-[Cl-]i WNK/SPAK) discrimination ledger",
    )
    return rec.save()


def run_phase3_metrology_study(runs_dir: Path = DEFAULT_RUNS) -> Path:
    """Execute preregistered Study 3 (P3_metrology): sensor & sequential deadline planner."""
    rec = Record("phase3-metrology", runs_dir)
    rec.data["note"] = (
        "Phase 3 metrology study comparing FLIM voltage dyes (Lazzari-Dean 2019), patch clamp, "
        "vibrating probe, and ATP respirometry on degenerate 30 mV corneas plus the 4-model "
        "-60 mV sequential deadline benchmark."
    )

    # 1. Three degenerate 30 mV intact corneas (R_t = 1000, 2000, 4000 ohm*cm^2).
    normal_spec = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    fast = TimeSpec(init_dt_s=0.01, init_s=0.15, dt_s=0.01, sim_s=0.6, sample_s=0.3)
    cornea_models = []
    for rt in (1000.0, 2000.0, 4000.0):
        bl = calibrate_intact_baseline(rt_ohm_cm2=rt)
        st = equilibrate_intact_column(bl, normal_spec, preincubate_s=0.0, electrodiffusive=True)
        cfg = build_cornea_config(
            f"met-rt{int(rt)}",
            bl,
            st,
            normal_spec,
            cols=ID_COLS,
            rows=ID_ROWS,
            wound_radius_um=ID_WOUND_R,
            time_spec=fast,
            electrodiffusive=True,
        )
        m = Epithelium(cfg, build_tissue(cfg))
        frames, _ = m.run()
        meas = measure_cornea_observables(m, frames)
        eb = m.energy_budget()
        cornea_models.append(
            {
                "rt_ohm_cm2": rt,
                "intact_tep_mV": round(meas["intact_tep_mV"], 3),
                "v_ap_mV": round(meas["intact_vmem_apical_mV"], 3),
                "wound_current_uA_cm2": round(meas["wound_current_uA_cm2"], 2),
                "sheet_atp_uW_cm2": round(eb.sheet_atp_power_uW_cm2, 3),
            }
        )

    sensor_candidates = [
        CandidateExperiment(
            id="intact_tep_electrode",
            label="Intact TEP alone (1.0 mV SD)",
            predictions=tuple(m["intact_tep_mV"] for m in cornea_models),
            sigma=1.0,
            setup_cost_hr=0.25,
            run_cost_hr=0.1,
            qc_survival_rate=0.95,
            unit="mV",
            source="Intact corneal TEP (degenerate at 30 mV)",
        ),
        CandidateExperiment(
            id="flim_between_cell_19mv",
            label="FLIM VoltageFluor single-trial absolute V_ap (19.0 mV RMSD)",
            predictions=tuple(m["v_ap_mV"] for m in cornea_models),
            sigma=19.0,
            setup_cost_hr=0.2,
            run_cost_hr=0.1,
            qc_survival_rate=0.90,
            unit="mV",
            source="Lazzari-Dean 2019 (eLife 44522): between-cell RMSD 19 mV",
        ),
        CandidateExperiment(
            id="flim_within_cell_3p5mv",
            label="FLIM VoltageFluor calibrated V_ap (3.5 mV RMSD)",
            predictions=tuple(m["v_ap_mV"] for m in cornea_models),
            sigma=3.5,
            setup_cost_hr=0.5,
            run_cost_hr=0.2,
            qc_survival_rate=0.85,
            unit="mV",
            source="Lazzari-Dean 2019 (eLife 44522): within-cell RMSD 3.5 mV",
        ),
        CandidateExperiment(
            id="patch_clamp_0p5mv",
            label="Whole-cell patch clamp V_ap (0.5 mV SD)",
            predictions=tuple(m["v_ap_mV"] for m in cornea_models),
            sigma=0.5,
            setup_cost_hr=0.5,
            run_cost_hr=0.25,
            qc_survival_rate=0.65,
            unit="mV",
            source="Landry 2023 (23/32 cell recovery)",
        ),
        CandidateExperiment(
            id="sheet_atp_respirometry",
            label="Sheet ATP / O2 metabolic power (5% SD)",
            predictions=tuple(m["sheet_atp_uW_cm2"] for m in cornea_models),
            sigma=0.05 * cornea_models[1]["sheet_atp_uW_cm2"],
            setup_cost_hr=0.5,
            run_cost_hr=0.5,
            qc_survival_rate=0.90,
            unit="uW/cm2",
            source="episolver.energetics (2.25x spread across 30 mV family)",
        ),
        CandidateExperiment(
            id="vibrating_probe_abs_wound",
            label="Vibrating-probe calibrated wound current (10% SD)",
            predictions=tuple(m["wound_current_uA_cm2"] for m in cornea_models),
            sigma=0.10 * cornea_models[1]["wound_current_uA_cm2"],
            setup_cost_hr=0.5,
            run_cost_hr=0.25,
            qc_survival_rate=0.85,
            unit="uA/cm2",
            source="Reid 2005 calibrated vibrating probe",
        ),
    ]
    sensor_ranking = rank_discriminating_experiments(sensor_candidates, weights=(1, 1, 1))

    # 2. Classic 4-model -60 mV passive membrane sequential deadline benchmark (2 bits max).
    # C = 20 pF, g_K/g_Na pairs (0.4/0.1, 0.8/0.2, 1.6/0.4, 3.2/0.8 nS), 2 pA step!
    c_pf = 20.0
    g_totals_ns = (0.5, 1.0, 2.0, 4.0)
    times_ms = (0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0)
    preds_by_t = {
        t: tuple(
            -60.0 + (2.0 / g) * (1.0 - float(np.exp(-t / (c_pf / g)))) for g in g_totals_ns
        )
        for t in times_ms
    }
    seq_bench = sequential_deadline_benchmark(preds_by_t, half_width=0.10, setup_ms=5.0)
    info_at_rest = interval_mutual_information_bits(preds_by_t[0.0], (1, 1, 1, 1), 0.10)
    info_at_20ms = interval_mutual_information_bits(preds_by_t[20.0], (1, 1, 1, 1), 0.10)

    by_sensor = {r["id"]: r for r in sensor_ranking}
    rec.check(
        "P3_metrology_degeneracy",
        by_sensor["intact_tep_electrode"]["info_bits"] < 0.05
        and by_sensor["sheet_atp_respirometry"]["info_bits"] > 1.30
        and by_sensor["flim_between_cell_19mv"]["info_bits"] < 0.10,
        {
            "max_bits_3models": round(float(np.log2(3.0)), 4),
            "intact_tep_bits": by_sensor["intact_tep_electrode"]["info_bits"],
            "flim_19mv_bits": by_sensor["flim_between_cell_19mv"]["info_bits"],
            "patch_clamp_bits": by_sensor["patch_clamp_0p5mv"]["info_bits"],
            "atp_respirometry_bits": by_sensor["sheet_atp_respirometry"]["info_bits"],
        },
        "TEP & 19 mV FLIM < 0.10 bits on 30 mV degenerate corneas; ATP respirometry > 1.30 bits",
        "Proves bioenergetic readout breaks resting-voltage degeneracy where 19 mV FLIM fails",
    )
    rec.check(
        "P3_metrology_deadline",
        abs(info_at_rest) < 1e-9
        and abs(info_at_20ms - 2.0) < 1e-9
        and abs(seq_bench["optimal_adaptive_mean_cost_ms"] - 23.58) < 0.15,
        {
            "info_at_rest_bits": round(info_at_rest, 6),
            "info_at_20ms_bits": round(info_at_20ms, 6),
            **seq_bench,
        },
        "0 bits at rest, 2.0 bits at 20 ms, optimal adaptive mean ~23.58 ms vs 25 ms fixed",
        "Reproduces exact sequential deadline benchmark from biological-compiler-export",
    )

    rec.report(
        "degenerate_cornea_models",
        cornea_models,
        "Three intact-30 mV corneal baselines spanning R_t = 1000..4000 ohm*cm^2",
    )
    rec.report(
        "sensor_ranking",
        sensor_ranking,
        "Exact mutual information (bits) and effective bits/hr across 6 sensors",
    )
    rec.report(
        "sequential_deadline",
        seq_bench,
        "Fixed-deadline vs. optimal adaptive policy on 4 degenerate -60 mV membranes",
    )
    return rec.save()


def run_phase3_cornea_d5_followup(runs_dir: Path = DEFAULT_RUNS) -> Path:
    """Preregistered follow-up D5: add [Na+]i (1.0 mM SD) to break pump homeostasis."""
    rec = Record("phase3-cornea-d5", runs_dir)
    rec.data["note"] = (
        "Follow-up design D5_full_plus_na_i preregistered in docs/cornea.md after D1-D4 showed "
        "pump_alpha unidentifiable (86.1% SD) due to steady-state Na/K-ATPase homeostasis. "
        "Original runs/phase3-cornea/result.json unchanged. Machine-checked, not human-confirmed."
    )
    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    theta_true = np.log(
        np.array(
            [
                baseline.rt_ohm_cm2,
                baseline.d_na_ap,
                baseline.d_cl_ap,
                baseline.nkcc_alpha,
                baseline.pump_alpha,
            ],
            dtype=float,
        )
    )
    y_true = _eval_cornea_id_observables(theta_true, baseline)
    obs_sigmas = dict(CORNEA_OBS_SIGMAS)
    obs_sigmas["sheet_atp_uW_cm2"] = round(0.05 * y_true["sheet_atp_uW_cm2"], 4)
    obs_sigmas["intact_na_i_mM"] = 1.0
    d5_keys = (*ID_DESIGNS["D4_full_plus_bioenergetics"], "intact_na_i_mM")

    eval_cache: dict[tuple[float, ...], dict[str, float]] = {}

    def _cached(th: np.ndarray) -> dict[str, float]:
        key = tuple(round(float(x), 10) for x in th)
        if key not in eval_cache:
            eval_cache[key] = _eval_cornea_id_observables(th, baseline)
        return eval_cache[key]

    d5 = analyze_identifiability(
        PARAM_NAMES,
        theta_true,
        _cached,
        d5_keys,
        obs_sigmas,
        fd_step=0.02,
        run_recovery=True,
        perturb_frac=0.30,
        seed=20261208,
    )
    max_crlb = d5["max_crlb_relative_sd"]
    max_err = d5["synthetic_recovery"]["max_relative_error"] if d5["synthetic_recovery"] else None
    passed = (
        max_crlb is not None
        and max_crlb <= 0.25
        and max_err is not None
        and max_err <= 0.25
    )
    rec.check(
        "P3_id_d5_recoverable",
        passed,
        {
            "denominator_designs_total": 5,
            "max_crlb_relative_sd": max_crlb,
            "pump_alpha_crlb_sd": d5["crlb_relative_sd"]["pump_alpha"],
            "max_recovery_error": max_err,
            "recovery_errors": (
                d5["synthetic_recovery"]["relative_errors"] if d5["synthetic_recovery"] else None
            ),
        },
        "All 5 params <= 25% CRLB relative SD and <= 25% noisy recovery error from +-30% guess",
        "Adding intracellular [Na+]i breaks pump_alpha <-> [Na+]i steady-state homeostasis",
    )
    rec.report("design_d5", d5, "Full FIM and synthetic noisy recovery for D5_full_plus_na_i")
    return rec.save()
