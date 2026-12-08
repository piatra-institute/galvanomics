"""Track 1A-1B: Bioelectric pattern memory (Kir2.1 + Nav1.3) & closed-loop CaV1.2 study.

Pre-registered checks MEM1-MEM4 and CL1-CL2 are fixed in docs/memory-rehearsal.md before
execution. All outputs are explicitly labelled in-silico rehearsals / design tests.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from episolver.audit import Record
from episolver.channels import steady_open_fraction
from episolver.export import export_bundle
from episolver.geometry import build_tissue
from episolver.params import (
    Baths,
    ChannelSpec,
    Domain,
    Footprint,
    GapJunctions,
    Ion,
    RunConfig,
    TightJunctions,
)
from episolver.phenotype import (
    SaltationParams,
    SheetBioelectricField,
    compare_reversal_vs_null,
    extract_sheet_field,
    null_comparator_params,
    reversal_summary,
    simulate_closed_loop_cohort,
)
from episolver.sender import (
    SenderSample,
    SenderSpec,
    SyntheticSender,
    sheet_boundary_metrics,
    x_binned_profile,
)
from episolver.solver import Epithelium, Frame
from tissuebundle.validate import validate_bundle

from biocompiler.studies import DEFAULT_RUNS

DEFAULT_MEMORY_BUNDLE = (
    Path(__file__).resolve().parents[3]
    / "epithelium-solver"
    / "data"
    / "work"
    / "memory-boundary"
    / "memory-boundary.tbundle"
)


def build_memory_sheet_config(
    name: str,
    *,
    cols: int = 12,
    rows: int = 6,
    initial_vmem_mv: float = -75.0,
    use_bistable: bool = True,
) -> RunConfig:
    """Build the 12x6 3D hexagonal sheet using verbatim BETSE Kir2p1 + Nav1p3 vs passive KLeak."""
    ions = (
        Ion(name="na", z=1, d_free=1.33e-9, cell=12.0, bath_apical=145.0, bath_basal=145.0),
        Ion(name="k", z=1, d_free=1.96e-9, cell=139.0, bath_apical=5.0, bath_basal=5.0),
        Ion(name="cl", z=-1, d_free=2.03e-9, cell=12.0, bath_apical=130.0, bath_basal=130.0),
        Ion(name="m", z=-1, d_free=1.0e-9, cell=24.0, bath_apical=10.0, bath_basal=10.0),
        Ion(name="p", z=-1, d_free=0.0, cell=115.0, bath_apical=10.0, bath_basal=10.0),
    )
    base_d = {"na": 0.4e-18, "k": 0.2e-18, "cl": 0.2e-18, "m": 0.05e-18, "p": 0.0}
    if use_bistable:
        ap_chans = (
            ChannelSpec(type="Kir2p1", max_d=1.5e-16),
            ChannelSpec(type="Nav1p3", max_d=3.0e-15),
            ChannelSpec(type="NaLeak", max_d=1.5e-17),
        )
        bl_chans = (
            ChannelSpec(type="Kir2p1", max_d=1.5e-16),
            ChannelSpec(type="Nav1p3", max_d=3.0e-15),
        )
    else:
        ap_chans = (
            ChannelSpec(type="KLeak", max_d=3.5e-17),
            ChannelSpec(type="NaLeak", max_d=1.5e-17),
        )
        bl_chans = (ChannelSpec(type="KLeak", max_d=3.5e-17),)
    return RunConfig(
        name=name,
        description=(
            "In-silico bioelectric pattern memory rehearsal (12x6 hex, Kir2p1+Nav1p3+GJ vs "
            "matched passive KLeak control)."
        ),
        footprint=Footprint(kind="hex", cols=cols, rows=rows, radius_um=12.0),
        height_um=15.0,
        ions=ions,
        apical=Domain(base_d=base_d, pump_alpha=3.0e-8, channels=ap_chans),
        basolateral=Domain(base_d=base_d, pump_alpha=3.0e-8, channels=bl_chans),
        gap_junctions=GapJunctions(
            enabled=True, surface=5.0e-10, voltage_gated=True, threshold_mv=15.0, minimum=0.1
        ),
        tight_junctions=TightJunctions(resistance_ohm_cm2=500.0),
        baths=Baths(
            apical_thickness_um=50.0,
            basal_thickness_um=10.0,
            spacing_um=10.0,
            margin_um=30.0,
        ),
        initial_vmem_mv=initial_vmem_mv,
    )


def _run_arm_with_schedule(
    cfg: RunConfig,
    spec: SenderSpec,
    *,
    init_s: float = 0.5,
    sim_s: float = 5.0,
    dt_s: float = 5.0e-3,
    sample_s: float = 0.25,
) -> tuple[
    Epithelium,
    list[Frame],
    list[SenderSample],
    list[tuple[float, SheetBioelectricField]],
]:
    m = Epithelium(cfg, build_tissue(cfg))
    sender = SyntheticSender(spec, m.tissue.centres_um)
    m.set_channel_scale(spec.target_domain, spec.target_channel, spec.base_scale)
    for _ in range(int(round(init_s / dt_s))):
        m.step(dt_s)
    m.time_s = 0.0
    frames = [m.snapshot()]
    samples = [sender.sample(m, 0.0)]
    fields: list[tuple[float, SheetBioelectricField]] = [(0.0, extract_sheet_field(m))]

    steps = int(round(sim_s / dt_s))
    every = max(int(round(sample_s / dt_s)), 1)
    for s in range(1, steps + 1):
        sender.apply(m, m.time_s)
        m.step(dt_s)
        if s % every == 0 or s == steps:
            frames.append(m.snapshot())
            samples.append(sender.sample(m, m.time_s))
            fields.append((float(m.time_s), extract_sheet_field(m)))
    return m, frames, samples, fields


def run_bioelectric_memory_study(
    runs_dir: Path = DEFAULT_RUNS,
    bundle_out: Path | None = DEFAULT_MEMORY_BUNDLE,
    *,
    cols: int = 12,
    rows: int = 6,
    n_tracks: int = 40,
) -> Path:
    """Execute preregistered Track 1A-1B checks (MEM1-MEM4, CL1-CL2) and export .tbundle."""
    rec = Record("bioelectric-memory", runs_dir)
    rec.data["status_label"] = "IN-SILICO REHEARSAL / DESIGN TEST (NOT EXPERIMENTAL PROOF)"
    rec.data["note"] = (
        "Track 1A-1B Kir2p1+Nav1p3 bioelectric pattern memory, Adamala thermodynamic ATP "
        "maintenance cost, and closed-loop CaV1p2_WT/TS saltatory migration study. "
        "Pre-registered in docs/memory-rehearsal.md before running."
    )

    # 1. Freeze all configurations BEFORE running any simulation.
    cfg_single_hyp = build_memory_sheet_config(
        "mem-single-hyp", cols=2, rows=2, initial_vmem_mv=-75.0, use_bistable=True
    )
    cfg_single_dep = build_memory_sheet_config(
        "mem-single-dep", cols=2, rows=2, initial_vmem_mv=-10.0, use_bistable=True
    )
    cfg_mem_fwd = build_memory_sheet_config(
        "memory-boundary-forward", cols=cols, rows=rows, initial_vmem_mv=-75.0, use_bistable=True
    )
    cfg_mem_mir = build_memory_sheet_config(
        "memory-boundary-mirrored", cols=cols, rows=rows, initial_vmem_mv=-75.0, use_bistable=True
    )
    cfg_mem_uni = build_memory_sheet_config(
        "memory-boundary-uniform", cols=cols, rows=rows, initial_vmem_mv=-75.0, use_bistable=True
    )
    cfg_mem_erase = build_memory_sheet_config(
        "memory-boundary-erase", cols=cols, rows=rows, initial_vmem_mv=-75.0, use_bistable=True
    )
    cfg_pas_fwd = build_memory_sheet_config(
        "passive-release-forward", cols=cols, rows=rows, initial_vmem_mv=-75.0, use_bistable=False
    )
    cfg_pas_mir = build_memory_sheet_config(
        "passive-release-mirrored", cols=cols, rows=rows, initial_vmem_mv=-75.0, use_bistable=False
    )

    all_cfgs = {
        "single_hyp": cfg_single_hyp,
        "single_dep": cfg_single_dep,
        "mem_forward": cfg_mem_fwd,
        "mem_mirrored": cfg_mem_mir,
        "mem_uniform": cfg_mem_uni,
        "mem_erase": cfg_mem_erase,
        "passive_forward": cfg_pas_fwd,
        "passive_mirrored": cfg_pas_mir,
    }
    hashes = {
        k: hashlib.sha256(c.model_dump_json().encode("utf-8")).hexdigest()
        for k, c in all_cfgs.items()
    }
    rec.data["frozen_config_sha256"] = hashes
    rec.save()

    # 2. Single-cell bistability (MEM1).
    m_hyp = Epithelium(cfg_single_hyp, build_tissue(cfg_single_hyp))
    m_dep = Epithelium(cfg_single_dep, build_tissue(cfg_single_dep))
    for m in (m_hyp, m_dep):
        m.set_channel_scale("apical", "NaLeak", 0.0)
    for _ in range(400):
        m_hyp.step(5e-3)
        m_dep.step(5e-3)
    v_hyp_mv = float(np.mean(m_hyp.vmem("apical") * 1e3))
    v_dep_mv = float(np.mean(m_dep.vmem("apical") * 1e3))
    eb_hyp = m_hyp.energy_budget()
    eb_dep = m_dep.energy_budget()

    # 3. 3D sheets: transient sender pulse (cue_off_s = 1.0 s), held through t = 5.0 s!
    spec_fwd = SenderSpec(
        mode="forward", base_scale=0.0, max_fold=4.0, cue_off_s=1.0, transition_width_um=10.0
    )
    spec_mir = SenderSpec(
        mode="mirrored", base_scale=0.0, max_fold=4.0, cue_off_s=1.0, transition_width_um=10.0
    )
    spec_uni = SenderSpec(
        mode="off", base_scale=0.0, max_fold=0.0, cue_off_s=1.0, transition_width_um=10.0
    )
    spec_erase = SenderSpec(
        mode="forward",
        base_scale=0.0,
        max_fold=4.0,
        cue_off_s=1.0,
        erase_window_s=(2.25, 3.25),
        erase_scale=0.0,
        erase_channel="Nav1p3",
        transition_width_um=10.0,
    )

    m_mf, fr_mf, tr_mf, sch_mf = _run_arm_with_schedule(cfg_mem_fwd, spec_fwd, sim_s=5.0)
    m_mm, _, tr_mm, sch_mm = _run_arm_with_schedule(cfg_mem_mir, spec_mir, sim_s=5.0)
    m_mu, _, _, sch_mu = _run_arm_with_schedule(cfg_mem_uni, spec_uni, sim_s=5.0)
    m_me, _, tr_me, _ = _run_arm_with_schedule(cfg_mem_erase, spec_erase, sim_s=5.0)
    m_pf, _, tr_pf, sch_pf = _run_arm_with_schedule(cfg_pas_fwd, spec_fwd, sim_s=5.0)
    m_pm, _, _, sch_pm = _run_arm_with_schedule(cfg_pas_mir, spec_mir, sim_s=5.0)

    # Export persistent memory 3D bundle (final frame is t = 5.0 s, 4.0 s AFTER sender shut off!).
    bundle_errors: list[str] = []
    exported_bundle: str | None = None
    if bundle_out is not None:
        out_p = Path(bundle_out)
        export_bundle(
            m_mf,
            fr_mf,
            out_p,
            config_path=None,
            config_sha256=hashes["mem_forward"],
            overwrite=True,
        )
        bundle_errors = validate_bundle(out_p)
        exported_bundle = str(out_p)

    all_models = (m_hyp, m_dep, m_mf, m_mm, m_mu, m_me, m_pf, m_pm)
    max_kcl = max(m.diag.max_kcl_residual for m in all_models)
    max_charge = max(m.diag.max_charge_error for m in all_models)

    # ---------------- MEM1: Single-cell bistability & conservation ----------------
    rec.check(
        "MEM1_bistability_conservation",
        (v_dep_mv - v_hyp_mv) >= 25.0
        and v_hyp_mv <= -60.0
        and v_dep_mv >= -30.0
        and max_kcl <= 1e-9
        and max_charge <= 1e-6
        and len(bundle_errors) == 0,
        {
            "v_hyp_mV": round(v_hyp_mv, 3),
            "v_dep_mV": round(v_dep_mv, 3),
            "bistable_span_mV": round(v_dep_mv - v_hyp_mv, 3),
            "max_kcl_residual": max_kcl,
            "max_charge_error": max_charge,
            "bundle_validation_errors": bundle_errors,
        },
        "V_dep - V_hyp >= 25 mV, V_hyp <= -60 mV, V_dep >= -30 mV, KCL <= 1e-9, charge <= 1e-6",
        "Verifies verbatim BETSE Kir2p1 + Nav1p3 GHK bistability & exact 3D conservation",
    )

    # ---------------- MEM2: Establish -> release -> persist vs passive collapse ----------------
    driven_kir_step = max(s.step_mv for s in tr_mf if s.time_s <= 1.05)
    final_kir_step = tr_mf[-1].step_mv
    final_pas_step = tr_pf[-1].step_mv
    final_gj_open = float(np.min(m_mf.gj_open))
    rec.check(
        "MEM2_establish_and_persist",
        driven_kir_step >= 20.0 and final_kir_step >= 15.0 and abs(final_pas_step) < 2.0,
        {
            "driven_kir21_step_mV": round(driven_kir_step, 3),
            "post_release_kir21_step_5s_mV": round(final_kir_step, 3),
            "post_release_passive_step_5s_mV": round(final_pas_step, 3),
            "min_interface_gj_open": round(final_gj_open, 4),
        },
        "Driven Kir2p1 >= 20 mV; post-release Kir2p1 (t=5s) >= 15 mV; passive |step| < 2 mV",
        "Demonstrates persistent 3D bioelectric pattern memory 4s after cue switch-off",
    )

    # ---------------- MEM3: Reprogrammability / erasure ----------------
    erased_step = tr_me[-1].step_mv
    mirrored_persist_step = tr_mm[-1].step_mv
    rec.check(
        "MEM3_reset_erase",
        abs(erased_step) < 3.0 and mirrored_persist_step <= -15.0,
        {
            "erased_final_step_mV": round(erased_step, 3),
            "mirrored_persist_step_5s_mV": round(mirrored_persist_step, 3),
        },
        "Transient Nav1p3 block erases boundary (|step| < 3 mV); mirrored persists <= -15 mV",
        "Confirms bioelectric memory is erasable and symmetrically rewritable",
    )

    # ---------------- MEM4: Thermodynamic ATP cost of memory ----------------
    eb_mem = m_mf.energy_budget()
    eb_uni = m_mu.energy_budget()
    eb_pas = m_pf.energy_budget()
    all_diss_nonneg = all(
        eb.total_dissipation_w >= 0.0 and eb.membrane_passive_dissipation_w >= 0.0
        for eb in (eb_hyp, eb_dep, eb_mem, eb_uni, eb_pas)
    )
    rec.check(
        "MEM4_thermodynamic_memory_cost",
        eb_mem.sheet_atp_power_uW_cm2 > eb_uni.sheet_atp_power_uW_cm2 and all_diss_nonneg,
        {
            "uniform_hyp_atp_uW_cm2": round(eb_uni.sheet_atp_power_uW_cm2, 4),
            "memory_two_domain_atp_uW_cm2": round(eb_mem.sheet_atp_power_uW_cm2, 4),
            "uniform_dep_atp_uW_cm2": round(eb_dep.sheet_atp_power_uW_cm2, 4),
            "memory_vs_rest_ratio": round(
                eb_mem.sheet_atp_power_uW_cm2 / max(eb_uni.sheet_atp_power_uW_cm2, 1e-12), 3
            ),
            "all_dissipations_nonnegative": all_diss_nonneg,
        },
        "Persistent two-domain memory ATP power > uniform hyperpolarized rest; Second Law >= 0",
        "Quantifies exact Adamala x Levin thermodynamic maintenance cost of bioelectric memory",
    )

    # ---------------- CL1: Hodgkin-Huxley CaV1p2_WT vs CaV1p2_TS ----------------
    open_wt_m20 = float(steady_open_fraction("CaV1p2_WT", -20.0))
    open_ts_m20 = float(steady_open_fraction("CaV1p2_TS", -20.0))
    dep_field = extract_sheet_field(m_dep)
    p_wt = SaltationParams(cav12_channel_name="CaV1p2_WT", vmem_bias_gain=0.0)
    p_ts = SaltationParams(cav12_channel_name="CaV1p2_TS", vmem_bias_gain=0.0)
    coh_wt = simulate_closed_loop_cohort(((0.0, dep_field),), p_wt, n_cells=50, seed=20261230)
    coh_ts = simulate_closed_loop_cohort(((0.0, dep_field),), p_ts, n_cells=50, seed=20261230)
    rec.check(
        "CL1_cav12_gating_and_ts",
        open_ts_m20 >= 2.0 * open_wt_m20
        and coh_ts.mean_jump_length_um < coh_wt.mean_jump_length_um,
        {
            "open_wt_minus20mV": round(open_wt_m20, 5),
            "open_ts_minus20mV": round(open_ts_m20, 5),
            "ts_over_wt_ratio": round(open_ts_m20 / max(open_wt_m20, 1e-12), 2),
            "jump_len_wt_um": round(coh_wt.mean_jump_length_um, 2),
            "jump_len_ts_um": round(coh_ts.mean_jump_length_um, 2),
        },
        "CaV1p2_TS open(-20 mV) >= 2x WT AND jump_len_TS < jump_len_WT",
        "Replaces hard-coded voltage shift with Hodgkin-Huxley CaV1p2 G406R channel gating",
    )

    # ---------------- CL2: Closed-loop migration reads persistent memory vs passive collapse ----
    p_cl = SaltationParams(cav12_channel_name="CaV1p2_WT", vmem_bias_gain=0.15)
    p_null = null_comparator_params(p_cl)

    cm_fwd = simulate_closed_loop_cohort(sch_mf, p_cl, n_cells=n_tracks, seed=20261240)
    cm_mir = simulate_closed_loop_cohort(sch_mm, p_cl, n_cells=n_tracks, seed=20261241)
    cm_uni = simulate_closed_loop_cohort(sch_mu, p_cl, n_cells=n_tracks, seed=20261242)

    nm_fwd = simulate_closed_loop_cohort(sch_mf, p_null, n_cells=n_tracks, seed=20261240)
    nm_mir = simulate_closed_loop_cohort(sch_mm, p_null, n_cells=n_tracks, seed=20261241)
    nm_uni = simulate_closed_loop_cohort(sch_mu, p_null, n_cells=n_tracks, seed=20261242)

    cp_fwd = simulate_closed_loop_cohort(sch_pf, p_cl, n_cells=n_tracks, seed=20261240)
    cp_mir = simulate_closed_loop_cohort(sch_pm, p_cl, n_cells=n_tracks, seed=20261241)

    rev_mem = reversal_summary(cm_fwd, cm_mir, cm_uni)
    rev_null = reversal_summary(nm_fwd, nm_mir, nm_uni)
    rev_pas = reversal_summary(cp_fwd, cp_mir, cm_uni)
    vs_null = compare_reversal_vs_null(cm_fwd, cm_mir, nm_fwd, nm_mir)

    rec.check(
        "CL2_closed_loop_memory_vs_passive",
        rev_mem["reversal_contrast_r_um"] >= 20.0
        and abs(rev_null["reversal_contrast_r_um"]) < 5.0
        and vs_null["welch_p_vs_null"] < 0.01
        and rev_mem["reversal_contrast_r_um"] > 2.0 * abs(rev_pas["reversal_contrast_r_um"]),
        {
            "r_memory_um": round(rev_mem["reversal_contrast_r_um"], 2),
            "r_passive_release_um": round(rev_pas["reversal_contrast_r_um"], 2),
            "r_null_um": round(rev_null["reversal_contrast_r_um"], 2),
            "welch_p_vs_null": vs_null["welch_p_vs_null"],
        },
        "R_memory >= 20 um, |R_null| < 5 um, p < 0.01, R_memory > 2x |R_passive_release|",
        "Shows closed-loop migrating cohort reads persistent Kir2p1 memory long after cue shutoff",
    )

    # Structured reports for Tab 6 dashboard visualization.
    bc, p_mem_fwd = x_binned_profile(m_mf.tissue.centres_um, m_mf.vmem("apical") * 1e3, n_bins=8)
    _, p_mem_mir = x_binned_profile(m_mm.tissue.centres_um, m_mm.vmem("apical") * 1e3, n_bins=8)
    _, p_mem_er = x_binned_profile(m_me.tissue.centres_um, m_me.vmem("apical") * 1e3, n_bins=8)
    _, p_pas_rel = x_binned_profile(m_pf.tissue.centres_um, m_pf.vmem("apical") * 1e3, n_bins=8)
    rec.report(
        "memory_profiles",
        {
            "bundle_path": exported_bundle,
            "x_bin_centres_um": [round(float(x), 2) for x in bc],
            "profiles_5s_mV": {
                "kir21_forward_persist": [round(float(v), 3) for v in p_mem_fwd],
                "kir21_mirrored_persist": [round(float(v), 3) for v in p_mem_mir],
                "kir21_erased": [round(float(v), 3) for v in p_mem_er],
                "passive_collapsed": [round(float(v), 3) for v in p_pas_rel],
            },
            "metrics_final": {
                "kir21_forward": sheet_boundary_metrics(
                    m_mf.tissue.centres_um, m_mf.vmem("apical") * 1e3
                ),
                "passive_forward": sheet_boundary_metrics(
                    m_pf.tissue.centres_um, m_pf.vmem("apical") * 1e3
                ),
            },
            "traces": {
                "kir21_forward": [s.to_dict() for s in tr_mf],
                "kir21_mirrored": [s.to_dict() for s in tr_mm],
                "kir21_erased": [s.to_dict() for s in tr_me],
                "passive_release": [s.to_dict() for s in tr_pf],
            },
            "atp_budget_uW_cm2": {
                "uniform_hyp": round(eb_uni.sheet_atp_power_uW_cm2, 4),
                "memory_two_domain": round(eb_mem.sheet_atp_power_uW_cm2, 4),
                "uniform_dep": round(eb_dep.sheet_atp_power_uW_cm2, 4),
                "passive_collapsed": round(eb_pas.sheet_atp_power_uW_cm2, 4),
            },
        },
        "Kir2p1+Nav1p3 persistent memory vs passive collapse profiles, traces, and ATP cost",
    )
    rec.report(
        "closed_loop_migration",
        {
            "memory_reversal": rev_mem,
            "passive_release_reversal": rev_pas,
            "null_reversal": rev_null,
            "vs_null": vs_null,
            "cav12_wt": coh_wt.to_summary_dict(),
            "cav12_ts": coh_ts.to_summary_dict(),
        },
        "Closed-loop time-varying migration comparing Kir2p1 memory vs passive collapse",
    )
    return rec.save()
