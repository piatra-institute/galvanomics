"""Phase D / Phase 4 Adamala-Levin-Pasca in-silico assembloid rehearsal runner (AS1-AS6).

Every output produced here is explicitly labelled an **in-silico rehearsal and experimental
design test** — never experimental proof in living human assembloids (docs/strategy.md).
Pre-registered checks AS1-AS6 are fixed in docs/assembloid-rehearsal.md before execution.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from episolver.audit import Record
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
    compare_reversal_vs_null,
    extract_sheet_field,
    null_comparator_params,
    reversal_summary,
    simulate_saltatory_cohort,
)
from episolver.sender import (
    SenderSpec,
    SyntheticSender,
    run_with_sender,
    sheet_boundary_metrics,
    x_binned_profile,
)
from episolver.solver import Epithelium
from tissuebundle.validate import validate_bundle

from biocompiler.contracts import evaluate_bundle_contract, evaluate_contract
from biocompiler.ir import ClauseSpec, FeatureContract, TargetManifest
from biocompiler.metrology import (
    EXACT_SOLVER_VMEM,
    FLIM_OPTICAL_ANCHORED,
    FLIM_OPTICAL_RELATIVE,
    PATCH_CLAMP_VMEM,
    decimate_track_cadence,
)
from biocompiler.studies import DEFAULT_RUNS

DEFAULT_BUNDLE_OUT = (
    Path(__file__).resolve().parents[3]
    / "epithelium-solver"
    / "data"
    / "work"
    / "sender-boundary"
    / "sender-boundary.tbundle"
)

ASSEMBLOID_TARGET = TargetManifest(
    target_id="in_silico_human_neuroepithelial_sheet_v1",
    species="Homo sapiens (in-silico rehearsal)",
    preparation="12x6 3D hexagonal coupled sheet + finite-fuel synthetic sender",
    stage="Developmental NKCC1 -> KCC2 chloride switch rehearsal",
    supported_quantities=("transmembrane_voltage", "intracellular_cl", "saltatory_migration"),
    spatial_dimensions=3,
    resolves_individual_events=True,
    min_cadence_s=1800.0,
    energy_bounded=True,
    notes="In-silico rehearsal and experimental design test; not living tissue data.",
)

SENDER_BOUNDARY_CONTRACT = FeatureContract(
    name="sender_boundary_vmem_8site",
    quantity="transmembrane_voltage",
    unit="mV",
    frame="sheet_fixed_x_axis_left_to_right",
    n_sites=8,
    required_dimensions=1,
    requires_event_resolution=False,
    clauses=(
        ClauseSpec(
            name="left_plateau_mean",
            operation="mean",
            sites=(1, 2, 3),
            minimum=-65.0,
            maximum=-30.0,
            description="Unstimulated left flank stays hyperpolarized in [-65, -30] mV",
        ),
        ClauseSpec(
            name="right_plateau_mean",
            operation="mean",
            sites=(6, 7, 8),
            minimum=-28.0,
            maximum=5.0,
            description="Sender-driven right flank depolarizes into [-28, +5] mV",
        ),
        ClauseSpec(
            name="center_step",
            operation="difference",
            sites=(3, 6),
            minimum=12.0,
            maximum=None,
            description="Directed midline boundary step (site 6 minus site 3) >= +12 mV",
        ),
        ClauseSpec(
            name="flank_smoothness",
            operation="max_abs_difference",
            edges=((1, 2), (2, 3), (6, 7), (7, 8)),
            minimum=0.0,
            maximum=8.0,
            description="Flanks remain spatially smooth (<= 8 mV per bin)",
        ),
    ),
    description=(
        "8-site spatial V_mem boundary contract separating offset-sensitive absolute flanks "
        "from offset-invariant midline step and flank smoothness."
    ),
)


def build_rehearsal_sheet_config(
    name: str,
    *,
    cols: int = 12,
    rows: int = 6,
    nkcc_alpha: float = 6.0e-7,
    kcc2_alpha: float = 0.0,
    cl_init_mm: float = 30.0,
) -> RunConfig:
    """Build the 12x6 3D hexagonal sheet config for Phase D assembloid rehearsal."""
    ions = (
        Ion(name="na", z=1, d_free=1.33e-9, cell=12.0, bath_apical=145.0, bath_basal=145.0),
        Ion(name="k", z=1, d_free=1.96e-9, cell=139.0, bath_apical=5.0, bath_basal=5.0),
        Ion(
            name="cl",
            z=-1,
            d_free=2.03e-9,
            cell=cl_init_mm,
            bath_apical=130.0,
            bath_basal=130.0,
        ),
        Ion(
            name="m",
            z=-1,
            d_free=1.0e-9,
            cell=151.0 - cl_init_mm - 115.0,
            bath_apical=10.0,
            bath_basal=10.0,
        ),
        Ion(name="p", z=-1, d_free=0.0, cell=115.0, bath_apical=10.0, bath_basal=10.0),
    )
    base_d = {"na": 0.4e-18, "k": 4.0e-18, "cl": 1.0e-18, "m": 0.2e-18, "p": 0.0}
    apical = Domain(
        base_d=base_d,
        pump_alpha=1.0e-7,
        nkcc_alpha=nkcc_alpha,
        kcc2_alpha=kcc2_alpha,
        channels=(ChannelSpec(type="NaLeak", max_d=1.5e-18),),
    )
    basal = Domain(
        base_d=base_d,
        pump_alpha=1.0e-7,
        nkcc_alpha=nkcc_alpha,
        kcc2_alpha=kcc2_alpha,
    )
    return RunConfig(
        name=name,
        description=(
            "In-silico Phase D neuroepithelial sheet rehearsal (12x6 hex, radius 12 um, "
            "height 15 um) with finite-fuel synthetic sender and KCC2 Cl- switch."
        ),
        footprint=Footprint(kind="hex", cols=cols, rows=rows, radius_um=12.0),
        height_um=15.0,
        ions=ions,
        apical=apical,
        basolateral=basal,
        gap_junctions=GapJunctions(enabled=True, surface=1.0e-8, voltage_gated=True),
        tight_junctions=TightJunctions(resistance_ohm_cm2=500.0),
        baths=Baths(
            apical_thickness_um=50.0,
            basal_thickness_um=10.0,
            spacing_um=10.0,
            margin_um=30.0,
        ),
        initial_vmem_mv=-45.0,
    )


def _x_bin_cell_groups(centres_um: np.ndarray, n_bins: int = 8) -> list[list[int]]:
    x = centres_um[:, 0]
    edges = np.linspace(float(x.min()), float(x.max()), n_bins + 1)
    groups: list[list[int]] = []
    for idx in range(n_bins):
        if idx == n_bins - 1:
            mask = (x >= edges[idx]) & (x <= edges[idx + 1])
        else:
            mask = (x >= edges[idx]) & (x < edges[idx + 1])
        ids = np.flatnonzero(mask).tolist()
        if not ids:
            mid = 0.5 * (edges[idx] + edges[idx + 1])
            ids = [int(np.argmin(np.abs(x - mid)))]
        groups.append(ids)
    return groups


def run_assembloid_rehearsal_study(
    runs_dir: Path = DEFAULT_RUNS,
    bundle_out: Path | None = DEFAULT_BUNDLE_OUT,
    *,
    cols: int = 12,
    rows: int = 6,
    n_tracks: int = 40,
) -> Path:
    """Execute preregistered Phase D assembloid rehearsal (AS1-AS6) and export 3D bundle."""
    rec = Record("assembloid-rehearsal", runs_dir)
    rec.data["status_label"] = "IN-SILICO REHEARSAL / DESIGN TEST (NOT EXPERIMENTAL PROOF)"
    rec.data["note"] = (
        "Phase D Adamala-Levin-Pasca in-silico assembloid rehearsal on a 3D hexagonal "
        "multi-ion Epithelium sheet with finite-fuel synthetic sender, KCC2 chloride switch, "
        "3-valued FeatureContract metrology, and saltatory migration vs prespecified "
        "bioelectric-off null comparator. Pre-registered in docs/assembloid-rehearsal.md."
    )

    # 1. Build and freeze all 6 sheet configurations BEFORE running any simulation.
    cfg_imm = build_rehearsal_sheet_config(
        "assembloid-immature", cols=cols, rows=rows, nkcc_alpha=6.0e-7, kcc2_alpha=0.0
    )
    cfg_mat = build_rehearsal_sheet_config(
        "assembloid-kcc2-mature", cols=cols, rows=rows, nkcc_alpha=0.0, kcc2_alpha=1.2e-5
    )
    arm_configs = {
        "forward": cfg_imm.model_copy(update={"name": "sender-boundary-forward"}),
        "mirrored": cfg_imm.model_copy(update={"name": "sender-boundary-mirrored"}),
        "uniform": cfg_imm.model_copy(update={"name": "sender-boundary-uniform"}),
        "release": cfg_imm.model_copy(update={"name": "sender-boundary-release"}),
        "fuel_exhausted": cfg_imm.model_copy(update={"name": "sender-boundary-fuel-exhausted"}),
        "kcc2_mature": cfg_mat,
    }
    sender_specs = {
        "forward": SenderSpec(mode="forward", max_fold=10.0, transition_width_um=14.0),
        "mirrored": SenderSpec(mode="mirrored", max_fold=10.0, transition_width_um=14.0),
        "uniform": SenderSpec(mode="uniform", max_fold=10.0, transition_width_um=14.0),
        "release": SenderSpec(
            mode="forward", max_fold=10.0, transition_width_um=14.0, cue_off_s=0.8
        ),
        "fuel_exhausted": SenderSpec(
            mode="forward", max_fold=10.0, transition_width_um=14.0, fuel_decay_rate_s=2.0
        ),
        "kcc2_mature": SenderSpec(mode="off"),
    }
    config_hashes = {
        k: hashlib.sha256(cfg.model_dump_json().encode("utf-8")).hexdigest()
        for k, cfg in arm_configs.items()
    }
    rec.data["frozen_config_sha256"] = config_hashes
    rec.data["contract_sha256"] = SENDER_BOUNDARY_CONTRACT.sha256()
    rec.save()

    # 2. Run all 3D sheet arms on the real Epithelium solver.
    models: dict[str, Epithelium] = {}
    frames_by_arm: dict[str, list] = {}
    traces_by_arm: dict[str, list[dict[str, float]]] = {}
    metrics_by_arm: dict[str, dict[str, float]] = {}
    profiles_8site: dict[str, list[float]] = {}
    bin_centres_um: list[float] = []

    sim_durations = {
        "forward": 2.0,
        "mirrored": 2.0,
        "uniform": 2.0,
        "release": 3.0,
        "fuel_exhausted": 3.5,
    }

    for arm in ("forward", "mirrored", "uniform", "release", "fuel_exhausted"):
        cfg = arm_configs[arm]
        m = Epithelium(cfg, build_tissue(cfg))
        sender = SyntheticSender(sender_specs[arm], m.tissue.centres_um)
        frames, samples = run_with_sender(
            m,
            sender,
            init_s=1.0,
            init_dt_s=1.0e-2,
            sim_s=sim_durations[arm],
            dt_s=5.0e-3,
            sample_s=0.1,
        )
        models[arm] = m
        frames_by_arm[arm] = frames
        traces_by_arm[arm] = [s.to_dict() for s in samples]
        v_mv = m.vmem("apical") * 1e3
        metrics_by_arm[arm] = sheet_boundary_metrics(m.tissue.centres_um, v_mv, m.alive)
        bc, vals = x_binned_profile(m.tissue.centres_um, v_mv, n_bins=8, alive=m.alive)
        bin_centres_um = [round(float(x), 2) for x in bc]
        profiles_8site[arm] = [round(float(v), 3) for v in vals]

    # Mature KCC2 arm: 25 s concentration equilibration so KCC2 extrudes [Cl-]i below 15 mM.
    m_mat = Epithelium(arm_configs["kcc2_mature"], build_tissue(arm_configs["kcc2_mature"]))
    for _ in range(500):
        m_mat.step(0.05)
    models["kcc2_mature"] = m_mat
    v_mat = m_mat.vmem("apical") * 1e3
    metrics_by_arm["kcc2_mature"] = sheet_boundary_metrics(
        m_mat.tissue.centres_um, v_mat, m_mat.alive
    )
    _, vals_mat = x_binned_profile(m_mat.tissue.centres_um, v_mat, n_bins=8, alive=m_mat.alive)
    profiles_8site["kcc2_mature"] = [round(float(v), 3) for v in vals_mat]

    # Export validated 3D sender-boundary bundle for Blender & bundle contract verification.
    bundle_validation_errors: list[str] = []
    exported_bundle_str: str | None = None
    if bundle_out is not None:
        out_path = Path(bundle_out)
        export_bundle(
            models["forward"],
            frames_by_arm["forward"],
            out_path,
            config_path=None,
            config_sha256=config_hashes["forward"],
            overwrite=True,
        )
        bundle_validation_errors = validate_bundle(out_path)
        exported_bundle_str = str(out_path)

    # ---------------- AS1: Conservation & KCC2 Cl- switch ----------------
    max_kcl = max(m.diag.max_kcl_residual for m in models.values())
    max_charge = max(m.diag.max_charge_error for m in models.values())
    cl_imm_mm = float(np.mean(models["uniform"].conc[models["uniform"].i_cl]))
    cl_mat_mm = float(np.mean(m_mat.conc[m_mat.i_cl]))
    eb_fwd = models["forward"].energy_budget()
    eb_mat = m_mat.energy_budget()
    rec.check(
        "AS1_conservation_kcc2",
        max_kcl <= 1e-9
        and max_charge <= 1e-6
        and cl_imm_mm > 25.0
        and cl_mat_mm < 15.0
        and eb_mat.kcc2_dissipation_w >= 0.0
        and len(bundle_validation_errors) == 0,
        {
            "max_kcl_residual": max_kcl,
            "max_charge_error": max_charge,
            "immature_cl_i_mM": round(cl_imm_mm, 3),
            "mature_kcc2_cl_i_mM": round(cl_mat_mm, 3),
            "mature_kcc2_dissipation_w": eb_mat.kcc2_dissipation_w,
            "forward_sheet_atp_uW_cm2": round(eb_fwd.sheet_atp_power_uW_cm2, 3),
            "bundle_validation_errors": bundle_validation_errors,
        },
        "KCL <= 1e-9, charge <= 1e-6 across all 6 sheets; KCC2 lowers [Cl-]i < 15 mM "
        "(vs immature > 25 mM); exported .tbundle valid",
        "Verifies exact conservation & electroneutral KCC2 developmental chloride switch",
    )

    # ---------------- AS2: Reflection symmetry & directed boundary ----------------
    met_fwd = metrics_by_arm["forward"]
    met_mir = metrics_by_arm["mirrored"]
    met_uni = metrics_by_arm["uniform"]
    mean_diff = abs(met_fwd["sheet_mean_mv"] - met_mir["sheet_mean_mv"])
    step_sum = abs(met_fwd["step_mv"] + met_mir["step_mv"])
    rec.check(
        "AS2_symmetry_and_boundary",
        mean_diff < 0.05
        and met_fwd["step_mv"] >= 12.0
        and met_mir["step_mv"] <= -12.0
        and abs(met_uni["step_mv"]) <= 0.5,
        {
            "forward_step_mV": round(met_fwd["step_mv"], 4),
            "mirrored_step_mV": round(met_mir["step_mv"], 4),
            "uniform_step_mV": round(met_uni["step_mv"], 4),
            "abs_step_sum_mV": round(step_sum, 5),
            "forward_mean_mV": round(met_fwd["sheet_mean_mv"], 4),
            "mirrored_mean_mV": round(met_mir["sheet_mean_mv"], 4),
            "abs_mean_diff_mV": round(mean_diff, 5),
        },
        "|mean_+ - mean_-| < 0.05 mV, step_+ >= +12 mV, step_- <= -12 mV, |step_0| <= 0.5 mV",
        "Confirms exact reflection symmetry and matched-dose directed boundary establishment",
    )

    # ---------------- AS3: Establish vs. Maintain vs. Persist ----------------
    peak_rel_step = max(s["step_mv"] for s in traces_by_arm["release"])
    final_rel_step = traces_by_arm["release"][-1]["step_mv"]
    peak_fuel_step = max(s["step_mv"] for s in traces_by_arm["fuel_exhausted"])
    final_fuel_step = traces_by_arm["fuel_exhausted"][-1]["step_mv"]
    final_fuel_rem = traces_by_arm["fuel_exhausted"][-1]["fuel_remaining"]
    rec.check(
        "AS3_establish_vs_persist",
        met_fwd["step_mv"] >= 12.0
        and peak_rel_step >= 12.0
        and abs(final_rel_step) < 2.0
        and abs(final_fuel_step) < 2.0,
        {
            "driven_step_mV": round(met_fwd["step_mv"], 3),
            "release_peak_step_mV": round(peak_rel_step, 3),
            "release_final_step_mV": round(final_rel_step, 3),
            "fuel_peak_step_mV": round(peak_fuel_step, 3),
            "fuel_final_step_mV": round(final_fuel_step, 3),
            "fuel_final_remaining": round(final_fuel_rem, 5),
        },
        "Driven step >= 12 mV; post-release |step| < 2 mV; fuel-exhausted |step| < 2 mV",
        "Separates active boundary maintenance from cue-off relaxation and sender fuel depletion",
    )

    # ---------------- AS4: 3-valued PASS / FAIL / UNKNOWN metrology ----------------
    groups = _x_bin_cell_groups(models["forward"].tissue.centres_um, n_bins=8)
    if bundle_out is not None:
        ev_exact = evaluate_bundle_contract(
            Path(bundle_out),
            SENDER_BOUNDARY_CONTRACT,
            ASSEMBLOID_TARGET,
            EXACT_SOLVER_VMEM,
            quantity_key="vmem_apical",
            frame_index=-1,
            site_cell_groups=groups,
        )
    else:
        ev_exact = evaluate_contract(
            SENDER_BOUNDARY_CONTRACT,
            ASSEMBLOID_TARGET,
            EXACT_SOLVER_VMEM,
            profiles_8site["forward"],
            source_sha256=config_hashes["forward"],
        )
    ev_patch = evaluate_contract(
        SENDER_BOUNDARY_CONTRACT,
        ASSEMBLOID_TARGET,
        PATCH_CLAMP_VMEM,
        profiles_8site["forward"],
        source_sha256=config_hashes["forward"],
    )
    ev_flim_anchored = evaluate_contract(
        SENDER_BOUNDARY_CONTRACT,
        ASSEMBLOID_TARGET,
        FLIM_OPTICAL_ANCHORED,
        profiles_8site["forward"],
        source_sha256=config_hashes["forward"],
    )
    ev_flim_rel_fwd = evaluate_contract(
        SENDER_BOUNDARY_CONTRACT,
        ASSEMBLOID_TARGET,
        FLIM_OPTICAL_RELATIVE,
        profiles_8site["forward"],
        source_sha256=config_hashes["forward"],
    )
    ev_flim_rel_mir = evaluate_contract(
        SENDER_BOUNDARY_CONTRACT,
        ASSEMBLOID_TARGET,
        FLIM_OPTICAL_RELATIVE,
        profiles_8site["mirrored"],
        source_sha256=config_hashes["mirrored"],
    )

    rel_fwd_clauses = {c.name: c.verdict for c in ev_flim_rel_fwd.clauses}
    rec.check(
        "AS4_metrology_three_valued",
        ev_exact.verdict == "PASS"
        and ev_flim_rel_fwd.verdict == "UNKNOWN"
        and rel_fwd_clauses["left_plateau_mean"] == "UNKNOWN"
        and rel_fwd_clauses["right_plateau_mean"] == "UNKNOWN"
        and rel_fwd_clauses["center_step"] == "PASS"
        and ev_flim_rel_mir.verdict == "FAIL",
        {
            "exact_verdict": ev_exact.verdict,
            "patch_clamp_verdict": ev_patch.verdict,
            "flim_anchored_19mv_verdict": ev_flim_anchored.verdict,
            "flim_relative_forward_verdict": ev_flim_rel_fwd.verdict,
            "flim_relative_forward_clauses": rel_fwd_clauses,
            "flim_relative_mirrored_verdict": ev_flim_rel_mir.verdict,
        },
        "Exact PASS; relative FLIM forward UNKNOWN (left/right UNKNOWN, center_step PASS); "
        "relative FLIM mirrored FAIL",
        "Demonstrates 3-valued interval contract lowering directly on 3D .tbundle profiles",
    )

    # ---------------- AS5: Saltatory migration vs prespecified null comparator ----------------
    fields = {
        arm: extract_sheet_field(models[arm])
        for arm in ("forward", "mirrored", "uniform", "kcc2_mature")
    }
    coupled_params = SaltationParams()
    null_params = null_comparator_params(coupled_params)
    efield_only_params = SaltationParams(vmem_bias_gain=0.0, efield_bias_gain=0.15)
    ts_params = SaltationParams(cav12_ts_shift_mv=25.0)

    c_fwd = simulate_saltatory_cohort(
        fields["forward"], coupled_params, n_cells=n_tracks, seed=20261208
    )
    c_mir = simulate_saltatory_cohort(
        fields["mirrored"], coupled_params, n_cells=n_tracks, seed=20261209
    )
    c_uni = simulate_saltatory_cohort(
        fields["uniform"], coupled_params, n_cells=n_tracks, seed=20261210
    )

    n_fwd = simulate_saltatory_cohort(
        fields["forward"], null_params, n_cells=n_tracks, seed=20261208
    )
    n_mir = simulate_saltatory_cohort(
        fields["mirrored"], null_params, n_cells=n_tracks, seed=20261209
    )
    n_uni = simulate_saltatory_cohort(
        fields["uniform"], null_params, n_cells=n_tracks, seed=20261210
    )

    e_fwd = simulate_saltatory_cohort(
        fields["forward"], efield_only_params, n_cells=n_tracks, seed=20261208
    )
    e_mir = simulate_saltatory_cohort(
        fields["mirrored"], efield_only_params, n_cells=n_tracks, seed=20261209
    )
    e_uni = simulate_saltatory_cohort(
        fields["uniform"], efield_only_params, n_cells=n_tracks, seed=20261210
    )

    rev_coupled = reversal_summary(c_fwd, c_mir, c_uni)
    rev_null = reversal_summary(n_fwd, n_mir, n_uni)
    rev_efield = reversal_summary(e_fwd, e_mir, e_uni)
    vs_null = compare_reversal_vs_null(c_fwd, c_mir, n_fwd, n_mir)

    # Biological directional checks (Bortone & Polleux 2009 KCC2; Chen 2024 CaV1.2 TS).
    coh_imm = simulate_saltatory_cohort(
        fields["uniform"], null_params, n_cells=max(n_tracks, 50), seed=20261220
    )
    coh_mat = simulate_saltatory_cohort(
        fields["kcc2_mature"], null_params, n_cells=max(n_tracks, 50), seed=20261220
    )
    coh_ctrl_len = simulate_saltatory_cohort(
        fields["uniform"], coupled_params, n_cells=max(n_tracks, 50), seed=20261221
    )
    coh_ts_len = simulate_saltatory_cohort(
        fields["uniform"], ts_params, n_cells=max(n_tracks, 50), seed=20261221
    )

    rec.check(
        "AS5_saltation_vs_null",
        rev_coupled["reversal_contrast_r_um"] >= 20.0
        and abs(rev_null["reversal_contrast_r_um"]) < 5.0
        and vs_null["welch_p_vs_null"] < 0.01
        and coh_mat.mean_jump_freq_per_h < coh_imm.mean_jump_freq_per_h
        and coh_ts_len.mean_jump_length_um < coh_ctrl_len.mean_jump_length_um,
        {
            "r_coupled_um": round(rev_coupled["reversal_contrast_r_um"], 2),
            "r_null_um": round(rev_null["reversal_contrast_r_um"], 2),
            "r_efield_only_um": round(rev_efield["reversal_contrast_r_um"], 2),
            "welch_p_vs_null": vs_null["welch_p_vs_null"],
            "freq_immature_per_h": round(coh_imm.mean_jump_freq_per_h, 3),
            "freq_mature_kcc2_per_h": round(coh_mat.mean_jump_freq_per_h, 3),
            "jump_len_ctrl_um": round(coh_ctrl_len.mean_jump_length_um, 2),
            "jump_len_ts_um": round(coh_ts_len.mean_jump_length_um, 2),
        },
        "R_coupled >= +20 um, |R_null| < 5 um, p < 0.01 vs null; "
        "freq_mature_kcc2 < freq_immature; len_TS < len_ctrl",
        "Tests signed reversal contrast against prespecified bioelectric-off null comparator",
    )

    # ---------------- AS6: Microscopy cadence attenuation (30 min -> 60 min) ----------------
    cadence_rows = [
        decimate_track_cadence(c_fwd.tracks_um[i], stride=2) for i in range(c_fwd.n_cells)
    ]
    max_disp_diff = max(r["displacement_diff_um"] for r in cadence_rows)
    med_loss_pct = float(np.median([r["path_loss_pct"] for r in cadence_rows]))
    mean_loss_pct = float(np.mean([r["path_loss_pct"] for r in cadence_rows]))
    rec.check(
        "AS6_cadence_attenuation",
        max_disp_diff < 1e-9 and med_loss_pct > 5.0,
        {
            "n_tracks": c_fwd.n_cells,
            "stride": 2,
            "cadence_orig_min": 30.0,
            "cadence_sub_min": 60.0,
            "max_displacement_diff_um": max_disp_diff,
            "median_path_loss_pct": round(med_loss_pct, 2),
            "mean_path_loss_pct": round(mean_loss_pct, 2),
        },
        "Exact endpoint invariance (< 1e-9 um diff) and median 3D path loss > 5% at 60 min stride",
        "Quantifies apparent path-length loss from coarse live-imaging cadence (Weidman 2026)",
    )

    # ---------------- Structured reports for dashboard Tab 6 ----------------
    rec.report(
        "sheet_profiles",
        {
            "n_cells": models["forward"].n,
            "cols": cols,
            "rows": rows,
            "bundle_path": exported_bundle_str,
            "x_bin_centres_um": bin_centres_um,
            "profiles_8site_mV": profiles_8site,
            "metrics_by_arm": {
                k: {mk: round(mv, 4) for mk, mv in mdict.items()}
                for k, mdict in metrics_by_arm.items()
            },
            "sender_traces": {
                "forward": traces_by_arm["forward"],
                "release": traces_by_arm["release"],
                "fuel_exhausted": traces_by_arm["fuel_exhausted"],
            },
        },
        "3D hexagonal sheet 8-site V_mem profiles and finite-fuel sender time traces",
    )
    rec.report(
        "metrology_contracts",
        {
            "contract": SENDER_BOUNDARY_CONTRACT.model_dump(mode="json"),
            "evaluations": {
                "exact_solver_forward": ev_exact.model_dump(mode="json"),
                "patch_clamp_forward": ev_patch.model_dump(mode="json"),
                "flim_anchored_19mv_forward": ev_flim_anchored.model_dump(mode="json"),
                "flim_relative_forward": ev_flim_rel_fwd.model_dump(mode="json"),
                "flim_relative_mirrored": ev_flim_rel_mir.model_dump(mode="json"),
            },
        },
        "3-valued FeatureContract evaluations across exact, patch, and FLIM instruments",
    )
    rec.report(
        "saltation_migration",
        {
            "coupled": {
                "forward": c_fwd.to_summary_dict(),
                "mirrored": c_mir.to_summary_dict(),
                "uniform": c_uni.to_summary_dict(),
                "reversal": rev_coupled,
            },
            "null_comparator": {
                "forward": n_fwd.to_summary_dict(),
                "mirrored": n_mir.to_summary_dict(),
                "uniform": n_uni.to_summary_dict(),
                "reversal": rev_null,
            },
            "efield_only": {
                "forward": e_fwd.to_summary_dict(),
                "mirrored": e_mir.to_summary_dict(),
                "uniform": e_uni.to_summary_dict(),
                "reversal": rev_efield,
            },
            "coupled_vs_null": vs_null,
            "kcc2_switch": {
                "immature": coh_imm.to_summary_dict(),
                "mature_kcc2": coh_mat.to_summary_dict(),
            },
            "cav12_timothy": {
                "control": coh_ctrl_len.to_summary_dict(),
                "timothy_syndrome": coh_ts_len.to_summary_dict(),
            },
            "cadence_audit": {
                "n_tracks": c_fwd.n_cells,
                "median_path_loss_pct": round(med_loss_pct, 2),
                "mean_path_loss_pct": round(mean_loss_pct, 2),
                "max_displacement_diff_um": max_disp_diff,
            },
        },
        "Saltatory migration arms vs prespecified bioelectric-off null comparator & cadence audit",
    )
    return rec.save()
