"""Unit tests for KCC2 transport, finite-fuel SyntheticSender, and Pașca saltation comparator."""

from __future__ import annotations

import numpy as np

from episolver.flux import kcc2_flux
from episolver.geometry import build_tissue
from episolver.params import (
    BETSE_MAMMAL_D,
    BETSE_MAMMAL_NO_CA_IONS,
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
from episolver.sender import SenderSpec, SyntheticSender, run_with_sender, sheet_boundary_metrics
from episolver.solver import Epithelium


def _rehearsal_sheet_config(
    *,
    cols: int = 8,
    rows: int = 4,
    kcc2_alpha: float = 0.0,
    nkcc_alpha: float = 0.0,
    cl_init_mm: float = 30.0,
) -> RunConfig:
    ions = (
        Ion(name="na", z=1, d_free=1.33e-9, cell=12.0, bath_apical=145.0, bath_basal=145.0),
        Ion(name="k", z=1, d_free=1.96e-9, cell=139.0, bath_apical=5.0, bath_basal=5.0),
        Ion(name="cl", z=-1, d_free=2.03e-9, cell=cl_init_mm, bath_apical=130.0, bath_basal=130.0),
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
        name="kcc2-sender-test",
        footprint=Footprint(kind="hex", cols=cols, rows=rows, radius_um=12.0),
        height_um=15.0,
        ions=ions,
        apical=apical,
        basolateral=basal,
        gap_junctions=GapJunctions(enabled=True, surface=1.0e-8, voltage_gated=False),
        tight_junctions=TightJunctions(resistance_ohm_cm2=500.0),
        baths=Baths(
            apical_thickness_um=50.0,
            basal_thickness_um=10.0,
            spacing_um=10.0,
            margin_um=30.0,
        ),
        initial_vmem_mv=-45.0,
    )


def test_kcc2_flux_thermodynamic_sign_and_zero_equilibrium() -> None:
    # Under physiological [K+]i=139, [Cl-]i=30 vs [K+]o=5, [Cl-]o=130 -> P_in=4170 > P_out=650
    j_extrude = kcc2_flux(
        np.array([139.0]), np.array([30.0]), np.array([5.0]), np.array([130.0]), 1.0e-6
    )
    assert float(j_extrude[0]) < 0.0
    # At exact equilibrium K_in * Cl_in == K_out * Cl_out -> flux is 0.
    j_eq = kcc2_flux(
        np.array([130.0]), np.array([5.0]), np.array([5.0]), np.array([130.0]), 1.0e-6
    )
    assert abs(float(j_eq[0])) < 1e-18
    # Zero concentration guard does not produce NaN.
    j_zero = kcc2_flux(np.array([0.0]), np.array([0.0]), np.array([5.0]), np.array([0.0]), 1.0e-6)
    assert float(j_zero[0]) == 0.0


def test_kcc2_extrudes_chloride_with_exact_charge_conservation_and_second_law() -> None:
    cfg_imm = _rehearsal_sheet_config(
        cols=4, rows=2, nkcc_alpha=6.0e-7, kcc2_alpha=0.0, cl_init_mm=30.0
    )
    cfg_mat = _rehearsal_sheet_config(
        cols=4, rows=2, nkcc_alpha=0.0, kcc2_alpha=1.2e-5, cl_init_mm=30.0
    )
    m_imm = Epithelium(cfg_imm, build_tissue(cfg_imm))
    m_mat = Epithelium(cfg_mat, build_tissue(cfg_mat))

    for _ in range(400):
        m_imm.step(0.05)
        m_mat.step(0.05)

    cl_imm = float(np.mean(m_imm.conc[m_imm.i_cl]))
    cl_mat = float(np.mean(m_mat.conc[m_mat.i_cl]))
    assert cl_imm > 25.0
    assert cl_mat < 15.0
    assert m_mat.diag.max_kcl_residual <= 1e-9
    assert m_mat.diag.max_charge_error <= 1e-6

    eb = m_mat.energy_budget()
    assert eb.kcc2_dissipation_w >= 0.0
    assert eb.total_dissipation_w > 0.0


def test_sender_reflection_symmetry_and_establish_vs_release_collapse() -> None:
    cfg = _rehearsal_sheet_config(cols=8, rows=4)

    def _run_mode(spec: SenderSpec, sim_s: float = 1.5) -> tuple[Epithelium, dict[str, float]]:
        m = Epithelium(cfg, build_tissue(cfg))
        sender = SyntheticSender(spec, m.tissue.centres_um)
        run_with_sender(
            m, sender, init_s=1.0, init_dt_s=1e-2, sim_s=sim_s, dt_s=5e-3, sample_s=0.25
        )
        metrics = sheet_boundary_metrics(m.tissue.centres_um, m.vmem("apical") * 1e3, m.alive)
        return m, metrics

    m_fwd, met_fwd = _run_mode(SenderSpec(mode="forward", max_fold=10.0))
    m_mir, met_mir = _run_mode(SenderSpec(mode="mirrored", max_fold=10.0))
    _, met_uni = _run_mode(SenderSpec(mode="uniform", max_fold=10.0))

    assert met_fwd["step_mv"] >= 12.0
    assert met_mir["step_mv"] <= -12.0
    assert abs(met_fwd["step_mv"] + met_mir["step_mv"]) < 0.05
    assert abs(met_fwd["sheet_mean_mv"] - met_mir["sheet_mean_mv"]) < 0.05
    assert abs(met_uni["step_mv"]) <= 0.1
    assert m_fwd.diag.max_kcl_residual <= 1e-9
    assert m_mir.diag.max_charge_error <= 1e-6

    # Release collapse (cue_off_s) and finite fuel exhaustion both collapse the boundary.
    _, met_rel = _run_mode(SenderSpec(mode="forward", max_fold=10.0, cue_off_s=0.6), sim_s=2.0)
    _, met_fuel = _run_mode(
        SenderSpec(mode="forward", max_fold=10.0, fuel_decay_rate_s=3.0), sim_s=2.5
    )
    assert abs(met_rel["step_mv"]) < 2.0
    assert abs(met_fuel["step_mv"]) < 2.0


def test_saltatory_migration_reversal_null_comparator_and_biological_signs() -> None:
    cfg = _rehearsal_sheet_config(cols=8, rows=4)
    fields = {}
    for mode in ("forward", "mirrored", "uniform"):
        m = Epithelium(cfg, build_tissue(cfg))
        sender = SyntheticSender(SenderSpec(mode=mode, max_fold=10.0), m.tissue.centres_um)
        run_with_sender(m, sender, init_s=1.0, init_dt_s=1e-2, sim_s=1.2, dt_s=5e-3, sample_s=0.3)
        fields[mode] = extract_sheet_field(m)

    params = SaltationParams()
    null_params = null_comparator_params(params)

    c_fwd = simulate_saltatory_cohort(fields["forward"], params, n_cells=40, seed=101)
    c_mir = simulate_saltatory_cohort(fields["mirrored"], params, n_cells=40, seed=102)
    c_uni = simulate_saltatory_cohort(fields["uniform"], params, n_cells=40, seed=103)

    n_fwd = simulate_saltatory_cohort(fields["forward"], null_params, n_cells=40, seed=101)
    n_mir = simulate_saltatory_cohort(fields["mirrored"], null_params, n_cells=40, seed=102)
    n_uni = simulate_saltatory_cohort(fields["uniform"], null_params, n_cells=40, seed=103)

    rev_c = reversal_summary(c_fwd, c_mir, c_uni)
    rev_n = reversal_summary(n_fwd, n_mir, n_uni)
    cmp = compare_reversal_vs_null(c_fwd, c_mir, n_fwd, n_mir)

    assert rev_c["reversal_contrast_r_um"] >= 20.0
    assert abs(rev_n["reversal_contrast_r_um"]) < 10.0
    assert cmp["welch_p_vs_null"] < 0.01

    # CaV1.2 Timothy syndrome shift shortens jump length (Chen 2024 sign).
    ts_params = SaltationParams(cav12_ts_shift_mv=25.0)
    ts_coh = simulate_saltatory_cohort(fields["uniform"], ts_params, n_cells=40, seed=201)
    ctrl_coh = simulate_saltatory_cohort(fields["uniform"], params, n_cells=40, seed=201)
    assert ts_coh.mean_jump_length_um < ctrl_coh.mean_jump_length_um

    # KCC2 maturation lowers [Cl-]i -> hyperpolarizing E_Cl -> lower jump frequency (Bortone 2009).
    cfg_mat = _rehearsal_sheet_config(cols=4, rows=2, nkcc_alpha=0.0, kcc2_alpha=1.2e-5)
    m_mat = Epithelium(cfg_mat, build_tissue(cfg_mat))
    for _ in range(400):
        m_mat.step(0.05)
    f_mat = extract_sheet_field(m_mat)
    assert float(np.mean(f_mat.cl_in_mm)) < 15.0
    assert float(np.mean(f_mat.e_cl_mv)) < float(np.mean(f_mat.vmem_mv))
    mat_coh = simulate_saltatory_cohort(f_mat, null_params, n_cells=50, seed=301)
    imm_coh = simulate_saltatory_cohort(fields["uniform"], null_params, n_cells=50, seed=301)
    assert mat_coh.mean_jump_freq_per_h < imm_coh.mean_jump_freq_per_h


def test_betse_mammal_defaults_unchanged_with_zero_kcc2() -> None:
    cfg = RunConfig(
        name="mammal-baseline",
        footprint=Footprint(kind="hex", cols=3, rows=3, radius_um=5.0),
        ions=BETSE_MAMMAL_NO_CA_IONS,
        apical=Domain(base_d=BETSE_MAMMAL_D),
        basolateral=Domain(base_d=BETSE_MAMMAL_D),
    )
    assert cfg.apical.kcc2_alpha == 0.0
    m = Epithelium(cfg, build_tissue(cfg))
    m.step(1e-3)
    assert m.diag.max_kcl_residual <= 1e-9
