"""Unit tests for Track 1 physics: Kir2.1 bistable memory, CaV1.2 G406R, and Cornea C3/C4."""

from __future__ import annotations

import numpy as np

from episolver.channels import steady_open_fraction
from episolver.cornea import (
    InterventionSpec,
    calibrate_intact_baseline,
    equilibrate_intact_column,
    ext_cl_upregulation_factor,
)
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
    extract_sheet_field,
    simulate_closed_loop_cohort,
)
from episolver.sender import SenderSpec, SyntheticSender, run_with_sender, sheet_boundary_metrics
from episolver.solver import Epithelium


def _kir21_bistable_config(
    *,
    cols: int = 8,
    rows: int = 4,
    initial_vmem_mv: float = -75.0,
    use_bistable: bool = True,
) -> RunConfig:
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
    apical = Domain(base_d=base_d, pump_alpha=3.0e-8, channels=ap_chans)
    basal = Domain(base_d=base_d, pump_alpha=3.0e-8, channels=bl_chans)
    return RunConfig(
        name="kir21-memory-test",
        footprint=Footprint(kind="hex", cols=cols, rows=rows, radius_um=12.0),
        height_um=15.0,
        ions=ions,
        apical=apical,
        basolateral=basal,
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


def test_kir21_single_cell_bistability_and_3d_memory_persistence() -> None:
    # 1. Single-cell bistability: same config from -75 mV vs -10 mV IC converges to two states.
    c_hyp = _kir21_bistable_config(cols=2, rows=2, initial_vmem_mv=-75.0, use_bistable=True)
    c_dep = _kir21_bistable_config(cols=2, rows=2, initial_vmem_mv=-10.0, use_bistable=True)
    m_hyp = Epithelium(c_hyp, build_tissue(c_hyp))
    m_dep = Epithelium(c_dep, build_tissue(c_dep))
    for m in (m_hyp, m_dep):
        m.set_channel_scale("apical", "NaLeak", 0.0)
    for _ in range(400):
        m_hyp.step(5e-3)
        m_dep.step(5e-3)
    v_hyp = float(np.mean(m_hyp.vmem("apical") * 1e3))
    v_dep = float(np.mean(m_dep.vmem("apical") * 1e3))
    assert v_hyp <= -60.0
    assert v_dep >= -30.0
    assert v_dep - v_hyp >= 25.0
    assert m_hyp.diag.max_kcl_residual <= 1e-9
    assert m_dep.diag.max_charge_error <= 1e-6

    # 2. 3D sheet: brief sender pulse (cue_off=1.0s) persists on Kir2p1+Nav1p3, collapses on KLeak.
    cfg_kir = _kir21_bistable_config(cols=8, rows=4, initial_vmem_mv=-75.0, use_bistable=True)
    cfg_pas = _kir21_bistable_config(cols=8, rows=4, initial_vmem_mv=-75.0, use_bistable=False)
    spec = SenderSpec(
        mode="forward", base_scale=0.0, max_fold=4.0, cue_off_s=1.0, transition_width_um=10.0
    )

    m_kir = Epithelium(cfg_kir, build_tissue(cfg_kir))
    run_with_sender(
        m_kir, SyntheticSender(spec, m_kir.tissue.centres_um),
        init_s=0.5, init_dt_s=5e-3, sim_s=4.0, dt_s=5e-3, sample_s=0.25,
    )
    met_kir = sheet_boundary_metrics(m_kir.tissue.centres_um, m_kir.vmem("apical") * 1e3)

    m_pas = Epithelium(cfg_pas, build_tissue(cfg_pas))
    run_with_sender(
        m_pas, SyntheticSender(spec, m_pas.tissue.centres_um),
        init_s=0.5, init_dt_s=5e-3, sim_s=4.0, dt_s=5e-3, sample_s=0.25,
    )
    met_pas = sheet_boundary_metrics(m_pas.tissue.centres_um, m_pas.vmem("apical") * 1e3)

    assert met_kir["step_mv"] >= 15.0
    assert abs(met_pas["step_mv"]) < 2.0
    # Holding a depolarized memory domain costs strictly more ATP than hyperpolarized rest.
    atp_mem = m_kir.energy_budget().sheet_atp_power_uW_cm2
    atp_hyp = m_hyp.energy_budget().sheet_atp_power_uW_cm2
    assert atp_mem > atp_hyp

    # 3. Transient Nav1p3 block erase window resets stored memory back to uniform hyperpolarized!
    spec_erase = SenderSpec(
        mode="forward",
        base_scale=0.0,
        max_fold=4.0,
        cue_off_s=1.0,
        erase_window_s=(2.0, 3.0),
        erase_scale=0.0,
        erase_channel="Nav1p3",
        transition_width_um=10.0,
    )
    m_er = Epithelium(cfg_kir, build_tissue(cfg_kir))
    run_with_sender(
        m_er, SyntheticSender(spec_erase, m_er.tissue.centres_um),
        init_s=0.5, init_dt_s=5e-3, sim_s=4.5, dt_s=5e-3, sample_s=0.25,
    )
    met_er = sheet_boundary_metrics(m_er.tissue.centres_um, m_er.vmem("apical") * 1e3)
    assert abs(met_er["step_mv"]) < 3.0


def test_cav12_gating_and_closed_loop_cohort() -> None:
    open_wt = float(steady_open_fraction("CaV1p2_WT", -20.0))
    open_ts = float(steady_open_fraction("CaV1p2_TS", -20.0))
    assert open_ts >= 2.0 * open_wt
    assert float(steady_open_fraction("CaV1p2_WT", -70.0)) < 1e-4

    cfg = _kir21_bistable_config(cols=6, rows=4, initial_vmem_mv=-15.0, use_bistable=True)
    m = Epithelium(cfg, build_tissue(cfg))
    m.set_channel_scale("apical", "NaLeak", 0.0)
    for _ in range(100):
        m.step(5e-3)
    fld = extract_sheet_field(m)

    p_wt = SaltationParams(cav12_channel_name="CaV1p2_WT", vmem_bias_gain=0.0)
    p_ts = SaltationParams(cav12_channel_name="CaV1p2_TS", vmem_bias_gain=0.0)
    c_wt = simulate_closed_loop_cohort(((0.0, fld), (1.0, fld)), p_wt, n_cells=50, seed=77)
    c_ts = simulate_closed_loop_cohort(((0.0, fld), (1.0, fld)), p_ts, n_cells=50, seed=77)
    assert c_ts.mean_jump_length_um < c_wt.mean_jump_length_um


def test_cornea_ext_cl_factor_invariant_on_normal_ats() -> None:
    assert ext_cl_upregulation_factor(131.34, f_max=10.0) == 1.0
    assert ext_cl_upregulation_factor(0.0, f_max=10.0) == 10.0
    bl = calibrate_intact_baseline()
    na_free = InterventionSpec(
        id="na_free", label="Na-free", short_label="Na0", apical_bath="na_free"
    )
    s1 = equilibrate_intact_column(bl, na_free, preincubate_s=600.0, electrodiffusive=True)
    s3 = equilibrate_intact_column(
        bl, na_free, preincubate_s=600.0, electrodiffusive=True, ext_cl_fmax=12.0
    )
    s4 = equilibrate_intact_column(
        bl, na_free, preincubate_s=600.0, electrodiffusive=True, ext_na_fmax=12.0
    )
    assert abs(s1.tep_mv - s3.tep_mv) < 1e-12
    assert abs(s1.tep_mv - s4.tep_mv) < 1e-12
