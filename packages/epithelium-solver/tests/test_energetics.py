"""Bioenergetic and finite-pool conservation tests (checks EN1-EN3)."""

from __future__ import annotations

import numpy as np

from episolver.cornea import (
    CORNEA_BASE_D,
    InterventionSpec,
    ats_ions,
    build_cornea_config,
    calibrate_intact_baseline,
    equilibrate_intact_column,
)
from episolver.energetics import compute_energy_budget, mixing_free_energy_j
from episolver.geometry import build_tissue
from episolver.params import (
    Baths,
    ChannelSpec,
    Domain,
    Footprint,
    GapJunctions,
    RunConfig,
    TightJunctions,
    TimeSpec,
    Wound,
)
from episolver.solver import Epithelium


def test_en1_second_law_and_steady_state_power_balance() -> None:
    """EN1: Passive dissipation >= 0 and steady-state pump useful work balances passive losses."""
    bl = calibrate_intact_baseline()
    normal = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    st = equilibrate_intact_column(bl, normal, preincubate_s=0.0)
    fast = TimeSpec(init_dt_s=0.01, init_s=0.2, dt_s=0.01, sim_s=0.0, sample_s=0.1)
    cfg = build_cornea_config(
        "en1-cornea", bl, st, normal, cols=8, rows=8, wound_radius_um=0.0, time_spec=fast
    )
    cfg = cfg.model_copy(update={"wound": Wound(kind="none")})
    model = Epithelium(cfg, build_tissue(cfg))
    model.run()

    eb = model.energy_budget()
    assert eb.membrane_passive_dissipation_w > 0.0
    assert eb.nkcc_dissipation_w > 0.0
    assert eb.tj_dissipation_w > 0.0
    assert eb.pump_dissipation_w > 0.0
    assert eb.atp_power_in_w > 0.0
    # First Law identity inside pump: ATP power in == useful gradient work + pump heat.
    assert np.isclose(eb.atp_power_in_w, eb.pump_useful_work_w + eb.pump_dissipation_w, rtol=1e-9)
    # Intact steady state: useful pump power balances passive membrane + NKCC + TJ + bath losses.
    passive_total = (
        eb.membrane_passive_dissipation_w
        + eb.nkcc_dissipation_w
        + eb.gj_dissipation_w
        + eb.tj_dissipation_w
        + eb.bath_joule_dissipation_w
    )
    assert abs(eb.pump_useful_work_w - passive_total) / eb.pump_useful_work_w < 1e-3


def test_en2_closed_finite_pool_dissipation_matches_free_energy_loss() -> None:
    """EN2: In a pump-off closed cell+bath system, integral(P_diss dt) == -Delta G_mix."""
    # Single-cell closed pool with no pump and no TJ: purely passive Na/K/Cl rundown.
    ions = ats_ions("normal", na_i=12.0, k_i=139.0, cl_i=35.0)
    base_d = dict(CORNEA_BASE_D)
    dom = Domain(
        base_d=base_d,
        pump_alpha=0.0,
        nkcc_alpha=0.0,
        channels=(
            ChannelSpec(type="KLeak", max_d=4.0e-16),
            ChannelSpec(type="NaLeak", max_d=1.0e-16),
        ),
    )
    cfg = RunConfig(
        name="en2-finite-pool",
        footprint=Footprint(kind="hex", cols=2, rows=2, radius_um=10.0),
        height_um=10.0,
        wound=Wound(kind="none"),
        ions=ions,
        initial_conc_from_bundle=False,
        apical=dom,
        basolateral=dom,
        gap_junctions=GapJunctions(enabled=False),
        tight_junctions=TightJunctions(resistance_ohm_cm2=1e9),
        baths=Baths(apical_thickness_um=20.0, basal_thickness_um=20.0, spacing_um=10.0),
        time=TimeSpec(init_dt_s=0.01, init_s=0.0, dt_s=0.05, sim_s=5.0, sample_s=1.0),
        initial_vmem_mv=-50.0,
    )
    tissue = build_tissue(cfg)
    # Match total extracellular volume to total cell volume so both pools evolve appreciably.
    cell_vol = float(tissue.volume_m3.sum())
    vol_ap = 0.5 * cell_vol
    vol_bl = 0.5 * cell_vol
    model = Epithelium(cfg, tissue, finite_bath_volumes_m3=(vol_ap, vol_bl))
    # Settle membrane capacitance first (2 short steps) before recording G_mix(0).
    for _ in range(5):
        model.step(0.005)
    perm_mask = np.array([ion.name in ("na", "k", "cl") for ion in cfg.ions], dtype=bool)
    inv0 = (
        (model.conc[:, model.alive] * tissue.volume_m3[None, model.alive]).sum(axis=1)
        + model.bath["apical"] * vol_ap
        + model.bath["basolateral"] * vol_bl
    )
    g0 = mixing_free_energy_j(
        model.conc,
        tissue.volume_m3,
        model.alive,
        model.bath["apical"],
        vol_ap,
        model.bath["basolateral"],
        vol_bl,
        model.const,
        perm_mask,
    )
    integrated_diss_j = 0.0
    dt = 0.05
    p_prev = compute_energy_budget(model).membrane_passive_dissipation_w
    for _ in range(100):
        model.step(dt)
        p_now = compute_energy_budget(model).membrane_passive_dissipation_w
        integrated_diss_j += 0.5 * (p_prev + p_now) * dt
        p_prev = p_now

    inv1 = (
        (model.conc[:, model.alive] * tissue.volume_m3[None, model.alive]).sum(axis=1)
        + model.bath["apical"] * vol_ap
        + model.bath["basolateral"] * vol_bl
    )
    g1 = mixing_free_energy_j(
        model.conc,
        tissue.volume_m3,
        model.alive,
        model.bath["apical"],
        vol_ap,
        model.bath["basolateral"],
        vol_bl,
        model.const,
        perm_mask,
    )
    delta_g = g0 - g1
    assert np.allclose(inv0, inv1, rtol=1e-12, atol=1e-24)
    assert delta_g > 0.0
    assert abs(integrated_diss_j - delta_g) / delta_g < 2e-3


def test_en3_corneal_voltage_degeneracy_hides_4x_atp_cost() -> None:
    """EN3: R_t=1000 vs 4000 ohm*cm^2 give identical intact 30 mV TEP with ~3-4x different ATP."""
    fast = TimeSpec(init_dt_s=0.01, init_s=0.1, dt_s=0.01, sim_s=0.0, sample_s=0.1)
    normal = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    budgets = {}
    teps = {}
    for rt in (1000.0, 2000.0, 4000.0):
        bl = calibrate_intact_baseline(rt_ohm_cm2=rt)
        st = equilibrate_intact_column(bl, normal, preincubate_s=0.0)
        cfg = build_cornea_config(
            f"en3-{int(rt)}", bl, st, normal, cols=8, rows=8, wound_radius_um=0.0, time_spec=fast
        ).model_copy(update={"wound": Wound(kind="none")})
        model = Epithelium(cfg, build_tissue(cfg))
        frames, _ = model.run()
        teps[rt] = float(-np.mean(frames[0].data["tep"]) * 1e3)
        budgets[rt] = model.energy_budget()

    # All three sit at the exact same 30 mV TEP...
    for rt in (1000.0, 2000.0, 4000.0):
        assert abs(teps[rt] - 30.0) < 0.1
    # ...yet ATP burn rate increases monotonically (>2x: fixed housekeeping + 4x transport work)!
    assert (
        budgets[1000.0].sheet_atp_power_uW_cm2
        > budgets[2000.0].sheet_atp_power_uW_cm2
        > budgets[4000.0].sheet_atp_power_uW_cm2
    )
    ratio = budgets[1000.0].sheet_atp_power_uW_cm2 / budgets[4000.0].sheet_atp_power_uW_cm2
    assert ratio > 2.0
