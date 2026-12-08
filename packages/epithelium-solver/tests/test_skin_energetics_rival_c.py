"""Unit tests for 3D SkinModel energetics (Layer 0) and Skin Rival C mechanics."""

from __future__ import annotations

import numpy as np
import pytest

from episolver.params import BETSE_MAMMAL_D, TimeSpec
from episolver.skin import SkinSpec, generate
from episolver.skin_amiloride import BLOCK
from episolver.skin_audit import battery_mv
from episolver.skin_physics import APICAL, Modifier, SkinModel, SkinPhysics, SkinRunConfig
from episolver.skin_rivals import binary_gaussian_mi_bits, rival_c_split


def _mini_skin_cfg(
    apical_na: float = 3.0e-16,
    modifiers: tuple[Modifier, ...] = (),
) -> SkinRunConfig:
    skin = SkinSpec(
        width_x_um=64.0,
        width_y_um=32.0,
        dermis_depth_um=24.0,
        papilla_amplitude_um=0.0,
        seed=11,
        wound={"kind": "incision", "x_um": 32.0, "top_width_um": 18.0, "bottom_width_um": 8.0},
    )
    physics = SkinPhysics(
        spacing_um=6.0,
        fine_z_um=1.5,
        ion_profile="mammal_no_ca",
        cell_conc_override={"cl": 6.8, "m": 9.2},
        apical_na_override=apical_na,
        modifiers=modifiers,
        time=TimeSpec(init_dt_s=0.05, init_s=0.25, dt_s=0.02, sim_s=0.1, sample_s=0.1),
    )
    return SkinRunConfig(name="mini-skin-test", skin=skin, physics=physics)


def test_skin_energy_budget_second_law_and_wound_shunt() -> None:
    cfg = _mini_skin_cfg()
    model = SkinModel(cfg, generate(cfg.skin))
    for _ in range(5):
        model.step(0.05)
    intact = model.energy_budget()

    assert intact.n_live_cells > 0
    assert intact.sheet_area_m2 == pytest.approx(64.0 * 32.0 * 1e-12, rel=1e-12)
    assert intact.atp_power_in_w > 0.0
    assert intact.sheet_atp_power_uW_cm2 > 0.0
    assert intact.per_cell_atp_power_pw > 0.0
    # Exact First Law identity on the pump: ATP free energy in == useful work + pump heat.
    assert intact.atp_power_in_w == pytest.approx(
        intact.pump_useful_work_w + intact.pump_dissipation_w, rel=1e-12
    )
    # Second Law: every dissipation channel is non-negative.
    for val in (
        intact.membrane_passive_dissipation_w,
        intact.pump_dissipation_w,
        intact.nkcc_dissipation_w,
        intact.gj_dissipation_w,
        intact.tj_dissipation_w,
        intact.shunt_dissipation_w,
        intact.bath_joule_dissipation_w,
        intact.total_dissipation_w,
    ):
        assert val >= 0.0
    assert intact.shunt_dissipation_w == 0.0
    assert intact.tj_dissipation_w > 0.0

    # After wounding, wound-fluid Joule dissipation activates while Second Law still holds.
    model.apply_wound()
    for _ in range(5):
        model.step(0.02)
    wounded = model.energy_budget()
    assert wounded.n_live_cells < intact.n_live_cells
    assert wounded.shunt_dissipation_w > 0.0
    assert wounded.total_dissipation_w > 0.0
    assert model.diag.max_kcl_residual <= 1e-9
    assert model.diag.max_charge_error <= 1e-6


def test_rival_c_split_invariance_and_amiloride_insensitivity() -> None:
    a_total = 3.0e-16
    a_sens, c_mods = rival_c_split(a_total, 0.35)
    assert a_sens == pytest.approx(0.65 * a_total)
    assert c_mods[0].target == "base_na"
    assert c_mods[0].side == "apical"
    assert BETSE_MAMMAL_D["na"] * c_mods[0].factor + a_sens == pytest.approx(
        BETSE_MAMMAL_D["na"] + a_total, rel=1e-14
    )

    skin = generate(_mini_skin_cfg(a_total).skin)
    # Unblocked Rival A and Rival C must have identical apical Na+ diffusion and intact battery.
    m_a0 = SkinModel(_mini_skin_cfg(a_total), skin)
    m_c0 = SkinModel(_mini_skin_cfg(a_sens, modifiers=c_mods), skin)
    ap_mask = m_a0.f_domain == APICAL
    assert np.allclose(
        m_a0.face_diffusion()[m_a0.i_na, ap_mask],
        m_c0.face_diffusion()[m_c0.i_na, ap_mask],
        rtol=1e-13,
    )
    for _ in range(6):
        m_a0.step(0.05)
        m_c0.step(0.05)
    bat_a0 = battery_mv(m_a0, m_a0.snapshot(), far_um=10.0)
    bat_c0 = battery_mv(m_c0, m_c0.snapshot(), far_um=10.0)
    assert bat_a0 > 5.0
    assert bat_c0 == pytest.approx(bat_a0, rel=1e-10)

    # Under uniform amiloride, pure ENaC collapses while Rival C retains a substantial battery.
    amil = Modifier(target="NaLeak", side="apical", factor=1.0 - BLOCK, within_um=None)
    m_a1 = SkinModel(_mini_skin_cfg(a_total, modifiers=(amil,)), skin)
    m_c1 = SkinModel(_mini_skin_cfg(a_sens, modifiers=c_mods + (amil,)), skin)
    for _ in range(6):
        m_a1.step(0.05)
        m_c1.step(0.05)
    bat_a1 = battery_mv(m_a1, m_a1.snapshot(), far_um=10.0)
    bat_c1 = battery_mv(m_c1, m_c1.snapshot(), far_um=10.0)
    assert bat_a1 < 0.15 * bat_a0
    assert bat_c1 > 0.35 * bat_c0
    # Amiloride lowers skin ATP power in both, with a larger drop under full ENaC block.
    atp_c0 = m_c0.energy_budget().sheet_atp_power_uW_cm2
    atp_c1 = m_c1.energy_budget().sheet_atp_power_uW_cm2
    atp_a1 = m_a1.energy_budget().sheet_atp_power_uW_cm2
    assert atp_a1 < atp_c1 < atp_c0


def test_binary_gaussian_mi_bits() -> None:
    assert binary_gaussian_mi_bits(0.0) == 0.0
    mi_2 = binary_gaussian_mi_bits(2.0)
    mi_4 = binary_gaussian_mi_bits(4.0)
    mi_10 = binary_gaussian_mi_bits(10.0)
    assert 0.45 < mi_2 < 0.55
    assert mi_2 < mi_4 < mi_10 <= 1.0
    assert mi_10 > 0.999
