"""Thermodynamic and bioenergetic accounting for 3D epithelia (Adamala Layer 0).

Computes exact passive electrochemical dissipation, NKCC1 cotransporter dissipation,
Na/K-ATPase ATP hydrolysis rate and chemical free-energy power, paracellular/shunt/bath
Joule dissipation, and ideal-solution mixing free-energy balances. All formulas share the
exact ``Constants``, ``PumpParameters``, ``electroflux``, ``pump_nak``, and ``nkcc_flux``
conventions of ``episolver.flux``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from episolver.flux import Constants, PumpParameters, electroflux, kcc2_flux, nkcc_flux, pump_nak

if TYPE_CHECKING:
    from episolver.solver import Epithelium

DOMAINS = ("apical", "basolateral")
CONC_FLOOR_MM = 1.0e-9  # guard for log(0) only when an ion is absent from a bath


@dataclass(frozen=True)
class EnergyBudget:
    """Instantaneous thermodynamic power [W] and ATP turnover [mol/s] for an Epithelium."""

    n_live_cells: int
    sheet_area_m2: float
    atp_hydrolysis_mol_s: float
    atp_power_in_w: float
    pump_useful_work_w: float
    pump_dissipation_w: float
    membrane_passive_dissipation_w: float
    nkcc_dissipation_w: float
    gj_dissipation_w: float
    tj_dissipation_w: float
    shunt_dissipation_w: float
    bath_joule_dissipation_w: float
    total_dissipation_w: float
    per_cell_atp_power_pw: float
    per_cell_passive_dissipation_pw: float
    sheet_atp_power_uW_cm2: float
    atp_delta_g_j_per_mol: float
    has_zero_bath_ion: bool
    kcc2_dissipation_w: float = 0.0

    def to_dict(self) -> dict[str, float | int | bool]:
        return {
            "n_live_cells": self.n_live_cells,
            "sheet_area_m2": self.sheet_area_m2,
            "atp_hydrolysis_mol_s": self.atp_hydrolysis_mol_s,
            "atp_power_in_w": self.atp_power_in_w,
            "pump_useful_work_w": self.pump_useful_work_w,
            "pump_dissipation_w": self.pump_dissipation_w,
            "membrane_passive_dissipation_w": self.membrane_passive_dissipation_w,
            "nkcc_dissipation_w": self.nkcc_dissipation_w,
            "kcc2_dissipation_w": self.kcc2_dissipation_w,
            "gj_dissipation_w": self.gj_dissipation_w,
            "tj_dissipation_w": self.tj_dissipation_w,
            "shunt_dissipation_w": self.shunt_dissipation_w,
            "bath_joule_dissipation_w": self.bath_joule_dissipation_w,
            "total_dissipation_w": self.total_dissipation_w,
            "per_cell_atp_power_pw": self.per_cell_atp_power_pw,
            "per_cell_passive_dissipation_pw": self.per_cell_passive_dissipation_pw,
            "sheet_atp_power_uW_cm2": self.sheet_atp_power_uW_cm2,
            "atp_delta_g_j_per_mol": self.atp_delta_g_j_per_mol,
            "has_zero_bath_ion": self.has_zero_bath_ion,
        }


def atp_hydrolysis_delta_g(const: Constants, pump: PumpParameters) -> float:
    """Actual ATP hydrolysis free energy DeltaG_ATP [J/mol] matching ``pump_nak``."""
    rt = const.gas_constant * const.temperature_k
    q_atp = ((pump.adp * 1e-3) * (pump.pi * 1e-3)) / (pump.atp * 1e-3)
    return float(pump.delta_g_atp + rt * np.log(q_atp))


def mixing_free_energy_j(
    conc_cell_mm: np.ndarray,
    cell_vol_m3: np.ndarray,
    alive: np.ndarray,
    bath_ap_mm: np.ndarray,
    vol_ap_m3: float,
    bath_bl_mm: np.ndarray,
    vol_bl_m3: float,
    const: Constants,
    permeable_mask: np.ndarray | None = None,
) -> float:
    """Ideal-solution chemical mixing free energy [J] up to conserved linear constants.

    For concentrations ``c`` in mol/m^3 (= mM) and volumes ``V`` in m^3,
    ``G_mix = R * T * sum(V * c * (ln(c / 1000) - 1))`` (1 M reference state).
    """
    rt = const.gas_constant * const.temperature_k
    mask = (
        np.ones(conc_cell_mm.shape[0], dtype=bool)
        if permeable_mask is None
        else np.asarray(permeable_mask, dtype=bool)
    )

    def _term(c: np.ndarray, vol: np.ndarray | float) -> float:
        pos = c > 0.0
        if not np.any(pos):
            return 0.0
        c_pos = c[pos]
        v_pos = vol[pos] if isinstance(vol, np.ndarray) else vol
        return float(np.sum(v_pos * c_pos * (np.log(c_pos / 1000.0) - 1.0)))

    c_live = conc_cell_mm[mask][:, alive]
    v_live = np.broadcast_to(cell_vol_m3[alive][None, :], c_live.shape)
    total = _term(c_live, v_live)
    if vol_ap_m3 > 0.0:
        total += _term(bath_ap_mm[mask], vol_ap_m3)
    if vol_bl_m3 > 0.0:
        total += _term(bath_bl_mm[mask], vol_bl_m3)
    return float(rt * total)


def compute_energy_budget(model: Epithelium) -> EnergyBudget:
    """Compute exact instantaneous dissipation and ATP power for an ``Epithelium`` state."""
    const = model.const
    rt = const.gas_constant * const.temperature_k
    f = const.faraday
    live = model.alive
    n_live = int(np.count_nonzero(live))
    sheet_area_m2 = float(model.tissue.area_m2[live].sum())
    dg_atp = atp_hydrolysis_delta_g(const, model.pump)

    mem_pass_w = 0.0
    nkcc_diss_w = 0.0
    kcc2_diss_w = 0.0
    atp_mol_s = 0.0
    pump_useful_w = 0.0
    pump_diss_w = 0.0
    has_zero_bath = False

    for d in DOMAINS:
        v = model.vmem(d)
        out = model.bath[d][:, None] * np.ones((1, model.n))
        diff = model.diffusion(d)
        f_pass = electroflux(
            out,
            model.conc,
            diff,
            const.membrane_thickness_m,
            model.z[:, None],
            v[None, :],
            const,
        )
        # Electrochemical driving force moving 1 mol ion outside -> inside [J/mol].
        active_ion = (diff > 0.0) & live[None, :]
        if np.any(active_ion & ((out <= 0.0) | (model.conc <= 0.0))):
            has_zero_bath = True
        c_in_safe = np.maximum(model.conc, CONC_FLOOR_MM)
        c_out_safe = np.maximum(out, CONC_FLOOR_MM)
        dmu = rt * np.log(c_in_safe / c_out_safe) + model.z[:, None] * f * v[None, :]
        p_pass_density = -f_pass * dmu  # W/m^2, >= 0 by Second Law
        p_pass_density = np.where(active_ion, p_pass_density, 0.0)
        mem_pass_w += float(np.sum(p_pass_density * model.area[d][None, :]))

        if model.has_pump and model.alpha[d] > 0.0:
            f_na, _ = pump_nak(
                model.conc[model.i_na],
                out[model.i_na],
                model.conc[model.i_k],
                out[model.i_k],
                v,
                model.alpha[d],
                const,
                model.pump,
            )
            j_pump = -f_na / 3.0  # mol ATP / (m^2 s)
            rate_cell = j_pump[live] * model.area[d][live]
            atp_mol_s += float(np.sum(rate_cell))

            # Useful electrochemical work per cycle: 3 Na+ out + 2 K+ in.
            na_in_s = np.maximum(model.conc[model.i_na, live], CONC_FLOOR_MM)
            na_out_s = np.maximum(out[model.i_na, live], CONC_FLOOR_MM)
            k_in_s = np.maximum(model.conc[model.i_k, live], CONC_FLOOR_MM)
            k_out_s = np.maximum(out[model.i_k, live], CONC_FLOOR_MM)
            w_cycle = (
                3.0 * rt * np.log(na_out_s / na_in_s)
                + 2.0 * rt * np.log(k_in_s / k_out_s)
                - f * v[live]
            )
            dg_cycle = dg_atp + w_cycle
            pump_useful_w += float(np.sum(rate_cell * w_cycle))
            pump_diss_w += float(np.sum(-rate_cell * dg_cycle))

        if model.has_pump and model.i_cl >= 0 and model.nkcc[d] > 0.0:
            na_in = model.conc[model.i_na, live]
            k_in = model.conc[model.i_k, live]
            cl_in = model.conc[model.i_cl, live]
            na_out = out[model.i_na, live]
            k_out = out[model.i_k, live]
            cl_out = out[model.i_cl, live]
            j_nk = nkcc_flux(na_in, k_in, cl_in, na_out, k_out, cl_out, model.nkcc[d])
            p_in = np.maximum(na_in * k_in * cl_in**2, CONC_FLOOR_MM**4)
            p_out = np.maximum(na_out * k_out * cl_out**2, CONC_FLOOR_MM**4)
            dg_nk = rt * np.log(p_in / p_out)
            nkcc_diss_w += float(np.sum(-j_nk * dg_nk * model.area[d][live]))

        if model.has_pump and model.i_cl >= 0 and model.kcc2[d] > 0.0:
            k_in = model.conc[model.i_k, live]
            cl_in = model.conc[model.i_cl, live]
            k_out = out[model.i_k, live]
            cl_out = out[model.i_cl, live]
            j_kcc = kcc2_flux(k_in, cl_in, k_out, cl_out, model.kcc2[d])
            p_in = np.maximum(k_in * cl_in, CONC_FLOOR_MM**2)
            p_out = np.maximum(k_out * cl_out, CONC_FLOOR_MM**2)
            dg_kcc = rt * np.log(p_in / p_out)
            kcc2_diss_w += float(np.sum(-j_kcc * dg_kcc * model.area[d][live]))

    # Gap junctions.
    gj_diss_w = 0.0
    pa, pb = model.tissue.pair_cells.T
    pairs_live = np.flatnonzero(live[pa] & live[pb])
    if model.config.gap_junctions.enabled and len(pairs_live):
        phi = model.phi_cell()
        dv_pair = phi[pa] - phi[pb]
        j_gj = model.gj_fluxes(dv_pair)[:, pairs_live]
        ca = np.maximum(model.conc[:, pa[pairs_live]], CONC_FLOOR_MM)
        cb = np.maximum(model.conc[:, pb[pairs_live]], CONC_FLOOR_MM)
        dmu_gj = rt * np.log(ca / cb) + model.z[:, None] * f * dv_pair[None, pairs_live]
        active_gj = (model.d_free[:, None] > 0.0) & (j_gj != 0.0)
        p_gj = np.where(active_gj, -j_gj * dmu_gj, 0.0)
        gj_diss_w = float(np.sum(p_gj * model.tissue.pair_area_m2[None, pairs_live]))

    # Tight junctions and wound shunt (Joule / GHK electrodiffusive dissipation).
    phi_ap = model.phi_bath("apical")
    phi_bl = model.phi_bath("basolateral")
    tj_diss_w = 0.0
    if model.tj_per_length > 0.0 and len(pairs_live):
        idx, w = model.pair_nodes
        dv_tj = (phi_ap[idx[pairs_live]] * w[pairs_live]).sum(axis=1) - (
            phi_bl[idx[pairs_live]] * w[pairs_live]
        ).sum(axis=1)
        if model.electrodiffusive_shunts:
            geom = model.tj_geom_per_length * model.tissue.pair_len_m[pairs_live]
            flux = model._bath_branch_ion_fluxes(geom, dv_tj, model.d_tj)
            c_ap = np.maximum(model.bath["apical"][:, None], CONC_FLOOR_MM)
            c_bl = np.maximum(model.bath["basolateral"][:, None], CONC_FLOOR_MM)
            dmu = rt * np.log(c_bl / c_ap) + model.z[:, None] * f * (-dv_tj[None, :])
            tj_diss_w = float(np.sum(np.where(model.d_tj[:, None] > 0.0, -flux * dmu, 0.0)))
        else:
            g_tj = model.tj_per_length * model.tissue.pair_len_m[pairs_live]
            tj_diss_w = float(np.sum(g_tj * dv_tj**2))

    shunt_diss_w = 0.0
    if model.wounded:
        if len(model.shunt_nodes):
            dv_sh = phi_ap[model.shunt_nodes] - phi_bl[model.shunt_nodes]
            if model.electrodiffusive_shunts:
                flux = model._bath_branch_ion_fluxes(model.shunt_geom, dv_sh, model.d_free)
                c_ap = np.maximum(model.bath["apical"][:, None], CONC_FLOOR_MM)
                c_bl = np.maximum(model.bath["basolateral"][:, None], CONC_FLOOR_MM)
                dmu = rt * np.log(c_bl / c_ap) + model.z[:, None] * f * (-dv_sh[None, :])
                shunt_diss_w += float(
                    np.sum(np.where(model.d_free[:, None] > 0.0, -flux * dmu, 0.0))
                )
            else:
                shunt_diss_w += float(np.sum(model.shunt_g * dv_sh**2))
        if len(model.shunt_fallback):
            cidx, cw = model.cell_nodes
            dead = model.shunt_fallback
            dv_fb = (phi_ap[cidx[dead]] * cw[dead]).sum(axis=1) - (
                phi_bl[cidx[dead]] * cw[dead]
            ).sum(axis=1)
            g_fb = model.shunt_sigma * model.tissue.area_m2[dead] / model.tissue.height_m
            shunt_diss_w += float(np.sum(g_fb * dv_fb**2))

    # Lateral bath sheet Joule dissipation.
    edges = model.grid_edges
    bath_diss_w = 0.0
    for d, phi_b in (("apical", phi_ap), ("basolateral", phi_bl)):
        dv_e = phi_b[edges[:, 0]] - phi_b[edges[:, 1]]
        bath_diss_w += float(model.sheet[d] * np.sum(dv_e**2))

    atp_power_in_w = float(atp_mol_s * (-dg_atp))
    total_diss_w = (
        mem_pass_w
        + nkcc_diss_w
        + kcc2_diss_w
        + pump_diss_w
        + gj_diss_w
        + tj_diss_w
        + shunt_diss_w
        + bath_diss_w
    )
    per_cell_atp_pw = (atp_power_in_w / n_live * 1e12) if n_live else 0.0
    per_cell_pass_pw = (mem_pass_w / n_live * 1e12) if n_live else 0.0
    sheet_atp_uW_cm2 = (atp_power_in_w / sheet_area_m2 * 100.0) if sheet_area_m2 > 0 else 0.0
    return EnergyBudget(
        n_live_cells=n_live,
        sheet_area_m2=sheet_area_m2,
        atp_hydrolysis_mol_s=atp_mol_s,
        atp_power_in_w=atp_power_in_w,
        pump_useful_work_w=pump_useful_w,
        pump_dissipation_w=pump_diss_w,
        membrane_passive_dissipation_w=mem_pass_w,
        nkcc_dissipation_w=nkcc_diss_w,
        gj_dissipation_w=gj_diss_w,
        tj_dissipation_w=tj_diss_w,
        shunt_dissipation_w=shunt_diss_w,
        bath_joule_dissipation_w=bath_diss_w,
        total_dissipation_w=total_diss_w,
        per_cell_atp_power_pw=per_cell_atp_pw,
        per_cell_passive_dissipation_pw=per_cell_pass_pw,
        sheet_atp_power_uW_cm2=sheet_atp_uW_cm2,
        atp_delta_g_j_per_mol=dg_atp,
        has_zero_bath_ion=has_zero_bath,
        kcc2_dissipation_w=kcc2_diss_w,
    )
