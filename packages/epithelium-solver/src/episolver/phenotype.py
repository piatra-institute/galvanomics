"""Saltatory interneuron migration comparator for in-silico assembloid rehearsal (Pașca Layer 2).

Translates 3D ``Epithelium`` bioelectric fields into discrete 3D saltatory migration tracks
anchored to Chen et al. 2024 (Nature) cortical interneuron baselines, while strictly separating:
- jump length (CaV1.2 / depolarization-coupled; Chen 2024 control 38.3 um vs TS 26.1 um),
- jump frequency (GABA_A / E_Cl - V_mem / KCC2-coupled; Bortone & Polleux 2009 Neuron),
- signed lateral displacement along a fixed coordinate axis (V_mem gradient steering kept
  strictly separate from extracellular E-field steering),
and always providing a prespecified bioelectric-off null comparator (``null_comparator_params``).

All outputs are in-silico rehearsal / design-test predictions, never experimental proof.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Literal

import numpy as np
from scipy.stats import ttest_ind

from episolver.channels import steady_open_fraction
from episolver.geometry import UM
from episolver.solver import Epithelium


@dataclass(frozen=True)
class SaltationParams:
    """Parameters of the discrete 3D saltatory migration model."""

    base_jump_length_um: float = 38.3
    jump_length_sd_um: float = 5.5
    base_jump_freq_per_h: float = 0.44
    min_jump_length_um: float = 12.0
    min_jump_freq_per_h: float = 0.12
    max_jump_freq_per_h: float = 2.0
    v_ref_mv: float = -45.0
    cav12_depol_length_coeff: float = 0.45
    cav12_ts_shift_mv: float = 0.0
    cav12_channel_name: Literal["none", "CaV1p2_WT", "CaV1p2_TS"] = "none"
    cav12_open_length_gain: float = 110.0
    gaba_ecl_freq_coeff: float = 0.012
    vmem_bias_gain: float = 0.15
    efield_bias_gain: float = 0.0
    pause_jitter_um: float = 4.0
    kernel_sigma_um: float = 22.0


def null_comparator_params(params: SaltationParams) -> SaltationParams:
    """Return the prespecified zero-bioelectric-input directional null comparator."""
    return replace(params, vmem_bias_gain=0.0, efield_bias_gain=0.0)


@dataclass(frozen=True)
class SheetBioelectricField:
    """Real 3D bioelectric observables extracted from an ``Epithelium`` state."""

    centres_um: np.ndarray
    vmem_mv: np.ndarray
    cl_in_mm: np.ndarray
    cl_out_mm: float
    e_cl_mv: np.ndarray
    efield_x_v_per_m: np.ndarray
    x_mid_um: float
    x_min_um: float
    x_max_um: float

    def _smoothed_at(self, x_um: float, sigma_um: float) -> tuple[float, float, float]:
        x = self.centres_um[:, 0]
        w = np.exp(-0.5 * ((x - x_um) / sigma_um) ** 2)
        w_sum = float(np.sum(w))
        if w_sum <= 0.0:
            idx = int(np.argmin(np.abs(x - x_um)))
            return (
                float(self.vmem_mv[idx]),
                float(self.e_cl_mv[idx]),
                float(self.efield_x_v_per_m[idx]),
            )
        w = w / w_sum
        return (
            float(np.dot(w, self.vmem_mv)),
            float(np.dot(w, self.e_cl_mv)),
            float(np.dot(w, self.efield_x_v_per_m)),
        )

    def sample_at(
        self, x_um: float, sigma_um: float = 22.0
    ) -> tuple[float, float, float, float]:
        """Return ``(vmem_mv, grad_vmem_mv_per_100um, e_cl_mv, efield_x_v_per_m)`` at ``x_um``."""
        x_clamped = float(np.clip(x_um, self.x_min_um, self.x_max_um))
        v0, ecl0, ex0 = self._smoothed_at(x_clamped, sigma_um)
        dx = 5.0
        vp, _, _ = self._smoothed_at(min(self.x_max_um, x_clamped + dx), sigma_um)
        vm, _, _ = self._smoothed_at(max(self.x_min_um, x_clamped - dx), sigma_um)
        span = min(self.x_max_um, x_clamped + dx) - max(self.x_min_um, x_clamped - dx)
        grad_mv_per_100um = ((vp - vm) / span * 100.0) if span > 1e-6 else 0.0
        return v0, float(grad_mv_per_100um), ecl0, ex0


def extract_sheet_field(model: Epithelium) -> SheetBioelectricField:
    """Extract cell-level V_mem, [Cl-]i, Nernst E_Cl, and apical E_x from an ``Epithelium``."""
    live = model.alive
    centres = model.tissue.centres_um[live].copy()
    vmem_mv = (model.vmem("apical")[live] * 1e3).copy()
    rt_over_f_mv = (
        model.const.gas_constant * model.const.temperature_k / model.const.faraday * 1e3
    )
    if model.i_cl >= 0:
        cl_in = np.maximum(model.conc[model.i_cl, live], 1.0e-6)
        cl_out = max(float(model.bath["apical"][model.i_cl]), 1.0e-6)
        # For monovalent anion (z = -1): E_Cl = (RT/F) * ln([Cl-]_in / [Cl-]_out).
        e_cl_mv = rt_over_f_mv * np.log(cl_in / cl_out)
    else:
        cl_in = np.full(len(centres), 30.0)
        cl_out = 131.34
        e_cl_mv = rt_over_f_mv * np.log(cl_in / cl_out)

    phi_ap = model.phi_bath("apical").reshape(model.grid.ny, model.grid.nx)
    spacing_m = model.grid.spacing_um * UM
    _, gx = np.gradient(phi_ap, spacing_m, spacing_m)
    ex_grid = (-gx).ravel()
    idx, w = model.cell_nodes
    efield_x = (ex_grid[idx[live]] * w[live]).sum(axis=1)

    x_min = float(centres[:, 0].min())
    x_max = float(centres[:, 0].max())
    return SheetBioelectricField(
        centres_um=centres,
        vmem_mv=vmem_mv,
        cl_in_mm=cl_in,
        cl_out_mm=cl_out,
        e_cl_mv=e_cl_mv,
        efield_x_v_per_m=efield_x,
        x_mid_um=0.5 * (x_min + x_max),
        x_min_um=x_min,
        x_max_um=x_max,
    )


def _sample_vmf_cos_theta(rng: np.random.Generator, kappa: float) -> float:
    """Exact inverse-CDF sample of cos(theta) on S^2 for von Mises-Fisher concentration kappa."""
    u = float(rng.random())
    if kappa < 1.0e-8:
        return 2.0 * u - 1.0
    # Numerically stable form avoiding underflow for large kappa.
    exp_neg2k = float(np.exp(-2.0 * kappa))
    return float(1.0 + np.log(u + (1.0 - u) * exp_neg2k) / kappa)


@dataclass(frozen=True)
class SaltationCohortResult:
    """Cohort-level saltatory migration summary plus full 3D sampled trajectories."""

    n_cells: int
    duration_h: float
    sample_min: float
    tracks_um: np.ndarray  # shape [n_cells, n_frames, 3]
    signed_dx_um: np.ndarray  # shape [n_cells]
    net_displacement_um: np.ndarray  # shape [n_cells]
    path_length_um: np.ndarray  # shape [n_cells]
    mean_signed_dx_um: float
    sd_signed_dx_um: float
    mean_net_displacement_um: float
    mean_path_length_um: float
    mean_jump_length_um: float
    mean_jump_freq_per_h: float
    mean_vmem_mv: float
    mean_cl_in_mm: float
    mean_e_cl_mv: float

    def to_summary_dict(self) -> dict[str, float | int]:
        return {
            "n_cells": self.n_cells,
            "duration_h": self.duration_h,
            "sample_min": self.sample_min,
            "mean_signed_dx_um": self.mean_signed_dx_um,
            "sd_signed_dx_um": self.sd_signed_dx_um,
            "mean_net_displacement_um": self.mean_net_displacement_um,
            "mean_path_length_um": self.mean_path_length_um,
            "mean_jump_length_um": self.mean_jump_length_um,
            "mean_jump_freq_per_h": self.mean_jump_freq_per_h,
            "mean_vmem_mv": self.mean_vmem_mv,
            "mean_cl_in_mm": self.mean_cl_in_mm,
            "mean_e_cl_mv": self.mean_e_cl_mv,
        }


def _mean_jump_length_um(v_mv: float, params: SaltationParams) -> float:
    """Compute mean jump length from either CaV1p2 Hodgkin-Huxley gating or linear depol."""
    if params.cav12_channel_name != "none":
        p_open = float(steady_open_fraction(params.cav12_channel_name, v_mv))
        return max(
            params.min_jump_length_um,
            params.base_jump_length_um - params.cav12_open_length_gain * p_open,
        )
    v_eff = v_mv + params.cav12_ts_shift_mv
    depol_above_ref = max(v_eff - params.v_ref_mv, 0.0)
    return max(
        params.min_jump_length_um,
        params.base_jump_length_um - params.cav12_depol_length_coeff * depol_above_ref,
    )


def simulate_saltatory_cohort(
    field: SheetBioelectricField,
    params: SaltationParams,
    *,
    n_cells: int = 40,
    duration_h: float = 12.0,
    sample_min: float = 30.0,
    seed: int = 20261208,
) -> SaltationCohortResult:
    """Simulate ``n_cells`` 3D saltatory migration tracks over ``duration_h`` hours."""
    return simulate_closed_loop_cohort(
        ((0.0, field),),
        params,
        n_cells=n_cells,
        duration_h=duration_h,
        sample_min=sample_min,
        seed=seed,
    )


def _select_field_at_fraction(
    schedule: Sequence[tuple[float, SheetBioelectricField]],
    frac: float,
) -> SheetBioelectricField:
    """Select the active field for normalized observation time ``frac`` in [0, 1]."""
    if len(schedule) == 1:
        return schedule[0][1]
    t0 = schedule[0][0]
    t1 = schedule[-1][0]
    if t1 <= t0:
        return schedule[-1][1]
    t_query = t0 + np.clip(frac, 0.0, 1.0) * (t1 - t0)
    chosen = schedule[0][1]
    for t_snap, fld in schedule:
        if t_snap <= t_query + 1e-12:
            chosen = fld
        else:
            break
    return chosen


def simulate_closed_loop_cohort(
    field_schedule: Sequence[tuple[float, SheetBioelectricField]],
    params: SaltationParams,
    *,
    n_cells: int = 40,
    duration_h: float = 12.0,
    sample_min: float = 30.0,
    seed: int = 20261208,
) -> SaltationCohortResult:
    """Simulate ``n_cells`` 3D tracks coupled to a time-varying sequence of 3D bioelectric fields.

    ``field_schedule`` is a non-empty ascending sequence of ``(time_key, SheetBioelectricField)``
    snapshots mapped across ``[0, duration_h]`` so moving cells experience live boundary
    establishment, cue release, fuel exhaustion, or Kir2.1 persistent memory.
    """
    if not field_schedule:
        raise ValueError("field_schedule must be non-empty")
    if n_cells < 2:
        raise ValueError("n_cells must be >= 2")
    dt_h = sample_min / 60.0
    n_steps = int(round(duration_h / dt_h))
    rng = np.random.default_rng(seed)

    first_field = field_schedule[0][1]
    tracks = np.zeros((n_cells, n_steps + 1, 3), dtype=float)
    init_offsets = np.linspace(-25.0, 25.0, n_cells)
    tracks[:, 0, 0] = first_field.x_mid_um + init_offsets
    tracks[:, 0, 1] = rng.uniform(-20.0, 20.0, size=n_cells)
    tracks[:, 0, 2] = 0.0

    jump_lengths: list[float] = []
    jump_counts = np.zeros(n_cells, dtype=int)

    for cell in range(n_cells):
        pos = tracks[cell, 0].copy()
        for step in range(1, n_steps + 1):
            active_field = _select_field_at_fraction(field_schedule, (step - 0.5) / n_steps)
            v_mv, grad_v, e_cl_mv, ex_v_m = active_field.sample_at(pos[0], params.kernel_sigma_um)
            rate_h = float(
                np.clip(
                    params.base_jump_freq_per_h
                    + params.gaba_ecl_freq_coeff * (e_cl_mv - v_mv),
                    params.min_jump_freq_per_h,
                    params.max_jump_freq_per_h,
                )
            )
            p_jump = 1.0 - float(np.exp(-rate_h * dt_h))
            if float(rng.random()) < p_jump:
                mu_len = _mean_jump_length_um(v_mv, params)
                step_len = max(
                    0.5 * params.min_jump_length_um,
                    float(rng.normal(mu_len, params.jump_length_sd_um)),
                )
                drive = params.vmem_bias_gain * grad_v + params.efield_bias_gain * ex_v_m
                cos_t = _sample_vmf_cos_theta(rng, abs(drive))
                if drive < 0.0:
                    cos_t = -cos_t
                sin_t = float(np.sqrt(max(0.0, 1.0 - cos_t * cos_t)))
                phi = float(rng.uniform(0.0, 2.0 * np.pi))
                delta = np.array(
                    [
                        step_len * cos_t,
                        step_len * sin_t * np.cos(phi),
                        step_len * sin_t * np.sin(phi),
                    ],
                    dtype=float,
                )
                pos = pos + delta
                jump_lengths.append(step_len)
                jump_counts[cell] += 1
            else:
                pos = pos + rng.normal(0.0, params.pause_jitter_um, size=3)
            tracks[cell, step] = pos

    signed_dx = tracks[:, -1, 0] - tracks[:, 0, 0]
    net_disp = np.linalg.norm(tracks[:, -1] - tracks[:, 0], axis=1)
    seg_lens = np.linalg.norm(np.diff(tracks, axis=1), axis=2)
    path_len = seg_lens.sum(axis=1)
    final_field = field_schedule[-1][1]

    return SaltationCohortResult(
        n_cells=n_cells,
        duration_h=duration_h,
        sample_min=sample_min,
        tracks_um=tracks,
        signed_dx_um=signed_dx,
        net_displacement_um=net_disp,
        path_length_um=path_len,
        mean_signed_dx_um=float(np.mean(signed_dx)),
        sd_signed_dx_um=float(np.std(signed_dx, ddof=1)),
        mean_net_displacement_um=float(np.mean(net_disp)),
        mean_path_length_um=float(np.mean(path_len)),
        mean_jump_length_um=float(np.mean(jump_lengths)) if jump_lengths else 0.0,
        mean_jump_freq_per_h=float(np.mean(jump_counts) / duration_h),
        mean_vmem_mv=float(np.mean(final_field.vmem_mv)),
        mean_cl_in_mm=float(np.mean(final_field.cl_in_mm)),
        mean_e_cl_mv=float(np.mean(final_field.e_cl_mv)),
    )


def reversal_summary(
    fwd: SaltationCohortResult,
    mir: SaltationCohortResult,
    unif: SaltationCohortResult,
) -> dict[str, float]:
    """Compute signed reversal contrast R = (m+ - m-)/2 and unsigned shift S."""
    m_plus = fwd.mean_signed_dx_um
    m_minus = mir.mean_signed_dx_um
    m_zero = unif.mean_signed_dx_um
    t_stat, p_val = ttest_ind(fwd.signed_dx_um, mir.signed_dx_um, equal_var=False)
    return {
        "m_plus_um": float(m_plus),
        "m_minus_um": float(m_minus),
        "m_zero_um": float(m_zero),
        "reversal_contrast_r_um": float(0.5 * (m_plus - m_minus)),
        "unsigned_shift_s_um": float(0.5 * (m_plus + m_minus) - m_zero),
        "welch_t_fwd_vs_mir": float(t_stat),
        "welch_p_fwd_vs_mir": float(p_val),
    }


def compare_reversal_vs_null(
    coupled_fwd: SaltationCohortResult,
    coupled_mir: SaltationCohortResult,
    null_fwd: SaltationCohortResult,
    null_mir: SaltationCohortResult,
) -> dict[str, float]:
    """Welch t-test comparing per-specimen signed reversal contrast against the null comparator."""
    n = min(
        len(coupled_fwd.signed_dx_um),
        len(coupled_mir.signed_dx_um),
        len(null_fwd.signed_dx_um),
        len(null_mir.signed_dx_um),
    )
    r_coupled_vec = 0.5 * (coupled_fwd.signed_dx_um[:n] - coupled_mir.signed_dx_um[:n])
    r_null_vec = 0.5 * (null_fwd.signed_dx_um[:n] - null_mir.signed_dx_um[:n])
    t_stat, p_val = ttest_ind(r_coupled_vec, r_null_vec, equal_var=False)
    return {
        "r_coupled_mean_um": float(np.mean(r_coupled_vec)),
        "r_null_mean_um": float(np.mean(r_null_vec)),
        "delta_r_um": float(np.mean(r_coupled_vec) - np.mean(r_null_vec)),
        "welch_t_vs_null": float(t_stat),
        "welch_p_vs_null": float(p_val),
    }
