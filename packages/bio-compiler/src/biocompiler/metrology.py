"""Layer 3 metrology models: FLIM voltage dyes, vibrating probes, BFI, and imaging cadence.

All primary-source calibration parameters carry explicit citations:
  - FLIM VoltageFluor calibration: Lazzari-Dean, Gest & Miller 2019 (eLife 44522, Fig. 2)
  - Vibrating probe standoff: Reid et al. 2005 (PMC1459277) & Vieira et al. 2011 (PMC3045448)
  - Kelvin probe BFI: Nuccitelli et al. 2008 (PMC3086402), wrapped from ``episolver.instrument``
  - 3D assembloid cadence: Weidman et al. 2026 (Front. Cell Dev. Biol. 2026)
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from biocompiler.ir import InstrumentModel


@dataclass(frozen=True)
class FlimCalibration:
    """Linear lifetime-to-voltage calibration tau = b_ns + (m_ps_per_mv / 1000) * V_mV."""

    cell_line: str
    slope_ps_per_mv: float
    intercept_0mv_ns: float
    within_cell_rmsd_mv: float
    between_cell_rmsd_mv: float
    acquisition_s: float = 15.0
    source: str = "Lazzari-Dean, Gest & Miller 2019 (eLife 44522, Fig. 2)"

    def lifetime_to_mv(self, tau_ns: float) -> float:
        return (tau_ns - self.intercept_0mv_ns) * 1000.0 / self.slope_ps_per_mv

    def mv_to_lifetime_ns(self, v_mv: float) -> float:
        return self.intercept_0mv_ns + (self.slope_ps_per_mv * v_mv) / 1000.0


FLIM_HEK293T = FlimCalibration(
    cell_line="HEK293T",
    slope_ps_per_mv=3.50,
    intercept_0mv_ns=1.77,
    within_cell_rmsd_mv=3.5,
    between_cell_rmsd_mv=19.0,
)
FLIM_MCF7 = FlimCalibration(
    cell_line="MCF-7",
    slope_ps_per_mv=3.07,
    intercept_0mv_ns=1.87,
    within_cell_rmsd_mv=3.5,
    between_cell_rmsd_mv=19.0,
)

# Standard InstrumentModel presets for Layer 4 contracts and Phase 3 OED.
EXACT_SOLVER_VMEM = InstrumentModel(
    name="exact_solver_vmem",
    kind="exact_solver",
    quantity="transmembrane_voltage",
    unit="mV",
    local_error_halfwidth=0.0,
    shared_offset_bound=0.0,
    setup_cost_s=0.0,
    acquisition_cost_s=0.0,
    source="episolver numerical state",
)

PATCH_CLAMP_VMEM = InstrumentModel(
    name="patch_clamp_vmem",
    kind="patch_clamp",
    quantity="transmembrane_voltage",
    unit="mV",
    local_error_halfwidth=0.5,
    shared_offset_bound=0.5,
    cadence_s=1e-4,
    setup_cost_s=300.0,
    acquisition_cost_s=10.0,
    qc_survival_rate=0.65,
    source="Whole-cell current clamp (Landry 2023: 23/32 cells linked to morphology)",
)

FLIM_OPTICAL_ANCHORED = InstrumentModel(
    name="flim_hek293t_anchored",
    kind="flim_voltage_dye",
    quantity="transmembrane_voltage",
    unit="mV",
    local_error_halfwidth=3.5,
    shared_offset_bound=19.0,
    cadence_s=15.0,
    setup_cost_s=60.0,
    acquisition_cost_s=15.0,
    qc_survival_rate=0.90,
    source="Lazzari-Dean 2019 (eLife 44522): 3.5 mV within-cell, 19 mV between-cell RMSD",
)

FLIM_OPTICAL_RELATIVE = InstrumentModel(
    name="flim_relative_unanchored",
    kind="flim_voltage_dye",
    quantity="transmembrane_voltage",
    unit="mV",
    local_error_halfwidth=0.25,
    shared_offset_bound=None,
    cadence_s=15.0,
    setup_cost_s=60.0,
    acquisition_cost_s=15.0,
    qc_survival_rate=0.90,
    source="Relative optical voltage mapping with unknown common zero offset",
)

VIBRATING_PROBE_CORNEA = InstrumentModel(
    name="vibrating_probe_cornea",
    kind="vibrating_probe",
    quantity="wound_current_change_pct",
    unit="%",
    local_error_halfwidth=5.0,
    shared_offset_bound=0.0,
    cadence_s=1.0,
    setup_cost_s=1200.0,
    acquisition_cost_s=300.0,
    qc_survival_rate=0.85,
    source="Reid et al. 2005 (PMC1459277): 3 um platinum-black tip ~50 um above wound edge",
)


def hemispherical_probe_current_uA_cm2(
    total_wound_current_a: float,
    wound_radius_um: float,
    probe_standoff_um: float = 50.0,
) -> float:
    """Hemispherical 3D dilution estimate J = I / (2 pi r_eff^2) [uA/cm^2] in open tear bath."""
    if wound_radius_um <= 0.0 or probe_standoff_um < 0.0:
        raise ValueError("wound_radius_um must be > 0 and probe_standoff_um >= 0")
    r_eff_cm = (wound_radius_um + probe_standoff_um) * 1e-4
    area_cm2 = 2.0 * np.pi * r_eff_cm**2
    return float((total_wound_current_a * 1e6) / area_cm2)


def polyline_length_3d(points_um: np.ndarray) -> float:
    """Exact Euclidean 3D polyline length [um] for ordered coordinates [T, 3]."""
    pts = np.asarray(points_um, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 3 or len(pts) < 2:
        raise ValueError("points_um must have shape [T, 3] with T >= 2")
    if not np.all(np.isfinite(pts)):
        raise ValueError("points_um must be finite")
    diffs = np.diff(pts, axis=0)
    return float(np.sum(np.linalg.norm(diffs, axis=1)))


def decimate_track_cadence(points_um: np.ndarray, stride: int) -> dict[str, float]:
    """Subsample a 3D trajectory keeping every ``stride``-th frame plus exact final endpoint.

    Mirrors the Weidman 2026 cadence audit: endpoint net displacement is invariant while
    observed path length shrinks by the triangle inequality.
    """
    if stride < 1:
        raise ValueError("stride must be >= 1")
    pts = np.asarray(points_um, dtype=float)
    orig_len = polyline_length_3d(pts)
    net_disp = float(np.linalg.norm(pts[-1] - pts[0]))
    indices = list(range(0, len(pts), stride))
    if indices[-1] != len(pts) - 1:
        indices.append(len(pts) - 1)
    sub = pts[indices]
    sub_len = polyline_length_3d(sub)
    sub_disp = float(np.linalg.norm(sub[-1] - sub[0]))
    loss_pct = (1.0 - sub_len / orig_len) * 100.0 if orig_len > 0.0 else 0.0
    return {
        "stride": float(stride),
        "n_points_orig": float(len(pts)),
        "n_points_sub": float(len(sub)),
        "orig_path_um": orig_len,
        "sub_path_um": sub_len,
        "path_loss_pct": loss_pct,
        "net_displacement_um": net_disp,
        "displacement_diff_um": abs(sub_disp - net_disp),
    }
