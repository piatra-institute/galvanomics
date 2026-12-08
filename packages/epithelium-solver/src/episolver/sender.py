"""Finite-fuel synthetic cue sender for 3D epithelial sheets (Adamala Layer 0).

Models a characterized local synthetic cell / chemical sender driving a spatial conductance
modulation across a coupled ``Epithelium`` sheet, with:
- finite cargo/fuel depletion (``fuel_decay_rate_s``) distinguishing sender exhaustion from
  recipient non-response,
- explicit cue switch-off (``cue_off_s``) separating *establish* vs. *maintain* vs. *persist*,
- matched spatial arm geometries (``forward``, ``mirrored``, ``uniform``, ``off``) sharing
  identical whole-sheet cue dose between ``forward``, ``mirrored``, and ``uniform``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

from episolver.solver import Epithelium, Frame

SenderMode = Literal["forward", "mirrored", "uniform", "off"]


@dataclass(frozen=True)
class SenderSpec:
    """Immutable specification of a synthetic spatial cue source."""

    mode: SenderMode = "forward"
    target_domain: str = "apical"
    target_channel: str = "NaLeak"
    base_scale: float = 1.0
    max_fold: float = 8.0
    fuel_initial: float = 1.0
    fuel_decay_rate_s: float = 0.0
    cue_off_s: float | None = None
    latency_s: float = 0.0
    transition_width_um: float = 12.0
    erase_window_s: tuple[float, float] | None = None
    erase_scale: float = 0.05
    erase_channel: str | None = None


@dataclass(frozen=True)
class SenderSample:
    """Instantaneous telemetry for sender fuel and tissue bioelectric boundary response."""

    time_s: float
    active_fraction: float
    fuel_remaining: float
    mean_scale: float
    left_mean_mv: float
    right_mean_mv: float
    step_mv: float
    sheet_mean_mv: float
    sheet_atp_power_uW_cm2: float

    def to_dict(self) -> dict[str, float]:
        return {
            "time_s": self.time_s,
            "active_fraction": self.active_fraction,
            "fuel_remaining": self.fuel_remaining,
            "mean_scale": self.mean_scale,
            "left_mean_mv": self.left_mean_mv,
            "right_mean_mv": self.right_mean_mv,
            "step_mv": self.step_mv,
            "sheet_mean_mv": self.sheet_mean_mv,
            "sheet_atp_power_uW_cm2": self.sheet_atp_power_uW_cm2,
        }


def sheet_boundary_metrics(
    centres_um: np.ndarray,
    vmem_mv: np.ndarray,
    alive: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute left/right half means and midline step along the fixed x-axis."""
    mask = np.ones(len(centres_um), dtype=bool) if alive is None else np.asarray(alive, dtype=bool)
    x = centres_um[:, 0]
    x_mid = 0.5 * (float(x.min()) + float(x.max()))
    left = mask & (x < x_mid)
    right = mask & (x > x_mid)
    left_mean = float(np.mean(vmem_mv[left])) if np.any(left) else float("nan")
    right_mean = float(np.mean(vmem_mv[right])) if np.any(right) else float("nan")
    sheet_mean = float(np.mean(vmem_mv[mask])) if np.any(mask) else float("nan")
    return {
        "x_mid_um": x_mid,
        "left_mean_mv": left_mean,
        "right_mean_mv": right_mean,
        "step_mv": right_mean - left_mean,
        "sheet_mean_mv": sheet_mean,
    }


def x_binned_profile(
    centres_um: np.ndarray,
    values: np.ndarray,
    n_bins: int = 8,
    alive: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Bin per-cell scalar values evenly along the fixed x-axis into ``n_bins`` sites.

    Returns ``(bin_centres_um, bin_means)``.
    """
    if n_bins < 2:
        raise ValueError("n_bins must be >= 2")
    mask = np.ones(len(centres_um), dtype=bool) if alive is None else np.asarray(alive, dtype=bool)
    x = centres_um[mask, 0]
    y = values[mask]
    x_min, x_max = float(x.min()), float(x.max())
    edges = np.linspace(x_min, x_max, n_bins + 1)
    centres = 0.5 * (edges[:-1] + edges[1:])
    means = np.empty(n_bins, dtype=float)
    for idx in range(n_bins):
        if idx == n_bins - 1:
            in_bin = (x >= edges[idx]) & (x <= edges[idx + 1])
        else:
            in_bin = (x >= edges[idx]) & (x < edges[idx + 1])
        if np.any(in_bin):
            means[idx] = float(np.mean(y[in_bin]))
        else:
            nearest = int(np.argmin(np.abs(x - centres[idx])))
            means[idx] = float(y[nearest])
    return centres, means


class SyntheticSender:
    """Spatial cue controller coupling a finite-fuel synthetic sender onto an ``Epithelium``."""

    def __init__(self, spec: SenderSpec, centres_um: np.ndarray) -> None:
        if spec.transition_width_um <= 0.0:
            raise ValueError("transition_width_um must be positive")
        if spec.base_scale < 0.0 or spec.max_fold < 0.0:
            raise ValueError("base_scale and max_fold must be non-negative")
        if spec.fuel_decay_rate_s < 0.0:
            raise ValueError("fuel_decay_rate_s must be non-negative")
        self.spec = spec
        x = np.asarray(centres_um[:, 0], dtype=float)
        self.x_mid_um = 0.5 * (float(x.min()) + float(x.max()))
        if spec.mode == "off":
            w = np.zeros_like(x)
        elif spec.mode == "uniform":
            w = np.full_like(x, 0.5)
        elif spec.mode == "forward":
            z = np.clip((x - self.x_mid_um) / spec.transition_width_um, -60.0, 60.0)
            w = 1.0 / (1.0 + np.exp(-z))
        elif spec.mode == "mirrored":
            z = np.clip((self.x_mid_um - x) / spec.transition_width_um, -60.0, 60.0)
            w = 1.0 / (1.0 + np.exp(-z))
        else:
            raise ValueError(f"unknown sender mode {spec.mode!r}")
        self.spatial_weights = w

    def fuel_remaining(self, time_s: float) -> float:
        spec = self.spec
        if spec.mode == "off" or spec.fuel_initial <= 0.0:
            return 0.0
        if time_s < spec.latency_s:
            return float(spec.fuel_initial)
        t_end = min(time_s, spec.cue_off_s) if spec.cue_off_s is not None else time_s
        elapsed = max(t_end - spec.latency_s, 0.0)
        if spec.fuel_decay_rate_s == 0.0:
            return float(spec.fuel_initial)
        return float(spec.fuel_initial * np.exp(-spec.fuel_decay_rate_s * elapsed))

    def active_fraction(self, time_s: float) -> float:
        spec = self.spec
        if spec.mode == "off" or time_s < spec.latency_s:
            return 0.0
        if spec.cue_off_s is not None and time_s >= spec.cue_off_s:
            return 0.0
        return float(min(1.0, max(0.0, self.fuel_remaining(time_s))))

    def channel_scale(self, time_s: float) -> np.ndarray:
        spec = self.spec
        if spec.erase_window_s is not None and spec.erase_channel is None:
            t_lo, t_hi = spec.erase_window_s
            if t_lo <= time_s < t_hi:
                return np.full_like(self.spatial_weights, spec.erase_scale)
        act = self.active_fraction(time_s)
        return spec.base_scale + (spec.max_fold - spec.base_scale) * act * self.spatial_weights

    def apply(self, model: Epithelium, time_s: float) -> np.ndarray:
        scale = self.channel_scale(time_s)
        model.set_channel_scale(self.spec.target_domain, self.spec.target_channel, scale)
        if self.spec.erase_window_s is not None and self.spec.erase_channel is not None:
            t_lo, t_hi = self.spec.erase_window_s
            er_val = self.spec.erase_scale if (t_lo <= time_s < t_hi) else 1.0
            for dom in ("apical", "basolateral"):
                model.set_channel_scale(dom, self.spec.erase_channel, er_val)
        return scale

    def sample(self, model: Epithelium, time_s: float | None = None) -> SenderSample:
        t = model.time_s if time_s is None else time_s
        scale = self.channel_scale(t)
        v_mv = model.vmem("apical") * 1e3
        metrics = sheet_boundary_metrics(model.tissue.centres_um, v_mv, model.alive)
        eb = model.energy_budget()
        return SenderSample(
            time_s=float(t),
            active_fraction=self.active_fraction(t),
            fuel_remaining=self.fuel_remaining(t),
            mean_scale=float(np.mean(scale[model.alive])),
            left_mean_mv=metrics["left_mean_mv"],
            right_mean_mv=metrics["right_mean_mv"],
            step_mv=metrics["step_mv"],
            sheet_mean_mv=metrics["sheet_mean_mv"],
            sheet_atp_power_uW_cm2=eb.sheet_atp_power_uW_cm2,
        )


def run_with_sender(
    model: Epithelium,
    sender: SyntheticSender,
    *,
    init_s: float = 2.0,
    init_dt_s: float = 5.0e-3,
    sim_s: float = 3.0,
    dt_s: float = 2.0e-3,
    sample_s: float = 0.1,
) -> tuple[list[Frame], list[SenderSample]]:
    """Equilibrate ``model`` at baseline, then step under ``sender`` modulation.

    Returns ``(frames, sender_samples)`` aligned 1-to-1 in time starting at ``t = 0.0``.
    """
    if init_s > 0.0:
        model.set_channel_scale(
            sender.spec.target_domain, sender.spec.target_channel, sender.spec.base_scale
        )
        n_init = int(round(init_s / init_dt_s))
        for _ in range(n_init):
            model.step(init_dt_s)
    model.time_s = 0.0
    frames = [model.snapshot()]
    samples = [sender.sample(model, 0.0)]

    steps = int(round(sim_s / dt_s))
    every = max(int(round(sample_s / dt_s)), 1)
    for s in range(1, steps + 1):
        sender.apply(model, model.time_s)
        model.step(dt_s)
        if s % every == 0 or s == steps:
            frames.append(model.snapshot())
            samples.append(sender.sample(model, model.time_s))
    return frames, samples
