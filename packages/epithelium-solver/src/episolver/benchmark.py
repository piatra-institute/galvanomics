"""Track 3 3D scaling benchmark (SC1-SC2, docs/plan.md).

Measures wall-clock build time, per-step sparse Kirchhoff solve time, peak RSS memory,
and exact KCL/charge conservation across 100 -> 10,000-cell 3D epithelia and reference
3D polyhedral skin models. Each benchmark point runs in a fresh spawned process so
``ru_maxrss`` reflects the true isolated peak memory footprint of that problem size.
"""

from __future__ import annotations

import multiprocessing
import os
import platform
import resource
import sys
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import scipy
import yaml

from episolver.audit import Record
from episolver.geometry import build_tissue
from episolver.params import (
    BETSE_MAMMAL_D,
    BETSE_MAMMAL_NO_CA_IONS,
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
from episolver.skin import generate
from episolver.skin_physics import SkinModel, SkinRunConfig
from episolver.solver import Epithelium

PACKAGE_ROOT = Path(__file__).parents[2]
DEFAULT_RUNS = PACKAGE_ROOT / "runs"
DEFAULT_SIZES: tuple[tuple[int, int], ...] = (
    (10, 10),
    (20, 20),
    (30, 30),
    (50, 50),
    (100, 50),
    (100, 100),
)
NOTE = (
    "SC1-SC2 tolerances were fixed in docs/plan.md (Track 3 preregistration) before "
    "implementing or running the scaling benchmark. Machine-checked, not human-confirmed."
)


def _peak_rss_mb() -> float:
    """Process peak resident set size in MiB (macOS reports bytes, Linux reports KiB)."""
    rss = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if sys.platform == "darwin":
        return rss / (1024.0 * 1024.0)
    return rss / 1024.0


def build_epithelium_benchmark_config(cols: int, rows: int, radius_um: float = 12.0) -> RunConfig:
    """Construct a realistic polarized 3D epithelial sheet with central wound."""
    width_x = cols * radius_um * 1.75
    width_y = rows * radius_um * 1.55
    wound_r = max(2.0 * radius_um, 0.12 * min(width_x, width_y))
    return RunConfig(
        name=f"bench-{cols}x{rows}",
        description=f"3D scaling benchmark ({cols}x{rows} hex epithelium)",
        footprint=Footprint(kind="hex", cols=cols, rows=rows, radius_um=radius_um),
        height_um=20.0,
        wound=Wound(kind="circle", x_um=0.5 * width_x, y_um=0.5 * width_y, r_um=wound_r),
        ions=BETSE_MAMMAL_NO_CA_IONS,
        apical=Domain(
            base_d=dict(BETSE_MAMMAL_D),
            pump_alpha=0.0,
            channels=(
                ChannelSpec(type="NaLeak", max_d=1.5e-17),
                ChannelSpec(type="ClLeak", max_d=1.6e-16),
            ),
        ),
        basolateral=Domain(
            base_d=dict(BETSE_MAMMAL_D),
            pump_alpha=3.0e-7,
            nkcc_alpha=1.0e-7,
            channels=(ChannelSpec(type="KLeak", max_d=5.0e-16),),
        ),
        gap_junctions=GapJunctions(enabled=True, voltage_gated=True),
        tight_junctions=TightJunctions(resistance_ohm_cm2=2000.0),
        baths=Baths(
            apical_thickness_um=200.0,
            basal_thickness_um=200.0,
            spacing_um=2.0 * radius_um,
            margin_um=40.0,
        ),
        time=TimeSpec(init_dt_s=0.01, init_s=0.02, dt_s=0.01, sim_s=0.05, sample_s=0.05),
    )


def _bench_epithelium_worker(spec: tuple[int, int, int, float]) -> dict:
    cols, rows, n_steps, dt_s = spec
    tracemalloc.start()
    t0 = time.perf_counter()
    cfg = build_epithelium_benchmark_config(cols, rows)
    tissue = build_tissue(cfg)
    model = Epithelium(cfg, tissue)
    model.apply_wound()
    build_s = time.perf_counter() - t0

    step_times = []
    for _ in range(n_steps):
        ts = time.perf_counter()
        model.step(dt_s)
        step_times.append(time.perf_counter() - ts)

    tb = time.perf_counter()
    budget = model.energy_budget()
    budget_ms = (time.perf_counter() - tb) * 1e3
    _, peak_py_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    step_ms = [t * 1e3 for t in step_times]
    median_ms = float(np.median(step_ms))
    mean_ms = float(np.mean(step_ms))
    return {
        "cols": cols,
        "rows": rows,
        "n_cells": int(model.n),
        "n_live_cells": int(np.count_nonzero(model.alive)),
        "n_bath_nodes": int(model.grid.size),
        "matrix_size": int(model.n + 2 * model.grid.size),
        "build_s": float(build_s),
        "n_steps": n_steps,
        "dt_s": dt_s,
        "step_times_ms": step_ms,
        "mean_step_ms": mean_ms,
        "median_step_ms": median_ms,
        "projected_2s_run_s": float(median_ms / 1e3 * 200.0),
        "energy_budget_ms": float(budget_ms),
        "sheet_atp_power_uW_cm2": float(budget.sheet_atp_power_uW_cm2),
        "max_kcl_residual": float(model.diag.max_kcl_residual),
        "max_charge_error": float(model.diag.max_charge_error),
        "peak_rss_mb": _peak_rss_mb(),
        "tracemalloc_peak_mb": float(peak_py_bytes / (1024.0 * 1024.0)),
    }


def _bench_skin_worker(spec: tuple[str, int, float]) -> dict:
    cfg_path_str, n_steps, dt_s = spec
    cfg_path = Path(cfg_path_str)
    tracemalloc.start()
    t0 = time.perf_counter()
    cfg = SkinRunConfig.model_validate(yaml.safe_load(cfg_path.read_text()))
    skin = generate(cfg.skin)
    model = SkinModel(cfg, skin)
    model.apply_wound()
    build_s = time.perf_counter() - t0

    step_times = []
    for _ in range(n_steps):
        ts = time.perf_counter()
        model.step(dt_s)
        step_times.append(time.perf_counter() - ts)

    tb = time.perf_counter()
    budget = model.energy_budget()
    budget_ms = (time.perf_counter() - tb) * 1e3
    _, peak_py_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    step_ms = [t * 1e3 for t in step_times]
    median_ms = float(np.median(step_ms))
    mean_ms = float(np.mean(step_ms))
    return {
        "config": cfg_path.name,
        "n_cells": int(model.n),
        "n_live_cells": int(np.count_nonzero(model.alive)),
        "n_ecs_nodes": int(model.grid.size),
        "matrix_size": int(model.n + model.grid.size),
        "build_s": float(build_s),
        "n_steps": n_steps,
        "dt_s": dt_s,
        "step_times_ms": step_ms,
        "mean_step_ms": mean_ms,
        "median_step_ms": median_ms,
        "projected_2s_run_s": float(median_ms / 1e3 * 200.0),
        "mean_cg_iterations": float(model.diag.cg_iterations / max(n_steps, 1)),
        "max_cg_iterations": int(model.diag.max_cg_iterations),
        "energy_budget_ms": float(budget_ms),
        "sheet_atp_power_uW_cm2": float(budget.sheet_atp_power_uW_cm2),
        "max_kcl_residual": float(model.diag.max_kcl_residual),
        "max_charge_error": float(model.diag.max_charge_error),
        "peak_rss_mb": _peak_rss_mb(),
        "tracemalloc_peak_mb": float(peak_py_bytes / (1024.0 * 1024.0)),
    }


def _run_isolated(fn, arg):
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=1, mp_context=ctx, max_tasks_per_child=1) as pool:
        return pool.submit(fn, arg).result()


def run_scaling_benchmark(
    runs_dir: Path = DEFAULT_RUNS,
    sizes: tuple[tuple[int, int], ...] = DEFAULT_SIZES,
    n_steps: int = 5,
    dt_s: float = 0.01,
    include_skin: bool = True,
    isolated: bool = True,
) -> Path:
    """Run SC1-SC2 scaling benchmark and write ``runs/scaling-benchmark/result.json``."""
    rec = Record("scaling-benchmark", runs_dir)
    rec.data["note"] = NOTE
    rec.data["environment"] = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "cpu_count": os.cpu_count(),
    }

    epi_rows = []
    for cols, rows in sizes:
        arg = (cols, rows, n_steps, dt_s)
        row = (
            _run_isolated(_bench_epithelium_worker, arg)
            if isolated
            else _bench_epithelium_worker(arg)
        )
        epi_rows.append(row)

    ns = np.array([r["n_cells"] for r in epi_rows], dtype=float)
    ms = np.array([r["median_step_ms"] for r in epi_rows], dtype=float)
    if len(ns) >= 2:
        slope, intercept = np.polyfit(np.log(ns), np.log(ms), 1)
        pred = slope * np.log(ns) + intercept
        ss_res = float(np.sum((np.log(ms) - pred) ** 2))
        ss_tot = float(np.sum((np.log(ms) - np.mean(np.log(ms))) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    else:
        slope, r2 = float("nan"), float("nan")

    max_kcl_epi = max(r["max_kcl_residual"] for r in epi_rows)
    max_chg_epi = max(r["max_charge_error"] for r in epi_rows)
    max_rss_epi = max(r["peak_rss_mb"] for r in epi_rows)
    largest = epi_rows[-1]
    ok_sc1 = max_kcl_epi <= 1e-9 and max_chg_epi <= 1e-6 and max_rss_epi < 10_240.0
    rec.check(
        "SC1_epithelium_10k",
        ok_sc1,
        {
            "sizes": epi_rows,
            "scaling_exponent_beta": float(slope),
            "scaling_loglog_r2": float(r2),
            "largest_n_cells": largest["n_cells"],
            "largest_median_step_ms": largest["median_step_ms"],
            "largest_projected_2s_run_s": largest["projected_2s_run_s"],
            "max_peak_rss_mb": float(max_rss_epi),
            "max_kcl_residual": float(max_kcl_epi),
            "max_charge_error": float(max_chg_epi),
        },
        "all sizes complete with KCL <= 1e-9, charge <= 1e-6, and peak RSS < 10 GB",
        "3D Epithelium scaling across 100 -> 10,000 cells (wall-clock ms/step, beta, peak RSS)",
    )

    if include_skin:
        skin_cfgs = [
            PACKAGE_ROOT / "configs" / "skin-forearm.yaml",
            PACKAGE_ROOT / "configs" / "skin-mouse-wide.yaml",
        ]
        skin_rows = []
        for cfg_path in skin_cfgs:
            arg = (str(cfg_path), n_steps, dt_s)
            row = _run_isolated(_bench_skin_worker, arg) if isolated else _bench_skin_worker(arg)
            skin_rows.append(row)
        max_kcl_skin = max(r["max_kcl_residual"] for r in skin_rows)
        max_chg_skin = max(r["max_charge_error"] for r in skin_rows)
        ok_sc2 = max_kcl_skin <= 1e-9 and max_chg_skin <= 1e-6
        rec.check(
            "SC2_skin_polyhedral_reference",
            ok_sc2,
            {
                "models": skin_rows,
                "max_peak_rss_mb": float(max(r["peak_rss_mb"] for r in skin_rows)),
                "max_kcl_residual": float(max_kcl_skin),
                "max_charge_error": float(max_chg_skin),
            },
            "forearm and wide-block mouse skin complete with KCL <= 1e-9 and charge <= 1e-6",
            "3D polyhedral SkinModel throughput, CG/AMG iteration count, and peak RSS",
        )

    return rec.save()
