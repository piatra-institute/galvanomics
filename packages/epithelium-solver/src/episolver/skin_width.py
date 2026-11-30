"""Width-conditioned BFI predictions for the unknown experimental wound gap.

The grid and observables are fixed before execution in ``docs/plan.md``. Every width is
reported; none is selected by proximity to the held-out amiloride reduction or absolute field.
A future experiment with a measured gap width selects the corresponding conditional prediction.
"""

from __future__ import annotations

import hashlib
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from episolver.audit import Record
from episolver.instrument import (
    BFI,
    bfi_scan_summary,
    skin_boxcar_scan,
)
from episolver.skin_amiloride import CONFIG, config, field_beneath_corneum
from episolver.skin_audit import _simulate, battery_mv
from episolver.skin_physics import SkinRunConfig

RUNS = Path(__file__).parents[2] / "runs"
WIDTHS_UM = (40.0, 120.0, 240.0, 400.0, 800.0)
EDGE_SCAN_OFFSETS_UM = np.arange(0.0, 401.0, 20.0)
VARIANTS = ("unblocked", "primary")
NOTE = (
    "Width grid, edge-referenced scan, BFI response and no-selection rule were fixed in "
    "docs/plan.md before this run. This is a conditional sensitivity study, not a new "
    "held-out verdict: the 2008 wound gap width was not reported. Original H1 is unchanged."
)


def width_config(variant: str, top_width_um: float) -> SkinRunConfig:
    """Change only the wound width, preserving the default 0.4 bottom/top aspect ratio."""
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}")
    if top_width_um not in WIDTHS_UM:
        raise ValueError(f"width must be one of the preregistered values {WIDTHS_UM}")
    base = config(variant)
    wound = base.skin.wound.model_copy(
        update={
            "top_width_um": float(top_width_um),
            "bottom_width_um": float(0.4 * top_width_um),
        }
    )
    name = f"skin-mouse-w{top_width_um:g}-{variant}"
    return base.model_copy(
        update={
            "name": name,
            "skin": base.skin.model_copy(update={"wound": wound}),
        }
    )


def edge_scan_x_um(top_width_um: float, wound_x_um: float = 0.0) -> np.ndarray:
    """Analysis scan positions on the right, referenced to the surface wound edge."""
    return wound_x_um + 0.5 * top_width_um + EDGE_SCAN_OFFSETS_UM


def run_case(case: tuple[str, str]) -> tuple[str, dict]:
    key, payload = case
    cfg = SkinRunConfig.model_validate_json(payload)
    model, frames = _simulate(cfg)
    wound_x = cfg.skin.wound.x_um
    edge_x = wound_x + 0.5 * cfg.skin.wound.top_width_um
    scan_x = edge_scan_x_um(cfg.skin.wound.top_width_um, wound_x)
    scan = skin_boxcar_scan(
        model,
        frames[-1],
        scan_x_um=scan_x,
        width_um=BFI.width_x_um,
        region_frame=frames[0],
    )
    bands = {
        "field_edge_0_100": (edge_x, edge_x + 100.0),
        "field_edge_200_400": (edge_x + 200.0, edge_x + 400.0),
    }
    bfi = bfi_scan_summary(scan, BFI, bands)
    bfi["scan_distance_from_edge_um"] = EDGE_SCAN_OFFSETS_UM
    return key, {
        "wound_top_width_um": cfg.skin.wound.top_width_um,
        "wound_bottom_width_um": cfg.skin.wound.bottom_width_um,
        "wound_edge_x_um": edge_x,
        "point_field_edge_0_100": field_beneath_corneum(
            model, frames[-1], lo=edge_x - wound_x, hi=edge_x - wound_x + 100.0
        ),
        "battery_intact_mV": battery_mv(model, frames[0], far_um=300.0),
        "bfi": bfi,
        "kcl": model.diag.max_kcl_residual,
        "charge": model.diag.max_charge_error,
    }


def run_width_sweep(runs_dir: Path = RUNS, workers: int = 4) -> Path:
    if workers < 1:
        raise ValueError("workers must be at least one")
    rec = Record("skin-width-bfi", runs_dir)
    rec.data["note"] = NOTE
    rec.data["widths_um"] = WIDTHS_UM
    rec.data["edge_scan_offsets_um"] = EDGE_SCAN_OFFSETS_UM
    rec.data["config_file_sha256"] = hashlib.sha256(CONFIG.read_bytes()).hexdigest()
    rec.data["selection_rule"] = (
        "Report every width. Do not select a width using the measured 64% reduction, 177 "
        "mV/mm field, or any other held-out measurement. A measured experimental width is "
        "required to select a conditional prediction."
    )
    cases = {
        f"w{width:g}:{variant}": width_config(variant, width)
        for width in WIDTHS_UM
        for variant in VARIANTS
    }
    rec.data["frozen_config_sha256"] = {
        key: hashlib.sha256(cfg.model_dump_json().encode()).hexdigest()
        for key, cfg in cases.items()
    }
    rec.save()  # all resolved configurations are hashed before any simulation

    os.environ.setdefault("OMP_NUM_THREADS", "1")
    payload = [(key, cfg.model_dump_json()) for key, cfg in cases.items()]
    with ProcessPoolExecutor(min(workers, len(payload))) as pool:
        results = dict(pool.map(run_case, payload))

    conditional = {}
    for width in WIDTHS_UM:
        none = results[f"w{width:g}:unblocked"]
        blocked = results[f"w{width:g}:primary"]
        base = none["bfi"]["field_edge_0_100"]
        conditional[f"w{width:g}"] = {
            "amiloride_reduction_edge_0_100": 1.0 - blocked["bfi"]["field_edge_0_100"] / base,
            "unblocked": none,
            "primary": blocked,
        }
    rec.report(
        "width-conditioned-BFI",
        conditional,
        "Conditional predictions at each fixed wound width; reported, not judged or ranked. "
        "Reduction is 1 - amiloride/unblocked for the signed BFI field 0-100 um beyond the "
        "surface wound edge. Edge 200-400 um and full scans are included per run.",
    )
    return rec.save()
