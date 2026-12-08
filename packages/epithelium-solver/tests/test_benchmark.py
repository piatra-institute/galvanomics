"""Fast unit tests for the Track 3 3D scaling benchmark harness."""

from __future__ import annotations

import json
from pathlib import Path

from episolver.benchmark import run_scaling_benchmark


def test_scaling_benchmark_small_sizes(tmp_path: Path) -> None:
    out = run_scaling_benchmark(
        runs_dir=tmp_path,
        sizes=((5, 5), (10, 10)),
        n_steps=2,
        include_skin=False,
        isolated=False,
    )
    assert out == tmp_path / "scaling-benchmark" / "result.json"
    doc = json.loads(out.read_text())
    sc1 = doc["checks"]["SC1_epithelium_10k"]
    assert sc1["passed"] is True
    val = sc1["value"]
    assert len(val["sizes"]) == 2
    assert val["sizes"][0]["n_cells"] == 25
    assert val["sizes"][1]["n_cells"] == 100
    assert val["max_kcl_residual"] <= 1e-9
    assert val["max_charge_error"] <= 1e-6
    assert val["max_peak_rss_mb"] > 0.0
    assert val["largest_median_step_ms"] > 0.0
