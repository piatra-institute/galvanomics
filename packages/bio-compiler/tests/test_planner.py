"""Unit tests for Phase 3 planner: mutual information, sequential deadline, and FIM recovery."""

from __future__ import annotations

import math

import numpy as np

from biocompiler.planner import (
    CandidateExperiment,
    analyze_identifiability,
    gaussian_mutual_information_bits,
    interval_mutual_information_bits,
    rank_discriminating_experiments,
    sequential_deadline_benchmark,
)


def test_exact_uniform_and_gaussian_mutual_information() -> None:
    # Identical predictions -> 0 bits.
    assert interval_mutual_information_bits([10.0, 10.0, 10.0, 10.0], [1, 1, 1, 1], 0.1) == 0.0
    assert gaussian_mutual_information_bits([10.0, 10.0], [1, 1], 1.0) == 0.0

    # Widely separated predictions -> full log2(K) bits!
    assert math.isclose(
        interval_mutual_information_bits([0.0, 10.0, 20.0, 30.0], [1, 1, 1, 1], 0.1),
        2.0,
        abs_tol=1e-9,
    )
    assert math.isclose(
        gaussian_mutual_information_bits([0.0, 30.0], [1, 1], 1.0),
        1.0,
        abs_tol=1e-6,
    )


def test_sequential_deadline_matches_workbench_benchmark() -> None:
    """Reproduce exact 23.58 ms mean / 63.12% within 25 ms fixed deadline on 4 -60 mV models."""
    c_pf = 20.0
    g_totals = (0.5, 1.0, 2.0, 4.0)
    times = (0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0)
    preds = {
        t: tuple(-60.0 + (2.0 / g) * (1.0 - math.exp(-t / (c_pf / g))) for g in g_totals)
        for t in times
    }
    res = sequential_deadline_benchmark(preds, half_width=0.10, setup_ms=5.0)
    assert res["fixed_guaranteed_time_ms"] == 20.0
    assert res["fixed_guaranteed_cost_ms"] == 25.0
    assert abs(res["optimal_adaptive_mean_cost_ms"] - 23.58) < 0.02
    assert abs(res["optimal_adaptive_within_fixed_deadline_pct"] - 63.12) < 0.05


def test_identifiability_separates_unidentifiable_from_recoverable() -> None:
    """Synthetic linear-in-log-space model proves FIM + noisy recovery classification."""
    theta_true = np.log([2.0, 5.0])

    def fwd(th: np.ndarray) -> dict[str, float]:
        a, b = float(np.exp(th[0])), float(np.exp(th[1]))
        return {"sum": a + b, "ratio": a / b}

    # Only 'sum' -> rank 1 of 2 -> UNIDENTIFIABLE.
    r_bad = analyze_identifiability(
        ("a", "b"), theta_true, fwd, ("sum",), {"sum": 0.1}, run_recovery=False
    )
    assert r_bad["status"] == "UNIDENTIFIABLE"
    assert r_bad["fim_rank"] == 1

    # Both 'sum' and 'ratio' -> full rank -> RECOVERABLE within < 10%!
    r_ok = analyze_identifiability(
        ("a", "b"),
        theta_true,
        fwd,
        ("sum", "ratio"),
        {"sum": 0.1, "ratio": 0.01},
        run_recovery=True,
        perturb_frac=0.30,
    )
    assert r_ok["status"] == "RECOVERABLE"
    assert r_ok["fim_rank"] == 2
    assert r_ok["synthetic_recovery"]["max_relative_error"] < 0.10


def test_rank_discriminating_experiments_orders_by_info_and_rate() -> None:
    cands = [
        CandidateExperiment("tie", "Tie", (10.0, 10.0), 1.0, 0.5, 0.5),
        CandidateExperiment("strong", "Strong", (0.0, 15.0), 1.0, 0.5, 0.5),
    ]
    ranked = rank_discriminating_experiments(cands, (0.5, 0.5))
    assert ranked[0]["id"] == "strong"
    assert ranked[0]["info_bits"] > 0.99
    assert ranked[1]["info_bits"] == 0.0
