"""Phase 3 identifiability analyzer & deadline-aware optimal experiment planner.

Combines:
  1. Exact finite-model mutual information (bits) under bounded uniform noise
     (generalized from ``physiology-workbench/planner/plan.py``) and Gaussian noise.
  2. Cost-, QC-attrition-, and power-aware ranking (bits, bits/hr, wounds per arm).
  3. Exact sequential adaptive vs. fixed-deadline policy evaluation.
  4. Fisher Information Matrix (FIM) + synthetic noisy nonlinear least-squares
     parameter recoverability analysis in log-parameter space.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares
from scipy.stats import norm


def normalize_weights(weights: Sequence[float]) -> tuple[float, ...]:
    if not weights or any(not math.isfinite(w) or w < 0.0 for w in weights):
        raise ValueError("Prior weights must be finite and nonnegative")
    scale = max(weights)
    if scale <= 0.0:
        raise ValueError("At least one prior weight must be positive")
    scaled = [w / scale for w in weights]
    total = math.fsum(scaled)
    return tuple(w / total for w in scaled)


def entropy_bits(weights: Sequence[float]) -> float:
    return float(-math.fsum(p * math.log2(p) for p in weights if p > 0.0))


def interval_mutual_information_bits(
    means: Sequence[float],
    weights: Sequence[float],
    half_width: float,
) -> float:
    """Exact mutual information I(M; Y) [bits] for Y | M=m ~ Uniform[m - h, m + h]."""
    if len(means) != len(weights) or any(not math.isfinite(m) for m in means):
        raise ValueError("Supply one finite prediction per model")
    if not math.isfinite(half_width) or half_width <= 0.0:
        raise ValueError("half_width must be finite and positive")
    prior = normalize_weights(weights)
    origin = min(means)
    intervals = [(m - origin - half_width, m - origin + half_width) for m in means]
    edges = sorted({edge for pair in intervals for edge in pair})
    pieces: list[float] = []
    for left, right in zip(edges, edges[1:]):
        covering_mass = math.fsum(
            p for (lo, hi), p in zip(intervals, prior) if lo <= left and right <= hi
        )
        if covering_mass > 0.0:
            seg_prob = (right - left) * covering_mass / (2.0 * half_width)
            pieces.append(-seg_prob * math.log2(covering_mass))
    return float(min(entropy_bits(prior), max(0.0, math.fsum(pieces))))


def gaussian_mutual_information_bits(
    means: Sequence[float],
    weights: Sequence[float],
    sigma: float,
) -> float:
    """Mutual information I(M; Y) [bits] for Y | M=m ~ Normal(m, sigma^2) via quadrature."""
    if len(means) != len(weights) or any(not math.isfinite(m) for m in means):
        raise ValueError("Supply one finite prediction per model")
    if not math.isfinite(sigma) or sigma <= 0.0:
        raise ValueError("sigma must be finite and positive")
    prior = np.asarray(normalize_weights(weights), dtype=float)
    mu = np.asarray(means, dtype=float)
    # Center for numerical stability; I(M; Y) is shift-invariant.
    mu = mu - np.min(mu)
    if np.max(mu) <= 1e-12 * sigma:
        return 0.0
    # Differential entropy H(Y|M) = 0.5 * log2(2 pi e sigma^2).
    h_cond = 0.5 * math.log2(2.0 * math.pi * math.e * sigma**2)
    lo = float(np.min(mu) - 8.0 * sigma)
    hi = float(np.max(mu) + 8.0 * sigma)
    inv_norm = 1.0 / (math.sqrt(2.0 * math.pi) * sigma)

    def _neg_p_log2_p(y: float) -> float:
        p = float(np.sum(prior * inv_norm * np.exp(-0.5 * ((y - mu) / sigma) ** 2)))
        if p <= 1e-300:
            return 0.0
        return -p * math.log2(p)

    # Split quadrature at each mean so narrow separated peaks are never missed.
    pts = sorted(set(mu.tolist()))
    h_y, _ = quad(_neg_p_log2_p, lo, hi, points=pts, epsabs=1e-10, epsrel=1e-9, limit=200)
    return float(min(entropy_bits(prior.tolist()), max(0.0, h_y - h_cond)))


def samples_per_arm(
    delta: float,
    sigma: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
) -> float:
    """Two-sided two-sample t/z sample size per arm: n = 2 (z_{a/2} + z_b)^2 sigma^2 / delta^2."""
    if abs(delta) <= 1e-12:
        return math.inf
    z_a = float(norm.ppf(1.0 - alpha / 2.0))
    z_b = float(norm.ppf(power))
    return float(2.0 * (z_a + z_b) ** 2 * (sigma / delta) ** 2)


@dataclass(frozen=True)
class CandidateExperiment:
    id: str
    label: str
    predictions: tuple[float, ...]
    sigma: float
    setup_cost_hr: float
    run_cost_hr: float
    qc_survival_rate: float = 0.85
    noise_kind: str = "gaussian"  # "gaussian" or "uniform"
    unit: str = ""
    source: str = ""


def rank_discriminating_experiments(
    candidates: Sequence[CandidateExperiment],
    weights: Sequence[float],
) -> list[dict[str, Any]]:
    """Rank candidate experiments by mutual information, effective bits/hr, and wounds/arm."""
    prior = normalize_weights(weights)
    rows: list[dict[str, Any]] = []
    for cand in candidates:
        if cand.noise_kind == "uniform":
            bits = interval_mutual_information_bits(cand.predictions, prior, cand.sigma)
        else:
            bits = gaussian_mutual_information_bits(cand.predictions, prior, cand.sigma)
        total_hr = max(cand.setup_cost_hr + cand.run_cost_hr, 1e-9)
        effective_hr = total_hr / max(cand.qc_survival_rate, 1e-6)
        bits_per_eff_hr = bits / effective_hr
        delta = float(max(cand.predictions) - min(cand.predictions))
        n_arm = samples_per_arm(delta, cand.sigma) if len(cand.predictions) == 2 else None
        rows.append(
            {
                "id": cand.id,
                "label": cand.label,
                "predictions": [round(float(x), 4) for x in cand.predictions],
                "delta": round(delta, 4),
                "sigma": cand.sigma,
                "unit": cand.unit,
                "signal_to_noise": round(delta / cand.sigma, 3),
                "info_bits": round(bits, 4),
                "effective_cost_hr": round(effective_hr, 3),
                "bits_per_effective_hr": round(bits_per_eff_hr, 4),
                "qc_survival_rate": cand.qc_survival_rate,
                "n_per_arm_80pct": (
                    round(n_arm, 2) if n_arm is not None and math.isfinite(n_arm) else None
                ),
                "source": cand.source,
            }
        )
    rows.sort(key=lambda r: (-r["info_bits"], -r["bits_per_effective_hr"], r["id"]))
    return rows


def sequential_deadline_benchmark(
    predictions_by_time: dict[float, tuple[float, ...]],
    half_width: float,
    setup_ms: float = 5.0,
) -> dict[str, Any]:
    """Compare fixed-time vs. exact optimal sequential adaptive policy under uniform noise.

    Generalizes ``physiology-workbench/planner/sequential.py``: computes the exact Bellman
    minimum expected total time across all subsets of surviving models and the exact fraction
    of runs finishing within the fastest guaranteed fixed-time deadline.
    """
    n_models = len(next(iter(predictions_by_time.values())))
    times = sorted(predictions_by_time)

    # Fixed-time guaranteed deadline: earliest time where every pair of models is > 2*half_width.
    fixed_resolving = []
    for t in times:
        preds = predictions_by_time[t]
        min_gap = min(
            abs(preds[i] - preds[j]) for i in range(n_models) for j in range(i + 1, n_models)
        )
        if min_gap > 2.0 * half_width:
            fixed_resolving.append((t, setup_ms + t))
    best_fixed_t, best_fixed_cost = fixed_resolving[0] if fixed_resolving else (None, math.inf)

    # Exact transition probabilities for each subset of models S under action t.
    def _transitions(subset: tuple[int, ...], t: float) -> dict[tuple[int, ...], float]:
        preds = predictions_by_time[t]
        intervals = {m: (preds[m] - half_width, preds[m] + half_width) for m in subset}
        edges = sorted({e for pair in intervals.values() for e in pair})
        trans: dict[tuple[int, ...], float] = {}
        p_each = 1.0 / len(subset)
        for lo, hi in zip(edges, edges[1:]):
            if hi <= lo:
                continue
            mid = 0.5 * (lo + hi)
            surv = tuple(m for m in subset if intervals[m][0] <= mid <= intervals[m][1])
            if not surv:
                continue
            prob = p_each * len(surv) * (hi - lo) / (2.0 * half_width)
            trans[surv] = trans.get(surv, 0.0) + prob
        return trans

    # Bottom-up Bellman DP over subsets of size 1..n_models.
    from itertools import combinations

    all_subsets = [
        sub for k in range(1, n_models + 1) for sub in combinations(range(n_models), k)
    ]
    v_opt: dict[tuple[int, ...], float] = {sub: 0.0 for sub in all_subsets if len(sub) == 1}
    policy: dict[tuple[int, ...], float] = {}
    for sub in all_subsets:
        if len(sub) == 1:
            continue
        best_val = math.inf
        best_t = times[0]
        for t in times:
            trans = _transitions(sub, t)
            p_self = trans.get(sub, 0.0)
            if p_self >= 1.0 - 1e-12:
                continue
            step_cost = setup_ms + t
            expected_rem = sum(p * v_opt[nxt] for nxt, p in trans.items() if nxt != sub)
            val = (step_cost + expected_rem) / (1.0 - p_self)
            if val < best_val - 1e-12:
                best_val = val
                best_t = t
        v_opt[sub] = best_val
        policy[sub] = best_t

    full = tuple(range(n_models))
    # Exact probability that the optimal expected-time policy finishes <= best_fixed_cost.
    prob_within_deadline = 0.0
    if math.isfinite(best_fixed_cost):
        memo: dict[tuple[tuple[int, ...], float], float] = {}

        def _p_finish(sub: tuple[int, ...], budget: float) -> float:
            if len(sub) == 1:
                return 1.0
            key = (sub, round(budget, 9))
            if key in memo:
                return memo[key]
            t = policy[sub]
            cost = setup_ms + t
            if cost > budget + 1e-9:
                return 0.0
            trans = _transitions(sub, t)
            ans = sum(p * _p_finish(nxt, budget - cost) for nxt, p in trans.items())
            memo[key] = ans
            return ans

        prob_within_deadline = _p_finish(full, best_fixed_cost)

    return {
        "n_models": n_models,
        "half_width": half_width,
        "setup_ms": setup_ms,
        "fixed_guaranteed_time_ms": best_fixed_t,
        "fixed_guaranteed_cost_ms": best_fixed_cost,
        "optimal_adaptive_first_time_ms": policy[full],
        "optimal_adaptive_mean_cost_ms": round(v_opt[full], 4),
        "optimal_adaptive_within_fixed_deadline_pct": round(prob_within_deadline * 100.0, 2),
    }


def analyze_identifiability(
    param_names: Sequence[str],
    theta_true_log: np.ndarray,
    forward_fn: Callable[[np.ndarray], dict[str, float]],
    design_obs_keys: Sequence[str],
    obs_sigmas: dict[str, float],
    *,
    fd_step: float = 0.02,
    run_recovery: bool = True,
    perturb_frac: float = 0.30,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Fisher Information Matrix (FIM) + synthetic noisy recovery in log-parameter space.

    Because ``theta_log = ln(p)``, the Cramer-Rao standard deviation ``sqrt(diag(FIM^-1))``
    is directly the fractional relative uncertainty of each physical parameter ``p``.
    """
    n_p = len(param_names)
    n_y = len(design_obs_keys)
    y0_map = forward_fn(theta_true_log)
    y0 = np.array([y0_map[k] for k in design_obs_keys], dtype=float)
    sigmas = np.array([obs_sigmas[k] for k in design_obs_keys], dtype=float)

    jac = np.zeros((n_y, n_p), dtype=float)
    for j in range(n_p):
        step = np.zeros(n_p, dtype=float)
        step[j] = fd_step
        yp = forward_fn(theta_true_log + step)
        ym = forward_fn(theta_true_log - step)
        for i, k in enumerate(design_obs_keys):
            jac[i, j] = (yp[k] - ym[k]) / (2.0 * fd_step)

    w_jac = jac / sigmas[:, None]
    svd_vals = np.linalg.svd(w_jac, compute_uv=False)
    tol_rank = max(w_jac.shape) * np.finfo(float).eps * (svd_vals[0] if svd_vals.size else 1.0)
    rank = int(np.sum(svd_vals > max(tol_rank, 1e-8)))
    cond = (
        float(svd_vals[0] / svd_vals[-1])
        if len(svd_vals) == n_p and svd_vals[-1] > 1e-12
        else math.inf
    )

    fim = w_jac.T @ w_jac
    if rank == n_p and cond < 1e12:
        cov = np.linalg.inv(fim)
        crlb_rel_sd = {
            name: float(math.sqrt(max(cov[j, j], 0.0))) for j, name in enumerate(param_names)
        }
        max_crlb = max(crlb_rel_sd.values())
    else:
        crlb_rel_sd = {name: math.inf for name in param_names}
        max_crlb = math.inf

    status = "RECOVERABLE" if (rank == n_p and max_crlb <= 0.25) else "UNIDENTIFIABLE"
    recovery: dict[str, Any] | None = None
    if run_recovery and rank == n_p and max_crlb <= 0.50:
        rng = np.random.default_rng(seed)
        y_noisy = y0 + rng.normal(0.0, sigmas)
        # Perturb initial guess by +-perturb_frac deterministically alternating signs.
        signs = np.array([1.0 if j % 2 == 0 else -1.0 for j in range(n_p)])
        theta_init = theta_true_log + np.log(1.0 + signs * perturb_frac)
        lo_bound = theta_true_log - np.log(5.0)
        hi_bound = theta_true_log + np.log(5.0)

        def _res(th: np.ndarray) -> np.ndarray:
            ymap = forward_fn(th)
            return np.array(
                [(ymap[k] - y_noisy[i]) / sigmas[i] for i, k in enumerate(design_obs_keys)]
            )

        sol = least_squares(
            _res,
            theta_init,
            bounds=(lo_bound, hi_bound),
            diff_step=0.01,
            xtol=1e-5,
            ftol=1e-5,
            max_nfev=40,
        )
        p_true = np.exp(theta_true_log)
        p_hat = np.exp(sol.x)
        rel_err = {
            name: round(float(abs(p_hat[j] - p_true[j]) / p_true[j]), 4)
            for j, name in enumerate(param_names)
        }
        recovery = {
            "success": bool(sol.success),
            "nfev": int(sol.nfev),
            "cost": round(float(sol.cost), 6),
            "initial_perturbation_frac": perturb_frac,
            "relative_errors": rel_err,
            "max_relative_error": round(max(rel_err.values()), 4),
        }

    return {
        "n_observables": n_y,
        "observables": list(design_obs_keys),
        "fim_rank": rank,
        "n_parameters": n_p,
        "singular_values": [round(float(s), 4) for s in svd_vals],
        "condition_number": (round(cond, 2) if math.isfinite(cond) else None),
        "crlb_relative_sd": {
            k: (round(v, 4) if math.isfinite(v) else None) for k, v in crlb_rel_sd.items()
        },
        "max_crlb_relative_sd": (round(max_crlb, 4) if math.isfinite(max_crlb) else None),
        "status": status,
        "synthetic_recovery": recovery,
    }
