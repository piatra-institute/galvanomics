"""3-valued (PASS / FAIL / UNKNOWN) feature-contract compiler & interval evaluator.

Generalizes the declarative spatial monitor from ``biological-compiler-export`` to
arbitrary site arrays, ratio/flux checks, and ``tissuebundle`` runs. A shared unknown
instrument offset (``shared_offset_bound=None``) automatically makes absolute clauses
(``mean``) return ``UNKNOWN`` while offset-invariant clauses (``difference``,
``max_abs_difference``) remain resolvable.
"""

from __future__ import annotations

import math
from pathlib import Path
from statistics import fmean
from typing import Any, Sequence

import numpy as np
from tissuebundle.reader import Bundle

from biocompiler.ir import (
    ClauseSpec,
    ClauseVerdict,
    EvidenceRecord,
    FeatureContract,
    InstrumentModel,
    TargetManifest,
    Verdict,
)


class LoweringError(ValueError):
    """Raised when a FeatureContract cannot legally lower to a TargetManifest / Instrument."""


def verify_lowering(
    contract: FeatureContract,
    target: TargetManifest,
    instrument: InstrumentModel,
) -> None:
    """Reject illegal dialect lowerings before any numerical evaluation runs."""
    if contract.quantity not in target.supported_quantities:
        raise LoweringError(
            f"Target {target.target_id!r} does not support quantity {contract.quantity!r} "
            f"(supported: {target.supported_quantities})"
        )
    if instrument.quantity != contract.quantity:
        raise LoweringError(
            f"Instrument {instrument.name!r} measures {instrument.quantity!r}, "
            f"not contract quantity {contract.quantity!r}"
        )
    if instrument.unit != contract.unit:
        raise LoweringError(
            f"Unit mismatch: instrument {instrument.name!r} reports {instrument.unit!r}, "
            f"contract requires {contract.unit!r}"
        )
    if contract.required_dimensions > target.spatial_dimensions:
        raise LoweringError(
            f"Contract {contract.name!r} requires {contract.required_dimensions}D coordinates, "
            f"but target {target.target_id!r} only provides {target.spatial_dimensions}D"
        )
    if contract.requires_event_resolution and not target.resolves_individual_events:
        raise LoweringError(
            f"Contract {contract.name!r} requires resolved individual events, "
            f"which target {target.target_id!r} does not resolve"
        )


def _classify_interval(
    interval: tuple[float, float] | None,
    minimum: float | None,
    maximum: float | None,
) -> Verdict:
    if interval is None:
        return "UNKNOWN"
    lo, hi = interval
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return "UNKNOWN"
    lower = -math.inf if minimum is None else minimum
    upper = math.inf if maximum is None else maximum
    if hi < lower or lo > upper:
        return "FAIL"
    if lo >= lower and hi <= upper:
        return "PASS"
    return "UNKNOWN"


def _abs_interval(pair: tuple[float, float]) -> tuple[float, float]:
    lo, hi = pair
    if lo <= 0.0 <= hi:
        return (0.0, max(abs(lo), abs(hi)))
    return (min(abs(lo), abs(hi)), max(abs(lo), abs(hi)))


def _eval_clause(
    clause: ClauseSpec,
    values: Sequence[float | None],
    local_errors: Sequence[float | None],
    shared_offset: float | None,
) -> ClauseVerdict:
    def _valid(idx_1based: int) -> bool:
        i = idx_1based - 1
        v, e = values[i], local_errors[i]
        return v is not None and e is not None and math.isfinite(v) and math.isfinite(e)

    if clause.operation == "mean":
        if shared_offset is None or any(not _valid(s) for s in clause.sites):
            detail = (
                "unknown shared calibration offset"
                if shared_offset is None
                else "missing site observation"
            )
            return ClauseVerdict(
                name=clause.name,
                operation=clause.operation,
                verdict="UNKNOWN",
                interval=None,
                bounds=(clause.minimum, clause.maximum),
                detail=detail,
            )
        center = fmean(float(values[s - 1]) for s in clause.sites)
        radius = fmean(float(local_errors[s - 1]) for s in clause.sites) + shared_offset
        iv = (center - radius, center + radius)
        return ClauseVerdict(
            name=clause.name,
            operation=clause.operation,
            verdict=_classify_interval(iv, clause.minimum, clause.maximum),
            interval=iv,
            bounds=(clause.minimum, clause.maximum),
            detail=clause.description,
        )

    if clause.operation in ("difference", "signed_lateral_bias"):
        a, b = clause.sites
        if not (_valid(a) and _valid(b)):
            return ClauseVerdict(
                name=clause.name,
                operation=clause.operation,
                verdict="UNKNOWN",
                interval=None,
                bounds=(clause.minimum, clause.maximum),
                detail="missing site observation",
            )
        # Shared offset cancels identically in a site difference!
        scale = 0.5 if clause.operation == "signed_lateral_bias" else 1.0
        center = scale * (float(values[b - 1]) - float(values[a - 1]))
        radius = scale * (float(local_errors[a - 1]) + float(local_errors[b - 1]))
        iv = (center - radius, center + radius)
        return ClauseVerdict(
            name=clause.name,
            operation=clause.operation,
            verdict=_classify_interval(iv, clause.minimum, clause.maximum),
            interval=iv,
            bounds=(clause.minimum, clause.maximum),
            detail=clause.description,
        )

    if clause.operation == "max_abs_difference":
        all_sites = {s for edge in clause.edges for s in edge}
        if any(not _valid(s) for s in all_sites):
            return ClauseVerdict(
                name=clause.name,
                operation=clause.operation,
                verdict="UNKNOWN",
                interval=None,
                bounds=(clause.minimum, clause.maximum),
                detail="missing edge site observation",
            )
        mags = []
        for a, b in clause.edges:
            center = float(values[b - 1]) - float(values[a - 1])
            radius = float(local_errors[a - 1]) + float(local_errors[b - 1])
            mags.append(_abs_interval((center - radius, center + radius)))
        iv = (max(lo for lo, _ in mags), max(hi for _, hi in mags))
        return ClauseVerdict(
            name=clause.name,
            operation=clause.operation,
            verdict=_classify_interval(iv, clause.minimum, clause.maximum),
            interval=iv,
            bounds=(clause.minimum, clause.maximum),
            detail=clause.description,
        )

    if clause.operation in ("ratio_change_pct", "persistence_after_release"):
        if len(clause.sites) == 2:
            # Site 1 = reference/baseline, Site 2 = treated/post-release.
            # Unlike a difference, a common additive offset does NOT cancel in a ratio!
            if shared_offset is None:
                return ClauseVerdict(
                    name=clause.name,
                    operation=clause.operation,
                    verdict="UNKNOWN",
                    interval=None,
                    bounds=(clause.minimum, clause.maximum),
                    detail="unknown shared calibration offset affects ratio denominator",
                )
            ref_s, trt_s = clause.sites
            if not (_valid(ref_s) and _valid(trt_s)):
                return ClauseVerdict(
                    name=clause.name,
                    operation=clause.operation,
                    verdict="UNKNOWN",
                    interval=None,
                    bounds=(clause.minimum, clause.maximum),
                    detail="missing reference or treated observation",
                )
            ref_v, ref_e = float(values[ref_s - 1]), float(local_errors[ref_s - 1])
            trt_v, trt_e = float(values[trt_s - 1]), float(local_errors[trt_s - 1])
            off = float(shared_offset)
            if abs(ref_v) <= ref_e + off:
                return ClauseVerdict(
                    name=clause.name,
                    operation=clause.operation,
                    verdict="UNKNOWN",
                    interval=None,
                    bounds=(clause.minimum, clause.maximum),
                    detail="reference interval (including shared offset) contains zero",
                )
            # (trt + delta + e2) / (ref + delta + e1) is monotone in each variable when
            # ref + delta + e1 never changes sign, so the 8 box corners give exact bounds.
            deltas = (-off, off) if off > 0.0 else (0.0,)
            corners = [
                ((tv + d) / (rv + d) - 1.0) * 100.0
                for d in deltas
                for tv in (trt_v - trt_e, trt_v + trt_e)
                for rv in (ref_v - ref_e, ref_v + ref_e)
            ]
            iv = (min(corners), max(corners))
        else:
            # Single site already expressed as a percentage change.
            s = clause.sites[0] if clause.sites else 1
            if not _valid(s):
                return ClauseVerdict(
                    name=clause.name,
                    operation=clause.operation,
                    verdict="UNKNOWN",
                    interval=None,
                    bounds=(clause.minimum, clause.maximum),
                    detail="missing observation",
                )
            if shared_offset is None:
                return ClauseVerdict(
                    name=clause.name,
                    operation=clause.operation,
                    verdict="UNKNOWN",
                    interval=None,
                    bounds=(clause.minimum, clause.maximum),
                    detail="unknown shared calibration offset on percentage reading",
                )
            c, e = float(values[s - 1]), float(local_errors[s - 1]) + float(shared_offset)
            iv = (c - e, c + e)
        return ClauseVerdict(
            name=clause.name,
            operation=clause.operation,
            verdict=_classify_interval(iv, clause.minimum, clause.maximum),
            interval=iv,
            bounds=(clause.minimum, clause.maximum),
            detail=clause.description,
        )

    if clause.operation == "flux_sign":
        s = clause.sites[0] if clause.sites else 1
        if not _valid(s):
            return ClauseVerdict(
                name=clause.name,
                operation=clause.operation,
                verdict="UNKNOWN",
                interval=None,
                bounds=(None, None),
                detail="missing flux observation",
            )
        c, e = float(values[s - 1]), float(local_errors[s - 1])
        iv = (c - e, c + e)
        if clause.expected_sign == "positive":
            verdict: Verdict = "PASS" if iv[0] > 0.0 else ("FAIL" if iv[1] <= 0.0 else "UNKNOWN")
        else:
            verdict = "PASS" if iv[1] < 0.0 else ("FAIL" if iv[0] >= 0.0 else "UNKNOWN")
        return ClauseVerdict(
            name=clause.name,
            operation=clause.operation,
            verdict=verdict,
            interval=iv,
            bounds=(None, None),
            detail=f"expected {clause.expected_sign} flux",
        )

    raise LoweringError(f"Unsupported clause operation {clause.operation!r}")


def aggregate_verdicts(verdicts: Sequence[Verdict]) -> Verdict:
    """Kleene strong three-valued conjunction: any FAIL -> FAIL; else any UNKNOWN -> UNKNOWN."""
    if any(v == "FAIL" for v in verdicts):
        return "FAIL"
    if any(v == "UNKNOWN" for v in verdicts):
        return "UNKNOWN"
    return "PASS"


def evaluate_contract(
    contract: FeatureContract,
    target: TargetManifest,
    instrument: InstrumentModel,
    values: Sequence[float | None],
    *,
    local_errors: Sequence[float | None] | None = None,
    source_sha256: str = "",
    unavailable: Sequence[str] = (),
    metadata: dict[str, Any] | None = None,
) -> EvidenceRecord:
    """Verify lowering and evaluate every clause using conservative interval arithmetic."""
    verify_lowering(contract, target, instrument)
    if len(values) != contract.n_sites:
        raise ValueError(f"Expected {contract.n_sites} site values, got {len(values)}")
    errs = (
        tuple(instrument.local_error_halfwidth for _ in range(contract.n_sites))
        if local_errors is None
        else tuple(local_errors)
    )
    if len(errs) != contract.n_sites:
        raise ValueError(f"Expected {contract.n_sites} local errors, got {len(errs)}")

    clause_results = tuple(
        _eval_clause(cl, values, errs, instrument.shared_offset_bound) for cl in contract.clauses
    )
    overall = aggregate_verdicts([c.verdict for c in clause_results])
    return EvidenceRecord(
        contract_name=contract.name,
        contract_sha256=contract.sha256(),
        target_id=target.target_id,
        instrument_name=instrument.name,
        source_sha256=source_sha256,
        verdict=overall,
        clauses=clause_results,
        unavailable=tuple(unavailable),
        metadata=dict(metadata or {}),
    )


def evaluate_bundle_contract(
    bundle_path: Path,
    contract: FeatureContract,
    target: TargetManifest,
    instrument: InstrumentModel,
    *,
    quantity_key: str,
    frame_index: int = -1,
    site_cell_groups: Sequence[Sequence[int]] | None = None,
) -> EvidenceRecord:
    """Evaluate a FeatureContract directly against a validated ``.tbundle`` array."""
    bundle = Bundle(bundle_path)
    n_frames = bundle.n_frames
    fidx = frame_index if frame_index >= 0 else n_frames + frame_index
    arr = np.asarray(bundle.frame(quantity_key, fidx), dtype=float)
    if site_cell_groups is not None:
        vals: list[float | None] = []
        for grp in site_cell_groups:
            sub = arr[list(grp)]
            finite = sub[np.isfinite(sub)]
            vals.append(float(np.mean(finite)) if finite.size else None)
    else:
        vals = [float(v) if np.isfinite(v) else None for v in arr[: contract.n_sites]]
    cfg_sha = str(bundle.manifest.get("provenance", {}).get("config_sha256") or "")
    time_s = float(bundle.array("time_reported_s")[fidx])
    return evaluate_contract(
        contract,
        target,
        instrument,
        vals,
        source_sha256=cfg_sha,
        metadata={
            "bundle_path": str(bundle_path),
            "quantity_key": quantity_key,
            "frame_index": fidx,
            "time_s": time_s,
        },
    )
