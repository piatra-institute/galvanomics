"""Tests for MLIR-style dialects, 3-valued interval contracts, metrology, cache, and decoupling."""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pytest

from biocompiler.cache import IncrementalDAG
from biocompiler.contracts import LoweringError, evaluate_contract, verify_lowering
from biocompiler.ir import ClauseSpec, FeatureContract, InstrumentModel, TargetManifest
from biocompiler.metrology import (
    EXACT_SOLVER_VMEM,
    FLIM_HEK293T,
    FLIM_MCF7,
    FLIM_OPTICAL_RELATIVE,
    decimate_track_cadence,
    hemispherical_probe_current_uA_cm2,
)

BOUNDARY_CONTRACT = FeatureContract(
    name="directed_voltage_boundary",
    quantity="transmembrane_voltage",
    unit="mV",
    frame="sheet_x_left_to_right",
    n_sites=8,
    required_dimensions=1,
    clauses=(
        ClauseSpec(
            name="left_mean", operation="mean", sites=(1, 2, 3), minimum=-65.0, maximum=-55.0
        ),
        ClauseSpec(
            name="right_mean", operation="mean", sites=(6, 7, 8), minimum=-45.0, maximum=-35.0
        ),
        ClauseSpec(name="center_step", operation="difference", sites=(4, 5), minimum=12.0),
        ClauseSpec(
            name="smooth_flanks",
            operation="max_abs_difference",
            edges=((1, 2), (2, 3), (3, 4), (5, 6), (6, 7), (7, 8)),
            maximum=6.0,
        ),
    ),
)

SHEET_TARGET = TargetManifest(
    target_id="coupled_sheet_8cell",
    species="synthetic",
    preparation="coupled_sheet",
    supported_quantities=("transmembrane_voltage",),
    spatial_dimensions=1,
    resolves_individual_events=True,
)


def test_exact_vs_relative_instrument_produces_partial_unknown() -> None:
    """Unknown shared offset makes absolute means UNKNOWN while difference clauses still PASS."""
    # Forward directed boundary: left ~ -59 mV, right ~ -42 mV, center step = +16.12 mV.
    profile = [-60.0, -59.5, -58.5, -58.0, -41.88, -41.5, -41.0, -40.5]

    rec_exact = evaluate_contract(BOUNDARY_CONTRACT, SHEET_TARGET, EXACT_SOLVER_VMEM, profile)
    assert rec_exact.verdict == "PASS"
    assert all(c.verdict == "PASS" for c in rec_exact.clauses)

    # Under relative FLIM (local error +-0.25 mV, shared_offset=None):
    # left_mean / right_mean -> UNKNOWN, center_step (15.62..16.62 >= 12) -> PASS!
    rec_rel = evaluate_contract(BOUNDARY_CONTRACT, SHEET_TARGET, FLIM_OPTICAL_RELATIVE, profile)
    assert rec_rel.verdict == "UNKNOWN"
    by_name = {c.name: c for c in rec_rel.clauses}
    assert by_name["left_mean"].verdict == "UNKNOWN"
    assert by_name["right_mean"].verdict == "UNKNOWN"
    assert by_name["center_step"].verdict == "PASS"
    assert by_name["center_step"].interval is not None
    assert abs(by_name["center_step"].interval[0] - 15.62) < 1e-6
    assert abs(by_name["center_step"].interval[1] - 16.62) < 1e-6
    assert by_name["smooth_flanks"].verdict == "PASS"

    # Reversed profile fails center_step even under unanchored relative dye!
    rec_rev = evaluate_contract(
        BOUNDARY_CONTRACT, SHEET_TARGET, FLIM_OPTICAL_RELATIVE, list(reversed(profile))
    )
    assert rec_rev.verdict == "FAIL"
    assert {c.name: c.verdict for c in rec_rev.clauses}["center_step"] == "FAIL"


def test_borderline_interval_returns_unknown_not_pass() -> None:
    """An interval straddling a bound (8.99..9.01 vs max 9.0) must return UNKNOWN."""
    contract = FeatureContract(
        name="borderline",
        quantity="jump_length",
        unit="um",
        frame="assembloid",
        n_sites=1,
        clauses=(ClauseSpec(name="cap", operation="mean", sites=(1,), maximum=9.0),),
    )
    target = TargetManifest(
        target_id="t",
        species="human",
        preparation="assembloid",
        supported_quantities=("jump_length",),
    )
    inst = InstrumentModel(
        name="scope",
        kind="timelapse_microscopy",
        quantity="jump_length",
        unit="um",
        local_error_halfwidth=0.01,
        shared_offset_bound=0.0,
    )
    rec = evaluate_contract(contract, target, inst, [9.0])
    assert rec.verdict == "UNKNOWN"


def test_unanchored_and_offset_ratio_change_never_false_pass() -> None:
    """Regression for docs/project-critique.md Defect 1: common offset stays in ratio denom."""
    contract = FeatureContract(
        name="ratio_check",
        quantity="transmembrane_voltage",
        unit="mV",
        frame="paired_sites",
        n_sites=2,
        clauses=(
            ClauseSpec(
                name="pct_gain",
                operation="ratio_change_pct",
                sites=(1, 2),
                minimum=90.0,
                maximum=110.0,
            ),
        ),
    )
    target = TargetManifest(
        target_id="t",
        species="human",
        preparation="sheet",
        supported_quantities=("transmembrane_voltage",),
    )
    # 1. Exact instrument (zero local error, zero shared offset): (20/10 - 1)*100 = 100% -> PASS.
    rec_exact = evaluate_contract(contract, target, EXACT_SOLVER_VMEM, [10.0, 20.0])
    assert rec_exact.verdict == "PASS"

    # 2. Unknown shared offset (shared_offset_bound=None): true (20, 30) gives 50% -> UNKNOWN!
    inst_unanchored = InstrumentModel(
        name="unanchored_zero_noise",
        kind="flim_voltage_dye",
        quantity="transmembrane_voltage",
        unit="mV",
        local_error_halfwidth=0.0,
        shared_offset_bound=None,
    )
    rec_unanchored = evaluate_contract(contract, target, inst_unanchored, [10.0, 20.0])
    assert rec_unanchored.verdict == "UNKNOWN"
    assert rec_unanchored.clauses[0].interval is None

    # 3. Finite shared offset +-5.0 mV: (20+d)/(10+d)-1 spans [66.67%, 200.0%] -> UNKNOWN!
    inst_offset = InstrumentModel(
        name="offset_5mv",
        kind="flim_voltage_dye",
        quantity="transmembrane_voltage",
        unit="mV",
        local_error_halfwidth=0.0,
        shared_offset_bound=5.0,
    )
    rec_offset = evaluate_contract(contract, target, inst_offset, [10.0, 20.0])
    assert rec_offset.verdict == "UNKNOWN"
    iv = rec_offset.clauses[0].interval
    assert iv is not None
    assert abs(iv[0] - (25.0 / 15.0 - 1.0) * 100.0) < 1e-6
    assert abs(iv[1] - (15.0 / 5.0 - 1.0) * 100.0) < 1e-6


def test_illegal_lowering_rejected() -> None:
    """3D event-resolved contract must be rejected on a 2D coarse target."""
    contract_3d = FeatureContract(
        name="saltation_3d",
        quantity="jump_length",
        unit="um",
        frame="assembloid_3d",
        n_sites=1,
        required_dimensions=3,
        requires_event_resolution=True,
        clauses=(ClauseSpec(name="len", operation="mean", sites=(1,), minimum=10.0),),
    )
    coarse_target = TargetManifest(
        target_id="coarse_2d",
        species="human",
        preparation="assembloid",
        supported_quantities=("jump_length",),
        spatial_dimensions=2,
        resolves_individual_events=False,
    )
    inst = InstrumentModel(
        name="scope",
        kind="timelapse_microscopy",
        quantity="jump_length",
        unit="um",
        local_error_halfwidth=0.5,
    )
    with pytest.raises(LoweringError, match="3D coordinates"):
        verify_lowering(contract_3d, coarse_target, inst)


def test_metrology_flim_and_cadence_invariants() -> None:
    """Reproduce Lazzari-Dean 2019 cross-line 37.4 mV offset and cadence triangle inequality."""
    v_hek = FLIM_HEK293T.lifetime_to_mv(1.65)
    v_mcf = FLIM_MCF7.lifetime_to_mv(1.65)
    assert abs(v_hek - (-34.2857)) < 1e-3
    assert abs(v_mcf - (-71.6612)) < 1e-3
    assert abs((v_hek - v_mcf) - 37.3755) < 1e-2

    # Hemispherical standoff dilution for 407.4 nA over 200 um radius + 50 um standoff.
    j_hemi = hemispherical_probe_current_uA_cm2(407.4e-9, 200.0, 50.0)
    assert 50.0 < j_hemi < 150.0

    # Zig-zag 3D track loses path length under stride=2 while net displacement stays exact.
    idx = np.arange(17, dtype=float)
    pts = np.column_stack((5.0 * idx, 15.0 * ((-1.0) ** idx), 4.0 * np.sin(idx)))
    dec = decimate_track_cadence(pts, stride=2)
    assert dec["path_loss_pct"] > 50.0
    assert dec["displacement_diff_um"] < 1e-12


def test_incremental_dag_selective_invalidation() -> None:
    dag = IncrementalDAG()
    k_a, _ = dag.leaf("a", [1.0, 2.0])
    k_b, _ = dag.leaf("b", [3.0, 4.0])
    ka_s, sa = dag.compute("sum_a", {"a": k_a}, lambda: 3.0)
    kb_s, sb = dag.compute("sum_b", {"b": k_b}, lambda: 7.0)
    _, tot = dag.compute("total", {"sa": ka_s, "sb": kb_s}, lambda: sa + sb)
    assert tot == 10.0

    # Edit only leaf 'a': sum_b must be reused, sum_a and total recomputed.
    dag.reset_stats()
    k_a2, _ = dag.leaf("a", [2.0, 2.0])
    k_b2, _ = dag.leaf("b", [3.0, 4.0])
    ka_s2, sa2 = dag.compute("sum_a", {"a": k_a2}, lambda: 4.0)
    kb_s2, sb2 = dag.compute("sum_b", {"b": k_b2}, lambda: 7.0)
    _, tot2 = dag.compute("total", {"sa": ka_s2, "sb": kb_s2}, lambda: sa2 + sb2)
    assert tot2 == 11.0
    assert "sum_b" in dag.stats.reused
    assert "sum_a" in dag.stats.recomputed
    assert "total" in dag.stats.recomputed


def test_physics_packages_do_not_import_biocompiler_or_torch() -> None:
    """Enforce architecture boundary: tissue-bundle & epithelium-solver stay decoupled."""
    repo_root = Path(__file__).resolve().parents[3]
    forbidden = {"biocompiler", "cellgemma_adapter", "torch", "transformers"}
    for pkg in ("tissue-bundle/src", "epithelium-solver/src"):
        for py_file in (repo_root / "packages" / pkg).rglob("*.py"):
            tree = ast.parse(py_file.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    names = {a.name.split(".")[0] for a in node.names}
                elif isinstance(node, ast.ImportFrom) and node.module:
                    names = {node.module.split(".")[0]}
                else:
                    continue
                assert not (names & forbidden), f"{py_file} imports forbidden {names & forbidden}"
