"""Tests for Track 2A declarative bio-program compiler and provenance parameter registry."""

from __future__ import annotations

from pathlib import Path

import pytest

from biocompiler.cache import IncrementalDAG
from biocompiler.compiler import BioProgram, compile_and_run, load_program
from biocompiler.contracts import LoweringError
from biocompiler.registry import load_registry

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def test_parameter_registry_loads_and_searches_with_provenance() -> None:
    reg = load_registry()
    assert len(reg.entries) >= 16
    assert all(e.verdict in ("V", "P", "U") for e in reg.entries)

    entry = reg.by_id("cornea_h2_aminophylline_pct")
    assert entry.value == 48.0
    assert entry.verdict == "V"

    flim_hits = reg.search("Lazzari-Dean")
    assert len(flim_hits) >= 2
    assert any(h.value == 19.0 for h in flim_hits)

    cornea_bench = reg.nearest_benchmarks("corneal_epithelium")
    assert len(cornea_bench) >= 5


def test_declarative_compiler_cornea_cache_and_lowering_guard() -> None:
    prog = load_program(EXAMPLES / "cornea_na_block.yaml")
    dag = IncrementalDAG()
    res1 = compile_and_run(prog, dag=dag)
    assert res1["cache_hit"] is False
    assert res1["verdict"] == "PASS"
    assert res1["observables"]["wound_current_change_pct"] < -10.0
    assert "tep_0d_comparator_pct" in res1["observables"]
    assert len(res1["nearest_benchmarks"]) >= 5

    # Second identical compile hits IncrementalDAG cache without re-running 3D physics!
    res2 = compile_and_run(prog, dag=dag)
    assert res2["cache_hit"] is True
    assert res2["verdict"] == "PASS"

    # Illegal lowering (wrong instrument quantity) must fail fast BEFORE simulation!
    bad = BioProgram.model_validate(
        {**prog.model_dump(mode="python"), "instrument": "flim_relative_unanchored"}
    )
    with pytest.raises(LoweringError, match="measures 'transmembrane_voltage'"):
        compile_and_run(bad, dag=dag)


def test_declarative_compiler_memory_relative_flim_returns_unknown_with_step_pass() -> None:
    prog = load_program(EXAMPLES / "memory_boundary_contract.yaml")
    res = compile_and_run(prog)
    assert res["verdict"] == "UNKNOWN"
    clauses = {c["name"]: c["verdict"] for c in res["evidence"]["clauses"]}
    assert clauses["left_basin"] == "UNKNOWN"
    assert clauses["right_basin"] == "UNKNOWN"
    assert clauses["persistent_wall_step"] == "PASS"
    assert res["observables"]["final_step_mV"] >= 25.0
    assert res["observables"]["final_active_fraction"] == 0.0
