"""Empirical replay tests: Chen et al. 2024 Fig. 4 reproduction & incremental edit check."""

from __future__ import annotations

import copy
import math

import pytest

from biocompiler.cache import IncrementalDAG
from biocompiler.empirical import (
    CHEN2024_FIG4_SHA256,
    DEFAULT_WORKBENCH_ZIP,
    analyze_chen2024_fig4,
    replay_chen2024_fig4,
)


@pytest.mark.skipif(
    not DEFAULT_WORKBENCH_ZIP.exists(),
    reason="local biological-compiler-export zip archive not present",
)
def test_chen2024_fig4_reproduces_anova_and_flags_caption_mismatch() -> None:
    """Reproduce F(3,125)=14.03 & 5.648, catch 35 vs 37 discrepancy, and verify 2/14 cache edit."""
    dag = IncrementalDAG()
    summary, records = replay_chen2024_fig4(DEFAULT_WORKBENCH_ZIP, dag=dag)

    assert summary["source_sha256"] == CHEN2024_FIG4_SHA256
    assert summary["pairs"] == 158
    by_group = {g["group"]: g for g in summary["groups"]}
    # Caption claims 37 cells in TS_scrambled; workbook holds 35 paired rows.
    assert by_group["TS_scrambled"]["caption_cells"] == 37
    assert by_group["TS_scrambled"]["source_pairs"] == 35
    assert by_group["TS_scrambled"]["count_matches_caption"] is False

    # Published F statistics match to printed precision.
    anova = summary["post_exposure_anova"]
    assert anova["jumps_per_hour"]["matches_reported_precision"] is True
    assert anova["mean_jump_length_um"]["matches_reported_precision"] is True
    assert math.isclose(anova["jumps_per_hour"]["F"], 14.027477, rel_tol=1e-5)
    assert math.isclose(anova["mean_jump_length_um"]["F"], 5.648014, rel_tol=1e-5)

    # Identical replay reuses all 14 derived summaries (12 group means + 2 ANOVAs).
    summary2 = analyze_chen2024_fig4(records, dag=dag)
    assert len(summary2["cache_stats"]["derived_reused"]) == 14
    assert len(summary2["cache_stats"]["derived_recomputed"]) == 0

    # Hypothetical +1.0 um edit to cell I4 in a copy recomputes exactly 2 of 14 derived nodes!
    edited = copy.deepcopy(records)
    hit = next(r for r in edited if r["length_cell"] == "I4")
    hit["mean_jump_length_um"] += 1.0
    summary_edit = analyze_chen2024_fig4(edited, dag=dag)
    assert len(summary_edit["cache_stats"]["derived_recomputed"]) == 2
    assert len(summary_edit["cache_stats"]["derived_reused"]) == 12

    # Clean replay on the edited copy agrees to machine precision.
    clean_edit = analyze_chen2024_fig4(edited)
    assert math.isclose(
        summary_edit["post_exposure_anova"]["mean_jump_length_um"]["F"],
        clean_edit["post_exposure_anova"]["mean_jump_length_um"]["F"],
        rel_tol=1e-12,
    )
    assert math.isclose(
        summary_edit["post_exposure_anova"]["jumps_per_hour"]["F"],
        anova["jumps_per_hour"]["F"],
        rel_tol=1e-12,
    )
