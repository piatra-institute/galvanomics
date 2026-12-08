"""Empirical replay tests: Chen et al. 2024 Fig. 4 reproduction & incremental edit check."""

from __future__ import annotations

import copy
import math
import os
import zipfile
from pathlib import Path

import pytest

from biocompiler.cache import IncrementalDAG
from biocompiler.empirical import (
    CHEN2024_FIG4_GROUPS,
    CHEN2024_FIG4_SHA256,
    DEFAULT_WORKBENCH_ZIP,
    analyze_chen2024_fig4,
    replay_chen2024_fig4,
)


def _write_minimal_chen_xlsx(path: Path) -> Path:
    """Create a self-contained valid .xlsx matching Chen 2024 Fig. 4 columns B..G & I..N."""
    # Columns per group in CHEN2024_FIG4_GROUPS: (group, freq_col, len_col, caption_n).
    freq_by_group = {
        "control_baseline": [0.40, 0.44, 0.48],
        "TS_baseline": [1.18, 1.24, 1.30],
        "control_scrambled": [0.42, 0.46, 0.44],
        "TS_scrambled": [1.15, 1.22, 1.18],
        "TS_ASO14": [0.50, 0.48, 0.52],
        "TS_ASO17": [0.55, 0.52, 0.58],
    }
    len_by_group = {
        "control_baseline": [38.0, 39.0, 37.8],
        "TS_baseline": [26.0, 25.5, 26.8],
        "control_scrambled": [37.5, 38.2, 38.0],
        "TS_scrambled": [25.5, 26.2, 25.9],
        "TS_ASO14": [36.5, 37.2, 36.8],
        "TS_ASO17": [35.8, 36.4, 36.0],
    }
    rows_xml: list[str] = []
    for row_idx in range(3):
        rnum = row_idx + 2
        cells = []
        for grp, fcol, lcol, _ in CHEN2024_FIG4_GROUPS:
            cells.append(f'<c r="{fcol}{rnum}"><v>{freq_by_group[grp][row_idx]}</v></c>')
            cells.append(f'<c r="{lcol}{rnum}"><v>{len_by_group[grp][row_idx]}</v></c>')
        rows_xml.append(f'<row r="{rnum}">{"".join(cells)}</row>')
    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f"<sheetData>{''.join(rows_xml)}</sheetData></worksheet>"
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
    return path


def test_empirical_parser_sha_guard_anova_and_cache_always_run_offline(tmp_path: Path) -> None:
    """Always runs in a clean git checkout without needing external archives."""
    xlsx = _write_minimal_chen_xlsx(tmp_path / "synthetic_fig4.xlsx")
    # Strict SHA-256 verification must reject a non-matching workbook!
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        replay_chen2024_fig4(xlsx, verify_sha256=True)

    # With verify_sha256=False, full parser + ANOVA + incremental cache runs cleanly.
    dag = IncrementalDAG()
    summary, records = replay_chen2024_fig4(xlsx, dag=dag, verify_sha256=False)
    assert summary["pairs"] == 18
    assert summary["post_exposure_anova"]["jumps_per_hour"]["F"] > 100.0
    assert summary["post_exposure_anova"]["mean_jump_length_um"]["F"] > 100.0
    # Editing one cell selectively invalidates exactly 2 of 14 derived summaries!
    edited = copy.deepcopy(records)
    hit = next(r for r in edited if r["group"] == "TS_scrambled")
    hit["mean_jump_length_um"] += 2.0
    summary_edit = analyze_chen2024_fig4(edited, dag=dag)
    assert len(summary_edit["cache_stats"]["derived_recomputed"]) == 2
    assert len(summary_edit["cache_stats"]["derived_reused"]) == 12


def _resolve_public_chen_source() -> Path | None:
    env = os.environ.get("CHEN2024_XLSX")
    if env and Path(env).is_file():
        return Path(env)
    if DEFAULT_WORKBENCH_ZIP.is_file():
        return DEFAULT_WORKBENCH_ZIP
    return None


@pytest.mark.skipif(
    _resolve_public_chen_source() is None,
    reason="Set CHEN2024_XLSX to publisher MOESM6 xlsx (see docs/reproduce-chen2024.md)",
)
def test_chen2024_fig4_reproduces_anova_and_flags_caption_mismatch() -> None:
    """Reproduce F(3,125)=14.03 & 5.648, catch 35 vs 37 discrepancy, and verify 2/14 cache edit."""
    src = _resolve_public_chen_source()
    assert src is not None
    dag = IncrementalDAG()
    summary, records = replay_chen2024_fig4(src, dag=dag)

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
