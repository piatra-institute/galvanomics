"""Empirical replay tests: Chen et al. 2024 Fig. 4 & Fig. 3, and Cole et al. 2019 Table S1."""

from __future__ import annotations

import copy
import math
import os
import zipfile
from pathlib import Path

import pytest

from biocompiler.cache import IncrementalDAG
from biocompiler.empirical import (
    CHEN2024_FIG3_SHA256,
    CHEN2024_FIG3B_TRACE_BLOCKS,
    CHEN2024_FIG3F_CURRENT_COLUMNS,
    CHEN2024_FIG4_GROUPS,
    CHEN2024_FIG4_SHA256,
    DEFAULT_WORKBENCH_ZIP,
    _column_id,
    analyze_chen2024_fig4,
    replay_chen2024_fig3,
    replay_chen2024_fig4,
    replay_cole2019_cv,
)


def _col_letters(col_idx_1based: int) -> str:
    out: list[str] = []
    n = col_idx_1based
    while n > 0:
        n, rem = divmod(n - 1, 26)
        out.append(chr(ord("A") + rem))
    return "".join(reversed(out))


def _write_minimal_chen_xlsx(path: Path) -> Path:
    """Create a self-contained valid .xlsx matching Chen 2024 Fig. 4 columns B..G & I..N."""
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


def _write_minimal_chen_fig3_xlsx(path: Path) -> Path:
    """Create a self-contained valid .xlsx matching Chen 2024 Fig. 3b (sheet1) & 3f (sheet3)."""
    s1_rows: list[str] = []
    for cell_idx, peak_shift in enumerate((10, 14)):
        rnum = 4 + cell_idx
        cells = []
        for grp, c_start, c_end in CHEN2024_FIG3B_TRACE_BLOCKS:
            c0, c1 = _column_id(c_start), _column_id(c_end)
            n_frames = c1 - c0 + 1
            tail = 0.65 if grp == "TS_scrambled" else 0.42
            amp = 1.0 + 0.4 * cell_idx
            for f in range(n_frames):
                col = _col_letters(c0 + f)
                if f <= 5:
                    val = 1.0
                elif f == peak_shift:
                    val = 1.0 + amp
                elif f > peak_shift:
                    decay = math.exp(-0.08 * (f - peak_shift))
                    val = 1.0 + amp * (tail + (1.0 - tail) * decay)
                else:
                    val = 1.0 + 0.5 * amp
                cells.append(f'<c r="{col}{rnum}"><v>{val:.6f}</v></c>')
        s1_rows.append(f'<row r="{rnum}">{"".join(cells)}</row>')

    currents_by_group = {
        "control_scrambled": [70.0, 71.5, 70.8],
        "TS_scrambled": [32.5, 34.0, 33.1],
        "TS_ASO17": [65.8, 67.1, 66.4],
        "TS_ASO14": [74.5, 75.8, 75.0],
    }
    s3_rows: list[str] = []
    for row_idx in range(3):
        rnum = 4 + row_idx
        cells = []
        for grp, col, _ in CHEN2024_FIG3F_CURRENT_COLUMNS:
            cells.append(f'<c r="{col}{rnum}"><v>{currents_by_group[grp][row_idx]}</v></c>')
        s3_rows.append(f'<row r="{rnum}">{"".join(cells)}</row>')

    wrap = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        "<sheetData>{body}</sheetData></worksheet>"
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/worksheets/sheet1.xml", wrap.format(body="".join(s1_rows)))
        zf.writestr("xl/worksheets/sheet3.xml", wrap.format(body="".join(s3_rows)))
    return path


def test_empirical_parser_sha_guard_anova_and_cache_always_run_offline(tmp_path: Path) -> None:
    """Always runs in a clean git checkout without needing external archives."""
    xlsx = _write_minimal_chen_xlsx(tmp_path / "synthetic_fig4.xlsx")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        replay_chen2024_fig4(xlsx, verify_sha256=True)

    dag = IncrementalDAG()
    summary, records = replay_chen2024_fig4(xlsx, dag=dag, verify_sha256=False)
    assert summary["pairs"] == 18
    assert summary["post_exposure_anova"]["jumps_per_hour"]["F"] > 100.0
    assert summary["post_exposure_anova"]["mean_jump_length_um"]["F"] > 100.0
    edited = copy.deepcopy(records)
    hit = next(r for r in edited if r["group"] == "TS_scrambled")
    hit["mean_jump_length_um"] += 2.0
    summary_edit = analyze_chen2024_fig4(edited, dag=dag)
    assert len(summary_edit["cache_stats"]["derived_recomputed"]) == 2
    assert len(summary_edit["cache_stats"]["derived_reused"]) == 12


def test_chen2024_fig3_offline_synthetic_noncommutativity_and_contract(tmp_path: Path) -> None:
    """Always runs offline: verifies Fig. 3 SHA guard, Fura-2 order gap, and 3-valued contract."""
    xlsx = _write_minimal_chen_fig3_xlsx(tmp_path / "synthetic_fig3.xlsx")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        replay_chen2024_fig3(xlsx, verify_sha256=True)

    summary = replay_chen2024_fig3(xlsx, verify_sha256=False)
    assert summary["total_optical_cells"] == 6
    assert summary["total_patched_cells"] == 12
    opt_ts = summary["figure_3b_fura_2_ratio_automatic_peak"]["TS_ASO14"]
    assert abs(opt_ts["aggregate_first_minus_cellwise"]) > 1e-4

    ev = summary["contract_evaluation"]
    assert ev["verdict"] == "UNKNOWN"
    by_clause = {c["name"]: c["verdict"] for c in ev["clauses"]}
    assert by_clause["ts_inactivation_deficit_vs_control"] == "PASS"
    assert by_clause["aso17_inactivation_rescue_vs_ts"] == "PASS"
    assert by_clause["aso14_inactivation_rescue_vs_ts"] == "PASS"
    assert by_clause["cross_assay_single_cell_linkage"] == "UNKNOWN"


def test_cole2019_cv_within_day_pass_and_cross_day_unknown() -> None:
    """Always runs offline against versioned Cole et al. 2019 Table S1 daily_cv.csv."""
    summary = replay_cole2019_cv()
    fresh = summary["series"]["baseline_fresh"]
    acoustic = summary["series"]["acoustic_handling"]
    assert fresh["days"] == 5
    assert fresh["total_reactions"] == 40
    assert math.isclose(fresh["unweighted_mean_of_within_day_cv_percent"], 7.08, abs_tol=1e-9)
    assert fresh["pooled_cv_across_days"] is None
    assert acoustic["days"] == 5
    assert acoustic["total_reactions"] == 100
    assert math.isclose(acoustic["unweighted_mean_of_within_day_cv_percent"], 7.10, abs_tol=1e-9)
    assert acoustic["pooled_cv_across_days"] is None

    ev = summary["contract_evaluation"]
    assert ev["verdict"] == "UNKNOWN"
    by_clause = {c["name"]: c["verdict"] for c in ev["clauses"]}
    assert by_clause["fresh_within_day_cv_le_10pct"] == "PASS"
    assert by_clause["acoustic_within_day_cv_le_10pct"] == "PASS"
    assert by_clause["acoustic_vs_fresh_within_day_parity"] == "PASS"
    assert by_clause["pooled_multi_day_cv_le_15pct"] == "UNKNOWN"


def _resolve_public_chen_source(env_var: str = "CHEN2024_XLSX") -> Path | None:
    env = os.environ.get(env_var)
    if env and Path(env).is_file():
        return Path(env)
    if DEFAULT_WORKBENCH_ZIP.is_file():
        return DEFAULT_WORKBENCH_ZIP
    return None


@pytest.mark.skipif(
    _resolve_public_chen_source("CHEN2024_XLSX") is None,
    reason="Set CHEN2024_XLSX to publisher MOESM6 xlsx (see docs/reproduce-chen2024.md)",
)
def test_chen2024_fig4_reproduces_anova_and_flags_caption_mismatch() -> None:
    """Reproduce F(3,125)=14.03 & 5.648, catch 35 vs 37 discrepancy, and verify 2/14 cache edit."""
    src = _resolve_public_chen_source("CHEN2024_XLSX")
    assert src is not None
    dag = IncrementalDAG()
    summary, records = replay_chen2024_fig4(src, dag=dag)

    assert summary["source_sha256"] == CHEN2024_FIG4_SHA256
    assert summary["pairs"] == 158
    by_group = {g["group"]: g for g in summary["groups"]}
    assert by_group["TS_scrambled"]["caption_cells"] == 37
    assert by_group["TS_scrambled"]["source_pairs"] == 35
    assert by_group["TS_scrambled"]["count_matches_caption"] is False

    anova = summary["post_exposure_anova"]
    assert anova["jumps_per_hour"]["matches_reported_precision"] is True
    assert anova["mean_jump_length_um"]["matches_reported_precision"] is True
    assert math.isclose(anova["jumps_per_hour"]["F"], 14.027477, rel_tol=1e-5)
    assert math.isclose(anova["mean_jump_length_um"]["F"], 5.648014, rel_tol=1e-5)

    summary2 = analyze_chen2024_fig4(records, dag=dag)
    assert len(summary2["cache_stats"]["derived_reused"]) == 14
    assert len(summary2["cache_stats"]["derived_recomputed"]) == 0

    edited = copy.deepcopy(records)
    hit = next(r for r in edited if r["length_cell"] == "I4")
    hit["mean_jump_length_um"] += 1.0
    summary_edit = analyze_chen2024_fig4(edited, dag=dag)
    assert len(summary_edit["cache_stats"]["derived_recomputed"]) == 2
    assert len(summary_edit["cache_stats"]["derived_reused"]) == 12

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


@pytest.mark.skipif(
    _resolve_public_chen_source("CHEN2024_FIG3_XLSX") is None,
    reason="Set CHEN2024_FIG3_XLSX to publisher MOESM5 xlsx (see docs/reproduce-chen2024.md)",
)
def test_chen2024_fig3_reproduces_cav12_anova_and_fura2_order_gap() -> None:
    """Reproduce Fig. 3f F(3,56)=25.34, Fig. 3b +0.0127 aggregation gap, and 3-valued contract."""
    src = _resolve_public_chen_source("CHEN2024_FIG3_XLSX")
    assert src is not None
    summary = replay_chen2024_fig3(src)

    assert summary["source_sha256"] == CHEN2024_FIG3_SHA256
    assert summary["total_optical_cells"] == 110
    assert summary["total_patched_cells"] == 60

    anova = summary["figure_3f_barium_current_inactivation"]["one_way_anova"]
    assert anova["df_between"] == 3
    assert anova["df_within"] == 56
    assert anova["matches_reported_precision"] is True
    assert math.isclose(anova["F"], 25.3405958, rel_tol=1e-5)

    groups = summary["figure_3f_barium_current_inactivation"]["groups"]
    for grp, expected in (
        ("control_scrambled", 70.781),
        ("TS_scrambled", 33.230),
        ("TS_ASO17", 66.453),
        ("TS_ASO14", 75.102),
    ):
        got = groups[grp]["mean_inactivation_at_2s_percent"]
        assert math.isclose(got, expected, abs_tol=1e-2)

    fura = summary["figure_3b_fura_2_ratio_automatic_peak"]
    assert math.isclose(
        fura["TS_ASO14"]["aggregate_first_minus_cellwise"], 0.01271595, abs_tol=1e-6
    )

    ev = summary["contract_evaluation"]
    assert ev["verdict"] == "UNKNOWN"
    by_clause = {c["name"]: c["verdict"] for c in ev["clauses"]}
    assert by_clause["ts_inactivation_deficit_vs_control"] == "PASS"
    assert by_clause["aso17_inactivation_rescue_vs_ts"] == "PASS"
    assert by_clause["aso14_inactivation_rescue_vs_ts"] == "PASS"
    assert by_clause["cross_assay_single_cell_linkage"] == "UNKNOWN"
