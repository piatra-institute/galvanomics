"""SHA-256-verified empirical replay adapters (Chen 2024 Pasca lab & Cole 2019 CFPS benchmarks).

Reads ``chen2024_fig4.xlsx`` and ``chen2024_fig3.xlsx`` directly from a local file OR from
inside ``chats/biological-compiler-export/assets/physiology-workbench.zip``, and replays
Cole et al. 2019 Table S1 multi-day CFPS within-day dispersion, using only the Python
standard library and evaluating 3-valued ``FeatureContract``s over published measurements.
"""

from __future__ import annotations

import csv
import hashlib
import io
import math
import os
import statistics
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from typing import Any
from xml.etree import ElementTree
from zipfile import ZipFile

from biocompiler.cache import IncrementalDAG
from biocompiler.contracts import evaluate_contract
from biocompiler.ir import ClauseSpec, FeatureContract, InstrumentModel, TargetManifest

CHEN2024_FIG4_SHA256 = "76923cd31ad6a61484014e734264596dacd79a48f7db8ef1e7aed5f9fdea8ed8"
CHEN2024_FIG3_SHA256 = "1aeeb79eb5ab6c478f430873a1bc3244b9ce5680f572753a3b861e2051d18560"
COLE2019_UPSTREAM_PDF_SHA256 = (
    "b86566d27d4f3ac9d77fb27eab9ab87e56929f49384af048fb5774f22f77448d"
)

DEFAULT_WORKBENCH_ZIP = (
    Path(__file__).resolve().parents[4]
    / "chats"
    / "biological-compiler-export"
    / "assets"
    / "physiology-workbench.zip"
)
DEFAULT_COLE2019_CSV = (
    Path(__file__).resolve().parents[2] / "data" / "cole2019_table_s1_daily_cv.csv"
)

ZIP_FIG4_MEMBER = "physiology-workbench/empirical/chen2024_fig4.xlsx"
ZIP_FIG3_MEMBER = "physiology-workbench/empirical/chen2024_fig3.xlsx"

# Group name, frequency column, jump-length column, caption cell count (Chen et al. 2024 Fig. 4).
CHEN2024_FIG4_GROUPS: tuple[tuple[str, str, str, int], ...] = (
    ("control_baseline", "G", "N", 13),
    ("TS_baseline", "F", "M", 16),
    ("control_scrambled", "C", "J", 30),
    ("TS_scrambled", "B", "I", 37),
    ("TS_ASO14", "D", "K", 38),
    ("TS_ASO17", "E", "L", 26),
)
CHEN2024_POST_GROUPS = ("control_scrambled", "TS_scrambled", "TS_ASO14", "TS_ASO17")

# Group, starting column, ending column for Fura-2 340/380 traces (Chen et al. 2024 Fig. 3b).
CHEN2024_FIG3B_TRACE_BLOCKS: tuple[tuple[str, str, str], ...] = (
    ("control_scrambled", "C", "BX"),
    ("TS_scrambled", "BY", "EN"),
    ("TS_ASO14", "EO", "HX"),
)
# Group, worksheet column, reported source cell-line count (Chen et al. 2024 Fig. 3f).
CHEN2024_FIG3F_CURRENT_COLUMNS: tuple[tuple[str, str, int], ...] = (
    ("control_scrambled", "B", 2),
    ("TS_scrambled", "C", 2),
    ("TS_ASO17", "D", 2),
    ("TS_ASO14", "E", 1),
)


def _load_xlsx_bytes(source: Path, zip_member: str = ZIP_FIG4_MEMBER) -> bytes:
    if source.suffix == ".zip":
        with ZipFile(source) as zf:
            return zf.read(zip_member)
    return source.read_bytes()


def _column_id(letters: str) -> int:
    value = 0
    for letter in letters:
        value = value * 26 + ord(letter) - ord("A") + 1
    return value


def _numeric_rows_from_sheet(sheet_bytes: bytes) -> list[tuple[int, dict[int, float]]]:
    tree = ElementTree.fromstring(sheet_bytes)
    rows: list[tuple[int, dict[int, float]]] = []
    for source_row in tree.findall(".//{*}row"):
        row_attr = source_row.get("r")
        if row_attr is None:
            continue
        values: dict[int, float] = {}
        for cell in source_row.findall("{*}c"):
            val = cell.findtext("{*}v")
            ref = cell.get("r")
            if val is None or ref is None or cell.get("t") not in (None, "n"):
                continue
            col = ref.rstrip("0123456789")
            values[_column_id(col)] = float(val)
        rows.append((int(row_attr), values))
    return rows


def parse_chen2024_fig4_bytes(
    raw_bytes: bytes, *, verify_sha256: bool = True
) -> tuple[str, list[dict[str, Any]]]:
    """Parse Chen et al. 2024 Fig. 4 paired jump-frequency and jump-length cells."""
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if verify_sha256 and digest != CHEN2024_FIG4_SHA256:
        raise ValueError(
            f"Chen 2024 Fig. 4 SHA-256 mismatch: got {digest}, expected {CHEN2024_FIG4_SHA256}"
        )
    with ZipFile(io.BytesIO(raw_bytes)) as workbook:
        sheet = ElementTree.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    data: dict[str, float] = {}
    for cell in sheet.findall(".//{*}c"):
        val = cell.findtext("{*}v")
        ref = cell.get("r")
        if ref is not None and val is not None and cell.get("t") in (None, "n"):
            data[ref] = float(val)

    records: list[dict[str, Any]] = []
    rows = sheet.findall(".//{*}row")
    for group, freq_col, len_col, _ in CHEN2024_FIG4_GROUPS:
        for row in rows:
            row_id = row.get("r")
            if row_id is None:
                continue
            fref, lref = f"{freq_col}{row_id}", f"{len_col}{row_id}"
            if (fref in data) != (lref in data):
                raise ValueError(f"Incomplete paired cell record: {fref}, {lref}")
            if fref in data:
                records.append(
                    {
                        "group": group,
                        "frequency_cell": fref,
                        "length_cell": lref,
                        "jumps_per_hour": data[fref],
                        "mean_jump_length_um": data[lref],
                    }
                )
    return digest, records


def _one_way_anova(samples: list[list[float]]) -> dict[str, float | int]:
    n = sum(len(s) for s in samples)
    grand = statistics.fmean(v for s in samples for v in s)
    between = sum(len(s) * (statistics.fmean(s) - grand) ** 2 for s in samples)
    within = sum((v - statistics.fmean(s)) ** 2 for s in samples for v in s)
    df_b, df_w = len(samples) - 1, n - len(samples)
    return {
        "df_between": df_b,
        "df_within": df_w,
        "F": (between / df_b) / (within / df_w),
    }


def analyze_chen2024_fig4(
    records: list[dict[str, Any]],
    *,
    source_sha256: str = CHEN2024_FIG4_SHA256,
    dag: IncrementalDAG | None = None,
) -> dict[str, Any]:
    """Reproduce Chen et al. 2024 Fig. 4 summaries & ANOVAs via an optional IncrementalDAG."""
    dag = dag or IncrementalDAG()
    dag.reset_stats()
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for rec in records:
        grouped[rec["group"]].append(rec)

    freq_keys: dict[str, str] = {}
    len_keys: dict[str, str] = {}
    group_summaries: list[dict[str, Any]] = []

    for group, _, _, caption_n in CHEN2024_FIG4_GROUPS:
        rows = grouped[group]
        f_vals = [r["jumps_per_hour"] for r in rows]
        l_vals = [r["mean_jump_length_um"] for r in rows]
        fk, _ = dag.leaf(f"{group}:freq_raw", f_vals)
        lk, _ = dag.leaf(f"{group}:len_raw", l_vals)

        f_sum_k, f_mean = dag.compute(
            f"{group}:mean_freq", {"raw": fk}, lambda vs=f_vals: statistics.fmean(vs)
        )
        l_sum_k, l_mean = dag.compute(
            f"{group}:mean_len", {"raw": lk}, lambda vs=l_vals: statistics.fmean(vs)
        )
        freq_keys[group] = f_sum_k
        len_keys[group] = l_sum_k
        group_summaries.append(
            {
                "group": group,
                "source_pairs": len(rows),
                "caption_cells": caption_n,
                "count_matches_caption": len(rows) == caption_n,
                "mean_jumps_per_hour": f_mean,
                "mean_jump_length_um": l_mean,
            }
        )

    post_freq_deps = {g: freq_keys[g] for g in CHEN2024_POST_GROUPS}
    post_len_deps = {g: len_keys[g] for g in CHEN2024_POST_GROUPS}
    _, f_anova = dag.compute(
        "post_anova:jumps_per_hour",
        post_freq_deps,
        lambda: _one_way_anova(
            [[r["jumps_per_hour"] for r in grouped[g]] for g in CHEN2024_POST_GROUPS]
        ),
    )
    _, l_anova = dag.compute(
        "post_anova:mean_jump_length_um",
        post_len_deps,
        lambda: _one_way_anova(
            [[r["mean_jump_length_um"] for r in grouped[g]] for g in CHEN2024_POST_GROUPS]
        ),
    )

    tests = {}
    for field, res, ref, digits in (
        ("jumps_per_hour", dict(f_anova), 14.03, 2),
        ("mean_jump_length_um", dict(l_anova), 5.648, 3),
    ):
        res["reported_F"] = ref
        res["matches_reported_precision"] = (
            res["df_between"] == 3
            and res["df_within"] == 125
            and math.isclose(res["F"], ref, rel_tol=0.0, abs_tol=0.5 * 10.0 ** (-digits))
        )
        tests[field] = res

    return {
        "source_sha256": source_sha256,
        "pairs": len(records),
        "groups": group_summaries,
        "post_exposure_anova": tests,
        "cache_stats": {
            "derived_recomputed": [
                n for n in dag.stats.recomputed if not n.endswith("_raw")
            ],
            "derived_reused": [n for n in dag.stats.reused if not n.endswith("_raw")],
        },
        "unavailable": [
            "all-eligible-cell denominator (stationary/excluded cells)",
            "individual trajectories and event timestamps",
            "donor, batch, and assembloid IDs per cell",
            "within-cell linkage across observation periods",
        ],
    }


def replay_chen2024_fig4(
    source: Path = DEFAULT_WORKBENCH_ZIP,
    *,
    dag: IncrementalDAG | None = None,
    verify_sha256: bool = True,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Load, SHA-256 verify, and analyze Chen et al. 2024 Fig. 4 from xlsx or workbench zip."""
    resolved = source
    if resolved == DEFAULT_WORKBENCH_ZIP and not resolved.exists():
        env_path = os.environ.get("CHEN2024_XLSX")
        if env_path:
            resolved = Path(env_path)
    raw = _load_xlsx_bytes(resolved, ZIP_FIG4_MEMBER)
    digest, records = parse_chen2024_fig4_bytes(raw, verify_sha256=verify_sha256)
    return analyze_chen2024_fig4(records, source_sha256=digest, dag=dag), records


def _automatic_fura2_residual(trace: list[float]) -> float:
    """Normalized post-depolarization residual using earliest global peak + 25 frames."""
    peak = max(range(len(trace)), key=trace.__getitem__)
    if peak + 25 >= len(trace) or trace[peak] <= trace[4]:
        raise ValueError("Residual requires a peak above frame 5 and a 25-frame follow-up.")
    return (trace[peak + 25] - trace[4]) / (trace[peak] - trace[4])


def parse_chen2024_fig3_bytes(
    raw_bytes: bytes, *, verify_sha256: bool = True
) -> tuple[str, dict[str, list[list[float]]], dict[str, list[float]]]:
    """Parse Chen et al. 2024 Fig. 3b Fura-2 traces (sheet1) and Fig. 3f currents (sheet3)."""
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if verify_sha256 and digest != CHEN2024_FIG3_SHA256:
        raise ValueError(
            f"Chen 2024 Fig. 3 SHA-256 mismatch: got {digest}, expected {CHEN2024_FIG3_SHA256}"
        )
    with ZipFile(io.BytesIO(raw_bytes)) as archive:
        rows_s1 = _numeric_rows_from_sheet(archive.read("xl/worksheets/sheet1.xml"))
        rows_s3 = _numeric_rows_from_sheet(archive.read("xl/worksheets/sheet3.xml"))

    traces: dict[str, list[list[float]]] = {}
    for group, first, last in CHEN2024_FIG3B_TRACE_BLOCKS:
        cols = range(_column_id(first), _column_id(last) + 1)
        group_traces: list[list[float]] = []
        for number, values in rows_s1:
            if number < 4 or not any(c in values for c in cols):
                continue
            if not all(c in values for c in cols):
                raise ValueError(f"Incomplete {group} Fura-2 trace at source row {number}")
            group_traces.append([values[c] for c in cols])
        traces[group] = group_traces

    currents: dict[str, list[float]] = {}
    for name, col, _ in CHEN2024_FIG3F_CURRENT_COLUMNS:
        key = _column_id(col)
        currents[name] = [vals[key] for idx, vals in rows_s3 if idx >= 4 and key in vals]

    return digest, traces, currents


def analyze_chen2024_fig3(
    traces: dict[str, list[list[float]]],
    currents: dict[str, list[float]],
    *,
    source_sha256: str = CHEN2024_FIG3_SHA256,
) -> dict[str, Any]:
    """Reproduce Chen et al. 2024 Fig. 3b/3f summaries and evaluate 3-valued FeatureContract."""
    optical: dict[str, dict[str, Any]] = {}
    for name, _, _ in CHEN2024_FIG3B_TRACE_BLOCKS:
        grp = traces[name]
        mean_trace = [statistics.fmean(frame) for frame in zip(*grp)]
        individual = statistics.fmean(_automatic_fura2_residual(row) for row in grp)
        aggregated_first = _automatic_fura2_residual(mean_trace)
        optical[name] = {
            "cells": len(grp),
            "frames_per_cell": len(mean_trace),
            "mean_of_cellwise_normalized_residuals": individual,
            "normalized_residual_of_mean_trace": aggregated_first,
            "aggregate_first_minus_cellwise": aggregated_first - individual,
        }

    patch_groups: dict[str, dict[str, Any]] = {}
    anova_samples: list[list[float]] = []
    site_means: list[float | None] = []
    site_sems: list[float | None] = []
    for name, _, line_count in CHEN2024_FIG3F_CURRENT_COLUMNS:
        obs = currents[name]
        anova_samples.append(obs)
        mean_val = statistics.fmean(obs)
        sem_val = statistics.stdev(obs) / math.sqrt(len(obs)) if len(obs) > 1 else 0.0
        patch_groups[name] = {
            "cells": len(obs),
            "reported_source_cell_lines": line_count,
            "mean_inactivation_at_2s_percent": mean_val,
            "sem_inactivation_at_2s_percent": sem_val,
        }
        site_means.append(mean_val)
        site_sems.append(sem_val)

    anova = dict(_one_way_anova(anova_samples))
    anova["reported_F"] = 25.34
    anova["matches_reported_precision"] = (
        anova["df_between"] == 3
        and anova["df_within"] == 56
        and math.isclose(float(anova["F"]), 25.34, rel_tol=0.0, abs_tol=0.005)
    )

    # Site 5 represents single-cell identity linkage across Fig. 3f, Fig. 3b, and Fig. 4
    # (unavailable in the published archive -> evaluates honestly to UNKNOWN).
    site_means.append(None)
    site_sems.append(None)

    contract = FeatureContract(
        name="chen2024_fig3_cav12_inactivation_and_linkage",
        quantity="inactivation_pct",
        unit="%",
        frame="hco_neuron_group_1_ctrl_2_ts_3_aso17_4_aso14_5_paired_fura2",
        n_sites=5,
        clauses=(
            ClauseSpec(
                name="ts_inactivation_deficit_vs_control",
                operation="difference",
                sites=(1, 2),
                maximum=-20.0,
                description="Timothy syndrome G406R slows Ba2+ inactivation by >= 20 pp at 2 s",
            ),
            ClauseSpec(
                name="aso17_inactivation_rescue_vs_ts",
                operation="difference",
                sites=(2, 3),
                minimum=15.0,
                description="Exon-8A ASO.17 restores Ba2+ inactivation by >= 15 pp vs TS",
            ),
            ClauseSpec(
                name="aso14_inactivation_rescue_vs_ts",
                operation="difference",
                sites=(2, 4),
                minimum=20.0,
                description="Exon-8A ASO.14 restores Ba2+ inactivation by >= 20 pp vs TS",
            ),
            ClauseSpec(
                name="cross_assay_single_cell_linkage",
                operation="difference",
                sites=(2, 5),
                minimum=-100.0,
                maximum=100.0,
                description="Single-cell linkage between patch-clamp (3f) and Fura-2/migration",
            ),
        ),
    )
    target = TargetManifest(
        target_id="chen2024_hco_cav12",
        species="Homo sapiens",
        preparation="human cortical organoid neurons (whole-cell Ba2+ patch clamp + Fura-2)",
        supported_quantities=("inactivation_pct",),
        spatial_dimensions=1,
        resolves_individual_events=False,
    )
    instrument = InstrumentModel(
        name="whole_cell_barium_patch_clamp_2s",
        kind="patch_clamp",
        quantity="inactivation_pct",
        unit="%",
        local_error_halfwidth=0.0,
        shared_offset_bound=0.0,
        source="Chen et al. 2024 Nature Fig. 3f (MOESM5_ESM.xlsx)",
    )
    unavailable = [
        "single-cell identity linking Fig. 3b Fura-2, Fig. 3f patch clamp, and Fig. 4 migration",
        "manual peak frame selections used for published Fig. 3c summary bars",
        "uncalibrated cytosolic [Ca2+]i conversion from Fura-2 340/380 excitation ratios",
        "per-cell organoid/donor line assignment inside multi-line Fig. 3f columns",
    ]
    evidence = evaluate_contract(
        contract,
        target,
        instrument,
        site_means,
        local_errors=site_sems,
        source_sha256=source_sha256,
        unavailable=unavailable,
    )

    return {
        "source_sha256": source_sha256,
        "total_optical_cells": sum(v["cells"] for v in optical.values()),
        "total_patched_cells": sum(v["cells"] for v in patch_groups.values()),
        "figure_3b_fura_2_ratio_automatic_peak": optical,
        "figure_3f_barium_current_inactivation": {
            "groups": patch_groups,
            "one_way_anova": anova,
        },
        "identity_across_figures_3b_3f_and_4": "unavailable",
        "contract_evaluation": evidence.model_dump(mode="json"),
        "unavailable": unavailable,
    }


def replay_chen2024_fig3(
    source: Path = DEFAULT_WORKBENCH_ZIP,
    *,
    verify_sha256: bool = True,
) -> dict[str, Any]:
    """Load, SHA-256 verify, and analyze Chen et al. 2024 Fig. 3b/3f from xlsx or zip."""
    resolved = source
    if resolved == DEFAULT_WORKBENCH_ZIP and not resolved.exists():
        env_path = os.environ.get("CHEN2024_FIG3_XLSX")
        if env_path:
            resolved = Path(env_path)
    raw = _load_xlsx_bytes(resolved, ZIP_FIG3_MEMBER)
    digest, traces, currents = parse_chen2024_fig3_bytes(raw, verify_sha256=verify_sha256)
    return analyze_chen2024_fig3(traces, currents, source_sha256=digest)


def replay_cole2019_cv(csv_path: Path = DEFAULT_COLE2019_CSV) -> dict[str, Any]:
    """Replay Cole et al. 2019 Table S1 within-day CFPS CVs under a 3-valued FeatureContract."""
    raw_bytes = csv_path.read_bytes()
    csv_sha256 = hashlib.sha256(raw_bytes).hexdigest()

    groups: dict[str, dict[int, tuple[int, Decimal]]] = defaultdict(dict)
    with csv_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            series = row["series"]
            day = int(row["day"])
            reps = int(row["replicate_reactions_on_day"])
            if day in groups[series]:
                raise ValueError(f"Duplicate summary for {series} day {day}")
            groups[series][day] = (reps, Decimal(row["cv_fraction"]) * 100)

    series_summaries: dict[str, dict[str, Any]] = {}
    for series in sorted(groups):
        by_day = groups[series]
        if set(by_day) != {1, 2, 3, 4, 5}:
            raise ValueError(f"Expected all five days (1..5) for {series}")
        ordered = [by_day[d] for d in range(1, 6)]
        reps_per_day = ordered[0][0]
        vals_dec = [v for _, v in ordered]
        vals_flt = [float(v) for v in vals_dec]
        mean_cv = float(sum(vals_dec) / len(vals_dec))
        sem_cv = statistics.stdev(vals_flt) / math.sqrt(len(vals_flt))
        series_summaries[series] = {
            "days": len(vals_dec),
            "replicate_reactions_per_day": reps_per_day,
            "total_reactions": sum(r for r, _ in ordered),
            "daily_within_day_cv_percent": vals_flt,
            "minimum_within_day_cv_percent": float(min(vals_dec)),
            "maximum_within_day_cv_percent": float(max(vals_dec)),
            "unweighted_mean_of_within_day_cv_percent": mean_cv,
            "sem_across_days_cv_percent": sem_cv,
            "pooled_cv_across_days": None,
        }

    fresh = series_summaries["baseline_fresh"]
    acoustic = series_summaries["acoustic_handling"]

    contract = FeatureContract(
        name="cole2019_cfps_within_vs_cross_day_dispersion",
        quantity="cv_pct",
        unit="%",
        frame="cfps_1_fresh_within_day_2_acoustic_within_day_3_fresh_pooled_4_acoustic_pooled",
        n_sites=4,
        clauses=(
            ClauseSpec(
                name="fresh_within_day_cv_le_10pct",
                operation="mean",
                sites=(1,),
                maximum=10.0,
                description="Fresh-reagent within-day CFPS CV stays <= 10%",
            ),
            ClauseSpec(
                name="acoustic_within_day_cv_le_10pct",
                operation="mean",
                sites=(2,),
                maximum=10.0,
                description="Acoustic-handling within-day CFPS CV stays <= 10%",
            ),
            ClauseSpec(
                name="acoustic_vs_fresh_within_day_parity",
                operation="difference",
                sites=(1, 2),
                minimum=-3.0,
                maximum=3.0,
                description="Acoustic handling matches fresh pipette handling within +-3 pp CV",
            ),
            ClauseSpec(
                name="pooled_multi_day_cv_le_15pct",
                operation="mean",
                sites=(3, 4),
                maximum=15.0,
                description="Pooled multi-day CV across days 1..5 (unidentifiable from daily CVs)",
            ),
        ),
    )
    target = TargetManifest(
        target_id="cole2019_cfps_table_s1",
        species="Escherichia coli (cell-free extract)",
        preparation="multi-day CFPS reagent handling benchmark (Army site, Table S1)",
        supported_quantities=("cv_pct",),
        spatial_dimensions=1,
        resolves_individual_events=False,
    )
    instrument = InstrumentModel(
        name="cole2019_published_daily_cv_table",
        kind="empirical_table",
        quantity="cv_pct",
        unit="%",
        local_error_halfwidth=0.0,
        shared_offset_bound=0.0,
        source="Cole et al. 2019 ACS Synth. Biol. 10.1021/acssynbio.9b00178 Table S1",
    )
    unavailable = [
        "per-day mean yield mu_d (cancels inside daily CV = sigma_d / mu_d)",
        "individual reaction fluorescence values (40 fresh + 100 acoustic reactions)",
        "pooled multi-day variance across days 1..5 without day-level scale factors",
    ]
    evidence = evaluate_contract(
        contract,
        target,
        instrument,
        (
            fresh["unweighted_mean_of_within_day_cv_percent"],
            acoustic["unweighted_mean_of_within_day_cv_percent"],
            fresh["pooled_cv_across_days"],
            acoustic["pooled_cv_across_days"],
        ),
        local_errors=(
            fresh["sem_across_days_cv_percent"],
            acoustic["sem_across_days_cv_percent"],
            None,
            None,
        ),
        source_sha256=csv_sha256,
        unavailable=unavailable,
    )

    return {
        "study": "Cole et al. 2019 (ACS Synth. Biol., DOI: 10.1021/acssynbio.9b00178, Table S1)",
        "csv_sha256": csv_sha256,
        "upstream_supplement_pdf_sha256": COLE2019_UPSTREAM_PDF_SHA256,
        "published_intersite_exchange_cv_percent": 40.3,
        "series": series_summaries,
        "contract_evaluation": evidence.model_dump(mode="json"),
        "unavailable": unavailable,
    }
