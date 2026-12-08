"""SHA-256-verified empirical replay adapters (Chen 2024 Pasca lab & cornea benchmarks).

Reads ``chen2024_fig4.xlsx`` and ``chen2024_fig3.xlsx`` directly from a local file OR from
inside ``chats/biological-compiler-export/assets/physiology-workbench.zip`` using only the
Python standard library (``zipfile`` + ``xml.etree.ElementTree``).
"""

from __future__ import annotations

import hashlib
import io
import math
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any
from xml.etree import ElementTree
from zipfile import ZipFile

from biocompiler.cache import IncrementalDAG

CHEN2024_FIG4_SHA256 = "76923cd31ad6a61484014e734264596dacd79a48f7db8ef1e7aed5f9fdea8ed8"
DEFAULT_WORKBENCH_ZIP = (
    Path(__file__).resolve().parents[4]
    / "chats"
    / "biological-compiler-export"
    / "assets"
    / "physiology-workbench.zip"
)
ZIP_FIG4_MEMBER = "physiology-workbench/empirical/chen2024_fig4.xlsx"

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


def _load_xlsx_bytes(source: Path, zip_member: str = ZIP_FIG4_MEMBER) -> bytes:
    if source.suffix == ".zip":
        with ZipFile(source) as zf:
            return zf.read(zip_member)
    return source.read_bytes()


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
    raw = _load_xlsx_bytes(source, ZIP_FIG4_MEMBER)
    digest, records = parse_chen2024_fig4_bytes(raw, verify_sha256=verify_sha256)
    return analyze_chen2024_fig4(records, source_sha256=digest, dag=dag), records
