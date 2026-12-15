#!/usr/bin/env python3
"""Build a self-contained scientific monograph & evidence dashboard (docs/dashboard.html).

Reads all versioned audit/screen JSON records directly from packages/*/runs/*/result.json
plus optional bridge summaries and rendered Blender figures in docs/figures/. Zero external
CDN dependencies: opens offline in any modern browser.
"""

from __future__ import annotations

import base64
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
EPI_RUNS = ROOT / "packages" / "epithelium-solver" / "runs"
BETSE_RUNS = ROOT / "packages" / "betse-adapter" / "runs"
CG_RUNS = ROOT / "packages" / "cellgemma-adapter" / "runs"
CG_WORK = ROOT / "packages" / "cellgemma-adapter" / "data" / "work"
BIO_RUNS = ROOT / "packages" / "bio-compiler" / "runs"
FIGURES = ROOT / "docs" / "figures"
OUT_HTML = ROOT / "docs" / "dashboard.html"


def _load_json(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _img_data_uri(path: Path) -> str | None:
    if not path.exists():
        return None
    raw = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{raw}"


def collect_data() -> dict[str, Any]:
    scoreboard: list[dict[str, Any]] = []
    sources: list[tuple[str, Path, str]] = [
        ("BETSE 2D", BETSE_RUNS / "wound-default" / "result.json", "software_audit"),
        ("BETSE GHK", BETSE_RUNS / "ghk-audit" / "result.json", "software_audit"),
        ("BETSE Passive", BETSE_RUNS / "pump-blocked" / "result.json", "software_audit"),
        ("3D Prism Epithelium", EPI_RUNS / "epithelium" / "result.json", "software_audit"),
        ("Skin (160 µm)", EPI_RUNS / "skin" / "result.json", "software_audit"),
        ("Skin Wide (1.9 mm)", EPI_RUNS / "skin-wide" / "result.json", "software_audit"),
        ("Skin Followup", EPI_RUNS / "skin-wide-followup" / "result.json", "software_audit"),
        (
            "3D Scaling Benchmark (SC)",
            EPI_RUNS / "scaling-benchmark" / "result.json",
            "software_audit",
        ),
        (
            "Cornea Vibrating Probe (VP)",
            EPI_RUNS / "cornea-probe-forward" / "result.json",
            "software_audit",
        ),
        ("CellGemma Phase 0", CG_RUNS / "phase0" / "result.json", "software_audit"),
        (
            "Skin Amiloride (H1)",
            EPI_RUNS / "skin-amiloride" / "result.json",
            "retrospective_benchmark",
        ),
        ("Skin Rivals (R1)", EPI_RUNS / "skin-rivals" / "result.json", "retrospective_benchmark"),
        ("Skin Rivals B2", EPI_RUNS / "skin-rivals-b2" / "result.json", "retrospective_benchmark"),
        (
            "Skin Rivals C (R1c–R3c)",
            EPI_RUNS / "skin-rivals-c" / "result.json",
            "retrospective_benchmark",
        ),
        ("Rat Cornea (H2)", EPI_RUNS / "cornea" / "result.json", "retrospective_benchmark"),
        (
            "Rat Cornea GHK (H2b)",
            EPI_RUNS / "cornea-electrodiffusive" / "result.json",
            "retrospective_benchmark",
        ),
        ("Phase 3 Cornea (P3)", BIO_RUNS / "phase3-cornea" / "result.json", "in_silico_rehearsal"),
        ("Phase 3 Cornea D5", BIO_RUNS / "phase3-cornea-d5" / "result.json", "in_silico_rehearsal"),
        (
            "Phase 3 Cornea C3/C4",
            BIO_RUNS / "phase3-cornea-c3c4" / "result.json",
            "in_silico_rehearsal",
        ),
        ("Phase 3 Metrology", BIO_RUNS / "phase3-metrology" / "result.json", "in_silico_rehearsal"),
        (
            "Assembloid Rehearsal (AS)",
            BIO_RUNS / "assembloid-rehearsal" / "result.json",
            "in_silico_rehearsal",
        ),
        (
            "Bioelectric Memory (MEM/CL)",
            BIO_RUNS / "bioelectric-memory" / "result.json",
            "in_silico_rehearsal",
        ),
    ]
    for suite, path, category in sources:
        rec = _load_json(path)
        if not rec:
            continue
        for cid, entry in rec.get("checks", {}).items():
            if cid.startswith("contract:"):
                continue
            scoreboard.append(
                {
                    "suite": suite,
                    "category": category,
                    "id": cid,
                    "passed": bool(entry.get("passed")),
                    "tolerance": str(entry.get("tolerance", "")),
                    "detail": str(entry.get("detail", "")),
                }
            )

    width_bfi = _load_json(EPI_RUNS / "skin-width-bfi" / "result.json")
    bfi_series: dict[str, Any] = {}
    if width_bfi:
        raw_w = width_bfi.get("reported", {}).get("width-conditioned-BFI", {}).get("value", {})
        for key, item in raw_w.items():
            if not isinstance(item, dict) or "unblocked" not in item:
                continue
            unb = item["unblocked"]["bfi"]
            blk = item["primary"]["bfi"]
            bfi_series[key] = {
                "width_um": float(item["unblocked"]["wound_top_width_um"]),
                "edge_x_um": float(item["unblocked"]["wound_edge_x_um"]),
                "reduction_pct": float(item["amiloride_reduction_edge_0_100"]) * 100.0,
                "unblocked_0_100": abs(float(unb["field_edge_0_100"])),
                "amiloride_0_100": abs(float(blk["field_edge_0_100"])),
                "point_0_100": abs(float(item["unblocked"]["point_field_edge_0_100"])),
                "dist_um": [float(x) for x in unb["scan_distance_from_edge_um"]],
                "unblocked_field": [abs(float(v)) for v in unb["toward_wound_mV_per_mm"]],
                "amiloride_field": [abs(float(v)) for v in blk["toward_wound_mV_per_mm"]],
                "unblocked_pot": [float(v) for v in unb["potential_mV"]],
            }

    amil_rec = _load_json(EPI_RUNS / "skin-amiloride" / "result.json")
    h1_variants = (
        amil_rec.get("reported", {}).get("H1-variants", {}).get("value", {}).get("reductions", {})
        if amil_rec
        else {}
    )
    rivals_rec = _load_json(EPI_RUNS / "skin-rivals" / "result.json")
    rivals_data = (
        {
            "R1": rivals_rec.get("checks", {}).get("R1", {}).get("value", {}),
            "R2": rivals_rec.get("reported", {}).get("R2", {}).get("value", {}),
            "R3": rivals_rec.get("reported", {}).get("R3", {}).get("value", {}),
        }
        if rivals_rec
        else {}
    )

    cg_phase0 = _load_json(CG_RUNS / "phase0" / "result.json")
    g5_profiles: dict[str, list[dict[str, Any]]] = {}
    if cg_phase0:
        profs = cg_phase0.get("reported", {}).get("G5", {}).get("value", {}).get("profiles", {})
        for pname, pval in profs.items():
            if not pname.startswith("hpa:"):
                continue
            rows = []
            for sym, ginfo in pval.get("per_gene", {}).items():
                rows.append(
                    {
                        "symbol": sym,
                        "category": ginfo["category"],
                        "evidence": ginfo["evidence"],
                        "rank": ginfo["rank"],
                        "expr": round(float(ginfo["expression"]), 3)
                        if ginfo["expression"] is not None
                        else 0.0,
                        "visible": bool(ginfo["in_source_top_k"]),
                    }
                )
            rows.sort(key=lambda r: (r["rank"] is None, r["rank"] or 999999))
            g5_profiles[pname] = rows

    kc_screen = _load_json(CG_RUNS / "screen-keratinocyte-wound" / "result.json")
    tahoe_screen = _load_json(CG_RUNS / "screen-tahoe-epithelial" / "result.json")
    k562_screen = _load_json(CG_RUNS / "screen-k562-channels" / "result.json")

    def _compact_screen(rec: dict[str, Any] | None) -> list[dict[str, Any]]:
        if not rec:
            return []
        return [
            {
                "baseline": r["baseline"],
                "perturbation": r["perturbation_id"],
                "mode": r["mode"],
                "jaccard": r.get("mean_pairwise_jaccard_top50"),
                "hits": [
                    {
                        "symbol": h["symbol"],
                        "category": h["category"],
                        "target": h["episolver_target"],
                        "evidence": h["evidence"],
                        "dir": h["net_direction"],
                        "rate": max(float(h["up_rate"]), float(h["down_rate"])),
                        "rank": h["mean_rank"],
                        "lfc": h["mean_lfc"],
                        "warnings": h.get("warnings", []),
                    }
                    for h in r.get("panel_hits", [])
                ],
            }
            for r in rec.get("results", [])
        ]

    return {
        "generated_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "scoreboard": scoreboard,
        "bfi_series": bfi_series,
        "h1_variants": h1_variants,
        "rivals": rivals_data,
        "rivals_c": _load_json(EPI_RUNS / "skin-rivals-c" / "result.json"),
        "scaling": _load_json(EPI_RUNS / "scaling-benchmark" / "result.json"),
        "g5_profiles": g5_profiles,
        "screens": {
            "keratinocyte": _compact_screen(kc_screen),
            "tahoe": _compact_screen(tahoe_screen),
            "k562": _compact_screen(k562_screen),
        },
        "bridges": {
            "keratinocyte": _load_json(CG_WORK / "keratinocyte-bridge" / "bridge.json"),
            "tahoe": _load_json(CG_WORK / "tahoe-scenarios" / "bridge.json"),
        },
        "cornea": _load_json(EPI_RUNS / "cornea" / "result.json"),
        "cornea_h2b": _load_json(EPI_RUNS / "cornea-electrodiffusive" / "result.json"),
        "cornea_probe": _load_json(EPI_RUNS / "cornea-probe-forward" / "result.json"),
        "phase3": {
            "cornea": _load_json(BIO_RUNS / "phase3-cornea" / "result.json"),
            "cornea_d5": _load_json(BIO_RUNS / "phase3-cornea-d5" / "result.json"),
            "cornea_c3c4": _load_json(BIO_RUNS / "phase3-cornea-c3c4" / "result.json"),
            "metrology": _load_json(BIO_RUNS / "phase3-metrology" / "result.json"),
            "chen2024": _load_json(BIO_RUNS / "empirical-chen2024" / "result.json"),
            "chen2024_fig3": _load_json(BIO_RUNS / "empirical-chen2024-fig3" / "result.json"),
            "cole2019_cv": _load_json(BIO_RUNS / "empirical-cole2019-cv" / "result.json"),
        },
        "rehearsal": _load_json(BIO_RUNS / "assembloid-rehearsal" / "result.json"),
        "memory": _load_json(BIO_RUNS / "bioelectric-memory" / "result.json"),
        "figures": {
            "skin_3d": _img_data_uri(FIGURES / "skin-forearm-3d.png"),
            "nanoscope": _img_data_uri(FIGURES / "skin-nanoscope.png"),
            "rival_a_profile": _img_data_uri(FIGURES / "rival-a-amiloride-profile.png"),
            "cornea_3d": _img_data_uri(FIGURES / "cornea-3d.png"),
            "sender_3d": _img_data_uri(FIGURES / "sender-boundary-3d.png"),
            "memory_3d": _img_data_uri(FIGURES / "memory-boundary-3d.png"),
        },
    }


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>galvanomics — Evidence Ledger &amp; Bioelectric Workbench</title>
<style>
  :root {
    --bg: #f6f5f0;
    --rail: #eeece4;
    --surface: #ffffff;
    --surface-tint: #faf9f5;
    --darkroom: #111214;
    --rule: #ddd8cc;
    --rule-soft: #eae6dc;
    --rule-strong: #1b1a17;
    --ink: #171614;
    --ink-2: #4b4841;
    --ink-3: #7d796f;
    --c-primary: #1d4ed8;
    --c-ok: #0f766e;
    --c-fail: #b91c1c;
    --c-warn: #a16207;
    --c-slate: #64748b;
    --c-violet: #6d28d9;
    --c-band-ok: rgba(15, 118, 110, 0.10);
    --c-band-warn: rgba(161, 98, 7, 0.10);
    --c-band-fail: rgba(185, 28, 28, 0.08);
    --serif: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", Georgia, serif;
    --sans: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Helvetica, Arial, sans-serif;
    --mono: "SF Mono", ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }

  [data-theme="dark"] {
    --bg: #121210;
    --rail: #181815;
    --surface: #1b1b18;
    --surface-tint: #20201c;
    --darkroom: #0b0b0a;
    --rule: #2e2d28;
    --rule-soft: #252420;
    --rule-strong: #e4e0d5;
    --ink: #f0ede4;
    --ink-2: #bab5a8;
    --ink-3: #868176;
    --c-primary: #60a5fa;
    --c-ok: #2dd4bf;
    --c-fail: #f87171;
    --c-warn: #fbbf24;
    --c-slate: #94a3b8;
    --c-violet: #a78bfa;
    --c-band-ok: rgba(45, 212, 191, 0.12);
    --c-band-warn: rgba(251, 191, 36, 0.10);
    --c-band-fail: rgba(248, 113, 113, 0.10);
  }

  * { box-sizing: border-box; }
  html, body { margin: 0; padding: 0; background: var(--bg); color: var(--ink); }
  body {
    font-family: var(--sans);
    font-size: 14px;
    line-height: 1.55;
    -webkit-font-smoothing: antialiased;
    font-feature-settings: "kern" 1;
  }

  /* Layout shell: sticky editorial rail + generous archival reading canvas */
  .shell { display: grid; grid-template-columns: 256px minmax(0, 1fr); min-height: 100vh; }

  aside.rail {
    position: sticky; top: 0; height: 100vh; overflow-y: auto;
    background: var(--rail); border-right: 1px solid var(--rule);
    padding: 28px 20px 22px; display: flex; flex-direction: column; gap: 22px;
  }
  .brand h1 {
    font-family: var(--serif); font-size: 1.55rem; font-weight: 600;
    letter-spacing: -0.02em; margin: 0; line-height: 1.1;
  }
  .brand .org {
    font-family: var(--mono); font-size: 10px; letter-spacing: 0.12em;
    text-transform: uppercase; color: var(--ink-3); margin-top: 6px;
  }

  nav.toc { display: flex; flex-direction: column; gap: 2px; border-top: 1px solid var(--rule); padding-top: 14px; }
  nav.toc button {
    all: unset; cursor: pointer; display: flex; align-items: baseline; gap: 10px;
    padding: 8px 10px; border-left: 2px solid transparent;
    color: var(--ink-2); font-size: 13px; transition: background 0.12s, color 0.12s;
  }
  nav.toc button:hover { color: var(--ink); background: rgba(127, 127, 120, 0.08); }
  nav.toc button.active {
    color: var(--ink); font-weight: 600; border-left-color: var(--rule-strong);
    background: var(--surface);
  }
  nav.toc button .num {
    font-family: var(--mono); font-size: 10.5px; color: var(--ink-3); width: 18px; flex-shrink: 0;
  }
  nav.toc button.active .num { color: var(--ink); }

  /* Evidence denominator ledger pinned in rail */
  .rail-ledger {
    border-top: 1px solid var(--rule); border-bottom: 1px solid var(--rule);
    padding: 14px 0; display: flex; flex-direction: column; gap: 8px;
  }
  .rail-ledger .rl-title {
    font-family: var(--mono); font-size: 10px; letter-spacing: 0.1em;
    text-transform: uppercase; color: var(--ink-3); margin-bottom: 2px;
  }
  .rl-row {
    display: flex; justify-content: space-between; align-items: baseline;
    font-size: 12px; color: var(--ink-2);
  }
  .rl-row .rl-val { font-family: var(--mono); font-variant-numeric: tabular-nums; font-weight: 600; color: var(--ink); }
  .rl-row.rl-zero .rl-val { color: var(--c-warn); }

  .rail-foot { margin-top: auto; display: flex; flex-direction: column; gap: 10px; }
  .rail-actions { display: flex; gap: 6px; }
  .btn-flat {
    flex: 1; background: var(--surface); color: var(--ink); border: 1px solid var(--rule);
    padding: 6px 8px; font-family: var(--mono); font-size: 11px; cursor: pointer;
    border-radius: 2px; transition: border-color 0.12s;
  }
  .btn-flat:hover { border-color: var(--rule-strong); }
  .rail-meta { font-family: var(--mono); font-size: 10.5px; color: var(--ink-3); line-height: 1.45; }

  /* Main reading column */
  main.canvas { padding: 36px 48px 80px; max-width: 1180px; width: 100%; }
  section.view { display: none; }
  section.view.active { display: block; }

  /* Section editorial masthead */
  .masthead { padding-bottom: 20px; border-bottom: 1.5px solid var(--rule-strong); margin-bottom: 24px; }
  .masthead .kicker {
    font-family: var(--mono); font-size: 10.5px; letter-spacing: 0.12em;
    text-transform: uppercase; color: var(--ink-3); margin-bottom: 6px;
  }
  .masthead h2 {
    font-family: var(--serif); font-size: 1.95rem; font-weight: 500;
    letter-spacing: -0.02em; margin: 0 0 8px; line-height: 1.18;
  }
  .masthead p.lede {
    margin: 0; max-width: 76ch; color: var(--ink-2); font-size: 14.5px; line-height: 1.6;
  }

  /* Hairline metric bar (replaces bubbly KPI boxes) */
  .stat-strip {
    display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    border-bottom: 1px solid var(--rule); margin-bottom: 28px; padding-bottom: 18px;
  }
  .stat { padding: 4px 18px 4px 0; border-right: 1px solid var(--rule-soft); margin-right: 18px; }
  .stat:last-child { border-right: none; margin-right: 0; padding-right: 0; }
  .stat .s-lbl {
    font-family: var(--mono); font-size: 10px; letter-spacing: 0.09em;
    text-transform: uppercase; color: var(--ink-3);
  }
  .stat .s-val {
    font-family: var(--serif); font-size: 1.7rem; font-weight: 600;
    font-variant-numeric: tabular-nums; line-height: 1.15; margin: 4px 0 3px;
  }
  .stat .s-note { font-size: 11.5px; color: var(--ink-3); line-height: 1.35; }

  /* Callout rule (left-accent editorial note) */
  .epistemic-banner {
    border-left: 3px solid var(--c-warn); background: var(--c-band-warn);
    padding: 10px 16px; margin-bottom: 24px; font-size: 13px; color: var(--ink);
  }
  .epistemic-banner strong { font-family: var(--mono); font-size: 11px; letter-spacing: 0.08em; text-transform: uppercase; color: var(--c-warn); margin-right: 8px; }

  /* Section blocks & figure plates */
  .block { margin-bottom: 36px; }
  .block-head {
    display: flex; align-items: baseline; justify-content: space-between; flex-wrap: wrap; gap: 10px;
    border-bottom: 1px solid var(--rule); padding-bottom: 8px; margin-bottom: 14px;
  }
  .block-head h3 {
    font-family: var(--serif); font-size: 1.25rem; font-weight: 500;
    letter-spacing: -0.01em; margin: 0;
  }
  .block-head .tag-ref { font-family: var(--mono); font-size: 11px; color: var(--ink-3); }
  .prose { margin: 0 0 14px; max-width: 78ch; color: var(--ink-2); font-size: 13.5px; line-height: 1.6; }

  .two-col { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 24px; align-items: start; }
  .asym-col { display: grid; grid-template-columns: minmax(0, 1.05fr) minmax(0, 1fr); gap: 22px; align-items: start; }

  figure.plate {
    margin: 0; background: var(--surface); border: 1px solid var(--rule);
    padding: 16px 18px 14px; border-radius: 2px;
  }
  figure.plate .plate-top {
    display: flex; align-items: center; justify-content: space-between; gap: 10px;
    flex-wrap: wrap; margin-bottom: 10px;
  }
  figure.plate .plate-id {
    font-family: var(--mono); font-size: 11px; letter-spacing: 0.04em;
    font-weight: 600; color: var(--ink-2);
  }
  figure.plate figcaption {
    margin-top: 10px; padding-top: 9px; border-top: 1px solid var(--rule-soft);
    font-size: 12px; color: var(--ink-2); line-height: 1.5;
  }
  figure.plate figcaption strong { color: var(--ink); font-family: var(--serif); font-size: 12.5px; }

  figure.darkroom {
    margin: 0; background: var(--surface); border: 1px solid var(--rule);
    padding: 10px; border-radius: 2px;
  }
  figure.darkroom .frame {
    background: var(--darkroom); overflow: hidden; display: flex; align-items: center; justify-content: center;
  }
  figure.darkroom img { width: 100%; height: auto; display: block; }
  figure.darkroom figcaption {
    padding: 9px 4px 2px; font-size: 12px; color: var(--ink-2); line-height: 1.45;
  }
  figure.darkroom figcaption strong { color: var(--ink); font-family: var(--serif); }

  svg.chart { width: 100%; height: auto; display: block; }

  /* Segmented controls & inputs (architectural, hairline) */
  .toolbar {
    display: flex; flex-wrap: wrap; gap: 10px; align-items: center; margin-bottom: 14px;
  }
  .seg { display: inline-flex; border: 1px solid var(--rule); background: var(--surface); border-radius: 2px; overflow: hidden; }
  .seg button {
    background: transparent; color: var(--ink-2); border: none; border-right: 1px solid var(--rule);
    padding: 5px 11px; font-family: var(--mono); font-size: 11px; cursor: pointer;
  }
  .seg button:last-child { border-right: none; }
  .seg button:hover { color: var(--ink); background: var(--surface-tint); }
  .seg button.sel { background: var(--rule-strong); color: var(--bg); font-weight: 600; }

  select.ctrl, input.ctrl {
    background: var(--surface); color: var(--ink); border: 1px solid var(--rule);
    padding: 5px 10px; font-family: var(--mono); font-size: 11.5px; border-radius: 2px;
  }
  select.ctrl:focus, input.ctrl:focus { outline: none; border-color: var(--rule-strong); }
  label.ctrl-lbl {
    font-family: var(--mono); font-size: 11px; color: var(--ink-2);
    display: inline-flex; align-items: center; gap: 6px;
  }
  input[type="range"], input[type="checkbox"] { accent-color: var(--rule-strong); cursor: pointer; }

  /* Booktabs scientific tables */
  .tbl-wrap { overflow-x: auto; }
  table.booktabs {
    width: 100%; border-collapse: collapse; font-size: 12.5px;
    border-top: 1.5px solid var(--rule-strong); border-bottom: 1.5px solid var(--rule-strong);
    background: var(--surface);
  }
  table.booktabs th {
    font-family: var(--mono); font-size: 10.5px; letter-spacing: 0.03em;
    color: var(--ink-2); font-weight: 600; text-align: left; padding: 9px 10px;
    border-bottom: 1px solid var(--rule-strong); background: var(--surface-tint);
    white-space: nowrap;
  }
  table.booktabs td {
    padding: 7.5px 10px; border-bottom: 1px solid var(--rule-soft);
    vertical-align: top; color: var(--ink);
  }
  table.booktabs.compact { font-size: 11.5px; }
  table.booktabs.compact th, table.booktabs.compact td { padding: 6px 7px; }
  table.booktabs.compact code { font-size: 10.8px; }
  table.booktabs tbody tr:last-child td { border-bottom: none; }
  table.booktabs tbody tr:hover td { background: var(--surface-tint); }
  table.booktabs th.num, table.booktabs td.num {
    text-align: right; font-family: var(--mono); font-variant-numeric: tabular-nums; white-space: nowrap;
  }
  code {
    font-family: var(--mono); font-size: 11.5px; color: var(--ink);
    background: var(--surface-tint); padding: 1px 4px; border-radius: 2px;
  }
  table.booktabs code { background: transparent; padding: 0; font-size: 11.5px; }

  /* Typographic verdict marks (zero glowing neon pills) */
  .mk {
    font-family: var(--mono); font-size: 10.5px; font-weight: 700;
    letter-spacing: 0.06em; text-transform: uppercase; white-space: nowrap;
  }
  .mk::before { display: inline-block; margin-right: 5px; font-size: 9px; vertical-align: 1px; }
  .mk-pass { color: var(--c-ok); }
  .mk-pass::before { content: "●"; }
  .mk-fail { color: var(--c-fail); }
  .mk-fail::before { content: "■"; }
  .mk-warn { color: var(--c-warn); }
  .mk-warn::before { content: "▲"; }
  .mk-cat {
    font-family: var(--mono); font-size: 10px; letter-spacing: 0.04em;
    color: var(--ink-2); border: 1px solid var(--rule); padding: 1px 6px;
    border-radius: 2px; white-space: nowrap;
  }

  /* Heatmap cells */
  .hm-cell {
    font-family: var(--mono); font-size: 10.5px; font-variant-numeric: tabular-nums;
    text-align: center; padding: 3px 5px; border-radius: 2px; font-weight: 600;
  }

  /* Precision tooltip */
  .tooltip {
    position: fixed; pointer-events: none; z-index: 99; display: none; max-width: 300px;
    background: var(--ink); color: var(--bg); padding: 8px 11px; border-radius: 2px;
    font-family: var(--mono); font-size: 11px; line-height: 1.45;
    box-shadow: 0 6px 20px rgba(0, 0, 0, 0.22);
  }
  .tooltip b { font-weight: 700; }

  @media (max-width: 980px) {
    .shell { grid-template-columns: 1fr; }
    aside.rail { position: static; height: auto; border-right: none; border-bottom: 1px solid var(--rule); padding: 18px 20px; }
    nav.toc { flex-direction: row; flex-wrap: wrap; }
    nav.toc button { border-left: none; border-bottom: 2px solid transparent; }
    nav.toc button.active { border-bottom-color: var(--rule-strong); }
    main.canvas { padding: 24px 20px 60px; }
    .two-col, .asym-col { grid-template-columns: 1fr; }
  }
  @media print {
    aside.rail { display: none; }
    .shell { grid-template-columns: 1fr; }
    section.view { display: block !important; page-break-after: always; }
    main.canvas { padding: 0; max-width: none; }
  }
</style>
</head>
<body>
<div class="shell">
  <aside class="rail">
    <div class="brand">
      <h1>galvanomics</h1>
      <div class="org">Piatra Institute · Evidence Ledger</div>
    </div>

    <nav class="toc" id="nav-tabs" aria-label="Dashboard sections">
      <button class="active" data-tab="ledger"><span class="num">01</span><span>Ledger &amp; Scaling</span></button>
      <button data-tab="cornea"><span class="num">02</span><span>Rat Cornea (H2 / C3–C4)</span></button>
      <button data-tab="skin"><span class="num">03</span><span>Skin Wound (H1 / Rival C)</span></button>
      <button data-tab="phase3"><span class="num">04</span><span>Identifiability &amp; Replay</span></button>
      <button data-tab="rehearsal"><span class="num">05</span><span>Rehearsals &amp; Memory</span></button>
      <button data-tab="cellgemma"><span class="num">06</span><span>CellGemma (Upstream)</span></button>
    </nav>

    <div class="rail-ledger" id="rail-ledger"></div>

    <div class="rail-foot">
      <div class="rail-actions">
        <button class="btn-flat" id="btn-theme">Bench Dark</button>
        <button class="btn-flat" id="btn-print">Print / PDF</button>
      </div>
      <div class="rail-meta" id="gen-meta"></div>
    </div>
  </aside>

  <main class="canvas">
    <section id="tab-ledger" class="view active"></section>
    <section id="tab-cornea" class="view"></section>
    <section id="tab-skin" class="view"></section>
    <section id="tab-phase3" class="view"></section>
    <section id="tab-rehearsal" class="view"></section>
    <section id="tab-cellgemma" class="view"></section>
  </main>
</div>

<div class="tooltip" id="tip"></div>

<script>
const DATA = __DATA_JSON__;

// Theme & print controls
const btnTheme = document.getElementById("btn-theme");
btnTheme.addEventListener("click", () => {
  const isDark = document.documentElement.getAttribute("data-theme") === "dark";
  if (isDark) {
    document.documentElement.removeAttribute("data-theme");
    btnTheme.textContent = "Bench Dark";
  } else {
    document.documentElement.setAttribute("data-theme", "dark");
    btnTheme.textContent = "Archival Paper";
  }
});
document.getElementById("btn-print").addEventListener("click", () => window.print());

// Section routing with URL hash support
function activateTab(tabId) {
  const target = document.getElementById("tab-" + tabId);
  if (!target) return;
  document.querySelectorAll("#nav-tabs button").forEach(b => b.classList.toggle("active", b.dataset.tab === tabId));
  document.querySelectorAll("section.view").forEach(s => s.classList.toggle("active", s.id === "tab-" + tabId));
}
document.querySelectorAll("#nav-tabs button").forEach(btn => {
  btn.addEventListener("click", () => {
    activateTab(btn.dataset.tab);
    history.replaceState(null, "", "#" + btn.dataset.tab);
    window.scrollTo({ top: 0, behavior: "instant" });
  });
});
if (location.hash) {
  const h = location.hash.replace(/^#/, "");
  if (document.getElementById("tab-" + h)) activateTab(h);
}

// Metadata & rail evidence summary
const genDate = (DATA.generated_utc || "").replace("T", " ").replace("+00:00", " UTC");
document.getElementById("gen-meta").innerHTML = `Built ${genDate}<br>Zero CDN · Frozen JSON records`;

(function renderRailLedger() {
  const sc = DATA.scoreboard || [];
  const cnt = cat => {
    const arr = sc.filter(x => x.category === cat);
    return `${arr.filter(x => x.passed).length} / ${arr.length}`;
  };
  const nEmp = [DATA.phase3?.chen2024, DATA.phase3?.chen2024_fig3, DATA.phase3?.cole2019_cv].filter(Boolean).length;
  document.getElementById("rail-ledger").innerHTML = `
    <div class="rl-title">Evidence Denominators</div>
    <div class="rl-row"><span>Software &amp; Physics</span><span class="rl-val">${cnt("software_audit")}</span></div>
    <div class="rl-row"><span>Retrospective Lab</span><span class="rl-val">${cnt("retrospective_benchmark")}</span></div>
    <div class="rl-row"><span>In-Silico Rehearsals</span><span class="rl-val">${cnt("in_silico_rehearsal")}</span></div>
    <div class="rl-row rl-zero"><span>Prospective Blinded</span><span class="rl-val">0</span></div>
    <div class="rl-row"><span>Public Replays</span><span class="rl-val">${nEmp} datasets</span></div>
  `;
})();

// Shared SVG & formatting helpers
const tip = document.getElementById("tip");
function showTip(e, html) {
  tip.innerHTML = html;
  tip.style.display = "block";
  const pad = 14;
  let x = e.clientX + pad, y = e.clientY + pad;
  if (x + 310 > window.innerWidth) x = e.clientX - 310;
  if (y + 120 > window.innerHeight) y = e.clientY - 110;
  tip.style.left = Math.max(8, x) + "px";
  tip.style.top = Math.max(8, y) + "px";
}
function hideTip() { tip.style.display = "none"; }

function svgEl(tag, attrs, text) {
  const el = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [k, v] of Object.entries(attrs || {})) el.setAttribute(k, v);
  if (text !== undefined) el.textContent = text;
  return el;
}

function mk(passed, labelPass = "PASS", labelFail = "FAIL") {
  return `<span class="mk ${passed ? "mk-pass" : "mk-fail"}">${passed ? labelPass : labelFail}</span>`;
}
function mkStatus(status) {
  const cls = status === "PASS" ? "mk-pass" : (status === "FAIL" ? "mk-fail" : "mk-warn");
  return `<span class="mk ${cls}">${status}</span>`;
}
function fmtPct(v, d = 1) { return `${v >= 0 ? "+" : ""}${v.toFixed(d)}%`; }

// =========================================================================
// 01. LEDGER & SCALING
// =========================================================================
(function renderLedger() {
  const el = document.getElementById("tab-ledger");
  const sc = DATA.scoreboard || [];
  const byCat = cat => sc.filter(x => x.category === cat);
  const sw = byCat("software_audit"), ret = byCat("retrospective_benchmark"), reh = byCat("in_silico_rehearsal");
  const cnt = arr => `${arr.filter(x => x.passed).length}/${arr.length}`;
  const corneaH2 = DATA.cornea ? Object.values(DATA.cornea.checks || {}) : [];
  const corneaH2b = DATA.cornea_h2b ? Object.values(DATA.cornea_h2b.checks || {}) : [];
  const sc1 = DATA.scaling?.checks?.SC1_epithelium_10k?.value;
  const sc2 = DATA.scaling?.checks?.SC2_skin_polyhedral_reference?.value;

  el.innerHTML = `
    <div class="masthead">
      <div class="kicker">Section 01 · Program Overview &amp; Frozen Audit Ledger</div>
      <h2>Conservative Bioelectric Solvers, Held-Out Benchmarks &amp; Falsification Record</h2>
      <p class="lede">Every check below had its tolerance written before running and is separated by evidence class. Failed predictions remain permanently recorded alongside passes; prospective blinded wet-lab validation remains strictly gated at zero until an independent dataset is scored.</p>
    </div>

    <div class="stat-strip">
      <div class="stat"><div class="s-lbl">Software Audits</div><div class="s-val">${cnt(sw)}</div><div class="s-note">KCL ≤ 10⁻¹¹, GHK, scaling</div></div>
      <div class="stat"><div class="s-lbl">Retrospective Lab</div><div class="s-val">${cnt(ret)}</div><div class="s-note">H2 ${cnt(corneaH2)} · H2b ${cnt(corneaH2b)} · Skin</div></div>
      <div class="stat"><div class="s-lbl">In-Silico Rehearsals</div><div class="s-val">${cnt(reh)}</div><div class="s-note">D1–D5, C3/C4, AS1–AS6, MEM</div></div>
      <div class="stat"><div class="s-lbl">Prospective Blinded</div><div class="s-val" style="color:var(--c-warn)">0</div><div class="s-note">Cornea protocol ready</div></div>
      <div class="stat"><div class="s-lbl">10k-Cell Step Time</div><div class="s-val">${sc1 ? sc1.largest_median_step_ms.toFixed(0) + " ms" : "—"}</div><div class="s-note">${sc1 ? `β = ${sc1.scaling_exponent_beta.toFixed(2)} · ${sc1.max_peak_rss_mb.toFixed(0)} MiB RSS` : ""}</div></div>
    </div>

    <div class="block">
      <div class="block-head">
        <h3>3D Solver Geometry Plates</h3>
        <span class="tag-ref">Blender 5.2 EEVEE · Validated .tbundle exports</span>
      </div>
      <div class="two-col">
        ${DATA.figures.skin_3d ? `<figure class="darkroom"><div class="frame"><img src="${DATA.figures.skin_3d}" alt="3D forearm skin wound" /></div><figcaption><strong>Plate 1A — Stratified Forearm Skin Wound.</strong> 740 Voronoi polyhedra including 14-sided Kelvin granular cells, SG2 tight-junction barrier, dermal papillae, and V-shaped incision.</figcaption></figure>` : ""}
        ${DATA.figures.memory_3d ? `<figure class="darkroom"><div class="frame"><img src="${DATA.figures.memory_3d}" alt="3D Kir2.1 bioelectric memory" /></div><figcaption><strong>Plate 1B — Persistent 3D Bioelectric Pattern Memory (In-Silico Rehearsal).</strong> Verbatim BETSE <code>Kir2p1 + Nav1p3</code> sustains a +61.8 mV domain wall 4.0 s after sender shutoff.</figcaption></figure>` : ""}
      </div>
    </div>

    ${sc1 ? `
    <div class="block">
      <div class="block-head">
        <h3>100 → 10,000-Cell 3D Scaling Benchmark</h3>
        <span class="tag-ref">runs/scaling-benchmark/result.json · ${DATA.scaling.environment?.platform || "local"}</span>
      </div>
      <p class="prose">Isolated spawned processes measure true per-size peak RSS, mesh build latency, and backward-Euler sparse Kirchhoff step time. 3D <code>Epithelium</code> scales at empirical power law <b>β = ${sc1.scaling_exponent_beta.toFixed(2)}</b> (R² = ${sc1.scaling_loglog_r2.toFixed(3)}), projecting <b>${sc1.largest_projected_2s_run_s.toFixed(1)} s</b> for a full 2 s (200-step) simulation at 10,000 cells on one laptop CPU core. 3D polyhedral <code>SkinModel</code> exhibits mesh-independent CG/AMG convergence (20.4 vs. 19.8 iterations from 36.9k to 161.1k DOFs).</p>
      <div class="asym-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 1.1 · Log-Log Wall-Clock Scaling</span><span class="tag-ref">median ms/step</span></div>
          <svg id="svg-scaling" class="chart" viewBox="0 0 600 300"></svg>
          <figcaption><strong>Empirical scaling across two orders of magnitude.</strong> Blue circles: 3D hexagonal <code>Epithelium</code> (100–10,000 cells, direct sparse LU). Amber diamonds: 3D polyhedral <code>SkinModel</code> (Ruge–Stüben AMG-preconditioned CG).</figcaption>
        </figure>
        <div class="tbl-wrap">
          <table class="booktabs compact">
            <thead><tr><th>Model / Cells</th><th class="num">DOFs</th><th class="num">Step (ms)</th><th class="num">2 s Proj.</th><th class="num">RSS</th><th class="num">KCL</th></tr></thead>
            <tbody>
              ${(sc1.sizes || []).map(r => `<tr>
                <td style="white-space:nowrap"><code>${r.n_cells.toLocaleString()}</code> <span style="color:var(--ink-3)">${r.cols}×${r.rows}</span></td>
                <td class="num">${r.matrix_size.toLocaleString()}</td>
                <td class="num"><b>${r.median_step_ms.toFixed(1)}</b></td>
                <td class="num">${r.projected_2s_run_s.toFixed(1)} s</td>
                <td class="num">${r.peak_rss_mb.toFixed(0)} MiB</td>
                <td class="num">${r.max_kcl_residual.toExponential(1)}</td>
              </tr>`).join("")}
              ${(sc2?.models || []).map(m => `<tr>
                <td style="white-space:nowrap"><code>${m.config.replace("skin-", "").replace(".yaml", "")}</code> <span style="color:var(--ink-3)">(${m.n_cells.toLocaleString()})</span></td>
                <td class="num">${m.matrix_size.toLocaleString()}</td>
                <td class="num"><b>${m.median_step_ms.toFixed(1)}</b></td>
                <td class="num">${m.projected_2s_run_s.toFixed(1)} s</td>
                <td class="num">${m.peak_rss_mb.toFixed(0)} MiB</td>
                <td class="num">${m.max_kcl_residual.toExponential(1)}</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>
      </div>
    </div>` : ""}

    <div class="block">
      <div class="block-head">
        <h3>Complete Pre-Registered Check Ledger</h3>
        <span class="tag-ref" id="ledger-count"></span>
      </div>
      <div class="toolbar">
        <div class="seg" id="cat-filters"></div>
        <select class="ctrl" id="suite-select" aria-label="Filter by suite"></select>
        <input class="ctrl" id="ledger-search" type="search" placeholder="Search ID, tolerance, detail…" style="min-width:210px" />
        <label class="ctrl-lbl"><input type="checkbox" id="chk-fail-only" /> Failed only</label>
      </div>
      <div class="tbl-wrap">
        <table class="booktabs" id="audit-table">
          <thead><tr><th>Class</th><th>Suite</th><th>Check ID</th><th>Verdict</th><th>Tolerance</th><th>Detail</th></tr></thead>
          <tbody></tbody>
        </table>
      </div>
    </div>
  `;

  // Draw scaling SVG
  if (sc1) {
    const svg = document.getElementById("svg-scaling");
    const W = 600, H = 300, m = { l: 58, r: 22, t: 28, b: 44 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const minLN = Math.log10(75), maxLN = Math.log10(15000);
    const minLT = Math.log10(2), maxLT = Math.log10(1500);
    const sx = n => m.l + (Math.log10(n) - minLN) / (maxLN - minLN) * pw;
    const sy = t => m.t + ph - (Math.log10(t) - minLT) / (maxLT - minLT) * ph;

    [100, 1000, 10000].forEach(n => {
      svg.appendChild(svgEl("line", { x1: sx(n), x2: sx(n), y1: m.t, y2: H - m.b, stroke: "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: sx(n), y: H - 22, fill: "var(--ink-3)", "font-size": 10.5, "text-anchor": "middle", "font-family": "var(--mono)" }, n.toLocaleString()));
    });
    [5, 10, 50, 100, 500, 1000].forEach(t => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(t), y2: sy(t), stroke: "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(t) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, t + " ms"));
    });
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("text", { x: m.l + pw / 2, y: H - 5, fill: "var(--ink-2)", "font-size": 10.5, "text-anchor": "middle" }, "3D cell count (N, log scale)"));

    const pts = sc1.sizes.map(r => `${sx(r.n_cells)},${sy(r.median_step_ms)}`).join(" ");
    svg.appendChild(svgEl("polyline", { points: pts, fill: "none", stroke: "var(--c-primary)", "stroke-width": 2.2 }));
    sc1.sizes.forEach(r => {
      const cx = sx(r.n_cells), cy = sy(r.median_step_ms);
      const dot = svgEl("circle", { cx, cy, r: 4.5, fill: "var(--c-primary)", stroke: "var(--surface)", "stroke-width": 1.5 });
      dot.addEventListener("mousemove", e => showTip(e, `<b>${r.n_cells.toLocaleString()} cells</b> (${r.matrix_size.toLocaleString()} DOFs)<br>Median step: <b>${r.median_step_ms.toFixed(1)} ms</b><br>Peak RSS: ${r.peak_rss_mb.toFixed(0)} MiB · KCL ${r.max_kcl_residual.toExponential(1)}`));
      dot.addEventListener("mouseleave", hideTip);
      svg.appendChild(dot);
      svg.appendChild(svgEl("text", { x: cx, y: cy - 9, fill: "var(--c-primary)", "font-size": 9.5, "font-weight": 600, "text-anchor": "middle", "font-family": "var(--mono)" }, r.median_step_ms.toFixed(1)));
    });
    (sc2?.models || []).forEach(md => {
      const mx = sx(md.n_cells), my = sy(md.median_step_ms);
      const d = svgEl("polygon", { points: `${mx},${my - 6} ${mx + 6},${my} ${mx},${my + 6} ${mx - 6},${my}`, fill: "var(--c-warn)", stroke: "var(--surface)", "stroke-width": 1.2 });
      d.addEventListener("mousemove", e => showTip(e, `<b>${md.config}</b> (${md.n_cells.toLocaleString()} polyhedra, ${md.matrix_size.toLocaleString()} DOFs)<br>Median step: <b>${md.median_step_ms.toFixed(1)} ms</b> (${md.mean_cg_iterations.toFixed(1)} CG/AMG iters)<br>Peak RSS: ${md.peak_rss_mb.toFixed(0)} MiB`));
      d.addEventListener("mouseleave", hideTip);
      svg.appendChild(d);
      const short = md.config.replace("skin-", "").replace(".yaml", "");
      const putLeft = md.n_cells > 1500;
      svg.appendChild(svgEl("text", {
        x: putLeft ? mx - 9 : mx + 9, y: my + 3.5, fill: "var(--c-warn)",
        "font-size": 9.5, "text-anchor": putLeft ? "end" : "start", "font-family": "var(--mono)"
      }, `skin-${short} (${md.median_step_ms.toFixed(0)} ms)`));
    });
    svg.appendChild(svgEl("text", { x: m.l + 10, y: m.t + 14, fill: "var(--c-primary)", "font-size": 10.5, "font-weight": 600, "font-family": "var(--mono)" }, `Epithelium slope β = ${sc1.scaling_exponent_beta.toFixed(2)} (R² = ${sc1.scaling_loglog_r2.toFixed(3)})`));
  }

  // Scoreboard filters
  const catLabels = { all: "All", software_audit: "Software", retrospective_benchmark: "Retrospective", in_silico_rehearsal: "Rehearsals" };
  const catShort = { software_audit: "Software", retrospective_benchmark: "Retrospective", in_silico_rehearsal: "Rehearsal" };
  let activeCat = "all", activeSuite = "All", searchQ = "", failOnly = false;

  const catWrap = document.getElementById("cat-filters");
  Object.entries(catLabels).forEach(([k, lbl]) => {
    const b = document.createElement("button");
    b.textContent = lbl;
    if (k === "all") b.classList.add("sel");
    b.onclick = () => {
      activeCat = k;
      catWrap.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel");
      drawTable();
    };
    catWrap.appendChild(b);
  });

  const suiteSel = document.getElementById("suite-select");
  ["All", ...new Set(sc.map(r => r.suite))].forEach(s => {
    const opt = document.createElement("option");
    opt.value = s; opt.textContent = s === "All" ? "All suites" : s;
    suiteSel.appendChild(opt);
  });
  suiteSel.addEventListener("change", () => { activeSuite = suiteSel.value; drawTable(); });
  document.getElementById("ledger-search").addEventListener("input", e => { searchQ = e.target.value.trim().toLowerCase(); drawTable(); });
  document.getElementById("chk-fail-only").addEventListener("change", e => { failOnly = e.target.checked; drawTable(); });

  function drawTable() {
    const rows = sc.filter(r =>
      (activeCat === "all" || r.category === activeCat) &&
      (activeSuite === "All" || r.suite === activeSuite) &&
      (!failOnly || !r.passed) &&
      (!searchQ || `${r.id} ${r.suite} ${r.tolerance} ${r.detail}`.toLowerCase().includes(searchQ))
    );
    document.getElementById("ledger-count").textContent = `Showing ${rows.length} of ${sc.length} checks (${rows.filter(r => r.passed).length} pass, ${rows.filter(r => !r.passed).length} fail)`;
    document.querySelector("#audit-table tbody").innerHTML = rows.map(r => `<tr>
      <td><span class="mk-cat">${catShort[r.category] || r.category}</span></td>
      <td>${r.suite}</td>
      <td><code>${r.id}</code></td>
      <td>${mk(r.passed)}</td>
      <td><code>${r.tolerance}</code></td>
      <td>${r.detail}</td>
    </tr>`).join("");
  }
  drawTable();
})();

// =========================================================================
// 02. RAT CORNEA (H2, H2b, 0D TEP COMPARATOR, C1/C3/C4)
// =========================================================================
(function renderCornea() {
  const el = document.getElementById("tab-cornea");
  const c = DATA.cornea;
  if (!c) { el.innerHTML = `<p class="prose">No corneal run record found.</p>`; return; }

  const checks = Object.entries(c.checks || {});
  const passed = checks.filter(([, v]) => v.passed).length;
  const preds = c.reported?.predictions?.value || [];
  const sens = c.reported?.controls_and_sensitivity?.value;
  const h2b = DATA.cornea_h2b;
  const cProbe = DATA.cornea_probe;
  const c34 = DATA.phase3?.cornea_c3c4?.reported?.rivals_c1_c3_c4?.value;

  const h2bChecks = h2b ? Object.entries(h2b.checks || {}) : [];
  const h2bPass = h2bChecks.filter(([, v]) => v.passed).length;
  const diag = h2b?.reported?.diagnostics?.value || {};
  const share = diag.normal_ion_current_share || {};
  const clIn = h2b?.checks?.H2b_cl_influx?.value || {};
  const hiK = h2b?.checks?.H2b_high_k_reversal?.value || {};

  el.innerHTML = `
    <div class="masthead">
      <div class="kicker">Section 02 · Retrospective Corneal Validation &amp; 3-Way Rival Discrimination</div>
      <h2>Rat Corneal Wound Currents: 3D GHK Solver vs. 0D Proportional-TEP Comparator</h2>
      <p class="lede">Calibrated exclusively to intact normal rat cornea (TEP = 30.0 mV, [Cl⁻]<sub>i</sub> = 35.0 mM, 50/50 Na⁺/Cl⁻; zero fitting to wounds or drugs). On Ohmic H2, a trivial 0D intact-TEP rule clears 4/6 published criteria while the full 3D wound model clears 5/6—with <b>aminophylline (+56.2% vs. +7.6% 0D)</b> and two untouched Vieira 2011 ion-specific fluxes isolating what 3D transport adds. Passive failure on Cl⁻-free (−10.7% vs. +137%) narrows the active mechanism to rivals C3 and C4.</p>
    </div>

    <div class="stat-strip">
      <div class="stat"><div class="s-lbl">Ohmic H2</div><div class="s-val">${passed} / ${checks.length}</div><div class="s-note">5/6 held-out drugs pass</div></div>
      <div class="stat"><div class="s-lbl">GHK Shunt H2b</div><div class="s-val">${h2bPass} / ${h2bChecks.length}</div><div class="s-note">2/2 Vieira 2011 fluxes pass</div></div>
      <div class="stat"><div class="s-lbl">0D TEP Comparator</div><div class="s-val">4 / 6</div><div class="s-note">Misses aminophylline (+7.6%)</div></div>
      <div class="stat"><div class="s-lbl">3-Way Top Assay</div><div class="s-val">${c34 ? c34.ranked_discriminators[0].info_bits.toFixed(3) + " b" : "—"}</div><div class="s-note">I4 ATP/O₂ (max 1.585 bits)</div></div>
      <div class="stat"><div class="s-lbl">Max KCL Error</div><div class="s-val">${(c.reported?.conservation?.value?.max_kcl ?? 0).toExponential(1)}</div><div class="s-note">Across 31 3D cornea runs</div></div>
    </div>

    <div class="block">
      <div class="asym-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 2.1 · Held-Out Multi-Drug Wound Current</span><span class="tag-ref">Reid 2005 · Vieira 2011</span></div>
          <svg id="svg-cornea" class="chart" viewBox="0 0 640 340"></svg>
          <figcaption><strong>3D wound model vs. 0D intact-TEP comparator and published vibrating-probe shifts.</strong> Notice aminophylline (+56.2% 3D vs. +7.6% 0D vs. +48% measured) and the Cl⁻-free passive failure (−9.1% vs. +137%).</figcaption>
        </figure>
        ${DATA.figures.cornea_3d ? `<figure class="darkroom"><div class="frame"><img src="${DATA.figures.cornea_3d}" alt="3D corneal epithelium wound" /></div><figcaption><strong>Plate 2A — 3D Rat Corneal Epithelium.</strong> 30 × 30 hexagonal prisms (50 µm thick) with 200 µm circular wound and outward radial electric field vectors.</figcaption></figure>` : ""}
      </div>
    </div>

    <div class="block">
      <div class="block-head">
        <h3>Held-Out Intervention Ledger vs. 0D Intact-TEP Baseline</h3>
        <span class="tag-ref">runs/cornea/result.json · docs/project-critique.md</span>
      </div>
      <div class="tbl-wrap">
        <table class="booktabs">
          <thead><tr><th>ID</th><th>Intervention</th><th class="num">0D Intact TEP Δ%</th><th class="num">3D Wound Δ%</th><th class="num">Published Δ%</th><th>Verdict</th><th>Primary Source</th></tr></thead>
          <tbody>
            ${preds.map(p => {
              const chk = c.checks?.[p.id];
              const measTxt = p.measured_sem > 0 ? `${fmtPct(p.measured_pct)} ± ${p.measured_sem.toFixed(1)}%` : fmtPct(p.measured_pct);
              return `<tr>
                <td><code>${p.id}</code></td>
                <td>${p.label}</td>
                <td class="num">${fmtPct(p.intact_tep_change_pct ?? 0)} <span style="color:var(--ink-3)">(${(p.intact_tep_mV ?? 0).toFixed(1)} mV)</span></td>
                <td class="num"><b>${fmtPct(p.predicted_pct)}</b></td>
                <td class="num">${measTxt}</td>
                <td>${mk(chk?.passed)}</td>
                <td style="color:var(--ink-2)">${p.source}</td>
              </tr>`;
            }).join("")}
          </tbody>
        </table>
      </div>
    </div>

    ${h2b ? `
    <div class="block">
      <div class="block-head">
        <h3>Follow-Up H2b: Ion-Resolved GHK Electrodiffusion &amp; Passive Cl⁻-Free Ceiling</h3>
        <span class="tag-ref">runs/cornea-electrodiffusive/result.json · 0 free parameters</span>
      </div>
      <p class="prose">Upgrading tight junctions and wound shunts from Ohmic resistors to ion-resolved GHK electrodiffusion preserves symmetric-bath Ohmic invariance to <code>&lt; 1.4e-12%</code>, passes both untouched Vieira 2011 ion-specific wound-flux checks, and bounds every passive explanation of Cl⁻-free between <b>−27.1%</b> and <b>+5.9%</b>—proving active low-[Cl⁻] transport regulation is required.</p>
      <div class="two-col">
        <div class="tbl-wrap">
          <table class="booktabs">
            <thead><tr><th>H2b Check</th><th>Frozen Result</th><th>Verdict</th></tr></thead>
            <tbody>
              <tr><td><code>H2b_cl_influx</code></td><td>Inward Cl⁻ <code>${(clIn.cl_outward_flux_nmol_cm2_s ?? 0).toFixed(2)} nmol/cm²/s</code> carrying <b>${((share.cl ?? 0) * 100).toFixed(1)}%</b> of wound current (Na⁺ ${((share.na ?? 0) * 100).toFixed(1)}%)</td><td>${mk(h2b.checks?.H2b_cl_influx?.passed)}</td></tr>
              <tr><td><code>H2b_high_k_reversal</code></td><td>K⁺ reverses from <code>+${(hiK.normal_5mM_k_outward_nmol_cm2_s ?? 0).toFixed(3)}</code> to <code>${(hiK.high_k_20mM_k_outward_nmol_cm2_s ?? 0).toFixed(2)} nmol/cm²/s</code> in 20 mM K⁺</td><td>${mk(h2b.checks?.H2b_high_k_reversal?.passed)}</td></tr>
              <tr><td><code>H2b_na_free</code></td><td><code>${fmtPct(h2b.checks?.H2b_na_free?.value?.predicted_pct ?? 0)}</code> vs. Reid 2005 <code>−60.5%</code></td><td>${mk(h2b.checks?.H2b_na_free?.passed)}</td></tr>
              <tr><td><code>H2b_cl_free</code></td><td><code>${fmtPct(h2b.checks?.H2b_cl_free?.value?.predicted_pct ?? 0)}</code> (TEP ${(h2b.checks?.H2b_cl_free?.value?.intact_tep_mV ?? 0).toFixed(1)} mV) vs. <code>+137%</code></td><td>${mk(h2b.checks?.H2b_cl_free?.passed)}</td></tr>
            </tbody>
          </table>
        </div>
        <div class="tbl-wrap">
          <table class="booktabs">
            <thead><tr><th>Passive Cl⁻-Free Variant</th><th class="num">TEP (mV)</th><th class="num">[Cl⁻]<sub>i</sub> (mM)</th><th class="num">Wound Δ%</th></tr></thead>
            <tbody>
              <tr><td>H2 Ohmic shunt</td><td class="num">34.3</td><td class="num">24.2</td><td class="num">−9.1%</td></tr>
              <tr><td>H2b GHK free-solution</td><td class="num">${(diag.free_solution?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)}</td><td class="num">${(diag.free_solution?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)}</td><td class="num">${fmtPct(diag.free_solution?.H2_cl_free?.predicted_pct ?? 0)}</td></tr>
              <tr><td>H2b + 10:1 anion-selective TJ</td><td class="num">${(diag.tj_anion_10x?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)}</td><td class="num">${(diag.tj_anion_10x?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)}</td><td class="num">${fmtPct(diag.tj_anion_10x?.H2_cl_free?.predicted_pct ?? 0)}</td></tr>
              <tr><td>H2b + 10:1 cation-selective TJ</td><td class="num">${(diag.tj_cation_10x?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)}</td><td class="num">${(diag.tj_cation_10x?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)}</td><td class="num">${fmtPct(diag.tj_cation_10x?.H2_cl_free?.predicted_pct ?? 0)}</td></tr>
              <tr><td>H2b + acute 0 s bath switch</td><td class="num">${(diag.acute_0s_switch?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)}</td><td class="num">${(diag.acute_0s_switch?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)}</td><td class="num">${fmtPct(diag.acute_0s_switch?.H2_cl_free?.predicted_pct ?? 0)}</td></tr>
            </tbody>
          </table>
        </div>
      </div>
    </div>` : ""}

    ${cProbe ? `
    <div class="block">
      <div class="block-head">
        <h3>3D Finite-Depth Laplace Vibrating-Probe Forward Model (VP1–VP3 · 3/3 PASS)</h3>
        <span class="tag-ref">runs/cornea-probe-forward/result.json · depth-avg err ${(cProbe.checks?.VP1_laplace_invariance?.value?.laplace_depth_avg_rel_err ?? 0).toExponential(2)}</span>
      </div>
      <p class="prose">Lifts the 2D depth-averaged apical tear potential to exact 3D Laplace potential inside the 200 µm tear bath (Dirichlet outer rim, insulating air–tear top surface, zero free parameters). Radial standoff and height attenuate absolute apparent current monotonically (336.2 µA/cm² shunt → 171.8 / 153.4 / 112.3 µA/cm² at 25 / 50 / 100 µm), while relative H2b drug shifts remain invariant to &lt; 0.04 pp and C3 vs. C4 splits stay at 154–165 pp across every standoff.</p>
      <div class="two-col">
        <div class="tbl-wrap">
          <table class="booktabs compact">
            <thead><tr><th>Normal ATS Probe Geometry</th><th class="num">J<sub>r</sub> 3D (µA/cm²)</th><th class="num">J<sub>r</sub> 2D</th><th class="num">J<sub>z</sub> 3D</th><th class="num">E<sub>r</sub> (mV/mm)</th></tr></thead>
            <tbody>
              ${Object.entries(cProbe.reported?.standoff_profile_normal?.value || {}).map(([, g]) => `<tr>
                <td>standoff <code>${g.standoff_um} µm</code> · height <code>${g.height_um} µm</code></td>
                <td class="num"><b>${g.j_radial_3d_uA_cm2.toFixed(1)}</b></td>
                <td class="num">${g.j_radial_2d_uA_cm2.toFixed(1)}</td>
                <td class="num">${g.j_vertical_3d_uA_cm2 >= 0 ? "+" : ""}${g.j_vertical_3d_uA_cm2.toFixed(1)}</td>
                <td class="num">${g.e_radial_3d_mV_per_mm.toFixed(3)}</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>
        <div class="tbl-wrap">
          <table class="booktabs compact">
            <thead><tr><th>C3 vs. C4 Assay (s50, h50 µm)</th><th class="num">C3 Δ%</th><th class="num">C4 Δ%</th><th class="num">Split (pp)</th><th>Sign</th></tr></thead>
            <tbody>
              ${Object.entries(cProbe.checks?.VP3_c3c4_probe_separation?.value?.assays || {}).map(([k, v]) => {
                const s50 = v.s50_h50;
                return `<tr>
                  <td><code>${k}</code></td>
                  <td class="num"><b>${fmtPct(s50.C3_pct)}</b></td>
                  <td class="num"><b>${fmtPct(s50.C4_pct)}</b></td>
                  <td class="num"><b>${s50.separation_pp.toFixed(1)}</b></td>
                  <td>${mk(s50.opposite_sign, "OPPOSITE")}</td>
                </tr>`;
              }).join("")}
            </tbody>
          </table>
        </div>
      </div>
    </div>` : ""}

    ${c34 ? `
    <div class="block">
      <div class="block-head">
        <h3>3-Way Rival Discrimination: Passive C1 vs. Cl⁻/NKCC1 (C3) vs. ENaC Disinhibition (C4)</h3>
        <span class="tag-ref">runs/phase3-cornea-c3c4/result.json · docs/cornea-prospective-protocol.md</span>
      </div>
      <p class="prose">Both external-[Cl⁻]<sub>ap</sub>-gated <b>C3</b> (<code>${c34.c3_calibration?.selected_f_max?.toFixed(2)}×</code> → +133.6%) and Collier &amp; Snyder 2009 ENaC disinhibition <b>C4</b> (<code>${c34.c4_calibration?.selected_f_max?.toFixed(2)}×</code> → +133.9%) clear all <b>6/6</b> H2 interventions with <b>0.0%</b> normal-ATS collateral shift. Intact-sheet O₂/ATP respirometry (<code>I4</code>) separates all three in a single assay (<b>1.576 / 1.585 bits</b>), backed by &gt;150% opposite-sign vibrating-probe splits.</p>
      <div class="asym-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 2.2 · Untouched Discriminator Signatures</span><span class="tag-ref">C1 vs. C3 vs. C4</span></div>
          <svg id="svg-c34" class="chart" viewBox="0 0 600 300"></svg>
          <figcaption><strong>Opposite-sign splits in Cl⁻-free ATS.</strong> DIDS/furosemide collapse C3 (−60%) while leaving C4 at +93% to +100%; amiloride reverses the split (+109% vs. −43%).</figcaption>
        </figure>
        <div class="tbl-wrap">
          <table class="booktabs">
            <thead><tr><th>Assay (Cl⁻-free)</th><th class="num">C1</th><th class="num">C3</th><th class="num">C4</th><th class="num">Bits</th></tr></thead>
            <tbody>
              ${(c34.ranked_discriminators || []).map(r => `<tr>
                <td><code>${r.id.replace("I", "I")}</code><br><span style="font-size:11px;color:var(--ink-3)">${r.label}</span></td>
                <td class="num">${r.predictions[0].toFixed(1)} ${r.unit}</td>
                <td class="num"><b>${r.predictions[1].toFixed(1)}</b></td>
                <td class="num"><b>${r.predictions[2].toFixed(1)}</b></td>
                <td class="num"><b>${r.info_bits.toFixed(3)}</b></td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>
      </div>
    </div>` : ""}

    ${sens ? `
    <div class="block">
      <div class="block-head">
        <h3>Sensitivity Across Tear Depth &amp; Tight-Junction Resistance</h3>
        <span class="tag-ref">Reported, not judged · Internal controls: basal ouabain ${(sens.controls?.ouabain_basal?.predicted_pct ?? 0).toFixed(1)}%</span>
      </div>
      <div class="tbl-wrap">
        <table class="booktabs">
          <thead><tr><th>Intervention</th><th class="num">Primary (2k Ω·cm²)</th><th class="num">1,000 µm Tear</th><th class="num">R<sub>t</sub> = 1,000</th><th class="num">R<sub>t</sub> = 4,000</th></tr></thead>
          <tbody>
            ${preds.map(p => {
              const sVals = [
                p.predicted_pct,
                sens.deep_tear_bath_1000um?.deltas_pct?.[p.id],
                sens.rt_1000_ohm_cm2?.deltas_pct?.[p.id],
                sens.rt_4000_ohm_cm2?.deltas_pct?.[p.id],
              ];
              return `<tr><td><code>${p.id}</code></td>${sVals.map(v => `<td class="num">${v != null ? fmtPct(v) : "—"}</td>`).join("")}</tr>`;
            }).join("")}
          </tbody>
        </table>
      </div>
    </div>` : ""}
  `;

  // Fig 2.1: 3-bar Cornea chart (Published vs 0D TEP vs 3D Wound)
  if (preds.length) {
    const svg = document.getElementById("svg-cornea");
    const W = 640, H = 340, m = { l: 56, r: 18, t: 38, b: 50 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const minY = -80, maxY = 155;
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;
    const y0 = sy(0);

    // Legend top
    [["Published (Reid/Vieira)", "var(--ink)"], ["0D Intact-TEP Rule", "var(--c-slate)"], ["3D Wound Solver (C1)", "var(--c-primary)"]].forEach(([lbl, col], i) => {
      const lx = m.l + i * 190;
      svg.appendChild(svgEl("rect", { x: lx, y: 10, width: 10, height: 10, fill: col, rx: 1 }));
      svg.appendChild(svgEl("text", { x: lx + 15, y: 19, fill: "var(--ink-2)", "font-size": 10.5 }, lbl));
    });

    [-80, -40, 0, 40, 80, 120].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "var(--rule-strong)" : "var(--rule-soft)", "stroke-width": y === 0 ? 1.2 : 1 }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, (y > 0 ? "+" : "") + y + "%"));
    });
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));

    const gw = pw / preds.length;
    preds.forEach((p, i) => {
      const gx = m.l + i * gw;
      if (p.id === "H2_aminophylline" || p.id === "H2_cl_free") {
        svg.appendChild(svgEl("rect", {
          x: gx + 3, y: m.t, width: gw - 6, height: ph,
          fill: p.id === "H2_aminophylline" ? "var(--c-band-ok)" : "var(--c-band-fail)"
        }));
      }
      const bw = (gw - 22) / 3;
      const startX = gx + 8;
      const series = [
        [p.measured_pct, "var(--ink)", "Published"],
        [p.intact_tep_change_pct ?? 0, "var(--c-slate)", "0D Intact TEP"],
        [p.predicted_pct, "var(--c-primary)", "3D Wound Model"]
      ];
      series.forEach(([val, col, nm], j) => {
        const yv = sy(Math.max(minY, Math.min(maxY, val)));
        const r = svgEl("rect", {
          x: startX + j * (bw + 3), y: Math.min(yv, y0), width: bw,
          height: Math.max(2, Math.abs(yv - y0)), fill: col, rx: 1
        });
        r.addEventListener("mousemove", e => showTip(e, `<b>${p.label}</b><br>${nm}: <b>${fmtPct(val)}</b><br>Published: ${fmtPct(p.measured_pct)}`));
        r.addEventListener("mouseleave", hideTip);
        svg.appendChild(r);
      });
      svg.appendChild(svgEl("text", { x: gx + gw / 2, y: H - 24, fill: "var(--ink-2)", "font-size": 10, "text-anchor": "middle" }, p.short_label || p.id));
    });
  }

  // Fig 2.2: 3-way rival bar chart (I4 ATP, I1 DIDS, I2 Furo, I3 Amil)
  if (c34) {
    const svg = document.getElementById("svg-c34");
    const byId = Object.fromEntries((c34.ranked_discriminators || []).map(r => [r.id, r]));
    const keys = [
      ["I4_cl_free_atp_power", "I4 ATP/O₂"],
      ["I1_cl_free_plus_dids", "I1 +DIDS"],
      ["I2_cl_free_plus_furosemide", "I2 +Furo"],
      ["I3_cl_free_plus_amiloride", "I3 +Amil"]
    ].filter(([k]) => byId[k]);
    const W = 600, H = 300, m = { l: 54, r: 16, t: 36, b: 44 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const minY = -80, maxY = 125;
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;
    const y0 = sy(0);

    [["C1 Passive", "var(--c-slate)"], ["C3 Cl⁻/NKCC1 (3.25×)", "var(--c-ok)"], ["C4 ENaC Disinhib. (7.08×)", "var(--c-warn)"]].forEach(([lbl, col], i) => {
      const lx = m.l + i * 175;
      svg.appendChild(svgEl("rect", { x: lx, y: 10, width: 10, height: 10, fill: col, rx: 1 }));
      svg.appendChild(svgEl("text", { x: lx + 14, y: 19, fill: "var(--ink-2)", "font-size": 10 }, lbl));
    });
    [-80, -40, 0, 40, 80, 120].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "var(--rule-strong)" : "var(--rule-soft)", "stroke-width": y === 0 ? 1.2 : 1 }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, (y > 0 ? "+" : "") + y + "%"));
    });
    const gw = pw / keys.length;
    const cols = ["var(--c-slate)", "var(--c-ok)", "var(--c-warn)"];
    const rNames = ["C1 Passive", "C3 Cl⁻/NKCC1", "C4 ENaC"];
    keys.forEach(([k, lbl], i) => {
      const item = byId[k];
      const gx = m.l + i * gw + 14, bw = (gw - 34) / 3;
      item.predictions.forEach((val, j) => {
        const yv = sy(val);
        const r = svgEl("rect", { x: gx + j * (bw + 3), y: Math.min(yv, y0), width: bw, height: Math.max(2, Math.abs(yv - y0)), fill: cols[j], rx: 1 });
        r.addEventListener("mousemove", e => showTip(e, `<b>${item.label}</b><br>${rNames[j]}: <b>${fmtPct(val)}</b><br>3-way info: ${item.info_bits.toFixed(3)} bits`));
        r.addEventListener("mouseleave", hideTip);
        svg.appendChild(r);
      });
      svg.appendChild(svgEl("text", { x: gx + 1.5 * bw + 3, y: H - 20, fill: "var(--ink-2)", "font-size": 10.5, "text-anchor": "middle" }, lbl));
    });
  }
})();

// =========================================================================
// 03. SKIN WOUND (H1, WIDTH-CONDITIONED BFI, RIVAL A vs C, 3D VIEWS)
// =========================================================================
(function renderSkin() {
  const el = document.getElementById("tab-skin");
  const rc = DATA.rivals_c;
  const r1c = rc?.checks?.R1c?.value;
  const r2c = rc?.reported?.R2c?.value;
  const bfiC = rc?.reported?.["R2c-bfi-forward-model"]?.value;
  const r3c = rc?.checks?.R3c?.value;

  el.innerHTML = `
    <div class="masthead">
      <div class="kicker">Section 03 · Mouse &amp; Forearm Skin Electrophysiology (H1, R1–R3c)</div>
      <h2>The Amiloride Failure, Probe Forward Modeling &amp; Rival A vs. Rival C</h2>
      <p class="lede">Full ENaC block predicts a 97.15% mouse wound-field reduction (and 96.94–97.14% across five wound widths under the 320 × 700 µm Kelvin probe) against Nuccitelli 2008's 64 ± 7%. Wound-edge Cl⁻ currents (Rival B/B2) fail to fit 64%, leaving limited penetration (<b>Rival A</b>, d* ≈ 177 µm) vs. a <b>7.42%</b> amiloride-insensitive apical cation battery (<b>Rival C</b>)—which separate with opposite sign even on Nuccitelli's existing BFI instrument.</p>
    </div>

    <div class="stat-strip">
      <div class="stat"><div class="s-lbl">H1 Prediction</div><div class="s-val" style="color:var(--c-fail)">97.2%</div><div class="s-note">vs. 64 ± 7% measured (FAIL)</div></div>
      <div class="stat"><div class="s-lbl">Rival A Access</div><div class="s-val">${r1c ? r1c.A_d_star_um.toFixed(0) + " µm" : "177 µm"}</div><div class="s-note">Predicts +164.8% far-band rise</div></div>
      <div class="stat"><div class="s-lbl">Rival C Share</div><div class="s-val">${r1c ? (r1c.C_alpha_insens * 100).toFixed(2) + "%" : "—"}</div><div class="s-note">Holds 36% field via GHK sat.</div></div>
      <div class="stat"><div class="s-lbl">A vs. C Separation</div><div class="s-val">${r3c ? r3c.best_primary_separation_sd.toFixed(2) + " SD" : "—"}</div><div class="s-note">${r3c ? r3c.best_primary_mutual_info_bits.toFixed(3) + " bits on I3 far band" : ""}</div></div>
      <div class="stat"><div class="s-lbl">Skin ATP Power</div><div class="s-val">${r1c ? r1c.baseline_sheet_atp_uW_cm2.A.toFixed(2) + " µW/cm²" : "—"}</div><div class="s-note">Layer 0 (1,802 live cells)</div></div>
    </div>

    <div class="block">
      <div class="two-col">
        <figure class="plate">
          <div class="plate-top">
            <span class="plate-id">Fig. 3.1 · 320 × 700 µm Kelvin BFI Forward Model</span>
            <div class="seg" id="width-buttons"></div>
          </div>
          <svg id="svg-bfi" class="chart" viewBox="0 0 600 295"></svg>
          <figcaption><strong>Width-conditioned surface-averaged wound field.</strong> <span id="bfi-stats"></span> Dashed amber rule: Nuccitelli 2008 measured 177 mV/mm.</figcaption>
        </figure>
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 3.2 · H1 Amiloride Block Variants</span><span class="tag-ref">runs/skin-amiloride/</span></div>
          <svg id="svg-h1" class="chart" viewBox="0 0 600 295"></svg>
          <figcaption><strong>Uniform fractional block vs. spatially limited penetration.</strong> Shaded band: measured 64 ± 7%. Full uniform block hits 97% regardless of wound width (40–800 µm).</figcaption>
        </figure>
      </div>
    </div>

    ${r1c ? `
    <div class="block">
      <div class="block-head">
        <h3>Rival A (Limited Penetration) vs. Rival C (Amiloride-Insensitive Apical Battery)</h3>
        <span class="tag-ref">runs/skin-rivals-c/result.json · R3c PASS · R1c FAIL (preserved honestly)</span>
      </div>
      <p class="prose">Nonlinear GHK apical saturation means just <b>${(r1c.C_alpha_insens * 100).toFixed(2)}%</b> amiloride-insensitive apical Na⁺ conductance (<code>2.21×10⁻¹⁷ m²/s</code>) reproduces 63.99% near-wound reduction and exact 21.28 mV intact mouse battery (<code>R1c</code> records FAIL strictly because the imported frozen R1 Rival A value 65.16% sits 0.16 pp above ±1 pp). Both point scans (<b>+164.8% vs. −59.6%</b>, 9.66 SD) and Nuccitelli's existing BFI probe (<b>+87.2% vs. −60.8%</b>) separate the two rivals with opposite sign.</p>
      <div class="asym-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 3.3 · Signed Change Under 1 mM Amiloride</span><span class="tag-ref">Rival A vs. Rival C</span></div>
          <svg id="svg-rival-c" class="chart" viewBox="0 0 600 295"></svg>
          <figcaption><strong>Opposite-sign experimental discriminator.</strong> Whole-skin ATP respirometry (<code>I6</code>) has weak SNR (0.44 SD) because basal/spinous cells dominate epidermal ATP load; far-band field (<code>I3</code>) and unwounded intact battery (<code>I5</code>) are decisive.</figcaption>
        </figure>
        <div class="tbl-wrap">
          <table class="booktabs compact">
            <thead><tr><th>Observable (1 mM Amil.)</th><th class="num">Rival A</th><th class="num">Rival C</th><th class="num">Sep. (SD)</th><th>Design</th></tr></thead>
            <tbody>
              <tr><td>Near 20–100 µm (cal.)</td><td class="num">${fmtPct(-100 * r1c.amiloride_reduction_20_100.A)}</td><td class="num">${fmtPct(-100 * r1c.amiloride_reduction_20_100.C)}</td><td class="num">—</td><td>Matched</td></tr>
              <tr><td><b>I3</b> Far 200–400 µm (pt)</td><td class="num"><b>${fmtPct(-100 * r2c.I3_amiloride_far_band.A)}</b></td><td class="num"><b>${fmtPct(-100 * r2c.I3_amiloride_far_band.C)}</b></td><td class="num"><b>${r3c.per_intervention.I3_amiloride_far_band.separation_in_sd.toFixed(2)}</b></td><td>n ≥ 6</td></tr>
              <tr><td><b>I3</b> Far (320×700 BFI)</td><td class="num"><b>${fmtPct(-100 * bfiC.I3_amiloride_far_band.A)}</b></td><td class="num"><b>${fmtPct(-100 * bfiC.I3_amiloride_far_band.C)}</b></td><td class="num">148 pp</td><td>Existing BFI</td></tr>
              <tr><td><b>I5</b> Intact (&gt;300 µm)</td><td class="num">${fmtPct(-100 * r2c.I5_intact_battery_under_amiloride.A)}</td><td class="num"><b>${fmtPct(-100 * r2c.I5_intact_battery_under_amiloride.C)}</b></td><td class="num"><b>${r3c.per_intervention.I5_intact_battery_under_amiloride.separation_in_sd.toFixed(2)}</b></td><td>No wound</td></tr>
              <tr><td><b>I6</b> Skin ATP power</td><td class="num">${fmtPct(100 * r2c.I6_skin_atp_power.A, 2)}</td><td class="num">${fmtPct(100 * r2c.I6_skin_atp_power.C, 2)}</td><td class="num">${r3c.per_intervention.I6_skin_atp_power.separation_in_sd.toFixed(2)}</td><td>Low SNR</td></tr>
            </tbody>
          </table>
        </div>
      </div>
    </div>` : ""}

    <div class="block">
      <div class="block-head">
        <h3>3D Anatomy, Molecular Nanoscope &amp; Rival A Spatial Profile</h3>
        <span class="tag-ref">docs/skin.md · docs/nanoscope.md</span>
      </div>
      <div class="two-col">
        ${DATA.figures.nanoscope ? `<figure class="darkroom"><div class="frame"><img src="${DATA.figures.nanoscope}" alt="Molecular nanoscope" /></div><figcaption><strong>Plate 3A — Apical Granular Membrane Nanoscope.</strong> PDB ion channels &amp; pumps (ENaC 6BQN, TWIK-1 3UKM, Na/K-ATPase 7E20) instanced at counts derived from per-face conductances.</figcaption></figure>` : ""}
        ${DATA.figures.rival_a_profile ? `<figure class="plate"><img src="${DATA.figures.rival_a_profile}" style="width:100%;height:auto;display:block" alt="Rival A spatial profile" /><figcaption><strong>Plate 3B — Rival A Sub-Corneal Spatial Field Profile.</strong> Limited access (~177 µm) shifts the electric field peak outward from the wound edge to the drug boundary.</figcaption></figure>` : ""}
      </div>
    </div>
  `;

  // Interactive BFI chart
  const bfiKeys = Object.keys(DATA.bfi_series || {});
  let activeKey = bfiKeys.includes("w120") ? "w120" : bfiKeys[0];
  const btnWrap = document.getElementById("width-buttons");
  function drawBfi() {
    const svg = document.getElementById("svg-bfi"); svg.innerHTML = "";
    if (!activeKey) return;
    const s = DATA.bfi_series[activeKey];
    const W = 600, H = 295, m = { l: 54, r: 18, t: 32, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxX = Math.max(...s.dist_um, 400), maxY = 195;
    const sx = x => m.l + (x / maxX) * pw;
    const sy = y => m.t + ph - (y / maxY) * ph;

    // Legend top
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l + 18, y1: 14, y2: 14, stroke: "var(--c-primary)", "stroke-width": 2.4 }));
    svg.appendChild(svgEl("text", { x: m.l + 23, y: 18, fill: "var(--ink-2)", "font-size": 10.5 }, `Unblocked (${s.width_um} µm)`));
    svg.appendChild(svgEl("line", { x1: m.l + 180, x2: m.l + 198, y1: 14, y2: 14, stroke: "var(--c-fail)", "stroke-width": 2.2, "stroke-dasharray": "5,3" }));
    svg.appendChild(svgEl("text", { x: m.l + 203, y: 18, fill: "var(--ink-2)", "font-size": 10.5 }, "1 mM Amiloride"));

    [0, 50, 100, 150, 177].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 177 ? "var(--c-warn)" : "var(--rule-soft)", "stroke-dasharray": y === 177 ? "5,4" : "" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: y === 177 ? "var(--c-warn)" : "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, y));
    });
    svg.appendChild(svgEl("text", { x: W - m.r - 4, y: sy(177) - 5, fill: "var(--c-warn)", "font-size": 9.5, "text-anchor": "end", "font-family": "var(--mono)" }, "Nuccitelli 2008: 177 mV/mm"));
    [0, 100, 200, 300, 400].forEach(x => {
      svg.appendChild(svgEl("text", { x: sx(x), y: H - 16, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "middle", "font-family": "var(--mono)" }, x + " µm"));
    });
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));

    bfiKeys.forEach(k => {
      const it = DATA.bfi_series[k];
      const pts = it.dist_um.map((x, i) => `${sx(x)},${sy(it.unblocked_field[i])}`).join(" ");
      svg.appendChild(svgEl("polyline", { points: pts, fill: "none", stroke: k === activeKey ? "var(--c-primary)" : "var(--rule)", "stroke-width": k === activeKey ? 2.5 : 1.1 }));
    });
    const ptsBlk = s.dist_um.map((x, i) => `${sx(x)},${sy(s.amiloride_field[i])}`).join(" ");
    svg.appendChild(svgEl("polyline", { points: ptsBlk, fill: "none", stroke: "var(--c-fail)", "stroke-width": 2.2, "stroke-dasharray": "5,3" }));
    document.getElementById("bfi-stats").textContent =
      `BFI 0–100 µm: ${s.unblocked_0_100.toFixed(1)} → ${s.amiloride_0_100.toFixed(1)} mV/mm (${s.reduction_pct.toFixed(2)}% drop; point field ${s.point_0_100.toFixed(1)} mV/mm).`;
  }
  bfiKeys.forEach(k => {
    const b = document.createElement("button");
    b.textContent = DATA.bfi_series[k].width_um + "µm";
    if (k === activeKey) b.classList.add("sel");
    b.onclick = () => {
      activeKey = k;
      btnWrap.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel"); drawBfi();
    };
    btnWrap.appendChild(b);
  });
  drawBfi();

  // H1 variants bar chart
  const h1 = DATA.h1_variants || {};
  const svgH1 = document.getElementById("svg-h1");
  const hItems = [
    ["uniform_25", "25%"], ["uniform_50", "50%"], ["uniform_75", "75%"],
    ["uniform_90", "90%"], ["primary", "100%"], ["within_50", "≤50µm"],
    ["within_100", "≤100µm"], ["within_200", "≤200µm"]
  ].filter(([k]) => h1[k] !== undefined);
  if (hItems.length) {
    const W = 600, H = 295, m = { l: 48, r: 16, t: 28, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sy = y => m.t + ph - (y / 106) * ph;
    svgH1.appendChild(svgEl("rect", { x: m.l, y: sy(71), width: pw, height: sy(57) - sy(71), fill: "var(--c-band-ok)" }));
    svgH1.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(64), y2: sy(64), stroke: "var(--c-ok)", "stroke-dasharray": "5,4" }));
    svgH1.appendChild(svgEl("text", { x: m.l + 6, y: sy(71) - 5, fill: "var(--c-ok)", "font-size": 9.5, "text-anchor": "start", "font-family": "var(--mono)" }, "Measured 64 ± 7% (Nuccitelli 2008)"));
    [0, 25, 50, 75, 100].forEach(y => {
      svgH1.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "var(--rule-soft)" }));
      svgH1.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, y + "%"));
    });
    svgH1.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svgH1.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    const bw = pw / hItems.length;
    hItems.forEach(([k, lbl], i) => {
      const val = h1[k] * 100;
      const x = m.l + i * bw + 8, w = bw - 16;
      const col = k === "primary" ? "var(--c-fail)" : (Math.abs(val - 64) <= 14 ? "var(--c-ok)" : "var(--c-primary)");
      const rect = svgEl("rect", { x, y: sy(val), width: w, height: sy(0) - sy(val), fill: col, rx: 1 });
      rect.addEventListener("mousemove", e => showTip(e, `${lbl}: <b>${val.toFixed(1)}%</b> wound-field drop`));
      rect.addEventListener("mouseleave", hideTip);
      svgH1.appendChild(rect);
      svgH1.appendChild(svgEl("text", { x: x + w / 2, y: sy(val) - 5, fill: "var(--ink)", "font-size": 9.5, "text-anchor": "middle", "font-family": "var(--mono)" }, val.toFixed(0)));
      svgH1.appendChild(svgEl("text", { x: x + w / 2, y: H - 18, fill: "var(--ink-2)", "font-size": 9.5, "text-anchor": "middle" }, lbl));
    });
  }

  // Fig 3.3: Rival A vs Rival C chart
  if (r1c) {
    const svg = document.getElementById("svg-rival-c");
    const W = 600, H = 295, m = { l: 54, r: 16, t: 36, b: 44 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const minY = -85, maxY = 185;
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;
    const y0 = sy(0);

    [["Rival A (limited 177 µm)", "var(--c-primary)"], ["Rival C (7.4% insens., uniform)", "var(--c-ok)"]].forEach(([lbl, col], i) => {
      const lx = m.l + i * 220;
      svg.appendChild(svgEl("rect", { x: lx, y: 10, width: 10, height: 10, fill: col, rx: 1 }));
      svg.appendChild(svgEl("text", { x: lx + 14, y: 19, fill: "var(--ink-2)", "font-size": 10.5 }, lbl));
    });
    [-80, -40, 0, 40, 80, 120, 160].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "var(--rule-strong)" : "var(--rule-soft)", "stroke-width": y === 0 ? 1.2 : 1 }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, (y > 0 ? "+" : "") + y + "%"));
    });
    const groups = [
      ["Near (cal.)", -100 * r1c.amiloride_reduction_20_100.A, -100 * r1c.amiloride_reduction_20_100.C],
      ["I3 Far (pt)", -100 * r2c.I3_amiloride_far_band.A, -100 * r2c.I3_amiloride_far_band.C],
      ["I3 Far (BFI)", -100 * bfiC.I3_amiloride_far_band.A, -100 * bfiC.I3_amiloride_far_band.C],
      ["I5 Battery", -100 * r2c.I5_intact_battery_under_amiloride.A, -100 * r2c.I5_intact_battery_under_amiloride.C],
      ["I6 ATP", 100 * r2c.I6_skin_atp_power.A, 100 * r2c.I6_skin_atp_power.C]
    ];
    const gw = pw / groups.length;
    groups.forEach(([lbl, va, vc], i) => {
      const gx = m.l + i * gw + 12, bw = (gw - 28) / 2;
      [[va, "var(--c-primary)", "Rival A"], [vc, "var(--c-ok)", "Rival C"]].forEach(([val, col, nm], j) => {
        const yv = sy(val);
        const r = svgEl("rect", { x: gx + j * (bw + 4), y: Math.min(yv, y0), width: bw, height: Math.max(2, Math.abs(yv - y0)), fill: col, rx: 1 });
        r.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b> · ${nm}<br>Signed change: <b>${fmtPct(val)}</b>`));
        r.addEventListener("mouseleave", hideTip);
        svg.appendChild(r);
      });
      svg.appendChild(svgEl("text", { x: gx + bw + 2, y: H - 18, fill: "var(--ink-2)", "font-size": 10, "text-anchor": "middle" }, lbl));
    });
  }
})();

// =========================================================================
// 04. IDENTIFIABILITY, METROLOGY & EMPIRICAL REPLAY (CHEN 2024)
// =========================================================================
(function renderPhase3() {
  const el = document.getElementById("tab-phase3");
  const p3 = DATA.phase3 || {};
  const cor = p3.cornea, d5 = p3.cornea_d5, met = p3.metrology, chen = p3.chen2024;
  const fig3 = p3.chen2024_fig3, cole = p3.cole2019_cv;
  if (!cor && !met) { el.innerHTML = `<p class="prose">No Phase 3 records found.</p>`; return; }

  const d5Obj = d5?.reported?.design_d5?.value;
  const sensors = met?.reported?.sensor_ranking?.value || [];
  const rivals = cor?.reported?.rivals_c1_vs_c2?.value;
  const idDesigns = cor?.reported?.identifiability?.value?.designs || {};
  const allDesigns = { ...idDesigns, ...(d5Obj ? { D5_full_plus_na_i: d5Obj } : {}) };
  const params = cor?.reported?.identifiability?.value?.param_names || [];

  el.innerHTML = `
    <div class="masthead">
      <div class="kicker">Section 04 · Inverse Identifiability, Sensor Metrology &amp; Public Empirical Replays</div>
      <h2>Fisher CRLB Designs (D1–D5), Optical Metrology Limits &amp; 3-Valued Empirical Audits</h2>
      <p class="lede">Inverse-problem auditing proves that wound pharmacology and ATP respirometry alone still leave Na/K-ATPase unidentifiable (86.1% CRLB) until intracellular [Na⁺]<sub>i</sub> is measured in Design D5 (κ = 6.65, 7.8% max recovery error). Across three independent public datasets (Chen et al. 2024 Fig. 4 &amp; Fig. 3; Cole et al. 2019 Table S1), the same 3-valued <code>FeatureContract</code> engine verifies published ANOVAs and within-day precision while returning honest <code>UNKNOWN</code> verdicts wherever single-cell linkage or cross-day scale factors are unidentifiable.</p>
    </div>

    <div class="stat-strip">
      <div class="stat"><div class="s-lbl">D5 Recovery Gate</div><div class="s-val" style="color:var(--c-ok)">${d5?.checks?.P3_id_d5_recoverable?.passed ? "PASS" : "—"}</div><div class="s-note">Max error ${((d5Obj?.synthetic_recovery?.max_relative_error ?? 0) * 100).toFixed(2)}% (5/5 params)</div></div>
      <div class="stat"><div class="s-lbl">FIM Condition κ</div><div class="s-val">${(d5Obj?.condition_number ?? 0).toFixed(2)}</div><div class="s-note">Down from 189.6 (drugs only)</div></div>
      <div class="stat"><div class="s-lbl">ATP vs. FLIM Info</div><div class="s-val">${(met?.checks?.P3_metrology_degeneracy?.value?.atp_respirometry_bits ?? 0).toFixed(2)} b</div><div class="s-note">vs. 0.025 b for 19 mV FLIM</div></div>
      <div class="stat"><div class="s-lbl">Public Empirical Audits</div><div class="s-val">3 datasets</div><div class="s-note">${chen?.pairs ?? 0} pairs · ${fig3?.total_patched_cells ?? 0} patched · ${cole ? "140 CFPS" : "—"}</div></div>
    </div>

    <div class="block">
      <div class="block-head">
        <h3>5-Design Corneal Fisher Identifiability Matrix (Log-Parameter Relative CRLB SD)</h3>
        <span class="tag-ref">runs/phase3-cornea/ · runs/phase3-cornea-d5/</span>
      </div>
      <div class="tbl-wrap">
        <table class="booktabs">
          <thead><tr><th>Design</th><th class="num"># Obs</th><th class="num">κ (Cond.)</th>${params.map(p => `<th class="num">${p}</th>`).join("")}<th>Status</th></tr></thead>
          <tbody>
            ${Object.entries(allDesigns).map(([name, d]) => {
              const cr = d.crlb_relative_sd || {};
              return `<tr>
                <td><code>${name}</code></td>
                <td class="num">${d.n_observables}</td>
                <td class="num">${d.condition_number != null ? d.condition_number.toFixed(1) : "∞"}</td>
                ${params.map(p => {
                  const v = cr[p];
                  const col = v == null ? "var(--c-fail)" : (v <= 0.20 ? "var(--c-ok)" : (v <= 0.40 ? "var(--c-warn)" : "var(--c-fail)"));
                  return `<td class="num" style="color:${col};font-weight:${v != null && v <= 0.20 ? 700 : 400}">${v != null ? (v * 100).toFixed(1) + "%" : "∞"}</td>`;
                }).join("")}
                <td>${mk(d.status === "RECOVERABLE", "RECOVERABLE", "UNIDENTIFIABLE")}</td>
              </tr>`;
            }).join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="block">
      <div class="two-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 4.1 · Sensor Information on 30 mV Degenerate Corneas</span><span class="tag-ref">max log₂3 = 1.585 bits</span></div>
          <svg id="svg-metrology" class="chart" viewBox="0 0 600 280"></svg>
          <figcaption><strong>Three distinct corneas (R<sub>t</sub> = 1k, 2k, 4k Ω·cm²) share exact 30.0 mV intact TEP yet span 2.25× ATP power.</strong> Single-trial 19 mV FLIM recovers 0.025 bits vs. 1.581 bits for respirometry.</figcaption>
        </figure>
        ${rivals ? `
        <div class="tbl-wrap">
          <div class="block-head" style="margin-bottom:10px">
            <h3 style="font-size:1.1rem">Eliminated Rival C2 (Global WNK/SPAK)</h3>
            <span class="tag-ref">Breaks Na⁺-free &amp; furosemide</span>
          </div>
          <p class="prose" style="font-size:12.5px">Global intracellular low-[Cl⁻]<sub>i</sub> upregulation fails collateral tests (<code>Na⁺-free −0.8%</code>, <code>furosemide +16.8%</code>). Ranked C1 vs. C2 discriminators:</p>
          <table class="booktabs compact">
            <thead><tr><th>Experiment</th><th class="num">C1 vs. C2</th><th class="num">Bits</th><th class="num">Bits/hr</th></tr></thead>
            <tbody>
              ${(rivals.ranked_discriminators || []).map(r => `<tr>
                <td><code>${r.id.replace("cl_free_", "Cl⁻-free ").replace("aminophylline_plus_furosemide", "amino+furo").replace(/_/g, " ")}</code></td>
                <td class="num">${r.predictions[0].toFixed(1)} vs ${r.predictions[1].toFixed(1)} ${r.unit}</td>
                <td class="num"><b>${r.info_bits.toFixed(3)}</b></td>
                <td class="num">${r.bits_per_effective_hr.toFixed(2)}</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>` : ""}
      </div>
    </div>

    ${chen ? `
    <div class="block">
      <div class="block-head">
        <h3>Empirical Data Audit: Chen et al. 2024 Fig. 4 (Nature, SHA-256 Verified)</h3>
        <span class="tag-ref">runs/empirical-chen2024/result.json · docs/reproduce-chen2024.md</span>
      </div>
      <p class="prose">Byte-for-byte replay from the public Springer Nature workbook reproduces both published post-exposure ANOVAs—Jump Frequency <code>F(3,125) = ${(chen.post_exposure_anova?.jumps_per_hour?.F ?? 0).toFixed(3)}</code> (published 14.03) and Jump Length <code>F(3,125) = ${(chen.post_exposure_anova?.mean_jump_length_um?.F ?? 0).toFixed(3)}</code> (published 5.648)—while flagging the unresolved <b>35 vs. 37</b> row/caption mismatch in <code>TS_scrambled</code>.</p>
      <div class="tbl-wrap">
        <table class="booktabs">
          <thead><tr><th>Experimental Group</th><th class="num">Workbook Pairs</th><th class="num">Caption n</th><th>Audit</th><th class="num">Freq (jumps/h)</th><th class="num">Jump Length (µm)</th></tr></thead>
          <tbody>
            ${(chen.groups || []).map(g => `<tr>
              <td><code>${g.group}</code></td>
              <td class="num">${g.source_pairs}</td>
              <td class="num">${g.caption_cells}</td>
              <td>${g.count_matches_caption ? mk(true, "MATCH") : `<span class="mk mk-warn">35 vs 37</span>`}</td>
              <td class="num">${g.mean_jumps_per_hour.toFixed(3)}</td>
              <td class="num">${g.mean_jump_length_um.toFixed(2)}</td>
            </tr>`).join("")}
          </tbody>
        </table>
      </div>
    </div>` : ""}

    ${(fig3 || cole) ? `
    <div class="block">
      <div class="block-head">
        <h3>3-Valued Contract Generalization Across Second &amp; Third Empirical Workflows</h3>
        <span class="tag-ref">runs/empirical-chen2024-fig3/ · runs/empirical-cole2019-cv/</span>
      </div>
      <div class="two-col">
        ${fig3 ? `
        <div class="tbl-wrap">
          <div class="block-head" style="margin-bottom:10px">
            <h3 style="font-size:1.08rem">Chen 2024 Fig. 3f Patch Clamp &amp; Fig. 3b Fura-2</h3>
            <span class="tag-ref">F(3,56) = ${(fig3.figure_3f_barium_current_inactivation?.one_way_anova?.F ?? 0).toFixed(2)}</span>
          </div>
          <p class="prose" style="font-size:12.5px">60 whole-cell Ba²⁺ recordings reproduce published <code>F = 25.34</code>; 110 Fura-2 traces show <code>+${(fig3.figure_3b_fura_2_ratio_automatic_peak?.TS_ASO14?.aggregate_first_minus_cellwise ?? 0).toFixed(4)}</code> aggregation non-commutativity on <code>TS_ASO14</code>.</p>
          <table class="booktabs compact">
            <thead><tr><th>Contract Clause</th><th class="num">SEM Interval (pp)</th><th>Verdict</th></tr></thead>
            <tbody>
              ${(fig3.contract_evaluation?.clauses || []).map(c => `<tr>
                <td><code>${c.name.replace("_vs_control", "").replace("_vs_ts", "")}</code></td>
                <td class="num">${c.interval ? `[${c.interval[0].toFixed(1)}, ${c.interval[1].toFixed(1)}]` : "unavailable"}</td>
                <td>${mkStatus(c.verdict)}</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>` : ""}
        ${cole ? `
        <div class="tbl-wrap">
          <div class="block-head" style="margin-bottom:10px">
            <h3 style="font-size:1.08rem">Cole 2019 Table S1 Multi-Day CFPS Dispersion</h3>
            <span class="tag-ref">40 fresh + 100 acoustic</span>
          </div>
          <p class="prose" style="font-size:12.5px">Fresh (<code>${(cole.series?.baseline_fresh?.unweighted_mean_of_within_day_cv_percent ?? 0).toFixed(2)}%</code>) and acoustic (<code>${(cole.series?.acoustic_handling?.unweighted_mean_of_within_day_cv_percent ?? 0).toFixed(2)}%</code>) pass within-day bounds; pooled cross-day CV returns <code>UNKNOWN</code> because day means μ<sub>d</sub> cancel.</p>
          <table class="booktabs compact">
            <thead><tr><th>Contract Clause</th><th class="num">SEM Interval (%)</th><th>Verdict</th></tr></thead>
            <tbody>
              ${(cole.contract_evaluation?.clauses || []).map(c => `<tr>
                <td><code>${c.name}</code></td>
                <td class="num">${c.interval ? `[${c.interval[0].toFixed(2)}, ${c.interval[1].toFixed(2)}]` : "unidentifiable"}</td>
                <td>${mkStatus(c.verdict)}</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>` : ""}
      </div>
    </div>` : ""}
  `;

  if (sensors.length) {
    const svg = document.getElementById("svg-metrology");
    const W = 600, H = 280, m = { l: 168, r: 44, t: 22, b: 36 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxB = 1.65;
    const sx = b => m.l + (b / maxB) * pw;
    const shortLbl = {
      sheet_atp_respirometry: "ATP / O₂ respirometry (5%)",
      patch_clamp_0p5mv: "Patch clamp V_ap (0.5 mV)",
      vibrating_probe_abs_wound: "Vibrating probe abs (10%)",
      flim_within_cell_3p5mv: "FLIM calibrated (3.5 mV)",
      flim_between_cell_19mv: "FLIM single-trial (19 mV)",
      intact_tep_electrode: "Intact TEP alone (1 mV)"
    };
    [0, 0.5, 1.0, 1.5].forEach(b => {
      svg.appendChild(svgEl("line", { x1: sx(b), x2: sx(b), y1: m.t, y2: H - m.b, stroke: "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: sx(b), y: H - 14, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "middle", "font-family": "var(--mono)" }, b.toFixed(1)));
    });
    const xCeil = sx(Math.log2(3));
    svg.appendChild(svgEl("line", { x1: xCeil, x2: xCeil, y1: m.t, y2: H - m.b, stroke: "var(--c-warn)", "stroke-dasharray": "4,3" }));
    svg.appendChild(svgEl("text", { x: xCeil, y: m.t - 6, fill: "var(--c-warn)", "font-size": 9.5, "text-anchor": "end", "font-family": "var(--mono)" }, "ceiling 1.585 b"));
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));

    const rh = ph / sensors.length;
    sensors.forEach((s, i) => {
      const y = m.t + i * rh + 6, bh = rh - 12;
      const bw = Math.max(2, sx(s.info_bits) - m.l);
      const col = s.info_bits > 1.3 ? "var(--c-ok)" : (s.info_bits > 0.3 ? "var(--c-warn)" : "var(--c-fail)");
      svg.appendChild(svgEl("text", { x: m.l - 8, y: y + bh * 0.68, fill: "var(--ink-2)", "font-size": 10.5, "text-anchor": "end" }, shortLbl[s.id] || s.id));
      const r = svgEl("rect", { x: m.l, y, width: bw, height: bh, fill: col, rx: 1 });
      r.addEventListener("mousemove", e => showTip(e, `<b>${s.label}</b><br>Info: <b>${s.info_bits.toFixed(3)} bits</b><br>Efficiency: ${s.bits_per_effective_hr.toFixed(2)} bits/eff-hr`));
      r.addEventListener("mouseleave", hideTip);
      svg.appendChild(r);
      svg.appendChild(svgEl("text", { x: m.l + bw + 5, y: y + bh * 0.68, fill: "var(--ink)", "font-size": 10, "font-weight": 600, "font-family": "var(--mono)" }, s.info_bits.toFixed(3)));
    });
  }
})();

// =========================================================================
// 05. IN-SILICO REHEARSALS, LIVE 3-VALUED DEBUGGER & BIOELECTRIC MEMORY
// =========================================================================
(function renderRehearsal() {
  const el = document.getElementById("tab-rehearsal");
  const reh = DATA.rehearsal;
  if (!reh) { el.innerHTML = `<p class="prose">No rehearsal record found.</p>`; return; }

  const ch = reh.checks || {};
  const nPass = Object.values(ch).filter(c => c.passed).length;
  const nTot = Object.keys(ch).length;
  const sp = reh.reported?.sheet_profiles?.value || {};
  const salt = reh.reported?.saltation_migration?.value || {};
  const as1 = ch.AS1_conservation_kcc2?.value || {};
  const as2 = ch.AS2_symmetry_and_boundary?.value || {};
  const as5 = ch.AS5_saltation_vs_null?.value || {};
  const as6 = ch.AS6_cadence_attenuation?.value || {};
  const mem = DATA.memory;
  const mch = mem?.checks || {};
  const m2 = mch.MEM2_establish_and_persist?.value || {};
  const m3 = mch.MEM3_reset_erase?.value || {};
  const cl2 = mch.CL2_closed_loop_memory_vs_passive?.value || {};

  el.innerHTML = `
    <div class="masthead">
      <div class="kicker">Section 05 · In-Silico Assembloid Rehearsal &amp; Persistent Bioelectric Memory</div>
      <h2>Synthetic Senders, 3-Valued Observation Contracts &amp; Kir2.1 + Nav1.3 Latch</h2>
      <p class="lede">Computational end-to-end rehearsals of the Adamala × Levin × Pașca emulation stack. Every contract explicitly returns <b>UNKNOWN</b> when sensor calibration offsets mask absolute voltages, and every migration contrast is paired against a bioelectric-off null comparator.</p>
    </div>

    <div class="epistemic-banner">
      <strong>In-Silico Rehearsal</strong> These results are dynamical design tests on simulated 3D tissue sheets—not experimental proof in living human assembloids (<code>docs/assembloid-rehearsal.md</code>, <code>docs/memory-rehearsal.md</code>).
    </div>

    <div class="stat-strip">
      <div class="stat"><div class="s-lbl">Assembloid AS1–AS6</div><div class="s-val">${nPass} / ${nTot}</div><div class="s-note">AS4 caught −1.69 mV flank</div></div>
      <div class="stat"><div class="s-lbl">KCC2 Cl⁻ Switch</div><div class="s-val">${(as1.immature_cl_i_mM ?? 0).toFixed(1)} → ${(as1.mature_kcc2_cl_i_mM ?? 0).toFixed(1)}</div><div class="s-note">mM [Cl⁻]<sub>i</sub> · KCL ${(as1.max_kcl_residual ?? 0).toExponential(1)}</div></div>
      <div class="stat"><div class="s-lbl">Memory Hold (4 s)</div><div class="s-val">${mem ? "+" + (m2.post_release_kir21_step_5s_mV ?? 0).toFixed(1) + " mV" : "—"}</div><div class="s-note">vs. ${(m2.post_release_passive_step_5s_mV ?? 0).toFixed(2)} mV passive</div></div>
      <div class="stat"><div class="s-lbl">Closed-Loop R</div><div class="s-val">${mem ? "+" + (cl2.r_memory_um ?? 0).toFixed(1) + " µm" : "—"}</div><div class="s-note">Null ${(cl2.r_null_um ?? 0).toFixed(1)} µm</div></div>
      <div class="stat"><div class="s-lbl">Cadence Loss</div><div class="s-val">${(as6.median_path_loss_pct ?? 0).toFixed(1)}%</div><div class="s-note">30→60 min stride (Weidman)</div></div>
    </div>

    <div class="block">
      <div class="block-head">
        <h3>Interactive 3-Valued (PASS / FAIL / UNKNOWN) Contract Debugger</h3>
        <span class="tag-ref">Evaluated live on 12 × 6 3D tissue V<sub>mem</sub>(x)</span>
      </div>
      <p class="prose">Adjust sensor local noise and unknown calibration offset on the real 12 × 6 synthetic-sender profile. Notice how exact/patch clamp immediately catches the −1.69 mV left-flank floor breach on Frozen AS4 as <b>FAIL</b>, while 19 mV single-trial FLIM honestly degrades it to <b>UNKNOWN</b> and offset-invariant <code>center_step</code> stays resolvable.</p>
      <div class="toolbar">
        <label class="ctrl-lbl">Arm:
          <select class="ctrl" id="dbg-arm">
            <option value="forward">Forward (+)</option>
            <option value="mirrored">Mirrored (−)</option>
            <option value="uniform">Uniform (0)</option>
            <option value="release">Post-Release</option>
          </select>
        </label>
        <label class="ctrl-lbl">Contract:
          <select class="ctrl" id="dbg-contract">
            <option value="frozen">Frozen AS4 ([−65, −30] mV)</option>
            <option value="phys">Physiological ([−80, −30] mV)</option>
          </select>
        </label>
        <label class="ctrl-lbl">Shared Offset:
          <select class="ctrl" id="dbg-offset">
            <option value="0">0.0 mV (Exact Solver)</option>
            <option value="0.5">0.5 mV (Patch Clamp)</option>
            <option value="19">19.0 mV (FLIM 19 mV)</option>
            <option value="unknown" selected>Unknown (Relative FLIM)</option>
          </select>
        </label>
        <label class="ctrl-lbl">Local Error ±<b id="dbg-err-lbl">0.25</b> mV
          <input id="dbg-err" type="range" min="0" max="5" step="0.25" value="0.25" />
        </label>
        <span id="dbg-overall" style="margin-left:auto"></span>
      </div>
      <div class="tbl-wrap" id="dbg-table-wrap"></div>
    </div>

    <div class="block">
      <div class="two-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 5.1 · Spatial V<sub>mem</sub>(x) Across 8 Sites</span><span class="tag-ref">Mirror symmetry ±${Math.abs(as2.forward_step_mV ?? 0).toFixed(1)} mV</span></div>
          <svg id="svg-reh-vmem" class="chart" viewBox="0 0 600 295"></svg>
          <figcaption><strong>Matched-dose sender arms on 12 × 6 hexagonal sheet.</strong> Forward (+) and Mirrored (−) invert cleanly; post-release and fuel-exhausted profiles collapse.</figcaption>
        </figure>
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 5.2 · Establish ≠ Maintain ≠ Persist</span><span class="tag-ref">cue_off 0.8 s · finite fuel</span></div>
          <svg id="svg-reh-traces" class="chart" viewBox="0 0 600 295"></svg>
          <figcaption><strong>Passive tissue requires continuous sender drive.</strong> Midline voltage step collapses below 2 mV upon abrupt cue shutoff or sender fuel exhaustion (dashed amber).</figcaption>
        </figure>
      </div>
    </div>

    ${mem ? `
    <div class="block">
      <div class="block-head">
        <h3>Persistent 3D Bioelectric Memory (Kir2.1 + Nav1.3 + GapJunctionGate · 6/6 PASS)</h3>
        <span class="tag-ref">runs/bioelectric-memory/result.json · 100% verbatim BETSE channels</span>
      </div>
      <p class="prose">Pairing verbatim BETSE <code>Kir2p1 + Nav1p3</code> produces a 74.2 mV GHK bistable latch (−84.8 vs. −10.6 mV) that holds a razor-sharp <b>+${(m2.post_release_kir21_step_5s_mV ?? 0).toFixed(1)} mV</b> domain wall 4.0 s after cue shutoff (interface GJ gate ${(m2.min_interface_gj_open ?? 0).toFixed(3)}), erases cleanly to ${(m3.erased_final_step_mV ?? 0).toFixed(3)} mV under transient <code>Nav1p3</code> block, and drives closed-loop <code>CaV1p2_WT</code> migration (<b>R = +${(cl2.r_memory_um ?? 0).toFixed(1)} µm</b> vs. null ${(cl2.r_null_um ?? 0).toFixed(1)} µm).</p>
      <div class="two-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 5.3 · Latch, Mirror, Erase &amp; Passive Collapse</span><span class="tag-ref">step mV vs. time</span></div>
          <svg id="svg-mem-traces" class="chart" viewBox="0 0 600 285"></svg>
          <figcaption><strong>Dynamic domain-wall memory.</strong> Cue ends at t = 1.0 s; transient Nav1.3 wash (2.25–3.25 s) resets the boundary back to uniform rest.</figcaption>
        </figure>
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 5.4 · Pașca Saltatory Migration vs. Null</span><span class="tag-ref">12 h · 40 tracks/arm</span></div>
          <svg id="svg-reh-salt" class="chart" viewBox="0 0 600 285"></svg>
          <figcaption><strong>Coupled V<sub>mem</sub> steering vs. prespecified null and E-field-only comparator.</strong> Coupled reversal contrast R = +${(as5.r_coupled_um ?? 0).toFixed(1)} µm vs. null ${(as5.r_null_um ?? 0).toFixed(1)} µm.</figcaption>
        </figure>
      </div>
    </div>` : ""}

    <div class="block">
      <div class="two-col">
        ${DATA.figures.sender_3d ? `<figure class="darkroom"><div class="frame"><img src="${DATA.figures.sender_3d}" alt="3D sender boundary" /></div><figcaption><strong>Plate 5A — 3D Synthetic-Sender Sheet.</strong> 72 coupled hexagonal prisms transitioning from hyperpolarized left flank (−69 mV) to depolarized sender flank (−20 mV).</figcaption></figure>` : ""}
        <div class="tbl-wrap">
          <div class="block-head" style="margin-bottom:10px"><h3 style="font-size:1.1rem">Biological Axes &amp; Cadence Audit</h3></div>
          <table class="booktabs">
            <thead><tr><th>Axis</th><th>Baseline / Immature</th><th>Perturbed / Mature</th><th>Sign</th></tr></thead>
            <tbody>
              <tr><td>KCC2 [Cl⁻]<sub>i</sub></td><td><code>${(salt.kcc2_switch?.immature?.mean_cl_in_mm ?? 0).toFixed(1)} mM</code></td><td><code>${(salt.kcc2_switch?.mature_kcc2?.mean_cl_in_mm ?? 0).toFixed(1)} mM</code></td><td>${mk(true, "EXTRUDED")}</td></tr>
              <tr><td>KCC2 Jump Freq</td><td><code>${(salt.kcc2_switch?.immature?.mean_jump_freq_per_h ?? 0).toFixed(3)} /h</code></td><td><code>${(salt.kcc2_switch?.mature_kcc2?.mean_jump_freq_per_h ?? 0).toFixed(3)} /h</code></td><td>${mk(true, "BORTONE ↓")}</td></tr>
              <tr><td>CaV1.2 TS Length</td><td><code>${(salt.cav12_timothy?.control?.mean_jump_length_um ?? 0).toFixed(2)} µm</code></td><td><code>${(salt.cav12_timothy?.timothy_syndrome?.mean_jump_length_um ?? 0).toFixed(2)} µm</code></td><td>${mk(true, "CHEN ↓")}</td></tr>
              <tr><td>30→60m Cadence</td><td>Disp diff <code>${(as6.max_displacement_diff_um ?? 0).toExponential(1)}</code></td><td>Path loss <code>${(as6.median_path_loss_pct ?? 0).toFixed(2)}%</code></td><td>${mk(true, "WEIDMAN")}</td></tr>
            </tbody>
          </table>
        </div>
      </div>
    </div>
  `;

  // Live 3-valued debugger
  (function initDebugger() {
    const selArm = document.getElementById("dbg-arm");
    const selCon = document.getElementById("dbg-contract");
    const selOff = document.getElementById("dbg-offset");
    const rngErr = document.getElementById("dbg-err");
    const errLbl = document.getElementById("dbg-err-lbl");
    const ovBox = document.getElementById("dbg-overall");
    const tblWrap = document.getElementById("dbg-table-wrap");
    const profs = sp.profiles_8site_mV || {};

    function classify(iv, loB, hiB) {
      if (!iv) return "UNKNOWN";
      const [lo, hi] = iv;
      const lower = loB === null ? -Infinity : loB;
      const upper = hiB === null ? Infinity : hiB;
      if (hi < lower || lo > upper) return "FAIL";
      if (lo >= lower && hi <= upper) return "PASS";
      return "UNKNOWN";
    }
    function absIv(lo, hi) {
      if (lo <= 0 && hi >= 0) return [0, Math.max(Math.abs(lo), Math.abs(hi))];
      return [Math.min(Math.abs(lo), Math.abs(hi)), Math.max(Math.abs(lo), Math.abs(hi))];
    }
    function update() {
      const vals = profs[selArm.value] || [];
      if (vals.length < 8) return;
      const err = parseFloat(rngErr.value);
      errLbl.textContent = err.toFixed(2);
      const off = selOff.value === "unknown" ? null : parseFloat(selOff.value);
      const leftMin = selCon.value === "frozen" ? -65.0 : -80.0;

      const meanLeft = (vals[0] + vals[1] + vals[2]) / 3;
      const meanRight = (vals[5] + vals[6] + vals[7]) / 3;
      const stepC = vals[5] - vals[2];
      const edges = [[0, 1], [1, 2], [5, 6], [6, 7]];
      const edgeIvs = edges.map(([a, b]) => absIv((vals[b] - vals[a]) - 2 * err, (vals[b] - vals[a]) + 2 * err));
      const flankIv = [Math.max(...edgeIvs.map(x => x[0])), Math.max(...edgeIvs.map(x => x[1]))];

      const rows = [
        { name: "left_plateau_mean", op: "mean(S1..S3)", iv: off === null ? null : [meanLeft - err - off, meanLeft + err + off], b: [leftMin, -30.0] },
        { name: "right_plateau_mean", op: "mean(S6..S8)", iv: off === null ? null : [meanRight - err - off, meanRight + err + off], b: [-28.0, 5.0] },
        { name: "center_step", op: "S6 − S3 (offset-free)", iv: [stepC - 2 * err, stepC + 2 * err], b: [12.0, null] },
        { name: "flank_smoothness", op: "max|Δ| flanks (offset-free)", iv: flankIv, b: [0.0, 8.0] },
      ];
      rows.forEach(r => { r.verdict = classify(r.iv, r.b[0], r.b[1]); });
      const overall = rows.some(r => r.verdict === "FAIL") ? "FAIL" : (rows.some(r => r.verdict === "UNKNOWN") ? "UNKNOWN" : "PASS");
      ovBox.innerHTML = `<span style="font-family:var(--mono);font-size:11px;color:var(--ink-3);margin-right:6px">OVERALL</span>${mkStatus(overall)}`;
      tblWrap.innerHTML = `<table class="booktabs"><thead><tr><th>Clause</th><th>Operation</th><th class="num">Interval (mV)</th><th class="num">Bounds (mV)</th><th>Verdict</th></tr></thead><tbody>` +
        rows.map(r => `<tr>
          <td><code>${r.name}</code></td>
          <td><code>${r.op}</code></td>
          <td class="num">${r.iv ? `[${r.iv[0].toFixed(2)}, ${r.iv[1].toFixed(2)}]` : "unbounded (unknown offset)"}</td>
          <td class="num">[${r.b[0] === null ? "−∞" : r.b[0]}, ${r.b[1] === null ? "+∞" : r.b[1]}]</td>
          <td>${mkStatus(r.verdict)}</td>
        </tr>`).join("") + `</tbody></table>`;
    }
    [selArm, selCon, selOff, rngErr].forEach(x => x.addEventListener("input", update));
    update();
  })();

  // Fig 5.1 Spatial V_mem
  (function drawSpatial() {
    const svg = document.getElementById("svg-reh-vmem");
    const xs = sp.x_bin_centres_um || [], profs = sp.profiles_8site_mV || {};
    if (!xs.length) return;
    const W = 600, H = 295, m = { l: 54, r: 16, t: 36, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const minX = Math.min(...xs), maxX = Math.max(...xs), minY = -78, maxY = -12;
    const sx = x => m.l + ((x - minX) / Math.max(maxX - minX, 1)) * pw;
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;

    [-70, -60, -50, -40, -30, -20].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, y + " mV"));
    });
    svg.appendChild(svgEl("line", { x1: sx(0.5 * (minX + maxX)), x2: sx(0.5 * (minX + maxX)), y1: m.t, y2: H - m.b, stroke: "var(--rule)", "stroke-dasharray": "4,3" }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    xs.forEach((x, i) => svg.appendChild(svgEl("text", { x: sx(x), y: H - 16, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "middle", "font-family": "var(--mono)" }, `S${i + 1}`)));

    const series = [
      ["forward", "Forward", "var(--c-primary)", ""],
      ["mirrored", "Mirrored", "var(--c-fail)", "5,3"],
      ["uniform", "Uniform", "var(--c-violet)", "3,3"],
      ["release", "Release", "var(--c-ok)", "2,3"],
      ["fuel_exhausted", "Exhausted", "var(--c-warn)", "7,3"]
    ];
    series.forEach(([key, lbl, col, dash], idx) => {
      const lx = m.l + idx * 105;
      svg.appendChild(svgEl("line", { x1: lx, x2: lx + 14, y1: 14, y2: 14, stroke: col, "stroke-width": 2.2, "stroke-dasharray": dash }));
      svg.appendChild(svgEl("text", { x: lx + 18, y: 18, fill: "var(--ink-2)", "font-size": 9.8 }, lbl));
      const ys = profs[key]; if (!ys) return;
      svg.appendChild(svgEl("polyline", { points: xs.map((x, i) => `${sx(x)},${sy(ys[i])}`).join(" "), fill: "none", stroke: col, "stroke-width": key === "forward" ? 2.5 : 1.8, "stroke-dasharray": dash }));
      xs.forEach((x, i) => {
        const dot = svgEl("circle", { cx: sx(x), cy: sy(ys[i]), r: 3, fill: col });
        dot.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b> · S${i + 1} (${x} µm)<br>V<sub>mem</sub>: <b>${ys[i].toFixed(2)} mV</b>`));
        dot.addEventListener("mouseleave", hideTip);
        svg.appendChild(dot);
      });
    });
  })();

  // Fig 5.2 Sender traces
  (function drawTraces() {
    const svg = document.getElementById("svg-reh-traces");
    const tr = sp.sender_traces || {};
    if (!tr.forward) return;
    const W = 600, H = 295, m = { l: 50, r: 42, t: 36, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sx = t => m.l + (t / 3.5) * pw;
    const sy = v => m.t + ph - (v / 44) * ph;
    const syF = f => m.t + ph - f * ph;

    [0, 10, 20, 30, 40].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, y + " mV"));
    });
    [0, 0.5, 1.0].forEach(f => svg.appendChild(svgEl("text", { x: W - m.r + 6, y: syF(f) + 3.5, fill: "var(--c-warn)", "font-size": 9.5, "font-family": "var(--mono)" }, Math.round(f * 100) + "%")));
    [0, 0.8, 1.5, 2.5, 3.5].forEach(t => svg.appendChild(svgEl("text", { x: sx(t), y: H - 16, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "middle", "font-family": "var(--mono)" }, t.toFixed(1) + " s")));
    svg.appendChild(svgEl("line", { x1: sx(0.8), x2: sx(0.8), y1: m.t, y2: H - m.b, stroke: "var(--c-fail)", "stroke-dasharray": "4,3" }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));

    const drawC = (arr, col, dash, fn) => svg.appendChild(svgEl("polyline", { points: arr.map(p => `${sx(p.time_s)},${fn(p)}`).join(" "), fill: "none", stroke: col, "stroke-width": 2.2, "stroke-dasharray": dash }));
    drawC(tr.forward, "var(--c-primary)", "", p => sy(p.step_mv));
    drawC(tr.release, "var(--c-fail)", "", p => sy(p.step_mv));
    drawC(tr.fuel_exhausted, "var(--c-violet)", "", p => sy(p.step_mv));
    drawC(tr.fuel_exhausted, "var(--c-warn)", "5,3", p => syF(p.fuel_remaining));

    [["Driven", "var(--c-primary)", ""], ["Cue Off", "var(--c-fail)", ""], ["Finite Fuel", "var(--c-violet)", ""], ["Fuel Pool %", "var(--c-warn)", "5,3"]].forEach(([lbl, col, dash], i) => {
      const lx = m.l + i * 126;
      svg.appendChild(svgEl("line", { x1: lx, x2: lx + 14, y1: 14, y2: 14, stroke: col, "stroke-width": 2.2, "stroke-dasharray": dash }));
      svg.appendChild(svgEl("text", { x: lx + 18, y: 18, fill: "var(--ink-2)", "font-size": 10 }, lbl));
    });
  })();

  // Fig 5.3 Kir2.1 Memory traces
  (function drawMemTraces() {
    const svg = document.getElementById("svg-mem-traces");
    const tr = DATA.memory?.reported?.memory_profiles?.value?.traces;
    if (!svg || !tr) return;
    const W = 600, H = 285, m = { l: 50, r: 16, t: 36, b: 38 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sx = t => m.l + (t / 5.0) * pw;
    const sy = v => m.t + ph - ((v + 125) / 250) * ph;

    [-100, -50, 0, 50, 100].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "var(--rule-strong)" : "var(--rule-soft)", "stroke-width": y === 0 ? 1.1 : 1 }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, (y > 0 ? "+" : "") + y));
    });
    [0, 1, 2, 3, 4, 5].forEach(t => svg.appendChild(svgEl("text", { x: sx(t), y: H - 15, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "middle", "font-family": "var(--mono)" }, t + " s")));
    svg.appendChild(svgEl("rect", { x: sx(2.25), y: m.t, width: sx(3.25) - sx(2.25), height: ph, fill: "var(--c-band-fail)" }));
    svg.appendChild(svgEl("text", { x: sx(2.75), y: m.t + 12, fill: "var(--c-fail)", "font-size": 9, "text-anchor": "middle", "font-family": "var(--mono)" }, "Nav1.3 block"));
    svg.appendChild(svgEl("line", { x1: sx(1.0), x2: sx(1.0), y1: m.t, y2: H - m.b, stroke: "var(--c-warn)", "stroke-dasharray": "4,3" }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));

    [["kir21_forward", "Kir2.1 (+)", "var(--c-ok)", ""], ["kir21_mirrored", "Kir2.1 (−)", "var(--c-primary)", "5,3"], ["kir21_erased", "Erased", "var(--c-fail)", ""], ["passive_release", "Passive", "var(--c-slate)", "3,3"]].forEach(([k, lbl, col, dash], i) => {
      const lx = m.l + i * 130;
      svg.appendChild(svgEl("line", { x1: lx, x2: lx + 14, y1: 14, y2: 14, stroke: col, "stroke-width": 2.2, "stroke-dasharray": dash }));
      svg.appendChild(svgEl("text", { x: lx + 18, y: 18, fill: "var(--ink-2)", "font-size": 10 }, lbl));
      const arr = tr[k]; if (!arr) return;
      svg.appendChild(svgEl("polyline", { points: arr.map(p => `${sx(p.time_s)},${sy(p.step_mv)}`).join(" "), fill: "none", stroke: col, "stroke-width": 2.2, "stroke-dasharray": dash }));
    });
  })();

  // Fig 5.4 Saltation migration bar chart
  (function drawSalt() {
    const svg = document.getElementById("svg-reh-salt");
    if (!svg || !salt.coupled) return;
    const W = 600, H = 285, m = { l: 54, r: 16, t: 36, b: 40 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sy = y => m.t + ph - ((y + 80) / 160) * ph;
    const y0 = sy(0);

    const cols = ["var(--c-primary)", "var(--c-slate)", "var(--c-warn)"];
    const names = ["Coupled V_mem", "Null Comparator", "E-Field Only"];
    names.forEach((nm, j) => {
      const lx = m.l + j * 165;
      svg.appendChild(svgEl("rect", { x: lx, y: 10, width: 10, height: 10, fill: cols[j], rx: 1 }));
      svg.appendChild(svgEl("text", { x: lx + 14, y: 19, fill: "var(--ink-2)", "font-size": 10 }, nm));
    });
    [-75, -50, -25, 0, 25, 50, 75].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "var(--rule-strong)" : "var(--rule-soft)", "stroke-width": y === 0 ? 1.2 : 1 }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, (y > 0 ? "+" : "") + y + " µm"));
    });
    const groups = [
      ["Forward (m+)", salt.coupled.reversal.m_plus_um, salt.null_comparator.reversal.m_plus_um, salt.efield_only.reversal.m_plus_um],
      ["Mirrored (m−)", salt.coupled.reversal.m_minus_um, salt.null_comparator.reversal.m_minus_um, salt.efield_only.reversal.m_minus_um],
      ["Uniform (m0)", salt.coupled.reversal.m_zero_um, salt.null_comparator.reversal.m_zero_um, salt.efield_only.reversal.m_zero_um],
      ["Reversal (R)", salt.coupled.reversal.reversal_contrast_r_um, salt.null_comparator.reversal.reversal_contrast_r_um, salt.efield_only.reversal.reversal_contrast_r_um]
    ];
    const gw = pw / groups.length;
    groups.forEach(([lbl, v0, v1, v2], i) => {
      const gx = m.l + i * gw + 14, bw = (gw - 34) / 3;
      [v0, v1, v2].forEach((val, j) => {
        const yv = sy(val);
        const r = svgEl("rect", { x: gx + j * (bw + 3), y: Math.min(yv, y0), width: bw, height: Math.max(2, Math.abs(yv - y0)), fill: cols[j], rx: 1 });
        r.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b> · ${names[j]}<br>Signed Δx: <b>${val >= 0 ? "+" : ""}${val.toFixed(2)} µm</b>`));
        r.addEventListener("mouseleave", hideTip);
        svg.appendChild(r);
      });
      svg.appendChild(svgEl("text", { x: gx + 1.5 * bw + 3, y: H - 16, fill: "var(--ink-2)", "font-size": 10, "text-anchor": "middle" }, lbl));
    });
  })();
})();

// =========================================================================
// 06. CELLGEMMA (OPTIONAL UPSTREAM TRANSCRIPTIONAL AUDIT)
// =========================================================================
(function renderCellGemma() {
  const el = document.getElementById("tab-cellgemma");
  const g5Keys = Object.keys(DATA.g5_profiles || {});

  el.innerHTML = `
    <div class="masthead">
      <div class="kicker">Section 06 · Optional Upstream Transcriptional Priors (CellGemma-e4b)</div>
      <h2>Top-1,000 Channel Dropout Cliff, Stability Audit &amp; Skin Bridge Sensitivity</h2>
      <p class="lede">Strictly decoupled upstream of <code>episolver</code> and tagged <code>cellgemma_prior_unverified</code>. While tokenizer and KG coverage reach 100% (47/47 bioelectric genes), only 10–12 genes enter the top-1,000 <code>Source:</code> input window in HPA keratinocytes, and matched epithelial drug LFCs move forearm skin wound fields by &lt; 0.5%.</p>
    </div>

    <div class="stat-strip">
      <div class="stat"><div class="s-lbl">Token / KG Coverage</div><div class="s-val">47 / 47</div><div class="s-note">100% single-gene tokens (G1–G4)</div></div>
      <div class="stat"><div class="s-lbl">Top-1,000 Visible (G5)</div><div class="s-val">10–12 / 47</div><div class="s-note">Low-copy channels drop out</div></div>
      <div class="stat"><div class="s-lbl">Matched Tahoe Jaccard</div><div class="s-val">0.50–0.60</div><div class="s-note">Bridge Δ &lt; 1.1 mV, &lt; 0.5% field</div></div>
      <div class="stat"><div class="s-lbl">OOD HPA KC Jaccard</div><div class="s-val" style="color:var(--c-fail)">0.18–0.22</div><div class="s-note">2.5–3× lower replicate stability</div></div>
    </div>

    <div class="block">
      <figure class="plate">
        <div class="plate-top">
          <span class="plate-id">Fig. 6.1 · Diagnostic G5 — Expression Rank of 47 Bioelectric Panel Genes</span>
          <div class="seg" id="g5-buttons"></div>
        </div>
        <svg id="svg-g5" class="chart" viewBox="0 0 1060 320"></svg>
        <figcaption><strong>Channel-dropout cliff in HPA keratinocytes.</strong> Genes above the dashed crimson Rank-1,000 cutoff enter CellGemma's input <code>Source:</code> sentence; low-copy ion channels (<code>SCNN1A</code>, <code>ANO1</code>, <code>TRPV3</code>, <code>KCNK1</code>) fall below cutoff.</figcaption>
      </figure>
    </div>

    <div class="block">
      <div class="two-col">
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 6.2 · Replicate Stability (Top-50 Jaccard)</span><span class="tag-ref">Matched vs. OOD</span></div>
          <svg id="svg-jaccard" class="chart" viewBox="0 0 560 270"></svg>
          <figcaption><strong>In-distribution Tahoe epithelial pharmacology vs. OOD HPA keratinocytes.</strong></figcaption>
        </figure>
        <figure class="plate">
          <div class="plate-top"><span class="plate-id">Fig. 6.3 · Forearm-Skin Physics Bridge</span><span class="tag-ref">5 biophysical levers</span></div>
          <svg id="svg-bridge" class="chart" viewBox="0 0 560 270"></svg>
          <figcaption><strong>Observable shifts when translating CellGemma priors into 3D skin physics.</strong></figcaption>
        </figure>
      </div>
    </div>

    <div class="block">
      <div class="block-head">
        <h3>32-Pair HPA Keratinocyte Wound Screen (Stage 1 Rank-Only)</h3>
        <span class="tag-ref">Reproducible (2/2) panel hits across Basal &amp; Suprabasal × 16 perturbations</span>
      </div>
      <div class="tbl-wrap" id="cg-heatmap"></div>
    </div>
  `;

  // G5 waterfall
  let activeG5 = g5Keys[1] || g5Keys[0];
  const g5Btns = document.getElementById("g5-buttons");
  function drawG5() {
    const svg = document.getElementById("svg-g5"); svg.innerHTML = "";
    if (!activeG5) return;
    const rows = DATA.g5_profiles[activeG5];
    const W = 1060, H = 320, m = { l: 54, r: 18, t: 24, b: 82 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxLog = Math.log10(20000);
    const sy = r => {
      if (!r) return m.t + ph;
      return m.t + ph - (1 - Math.log10(Math.max(1, r)) / maxLog) * ph;
    };
    const yCut = sy(1000);
    svg.appendChild(svgEl("rect", { x: m.l, y: m.t, width: pw, height: yCut - m.t, fill: "var(--c-band-ok)" }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: yCut, y2: yCut, stroke: "var(--c-fail)", "stroke-width": 1.6, "stroke-dasharray": "5,4" }));
    svg.appendChild(svgEl("text", { x: W - m.r - 4, y: yCut - 6, fill: "var(--c-fail)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, "Rank 1,000 cutoff (Source: limit)"));
    [1, 10, 100, 1000, 10000].forEach(r => {
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(r) + 3.5, fill: "var(--ink-3)", "font-size": 9.5, "text-anchor": "end", "font-family": "var(--mono)" }, "#" + r));
    });
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    const bw = pw / rows.length;
    rows.forEach((r, i) => {
      const x = m.l + i * bw + 2, w = Math.max(4, bw - 4), y = sy(r.rank);
      const rect = svgEl("rect", {
        x, y, width: w, height: Math.max(2, sy(20000) - y),
        fill: r.visible ? "var(--c-ok)" : "var(--rule)", rx: 1
      });
      rect.addEventListener("mousemove", e => showTip(e, `<b>${r.symbol}</b> (${r.category})<br>Rank: <b>${r.rank ? "#" + r.rank : "zero"}</b> · expr ${r.expr}<br>Visible in Source: <b>${r.visible ? "YES" : "NO"}</b>`));
      rect.addEventListener("mouseleave", hideTip);
      svg.appendChild(rect);
      svg.appendChild(svgEl("text", {
        x: x + w / 2, y: H - m.b + 8, fill: r.visible ? "var(--ink)" : "var(--ink-3)",
        "font-size": 9, "font-family": "var(--mono)", "font-weight": r.visible ? 600 : 400,
        transform: `rotate(62 ${x + w / 2} ${H - m.b + 8})`
      }, r.symbol));
    });
  }
  g5Keys.forEach(k => {
    const b = document.createElement("button");
    b.textContent = k.replace("hpa:", "");
    if (k === activeG5) b.classList.add("sel");
    b.onclick = () => {
      activeG5 = k;
      g5Btns.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel"); drawG5();
    };
    g5Btns.appendChild(b);
  });
  drawG5();

  // Jaccard chart
  (function drawJaccard() {
    const svg = document.getElementById("svg-jaccard");
    const avg = arr => arr.length ? arr.reduce((a, b) => a + b, 0) / arr.length : 0;
    const kc = DATA.screens.keratinocyte || [];
    const groups = [
      ["Tahoe", avg((DATA.screens.tahoe || []).map(r => r.jaccard).filter(v => v != null)), "var(--c-ok)"],
      ["K562 KO", avg((DATA.screens.k562 || []).map(r => r.jaccard).filter(v => v != null)), "var(--c-primary)"],
      ["HPA Cyt.", avg(kc.filter(r => r.perturbation.startsWith("cytokine")).map(r => r.jaccard)), "var(--c-warn)"],
      ["HPA KO", avg(kc.filter(r => r.perturbation.startsWith("ko")).map(r => r.jaccard)), "var(--c-fail)"],
      ["HPA Drug", avg(kc.filter(r => r.perturbation.startsWith("drug")).map(r => r.jaccard)), "var(--c-fail)"]
    ];
    const W = 560, H = 270, m = { l: 46, r: 16, t: 22, b: 42 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sy = y => m.t + ph - (y / 0.7) * ph;
    [0, 0.2, 0.4, 0.6].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, y.toFixed(1)));
    });
    svg.appendChild(svgEl("line", { x1: m.l, x2: m.l, y1: m.t, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: "var(--rule-strong)", "stroke-width": 1.1 }));
    const bw = pw / groups.length;
    groups.forEach(([lbl, val, col], i) => {
      const x = m.l + i * bw + 14, w = bw - 28;
      svg.appendChild(svgEl("rect", { x, y: sy(val), width: w, height: sy(0) - sy(val), fill: col, rx: 1 }));
      svg.appendChild(svgEl("text", { x: x + w / 2, y: sy(val) - 5, fill: "var(--ink)", "font-size": 10, "font-weight": 600, "text-anchor": "middle", "font-family": "var(--mono)" }, val.toFixed(3)));
      svg.appendChild(svgEl("text", { x: x + w / 2, y: H - 18, fill: "var(--ink-2)", "font-size": 10, "text-anchor": "middle" }, lbl));
    });
  })();

  // Bridge chart
  (function drawBridge() {
    const svg = document.getElementById("svg-bridge");
    const kb = DATA.bridges.keratinocyte, tb = DATA.bridges.tahoe;
    if (!kb) return;
    const b0 = kb.static_baseline;
    const rows = [
      ["Tahoe Ani9", tb ? (tb.comparisons[3]?.delta_vs_static_baseline.battery_intact_mV / b0.battery_intact_mV * 100) : 0, tb ? (-tb.comparisons[3]?.delta_vs_static_baseline.field_beneath_corneum_20_60um_mV_per_mm / b0.field_beneath_corneum_20_60um_mV_per_mm * 100) : 0],
      ...kb.comparisons.filter(c =>
        c.scenario.includes("basal-keratinocytes-cytokine-ifng") ||
        c.scenario.includes("basal-keratinocytes-drug-pge2") ||
        c.scenario.includes("suprabasal-keratinocytes-drug-amiloride") ||
        c.scenario.includes("suprabasal-keratinocytes-drug-pge2") ||
        c.scenario.includes("suprabasal-keratinocytes-ko-trpv3")
      ).map(c => [
        c.applied_genes.map(g => g.symbol).join("+"),
        c.delta_vs_static_baseline.battery_intact_mV / b0.battery_intact_mV * 100,
        -c.delta_vs_static_baseline.field_beneath_corneum_20_60um_mV_per_mm / b0.field_beneath_corneum_20_60um_mV_per_mm * 100
      ])
    ];
    const W = 560, H = 270, m = { l: 48, r: 16, t: 34, b: 48 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sy = y => m.t + (Math.abs(y) / 34) * ph;
    svg.appendChild(svgEl("rect", { x: m.l, y: 10, width: 10, height: 10, fill: "var(--c-primary)", rx: 1 }));
    svg.appendChild(svgEl("text", { x: m.l + 14, y: 19, fill: "var(--ink-2)", "font-size": 10 }, "Intact battery Δ%"));
    svg.appendChild(svgEl("rect", { x: m.l + 145, y: 10, width: 10, height: 10, fill: "var(--c-warn)", rx: 1 }));
    svg.appendChild(svgEl("text", { x: m.l + 159, y: 19, fill: "var(--ink-2)", "font-size": 10 }, "Near-wound field Δ%"));
    [0, -10, -20, -30].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "var(--rule-strong)" : "var(--rule-soft)" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 3.5, fill: "var(--ink-3)", "font-size": 10, "text-anchor": "end", "font-family": "var(--mono)" }, y + "%"));
    });
    const gw = pw / rows.length;
    rows.forEach(([lbl, db, df], i) => {
      const gx = m.l + i * gw + 8, bw = (gw - 20) / 2;
      const r1 = svgEl("rect", { x: gx, y: m.t, width: bw, height: Math.max(2, sy(db) - m.t), fill: "var(--c-primary)", rx: 1 });
      const r2 = svgEl("rect", { x: gx + bw + 4, y: m.t, width: bw, height: Math.max(2, sy(df) - m.t), fill: "var(--c-warn)", rx: 1 });
      r1.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b><br>Battery Δ: <b>${db.toFixed(1)}%</b>`));
      r2.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b><br>Wound field Δ: <b>${df.toFixed(1)}%</b>`));
      r1.addEventListener("mouseleave", hideTip); r2.addEventListener("mouseleave", hideTip);
      svg.appendChild(r1); svg.appendChild(r2);
      svg.appendChild(svgEl("text", { x: gx + bw + 2, y: H - 22, fill: "var(--ink-2)", "font-size": 8.5, "text-anchor": "middle", "font-family": "var(--mono)" }, lbl.length > 12 ? lbl.slice(0, 11) + "…" : lbl));
    });
  })();

  // Heatmap table
  (function drawHeatmap() {
    const kc = DATA.screens.keratinocyte || [];
    if (!kc.length) return;
    const perts = [...new Set(kc.map(r => r.perturbation))];
    const genes = ["ATP1B3", "CLDN1", "CLDN4", "OCLN", "TJP1", "GJA1", "GJB2", "SCNN1A", "TRPV3", "KCNK1", "SCN9A"];
    const bases = [...new Set(kc.map(r => r.baseline))];
    let html = `<table class="booktabs"><thead><tr><th>Baseline × Perturbation</th><th class="num">Jacc.</th>${genes.map(g => `<th style="text-align:center">${g}</th>`).join("")}</tr></thead><tbody>`;
    bases.forEach(b => {
      perts.forEach(p => {
        const row = kc.find(r => r.baseline === b && r.perturbation === p);
        if (!row) return;
        const hitMap = Object.fromEntries(row.hits.map(h => [h.symbol, h]));
        const bShort = b.includes("suprabasal") ? "Suprabasal" : "Basal";
        html += `<tr><td><b>${bShort}</b> · <code>${p}</code></td><td class="num">${(row.jaccard ?? 0).toFixed(2)}</td>`;
        genes.forEach(g => {
          const h = hitMap[g];
          if (!h) { html += `<td style="color:var(--rule);text-align:center">·</td>`; return; }
          const bg = h.dir === "up" ? `rgba(15,118,110,${0.12 + 0.25 * h.rate})` : `rgba(185,28,28,${0.10 + 0.22 * h.rate})`;
          const col = h.dir === "up" ? "var(--c-ok)" : "var(--c-fail)";
          const sign = h.dir === "up" ? "+" : "−";
          html += `<td><div class="hm-cell" style="background:${bg};color:${col}">${sign}${Math.round(h.rate * 100)}%${h.warnings.length ? "!" : ""}</div></td>`;
        });
        html += `</tr>`;
      });
    });
    html += `</tbody></table>`;
    document.getElementById("cg-heatmap").innerHTML = html;
  })();
})();
</script>
</body>
</html>
"""


def main() -> None:
    data = collect_data()
    html = HTML_TEMPLATE.replace("__DATA_JSON__", json.dumps(data))
    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUT_HTML.write_text(html, encoding="utf-8")
    print(f"wrote {OUT_HTML} ({len(html) / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
